#!/usr/bin/env python3
"""Form S of the DSS system (hp/src/form_s.rs, #1088): B = 1/a^2 slaved to p, m, c by the momentum constraint at every x,
so the unknowns are p1, c0 | node i: p, m, c | m_h | Delta (3M(K+1) + 1; form A's 4M(K+1) + 1 without a and a_h).

    python3 form_s.py check STATE.npz [STATE.npz ...] [--kfreeze none|13] [--plan_tol 1e-32] [--it_max 12]
        [--tol 1e-28] [--threads 2] [--mutate none|flux]
    python3 form_s.py cond STATE.npz [...] [--kfreeze 13] [--w 10] [--w2 4] [--iters 6] [--forms A,S] [--segs state|plan]
        [--ks state|N]
    python3 form_s.py jump OUTDIR --D 250 --states 'GLOB,...' [--Dmin 226 --Dmax 245.64 --deg 3 --kfreeze 13
        --plan_tol 1e-40 --ks sigma|auto|N --tol 1e-40 --it_max 16 --halvings 8 --threads 2 --delta series --mutate none|step
        --junk 0 --tol_dz 1e-45 --ls 0 --outer 8 --held 0]

jump: the rescaled guess of jump.py (p, m, p1, m_h times sqrt(n), c0 and c as (v - 1) n, fitted in 1/n; Delta from
Track C's series), in form S, so with no a and no horizon re-seed; then Newton in octo-double on form S (newton_s),
each step halved while max |F| does not fall. One record per step in OUTDIR/jump_s.jsonl, the state in
OUTDIR/jump_s_D<D>.npz (octo_corrector.save_o, form S's layout, meta form "S"). --mutate step flips each step's sign.
--junk W freezes the W weakest directions without Delta content (newton_o_s); --ls 1 with --junk W runs ls_solve (all W
weakest frozen in the inner solves, then steps along the Delta-carrying ones, --outer times at most).
--own 1 also accepts a step whose own next correction is smaller, though |F| rose (newton_o_s).
--fit f64 makes the guess in float64, as before #1326; the default o8 keeps the states' eight parts (fit_o; fit_check
is its planted test, --mutate f64 its control).

check: a converged form-A state (double-double) mapped to form S (a and a_h dropped), its form-S residual, then Newton
in double-double on form S to --tol; prints Delta_S - Delta_A and Delta_S against hp/data/delta_all.csv at the
state's D. --mutate flux (form_s.rs FS_MUT_FLUX: q's (x - c) and (x + c) swapped in the slaving) must move Delta.
cond: the Jacobian's LU pivots and weakest singular values, form A against form S, at the state's own layout.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import dd_parts  # noqa: E402
import hpkernel.driver as _drv  # noqa: E402
from hpkernel.driver import dd_add, dd_from_mp, load, make_solver  # noqa: E402


def dmat_even(M, dps=40):
    """Folded d/dtheta for even fields (f(theta + pi) = f(theta)) on the half grid of N = 2M points, double-double
    (hi, lo), row-major: the full grid's trigonometric-interpolation derivative with both halves added"""
    with mp.workdps(dps):
        N = 2 * M
        out = []
        for i in range(M):
            for j in range(M):
                v = mp.mpf(0)
                for jj in (j, j + M):
                    if jj != i:
                        v += mp.mpf(0.5) * (-1) ** (i - jj) * mp.cot((i - jj) * mp.pi / N)
                out.append(v)
        hi, lo = dd_from_mp(out)
    return hi.reshape(M, M), lo.reshape(M, M)


def exact_recip():
    """whether form S's solvers use lane-precision reciprocals (Ctx::exact_recip): on unless HP_EXACT_RECIP=0, which
    gives the double-double ones of every run before #1098's fix"""
    return os.environ.get("HP_EXACT_RECIP", "1") != "0"


def exact_dmat():
    """whether form S's solvers add the d/dtheta matrices' f64 remainders on the quad- and octo-double lanes
    (Solver.set_dmat_corr): on unless HP_EXACT_DMAT=0, which keeps the double-double matrices of every run before"""
    return os.environ.get("HP_EXACT_DMAT", "1") != "0"


_DMAT_CORR = {}
_FLIGHT = {"c": 0, "noted": False}
_DMAT_STATE = dict(applied=False, noted=False)


def dmat_corr(M, dps=80):
    """the f64 remainders c = D - (hi + lo) of driver.dmat_odd's and dmat_even's double-double values from dps-digit
    values, row-major (M, M) each: D + c is good to about 2^-159 where hi + lo is good to 2^-106. The term they remove
    is about -2e-32 in Delta at D 300 and -1e-24 at D 1000 (hp/dmat_perturb.py, raw I1098-dh610/fix)"""
    if M not in _DMAT_CORR:
        oh, ol = _drv.dmat_odd(M)
        eh, el = dmat_even(M)
        co, ce = np.zeros((M, M)), np.zeros((M, M))
        with mp.workdps(dps):
            N = 2 * M
            for i in range(M):
                for j in range(M):
                    vo = ve = mp.mpf(0)
                    for jj, sgn in ((j, 1), (j + M, -1)):
                        if jj != i:
                            t = mp.mpf(0.5) * (-1) ** (i - jj) * mp.cot((i - jj) * mp.pi / N)
                            vo += sgn * t
                            ve += t
                    co[i, j] = float(vo - mp.mpf(float(oh[i, j])) - mp.mpf(float(ol[i, j])))
                    ce[i, j] = float(ve - mp.mpf(float(eh[i, j])) - mp.mpf(float(el[i, j])))
        _DMAT_CORR[M] = (co, ce)
    return _DMAT_CORR[M]


def make_solver_s(D, M, nodes, kt=36, kc=40, ks=120, threads=0, kfreeze=None, segs=None, mob=0.0):
    """make_solver with the even-sector d/dtheta set, for the form-S entry points (residual_s, jacobian_s, newton_s);
    mob > 0: the horizon series in the Moebius variable t = (1 - z)/(1 + mob z) (Solver.set_horizon_mobius, #1090)"""
    s = make_solver(D, M, nodes=nodes, kt=kt, kc=kc, ks=ks, threads=threads, kfreeze=kfreeze)
    if exact_recip():
        # the series' 1/k, the Taylor steps' 1/x0 and 1/(k+1) and the centre series' reciprocals in the lane's own
        # precision (Ctx::exact_recip): with double-double ones the octo-double residual's horizon block was off by
        # 8e-31 at D 300 (u), 4e-35 (Moebius) and 1.1e-31 at D 1000, and the steps' by 1.7e-36 as they moved (#1098)
        s.set_exact_recip(1, 0)
    if segs:
        s.set_segs(segs)
    dh, dl = dmat_even(M)
    s.set_dmat_even(np.ascontiguousarray(dh), np.ascontiguousarray(dl))
    if exact_dmat():
        if hasattr(s, "set_dmat_corr"):
            co, ce = dmat_corr(M)
            s.set_dmat_corr(np.ascontiguousarray(co), np.ascontiguousarray(ce))
            _DMAT_STATE["applied"] = True
        elif not _DMAT_STATE["noted"]:
            _DMAT_STATE["noted"] = True
            print("note: HP_EXACT_DMAT is on, but this hpkernel has no set_dmat_corr (#1098): the d/dtheta matrices stay "
                  "double-double", flush=True)
    if mob:
        if not hasattr(s, "set_horizon_mobius"):
            raise SystemExit("this hpkernel has no set_horizon_mobius (form_s.rs's Moebius horizon); rebuild hp")
        s.set_horizon_mobius(float(mob))
    # HP_HORIZON_RELAXED=1: the Moebius series' Cauchy sums as relaxed products, in the residuals and in the Jacobian's
    # horizon columns (#1096; their bits differ from the term-by-term sums' at the precision's rounding)
    relaxed = os.environ.get("HP_HORIZON_RELAXED", "0")
    if relaxed not in ("", "0"):
        if hasattr(s, "set_horizon_relaxed"):
            s.set_horizon_relaxed(int(relaxed))
        else:
            print("note: HP_HORIZON_RELAXED is set, but this hpkernel has no set_horizon_relaxed (#1096): the horizon "
                  "series' sums run term by term", flush=True)
    c = _FLIGHT["c"]
    if c:
        if hasattr(s, "set_cols_in_flight"):
            s.set_cols_in_flight(c)
        elif not _FLIGHT["noted"]:
            _FLIGHT["noted"] = True
            print("note: --cols_in_flight is set, but this hpkernel has no set_cols_in_flight (#1119): the horizon columns "
                  "run one per thread", flush=True)
    return s


def set_cols_in_flight(c):
    """--cols_in_flight: the solvers make_solver_s makes evaluate at most c of the Jacobian's horizon columns at once (0: one
    per thread, today's), the bits the same (#1119)"""
    _FLIGHT["c"] = int(c)


def ks_mob(D):
    """the Moebius horizon series' order: 1.5 n + 20 (t2v's float64 coefficients at a = 6-8 fall below 1e-50 by order
    1.3-1.4 n at D 400 and the D 1000 guess's tail is 1e-61 at 1.52 n; I1088-mac-a/form_s/mobius_gain.py)"""
    return int(np.ceil(1.5 * (float(D) - 2.0))) + 20


def a_to_s(parts, M, K):
    """form A's vector (any number of part arrays) to form S's: each node's a and the horizon's a_h dropped"""
    out = []
    for z in parts:
        z = np.asarray(z, dtype=float)
        pieces = [z[:2 * M]]
        for i in range(K):
            o = 2 * M + 4 * M * i
            pieces += [z[o:o + 2 * M], z[o + 3 * M:o + 4 * M]]
        o = 2 * M + 4 * M * K
        pieces += [z[o:o + M], z[-1:]]
        out.append(np.ascontiguousarray(np.concatenate(pieces)))
    return out


def groups_s(M, K):
    """form S's unknowns by group: p1, c0, node i's p, m, c, m_h (Delta, the last, in none)"""
    g = dict(p1=slice(0, M), c0=slice(M, 2 * M))
    for i in range(K):
        b = 2 * M + 3 * M * i
        for f, nm in enumerate("pmc"):
            g[f"n{i}{nm}"] = slice(b + f * M, b + (f + 1) * M)
    o = 2 * M + 3 * M * K
    g["mh"] = slice(o, o + M)
    return g


def scale_s(z, D, M, K):
    """jump.scale in form S's layout: p1, p, m, m_h times sqrt(n); c0, c as (v - 1) n; Delta as is"""
    n = float(D) - 2.0
    y = np.array(z, dtype=float)
    for nm, sl in groups_s(M, K).items():
        y[sl] = y[sl] * np.sqrt(n) if nm in ("p1", "mh") or nm[-1] in "pm" else (y[sl] - 1.0) * n
    return y


def unscale_s(y, D, M, K):
    n = float(D) - 2.0
    z = np.array(y, dtype=float)
    for nm, sl in groups_s(M, K).items():
        z[sl] = y[sl] / np.sqrt(n) if nm in ("p1", "mh") or nm[-1] in "pm" else 1.0 + y[sl] / n
    return z


def fit_o(states, D, deg, M, K):
    """the least-squares polynomial of degree deg in 1/(D - 2) through scaled form S states [(D_i, parts)], at D, in eight
    parts: the weights and the sums at 150 digits. The same fit in float64 (np.polyfit) leaves 1e-16 in every harmonic,
    which at D 24 is a step of 0.1 along center harmonic 13 (sigma 5e-16, #1326)"""
    with mp.workdps(150):
        t = [1 / (mp.mpf(d) - 2) for d, _ in states]
        t0 = 1 / (mp.mpf(D) - 2)
        V = mp.matrix([[(x / t0) ** j for j in range(deg + 1)] for x in t])
        a = mp.lu_solve(V.T * V, mp.matrix([1] * (deg + 1)))
        w = [mp.fsum(V[i, j] * a[j] for j in range(deg + 1)) for i in range(len(t))]
        full = [[mp.fsum(mp.mpf(float(q[u])) for q in z) for u in range(len(z[0]))] for _, z in states]
        out = [mp.fsum(wi * z[-1] for wi, z in zip(w, full))] * len(full[0])
        for nm, sl in groups_s(M, K).items():
            odd = nm in ("p1", "mh") or nm[-1] in "pm"
            v = [wi * (mp.sqrt(t0 / x) if odd else t0 / x) for wi, x in zip(w, t)]
            for u in range(sl.start, sl.stop):
                out[u] = mp.fsum(vi * z[u] for vi, z in zip(v, full)) if odd else 1 + mp.fsum(vi * (z[u] - 1) for vi, z in zip(v, full))
        parts = []
        for _ in range(8):
            f = [float(v) for v in out]
            parts.append(np.ascontiguousarray(np.array(f)))
            out = [v - mp.mpf(x) for v, x in zip(out, f)]
    return parts


def s_to_a(zs, D, M, K, nodes):
    """form S's vector (float64) to form A's for planning: each node's a and the horizon's a_h from B = 1/a^2 slaved
    in float64, (omega D_e - (n - 1) - q) (B - 1) = q, q = ((x - c) p^2 + (x + c) m^2)/x, and q = 2 m_h^2 at the
    horizon"""
    n1 = float(D) - 3.0
    om = 2 * np.pi / zs[-1]
    De = dmat_even(M)[0]

    def a_of(q):
        X = np.linalg.solve(om * De - np.diag(n1 + q), q)
        return 1.0 / np.sqrt(1.0 + X)
    pieces = [zs[:2 * M]]
    for i in range(K):
        b = 2 * M + 3 * M * i
        p, m, c = zs[b:b + M], zs[b + M:b + 2 * M], zs[b + 2 * M:b + 3 * M]
        x = float(nodes[i])
        q = ((x - c) * p * p + (x + c) * m * m) / x
        pieces += [p, m, a_of(q), c]
    o = 2 * M + 3 * M * K
    mh = zs[o:o + M]
    pieces += [mh, a_of(2.0 * mh * mh), zs[-1:]]
    return np.concatenate(pieces)


def ham_check(z8, meta, threads=2, dps=40, swap=False):
    """A code check of a form-S state (#1088): in form S the Hamiltonian constraint obeys H_tau = (n - 1) a^2 H, so
    periodicity forces H = 0, and form A's a equation (the Hamiltonian constraint integrated in x) must hold along the
    Taylor steps. a at each node and a_h from B's slaving at `dps` digits (mpmath), the state in double-double as form
    A's vector, and one double-double evaluation of form A's residual on the state's nodes and segments. Returns the
    largest |F| of the p, m, a and c rows of each segment block (blocks 1..K-1; the centre and horizon blocks use form
    A's own series and are not part of the check). swap: the control, q's (x - c) and (x + c) swapped in a's slaving
    (form_s.rs's FS_MUT_FLUX), whose a rows must be large."""
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    zh, zl = form_a_dd(z8, meta, dps, swap)
    with mp.workdps(dps + 20):
        D = mp.mpf(meta["D_str"])
    sa = make_solver(D, M, nodes=nodes, kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]),
                     threads=threads)
    sa.set_segs(meta["segs"])
    fh, fl = sa.residual(np.ascontiguousarray(zh), np.ascontiguousarray(zl))
    Fv = np.asarray(fh) + np.asarray(fl)
    res = {}
    for b in range(1, K):
        blk = Fv[b * 4 * M:(b + 1) * 4 * M]
        res[b] = {f: float(np.abs(blk[j * M:(j + 1) * M]).max()) for j, f in enumerate("pmac")}
    return res


def form_a_dd(z8, meta, dps=40, swap=False):
    """a form-S state (any number of parts) as form A's vector in double-double (hi, lo): a at each node and a_h from
    B's slaving at `dps` digits (mpmath), (omega D_e - (n - 1) - q) (B - 1) = q, a = 1/sqrt(B); swap: q's (x - c) and
    (x + c) swapped (ham_check's control)"""
    from hpkernel.driver import dd_from_mp
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    L = len(z8[0])
    with mp.workdps(dps + 20):
        v = [sum(mp.mpf(float(np.asarray(q)[i])) for q in z8) for i in range(L)]
        D = mp.mpf(meta["D_str"])
        n1 = D - 3
        om = 2 * mp.pi / v[-1]
        De = dmat_even(M, dps=dps + 20)
        Dm = mp.matrix(M, M)
        for i in range(M):
            for j in range(M):
                Dm[i, j] = mp.mpf(float(De[0][i, j])) + mp.mpf(float(De[1][i, j]))

        def a_of(q):
            A = om * Dm
            for i in range(M):
                A[i, i] -= n1 + q[i]
            X = mp.lu_solve(A, mp.matrix(q))
            return [1 / mp.sqrt(1 + X[i]) for i in range(M)]
        out = v[:2 * M]
        for i in range(K):
            b = 2 * M + 3 * M * i
            p, m, c = v[b:b + M], v[b + M:b + 2 * M], v[b + 2 * M:b + 3 * M]
            x = mp.mpf(float(nodes[i]))
            sg = -1 if swap else 1
            q = [((x - sg * c[j]) * p[j] ** 2 + (x + sg * c[j]) * m[j] ** 2) / x for j in range(M)]
            out += p + m + a_of(q) + c
        o = 2 * M + 3 * M * K
        mh = v[o:o + M]
        out += mh + a_of([2 * t * t for t in mh]) + [v[-1]]
        zh, zl = dd_from_mp(out)
    return zh, zl


def git_blob(path):
    """the git blob id of a file's bytes (git hash-object --no-filters)"""
    import hashlib
    data = open(path, "rb").read()
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def kernel_info():
    """the hpkernel module this run imported (its file, and its dist-info version when it has one) and the switches that
    change its horizon arithmetic (HP_HORIZON_RELAXED, #1096's relaxed series products), for each direct record"""
    import hpkernel
    info = dict(file=getattr(hpkernel, "__file__", ""), relaxed=os.environ.get("HP_HORIZON_RELAXED", ""),
                exact_recip=int(exact_recip()), exact_dmat=int(_DMAT_STATE["applied"]))
    try:
        from importlib.metadata import version
        info["version"] = version("hpkernel")
    except Exception:
        pass
    return info


def direct_line(z8, meta, path, system, F_solve, solve_prec, F_check, check_prec, bound=None, held_to_full=None,
                disc=None, ham=None, tc=None, commit="", extra=None):
    """one record of a converged direct solve for the tables (#1088's direct_s.jsonl): what was solved, Delta in eight
    parts, both residuals with their precisions, the bound, the discretization tails, Track C's value and +- at D, the
    state file's name and git blob, the code commit, the machine and the time"""
    import socket
    mob = float(meta.get("hmob", 0.0) or 0.0)
    rec = dict(D_str=meta["D_str"], form="S", system=system, M=int(meta["M"]), K=len(meta["nodes"]),
               nodes=list(meta["nodes"]), kc=int(meta["kc"]), ks=int(meta["ks"]), kt=int(meta.get("kt", 36)),
               taylor_steps=sum(len(g) - 1 for g in meta["segs"]), horizon=f"mob a={mob:g}" if mob else "u",
               Delta_parts=[float(np.asarray(q)[-1]) for q in z8], F_solve=F_solve, F_solve_precision=solve_prec,
               F_check=F_check, F_check_precision=check_prec, delta_bound_first_order=bound, held_to_full_dDelta=held_to_full,
               disc=disc, hamiltonian_check=ham, trackC=tc, state=os.path.basename(path), state_blob=git_blob(path),
               commit=commit or os.environ.get("HP_COMMIT", ""), machine=socket.gethostname(),
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), kernel=kernel_info())
    if extra:
        rec.update(extra)
    return rec


def top_harmonics(z8, M, K, at=None):
    """the largest |coefficient| of the grid's top two harmonics of each field of a form-S state (odd fields p1, p, m,
    m_h: M - 3 and M - 1; even fields c0, c: M - 2 and M), absolute and relative to the field's largest |value|, from
    all eight parts at 50 digits"""
    out, N = {}, at or M
    with mp.workdps(50):
        th = [mp.pi * j / M for j in range(M)]
        for nm, sl in groups_s(M, K).items():
            f = [sum(mp.mpf(float(np.asarray(q)[i])) for q in z8) for i in range(sl.start, sl.stop)]
            odd = nm in ("p1", "mh") or nm[-1] in "pm"
            hs = (N - 3, N - 1) if odd else (N - 2, N)
            top = max(abs(sum(f[j] * mp.expj(-h * th[j]) for j in range(M)) / M) for h in hs)
            out[nm] = (float(top), float(top / max(abs(v) for v in f)))
    return out


def disc_report(z8, meta, kw, mob, held, F0, gain):
    """Delta's discretization at a converged form-S state (#1088): the top harmonics (top_harmonics), and the change of
    the solved system's quad-double residual when the centre series runs to kc + 20, the horizon series to ks + 200,
    and every Taylor step is halved; gain times each change bounds its first-order effect on Delta. Bars, written before
    the numbers: every relative top harmonic and every change at most 1e-25."""
    from multidouble import qd_axpy
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    th = top_harmonics(z8, M, K)
    worst = max(th.items(), key=lambda kv: kv[1][1])
    rep = dict(top_harmonic_rel_max=worst[1][1], top_harmonic_field=worst[0],
               top_harmonics={k: v[1] for k, v in th.items()})
    z4 = [np.ascontiguousarray(z8[q]) for q in range(4)]
    F4 = [np.ascontiguousarray(np.asarray(f)) for f in F0[:4]]
    segs = meta["segs"]
    fine = [[g[0]] + [v for a, b in zip(g[:-1], g[1:]) for v in (0.5 * (a + b), b)] for g in segs]
    for nm, kc, ks, sg in (("kc+20", kw["kc"] + 20, meta["ks"], segs), ("ks+200", kw["kc"], meta["ks"] + 200, segs),
                           ("steps halved", kw["kc"], meta["ks"], fine)):
        t0 = time.time()
        sv = make_solver_s(D, M, nodes, segs=sg, mob=mob, **dict(kw, kc=kc, ks=ks))
        sv = HeldS(sv, M, K, held) if held is not None else sv
        Fv = sv.residual_s(z4)
        dF = float(np.abs(np.asarray(qd_axpy(-1.0, *F4, *[np.ascontiguousarray(np.asarray(f)) for f in Fv])[0])).max())
        rep[nm] = dict(dF=dF, dDelta_bound=gain * dF, s=round(time.time() - t0, 1))
    over = ([f"theta (M {M}): top harmonic {rep['top_harmonic_rel_max']:.1e}"] if rep["top_harmonic_rel_max"] > 1e-25
            else []) + [f"{k}: {rep[k]['dF']:.1e}" for k in ("kc+20", "ks+200", "steps halved") if rep[k]["dF"] > 1e-25]
    rep["over_bar"] = over
    rep["verdict"] = "negligible" if not over else "over the 1e-25 bar: " + ", ".join(over)
    print(f"  discretization (bars 1e-25): top harmonic {rep['top_harmonic_rel_max']:.1e} relative ({worst[0]}); "
          + "; ".join(f"{k}: |dF| {rep[k]['dF']:.1e}, gain |dF| {rep[k]['dDelta_bound']:.1e}"
                      for k in ("kc+20", "ks+200", "steps halved")) + f": {rep['verdict']}", flush=True)
    return rep


def blocks_s(F, M, K):
    """max |F| per block of form S's rows (centre, segments, horizon; then the phase row)"""
    v = np.asarray(F[0]) + np.asarray(F[1])
    return [float(np.abs(v[b * 3 * M:(b + 1) * 3 * M]).max()) for b in range(K + 1)] + [float(abs(v[-1]))]


def newton_dd(s, z, tol=1e-28, it_max=12, halvings=8, verbose=True, mutate=0):
    """Newton in double-double on form S from z (hi, lo): step from newton_s, halved while max |F| does not fall"""
    zh, zl = (np.ascontiguousarray(np.asarray(p, dtype=float)) for p in z)
    F = s.residual_s([zh, zl], mutate)
    nF = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
    hist = [dict(it=0, F=nF)]
    for it in range(it_max):
        if nF <= tol:
            break
        t0 = time.time()
        d, _, pmin, pmax = s.newton_s([zh, zl], mutate)
        dh, dl = np.asarray(d[0]), np.asarray(d[1])
        lam, acc = 1.0, False
        for _ in range(halvings + 1):
            th, tl = dd_add(zh, zl, lam * dh, lam * dl)
            th, tl = np.ascontiguousarray(th), np.ascontiguousarray(tl)
            try:
                Ft = s.residual_s([th, tl], mutate)
                nt = float(np.abs(np.asarray(Ft[0]) + np.asarray(Ft[1])).max())
            except BaseException as e:          # a trial whose slaving LU is not finite (pyo3's PanicException)
                if isinstance(e, KeyboardInterrupt):
                    raise
                nt = float("nan")
            if np.isfinite(nt) and nt < nF:
                acc = True
                break
            lam *= 0.5
        rec = dict(it=it + 1, F=nt if acc else nF, dz=float(np.abs(dh).max()), dDelta=float(dh[-1]), lam=lam if acc else 0.0,
                   pmin=pmin, pmax=pmax, s=round(time.time() - t0, 1))
        hist.append(rec)
        if verbose:
            print(f"    it {it + 1}: |F| {nF:.3e} -> {rec['F']:.3e}, |dz| {rec['dz']:.2e}, dDelta {rec['dDelta']:+.3e}, "
                  f"lam {rec['lam']:g}, pivots {pmin:.1e}..{pmax:.1e}, {rec['s']} s", flush=True)
        if not acc:
            break
        zh, zl, nF = th, tl, nt
    return (zh, zl), nF <= tol, hist


def delta_csv(D, path=os.path.join(HERE, "data", "delta_all.csv")):
    """(Delta, err, kind) of delta_all.csv's row at D (within 1e-6), or None"""
    import csv
    for r in csv.DictReader(open(path)):
        if abs(float(r["D"]) - D) < 1e-6:
            with mp.workdps(40):
                return dd_parts.total(r, dd_parts.DD), float(r["err"]), r["kind"]     # the parts are repr() of f64
    return None


def opts(argv, d):
    o, pos = dict(d), []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--"):
            k = a[2:]
            if "=" in k:
                k, v = k.split("=", 1)
            else:
                v, i = argv[i + 1], i + 1
            o[k] = v
        else:
            pos.append(a)
        i += 1
    return pos, o


def cmd_check(argv):
    pos, o = opts(argv, dict(kfreeze="none", plan_tol="1e-32", it_max="12", tol="1e-28", threads="2", mutate="none", out=""))
    worst = 0.0
    for path in pos:
        zh, zl, meta = load(path)
        M, nodes = int(meta["M"]), list(meta["nodes"])
        K = len(nodes)
        with mp.workdps(60):
            D = mp.mpf(meta.get("D_str", repr(meta["D"])))
        Dn = D
        mut = 51 if o["mutate"] == "flux" else 0
        kf = None if o["kfreeze"] == "none" else int(o["kfreeze"])
        sa = make_solver(D, M, nodes=nodes, kt=meta.get("kt", 36), kc=meta.get("kc", 40), ks=meta.get("ks", 120),
                         threads=int(o["threads"]), kfreeze=kf)
        segs = sa.plan(zh, zl, float(o["plan_tol"]), 0.05)
        sa.set_segs(segs)
        Fa = sa.residual(zh, zl)
        nFa = float(np.abs(np.asarray(Fa[0]) + np.asarray(Fa[1])).max())
        s = make_solver_s(Dn, M, nodes, kt=meta.get("kt", 36), kc=meta.get("kc", 40), ks=meta.get("ks", 120),
                          threads=int(o["threads"]), kfreeze=kf, segs=segs)
        z = a_to_s([zh, zl], M, K)
        t0 = time.time()
        F = s.residual_s(z, mut)
        nF = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
        print(f"{os.path.basename(path)}: D {float(D):.6g}, M {M}, K {K}, ks {meta.get('ks')}, kfreeze {kf}, "
              f"{sum(len(g) - 1 for g in segs)} steps; form A |F| {nFa:.2e}; form S at the form-A state |F| {nF:.2e} "
              f"(blocks {' '.join(f'{b:.1e}' for b in blocks_s(F, M, K))}), {time.time() - t0:.1f} s", flush=True)
        zs, conv, hist = newton_dd(s, z, float(o["tol"]), int(o["it_max"]), mutate=mut)
        with mp.workdps(60):
            dA = mp.mpf(float(zh[-1])) + mp.mpf(float(zl[-1]))
            dS = mp.mpf(float(zs[0][-1])) + mp.mpf(float(zs[1][-1]))
            row = delta_csv(float(D))
            diff = dS - dA
            dcsv = dS - row[0] if row else None
        worst = max(worst, abs(float(diff)))
        print(f"  {'converged' if conv else 'NOT converged'} in {len(hist) - 1} steps: Delta_S {mp.nstr(dS, 20)}, "
              f"Delta_S - Delta_A {mp.nstr(diff, 3)}"
              + (f", - delta_all ({row[2]}, err {row[1]:.1e}) {mp.nstr(dcsv, 3)}" if row else ""), flush=True)
        if o.get("out") and conv:
            from octo_corrector import save_o
            out = os.path.join(o["out"], f"s_D{float(D):.4f}.npz")
            zero = np.zeros(len(zs[0]))
            save_o(out, list(zs) + [zero] * 6, dict(meta, form="S", segs=[list(map(float, g)) for g in segs], kfreeze=kf,
                                                  source=path, parts=2))
            print(f"  saved {out}", flush=True)
    return 0


def cmd_planted(argv):
    """a converged form-S state (form_s.py check --out) with every unknown but Delta moved by rel (relative, smooth in
    tau, a random sign per field block, seed), solved again by newton_dd. Pass: converged and Delta within --pass of the state's.
    --mutate step (each Newton step taken with its sign flipped) must fail."""
    from octo_corrector import load_o
    pos, o = opts(argv, dict(rel="1e-8", seed="1", tol="1e-28", it_max="12", threads="2", mutate="none", **{"pass": "1e-26"}))
    ok_all = True
    for path in pos:
        z8, meta = load_o(path)
        M, nodes = int(meta["M"]), list(meta["nodes"])
        with mp.workdps(60):
            D = mp.mpf(meta.get("D_str", repr(meta["D"])))
        s = make_solver_s(D, M, nodes, kt=meta.get("kt", 36), kc=meta.get("kc", 40), ks=meta.get("ks", 120),
                          threads=int(o["threads"]), kfreeze=meta.get("kfreeze"), segs=meta["segs"])
        zh, zl = np.array(z8[0]), np.array(z8[1])
        # a smooth relative move: each field block times rel (1 + cos(2 theta) / 2) with a random sign per block (pi-periodic,
        # so that odd fields stay odd and even ones even); a move with
        # every harmonic would also move p1's highest harmonics, which the full system barely fixes (its junk floor)
        rng = np.random.default_rng(int(o["seed"]))
        th = np.pi * np.arange(M) / M
        nb = (len(zh) - 1) // M
        r = np.concatenate([float(o["rel"]) * rng.choice([-1, 1]) * (1 + 0.5 * np.cos(2 * th)) for _ in range(nb)] + [np.zeros(1)])
        ph, pl = dd_add(zh, zl, zh * r, np.zeros(len(zh)))
        if o["mutate"] == "step":
            zt, conv, hist = newton_dd_flip(s, (ph, pl), float(o["tol"]), int(o["it_max"]))
        else:
            zt, conv, hist = newton_dd(s, (ph, pl), float(o["tol"]), int(o["it_max"]))
        with mp.workdps(60):
            d = (mp.mpf(float(zt[0][-1])) + mp.mpf(float(zt[1][-1]))) - (mp.mpf(float(zh[-1])) + mp.mpf(float(zl[-1])))
        ok = conv and abs(d) <= mp.mpf(o["pass"])
        ok_all = ok_all and ok
        print(f"{os.path.basename(path)}: moved by {o['rel']}; {'converged' if conv else 'NOT converged'} in {len(hist) - 1}; "
              f"Delta - the state's {mp.nstr(d, 3)}: {'PASS' if ok else 'FAIL'}{' (--mutate step)' if o['mutate'] == 'step' else ''}",
              flush=True)
    return 0 if ok_all else 1


def newton_dd_flip(s, z, tol, it_max):
    """newton_dd with every step's sign flipped (planted's control)"""
    zh, zl = (np.ascontiguousarray(np.asarray(p, dtype=float)) for p in z)
    hist = [dict(it=0)]
    for it in range(it_max):
        d, _, _, _ = s.newton_s([zh, zl])
        th, tl = dd_add(zh, zl, -np.asarray(d[0]), -np.asarray(d[1]))
        zh, zl = np.ascontiguousarray(th), np.ascontiguousarray(tl)
        hist.append(dict(it=it + 1))
    F = s.residual_s([zh, zl])
    return (zh, zl), float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max()) <= tol, hist


def weakest(solve, L, w, iters, w2, seed=0):
    """the w weakest right singular values of J from solve(v, transpose) = J^-1 v or J^-T v (leading part): subspace
    iteration on (J^T J)^-1 with Rayleigh-Ritz, then w2 more on the complement of those the f64 Rayleigh-Ritz resolves
    (eigenvalues above 1e-12 of the largest), deflated. Returns [(sigma, vector)], weakest first."""
    rng = np.random.default_rng(seed)

    def apply(v):
        return solve(solve(v, True), False)

    def rr(V, Vd=None):
        W = np.column_stack([apply(V[:, j]) for j in range(V.shape[1])])
        if Vd is not None:
            W = W - Vd @ (Vd.T @ W)
        H = V.T @ W
        ev, U = np.linalg.eigh((H + H.T) / 2)
        return ev, V @ U

    V = np.linalg.qr(rng.standard_normal((L, w)))[0]
    for _ in range(iters):
        V = np.linalg.qr(np.column_stack([apply(V[:, j]) for j in range(w)]))[0]
    ev, X = rr(V)
    keep = ev > 1e-12 * ev.max()
    out = [(1 / np.sqrt(e), X[:, j]) for j, e in enumerate(ev) if keep[j]]
    if w2:
        Vd = np.linalg.qr(X[:, keep])[0]
        V2 = np.linalg.qr(rng.standard_normal((L, w2)))[0]
        for _ in range(iters + 2):
            V2 = V2 - Vd @ (Vd.T @ V2)
            V2 = np.column_stack([apply(V2[:, j]) for j in range(w2)])
            V2 = np.linalg.qr(V2 - Vd @ (Vd.T @ V2))[0]
        ev2, X2 = rr(V2, Vd)
        out += [(1 / np.sqrt(e), X2[:, j]) for j, e in enumerate(ev2) if e > 0]
    out.sort(key=lambda t: t[0])
    return out


def cmd_cond(argv):
    """the conditioning of form A and form S at the same state, layout, orders and plan (module docstring)"""
    from octo_corrector import load_o, o8
    from pinning import band_coeffs
    pos, o = opts(argv, dict(kfreeze="13", plan_tol="1e-32", threads="2", w="10", w2="4", iters="6", forms="A,S",
                             segs="state", ks="state"))
    for path in pos:
        z8, meta = load_o(path)
        M, nodes = int(meta["M"]), list(meta["nodes"])
        K = len(nodes)
        with mp.workdps(60):
            D = mp.mpf(meta.get("D_str", repr(meta["D"])))
        kf = None if o["kfreeze"] == "none" else int(o["kfreeze"])
        ks_c = meta.get("ks", 120) if o["ks"] == "state" else int(o["ks"])
        kw = dict(kt=meta.get("kt", 36), kc=meta.get("kc", 40), ks=ks_c, threads=int(o["threads"]), kfreeze=kf)
        sa = make_solver(D, M, nodes=nodes, **kw)
        segs = meta["segs"] if (o["segs"] == "state" and meta.get("segs")) else sa.plan(z8[0], z8[1], float(o["plan_tol"]), 0.05)
        sa.set_segs(segs)
        print(f"{os.path.basename(path)}: D {float(D):.6g}, M {M}, K {K}, kt {kw['kt']}, kc {kw['kc']}, ks {kw['ks']}, "
              f"kfreeze {kf}, {sum(len(g) - 1 for g in segs)} Taylor steps", flush=True)
        for form in o["forms"].split(","):
            t0 = time.time()
            if form == "A":
                s, z, L = sa, o8(z8), sa.size
                d, Fh, Fl, pmin, pmax = s.newton_o(list(z))
                Fv = np.asarray(Fh) + np.asarray(Fl)
            else:
                s = make_solver_s(D, M, nodes, segs=segs, **kw)
                z, L = a_to_s(list(z8), M, K), s.size_s
                d, F, pmin, pmax = s.newton_s(z)
                Fv = np.asarray(F[0]) + np.asarray(F[1])
            t_lu = time.time() - t0
            zero = np.zeros(L)

            def solve(v, tr, s=s):
                return np.asarray(s.olu_solve([np.ascontiguousarray(v)] + [zero] * 7, tr)[0])
            eD = np.zeros(L)
            eD[-1] = 1.0
            g = solve(eD, True)
            ws = weakest(solve, L, int(o["w"]), int(o["iters"]), int(o["w2"]))
            print(f"  form {form}: L {L}, octo-double LU {t_lu:.0f} s, max|F| {np.abs(Fv).max():.2e}, pivots {pmin:.3e} .. "
                  f"{pmax:.3e} (ratio {pmax / pmin:.2e}); Delta's gain sum|dDelta/dF| {np.abs(g).sum():.3e} "
                  f"(max {np.abs(g).max():.2e}); first-order dDelta {-(g @ Fv):.3e}", flush=True)
            for sig, x in ws[:int(o["w"]) + int(o["w2"])]:
                co = band_coeffs(x[:M], np.zeros(M), M, list(range(1, 32, 2)))
                amps = [abs(a) + abs(b) for a, b in co]
                k = 2 * int(np.argmax(amps)) + 1
                hz = x[2 * M + (4 if form == "A" else 3) * M * K:-1]
                print(f"    sigma {sig:.3e}  |Delta comp| {abs(x[-1]):.2e}  p1 part {np.linalg.norm(x[:M]):.2e} "
                      f"(harmonic {k})  horizon data {np.linalg.norm(hz):.2e}", flush=True)
    return 0


def junk_basis(s, L, w, iters=6, delta_max=1e-2):
    """the w weakest right singular directions of the last newton_s LU whose Delta component is below delta_max
    (weakest(), f64), orthonormal, with their sigmas and those of the weak ones kept"""
    zero = np.zeros(L)

    def solve(v, tr):
        return np.asarray(s.olu_solve([np.ascontiguousarray(v)] + [zero] * 7, tr)[0])
    ws = weakest(solve, L, w, iters, 0)
    junk = [(sg, x) for sg, x in ws if abs(x[-1]) < delta_max]
    kept = [(sg, x) for sg, x in ws if abs(x[-1]) >= delta_max]
    V = np.linalg.qr(np.column_stack([x for _, x in junk]))[0] if junk else np.zeros((L, 0))
    junk_basis.kept = kept
    return V, [sg for sg, _ in junk], [sg for sg, _ in kept]


def ls_solve(s, z8, w, outer_it, inner_it, halvings, tol_dz, log=None, verbose=True, delta_tol=1e-30):
    """A Lyapunov-Schmidt split of Newton's method on form S: inner solves with the w weakest right singular directions
    all frozen (newton_o_s, junk_w w, delta_max 2: the strong equations solved with those coordinates fixed), then one
    step along the weak directions that carry Delta (|Delta component| >= 1e-2) only: the full Newton step at the inner
    solution projected on them, the junk directions (no Delta) staying frozen. Repeated until that step moves Delta by
    less than delta_tol. Returns (z8, converged, outer records)."""
    from multidouble import od_axpy
    from octo_corrector import delta_digits, o8
    z8 = o8(z8)
    L = len(z8[0])
    zero8 = np.zeros(L)
    outs = []
    conv = False
    for outer in range(outer_it):
        t0 = time.time()
        z8, _, recs = newton_o_s(s, z8, 0.0, inner_it, halvings, log, junk_w=w, tol_dz=tol_dz, delta_max=2.0, verbose=verbose)
        d, F, pmin, pmax = s.newton_s(list(z8))
        nF = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
        junk_basis(s, L, w)
        kept = junk_basis.kept
        dv = np.asarray(d[0]) + np.asarray(d[1])
        if kept:
            Vd = np.linalg.qr(np.column_stack([x for _, x in kept]))[0]
            c = Vd @ (Vd.T @ dv)
        else:
            c = np.zeros(L)
        z8 = o8(od_axpy(1.0, np.ascontiguousarray(c), *([zero8] * 7), *z8))
        F2 = s.residual_s(list(z8))
        rec = dict(outer=outer, inner_steps=len(recs), F_inner=nF, weak_kept=[float(sg) for sg, _ in kept],
                   step=float(np.abs(c).max()), dDelta=float(c[-1]), F_after=float(np.abs(np.asarray(F2[0]) + np.asarray(F2[1])).max()),
                   Delta=delta_digits(z8, 40), s=round(time.time() - t0, 1),
                   utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        outs.append(rec)
        if log:
            with open(log, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
        if verbose:
            print(f"  outer {outer}: inner {len(recs)} steps to |F| {nF:.2e}; weak Delta directions "
                  f"{', '.join(f'{x:.1e}' for x in rec['weak_kept'])}; step {rec['step']:.2e}, dDelta {rec['dDelta']:+.3e}, "
                  f"|F| after {rec['F_after']:.2e}; Delta {rec['Delta']} ({rec['s']} s)", flush=True)
        if abs(rec["dDelta"]) < delta_tol:
            conv = True
            break
    return z8, conv, outs


def base_solver(s):
    """the hpkernel solver under HeldS and MutS wrappers, and the wrappers' mutate code"""
    mu = getattr(s, "mu", 0)
    while hasattr(s, "s"):
        s = s.s
    return s, mu


def qj_step(s, z8, F, gain=False, jscale=1.0, parts=4, jstore=None, reuse=False, solve="dd"):
    """the Newton step -J^-1 F with J form S's quad-double Jacobian at z8's leading four parts (jacobian_s at 4 parts)
    and F the octo-double residual's leading two parts, solved by multidouble's dd_solve (LU with partial pivoting in
    double-double); eight parts, the last six zero. At D 300 it converges as the octo-double Newton to 3e-44 in three
    steps at about 1/5 of its cost (the coordinator's mixed2.py, I1088-dh370/mixed2/). gain: also Delta's gain
    sum |J^-T e_Delta| from the same J (Delta's first-order error is at most gain max |F|); returns (step, gain) then.
    jscale multiplies J for the step only (the control: 1.01 turns Newton linear). parts 2: the double-double Jacobian
    instead (with the Moebius horizon it converges step for step as the quad-double one at D 300, the coordinator's run
    4 in I1088-dh370-mixed2/). jstore (a dict): each J formed is kept there with its gain (and passed to
    jstore["save"] when set); reuse: the step takes the kept J instead (a chord step, one residual and one solve).
    solve "qd": the quad-double Jacobian factored and solved in quad-double (multidouble's QDLu, kept in jstore["Jq"]),
    with F's leading four parts: a dd solve's rounding of J (2^-104 times cond J) is what stalled D 2000's h13 inner
    solves with the quad-double Jacobian (I1088-dh610/rls2000c); four parts of the step, the rest zero."""
    from multidouble import dd_solve
    L = len(z8[0])
    if solve == "qd":
        from multidouble import QDLu
        if reuse and jstore is not None and "Jq" in jstore:
            lu, gv = jstore["Jq"], jstore["gain"]
        else:
            base, mu = base_solver(s)
            J = base.jacobian_s([np.ascontiguousarray(z8[q]) for q in range(4)], mu)
            lu = QDLu(*[np.ascontiguousarray(np.asarray(J[q]) * jscale) for q in range(4)])
            eD = np.zeros(L)
            eD[-1] = 1.0
            g = np.asarray(dd_solve(np.ascontiguousarray(np.asarray(J[0]).T), np.ascontiguousarray(np.asarray(J[1]).T),
                                    eD, np.zeros(L))[0])
            gv = float(np.abs(g).sum())
            if jstore is not None:
                jstore.update(Jq=lu, gain=gv)
        x = lu.solve(*[np.ascontiguousarray(-np.asarray(F[q])) if q < len(F) else np.zeros(L) for q in range(4)])
        d = [np.asarray(x[q]) for q in range(4)] + [np.zeros(L) for _ in range(4)]
        return (d, gv) if gain else d
    if reuse and jstore is not None and "J" in jstore:
        Jh, Jl = jstore["J"]
        gv = jstore["gain"]
    else:
        base, mu = base_solver(s)
        J = base.jacobian_s([np.ascontiguousarray(z8[q]) for q in range(parts)], mu)
        Jh, Jl = np.asarray(J[0]), np.asarray(J[1])
        eD = np.zeros(L)
        eD[-1] = 1.0
        g = np.asarray(dd_solve(np.ascontiguousarray(Jh.T), np.ascontiguousarray(Jl.T), eD, np.zeros(L))[0])
        gv = float(np.abs(g).sum())
        if jstore is not None:
            jstore.update(J=(Jh, Jl), gain=gv)
            if jstore.get("save"):
                jstore["save"](Jh, Jl, gv)
    dh, dl = dd_solve(np.ascontiguousarray(Jh * jscale), np.ascontiguousarray(Jl * jscale),
                      np.ascontiguousarray(-np.asarray(F[0])), np.ascontiguousarray(-np.asarray(F[1])))
    d = [np.asarray(dh), np.asarray(dl)] + [np.zeros(L) for _ in range(6)]
    return (d, gv) if gain else d


def newton_o_s(s, z8, tol, it_max, halvings, log=None, mutate="none", verbose=True, info=None, junk_w=0, tol_dz=1e-45,
               delta_max=1e-2, jac="od", delta_tol=0.0, jscale=1.0, res="od", floor_cut=10.0, on_step=None,
               jstore=None, chord=False, step_s=None, floor_dz=1e-12, own=False):
    """Newton in octo-double on form S from the eight-part z8: newton_s's step (jac "od") or qj_step's (jac "qd": the
    quad-double Jacobian, a double-double solve, the octo-double residual), halved while max |F| does not fall;
    delta_tol > 0 (jac "qd"): converged also when Delta's first-order error bound, gain max |F| with gain = sum
    |J^-T e_Delta| from the step's Jacobian, is at most delta_tol (tol stays a floor); each record carries gain and
    gain |F|. jscale scales the step's J (the control); jac "dd": qj_step with the double-double Jacobian; res "dd":
    the residual in double-double (the state's leading two parts), whose floor is near 1e-29;
    one record per step to log (jsonl); returns (z8, converged, records). junk_w > 0: the step's components along the
    weakest junk_w right singular directions with no Delta content (junk_basis, formed at each LU) are removed, so
    those coordinates stay where they are; a trial is then accepted when its max |F| or its own projected correction
    falls, and the iteration ends converged when the projected correction is below tol_dz (the residual left is the
    frozen directions'). res "qd": the residual in quad-double (leading four parts). Floor stop: the iteration ends,
    not converged, at the first accepted step that cuts max |F| (junk_w > 0: the projected correction) by less than
    floor_cut, with floor=True and the bound reached in its record (newton_ladder then moves to the next precision);
    floor_cut 0 turns it off. A floor's step is also at most floor_dz (1e-12) in max |dz|: D 360's held jump from a
    1/n guess took a full step of 1e-4 at |F| 5e-9 that cut |F| only 1.25x, far above the double-double floor. on_step(z8, rec) runs after each accepted step (the caller's state save).
    jstore (jac "dd"/"qd"): the Jacobians formed are kept there (qj_step); chord: a step takes the kept one when there
    is one (a chord step: one residual and one solve), and a chord step that cuts max |F| by less than floor_cut, or is
    rejected, re-forms J for the next step instead of stopping (only a step with a fresh J stops at the floor).
    own (jac "dd"/"qd"/"qq"): a trial of a fresh-J step above floor_dz whose max |F| does not fall is also accepted when
    its own Newton correction is at most (1 - lam/2) dz. A weak direction needs it: the trial's |F| is then the step's
    quadratic error, far above the residual left (D 1291's third solution: |F| 1.2e-10, step 1.3e-3, trial 2.1e-7).
    The correction and its J serve the next step. Convergence is still judged by |F| alone.
    step_s: {"fresh": s, "chord": s}, each step's start and predicted end are printed from the last step of its kind
    (the dict is updated, so a ladder's stages share it; the caller may seed it with estimates)."""
    from multidouble import od_axpy
    from octo_corrector import delta_digits, o8
    z8 = o8(z8)
    step_s = {} if step_s is None else step_s
    L = len(z8[0])
    npart = {"dd": 2, "qd": 4, "od": 8}[res]

    def resid(z):
        return s.residual_s([np.ascontiguousarray(z[q]) for q in range(npart)])
    F = resid(z8)
    nF = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
    recs = []
    if verbose:
        print(f"  start: max |F| {nF:.3e}, Delta {delta_digits(z8, 40)}", flush=True)
    conv = nF <= tol
    zero8 = np.zeros(L)
    gain = float("nan")

    def proj(d, V):
        if V is None or V.shape[1] == 0:
            return d
        c = V @ (V.T @ (np.asarray(d[0]) + np.asarray(d[1])))
        return o8(od_axpy(-1.0, np.ascontiguousarray(c), *([zero8] * 7), *o8(d)))
    st = None
    dz_prev = 0.0
    reform = False
    for it in range(it_max):
        if conv:
            break
        t0 = time.time()
        stale = False
        if st is None and jac in ("qd", "dd", "qq"):
            stale = bool(chord and not reform and jstore is not None and ("Jq" if jac == "qq" else "J") in jstore)
        if verbose:
            # the step's predicted end: the last step of the same kind (chord or fresh J), else the caller's estimate
            est = (step_s or {}).get("chord" if stale else "fresh")
            print(f"  it {it}{' (chord)' if stale else ''} starts {time.strftime('%H:%M:%S', time.gmtime(t0))} UTC"
                  + (f", predicted end {time.strftime('%H:%M', time.gmtime(t0 + est))} UTC ({est:.0f} s)" if est else ""),
                  flush=True)
        if st is None and jac in ("qd", "dd", "qq"):
            # jac "qq": the quad-double Jacobian solved in quad-double
            d, gain = qj_step(s, z8, F, gain=True, jscale=jscale, parts=2 if jac == "dd" else 4, jstore=jstore,
                              reuse=stale, solve="qd" if jac == "qq" else "dd")
            reform = False
            pmin, pmax, V = float("nan"), float("nan"), None
        elif st is None:
            d, _, pmin, pmax = s.newton_s(list(z8))
            V, sj, sk = junk_basis(s, L, junk_w, delta_max=delta_max) if junk_w else (None, [], [])
            if junk_w and verbose:
                print(f"    {V.shape[1]} junk directions frozen (sigma {min(sj) if sj else 0:.1e}..{max(sj) if sj else 0:.1e}), "
                      f"weak ones with Delta content kept: {', '.join(f'{x:.1e}' for x in sk)}", flush=True)
            d = proj(o8(d), V)
        else:
            d, pmin, pmax, V = st
            gain = gain_own if own else gain
        st = None
        t_lu = time.time() - t0
        sign = -1.0 if mutate == "step" else 1.0
        dz = float(np.abs(np.asarray(d[0])).max())
        dD = float(np.asarray(d[0])[-1])
        if junk_w and dz < tol_dz:
            conv = True
            recs.append(dict(it=it, F=nF, dz=dz, junk_floor=True))
            if verbose:
                print(f"  it {it}: projected correction {dz:.2e} below {tol_dz:.0e}: converged at the frozen directions' "
                      f"residual |F| {nF:.2e}", flush=True)
            break
        lam, acc, trials = 1.0, False, []
        for _ in range(halvings + 1):
            zt = o8(od_axpy(sign * lam, *d, *z8))
            try:
                Ft = resid(zt)
                nt = float(np.abs(np.asarray(Ft[0]) + np.asarray(Ft[1])).max())
            except BaseException as e:  # a trial whose slaving or horizon LU fails (hp panics on a NaN pivot)
                if isinstance(e, KeyboardInterrupt):
                    raise
                Ft, nt = None, float("inf")
            tr = dict(lam=lam, F=nt)
            if np.isfinite(nt) and nt < nF:
                acc = True
            elif junk_w and np.isfinite(nt):
                # the frozen directions' residual need not fall: judge the trial by its own projected correction
                dt, _, pt0, pt1 = s.newton_s(list(zt))
                Vt, _, _ = junk_basis(s, L, junk_w, delta_max=delta_max)
                dtp = proj(o8(dt), Vt)
                dzt = float(np.abs(np.asarray(dtp[0])).max())
                tr["dz_own"] = dzt
                if dzt < dz:
                    acc = True
                    st = (dtp, pt0, pt1, Vt)
            elif own and jac != "od" and not stale and np.isfinite(nt) and dz > floor_dz:
                js = {}
                dt, gain_own = qj_step(s, zt, Ft, gain=True, jscale=jscale, parts=2 if jac == "dd" else 4, jstore=js,
                                       solve="qd" if jac == "qq" else "dd")
                dzt = float(np.abs(np.asarray(dt[0])).max())
                tr["dz_own"] = dzt
                if dzt <= (1 - lam / 2) * dz:
                    acc = True
                    st = (dt, float("nan"), float("nan"), None)
                    if jstore is not None:
                        jstore.update(js)
            trials.append(tr)
            if acc:
                break
            lam *= 0.5
        rec = dict(it=it, F=nF, dz=dz, dDelta=dD, pmin=pmin, pmax=pmax, lu_s=round(t_lu, 1), trials=trials, accepted=acc,
                   s=round(time.time() - t0, 1))
        step_s["chord" if stale else "fresh"] = rec["s"]
        if acc:
            z8, nF, F = zt, nt, Ft
            conv = nF <= tol or (jac != "od" and delta_tol > 0 and gain * nF <= delta_tol)
        if jac != "od":
            rec.update(gain=gain, bound=gain * nF)
        rec.update(F_new=nF, Delta=delta_digits(z8, 40), utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        recs.append(rec)
        cut = (dz_prev / dz if junk_w else rec["F"] / nF) if acc else float("nan")
        # junk_w > 0: the first step has no earlier correction to compare with
        # a floor is a full step that gains little; a damped step (lam < 1, far from the solution: D 360's inner solve
        # from a guess, I1098-mac-a/cont360) is not one
        slow = bool(acc and floor_cut > 0 and np.isfinite(cut) and cut < floor_cut and lam == 1.0)
        floor = bool(slow and not conv and (dz_prev > 0 or not junk_w) and (junk_w or dz <= floor_dz))
        # a chord step that gains little or is rejected: the kept J is too old, so the next step forms a fresh one
        reform = bool(stale and not conv and (slow or not acc))
        rec.update(res=res, cut=cut, floor=floor and not reform, chord=stale, reform=reform)
        dz_prev = dz
        if log:
            with open(log, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
        if verbose:
            tail = (f"Delta's gain {gain:.2e}, gain |F| {gain * nF:.2e}" if jac != "od" else
                    f"pivots {pmin:.1e}..{pmax:.1e}")
            print(f"  it {it}{' (chord)' if stale else ''}: |F| {rec['F']:.3e} -> {nF:.3e}, |dz| {dz:.2e}, dDelta {dD:+.3e}, "
                  f"lam {lam if acc else 0:g}, {tail}, {rec['s']} s (J and solves {t_lu:.0f} s), Delta {rec['Delta']}",
                  flush=True)
        if acc and on_step is not None:
            on_step(z8, rec)
        if reform:
            if verbose:
                print(f"  chord step {'cut max |F| by ' + format(cut, '.2f') + 'x' if acc else 'rejected'}: the next step "
                      f"forms the Jacobian again", flush=True)
            continue
        if floor:
            if verbose:
                bnd = f", Delta's first-order bound {gain * nF:.2e}" if jac != "od" else ""
                print(f"  floor stop ({res} residual): the step cut max |F| by {cut:.2f}x (< {floor_cut:g}x); floor "
                      f"{nF:.3e}{bnd}", flush=True)
            break
        if not acc:
            break
    return z8, conv, recs


def newton_ladder(s, z8, tol, ladder, it_max, it_hi, halvings, log=None, verbose=True, delta_tol=0.0, jac="dd",
                  on_step=None, floor_cut=10.0, chord=True, jstore=None, chord0=False, step_s=None, own=False):
    """newton_o_s with the residual's precision raised when a stage ends unconverged (a floor stop, a rejected step,
    which is the floor's other face, or the stage's step cap): ladder lists the precisions ("dd", "qd", "od"); the
    first stage runs up to it_max steps and each later one up to it_hi. The run ends converged (tol or Delta's bound
    delta_tol met) or with its last stage. Returns (z8, converged, records), each record tagged with its stage's res.
    chord: the stages after the first take chord steps with the last Jacobian formed (jstore, shared by the stages;
    chord0: the first stage too, for a jstore loaded from a saved J)."""
    recs = []
    conv = False
    jstore = {} if jstore is None else jstore
    step_s = {} if step_s is None else step_s
    for i, res in enumerate(ladder):
        ch = bool(chord and (i > 0 or chord0))
        if verbose:
            print(f"  ladder stage {i}: {res} residual, at most {it_max if i == 0 else it_hi} steps"
                  f"{', chord steps with the last Jacobian' if ch else ''}", flush=True)
        z8, conv, r = newton_o_s(s, z8, tol, it_max if i == 0 else it_hi, halvings, log, verbose=verbose, jac=jac,
                                 delta_tol=delta_tol, res=res, floor_cut=floor_cut, on_step=on_step, jstore=jstore,
                                 chord=ch, step_s=step_s, own=own)
        recs += r
        if conv:
            break
    return z8, conv, recs


def cmd_jump(argv):
    import glob
    import jump
    from octo_corrector import delta_digits, load_o, o8, save_o
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(D="250", states="", Dmin="0", Dmax="1e9", deg="3", kfreeze="13", plan_tol="1e-40", hmax="0.05",
                             ks="sigma", kc="146", threads="2", delta="series", tol="1e-40", it_max="16", halvings="8",
                             mutate="none", junk="0", tol_dz="1e-45", ls="0", outer="8", held="0", mob="0",
                             states_s="", jac="auto", delta_tol="1e-15", jscale="1", ham="1", segs_from="", held_from="",
                             res="auto", check="auto", disc="auto", tc="", commit="", it_hi="2",
                             cols_in_flight="0", own="0", fit="o8"))
    set_cols_in_flight(o["cols_in_flight"])
    mob = float(o["mob"])
    # with the Moebius horizon a double-double Jacobian and residual suffice for the held solve (then one octo-double
    # residual checks it); with u the quad-double Jacobian and the octo-double residual
    if o["jac"] == "auto":
        o["jac"] = "dd" if mob else "qd"
    if o["res"] == "auto":
        o["res"] = "dd" if mob else "od"
    # the end state's check: one residual in other arithmetic than the solve's (quad-double after a double-double
    # solve); the discretization report with the Moebius horizon
    check_auto = o["check"] == "auto"
    if check_auto:
        o["check"] = "qd" if o["res"] == "dd" else "od"
    if o["disc"] == "auto":
        o["disc"] = "1" if mob else "0"
    outdir = pos[0]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "jump_s.jsonl")
    require_raw(log, allow=allow)
    # form A states (--states, D in Dmin .. Dmax) and form S states (--states_s, all), fitted together in form S's layout
    rows = []
    for key, form in (("states", "A"), ("states_s", "S")):
        paths = sorted(set(p for g in o[key].split(",") if g for p in glob.glob(g)))
        for p in paths:
            z, m = load_o(p)
            if form == "S" or float(o["Dmin"]) <= m["D"] <= float(o["Dmax"]):
                rows.append((m["D"], z, m, form))
    rows.sort(key=lambda r: r[0])
    m0 = rows[-1][2]
    M, nodes = int(m0["M"]), list(m0["nodes"])
    K = len(nodes)
    Ds = np.array([r[0] for r in rows])

    def as_s(r):
        v = sum(np.asarray(p) for p in r[1][:2])
        return a_to_s([v], M, K)[0] if r[3] == "A" else v
    Y = np.array([scale_s(as_s(r), r[0], M, K) for r in rows])
    print(f"  states: {sum(r[3] == 'A' for r in rows)} form A, {sum(r[3] == 'S' for r in rows)} form S "
          f"(D {', '.join(format(r[0], 'g') for r in rows if r[3] == 'S')})", flush=True)
    with mp.workdps(60):
        Dt = mp.mpf(o["D"])
    deg = int(o["deg"])
    t = 1.0 / (Ds - 2.0)
    tt = 1.0 / (float(Dt) - 2.0)
    c = np.polyfit(t, Y, deg)
    y = np.array([np.polyval(c[:, j], tt) for j in range(Y.shape[1])])
    c1 = np.polyfit(t, Y, max(deg - 1, 0))
    y1 = np.array([np.polyval(c1[:, j], tt) for j in range(Y.shape[1])])
    zS = unscale_s(y, float(Dt), M, K)
    zero = np.zeros(len(zS))
    z8 = [np.ascontiguousarray(zS)] + [zero.copy() for _ in range(7)]
    if o["fit"] == "o8":
        z8 = fit_o([(r[2].get("D_str") or repr(r[0]), a_to_s(list(r[1]), M, K) if r[3] == "A" else [np.asarray(q) for q in r[1]])
                    for r in rows], Dt, deg, M, K)
        zS = z8[0]
    spread = np.abs(unscale_s(y1, float(Dt), M, K) - zS)
    zA = s_to_a(zS, float(Dt), M, K, nodes)
    print(f"guess at D {o['D']} from {len(rows)} states, D {Ds[0]:.4f} .. {Ds[-1]:.4f}, degree {deg} in 1/n; degree "
          f"{deg - 1} differs by {spread[:-1].max():.2e} (unknowns), {spread[-1]:.2e} (Delta)", flush=True)
    if mob and o["ks"] in ("auto", "sigma"):
        ks = ks_mob(float(Dt))
        print(f"  ks {ks} (the Moebius series' rule 1.5 n + 20, a = {mob:g})", flush=True)
    elif o["ks"] == "auto":
        ah = zA[jump.groups(M, K)["ah"]]
        ks, ks_s, ks_m = jump.ks_rule(float(Dt), gbar=(float(Dt) - 3.0) * float(np.mean(ah * ah - 1.0)))
        print(f"  ks {ks} (sigma rule {ks_s}, form A's mass-mode tail rule {ks_m})", flush=True)
    elif o["ks"] == "sigma":
        ah = zA[jump.groups(M, K)["ah"]]
        ks = jump.ks_rule(float(Dt), gbar=(float(Dt) - 3.0) * float(np.mean(ah * ah - 1.0)))[1]
        print(f"  ks {ks} (the sigma rule)", flush=True)
    else:
        ks = int(o["ks"])
    kf = None if o["kfreeze"] == "none" else int(o["kfreeze"])
    kw = dict(kt=int(m0.get("kt", 36)), kc=int(o["kc"]), ks=ks, threads=int(o["threads"]), kfreeze=kf)
    sa = make_solver(Dt, M, nodes=nodes, **kw)
    zero = np.zeros(len(zA))
    if o["segs_from"]:
        # another state's Taylor steps (a control that must solve the same discretized system as that state)
        segs = load_o(o["segs_from"])[1]["segs"]
        print(f"  Taylor steps from {o['segs_from']}", flush=True)
    else:
        segs = sa.plan(np.ascontiguousarray(zA), zero, float(o["plan_tol"]), float(o["hmax"]))
    segs = [list(map(float, g)) for g in segs]
    s = make_solver_s(Dt, M, nodes, segs=segs, mob=mob, **kw)
    if o["delta"] != "fit":
        # Track C's series row of delta_all.csv, or a value given as a number (Track C's at a D without a row)
        sd = jump.series_delta(o["D"]) if o["delta"] == "series" else (mp.mpf(o["delta"]), 0.0)
        if sd is None:
            raise SystemExit(f"no series row at D {o['D']} in delta_all.csv")
        with mp.workdps(60):
            v = mp.mpf(sd[0])
            for q in range(8):
                f = float(v)
                z8[q][-1] = f
                v -= mp.mpf(f)
        print(f"  Delta from Track C's series: {mp.nstr(sd[0], 16)} +- {sd[1]:.2e}; the fit's {zA[-1]:.12f}", flush=True)
    meta = dict(D=float(Dt), D_str=mp.nstr(Dt, 50), M=M, nodes=nodes, kt=kw["kt"], kc=kw["kc"], ks=ks, kfreeze=kf, form="S", hmob=mob,
                parts=8, segs=segs, plan_tol=float(o["plan_tol"]), deg=deg, states=[r[2].get("source", "") for r in rows][:0],
                source="form_s.py jump")
    F = s.residual_s(list(o8(z8)))
    print(f"  {sum(len(g) - 1 for g in segs)} Taylor steps; the guess's max |F| per block "
          + " ".join(f"{b:.1e}" for b in blocks_s(F, M, K)), flush=True)
    with open(log, "a") as fh:
        fh.write(json.dumps(dict(start="guess", D_str=meta["D_str"], ks=ks, kc=kw["kc"], kfreeze=kf, deg=deg,
                                 states=len(rows), D_range=[float(Ds[0]), float(Ds[-1])], tol=float(o["tol"]),
                                 mutate=o["mutate"], threads=int(o["threads"]),
                                 utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))) + "\n")
    s_full = s
    if int(o["held"]):
        # p1's harmonics 5-13 held at the guess's own values (form S's PinnedO), the rest solved
        sh = make_solver_s(Dt, M, nodes, segs=segs, mob=mob, **dict(kw, kfreeze=3))
        if o["held_from"]:
            # another state's harmonics 5-13 (a control that must solve the same held system as that state: the held
            # Delta moves with the held values, 3.8e-18 at D 300 for a guess fitted in another layout)
            h8 = held_field(load_o(o["held_from"])[0], M)
            s = HeldS(sh, M, K, h8)
            meta.update(held=f"5-13 at {os.path.basename(o['held_from'])}'s values", kfreeze=3)
        else:
            h8 = held_field(z8, M)
            s = HeldS(sh, M, K, h8)
            meta.update(held="5-13 at the guess's values", kfreeze=3)
        print(f"  p1's harmonics {meta['held']} (kfreeze 3 with the held offset)", flush=True)
    if int(o["ls"]):
        z8, conv, recs = ls_solve(s, z8, int(o["junk"]), int(o["outer"]), int(o["it_max"]), int(o["halvings"]),
                                  float(o["tol_dz"]), log)
    elif o["jac"] != "od" and o["res"] == "dd" and not int(o["junk"]) and o["mutate"] == "none" and float(o["jscale"]) == 1:
        # a double-double residual's floor stop hands over to the quad-double residual (newton_ladder)
        z8, conv, recs = newton_ladder(s, z8, float(o["tol"]), ["dd", "qd"], int(o["it_max"]), int(o["it_hi"]),
                                       int(o["halvings"]), log, jac=o["jac"], delta_tol=float(o["delta_tol"]),
                                       own=bool(int(o["own"])))
        o["res"] = recs[-1].get("res", "dd") if recs else "dd"
        if check_auto:
            o["check"] = "qd" if o["res"] == "dd" else "od"
    else:
        z8, conv, recs = newton_o_s(s, z8, float(o["tol"]), int(o["it_max"]), int(o["halvings"]), log, o["mutate"],
                                    junk_w=int(o["junk"]), tol_dz=float(o["tol_dz"]), jac=o["jac"],
                                    delta_tol=float(o["delta_tol"]), jscale=float(o["jscale"]), res=o["res"],
                                    own=bool(int(o["own"])))
    npc = 4 if o["check"] == "qd" else 8
    F = s.residual_s([np.ascontiguousarray(z8[q]) for q in range(npc)])
    meta.update(solved=bool(conv), F=float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max()), check=o["check"])
    gains = [r["gain"] for r in recs if "gain" in r]
    if gains:
        # the verifier: Delta's first-order error bound from the end state's octo-double residual and the last step's
        # gain (a first-order bound, not an enclosure)
        meta.update(delta_gain=gains[-1], delta_bound_first_order=gains[-1] * meta["F"])
        print(f"  end state: {o['check']} max |F| {meta['F']:.3e}; Delta's first-order bound gain |F| "
              f"{meta['delta_bound_first_order']:.2e} (gain {gains[-1]:.2e}, the last step's Jacobian)", flush=True)
        with open(log, "a") as fh:
            fh.write(json.dumps(dict(end_F=meta["F"], delta_gain=gains[-1],
                                     delta_bound_first_order=meta["delta_bound_first_order"])) + "\n")
    if int(o["held"]):
        # the full system's (kfreeze 13) first-order Delta correction at the held solution: -e_Delta^T J^-1 F
        Ff = s_full.residual_s(list(z8))
        L = s_full.size_s
        eD = np.zeros(L)
        eD[-1] = 1.0
        if o["jac"] in ("qd", "dd"):
            from multidouble import dd_solve
            J = s_full.jacobian_s([np.ascontiguousarray(z8[q]) for q in range(4 if o["jac"] == "qd" else 2)])
            g = np.asarray(dd_solve(np.ascontiguousarray(np.asarray(J[0]).T), np.ascontiguousarray(np.asarray(J[1]).T),
                                    eD, np.zeros(L))[0])
        else:
            s_full.newton_s(list(z8))
            g = np.asarray(s_full.olu_solve([eD] + [np.zeros(L)] * 7, True)[0])
        Fv = np.asarray(Ff[0]) + np.asarray(Ff[1])
        dD1 = float(-(g @ Fv))
        meta.update(full_F=float(np.abs(Fv).max()), full_dDelta_first_order=dD1)
        print(f"  the full system (kfreeze 13) at the held solution: max |F| {np.abs(Fv).max():.3e}, first-order "
              f"dDelta {dD1:+.3e} (Delta's gain sum |dDelta/dF| {np.abs(g).sum():.2e})", flush=True)
        with open(log, "a") as fh:
            fh.write(json.dumps(dict(full_F=float(np.abs(Fv).max()), full_dDelta_first_order=dD1,
                                     gain=float(np.abs(g).sum()))) + "\n")
    if int(o["disc"]):
        held = h8 if int(o["held"]) else None
        dsc = disc_report(z8, meta, dict(kw, kfreeze=3 if held is not None else kf), mob, held, F,
                          gains[-1] if gains else float("nan"))
        meta.update(disc=dsc)
        with open(log, "a") as fh:
            fh.write(json.dumps(dict(disc=dsc)) + "\n")
    if int(o["ham"]):
        hc = ham_check(z8, meta, threads=int(o["threads"]))
        worst = max(max(r.values()) for r in hc.values())
        meta.update(ham_check={str(b): r for b, r in hc.items()})
        print("  Hamiltonian code check (form A's residual in double-double, a slaved): segment blocks' max |F| "
              + "; ".join(f"{b}: a {r['a']:.1e}, p/m/c {max(r['p'], r['m'], r['c']):.1e}" for b, r in hc.items()),
              flush=True)
        with open(log, "a") as fh:
            fh.write(json.dumps(dict(ham_check={str(b): r for b, r in hc.items()}, ham_worst=worst)) + "\n")
    out = os.path.join(outdir, f"jump_s_D{float(Dt):.4f}.npz")
    save_o(out, z8, meta)
    if conv:
        sd = jump.series_delta(o["D"])
        tc = dict(value=mp.nstr(sd[0], 16), err=sd[1], source="delta_all.csv series") if sd is not None else (
            dict(value=o["tc"].split(":")[0], err=float(o["tc"].split(":")[1]), source="given") if o["tc"] else None)
        last = recs[-1] if recs else {}
        rec = direct_line(z8, meta, out, "held" if int(o["held"]) else ("full" if kf == 13 else f"kfreeze {kf}"),
                          last.get("F_new"), o["res"] if o["jac"] != "od" else "od", meta["F"], o["check"],
                          bound=meta.get("delta_bound_first_order"), disc=meta.get("disc"),
                          ham=meta.get("ham_check"), tc=tc, commit=o["commit"],
                          extra=dict(full_dDelta_first_order=meta.get("full_dDelta_first_order"),
                                     newton_steps=len(recs), jac=o["jac"], held=meta.get("held")))
        with open(os.path.join(outdir, "direct_s.jsonl"), "a") as fh:
            fh.write(json.dumps(rec) + "\n")
    Dl = delta_digits(z8, 40)
    print(f"  {'converged' if conv else 'NOT converged'}; Delta {Dl}; saved {out}", flush=True)
    sd = jump.series_delta(o["D"])
    if sd is not None:
        with mp.workdps(60):
            print(f"  Delta - Track C {mp.nstr(mp.mpf(Dl) - sd[0], 6)} (Track C's +- {sd[1]:.2e})", flush=True)
    return 0 if conv else 1


def held_field(z8, M, ks=(5, 7, 9, 11, 13)):
    """the held field: p1's harmonics ks of the eight-part z8, from all its parts at 160 digits, as eight parts on the
    half grid (pinning.band_coeffs, band_field)"""
    from pinning import band_coeffs, band_field
    co = band_coeffs(np.asarray(z8[0])[:M], np.asarray(z8[1])[:M], M, list(ks), exact=True,
                     rest=[np.asarray(p)[:M] for p in z8[2:]])
    return band_field(co, list(ks), M, parts=8)


class HeldS:
    """form S with p1's harmonics 5-13 held (pinning.PinnedO's offset on the form-S methods): the solver has kfreeze 3,
    whose horizon block's p rows read P_low (mismatch) + P_high p1; the offset c (the held field h in those rows, eight
    parts) makes them P_low (mismatch) + P_high p1 - h, so p1's harmonics 5-13 are held at h and 15 and up at zero.
    F - c in the residual, dz + J^-1 c in the step (the LU newton_s kept)."""

    def __init__(self, s, M, K, h8):
        from octo_corrector import o8
        self.s = s
        L = s.size_s
        r0 = K * 3 * M
        c8 = [np.zeros(L) for _ in range(8)]
        for q in range(8):
            c8[q][r0:r0 + M] = np.asarray(h8[q])
        self.c8 = o8(c8)

    @property
    def size_s(self):
        return self.s.size_s

    def olu_solve(self, b, transpose=False):
        return self.s.olu_solve(b, transpose)

    def _minus_c(self, F):
        from multidouble import od_axpy
        from octo_corrector import o8
        if len(F) == 8:
            return list(o8(od_axpy(-1.0, *self.c8, *o8(F))))
        if len(F) == 4:
            from multidouble import qd_axpy
            return list(qd_axpy(-1.0, *[np.ascontiguousarray(c) for c in self.c8[:4]],
                                *[np.ascontiguousarray(np.asarray(f)) for f in F]))
        return list(dd_add(np.asarray(F[0]), np.asarray(F[1]), -self.c8[0], -self.c8[1]))

    def residual_s(self, z, mutate=0):
        return self._minus_c(self.s.residual_s(z, mutate))

    def newton_s(self, z, mutate=0):
        from multidouble import od_axpy
        from octo_corrector import o8
        d, F, pmin, pmax = self.s.newton_s(z, mutate)
        if len(z) == 8:
            x = o8(self.s.olu_solve(list(self.c8), False))
            d = list(o8(od_axpy(1.0, *x, *o8(d))))
        else:
            raise ValueError("HeldS: the held step needs eight parts (the octo-double LU)")
        return d, self._minus_c(F), pmin, pmax


def cmd_release(argv):
    """Release held harmonics step by step from a converged form-S state (form_s.py jump's jump_s_D*.npz): for each
    kfreeze K in --steps (e.g. 5,7,9,11,13), p1's harmonics above K up to 13 held at the state's values and those up to
    K solved (K 13: the full system), Newton from the last stage's solution; prints and logs each stage's Delta and the
    first-order dDelta of the full system at it."""
    from octo_corrector import delta_digits, load_o, save_o
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(steps="5,7,9,11,13", tol="1e-40", it_max="8", halvings="8", threads="2"))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "release.jsonl")
    require_raw(log, allow=allow)
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=int(o["threads"]))
    s_full = make_solver_s(D, M, nodes, segs=meta["segs"], kfreeze=13, **kw)
    print(f"release from {os.path.basename(path)}: D {float(D):.6g}, ks {meta['ks']}, kc {meta['kc']}, "
          f"{sum(len(g) - 1 for g in meta['segs'])} Taylor steps; Delta {delta_digits(z8, 40)}", flush=True)
    for kf in [int(x) for x in o["steps"].split(",")]:
        t0 = time.time()
        held = [k for k in range(kf + 2, 14, 2)]
        sk = make_solver_s(D, M, nodes, segs=meta["segs"], kfreeze=kf, **kw)
        s = HeldS(sk, M, K, held_field(z8, M, held)) if held else sk
        print(f"  kfreeze {kf}: harmonics {held if held else 'none'} held, {kf} and below solved", flush=True)
        z8n, conv, recs = newton_o_s(s, z8, float(o["tol"]), int(o["it_max"]), int(o["halvings"]), log)
        Ff = s_full.residual_s(list(z8n))
        s_full.newton_s(list(z8n))
        L = s_full.size_s
        eD = np.zeros(L)
        eD[-1] = 1.0
        g = np.asarray(s_full.olu_solve([eD] + [np.zeros(L)] * 7, True)[0])
        Fv = np.asarray(Ff[0]) + np.asarray(Ff[1])
        dD1 = float(-(g @ Fv))
        with mp.workdps(60):
            moved = mp.mpf(delta_digits(z8n, 40)) - mp.mpf(delta_digits(z8, 40))
        rec = dict(kfreeze=kf, held=held, converged=bool(conv), steps=len(recs), Delta=delta_digits(z8n, 40),
                   moved=float(moved), full_F=float(np.abs(Fv).max()), full_dDelta_first_order=dD1,
                   s=round(time.time() - t0, 1), utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        with open(log, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"  kfreeze {kf}: {'converged' if conv else 'NOT converged'} in {len(recs)} steps, Delta {rec['Delta']} "
              f"(moved {float(moved):+.3e}); the full system there: max |F| {rec['full_F']:.2e}, first-order dDelta "
              f"{dD1:+.3e}; {rec['s']} s", flush=True)
        if not conv:
            break
        z8 = z8n
        save_o(os.path.join(outdir, f"release_k{kf}_D{float(D):.4f}.npz"), z8, dict(meta, kfreeze=kf, held=held))
    return 0


def at_floor(before, after, dz, dz_max=1e-12):
    """whether a step from size `before` to `after` is at a floor: a cut by less than 10x while the step's max|dz| is at
    most dz_max (AGENTS.md, Runs). A larger step that cuts by less is still moving the solution."""
    return after * 10.0 > before and dz <= dz_max


def cmd_floor_check(argv):
    """floor_check [--mutate nodz]: at_floor on steps of real runs. --mutate nodz drops the bound on the step's size, as
    release_ls did before; it must fail (exit 1)."""
    _, o = opts(argv, dict(mutate=""))
    lim = float("inf") if o["mutate"] == "nodz" else 1e-12
    cases = [("third solution D 896, h11: the pending dDelta grew", 2.9e-9, 2.15e-7, 2.15e-7, False),
             ("fourth solution D 1291, h5: |F| cut 1.97x by a step of 2.2e-9", 6.6e-33, 3.35e-33, 2.2e-9, False),
             ("a small step that cuts 2x", 1e-40, 5e-41, 1e-20, True),
             ("a small step that cuts 100x", 1e-40, 1e-42, 1e-20, False)]
    bad = 0
    for name, a, b, dz, want in cases:
        got = at_floor(a, b, dz, lim)
        bad += got != want
        print(f"  {'ok  ' if got == want else 'FAIL'} {name}: floor {got}, expected {want}")
    print(f"FLOOR CHECK: {'PASS' if not bad else f'FAIL ({bad} of {len(cases)})'}")
    return int(bad > 0)


def release_ls_eta(prev_F, tol, tgt_s, full_s):
    """(seconds, rule) an outer step of release_ls is priced at. An outer that follows one which left |F| within --tol
    meets the release test's residual condition, so it is priced as the last target step: the full step runs only when
    its Delta part is above --ddelta. Any other outer (rule "above"), and the first of a harmonic ("first"), is
    priced as the last full step."""
    if prev_F is None:
        return full_s, "first"
    if prev_F <= tol:
        return (tgt_s, "target") if tgt_s else (full_s, "untimed")
    return full_s, "above"


def release_ls_eta_note(t0, jac, prev_F, tol, tgt_s, full_s):
    """The predicted-end text of an outer that starts at t0 (empty without a price), naming the rule."""
    est, rule = release_ls_eta(prev_F, tol, tgt_s, full_s)
    if not est:
        return ""

    def end(sec):
        return time.strftime("%H:%M", time.gmtime(t0 + sec))

    # only the chosen rule's text is formed: prev_F is None at a harmonic's first outer
    why = {"first": lambda: f"the last {jac} full step; first outer of the harmonic",
           "above": lambda: f"the last {jac} full step; the last outer left |F| {prev_F:.2e}, above --tol {tol:g}",
           "untimed": lambda: f"the last {jac} full step; no {jac} target step timed yet",
           "target": lambda: f"the last {jac} target step; the last outer left |F| {prev_F:.2e}, within --tol {tol:g}"
                             + (f"; {end(full_s)} UTC if the full step runs" if full_s else "")}[rule]()
    return f", predicted end {end(est)} UTC ({est:.0f} s, {why})"


def cmd_release_ls(argv):
    """Release p1's harmonic k by an outer Newton on its two coefficients over inner held solves (a Lyapunov-Schmidt
    split in explicit coordinates): the target system has harmonics up to k free and k+2..13 held; the inner one holds k
    too. Each outer step takes the target system's Newton step at the current state, reads its harmonic-k part (a_k,
    b_k), moves the inner system's held value of harmonic k by it (halved while the target residual does not fall),
    solves the inner system again from the current state (well conditioned), and repeats. Stops when the harmonic-k part
    of the step is below --tol_h, or the target residual is at most --tol and the pending full step's Delta part is at
    most --ddelta (1e-25): at D 1000 with harmonics past 17 free, a residual of 2e-54 still left a step moving Delta by
    2.7e-22 along the near-null top harmonics. Below --tol the step is taken while it is accepted at a residual below
    --tol, and the release ends at a Delta floor (the pending Delta part falling by less than 10x in a step whose max|dz|
    is at most 1e-12, at_floor), logged as not released. An inner solve that ends at its floor stop counts as solved. Each accepted outer step's state is saved (release_ls_h<k>_D<D>_step.npz; --harm k from it
    resumes, since the held values are read from the state). --res: the residual's precision (od, or qd).
    --inner nk: the inner held solves by Newton-Krylov (form_s_nk.NK.newton: GCR on difference jvps of octo-double
    residuals, preconditioned by one reused Jacobian's QDLu); --target nk: the target step too (NK.step); both need
    --res od, and default off (notes/FORM_S_NK.md). The preconditioner is saved beside each step state (_step_pc.npz)
    when one was formed since the last save; --nk_pc PATH starts from a saved one, by default the _pc.npz beside the
    start state when it exists. --nk_jvp diff (octo-double differences, the default) or exact (the kernel's jvp_s in
    quad-double, PR #1118), --nk_hexp (h = 2^-hexp), --nk_central, --nk_max (products per solve), --nk_mutate
    none|delta|scale (the jvp's controls), --nk_floor_stop 1 (default; 0: a step rejected at the floor is solved again
    with the central difference, as before #1098).
    --settle 1: before a harmonic's first outer step the inner system is solved at the start's own value of it, for a
    start that is a guess and not a solved state. It stops when that solve does not converge, which is a sign of a bad
    start: at D 220 (#1326) a start with |F| 7e-8 stopped here and one with 5e-12 settled in 2 steps. A good start
    does not need it: from the second one the first harmonic-3 step was 2.6e-13 without it."""
    from octo_corrector import delta_digits, load_o, save_o
    from pinning import band_coeffs, band_field
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(harm="5", outer="6", tol="1e-40", tol_h="1e-38", it_in="6", halvings="6", threads="2",
                             tries="6", jac="auto", tc="", commit="", res="od", jac_by="", held_delta="", kmax="13",
                             ddelta="1e-25", inner_chord="1", cols_in_flight="0", inner="newton", target="jac",
                             nk_hexp="210", nk_central="0", nk_max="25", nk_pc="auto", nk_mutate="none", nk_jvp="diff",
                             nk_floor_stop="1", settle="0", own="0"))
    set_cols_in_flight(o["cols_in_flight"])
    if o["settle"] == "1" and o["inner"] == "nk":
        raise SystemExit("--settle 1 needs --inner newton")
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "release_ls.jsonl")
    require_raw(log, allow=allow)
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=int(o["threads"]), segs=meta["segs"],
              mob=meta.get("hmob", 0.0))
    # releases keep the octo-double residual (the full system's gain, 5e19 at D 300, needs max |F| near 1e-32, below
    # double-double's floor); the Jacobian in double-double with the Moebius horizon, quad-double with u
    if o["jac"] == "auto":
        o["jac"] = "dd" if kw["mob"] else "qd"
    # --jac_by 13:qd: harmonic 13 with the quad-double Jacobian (at D 1000 the dd one's error in that near-null
    # direction stalled the inner solves at 6.6e-33, I1088-dh610/rls1000h13)
    jac_by = {int(a): b for a, b in (x.split(":") for x in o["jac_by"].split(",") if x)}
    delta0 = delta_digits(z8, 40)
    # the held system's Delta, carried in the saved states, so a release resumed from a step state still reports
    # held -> full
    # held -> full only when the held Delta is known: given (--held_delta), carried in the state, or this run starts at
    # the held system itself (its first harmonic 5); otherwise the record leaves held_to_full_dDelta out
    harms = [int(x) for x in o["harm"].split(",")]
    kmax = int(o["kmax"])
    if max(harms) > kmax or kmax > M - 1:
        raise SystemExit(f"--harm {o['harm']} needs --kmax at least {max(harms)}, and at most M - 1 = {M - 1}")
    meta["held_delta"] = o["held_delta"] or meta.get("held_delta") or (delta0 if harms[0] == 5 else None)
    npart = {"qd": 4, "od": 8}[o["res"]]
    step_s = {}  # the last full outer step's seconds by Jacobian mode, for each step's predicted end
    tgt_s = {}  # the last target step's seconds by Jacobian mode
    nk = None
    if o["inner"] == "nk" or o["target"] == "nk":
        if o["res"] != "od":
            raise SystemExit("--inner nk and --target nk need --res od (the difference jvp is octo-double)")
        from form_s_nk import NK
        pcp = o["nk_pc"]
        if pcp == "auto":
            pcp = path[:-4] + "_pc.npz" if os.path.exists(path[:-4] + "_pc.npz") else ""
        nk = NK(os.path.join(outdir, "nk.jsonl"), meta, hexp=int(o["nk_hexp"]), central=o["nk_central"] == "1",
                max_products=int(o["nk_max"]), pc_path=pcp, mutate=o["nk_mutate"], jvp=o["nk_jvp"],
                floor_stop=o["nk_floor_stop"] == "1")

    def resid(sx, z):
        return sx.residual_s([np.ascontiguousarray(z[q]) for q in range(npart)])
    print(f"release_ls from {os.path.basename(path)}: D {float(D):.6g}, Delta {delta0}, {o['res']} residual", flush=True)
    for k in harms:
        # --kmax: the top harmonic released; past 13 the full system of record (kfreeze 13) is itself a truncation,
        # its p1 harmonics 15 and up held at zero (#1098)
        held_in = list(range(k, kmax + 1, 2))
        held_tg = list(range(k + 2, kmax + 1, 2))
        s_in0 = make_solver_s(D, M, nodes, kfreeze=k - 2, **kw)
        s_tg0 = make_solver_s(D, M, nodes, kfreeze=k, **kw)
        # --inner_chord 1: the inner held solves keep their Jacobian (by mode) across steps, trials and outer steps of
        # this harmonic and take chord steps with it, forming it again when a chord step gains less than 10x
        jst_in = {}
        co = band_coeffs(np.asarray(z8[0])[:M], np.asarray(z8[1])[:M], M, held_in, exact=True,
                         rest=[np.asarray(p)[:M] for p in z8[2:]])
        s_tg = HeldS(s_tg0, M, K, band_field(co[1:], held_tg, M, parts=8)) if held_tg else s_tg0
        delta_k0 = delta_digits(z8, 40)  # Delta before this harmonic's release (the record's last_release_dDelta)
        prev_dd = None
        prev_F = None  # the target residual the last outer of this harmonic left
        if o["settle"] == "1":
            jk, t0 = jac_by.get(k, o["jac"]), time.time()
            zt, conv, recs = newton_o_s(HeldS(s_in0, M, K, band_field(co, held_in, M, parts=8)), z8, float(o["tol"]),
                                        int(o["it_in"]) + 4, int(o["halvings"]), None, verbose=False, jac=jk, own=bool(int(o["own"])),
                                        res=o["res"], chord=False)
            floor = bool(recs and recs[-1].get("floor"))
            rec = dict(harm=k, settle=True, inner_conv=bool(conv), inner_floor=floor, inner_steps=len(recs),
                       inner_F=recs[-1].get("F_new") if recs else None, seconds=time.time() - t0)
            with open(log, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            print(f"    h{k} settled at its start value: inner {'converged' if conv else 'floor' if floor else 'NOT converged'} "
                  f"in {len(recs)} steps (|F| {rec['inner_F'] if recs else float('nan'):.2e}, {rec['seconds']:.0f} s), "
                  f"Delta {delta_digits(zt, 40)}", flush=True)
            if not (conv or floor):
                raise SystemExit(f"h{k}: the inner solve at the start's own harmonic {k} did not converge")
            z8 = zt
        for outer in range(int(o["outer"])):
            t0 = time.time()
            jk = jac_by.get(k, o["jac"])
            print(f"    h{k} outer {outer} ({jk} Jacobian) starts {time.strftime('%H:%M:%S', time.gmtime(t0))} UTC"
                  + release_ls_eta_note(t0, jk, prev_F, float(o["tol"]), tgt_s.get(jk), step_s.get(jk)), flush=True)
            F = resid(s_tg, z8)
            nr = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
            if nk is not None and o["target"] == "nk":
                d, pmin, pmax = nk.step(s_tg, z8, F, k, f"h{k} outer {outer} target"), float("nan"), float("nan")
            elif jk in ("qd", "dd", "qq"):
                d, pmin, pmax = (qj_step(s_tg, z8, F, parts=2 if jk == "dd" else 4, solve="qd" if jk == "qq" else "dd"),
                                 float("nan"), float("nan"))
            else:
                d, _, pmin, pmax = s_tg.newton_s(list(z8))
            dk = band_coeffs(np.asarray(d[0])[:M], np.asarray(d[1])[:M], M, [k], exact=True,
                             rest=[np.asarray(p)[:M] for p in d[2:]])[0]
            ndk = float(max(abs(dk[0]), abs(dk[1])))
            dz = float(np.abs(np.asarray(d[0])).max())
            rec = dict(harm=k, outer=outer, F=nr, dh=ndk, dz=dz, dDelta_full=float(np.asarray(d[0])[-1]),
                       pmin=pmin, pmax=pmax)
            tgt_s[jk] = time.time() - t0
            print(f"    h{k} outer {outer}: target |F| {nr:.2e}, harmonic-{k} step {ndk:.2e} ({tgt_s[jk]:.0f} s)",
                  flush=True)
            small = nr <= float(o["tol"])
            add = abs(rec["dDelta_full"])
            if ndk < float(o["tol_h"]) or (small and add <= float(o["ddelta"])):
                rec.update(done=True, released_by="harmonic step" if ndk < float(o["tol_h"]) else "residual and dDelta")
                with open(log, "a") as fh:
                    fh.write(json.dumps(rec) + "\n")
                print(f"  h{k} outer {outer}: target |F| {nr:.2e}, harmonic-{k} step {ndk:.2e}, the step's dDelta "
                      f"{rec['dDelta_full']:+.2e}: released", flush=True)
                break
            if small and prev_dd is not None and at_floor(prev_dd, add, dz):
                rec.update(done=False, ddelta_floor=add)
                with open(log, "a") as fh:
                    fh.write(json.dumps(rec) + "\n")
                print(f"  h{k}: Delta floor, the pending step's dDelta {rec['dDelta_full']:+.2e} fell by less than 10x "
                      f"(from {prev_dd:.2e}) at target |F| {nr:.2e}: harmonic {k} not released", flush=True)
                break
            if small:
                print(f"    h{k} outer {outer}: target |F| {nr:.2e} is below --tol, but the step's dDelta "
                      f"{rec['dDelta_full']:+.2e} is above --ddelta {o['ddelta']}: the step is taken", flush=True)
                prev_dd = add
            lam, acc, trials = 1.0, False, []
            for _ in range(int(o["tries"])):
                with mp.workdps(60):
                    co_t = [(co[0][0] + lam * dk[0], co[0][1] + lam * dk[1])] + list(co[1:])
                s_in = HeldS(s_in0, M, K, band_field(co_t, held_in, M, parts=8))
                ich = o["inner_chord"] == "1" and jk in ("dd", "qd", "qq")
                if nk is not None and o["inner"] == "nk":
                    zt, conv, recs = nk.newton(s_in, z8, float(o["tol"]), int(o["it_in"]), int(o["halvings"]), k - 2,
                                               f"h{k} outer {outer} lam {lam:g} inner")
                else:
                    zt, conv, recs = newton_o_s(s_in, z8, float(o["tol"]), int(o["it_in"]) + (4 if ich else 0),
                                                int(o["halvings"]), None, verbose=False, jac=jk, res=o["res"], own=bool(int(o["own"])),
                                                chord=ich, jstore=jst_in.setdefault(jk, {}) if ich else None)
                floor = bool(recs and recs[-1].get("floor"))
                Ft = resid(s_tg, zt)
                nt = float(np.abs(np.asarray(Ft[0]) + np.asarray(Ft[1])).max())
                if not conv and not floor and jk == "qq" and recs and recs[-1].get("F_new", np.inf) <= 1e-3 * nr:
                    # an inner solve whose last step was rejected far below the target residual (M 48's h31 at D 300:
                    # 1.5e-36 against 4.9e-30) has reached its own floor: the trial is judged by the target residual
                    floor = True
                trials.append(dict(lam=lam, inner_conv=bool(conv), inner_floor=floor, inner_steps=len(recs),
                                   inner_F=recs[-1].get("F_new") if recs else None, F=nt))
                print(f"    h{k} outer {outer} trial lam {lam:g}: inner {'converged' if conv else 'floor' if floor else 'NOT converged'} "
                      f"in {len(recs)} steps (|F| {trials[-1]['inner_F'] if recs else float('nan'):.2e}), target |F| {nt:.2e} "
                      f"against {nr:.2e} ({time.time() - t0:.0f} s)", flush=True)
                if (conv or floor) and (nt < nr or (small and nt <= float(o["tol"]))):
                    acc = True
                    break
                if (floor or not conv) and jk in ("dd", "qd"):
                    # an inner solve that stopped above the target, at its floor or at a rejected step (D 1000's h15
                    # with the qd Jacobian: "not converged in 3 steps" at 1.7e-38 against 1.3e-42): smaller steps only
                    # lower that level slowly (as lam^4 at D 2000's h13), so the harmonic moves to the next Jacobian
                    # precision at once (below) instead of halving
                    trials[-1]["inner_floor"] = True
                    break
                lam *= 0.5
            if acc:
                z8, co = zt, co_t
                sp = os.path.join(outdir, f"release_ls_h{k}_D{float(D):.4f}_step.npz")
                save_o(sp, z8, dict(meta, kfreeze=k - 2, held=held_in, step_harm=k, step_outer=outer, step_F=nt))
                if nk is not None:
                    nk.save_beside(sp)
            rec.update(trials=trials, accepted=acc, lam=lam if acc else 0.0, F_new=nt if acc else nr,
                       Delta=delta_digits(z8, 40), s=round(time.time() - t0, 1),
                       utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
            prev_F = rec["F_new"]
            with open(log, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            print(f"  h{k} outer {outer}: target |F| {nr:.2e} -> {rec['F_new']:.2e}, harmonic-{k} step {ndk:.2e} "
                  f"(full step's dDelta {rec['dDelta_full']:+.2e}), lam {rec['lam']:g}, Delta {rec['Delta']} ({rec['s']} s)",
                  flush=True)
            step_s[jk] = rec["s"]
            # with --target nk there is no Jacobian precision to move to: the NK step escalates by itself
            nxt = None if (nk is not None and o["target"] == "nk") else {"dd": "qd", "qd": "qq"}.get(jk)
            if (acc and at_floor(nr, nt, dz, float("inf") if nxt else 1e-12)
                    and not (ndk < float(o["tol_h"]) or nt <= float(o["tol"]))):
                # floor stop of the outer iteration: an accepted step that cuts the target residual by less than 10x
                # hands the harmonic to the next Jacobian precision, and at qq ends its release (not released) when the
                # step was small too
                rec_floor = f"cut {nr / nt:.2f}x (< 10x)"
                if nxt:
                    jac_by[k] = nxt
                    print(f"  h{k}: outer floor stop, the step {rec_floor}; harmonic {k} continues with Jacobian mode "
                          f"{nxt}", flush=True)
                    continue
                print(f"  h{k}: outer floor stop at Jacobian mode {jk}, the step {rec_floor}: harmonic {k} not released",
                      flush=True)
                break
            if not acc and nxt and any(t.get("inner_floor") for t in trials):
                # the inner solves stop at a floor above the target residual (dd: h13 at D 1000 and h11 at D 2000; qd,
                # whose step is solved in double-double: h13 at D 2000): the harmonic goes on with the next precision,
                # the quad-double Jacobian, then that Jacobian solved in quad-double ("qq")
                jac_by[k] = nxt
                print(f"  h{k}: the {jk} inner solve floored above the target residual {nr:.2e}; harmonic {k} continues "
                      f"with Jacobian mode {nxt}", flush=True)
                continue
            if not acc:
                break
        out = os.path.join(outdir, f"release_ls_h{k}_D{float(D):.4f}.npz")
        save_o(out, z8, dict(meta, kfreeze=k, held=held_tg))
        if nk is not None:
            nk.saved = False
            nk.save_beside(out)
            print(f"  h{k} nk totals: {nk.counts['solves']} solves, {nk.counts['products']} products, "
                  f"{nk.counts['jvp_resid']} jvp residuals ({nk.counts['t_jvp']:.0f} s), preconditioner solves "
                  f"{nk.counts['t_pc']:.0f} s, {nk.counts['refresh']} preconditioners formed "
                  f"({nk.counts['t_form']:.0f} s)", flush=True)
        if k == kmax and rec.get("done"):
            # the full system (harmonics 1-13 free): its direct_s.jsonl record, the end state's check in the other
            # arithmetic (quad-double after an octo-double solve, octo-double after a quad-double one) and the held ->
            # full change of Delta (#1088's tables)
            import jump
            m13 = dict(meta, kfreeze=kmax, held=[])
            chk = "od" if o["res"] == "qd" else "qd"
            F4 = s_tg.residual_s([np.ascontiguousarray(z8[q]) for q in range({"qd": 4, "od": 8}[chk])])
            Fc = float(np.abs(np.asarray(F4[0]) + np.asarray(F4[1])).max())
            with mp.workdps(60):
                dD = (float(mp.mpf(delta_digits(z8, 40)) - mp.mpf(meta["held_delta"])) if meta.get("held_delta")
                      else None)
                dlast = float(mp.mpf(delta_digits(z8, 40)) - mp.mpf(delta_k0))
            sd = jump.series_delta(meta["D_str"]) or jump.series_delta(str(int(round(float(D)))))
            tc = (dict(value=mp.nstr(sd[0], 16), err=sd[1], source="delta_all.csv series") if sd is not None else
                  dict(value=o["tc"].split(":")[0], err=float(o["tc"].split(":")[1]), source="given") if o["tc"] else None)
            hc = ham_check(z8, m13, threads=int(o["threads"]))
            drec = direct_line(z8, m13, out, "full", rec.get("F"), o["res"], Fc, chk, held_to_full=dD,
                               ham={str(b): r for b, r in hc.items()}, tc=tc, commit=o["commit"],
                               extra=dict(released_from=os.path.basename(path), jac=o["jac"], kfreeze=kmax,
                                          # the solver fields only on a Newton-Krylov run
                                          **(dict(inner=o["inner"], target=o["target"]) if nk is not None else {}),
                                          jac_by={str(a): b for a, b in jac_by.items()}, last_release_dDelta=dlast))
            with open(os.path.join(outdir, "direct_s.jsonl"), "a") as fh:
                fh.write(json.dumps(drec) + "\n")
            print(f"  the full system: {chk} check max |F| {Fc:.2e}; held -> full dDelta "
                  f"{'unknown (no held Delta)' if dD is None else format(dD, '+.3e')}; h13's change {dlast:+.3e}",
                  flush=True)
    return 0


def cmd_release_joint(argv):
    """Release p1's horizon harmonics k0, k0+2, ..., kmax together (#1098: continuation in D of full states): an
    outer Newton on all their coefficients over inner held solves, the split of release_ls with every harmonic at
    once. Target: form S with kfreeze kmax (harmonics up to kmax free, the rest held at zero). Inner: kfreeze k0 - 2
    with k0..kmax held at the outer values (well conditioned, the double-double Jacobian by default). First the inner
    system is solved from the state (a guess at a new D included); then each outer step takes the target's Newton step
    (the quad-double Jacobian solved in quad-double by default, --jac_t qq: the dd and qd steps erred along the
    near-null top harmonics), moves the held values by lam times its harmonic parts, solves the inner system, and
    accepts when the target residual falls (lam halved otherwise). Released when the largest harmonic part of the step
    is below --tol_h or the target residual is at most --tol; an accepted step that cuts the target residual by less
    than 10x ends the run unconverged (the floor stop). Every accepted state is saved; the full system's record
    (system "full", kfreeze kmax) is written at the end with the octo-double check and the Hamiltonian check.

        form_s.py release_joint STATE OUTDIR --k0 5 --kmax 25 [--jac_t qq --jac_in dd --res od --tol 1e-48]
    """
    from octo_corrector import delta_digits, load_o, save_o
    from pinning import band_coeffs, band_field
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(k0="5", kmax="25", outer="8", tol="1e-48", tol_h="1e-44", tol_in="1e-48", it_in="8",
                             halvings="6", tries="6", threads="2", jac_t="qq", jac_in="dd", res="od", tc="", commit="",
                             held_delta="", step_est=""))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "release_joint.jsonl")
    require_raw(log, allow=allow)
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    k0, kmax = int(o["k0"]), int(o["kmax"])
    if kmax > M - 1 or k0 < 5 or k0 % 2 == 0 or kmax % 2 == 0:
        raise SystemExit(f"--k0 {k0} --kmax {kmax}: odd, 5 <= k0 <= kmax <= M - 1 = {M - 1}")
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=int(o["threads"]), segs=meta["segs"],
              mob=meta.get("hmob", 0.0))
    held = list(range(k0, kmax + 1, 2))
    npart = {"qd": 4, "od": 8}[o["res"]]
    jt, ji = o["jac_t"], o["jac_in"]
    s_in0 = make_solver_s(D, M, nodes, kfreeze=k0 - 2, **kw)
    s_tg = make_solver_s(D, M, nodes, kfreeze=kmax, **kw)

    def resid(sx, z):
        return sx.residual_s([np.ascontiguousarray(z[q]) for q in range(npart)])

    def nrm(F):
        return float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())

    def coeffs_of(z):
        return band_coeffs(np.asarray(z[0])[:M], np.asarray(z[1])[:M], M, held, exact=True,
                           rest=[np.asarray(p)[:M] for p in z[2:]])

    def inner(z, co):
        s_in = HeldS(s_in0, M, K, band_field(co, held, M, parts=8))
        zt, conv, recs = newton_o_s(s_in, z, float(o["tol_in"]), int(o["it_in"]), int(o["halvings"]), None,
                                    verbose=False, jac=ji, res=o["res"])
        return zt, conv, bool(recs and recs[-1].get("floor")), recs
    delta0 = delta_digits(z8, 40)
    t_all = time.time()
    print(f"release_joint from {os.path.basename(path)}: D {float(D):.6g}, Delta {delta0}, harmonics {k0}..{kmax}, "
          f"target Jacobian {jt}, inner {ji}, {o['res']} residual", flush=True)
    co = coeffs_of(z8)
    t0 = time.time()
    z8, conv, floor, recs = inner(z8, co)
    nr = nrm(resid(s_tg, z8))
    print(f"  inner solve at the state's held values: {'converged' if conv else 'floor' if floor else 'NOT converged'} "
          f"in {len(recs)} steps (|F| {recs[-1]['F_new'] if recs else float('nan'):.2e}), target |F| {nr:.2e}, Delta "
          f"{delta_digits(z8, 40)} ({time.time() - t0:.0f} s)", flush=True)
    if not (conv or floor):
        raise SystemExit("the inner held system did not converge from the state")
    meta["held_delta"] = o["held_delta"] or meta.get("held_delta") or (delta_digits(z8, 40) if k0 == 5 else None)
    done, rec = False, {}
    est = float(o["step_est"]) if o["step_est"] else None
    for outer in range(int(o["outer"])):
        t0 = time.time()
        print(f"  outer {outer} starts {time.strftime('%H:%M:%S', time.gmtime(t0))} UTC"
              + (f", predicted end {time.strftime('%H:%M', time.gmtime(t0 + est))} UTC ({est:.0f} s)" if est else ""),
              flush=True)
        F = resid(s_tg, z8)
        nr = nrm(F)
        d = qj_step(s_tg, z8, F, parts=2 if jt == "dd" else 4, solve="qd" if jt == "qq" else "dd")
        dk = band_coeffs(np.asarray(d[0])[:M], np.asarray(d[1])[:M], M, held, exact=True,
                         rest=[np.asarray(p)[:M] for p in d[2:]])
        ndk = float(max(max(abs(a), abs(b)) for a, b in dk))
        rec = dict(outer=outer, F=nr, dh=ndk, dh_by_k={str(k): float(max(abs(a), abs(b))) for k, (a, b) in zip(held, dk)},
                   dDelta_full=float(np.asarray(d[0])[-1]))
        print(f"    target |F| {nr:.2e}, largest harmonic step {ndk:.2e} ({time.time() - t0:.0f} s)", flush=True)
        if ndk < float(o["tol_h"]) or nr <= float(o["tol"]):
            done = True
            rec.update(done=True)
            with open(log, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            print(f"  outer {outer}: released (target |F| {nr:.2e}, harmonic step {ndk:.2e})", flush=True)
            break
        lam, acc, trials = 1.0, False, []
        for _ in range(int(o["tries"])):
            with mp.workdps(60):
                co_t = [(a + lam * da, b + lam * db) for (a, b), (da, db) in zip(co, dk)]
            zt, conv, floor, recs = inner(z8, co_t)
            nt = nrm(resid(s_tg, zt))
            trials.append(dict(lam=lam, inner_conv=bool(conv), inner_floor=floor, inner_steps=len(recs), F=nt))
            print(f"    trial lam {lam:g}: inner {'converged' if conv else 'floor' if floor else 'NOT converged'} in "
                  f"{len(recs)} steps, target |F| {nt:.2e} against {nr:.2e} ({time.time() - t0:.0f} s)", flush=True)
            if (conv or floor) and nt < nr:
                acc = True
                break
            lam *= 0.5
        if acc:
            z8, co = zt, co_t
            save_o(os.path.join(outdir, f"release_joint_D{float(D):.4f}_step.npz"), z8,
                   dict(meta, kfreeze=k0 - 2, held=held, step_outer=outer, step_F=nt))
        rec.update(trials=trials, accepted=acc, lam=lam if acc else 0.0, F_new=nt if acc else nr,
                   Delta=delta_digits(z8, 40), s=round(time.time() - t0, 1),
                   utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        est = rec["s"]
        with open(log, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"  outer {outer}: target |F| {nr:.2e} -> {rec['F_new']:.2e}, largest harmonic step {ndk:.2e} (full step's "
              f"dDelta {rec['dDelta_full']:+.2e}), lam {rec['lam']:g}, Delta {rec['Delta']} ({rec['s']} s)", flush=True)
        if not acc:
            print("  outer step rejected: not released", flush=True)
            break
        if nt * 10.0 > nr and nt > float(o["tol"]):
            print(f"  outer floor stop: the step cut the target residual by {nr / nt:.2f}x (< 10x): not released",
                  flush=True)
            break
    out = os.path.join(outdir, f"release_joint_D{float(D):.4f}.npz")
    mk = dict(meta, kfreeze=kmax, held=[])
    save_o(out, z8, mk)
    if done:
        import jump
        chk = "od" if o["res"] == "qd" else "qd"
        Fc = nrm(s_tg.residual_s([np.ascontiguousarray(z8[q]) for q in range({"qd": 4, "od": 8}[chk])]))
        with mp.workdps(60):
            dD = (float(mp.mpf(delta_digits(z8, 40)) - mp.mpf(meta["held_delta"])) if meta.get("held_delta") else None)
        sd = jump.series_delta(meta["D_str"]) or jump.series_delta(str(int(round(float(D)))))
        tc = (dict(value=mp.nstr(sd[0], 16), err=sd[1], source="delta_all.csv series") if sd is not None else
              dict(value=o["tc"].split(":")[0], err=float(o["tc"].split(":")[1]), source="given") if o["tc"] else None)
        hc = ham_check(z8, mk, threads=int(o["threads"]))
        drec = direct_line(z8, mk, out, "full", rec.get("F"), o["res"], Fc, chk, held_to_full=dD,
                           ham={str(b): r for b, r in hc.items()}, tc=tc, commit=o["commit"],
                           extra=dict(released_from=os.path.basename(path), method="release_joint", kfreeze=kmax,
                                      k0=k0, jac_t=jt, jac_in=ji, outer_steps=rec.get("outer", 0),
                                      last_harmonic_step=rec.get("dh_by_k")))
        with open(os.path.join(outdir, "direct_s.jsonl"), "a") as fh:
            fh.write(json.dumps(drec) + "\n")
        print(f"  the full system (kfreeze {kmax}): {chk} check max |F| {Fc:.2e}; Hamiltonian a rows up to "
              f"{max(r['a'] for r in hc.values()):.1e}; Delta {delta_digits(z8, 40)}; {time.time() - t_all:.0f} s in all",
              flush=True)
    return 0 if done else 1


def cmd_relayout(argv):
    """A form-S state on more nodes toward the horizon (#1088): the Moebius horizon series summed at x_l = 0.7 is
    exponentially sensitive to m_h at large n (a gain from m_h of 1.9e5 at the D 2000 solution and 2.6e23 at the D 2828
    guess in float64, against 0.08-0.11 at x 0.8-0.95, whose coefficients fall below 1e-70 by order 98-206; raw
    I1088-mac-a/form_s/gain_x.log). Each added node x gets the series' sum there (hp's octo-double horizon, read as the
    horizon block of a residual whose last node is x and holds zeros), the Taylor steps are planned for the new nodes, and
    --solve 1 re-solves the held system at the same D on the new nodes (the lean defaults) and records it.

        form_s.py relayout STATE.npz OUTDIR --add 0.8,0.9 --ks 200 [--solve 1]
    """
    from octo_corrector import delta_digits, load_o, o8, save_o
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(add="0.8,0.9", ks="200", threads="2", plan_tol="1e-40", hmax="0.05", solve="1",
                             it_max="8", halvings="8", delta_tol="1e-15", commit=""))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "relayout.jsonl")
    require_raw(log, allow=allow)
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    mob = float(meta.get("hmob", 0.0) or 0.0)
    if not mob:
        raise SystemExit("relayout needs a state solved with the Moebius horizon")
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    add = [float(x) for x in o["add"].split(",")]
    ks = int(o["ks"])
    kw = dict(kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), threads=int(o["threads"]))
    L0 = len(z8[0])
    head = 2 * M + 3 * M * K
    new_nodes = list(nodes)
    extra = []  # eight-part values (p, m, c) at each added node
    t0 = time.time()
    for x in add:
        tmp_nodes = new_nodes + [x]
        Kt = len(tmp_nodes)
        zt = []
        for q in range(8):
            v = np.asarray(z8[q])
            parts = [v[:head]] + [e[q] for e in extra] + [np.zeros(3 * M), v[head:head + M], v[-1:]]
            zt.append(np.ascontiguousarray(np.concatenate(parts)))
        # the new segment's Taylor steps planned outward from its source node (the planner reads only that node)
        zA_t = s_to_a(np.asarray(zt[0]) + np.asarray(zt[1]), float(D), M, Kt, tmp_nodes)
        sa_t = make_solver(D, M, nodes=tmp_nodes, kt=kw["kt"], kc=kw["kc"], ks=ks, threads=kw["threads"])
        segs = [list(map(float, g)) for g in sa_t.plan(np.ascontiguousarray(zA_t), np.zeros(len(zA_t)),
                                                         float(o["plan_tol"]), float(o["hmax"]))]
        sv = make_solver_s(D, M, tmp_nodes, ks=ks, segs=segs, mob=mob, **kw)
        F = sv.residual_s(zt)
        r0 = Kt * 3 * M
        extra.append([np.ascontiguousarray(np.asarray(F[q])[r0:r0 + 3 * M]) for q in range(8)])
        new_nodes = tmp_nodes
        print(f"  node {x}: the horizon series' sum there, max |p| {np.abs(np.asarray(F[0])[r0:r0 + M]).max():.4e}",
              flush=True)
    Kn = len(new_nodes)
    zn = []
    for q in range(8):
        v = np.asarray(z8[q])
        zn.append(np.ascontiguousarray(np.concatenate([v[:head]] + [e[q] for e in extra] + [v[head:head + M], v[-1:]])))
    zn = o8(zn)
    zs = np.asarray(zn[0]) + np.asarray(zn[1])
    zA = s_to_a(zs, float(D), M, Kn, new_nodes)
    sa = make_solver(D, M, nodes=new_nodes, kt=kw["kt"], kc=kw["kc"], ks=ks, threads=kw["threads"])
    segs = sa.plan(np.ascontiguousarray(zA), np.zeros(len(zA)), float(o["plan_tol"]), float(o["hmax"]))
    segs = [list(map(float, g)) for g in segs]
    mn = dict(meta, nodes=new_nodes, segs=segs, ks=ks, source="form_s.py relayout", relayout_from=os.path.basename(path))
    h8 = held_field(z8, M)
    sh = HeldS(make_solver_s(D, M, new_nodes, ks=ks, segs=segs, mob=mob, kfreeze=3, **kw), M, Kn, h8)
    F = sh.residual_s([np.ascontiguousarray(zn[q]) for q in range(4)])
    b = blocks_s(F, M, Kn)
    print(f"relayout of {os.path.basename(path)} to nodes {new_nodes} (ks {ks}, {sum(len(g) - 1 for g in segs)} Taylor "
          f"steps): the held residual's max |F| per block " + " ".join(f"{x:.1e}" for x in b)
          + f" ({time.time() - t0:.0f} s)", flush=True)
    out = os.path.join(outdir, f"relayout_D{float(D):.4f}.npz")
    save_o(out, zn, mn)
    rec = dict(state=os.path.basename(path), nodes=new_nodes, ks=ks, blocks=b, utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    if int(o["solve"]):
        zt, conv, recs = newton_o_s(sh, zn, 1e-300, int(o["it_max"]), int(o["halvings"]), None, jac="dd", res="dd",
                                    delta_tol=float(o["delta_tol"]))
        F4 = sh.residual_s([np.ascontiguousarray(zt[q]) for q in range(4)])
        Fc = float(np.abs(np.asarray(F4[0]) + np.asarray(F4[1])).max())
        with mp.workdps(60):
            dD = float(mp.mpf(delta_digits(zt, 40)) - mp.mpf(delta_digits(z8, 40)))
        gains = [r["gain"] for r in recs if "gain" in r]
        mn.update(solved=bool(conv), F=Fc, check="qd", delta_gain=gains[-1] if gains else None)
        out = os.path.join(outdir, f"relayout_solved_D{float(D):.4f}.npz")
        save_o(out, zt, mn)
        print(f"  re-solved on the new nodes: {'converged' if conv else 'NOT converged'} in {len(recs)} steps, quad-double "
              f"check max |F| {Fc:.2e}, Delta {delta_digits(zt, 40)} ({dD:+.2e} from the old layout's)", flush=True)
        rec.update(converged=bool(conv), steps=len(recs), F_check=Fc, dDelta=dD)
        if conv:
            drec = direct_line(zt, mn, out, "held", recs[-1].get("F_new") if recs else None, "dd", Fc, "qd",
                               bound=(gains[-1] * Fc if gains else None), commit=o["commit"],
                               extra=dict(relayout_from=os.path.basename(path), layout_dDelta=dD))
            with open(os.path.join(outdir, "direct_s.jsonl"), "a") as fh:
                fh.write(json.dumps(drec) + "\n")
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    return 0


def cmd_regrid(argv):
    """Form-S states on a grid with one more node before the first, one more after the last, and with more points in tau.

    The centre series converges only below a radius that shrinks with D (second solution, #1326: about 0.35 at D 28 and 0.31 at
    D 24, against a first node at 0.3), and past it no kc helps. The new node x gets the centre series' own sum there: the centre
    block of the octo-double residual on the nodes [x, ...] with zeros at x.
    --xh: the same for the horizon series, whose terms fall more slowly as D falls. The new node between the last one and the
    horizon gets the end of the Taylor path from the last node: that segment's block of the residual with zeros at xh (the series'
    sum there would miss the path in the harmonics above kfreeze, whose horizon rows the solve does not impose).
    The values are checked by the state's full residual on the new grid, which must stay at or below --bar (exit 1 otherwise).
    With --xh the horizon block may reach the state's own miss at its old last node in those harmonics (printed as "left out"):
    the path carries that miss on to xh, where it enters the harmonics the solve does impose. Solve such a state again.
    Try jump --mob 1 to 3 first: --mob 8 is for large D. At D 12 the horizon series at x = 0.7 is right to 5.8e-65 with 150 terms at
    --mob 1 and to 1.8e-21 with 300 at --mob 8, and a node at 0.8 raises Delta's gain 40 times (kfreeze 13).
    --M: every field then interpolated in tau to M points (eight parts, at 90 digits; the new harmonics are 0). The result
    is a seed: its residual is that of the old M's truncation and is printed, not judged.

        form_s.py regrid 'STATES' OUTDIR --x 0.2 [--kc 330 --M 48 --bar 1e-20 --threads 2] [--mutate sign]
        form_s.py regrid 'STATES' OUTDIR --xh 0.8 [--x 0.1] ...
    Each state goes to OUTDIR/<name>[_x<x>][_xh<xh>][_M<M>].npz. --mutate=sign gives each new node its value's negative and must
    fail."""
    import glob
    from octo_corrector import load_o, o8, save_o
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(x="", xh="", kc="", M="", bar="1e-20", threads="2", plan_tol="1e-40", hmax="0.05", mutate="none"))
    if not (o["x"] or o["xh"] or o["M"]):
        raise SystemExit("regrid needs --x, --xh or --M")
    outdir, bad = pos[1], 0
    sgn = -1.0 if o["mutate"] == "sign" else 1.0
    os.makedirs(outdir, exist_ok=True)
    require_raw(os.path.join(outdir, "regrid.jsonl"), allow=allow)
    for path in sorted(p for g in pos[0].split(",") for p in glob.glob(g)):
        z8, meta = load_o(path)
        M, nodes = int(meta["M"]), list(meta["nodes"])
        with mp.workdps(60):
            D = mp.mpf(meta["D_str"])
        kc, ks, segs = int(o["kc"] or meta["kc"]), int(meta["ks"]), [list(map(float, g)) for g in meta["segs"]]
        mob, kf = float(meta.get("hmob", 0.0) or 0.0), meta.get("kfreeze", 13)
        kw = dict(kt=int(meta.get("kt", 36)), kc=kc, ks=ks, threads=int(o["threads"]))

        def residual(z, m, nodes, segs, kf=kf):
            return make_solver_s(D, m, nodes, segs=segs, mob=mob, kfreeze=kf, **kw).residual_s(z)

        def plan(z, m, nodes):
            zA = s_to_a(np.asarray(z[0]) + np.asarray(z[1]), float(D), m, len(nodes), nodes)
            segs = make_solver(D, m, nodes=nodes, kfreeze=kf, **kw).plan(np.ascontiguousarray(zA), np.zeros(len(zA)),
                                                                         float(o["plan_tol"]), float(o["hmax"]))
            return [list(map(float, g)) for g in segs]

        def with_node(z, nodes, segs, x, i):
            """(state, nodes, segs) with the node x at place i: its value is residual block i with zeros there"""
            at, new = 2 * M + 3 * M * i, nodes[:i] + [x] + nodes[i:]

            def put(v):
                return o8([np.ascontiguousarray(np.concatenate([np.asarray(q)[:at], e, np.asarray(q)[at:]])) for q, e in zip(z, v)])
            j = 0 if i == 0 else i - 1              # the new segment's place in segs
            seg = [new[j], new[j + 1]]
            if i:                                   # the path to the new node needs its steps before the node has a value
                seg = plan(put([np.asarray(q)[at - 3 * M:at] for q in z]), M, new)[j]
            trial = segs[:j] + [seg] + segs[j:]
            F = residual(put([np.zeros(3 * M)] * 8), M, new, trial)
            zn = put([sgn * np.asarray(F[q])[3 * M * i:3 * M * (i + 1)] for q in range(8)])
            return zn, new, segs[:j] + [plan(zn, M, new)[j]] + segs[j:]
        zn, tag, left = z8, "", 0.0
        if o["x"]:
            if not 0 < float(o["x"]) < nodes[0]:
                raise SystemExit(f"--x {o['x']} is not below the first node {nodes[0]} of {path}")
            zn, nodes, segs = with_node(zn, nodes, segs, float(o["x"]), 0)
            tag += f"_x{float(o['x']):g}"
        if o["xh"]:
            if not nodes[-1] < float(o["xh"]) < 1:
                raise SystemExit(f"--xh {o['xh']} is not between the last node {nodes[-1]} of {path} and the horizon")
            left = blocks_s(residual(zn, M, nodes, segs, M - 1), M, len(nodes))[-2]
            zn, nodes, segs = with_node(zn, nodes, segs, float(o["xh"]), len(nodes))
            tag += f"_xh{float(o['xh']):g}"
        K, name = len(nodes), os.path.basename(path)
        mn = dict(meta, nodes=nodes, segs=segs, kc=kc, source="form_s.py regrid", regrid_from=name)
        if tag:
            b = blocks_s(residual(zn, M, nodes, segs), M, K)
            ok = max(b[:-2] + b[-1:]) <= float(o["bar"]) and b[-2] <= max(float(o["bar"]), left)
            bad += not ok
            mn.update(F=max(b), solved=bool(meta.get("solved")) and max(b) <= float(o["bar"]))
            print(f"{name}: nodes {' '.join(f'{x:g}' for x in nodes)}, kc {kc}: max |F| per block " + " ".join(f"{v:.1e}" for v in b)
                  + (f", left out at the old last node {left:.1e}" if o["xh"] else "")
                  + (": PASS" if ok else f": FAIL (bar {o['bar']})"), flush=True)
        if o["M"] and int(o["M"]) != M:
            M1 = int(o["M"])
            zn = resample_s(zn, M, M1, K)
            segs = plan(zn, M1, nodes)
            b = blocks_s(residual(zn, M1, nodes, segs), M1, K)
            mn, tag = dict(mn, M=M1, solved=False, segs=segs, F=max(b)), tag + f"_M{M1}"
            print(f"  M {M} -> {M1}: max |F| per block " + " ".join(f"{v:.1e}" for v in b), flush=True)
        save_o(os.path.join(outdir, name[:-4] + tag + ".npz"), zn, mn)
    return 1 if bad else 0


def resample_s(z8, M, M1, K):
    """form S's vector on M1 points of the half period: each field's trigonometric interpolant, in eight parts"""
    out = [[] for _ in range(8)]
    with mp.workdps(150):
        cs = [mp.cospi(mp.mpf(j) / (M * M1)) for j in range(2 * M * M1)]
        for nm, sl in groups_s(M, K).items():
            f = [mp.fsum(mp.mpf(float(np.asarray(q)[i])) for q in z8) for i in range(sl.start, sl.stop)]
            odd = nm in ("p1", "mh") or nm[-1] in "pm"
            hs = range(1, M, 2) if odd else range(0, M + 1, 2)
            for i in range(M1):
                v = mp.mpf(0)
                for j in range(M):
                    # sum over the harmonics of cos(h (theta_i - theta_j)), theta = pi i / M1 and pi j / M
                    r = i * M - j * M1
                    v += f[j] * mp.fsum(cs[(h * r) % (2 * M * M1)] * (1 if h in (0, M) else 2) for h in hs)
                v /= M
                for q in range(8):
                    out[q].append(float(v))
                    v -= mp.mpf(out[q][-1])
    for q in range(8):
        out[q].append(float(np.asarray(z8[q])[-1]))
    return [np.ascontiguousarray(np.array(v)) for v in out]


def cmd_mobcheck(argv):
    """The Moebius horizon against the u one at a held state solved with u (#1088's written checks for the port): the
    held system's max |F| per block at the state with the horizon in u (the state's ks) and in the Moebius variable
    (--mob, ks_mob(D) unless --ks), and with the control (mutate 52, z(t) from the wrong map); then held Newton with the
    Moebius horizon from the state, whose Delta must agree with the state's within the residual's grip (pass:
    |Delta_t - Delta_u| <= --tol_delta, 1e-20), while the control's Newton must not (its Delta moves by more)."""
    from octo_corrector import delta_digits, load_o, save_o
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(mob="8", ks="0", threads="2", tol="1e-40", it_max="4", halvings="6", tol_delta="1e-20",
                             control="1", newton="1", jac="qd"))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "mobcheck.jsonl")
    require_raw(log, allow=allow)
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    mob = float(o["mob"])
    ks_t = int(o["ks"]) or ks_mob(float(D))
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], threads=int(o["threads"]), segs=meta["segs"], kfreeze=3)
    h8 = held_field(z8, M)
    su = HeldS(make_solver_s(D, M, nodes, ks=meta["ks"], **kw), M, K, h8)
    st = HeldS(make_solver_s(D, M, nodes, ks=ks_t, mob=mob, **kw), M, K, h8)
    Du = delta_digits(z8, 40)
    print(f"mobcheck at {os.path.basename(path)}: D {float(D):.6g}, Delta {Du}; u ks {meta['ks']}, Moebius a {mob:g} "
          f"ks {ks_t}", flush=True)
    rec = dict(D_str=meta["D_str"], mob=mob, ks_u=meta["ks"], ks_t=ks_t, Delta_u=Du)
    for nm, sv, mu in (("u", su, 0), ("Moebius", st, 0), ("control", st, FS_MUT_MOBIUS_PY)):
        t0 = time.time()
        F = sv.residual_s(list(z8), mu)
        b = blocks_s(F, M, K)
        rec[f"blocks_{nm}"] = b
        print(f"  {nm}: max |F| per block " + " ".join(f"{v:.2e}" for v in b) + f" ({time.time() - t0:.0f} s)",
              flush=True)
    runs = [("Moebius", st)] + ([("control", MutS(st, FS_MUT_MOBIUS_PY))] if int(o["control"]) else [])
    runs = runs if int(o["newton"]) else []
    for nm, sv in runs:
        t0 = time.time()
        zt, conv, recs = newton_o_s(sv, z8, float(o["tol"]), int(o["it_max"]), int(o["halvings"]), None, verbose=True,
                                    jac=o["jac"])
        Dt_ = delta_digits(zt, 40)
        with mp.workdps(60):
            dD = float(mp.mpf(Dt_) - mp.mpf(Du))
        ok = bool(conv) and abs(dD) <= float(o["tol_delta"])
        rec[f"newton_{nm}"] = dict(converged=bool(conv), steps=len(recs), Delta=Dt_, dDelta=dD, s=round(time.time() - t0, 1),
                                   F=[r.get("F") for r in recs])
        print(f"  Newton with the {nm} horizon: {'converged' if conv else 'NOT converged'} in {len(recs)} steps, "
              f"Delta {Dt_}, Delta_t - Delta_u {dD:+.3e}: {'PASS' if ok else 'FAIL'} against {o['tol_delta']} "
              f"({time.time() - t0:.0f} s)", flush=True)
        if nm == "Moebius":
            save_o(os.path.join(outdir, f"mob_D{float(D):.4f}.npz"), zt,
                   dict(meta, ks=ks_t, hmob=mob, source="form_s.py mobcheck", held="5-13 at the state's values"))
    rec["utc"] = time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    return 0


def cmd_fit_check(argv):
    """fit_o on a planted polynomial of degree 2 in 1/(D - 2): states at four D, the value at D 24 to 1e-90, and at degree 0
    a single state back exactly. --mutate f64 rounds the states to float64 first, as jump did before #1326, and must fail."""
    _, o = opts(argv, dict(mutate="none"))
    M, K, D, deg = 4, 2, "24", 2
    rng = np.random.default_rng(1326)
    size = 2 * M + 3 * M * K + M + 1
    with mp.workdps(150):
        c = [[mp.fsum(mp.mpf(float(v)) * mp.mpf(2) ** (-53 * q) for q, v in enumerate(rng.standard_normal(8))) for _ in range(deg + 1)]
             for _ in range(size)]

        def state(Ds, mutate="none"):
            t = 1 / (mp.mpf(Ds) - 2)
            out = [mp.polyval(a, t) for a in c]
            for nm, sl in groups_s(M, K).items():
                odd = nm in ("p1", "mh") or nm[-1] in "pm"
                for u in range(sl.start, sl.stop):
                    out[u] = out[u] * mp.sqrt(t) if odd else 1 + out[u] * t
            parts = []
            for _ in range(8):
                f = [float(v) for v in out]
                parts.append(np.array(f if mutate == "none" or not parts else [0.0] * size))
                out = [v - mp.mpf(x) for v, x in zip(out, f)]
            return parts

        def value(z):
            return [mp.fsum(mp.mpf(float(q[u])) for q in z) for u in range(size)]
        want = value(state(D))
        got = value(fit_o([(d, state(d, o["mutate"])) for d in ("26", "28", "30", "32")], mp.mpf(D), deg, M, K))
        err = max(abs(a - b) for a, b in zip(got, want))
        one = state("26")
        same = max(abs(a - b) for a, b in zip(value(fit_o([("26", one)], mp.mpf(26), 0, M, K)), value(one)))
    ok = err < mp.mpf("1e-90") and same < mp.mpf("1e-110")
    print(f"fit_o: planted degree {deg} from D 26 .. 32 at D {D}: largest error {mp.nstr(err, 3)}; one state at degree 0: "
          f"{mp.nstr(same, 3)}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


FS_MUT_MOBIUS_PY = 52  # form_s.rs FS_MUT_MOBIUS


class MutS:
    """a form-S solver (or HeldS) whose residual_s and newton_s always run with one Ctx::mutate code"""

    def __init__(self, s, mutate):
        self.s, self.mu = s, mutate

    @property
    def size_s(self):
        return self.s.size_s

    def residual_s(self, z, mutate=0):
        return self.s.residual_s(z, self.mu)

    def newton_s(self, z, mutate=0):
        return self.s.newton_s(z, self.mu)


def cmd_top_check(argv):
    """python3 form_s.py top_check [--mutate fixed]: a planted top harmonic, 5e-7 of its field, must be read at M 32, 48
    and 64. --mutate fixed reads harmonics 29 to 32 at every M and must fail."""
    _, o = opts(argv, dict(mutate="none"))
    bad = 0
    for M in (32, 48, 64):
        g = groups_s(M, 3)
        z = np.zeros(max(sl.stop for sl in g.values()) + 1)
        th = np.pi * np.arange(M) / M
        for nm, sl in g.items():
            odd = nm in ("p1", "mh") or nm[-1] in "pm"
            for q in range(sl.start, sl.stop, M):
                z[q:q + M] = np.cos(th) + 1e-6 * np.cos((M - 1) * th) if odd else 1 + 1e-6 * np.cos((M - 2) * th)
        top = top_harmonics([z], M, 3, at=32 if o["mutate"] == "fixed" else None)
        worst = max(abs(v[0] / 5e-7 - 1) for v in top.values())
        bad += worst > 1e-6
        print(f"{'ok  ' if worst <= 1e-6 else 'FAIL'} M {M}: the planted top harmonic is off by {worst:.1e} of itself", flush=True)
    return 1 if bad else 0


def main():
    cmd = sys.argv[1]
    return dict(check=cmd_check, cond=cmd_cond, jump=cmd_jump, planted=cmd_planted, release=cmd_release,
                release_ls=cmd_release_ls, release_joint=cmd_release_joint, mobcheck=cmd_mobcheck,
                relayout=cmd_relayout, regrid=cmd_regrid, fit_check=cmd_fit_check,
                floor_check=cmd_floor_check, top_check=cmd_top_check)[cmd](sys.argv[2:])


if __name__ == "__main__":
    sys.exit(main())
