#!/usr/bin/env python3
"""A form-S seed at any D from the corrected NNLO closed form (#1092; notes/SECOND_ORDER.md 1.2, criteria in the raw
folder I1092-mac/README.md).

    beta~_D(theta) = sqrt(2 (1 + 1/n)) (F + K1/(2n) + K2/(2n^2)),   n = D - 2,

F the tuned D = infinity profile, K1 and K2 refitted on stored central profiles (solver/inner_pert/nnlo_closed_form.py's
fit, here through solver/proof/la.py), goes into the corrected NNLO (nnlo_vs_solution.model_fields, order 3), which
gives f, Pi, Psi at x = 0, at the nodes and at x = 1. Form S's unknowns follow from model.rs's map (Pi = (p - m)/(sqrt2
x), Psi = (p + m)/(sqrt2 x^2), f = c):

    p = (x Pi + x^2 Psi)/sqrt2,  m = (x^2 Psi - x Pi)/sqrt2,  c = f,  p1 = Pi(tau, 0)/sqrt2,  c0 = f(tau, 0),
    m_h = (Psi - Pi)(tau, 1)/sqrt2,

with the time origin moved so that p1's fundamental is a multiple of cos theta (hp's phase row, sum_j sin(theta_j)
p1_j = 0) of a given sign. Delta is Track C's (hp/track_c.py). B = 1/a^2 is not an unknown of form S: the kernel slaves
it (form_s.rs), so the seed violates neither constraint. c is an unknown of form S with its own x equation, so it is
the NNLO's f, not slaved.

    python3 nnlo_seed.py extract OUTDIR STATE.npz ... [--steps=plan|0.02]    fields of form-S states (as form A, a
                                                          slaved at 40 digits) and form-A states -> OUTDIR/fields_D*.npz
                                                          (nnlo_vs_solution), Taylor steps of the solver's plan;
                                                          exit 1 on a field that is not finite or above 1e3
    python3 nnlo_seed.py predict FIELDS... --test=FIELDS,... [--dmax=200 --kmax=6 --dlo=20 --free=0 --kout=K.json
        --json=F]
                                                          B1 and C1: refit on D <= dmax, R(Omega) at the test states
    python3 nnlo_seed.py planted_fit FIELDS... --test=FIELDS,... [--json=F]     P2: the same on planted fields
    python3 nnlo_seed.py seed --D=250 --layout=STATE.npz --K=K.json [--Kfit=K_Ffit.json] [--alt=a:START.npz,b:GLOB]
        [--threads=4] [--nodes=state|0.7] [--json=F]      B2: max|F| and dist of the NNLO seed (K1K2, K1, F fitted) and
                                                          of the alternatives in the layout of STATE (its D overridden
                                                          by --D): (a) a stored start, (b) a degree-3 fit in 1/n of the
                                                          states of GLOB (;-separated), (c) the highest of them
                                                          rescaled
    python3 nnlo_seed.py planted --state=STATE.npz [--delta=1e-6] [--mutate=phase|pm] [--json=F]    P1
    python3 nnlo_seed.py relayout --state=STATE.npz --x=X [--dd=1] [--mutate=keep]    R: the last node moved by its
                                                          horizon series
    python3 nnlo_seed.py table RAWDIR [--out=data]        data/nnlo_seed_b1.csv, nnlo_seed_b2.csv from RAWDIR/I1092-mac
    python3 nnlo_seed.py plot [--o=data/nnlo_seed_b2.svg]  the starting max|F| of the seeds against D
    python3 nnlo_seed.py plot_r [--o=data/nnlo_seed_r.svg]  R(Omega) of the closed form against D

predict exits 1 when B1 or C1 fails, planted_fit when a P2 criterion fails, planted when a P1 criterion fails and
relayout when R fails (with --mutate, 0 only when the check fails, i.e. the control fires).
"""
import glob
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "solver", "inner_pert"))
sys.path.insert(0, os.path.join(REPO, "solver", "proof"))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import nnlo_closed_form as CF  # noqa: E402
import nnlo_vs_solution as NV  # noqa: E402

R2 = math.sqrt(2.0)
LAW = (2.81e-4, 199.0, 3.02)        # R(Omega) at D 200 and its exponent in eps (SECOND_ORDER 1.2; eeg_consistency.py)


def arg(argv, name, default=None):
    return CF.arg(argv, name, default)


def law(D):
    """the eps^3.02 law of R(Omega) from D 200 (an extrapolation of a measured law, not a bound)"""
    r0, d0, p = LAW
    return r0 * (d0 / (D - 1.0)) ** p


# ------------------------------------------------------------------ the fit of K1, K2 through la.lstsq
def refit(profs, F, kmax=6, dlo=20.0, dmax=200.0, free=False):
    """a[k-1, nu] (k = 1..kmax): F_n,nu - F_nu = sum a_k n^-k over the profiles with dlo <= D <= dmax, harmonic by
    harmonic and real and imaginary parts apart, by la.lstsq (columns scaled to unit max, as nnlo_closed_form.fit_K);
    free: the intercept F is fitted too (nnlo_closed_form's "F fitted too", no D = infinity input), returned as F_fit"""
    import la
    use = [p for p in profs if dlo <= p["D"] <= dmax]
    t = np.array([1.0 / p["n"] for p in use])
    A = np.array(([np.ones_like(t)] if free else []) + [t ** k for k in range(1, kmax + 1)]).T
    sc = np.abs(A).max(axis=0)
    Y = np.array([p["chat"] for p in use]) - (0 if free else F[None, :])
    a = np.zeros((A.shape[1], Y.shape[1]), dtype=complex)
    conds = []
    for j in range(Y.shape[1]):
        for part, unit in ((np.real, 1.0), (np.imag, 1j)):
            r = la.lstsq(A / sc, part(Y[:, j]), cov=False)
            a[:, j] += unit * np.asarray(r.x) / sc
            conds.append(float(r.cond))
    res = Y - A @ a
    out = dict(a=a[1:] if free else a, D=[p["D"] for p in use], kmax=kmax, dlo=dlo, dmax=dmax, n_states=len(use),
               max_res=float(np.abs(res).max()), cond=max(conds), free=free)
    if free:
        out["F_fit"] = a[0]
    return out


def save_K(path, F, a, info):
    js = dict(what="the closed form's F and a_k (F_n = F + sum_k a_k n^-k, K_k = 2 a_k), refitted for #1092",
              nus=[int(v) for v in CF.nus()], F=[[float(z.real), float(z.imag)] for z in F],
              a=[[[float(z.real), float(z.imag)] for z in row] for row in a],
              fit={k: v for k, v in info.items() if k not in ("a", "F_fit")})
    with open(path, "w") as fh:
        json.dump(js, fh, indent=1)


def load_K(path):
    js = json.load(open(path))
    F = np.array([complex(*v) for v in js["F"]])
    a = np.array([[complex(*v) for v in row] for row in js["a"]])
    return F, a, js


# ------------------------------------------------------------------ B1: the refit's prediction at the test states
def variants():
    return {"K1K2 (B1)": {1: 1, 2: 1}, "K1, K2 dropped (C1)": {1: 1}, "F alone": {},
            "K2 x -1": {1: 1, 2: -1}}


def cmd_predict(argv, planted=False):
    files = [a for a in argv if not a.startswith("--")]
    test = [t for t in arg(argv, "test", "").split(",") if t]
    kmax, dlo, dmax = int(arg(argv, "kmax", 6)), float(arg(argv, "dlo", 20)), float(arg(argv, "dmax", 200))
    F = CF.tuned_F()
    recs, profs = CF.load(files)
    trecs = sorted([NV.load_fields(f) for f in test], key=lambda r: r["D"])
    a_true = None
    if planted:
        # P2: every state's fields (fit and test) replaced by the corrected NNLO of nnlo_closed_form's planted profile
        # (known a_k, a series in 1/n that does not end), shifted by a known phase, plus its known remainder
        recs = CF.planted_records(recs, F, 1.0)
        trecs = CF.planted_records(trecs, F, 1.0)
        profs = [CF.profile(r) for r in recs]
        a_true = CF.plant_a(F)
    tprofs = [CF.profile(r) for r in trecs]
    free = arg(argv, "free", "0") == "1"
    fit = refit(profs, F, kmax, dlo, dmax, free)
    # information: nnlo_closed_form's own fit (np.linalg.lstsq) on the same states
    ref = CF.fit_K([p for p in profs if p["D"] <= dmax], F, kmax, dlo, free=free)
    if free:
        # F fitted as the intercept: the closed form then uses no D = infinity input
        print(f"F fitted (free intercept): |F_1| ratio to the tuned profile's - 1 {abs(fit['F_fit'][0]) / abs(F[0]) - 1:+.3e}",
              flush=True)
        F = fit["F_fit"]
    dfit = float(np.abs(ref["a"] - fit["a"]).max() / np.abs(fit["a"]).max())
    print(f"refit: {fit['n_states']} states, D {fit['D'][0]:g} .. {fit['D'][-1]:g}, kmax {kmax}; max residual "
          f"{fit['max_res']:.2e}, cond {fit['cond']:.2e}; against np.linalg.lstsq's fit max |da|/max|a| {dfit:.1e}",
          flush=True)
    K = CF.k_summary(fit["a"], "refit", F)
    print(f"  A1 {K['A1']:.5f}  A2 {K['A2']:.4f}  K1_3 {CF.fmt_c(K['K1_3'])}  K2_3 {CF.fmt_c(K['K2_3'])}", flush=True)
    rows = []
    for r, pr in zip(trecs, tprofs):
        row = dict(D=r["D"], law=law(r["D"]), src=os.path.basename(r["path"]))
        for name, ks in variants().items():
            for dl in ("series", "state"):
                R = CF.rel_rms(r, CF.cf_fields(r, pr, F, fit["a"], ks, "full", dl))
                row[f"{name}|{dl}"] = R
            if a_true is not None:
                row[f"{name}|true"] = CF.rel_rms(r, CF.cf_fields(r, pr, F, a_true, ks, "full", "series"))
        row["floor"] = CF.rel_rms(r, NV.model_fields(*NV.beta_tilde(r), r["xs"], "corrected", 3))
        row["profile_err"] = CF.profile_err(r, pr, F, fit["a"], {1: 1, 2: 1})
        rows.append(row)
    print("\n== R(Omega) = rms(Omega_sol - Omega_cf)/rms(Omega_sol), Delta(n) series (state Delta in brackets); "
          "L = 2.81e-4 (199/(D - 1))^3.02")
    for row in rows:
        print(f"  D {row['D']:.4f} ({row['src']}): L {row['law']:.3e}; exact profile (floor) {row['floor']['Om']:.3e}; "
              f"profile error {row['profile_err']:.2e}")
        for name in variants():
            Rs, Rt = row[f"{name}|series"]["Om"], row[f"{name}|state"]["Om"]
            extra = f"  true K {row[f'{name}|true']['Om']:.4e}" if a_true is not None else ""
            print(f"    {name:22s} R {Rs:.4e} ({Rt:.4e})  R/L {Rs / row['law']:6.3f}{extra}")
    ver = []
    if planted:
        for k, tol in ((1, 1e-3), (2, 3e-2)):
            for j, v in enumerate((1, 3)):
                dev = float(abs(fit["a"][k - 1][j] - a_true[k - 1][j]) / abs(a_true[k - 1][j]))
                ver.append(dict(c=f"P2 a_{k},{v} within {tol:g}", v=dev, ok=dev <= tol))
        for row in rows:
            rf, rt = row["K1K2 (B1)|series"]["Om"], row["K1K2 (B1)|true"]["Om"]
            ver.append(dict(c=f"P2 D {row['D']:.4f}: R with fitted K within 5% of R with true K", v=abs(rf / rt - 1),
                            ok=abs(rf / rt - 1) <= 0.05))
    else:
        for row in rows:
            q = row["K1K2 (B1)|series"]["Om"] / row["law"]
            ver.append(dict(c=f"B1 D {row['D']:.4f}: L/2 <= R <= 2L", v=q, ok=0.5 <= q <= 2.0))
            ver.append(dict(c=f"B1-seed D {row['D']:.4f}: R <= 2L", v=q, ok=q <= 2.0))
            q1 = row["K1, K2 dropped (C1)|series"]["Om"] / row["law"]
            ver.append(dict(c=f"C1 D {row['D']:.4f}: K2 dropped misses, R > 2L", v=q1, ok=q1 > 2.0))
    print("\n== verdicts")
    for v in ver:
        v["ok"] = bool(v["ok"])
        print(f"   {v['c']:62s} {v['v']:10.4g}  {'PASS' if v['ok'] else 'FAIL'}")
    kout = arg(argv, "kout")
    if kout:
        save_K(kout, F, fit["a"], fit)
        print(f"wrote {kout}")
    js = arg(argv, "json")
    if js:
        with open(js, "w") as fh:
            json.dump(dict(fit={k: v for k, v in fit.items() if k not in ("a", "F_fit")}, K=K, np_fit_rel_diff=dfit, rows=rows,
                           verdicts=ver, planted=planted), fh, indent=1,
                      default=lambda z: [z.real, z.imag] if isinstance(z, complex) else str(z))
        print(f"wrote {js}")
    if not trecs:
        print("\nno test states: the refit only")
        return 0
    if planted:
        ok = all(v["ok"] for v in ver)
    else:
        ok = all(v["ok"] for v in ver if v["c"].startswith(("B1 ", "C1")))
    print("\n" + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ------------------------------------------------------------------ fields of stored states (B1's test states)
def horizon_q_s(z8, meta, x, threads=4):
    """nnlo_vs_solution.horizon_q for a form-S state: p, m, a, c at x >= the last node from form S's own horizon series
    (the state's Moebius variable or u), as the horizon block of a two-node form-S solver whose last node is x and whose
    node states are zero (the block is the series minus the node), in double-double; a = 1/sqrt(B) with B - 1 from the
    slaving (omega D_e - (n - 1) - q) (B - 1) = q, q = ((x - c) p^2 + (x + c) m^2)/x, in float64, a - 1 kept apart.
    Returns (4 parts, 4 fields, M) as horizon_q does."""
    import form_s as FS
    M, K = int(meta["M"]), len(meta["nodes"])
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    x0 = x - 0.01
    s = FS.make_solver_s(D, M, [x0, x], kt=int(meta.get("kt", 36)), kc=8, ks=int(meta["ks"]), threads=threads,
                         kfreeze=None, segs=[[x0, x]], mob=float(meta.get("hmob") or 0.0))
    L = 9 * M + 1
    v = []
    for q in z8[:2]:
        q = np.asarray(q)
        w = np.zeros(L)
        w[:2 * M] = q[:2 * M]
        o = 2 * M + 3 * M * K
        w[8 * M:9 * M] = q[o:o + M]
        w[-1] = q[-1]
        v.append(np.ascontiguousarray(w))
    F = s.residual_s(v)
    blk = [np.asarray(F[i])[6 * M:9 * M].reshape(3, M) for i in range(2)]
    p, m, c = (blk[0][j] + blk[1][j] for j in range(3))
    q = ((x - c) * p * p + (x + c) * m * m) / x
    n1 = float(D) - 3.0
    om = 2 * np.pi / (float(np.asarray(z8[0])[-1]) + float(np.asarray(z8[1])[-1]))
    X = np.linalg.solve(om * FS.dmat_even(M)[0] - np.diag(n1 + q), q)
    am1 = -X / (np.sqrt(1 + X) * (1 + np.sqrt(1 + X)))
    out = np.zeros((4, 4, M))
    for j, k in ((0, 0), (1, 1), (3, 2)):
        out[0, j], out[1, j] = blk[0][k], blk[1][k]
    out[0, 2], out[1, 2] = 1.0, am1
    return out


HORIZON_Q_A = NV.horizon_q


def cmd_extract(argv):
    from octo_corrector import load_o
    import form_s as FS
    out_dir = argv[0]
    os.makedirs(out_dir, exist_ok=True)
    if arg(argv, "steps", "plan") == "plan":
        NV._make = lambda meta, nodes, kc=None, _m=NV._make: _PlanSteps(_m(meta, nodes, kc))
    bad = 0
    for p in [a for a in argv[1:] if not a.startswith("--")]:
        z8, meta = load_o(p)
        src = p
        if meta.get("form") == "S":
            # form S as form A's vector (a slaved at 40 digits, form_s.form_a_dd) on the state's nodes, for
            # nnlo_vs_solution.state_fields; the kernel's form-A horizon series in u then gives x >= the last node
            zh, zl = FS.form_a_dd(z8, meta)
            ma = {k: v for k, v in meta.items() if k not in ("segs", "form", "hmob")}
            src = os.path.join(out_dir, "formA_" + os.path.basename(p))
            np.savez(src, zh=zh, zl=zl, meta=json.dumps(ma))
            # x >= the last node from form S's horizon series: form A's u series diverges there (overflow at D 245.6,
            # ks 790, in the first run)
            NV.horizon_q = lambda z, meta_, x, z8=z8, meta=meta: horizon_q_s(z8, meta, x)
        elif arg(argv, "horizon", "s") == "s":
            # a form-A state: x >= the last node from form S's Moebius series (a = 8, ks 1.5 n + 20) on the state with a
            # and a_h dropped (form_s.a_to_s); form A's u series in quad-double diverges at the held chain states of
            # D 245.6 and 263.6 (continuity 2e57 and 8e160 in the first run)
            zs = FS.a_to_s(z8, int(meta["M"]), len(meta["nodes"]))
            ms = dict(meta, hmob=8.0, ks=FS.ks_mob(meta["D"]), D_str=meta.get("D_str", repr(meta["D"])))
            NV.horizon_q = lambda z, meta_, x, zs=zs, ms=ms: horizon_q_s(zs, ms, x)
        else:
            NV.horizon_q = HORIZON_Q_A
        t0 = time.time()
        r = NV.state_fields(src)
        name = os.path.join(out_dir, f"fields_D{r['D']:.4f}_{meta.get('form', 'A')}.npz")
        np.savez(name, D=r["D"], Delta=r["Delta"], M=r["M"], xs=r["xs"], **r["fields"],
                 info=json.dumps(dict(cont=r["cont"], low_coeffs=r["low_coeffs"], meta={k: v for k, v in r["meta"].items()
                                                                                       if k != "segs"},
                                      source=os.path.abspath(p), form=meta.get("form", "A"))))
        print(f"{os.path.basename(p)}: D {r['D']:.6f} form {meta.get('form', 'A')} Delta {r['Delta']:.12f}  continuity "
              f"centre {max(r['cont']['centre'].values()):.1e} horizon {max(r['cont']['horizon'].values()):.1e} "
              f"(horizon block {r['cont']['horizon_block']:.1e})  low {r['low_coeffs']:.1e} -> {name} "
              f"[{time.time() - t0:.1f} s]", flush=True)
        big = {k: float(np.nanmax(np.abs(v))) for k, v in r["fields"].items()}
        nonfin = sum(int((~np.isfinite(v)).sum()) for v in r["fields"].values())
        if nonfin or max(big.values()) > 1e3:
            bad += 1
            print(f"  FIELDS BAD: {nonfin} non-finite values, largest |field| {max(big.values()):.2e}", flush=True)
    return 1 if bad else 0


class _PlanSteps:
    """a form-A solver whose integrate takes, between the points asked for, the Taylor steps of the solver's own plan
    (set_segs): nnlo_vs_solution.state_fields steps by 0.02, which diverges past D 263 (fields of 1e12 to 1e95 and NaN
    at D 300, 1000, 2000)"""

    def __init__(self, s):
        self._s, self._pts = s, []

    def __getattr__(self, k):
        return getattr(self._s, k)

    def set_segs(self, segs):
        self._pts = sorted({float(q) for g in segs for q in g})
        return self._s.set_segs(segs)

    def integrate(self, zh, zl, sh, sl, pts):
        a, b = float(pts[0]), float(pts[-1])
        ref = sorted(set(map(float, pts)) | {q for q in self._pts if a < q < b})
        return self._s.integrate(zh, zl, sh, sl, ref)


# ------------------------------------------------------------------ the seed
def shift(b, phi, odd):
    """b(theta + phi) of a half-grid field (antiperiodic if odd, else periodic), by its Fourier series"""
    M = len(b)
    full = np.r_[b, -b] if odd else np.r_[b, b]
    c = np.fft.rfft(full)
    k = np.arange(len(c))
    return np.fft.irfft(c * np.exp(1j * k * phi), n=2 * M)[:M]


def fundamental(b):
    """the coefficient of e^{i theta} of an antiperiodic half-grid field (b = sum 2 Re(c_nu e^{i nu theta}))"""
    M = len(b)
    return (np.fft.rfft(np.r_[b, -b]) / (2 * M))[1]


def fields_to_s(fl, nodes, Delta, sign=1.0, mutate="none"):
    """form S's vector (float64, Delta's low part apart) from fields on x = 0, nodes..., 1 (rows of fl['Pi'], fl['Psi'],
    fl['f'], each (K + 2, M)): the time origin moved so that p1's fundamental is sign x |c_1| cos theta, then the map
    of the module docstring. mutate: 'phase' skips the move, 'pm' swaps p and m (P1's controls)"""
    Pi, Psi, f = (np.asarray(fl[k], dtype=float) for k in ("Pi", "Psi", "f"))
    c1 = fundamental(Pi[0])
    phi = (0.0 if sign > 0 else math.pi) - math.atan2(c1.imag, c1.real)
    if mutate != "phase":
        Pi = np.array([shift(v, phi, True) for v in Pi])
        Psi = np.array([shift(v, phi, True) for v in Psi])
        f = np.array([shift(v, phi, False) for v in f])
    pieces = [Pi[0] / R2, f[0]]
    for i, x in enumerate(nodes):
        p = (x * Pi[i + 1] + x * x * Psi[i + 1]) / R2
        m = (x * x * Psi[i + 1] - x * Pi[i + 1]) / R2
        pieces += [m, p, f[i + 1]] if mutate == "pm" else [p, m, f[i + 1]]
    pieces += [(Psi[-1] - Pi[-1]) / R2]
    z = np.concatenate(pieces + [np.array([float(Delta)])])
    lo = np.zeros_like(z)
    lo[-1] = float(mp.mpf(Delta) - mp.mpf(float(Delta)))
    return z, lo, phi


def nnlo_fields(D, M, nodes, F, a, kscale, Delta):
    """the corrected NNLO's f, Omega, Pi, Psi at x = 0, nodes..., 1 on M tau points, with beta~_D of the closed form in
    its own gauge (fundamental ~ sin theta) and omega = 2 pi/Delta"""
    n = float(D) - 2.0
    eps = 1.0 / (float(D) - 1.0)
    c = CF.cf_coeffs(n, F, a, kscale)
    b = np.sqrt(2 * (1 + 1 / n)) * CF.synth(c, M)
    bt = NV.tau_derivs(b, float(Delta))
    xs = np.array([0.0] + [float(x) for x in nodes] + [1.0])
    return NV.model_fields(eps, bt, xs, "corrected", 3)


def state_node_fields(z, meta):
    """a form-S state's own fields at x = 0, nodes..., 1 in fields_to_s's convention (Pi, Psi from p, m; f = c;
    at x = 0 Pi = sqrt2 p1, f = c0; at x = 1 Pi = 0, Psi = sqrt2 m_h so that (Psi - Pi)/sqrt2 = m_h)"""
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    Pi, Psi, f = np.zeros((K + 2, M)), np.zeros((K + 2, M)), np.zeros((K + 2, M))
    Pi[0], f[0] = R2 * z[:M], z[M:2 * M]
    for i, x in enumerate(nodes):
        b = 2 * M + 3 * M * i
        p, m, c = z[b:b + M], z[b + M:b + 2 * M], z[b + 2 * M:b + 3 * M]
        Pi[i + 1], Psi[i + 1], f[i + 1] = (p - m) / (R2 * x), (p + m) / (R2 * x * x), c
    o = 2 * M + 3 * M * K
    Psi[-1] = R2 * z[o:o + M]
    f[-1] = 1.0
    return dict(Pi=Pi, Psi=Psi, f=f)


def groups(M, K):
    import form_s as FS
    return FS.groups_s(M, K)


def dist(z, zref, M, K):
    """per group max |z - zref| / max |zref|, and |Delta - Delta_ref|"""
    out = {}
    for g, sl in groups(M, K).items():
        den = float(np.abs(zref[sl]).max())
        out[g] = float(np.abs(z[sl] - zref[sl]).max() / den) if den > 0 else float(np.abs(z[sl]).max())
    out["Delta"] = float(abs(z[-1] - zref[-1]))
    out["max"] = max(v for k, v in out.items() if k != "Delta")
    return out


def summary_dist(d):
    pm = max(v for k, v in d.items() if k[-1:] in "pm" and k.startswith("n"))
    cc = max(v for k, v in d.items() if k[-1:] == "c" and k.startswith("n"))
    return dict(p1=d["p1"], c0=d["c0"], pm=pm, c=cc, mh=d["mh"], Delta=d["Delta"], max=d["max"])


def solver_for(meta, D_str, threads, ks=None, segs=None, nodes=None):
    import form_s as FS
    with mp.workdps(60):
        D = mp.mpf(D_str)
    M = int(meta["M"])
    nodes = list(meta["nodes"]) if nodes is None else nodes
    kf = meta.get("kfreeze")
    s = FS.make_solver_s(D, M, nodes, kt=int(meta.get("kt", 36)), kc=int(meta.get("kc", 146)),
                         ks=int(ks or meta["ks"]), threads=threads, kfreeze=None if kf in (None, "none") else int(kf),
                         segs=segs if segs is not None else meta["segs"], mob=float(meta.get("hmob") or 0.0))
    return s


def max_F(s, zh, zl):
    F = s.residual_s([np.ascontiguousarray(zh), np.ascontiguousarray(zl)])
    v = np.asarray(F[0]) + np.asarray(F[1])
    return float(np.abs(v).max()), v


def track_c_delta(D, _cache={}):
    """Track C's Delta at D (hp/track_c.py's estimate, as notes/LIT_GAPS_LARGED.md's lead 1 calls it): (mpf, E)"""
    import track_c as T
    if "fits" not in _cache:
        real = T.load_real()
        _cache["fits"] = T.all_fits(real)
    e = T.estimate(_cache["fits"], float(D))
    with mp.workdps(40):
        v = mp.mpf(e["value"].mid().str(30, radius=False))
    return v, float(e["E"])


def state_sign(z, M):
    return 1.0 if fundamental(z[:M]).real >= 0 else -1.0


def resample_s(z, M0, M, K):
    """a form-S vector (float64) from M0 to M tau points, group by group (p1, p, m, m_h odd; c0, c even)"""
    import form_s as FS
    if M0 == M:
        return np.array(z)
    from hpkernel.driver import resample
    out = []
    for g, sl in FS.groups_s(M0, K).items():
        v = z[sl]
        odd = g in ("p1", "mh") or g[-1] in "pm"
        out.append(resample(np.r_[v, -v] if odd else np.r_[v, v], M))
    return np.concatenate(out + [z[-1:]])


def move_last(z8, m, nodes, keep=False, dd=False):
    """a form-S state on nodes whose last one lies beyond its own: p, m, c there from its horizon series
    (horizon_q_s); the other nodes must be its own. keep: the old node values kept (relayout's control). Returns the
    float64 sum, or with dd the two parts (zh, zl)"""
    old = list(m["nodes"])
    if old[:-1] != list(nodes[:-1]) or nodes[-1] < old[-1]:
        raise SystemExit(f"nodes {old} cannot be moved to {nodes}")
    zh, zl = np.array(z8[0]), np.array(z8[1])
    if not keep:
        H = horizon_q_s(z8, m, float(nodes[-1]))
        M, K = int(m["M"]), len(old)
        b = 2 * M + 3 * M * (K - 1)
        for j, k in ((0, 0), (1, 1), (2, 3)):
            zh[b + j * M:b + (j + 1) * M] = H[0, k]
            zl[b + j * M:b + (j + 1) * M] = H[1, k]
    return (zh, zl) if dd else zh + zl


def cmd_relayout(argv):
    """R: a state's last node moved by move_last, hp's residual at the state's D on the new nodes (Taylor steps planned
    from the moved state), the moved state in float64 or with --dd=1 in double-double. Pass: max|F| <= 1e-12;
    --mutate=keep must give max|F| >= 1e-6"""
    from octo_corrector import load_o
    z8, m = load_o(arg(argv, "state"))
    x = float(arg(argv, "x"))
    mut = arg(argv, "mutate", "")
    nodes = list(m["nodes"])[:-1] + [x]
    th = int(arg(argv, "threads", "4"))
    dd = arg(argv, "dd", "0") == "1"
    s0 = solver_for(m, m["D_str"], th)
    f0, _ = max_F(s0, np.asarray(z8[0]), np.asarray(z8[1]))
    f64, _ = max_F(s0, np.asarray(z8[0]) + np.asarray(z8[1]), np.zeros(len(z8[0])))
    zh, zl = move_last(z8, m, nodes, keep=(mut == "keep"), dd=True)
    if not dd:
        zh, zl = zh + zl, np.zeros_like(zh)
    segs = plan_segs(zh + zl, m["D_str"], m, nodes, int(m["ks"]), th)
    s = solver_for(m, m["D_str"], th, segs=segs, nodes=nodes)
    f, v = max_F(s, zh, zl)
    import form_s as FS
    blk = FS.blocks_s([v, np.zeros_like(v)], int(m["M"]), len(nodes))
    blocks = [blk[0], max(blk[1:-3]), blk[-3], blk[-2]]
    print(f"D {m['D_str']}: last node {m['nodes'][-1]} -> {x}{' (old values kept)' if mut == 'keep' else ''}; "
          f"{len(segs)} Taylor steps; max|F| own layout {f0:.3e} (rounded to float64 {f64:.3e}), moved "
          f"{'in double-double' if dd else 'in float64'} {f:.3e} (rows: centre {blocks[0]:.1e}, segments but the last "
          f"{blocks[1]:.1e}, last segment {blocks[2]:.1e}, horizon {blocks[3]:.1e})")
    ok = f >= 1e-6 if mut == "keep" else f <= 1e-12
    print(("control fires" if ok else "CONTROL DOES NOT FIRE") if mut else ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def extrap_b(paths, D, M, K, deg=3, nodes=None):
    """alternative (b): form_s.py jump's guess, a degree-deg fit in 1/n of the scaled form-S states (form_s.scale_s),
    by la.polyfit, resampled to M; returns (z, spread against degree deg - 1, the states' D). nodes: the target's nodes;
    a last node beyond the states' own takes each state's p, m, c there from its horizon series (horizon_q_s), the
    others must be the states' own"""
    import form_s as FS
    import la
    from octo_corrector import load_o
    rows = []
    for p in paths:
        z8, m = load_o(p)
        z = np.asarray(z8[0]) + np.asarray(z8[1])
        if nodes is not None and list(m["nodes"]) != list(nodes):
            z = move_last(z8, m, nodes)
        rows.append((float(m["D"]), z, int(m["M"])))
    rows.sort()
    M0 = rows[0][2]
    Y = np.array([FS.scale_s(z, d, M0, K) for d, z, _ in rows])
    t = np.array([1.0 / (d - 2.0) for d, _, _ in rows])
    tt = 1.0 / (float(D) - 2.0)
    if deg == 0:
        # one state rescaled: form_s.scale_s at its D, unscale_s at the target D
        z = FS.unscale_s(Y.mean(axis=0), float(D), M0, K)
        return resample_s(z, M0, M, K), float("nan"), [d for d, _, _ in rows]
    y = np.array([np.polyval(la.polyfit(t, Y[:, j], deg), tt) for j in range(Y.shape[1])])
    y1 = np.array([np.polyval(la.polyfit(t, Y[:, j], deg - 1), tt) for j in range(Y.shape[1])])
    z = FS.unscale_s(y, float(D), M0, K)
    z1 = FS.unscale_s(y1, float(D), M0, K)
    return resample_s(z, M0, M, K), float(np.abs(z1 - z)[:-1].max()), [d for d, _, _ in rows]


def plan_segs(zS, D_str, meta, nodes, ks, threads):
    """Taylor steps planned from a float64 form-S vector, as form_s.py jump plans them (form A's plan on s_to_a)"""
    import form_s as FS
    from hpkernel.driver import make_solver
    with mp.workdps(60):
        D = mp.mpf(D_str)
    M = int(meta["M"])
    zA = FS.s_to_a(zS, float(D), M, len(nodes), nodes)
    sa = make_solver(D, M, nodes=nodes, kt=int(meta.get("kt", 36)), kc=int(meta.get("kc", 146)), ks=ks,
                     threads=threads)
    segs = sa.plan(np.ascontiguousarray(zA), np.zeros(len(zA)), float(meta.get("plan_tol", 1e-40)), 0.05)
    return [list(map(float, g)) for g in segs]


def cmd_seed(argv):
    from octo_corrector import load_o
    import form_s as FS
    D_str = arg(argv, "D")
    threads = int(arg(argv, "threads", 4))
    lay = arg(argv, "layout")
    z8, meta = load_o(lay)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    same_D = abs(float(meta["D"]) - float(D_str)) < 1e-9
    if arg(argv, "nodes", "state") != "state":
        nodes = [round(0.3 + 0.1 * i, 12) for i in range(4)] + [float(arg(argv, "nodes"))]
        same_D = False
    K = len(nodes)
    ks = int(arg(argv, "ks", 0)) or (int(meta["ks"]) if abs(float(meta["D"]) - float(D_str)) < 1e-9 else FS.ks_mob(float(D_str)))
    zsol = np.asarray(z8[0]) + np.asarray(z8[1])
    sign = state_sign(zsol, M)
    F, a, _ = load_K(arg(argv, "K"))
    kfit = arg(argv, "Kfit")
    t0 = time.time()
    Dl, E = track_c_delta(D_str)
    print(f"D {D_str}: Track C's Delta {mp.nstr(Dl, 16)} +- {E:.1e} [{time.time() - t0:.0f} s]; layout of "
          f"{os.path.basename(lay)} (D {meta['D']}, M {M}, nodes {nodes[0]}..{nodes[-1]}, ks {ks}, kc {meta.get('kc')}, "
          f"kfreeze {meta.get('kfreeze')}, hmob {meta.get('hmob')}), sign {sign:+.0f}", flush=True)
    seeds = {}
    for name, ks_ in (("NNLO K1K2", {1: 1, 2: 1}), ("NNLO K1 (K2 dropped)", {1: 1})):
        fl = nnlo_fields(D_str, M, nodes, F, a, ks_, Dl)
        zh, zl, phi = fields_to_s(fl, nodes, Dl, sign)
        seeds[name] = (zh, zl)
    if kfit:
        # information: the closed form with F fitted as well (predict --free=1's K file)
        F2, a2, _ = load_K(kfit)
        zh, zl, _ = fields_to_s(nnlo_fields(D_str, M, nodes, F2, a2, {1: 1, 2: 1}, Dl), nodes, Dl, sign)
        seeds["NNLO K1K2, F fitted"] = (zh, zl)
    for spec in [s for s in arg(argv, "alt", "").split(",") if s]:
        kind, path = spec.split(":", 1)
        if kind == "a":
            za, ma = load_o(path)
            if abs(float(ma["D"]) - float(D_str)) > 1e-9 or list(ma["nodes"]) != nodes or int(ma["M"]) != M:
                raise SystemExit(f"{path}: not this D and layout")
            seeds["(a) ladder start.npz (held solve)"] = (np.asarray(za[0]), np.asarray(za[1]))
        else:
            paths = sorted(set(q for g in path.split(";") for q in glob.glob(g)))
            zb, spread, Ds = extrap_b(paths, D_str, M, K, nodes=nodes)
            tag = f"(b) deg-3 1/n fit of D {','.join(format(d, 'g') for d in Ds)}"
            seeds[tag + ", its Delta"] = (zb, np.zeros_like(zb))
            # with Track C's Delta, as form_s.py jump --delta series puts it
            zc, zcl = zb.copy(), np.zeros_like(zb)
            zc[-1] = float(Dl)
            zcl[-1] = float(mp.mpf(Dl) - mp.mpf(float(Dl)))
            seeds[tag + ", Track C's Delta"] = (zc, zcl)
            print(f"  (b): degree 2 differs from degree 3 by {spread:.2e} (unknowns, max)", flush=True)
            # (c), information: the highest of those states rescaled to D (degree 0), with Track C's Delta
            zr, _, Dr = extrap_b([max(paths, key=lambda q: load_o(q)[1]["D"])], D_str, M, K, deg=0, nodes=nodes)
            zr = zr.copy()
            zr[-1] = float(Dl)
            zrl = np.zeros_like(zr)
            zrl[-1] = float(mp.mpf(Dl) - mp.mpf(float(Dl)))
            seeds[f"(c) D {Dr[0]:g} rescaled, Track C's Delta"] = (zr, zrl)
    if same_D:
        segs = meta["segs"]
        seeds["converged state"] = (np.asarray(z8[0]), np.asarray(z8[1]))
        # the floor of a float64 seed in this layout (every seed here but (a) is float64)
        seeds["converged state, rounded to float64"] = (np.asarray(z8[0]) + np.asarray(z8[1]), np.zeros(len(z8[0])))
    else:
        segs = plan_segs(seeds["NNLO K1K2"][0], D_str, meta, nodes, ks, threads)
        print(f"  Taylor steps planned from the NNLO seed: {sum(len(g) - 1 for g in segs)}", flush=True)
    s = solver_for(dict(meta, ks=ks), D_str, threads, ks=ks, segs=segs, nodes=nodes)
    out = dict(D=D_str, layout=lay, M=M, nodes=nodes, ks=ks, kc=meta.get("kc"), kfreeze=meta.get("kfreeze"),
               hmob=meta.get("hmob"), TrackC=[mp.nstr(Dl, 20), E], seeds={})
    for name, (zh, zl) in seeds.items():
        t0 = time.time()
        nF, v = max_F(s, zh, zl)
        blk = FS.blocks_s([v, np.zeros_like(v)], M, K)
        rec = dict(maxF=nF, blocks=blk, s=round(time.time() - t0, 1))
        if same_D and not name.startswith("converged state"):
            rec["dist"] = summary_dist(dist(zh + zl, zsol, M, K))
        out["seeds"][name] = rec
        dd = rec.get("dist")
        print(f"  {name:44s} max|F| {nF:.3e}  blocks " + " ".join(f"{b:.1e}" for b in blk)
              + (f"  dist p1 {dd['p1']:.1e} c0 {dd['c0']:.1e} p,m {dd['pm']:.1e} c {dd['c']:.1e} m_h {dd['mh']:.1e}"
                 f" Delta {dd['Delta']:.1e}" if dd else "") + f"  [{rec['s']} s]", flush=True)
    js = arg(argv, "json")
    if js:
        with open(js, "w") as fh:
            json.dump(out, fh, indent=1)
        print(f"wrote {js}")
    return 0


# ------------------------------------------------------------------ P1: the seed's path on a known state
def cmd_planted(argv):
    from octo_corrector import load_o
    path = arg(argv, "state")
    delta = float(arg(argv, "delta", 1e-6))
    mut = arg(argv, "mutate", "none")
    threads = int(arg(argv, "threads", 4))
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    zh0, zl0 = np.asarray(z8[0]), np.asarray(z8[1])
    z = zh0 + zl0
    with mp.workdps(60):
        Dl = mp.mpf(float(zh0[-1])) + mp.mpf(float(zl0[-1]))
    sign = state_sign(z, M)
    s = solver_for(meta, meta["D_str"], threads)
    f64, _ = max_F(s, z, np.zeros_like(z))
    fdd, _ = max_F(s, zh0, zl0)
    print(f"{os.path.basename(path)}: D {meta['D']}, M {M}; the state's max|F| {fdd:.2e} (double-double), "
          f"{f64:.2e} (rounded to float64)", flush=True)
    th = np.pi * np.arange(M) / M
    ver, recs = [], []
    for d in (0.0, delta):
        fl = state_node_fields(z, meta)
        xs = [0.0] + nodes + [1.0]
        g = np.array([x * np.cos(th) for x in xs])          # the planted factor 1 + d x cos(theta), in the state's frame
        fl["Pi"], fl["Psi"] = fl["Pi"] * (1 + d * g), fl["Psi"] * (1 + d * g)
        for k, odd in (("Pi", True), ("Psi", True), ("f", False)):          # a known move of the time origin
            fl[k] = np.array([shift(v, 0.37, odd) for v in fl[k]])
        zs, zls, phi = fields_to_s(fl, nodes, Dl, sign, mut)
        dd = dist(zs + zls, z, M, K)
        # the planted distance, from the state directly: p, m and m_h times d x cos(theta)
        want = {}
        for gname, sl in groups(M, K).items():
            if gname.startswith("n") and gname[-1] in "pm":
                x = nodes[int(gname[1:-1])]
                want[gname] = float(np.abs(d * x * np.cos(th) * z[sl]).max() / np.abs(z[sl]).max())
        want["mh"] = float(np.abs(d * np.cos(th) * z[groups(M, K)["mh"]]).max() / np.abs(z[groups(M, K)["mh"]]).max())
        nF, _ = max_F(s, zs, zls)
        rec = dict(delta=d, maxF=nF, dist=dd, want=want, phi=phi)
        recs.append(rec)
        print(f"  delta {d:g}: phase move {phi:+.6f} (planted -0.37); max|F| {nF:.3e}; dist max {dd['max']:.3e} "
              f"(p1 {dd['p1']:.1e}, c0 {dd['c0']:.1e}, m_h {dd['mh']:.2e}), Delta {dd['Delta']:.1e}", flush=True)
        if d == 0.0:
            ver.append(dict(c="P1 delta 0: every group's dist <= 1e-12", v=dd["max"], ok=dd["max"] <= 1e-12))
            ver.append(dict(c="P1 delta 0: max|F| <= 10 x the float64 state's", v=nF / f64, ok=nF <= 10 * f64))
        else:
            worst = max(abs(dd[k] / w - 1) for k, w in want.items())
            ver.append(dict(c="P1 delta: p, m, m_h dist = planted within 2%", v=worst, ok=worst <= 0.02))
            ver.append(dict(c="P1 delta: max|F| >= 100 x delta 0's", v=nF / recs[0]["maxF"], ok=nF >= 100 * recs[0]["maxF"]))
    print("== P1 verdicts" + (f" (mutation {mut})" if mut != "none" else ""))
    for v in ver:
        v["ok"] = bool(v["ok"])
        print(f"   {v['c']:52s} {v['v']:10.3e}  {'PASS' if v['ok'] else 'FAIL'}")
    ok = all(v["ok"] for v in ver)
    js = arg(argv, "json")
    if js:
        with open(js, "w") as fh:
            json.dump(dict(state=path, mutate=mut, f64_state=f64, dd_state=fdd, recs=recs, verdicts=ver), fh, indent=1)
    if mut != "none":
        print(f"mutation {mut}: {'the control fires (exit 0)' if not ok else 'CONTROL FAILED (exit 1)'}")
        return 0 if not ok else 1
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


# ------------------------------------------------------------------ the tables in main
JUMP_LOGS = {250: "I1098-mm5/ladder/D250/jump/jump.log", 300: "I1088-dh370/j300_held/jump.log",
             400: "I1088-dh610/j400_held/jump.log", 1000: "I1088-dh370/j1000_held_mob/jump.log",
             2000: "I1088-dh610/j2000_held_mob2/jump.log"}


def jump_guess(path):
    """Track A's guess of a jump (form_s.py jump's log): its source states, degree and max |F| (in that run's own
    layout and held system, not the seeds' layout)"""
    import re
    txt = open(path).read()
    g = re.search(r"guess at D (\S+) from (\d+) states, D (\S+) \.\. (\S+), degree (\d+)", txt)
    f = re.search(r"the guess's max \|F\| per block ([0-9e.+\- ]+)", txt)
    blocks = [float(v) for v in f.group(1).split()]
    return dict(D=float(g.group(1)), states=int(g.group(2)), D_lo=float(g.group(3)), D_hi=float(g.group(4)),
                deg=int(g.group(5)), maxF=max(blocks), blocks=blocks)


def cmd_table(argv):
    """hp/data/nnlo_seed_b1.csv and nnlo_seed_b2.csv from the raw folder's JSON (B1, B2) and Track A's jump logs"""
    import csv
    raw = argv[0]
    out = arg(argv, "out", os.path.join(HERE, "data"))
    fold = os.path.join(raw, "I1092-mac")
    js = json.load(open(os.path.join(fold, "b1", "predict.json")))
    jf = {r["src"]: r for r in json.load(open(os.path.join(fold, "b1", "predict_Ffit.json")))["rows"]}
    with open(os.path.join(out, "nnlo_seed_b1.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "state", "role", "law", "R_K1K2", "R_K1", "R_F", "R_K2neg", "R_exact_profile",
                    "R_K1K2_stateDelta", "R_K1K2_Ffit", "profile_err", "profile_err_Ffit", "source"])
        sets = [(js["rows"], jf, "B1 test", "I1092-mac/b1/predict.json, predict_Ffit.json")]
        info = os.path.join(fold, "fields_info", "predict_info.json")
        if os.path.exists(info):
            jif = {r["src"]: r for r in json.load(open(os.path.join(fold, "fields_info", "predict_info_Ffit.json")))["rows"]}
            sets.append((json.load(open(info))["rows"], jif, "information",
                         "I1092-mac/fields_info/predict_info.json, predict_info_Ffit.json"))
        for rows_, fits, role, src in sets:
            for r in rows_:
                role_r = role if role != "B1 test" or r["src"] in ("fields_D245.6366_S.npz", "fields_D263.5987_A.npz") \
                    else "information"
                ff = fits.get(r["src"])
                w.writerow([f"{r['D']:.10g}", r["src"], role_r, f"{r['law']:.4e}", f"{r['K1K2 (B1)|series']['Om']:.5e}",
                            f"{r['K1, K2 dropped (C1)|series']['Om']:.5e}", f"{r['F alone|series']['Om']:.5e}",
                            f"{r['K2 x -1|series']['Om']:.5e}", f"{r['floor']['Om']:.5e}",
                            f"{r['K1K2 (B1)|state']['Om']:.5e}",
                            f"{ff['K1K2 (B1)|series']['Om']:.5e}" if ff else "", f"{r['profile_err']:.3e}",
                            f"{ff['profile_err']:.3e}" if ff else "", src])
    rows = []
    for f in sorted(glob.glob(os.path.join(fold, "b2", "seed_D*.json"))):
        b = json.load(open(f))
        for name, rec in b["seeds"].items():
            d = rec.get("dist", {})
            blk = rec["blocks"]         # centre, segments, horizon, phase row (form_s.blocks_s)
            rows.append([b["D"], os.path.basename(b["layout"]), b["M"], f"{b['nodes'][-1]:.6g}", b["ks"], b["hmob"] or 0,
                         name, f"{rec['maxF']:.4e}", f"{max(blk[:-2]):.4e}", f"{blk[-2]:.4e}"]
                        + [f"{d[k]:.3e}" if k in d else "" for k in ("p1", "c0", "pm", "c", "mh", "Delta")]
                        + [os.path.relpath(f, raw)])
    for D, p in JUMP_LOGS.items():
        q = os.path.join(raw, p)
        if os.path.exists(q):
            g = jump_guess(q)
            rows.append([f"{float(D)}", "its own (held, form_s.py jump)", "", "", "", "",
                         f"Track A's jump guess: {g['states']} states D {g['D_lo']:g}-{g['D_hi']:g}, degree {g['deg']}",
                         f"{g['maxF']:.4e}", f"{max(g['blocks'][:-2]):.4e}", f"{g['blocks'][-2]:.4e}",
                         "", "", "", "", "", "", p])
    rows.sort(key=lambda r: float(r[0]))
    with open(os.path.join(out, "nnlo_seed_b2.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "layout", "M", "x_last", "ks", "hmob", "seed", "maxF", "maxF_interior", "maxF_horizon", "dist_p1",
                    "dist_c0", "dist_pm", "dist_c", "dist_mh", "dist_Delta", "source"])
        w.writerows(rows)
    print(f"wrote {out}/nnlo_seed_b1.csv and nnlo_seed_b2.csv ({len(rows)} rows)")
    return 0


def cmd_plot(argv):
    """data/nnlo_seed_b2.svg: the starting max|F| of the seeds against D, from data/nnlo_seed_b2.csv (same-layout rows)"""
    import csv
    from data_graphs import INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, caption, footnote, host_specs, marker
    from data_stamp import data_stamp
    src = arg(argv, "csv", os.path.join(HERE, "data", "nnlo_seed_b2.csv"))
    rows = [r for r in csv.DictReader(open(src)) if r["layout"] != "its own (held, form_s.py jump)"]
    spec = [("NNLO K1K2", "NNLO seed, tuned F"), ("NNLO K1K2, F fitted", "NNLO seed, F fitted"),
            ("NNLO K1 (K2 dropped)", "NNLO seed, K2 dropped"),
            ("(b)", "1/n fit of form-S solves, D 216-263"), ("(c)", "D 263 solve rescaled")]
    pts = {}
    for key, _ in spec:
        best = {}
        for r in rows:
            hit = ((r["seed"].startswith("(b)") and r["seed"].endswith("Track C's Delta")) if key == "(b)" else
                   r["seed"].startswith("(c)") if key == "(c)" else r["seed"] == key)
            if hit:
                best[float(r["D"])] = float(r["maxF"])
        pts[key] = sorted(best.items())
    spec = [(k, lab) for k, lab in spec if pts[k]]
    ys = [v for p in pts.values() for _, v in p]
    lo = 10.0 ** math.floor(math.log10(min(ys)))
    hi = 10.0 ** math.ceil(math.log10(max(ys)))
    W = 760
    svg = Svg(W)
    top = caption(svg, 16, 22, "Starting residual of a form-S seed against D",
                  "max |F| of hp's form-S residual (double-double) in the converged state's layout at each D; "
                  "D 400 in D 432's")
    x, w, h = 90, W - 90 - 270, 300
    import data_graphs as dg
    orig = dg.nice_log_ticks
    dg.nice_log_ticks = lambda a, b: ([10.0 ** e for e in range(round(math.log10(lo)), round(math.log10(hi)) + 1, 2)]
                                      if (a, b) == (lo, hi) else orig(a, b))
    try:
        xm, ym = axes(svg, x, top, w, h, (200, 2100, "log"), (lo, hi, "log"), "spacetime dimension D",
                      "starting max |F|", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{round(math.log10(v))}")
    finally:
        dg.nice_log_ticks = orig
    ends = []
    for i, (key, label) in enumerate(spec):
        p = pts[key]
        col = SERIES[i]
        path = " ".join(f"{'M' if j == 0 else 'L'}{xm(d):.1f},{ym(v):.1f}" for j, (d, v) in enumerate(p))
        svg.add(f'<path d="{path}" fill="none" stroke="{col}" stroke-width="2"/>')
        for d, v in p:
            marker(svg, SHAPES[i], xm(d), ym(v), col, f"{label}: D {d:g}, max |F| {v:.2e}")
        d, v = p[-1]
        ends.append([ym(v), ym(v), xm(d), label, col])
    # direct labels at the last point, pushed apart where they would overlap, with a leader where moved
    ends.sort()
    for j in range(1, len(ends)):
        ends[j][1] = max(ends[j][1], ends[j - 1][1] + 14)
    for y0, y, xd, label, col in ends:
        xl = max(xd + 20, x + w + 40)
        svg.add(f'<path d="M{xd + 7:.1f},{y0:.1f} L{xl - 4:.1f},{y:.1f}" fill="none" stroke="{col}" stroke-width="1"/>')
        svg.text(xl, y + 4, label, size=11, fill=col)
    # the arrow in the margin's lower part, below the series' labels
    better_hint(svg, x, top + h - 110, w, h, "right", reverse=True)
    stamp = data_stamp("data/nnlo_seed_b2.csv")
    fh = footnote(svg, [f"hp/data/nnlo_seed_b2.csv at {stamp}", "raw I1092-mac/b2"], "drawn on " + host_specs(), [],
                  top + h + 46, "https://github.com/nmoinvaz/choptuik-large-d")
    out = arg(argv, "o", os.path.join(HERE, "data", "nnlo_seed_b2.svg"))
    open(out, "w").write(svg.finish(fh))
    print(f"wrote {out}")
    for key, label in spec:
        print(f"  {label:44s} " + "  ".join(f"D {d:g}: {v:.2e}" for d, v in pts[key]))
    return 0


def cmd_plot_r(argv):
    """data/nnlo_seed_r.svg: R(Omega) of the closed form against D beside the exact-profile floor, twice the central
    profile's error and the law L(D), from data/nnlo_seed_b1.csv (form-S full solves and the held chain at D 263.6)"""
    import csv
    from data_graphs import SERIES, SHAPES, Svg, axes, better_hint, caption, footnote, host_specs, marker
    from data_stamp import data_stamp
    src = arg(argv, "csv", os.path.join(HERE, "data", "nnlo_seed_b1.csv"))
    rows = [r for r in csv.DictReader(open(src)) if r["state"] != "fields_D245.6366_A.npz"
            and r["state"] != "fields_D263.0000_S.npz"]
    rows.sort(key=lambda r: float(r["D"]))
    spec = [("R_K1K2", "closed form (F tuned, K1, K2)", 1.0), ("R_exact_profile", "with each solve's own profile", 1.0),
            ("profile_err", "2 x the closed form's profile error", 2.0)]
    pts = {k: [(float(r["D"]), f * float(r[k])) for r in rows] for k, _, f in spec}
    ys = [v for p in pts.values() for _, v in p]
    lo, hi = 10.0 ** math.floor(math.log10(min(ys))), 10.0 ** math.ceil(math.log10(max(ys)))
    W = 760
    svg = Svg(W)
    top = caption(svg, 16, 22, "The closed form's error in Omega against D",
                  "R(Omega) = rms(Omega_sol - Omega_cf)/rms(Omega_sol), K1 and K2 fitted on D <= 200; dashed: the law "
                  "2.81e-4 (199/(D - 1))^3.02")
    x, w, h = 90, W - 90 - 270, 300
    import data_graphs as dg
    orig = dg.nice_log_ticks
    dg.nice_log_ticks = lambda a, b: ([10.0 ** e for e in range(round(math.log10(lo)), round(math.log10(hi)) + 1)]
                                      if (a, b) == (lo, hi) else orig(a, b))
    try:
        xm, ym = axes(svg, x, top, w, h, (200, 2100, "log"), (lo, hi, "log"), "spacetime dimension D", "R(Omega)",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{round(math.log10(v))}")
    finally:
        dg.nice_log_ticks = orig
    Ds = [200 * (2100 / 200) ** (i / 60) for i in range(61)]
    law = [LAW[0] * (LAW[1] / (d - 1.0)) ** LAW[2] for d in Ds]
    path = " ".join(f"{'M' if j == 0 else 'L'}{xm(d):.1f},{ym(max(v, lo)):.1f}" for j, (d, v) in enumerate(zip(Ds, law)))
    svg.add(f'<path d="{path}" fill="none" stroke="{SERIES[3]}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    ends = []
    # the closed form drawn last, over the exact-profile points it nearly meets below D 300
    for i, (key, label, _) in sorted(enumerate(spec), key=lambda t: t[0] == 0):
        p = pts[key]
        col = SERIES[i]
        path = " ".join(f"{'M' if j == 0 else 'L'}{xm(d):.1f},{ym(v):.1f}" for j, (d, v) in enumerate(p))
        svg.add(f'<path d="{path}" fill="none" stroke="{col}" stroke-width="2"/>')
        for d, v in p:
            marker(svg, SHAPES[i], xm(d), ym(v), col, f"{label}: D {d:g}, {v:.3e}")
        d, v = p[-1]
        ends.append([ym(v), ym(v), xm(d), label, col])
    ends.append([ym(max(law[-1], lo)), ym(max(law[-1], lo)), xm(Ds[-1]) - 7, "law L(D)", SERIES[3]])
    ends.sort()
    for j in range(1, len(ends)):
        ends[j][1] = max(ends[j][1], ends[j - 1][1] + 14)
    for y0, y, xd, label, col in ends:
        xl = max(xd + 20, x + w + 40)
        svg.add(f'<path d="M{xd + 7:.1f},{y0:.1f} L{xl - 4:.1f},{y:.1f}" fill="none" stroke="{col}" stroke-width="1"/>')
        svg.text(xl, y + 4, label, size=11, fill=col)
    better_hint(svg, x, top, w, h, "right", reverse=True)
    stamp = data_stamp("data/nnlo_seed_b1.csv")
    fh = footnote(svg, [f"hp/data/nnlo_seed_b1.csv at {stamp}", "raw I1092-mac"],
                  "drawn on " + host_specs(), [], top + h + 46, "https://github.com/nmoinvaz/choptuik-large-d")
    out = arg(argv, "o", os.path.join(HERE, "data", "nnlo_seed_r.svg"))
    open(out, "w").write(svg.finish(fh))
    print(f"wrote {out}")
    for key, label, f in spec:
        print(f"  {label:40s} " + "  ".join(f"D {d:g}: {v:.3e}" for d, v in pts[key]))
    return 0


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("extract", "predict", "planted_fit", "seed", "planted", "table", "plot",
                                                  "plot_r", "relayout"):
        print(__doc__)
        return 2
    cmd, rest = sys.argv[1], sys.argv[2:]
    if cmd == "extract":
        return cmd_extract(rest)
    if cmd == "predict":
        return cmd_predict(rest)
    if cmd == "planted_fit":
        return cmd_predict(rest, planted=True)
    if cmd == "seed":
        return cmd_seed(rest)
    if cmd == "table":
        return cmd_table(rest)
    if cmd == "plot":
        return cmd_plot(rest)
    if cmd == "relayout":
        return cmd_relayout(rest)
    if cmd == "plot_r":
        return cmd_plot_r(rest)
    return cmd_planted(rest)


if __name__ == "__main__":
    sys.exit(main())
