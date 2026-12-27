#!/usr/bin/env python3
"""far_box_plan.py: a measured plan for a certificate of every D in [100, 175] in the weighted norm (#89, proof/A_far_box_plan.md). *numerical evidence*, float64.
No 80-bit type is used (ARM Macs run it). Imports from far_weighted.py (Fields), far_weighted_whole.py (Mats, Whole, lam_test, high_terms), far_weighted_quad.py (z2_star) and
conv.py (the centre's continuation in D); the existing far_weighted files are not edited. Writes data/far_box_plan.csv (command `table`).

    far_box_plan.py ellipse [--mutate=nofactor|lowdeg]      the matrix-polynomial inequality of section 5 on planted polynomials; exit 1 when a check fails
    (more commands are added below as the steps are done)"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")


# ---------------------------------------------------------------- section 5: from the values at N Chebyshev nodes to every s in [-1, 1]
def nodes(N):
    return np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N))


def eval_matpoly(Ck, s):
    """sum_k Ck[k] T_k(s) for coefficient matrices Ck[k] (shape (d + 1, m, n)) at the points s: returns (len(s), m, n)"""
    V = np.polynomial.chebyshev.chebvander(np.asarray(s, float), Ck.shape[0] - 1)
    return np.einsum("sk,kmn->smn", V, Ck)


def ez_factor(d, N):
    """1/cos(pi d / (2 N)): the largest ratio of a polynomial of degree d < N to its maximum over the zeros of T_N (Ehlich and Zeller 1964)"""
    assert 0 <= d < N
    return 1.0 / np.cos(np.pi * d / (2 * N))


def op2(A):
    return np.linalg.norm(A, 2, axis=(-2, -1))


def sup_from_nodes(Ck, N, mutate=None):
    """max over [-1, 1] of the 2-norm of the matrix polynomial sum Ck[k] T_k, bounded from its values at the N nodes: max_i |P(s_i)|_2 / cos(pi d / 2 N)"""
    d = Ck.shape[0] - 1; most = op2(eval_matpoly(Ck, nodes(N))).max()
    return most * (1.0 if mutate == "nofactor" else ez_factor(d, N))


def box_from_nodes(most, tau, d, N, B, rho):
    """the whole inequality of nk_box.py for a function analytic in the ellipse of sum of half axes rho with |f| <= B there:
    sup |f| <= (max_i |f(s_i)| + eps) / cos(pi d / 2N) + eps, eps = 2 B rho^-d / (rho - 1); tau is the node rounding (rows nodes at multiples of 2^-30)"""
    eps = 2 * B * rho ** (-float(d)) / (rho - 1); cs = np.cos(np.pi * d / (2 * N)) - d * N * 2.0 ** -30
    return (most + eps) / cs + eps if cs > 0 else np.inf


def extremal_poly(d, N, s0):
    """the real polynomial of degree d with |p(s_i)| <= 1 at the nodes that is largest at s0 (a linear programme in its Chebyshev coefficients)"""
    from scipy.optimize import linprog
    V = np.polynomial.chebyshev.chebvander(nodes(N), d); v0 = np.polynomial.chebyshev.chebvander(np.array([s0]), d)[0]
    r = linprog(-v0, A_ub=np.vstack([V, -V]), b_ub=np.ones(2 * N), bounds=[(None, None)] * (d + 1), method="highs")
    return r.x


def cmd_ellipse():
    bad = []; rng = np.random.default_rng(7); fine = np.linspace(-1, 1, 20001); rows = []
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}"); (None if cond else bad.append(name))
    # (1) random complex matrix polynomials: the inequality holds and the ratio of the true maximum to the node maximum stays below the factor
    worst = 0.0
    for d, N in ((3, 6), (5, 9), (8, 12), (11, 16), (14, 40), (20, 61)):
        for t in range(40):
            Ck = (rng.normal(size=(d + 1, 4, 3)) + 1j * rng.normal(size=(d + 1, 4, 3))) * (1.5 ** -np.arange(d + 1))[:, None, None] ** (t % 3)
            true = op2(eval_matpoly(Ck, fine)).max(); b = sup_from_nodes(Ck, N, MUTATE); worst = max(worst, true / b)
            if true > b * (1 + 1e-12): bad.append("random"); print("FAIL random", d, N, true, b); break
    ok("random complex matrix polynomials, true max / bound at most 1", "random" not in bad, f"largest ratio {worst:.4f}")
    # (2) planted: a polynomial whose maximum lies between two nodes, times a rank-one complex matrix and a second singular value; the version without the factor must fail
    for d, N in ((5, 9), (11, 16), (14, 40), (20, 61), (60, 61)):
        best = None
        for s0 in np.linspace(0.0, 1.0, 241):                                                    # the polynomial is real, so s0 >= 0 suffices by symmetry of the node set
            c = extremal_poly(d, N, s0); mx = np.abs(np.polynomial.chebyshev.chebval(fine, c)).max(); nm = np.abs(np.polynomial.chebyshev.chebval(nodes(N), c)).max()
            if best is None or mx / nm > best[0]: best = (mx / nm, s0, c)
        ratio, s0, c = best; u = rng.normal(size=4) + 1j * rng.normal(size=4); v = rng.normal(size=3) + 1j * rng.normal(size=3); u /= np.linalg.norm(u); v /= np.linalg.norm(v)
        A = np.outer(u, v.conj()) * 3.0 + 0.2 * np.outer(rng.normal(size=4), rng.normal(size=3)) * 0                            # norm 3, rank one
        Ck = c[:, None, None] * A[None]; true = op2(eval_matpoly(Ck, fine)).max(); b = sup_from_nodes(Ck, N, MUTATE); most = op2(eval_matpoly(Ck, nodes(N))).max()
        rows.append((d, N, true / most, ez_factor(d, N)))
        ok(f"planted d {d} N {N}: true max {true:.4f} between nodes (node max {most:.4f}, ratio {true / most:.4f}); bound {b:.4f}", true <= b * (1 + 1e-12) and true > most * 1.0001, f"factor {ez_factor(d, N):.4f}")
    # (3) the whole inequality with the tail: f = (1 - s/ 1.6)^-1 times a matrix, B and rho of its ellipse, against its true maximum
    d, N = 8, 24; q = 1.6; rho = q + np.sqrt(q * q - 1) - 0.01; M0 = rng.normal(size=(3, 3))
    f = lambda s: M0[None] / (q - np.asarray(s))[:, None, None]; sg = np.array(sorted(nodes(N))); most = op2(f(nodes(N))).max()
    th = np.linspace(0, 2 * np.pi, 4001); ell = (rho * np.exp(1j * th) + np.exp(-1j * th) / rho) / 2; B = (np.linalg.norm(M0, 2) / np.abs(q - ell)).max()
    lim = box_from_nodes(most, 0, d, N, B, rho); true = op2(f(fine)).max(); ok("the whole inequality (cut at degree 8, ellipse) holds on a pole at 1.6", true <= lim, f"true {true:.4f} <= {lim:.4f}")
    print("exit", 1 if bad else 0); return 1 if bad else 0


# ---------------------------------------------------------------- section 2: the constants of Lemma E at one centre
G2_OF = lambda lam: (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)      # A_far_d100.md: the norm factor of the quadratic term
R_ = 0.04                                                                              # the scale r of every table of the note
SIGMA_STRIP = 0.19                                                                     # the strip the enclosure of far_weighted_cert.py holds
LOSS = dict(a=0.036454128, b_ratio=0.5799916742 / 0.5447284043, d_add=0.0102520, c_add=4e-10)   # certified minus float at D 100 (blk_full3.json cert, join_full3.json): a, b_N x, d_N +


def import_fw():
    """the existing modules, imported with this script's options hidden from the ones that read argv"""
    argv = sys.argv; sys.argv = argv[:1]
    import far_weighted as fw, far_weighted_quad as fq, far_weighted_whole as fwh
    sys.argv = argv; return fw, fq, fwh


def ops_sigma(fl, J, J0, sgs):
    fw, fq, fwh = import_fw()
    return [fw.bound_high(fl, J, 2.0, float(J0), sigma=g, kind="H", jh=0)["Op"] for g in sgs]


def bq_of(adag, ops, sgs, k, cap=None):
    """D1: a_dag sqrt 2 min over sigma (<= cap) of Op_sigma e^(-sigma k), k = M2 + 1 - M; returns (bQ, best sigma)"""
    v = [(op * np.exp(-g * k), g) for op, g in zip(ops, sgs) if cap is None or g <= cap + 1e-12]; x = min(v); return adag * np.sqrt(2) * x[0], x[1]


def ztest(a, b, c, d):
    fw, fq, fwh = import_fw(); return fwh.lam_test(a, b, c, d)


def allowed(Z, lam, adag, kz2, conv=1.0):
    return (1 - Z) ** 2 / (2 * adag * conv * kz2 * G2_OF(lam)) if Z < 1 else 0.0


def kz2_of(fl):
    fw, fq, fwh = import_fw(); wt = fq.Wt("comb", 2, 90, 90); a0 = fq.alpha0(fl); cs = fq.field_costs(fl, wt); return wt.K()[0] * fq.z2_star(cs, fl.r, fl.e, fl.e1, fl.w, wt, a0, 0.0)


def section_constants(state, J, M, M2, Lm, N1, J0, r=R_):
    """a, a_dag, b_N, c, d_N on the section (float64, far_weighted_whole.Mats and Whole) plus dH (Lemma C) and K Z2~ of the state; times of the steps"""
    import time
    fw, fq, fwh = import_fw(); t0 = time.time(); fl = fw.Fields(state, r, max(N1 + 8, 130), max(Lm, 80)); ff = fwh.FloatFields(fl, N1, fl.L); t1 = time.time()
    mt = fwh.Mats(ff, J, M2, Lm, N1); t2 = time.time(); W = fwh.Whole(mt, J, M, fwh.wfun("H", 2.0, float(J0))); dag, a = W.block(); t3 = time.time()
    bN = W.b_N(); t4 = time.time(); c = W.c_norm(); dN = W.d_norm(); t5 = time.time()
    dH = fw.bound_high(fl, J, 2.0, float(J0))["Op"]
    return dict(D=fl.D, e=fl.e, J=J, M=M, M2=M2, Lm=Lm, N1=N1, J0=J0, n=W.n, a=a, a_dag=dag, bN=bN, bN_col=W.b_col, bN_top=str(W.b_top), c=c, dN=dN, dH=dH,
                t_fields=t1 - t0, t_section=t2 - t1, t_block=t3 - t2, t_bN=t4 - t3, t_cd=t5 - t4)


def cmd_constants():
    import json
    state = POS[1]; J, M, M2, Lm, N1, J0 = (int(KW.get(k, v)) for k, v in (("J", 90), ("M", 33), ("M2", 57), ("Lm", 71), ("N1", 102), ("J0", 90)))
    o = section_constants(state, J, M, M2, Lm, N1, J0)
    print(json.dumps(o, default=float))
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(o, default=float) + "\n")
    return 0


# ---------------------------------------------------------------- centres at chosen e, and the block at a state
def solve_center(start, M, J, rho, e, x0=None, show=False):
    """Newton (conv.py) for the centre at 1/n = e from the state file `start` (or the vector x0 of a Conv(M, J, rho, e) layout); returns (Conv, x, residual)"""
    import conv
    s0, xs = conv.load(start) if isinstance(start, str) else start; t = conv.Conv(M, J, rho, e)
    x = t.lift(s0, xs) if x0 is None else x0; x, r, st = t.newton(x, show=show); return t, x, r


def chain_states(start, Ds, M, J, rho, prefix):
    """continue the state `start` through the D values Ds at M harmonics (each from the previous), saving prefix_<D>.npz; prints the period and the time of each"""
    import conv, time
    cur = conv.load(start)
    for D in Ds:
        t0 = time.time(); e = 1 / (float(D) - 2); t, x, r = solve_center(cur, M, J, rho, e); cur = (t, x); conv.save(f"{prefix}_{D}.npz", t, x)
        print(f"D {D} M {M}: |R| {r:.1e} Delta {2 * np.pi / x[t.n]:.13f} {time.time() - t0:.0f} s", flush=True)


def block_mx(W):
    """I - P dPhi on the block, the omega column and the pin row of a far_weighted_whole.Whole (the lines of Whole.block before the inverse); sets W.wB, W.n"""
    mt = W.mt; rb = W.rb; n = len(rb); jr, mr = mt.jr[rb], mt.mr[rb]; cid = {(int(q), int(v)): i for i, (q, v) in enumerate(zip(*mt.cols))}
    Mx = np.zeros((n + 1, n + 1), complex); Mx[:n, :n] = np.eye(n)
    for k in range(n): col = cid[(int(jr[k]), abs(int(mr[k])))]; Mx[:n, k] -= (mt.V[rb, col] if mr[k] > 0 else mt.V[W.flip[rb], col].conj())
    Mx[:n, n] = -mt.V[rb, -1]; Mx[n, np.nonzero((jr == 0) & (np.abs(mr) == 1))[0]] = 1; W.wB = np.append(W.wr[rb], 1.0); W.n = n; return Mx


class Pt:
    """a state's fields, float section (nk_point.Matrices through far_weighted_whole.Mats) and Whole object for the block (J, M); the inverse only on request"""
    def __init__(s, state, J, M, M2=None, Lm=None, N1=None, J0=90):
        fw, fq, fwh = import_fw(); M2 = M if M2 is None else M2; Lm = M if Lm is None else Lm; N1 = J if N1 is None else N1
        s.J, s.M, s.M2, s.Lm, s.N1, s.J0 = J, M, M2, Lm, N1, J0; s.fl = fw.Fields(state, R_, max(N1 + 8, 130), max(Lm, 80)); s.e = float(s.fl.e); s.D = float(s.fl.D)
        s.mt = fwh.Mats(fwh.FloatFields(s.fl, N1, s.fl.L), J, M2, Lm, N1); s.W = fwh.Whole(s.mt, J, M, fwh.wfun("H", 2.0, float(J0))); s.Mx = block_mx(s.W); s.X = None

    def invert(s):
        W = s.W; wB = W.wB; s.X = np.linalg.inv(s.Mx); W.X = s.X; W.Xw = s.X * wB[:, None] / wB[None, :]; W.Mx = s.Mx; return s.X

    def wmx(s, Mx=None):
        wB = s.W.wB; Mx = s.Mx if Mx is None else Mx; return Mx * wB[:, None] / wB[None, :]


def opn(A):
    return float(np.linalg.norm(A, 2))


def cmd_diffs():
    """first and second differences in e of the block A(e) and of the columns outside it, multiplied by the inverse X' of the centre state (the first of --states=c,p1,m1,p2,m2: the centre,
    then pairs e0 + h, e0 - h), in the operator norms of the test: |X'(M(e) - M(e0))|, |X'(M(e0 + h) - 2 M(e0) + M(e0 - h))|, the same for the columns outside (b), and c, d at each"""
    import json
    sts = KW["states"].split(","); J, M = int(KW.get("J", 60)), int(KW.get("M", 21)); M2 = int(KW.get("M2", M + 8)); Lm = int(KW.get("Lm", M + 8)); N1 = int(KW.get("N1", J + 6))
    P0 = Pt(sts[0], J, M, M2, Lm, N1); X = P0.invert(); Xw = P0.W.Xw; G0 = P0.W.b_matrix(); M0 = P0.Mx; e0 = P0.e; W0 = P0.W; out = dict(D=P0.D, e0=e0, J=J, M=M, M2=M2, Lm=Lm, N1=N1, a_dag=opn(Xw), b0=opn(G0), n=W0.n, ph=[])
    out["c0"], out["d0"] = W0.c_norm(), W0.d_norm(); dMs = {}; dGs = {}
    for f in sts[1:]:
        P1 = Pt(f, J, M, M2, Lm, N1); W1 = P1.W; W1.n, W1.Xw = W0.n, W0.Xw; G1 = W1.b_matrix(); dM = Xw @ (P1.wmx() - P0.wmx()); de = P1.e - e0; dMs[f] = (de, dM); dGs[f] = (de, G1 - G0)
        rec = dict(state=os.path.basename(f), de=de, dA=opn(dM), dA_per_e=opn(dM) / abs(de), b_const=opn(G1), dB=opn(G1 - G0), dB_per_e=opn(G1 - G0) / abs(de))
        P1.invert(); rec["a_dag"] = opn(P1.W.Xw); rec["c"], rec["d"] = W1.c_norm(), W1.d_norm(); out["ph"].append(rec); print(json.dumps(rec), flush=True); del P1, W1
    fs = list(dMs); out["second"] = []
    for i in range(1, len(fs), 2):
        if i + 1 >= len(fs): break
        (d1, A1), (d2, A2) = dMs[fs[i - 1]], dMs[fs[i]]; (g1, B1), (g2, B2) = dGs[fs[i - 1]], dGs[fs[i]]; h = abs(d1)
        rec = dict(h=h, asym=abs(d1 + d2) / h, dA2=opn(A1 + A2), dA2_per_e2=opn(A1 + A2) / h ** 2, dB2=opn(B1 + B2), dB2_per_e2=opn(B1 + B2) / h ** 2); out["second"].append(rec); print(json.dumps(rec), flush=True)
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(out, default=float) + "\n")
    return 0


SIGS = np.round(np.arange(0.0, 0.62, 0.02), 4)


def cmd_perstate():
    """what depends on the state only: K Z2~ (S -> 0), dH and the strip operators Op_sigma of Lemma D1 per block power J, D2 (far_weighted_quad.cmd_phiabs, sqrt(C R)) at the harmonics --nu1="""
    import json, time
    fw, fq, fwh = import_fw(); st = POS[1]; Js = [int(v) for v in KW.get("Js", "45,60,75,90").split(",")]; t0 = time.time(); fl = fw.Fields(st, R_, 200, 90)
    out = dict(D=float(fl.D), e=float(fl.e), omega=float(fl.w), kz2=kz2_of(fl), dH={}, ops={}, d2={})
    for J in Js: out["dH"][J] = fw.bound_high(fl, J, 2.0, 90.0)["Op"]; out["ops"][J] = ops_sigma(fl, J, 90, SIGS)
    print(f"[{time.time() - t0:.0f} s] kz2 {out['kz2']:.1f} dH {out['dH']}", flush=True)
    for nu1 in [int(v) for v in KW.get("nu1", "").split(",") if v]:
        rows = fq.cmd_phiabs([st], dict(nu1=nu1, J=90, N=100, Ls=100, J0="90", Lf=40)); out["d2"][nu1] = [r[5] for r in rows if r[4] == "sqrtCR"][0]
        print(f"[{time.time() - t0:.0f} s] D2 at nu1 {nu1}: {out['d2'][nu1]:.5f}", flush=True)
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(out, default=float) + "\n")
    return 0


# ---------------------------------------------------------------- section 3: how X'(e), the matrices and the centre depend on e (nodes of a piece, held-out points)
def cheb_nodes_in(ea, eb, N):
    s = nodes(N); return (ea + eb) / 2 + (eb - ea) / 2 * s[::-1], s[::-1]


def cheb_coeffs(vals):
    """Chebyshev coefficients c_k (k < N) of the interpolant through the zeros of T_N, in the order of nodes() (values[i] at s_i = cos((2i+1) pi / 2N))"""
    N = len(vals); s = nodes(N); Tk = np.polynomial.chebyshev.chebvander(s, N - 1)
    c = [2.0 / N * sum(Tk[i, k] * vals[i] for i in range(N)) for k in range(N)]; c[0] = c[0] / 2; return c


def vec_of(P):
    """the block's unknowns of a state as one weighted vector: Y at the block rows (weight of H) and omega"""
    W = P.W; rb = W.rb; L = (P.fl.Y.shape[1] - 1) // 2; return np.append(W.wr[rb] * P.fl.Y[W.mt.jr[rb], L + W.mt.mr[rb]], P.fl.w)


class Piece:
    """a piece [ea, eb] of the range: centre states at the Chebyshev nodes (by Newton from the previous state), the block and the columns outside it at each, and the Chebyshev
    coefficients in e of the weighted X', M, X'V_N (b) and of the centre"""
    def __init__(s, ea, eb, N, J, M, Jc, Mc, start, tmp, held=(), M2=None, Lm=None, N1=None):
        s.ea, s.eb, s.N, s.J, s.M, s.Jc, s.Mc, s.tmp = ea, eb, N, J, M, Jc, Mc, tmp; s.dims = dict(M2=M + 8 if M2 is None else M2, Lm=M + 8 if Lm is None else Lm, N1=J + 6 if N1 is None else N1)
        s.es, s.ss = cheb_nodes_in(ea, eb, N); s.held = [(ea + eb) / 2 + (eb - ea) / 2 * h for h in held]; s.start = start

    def run(s, sink):
        """walk the nodes and held-out points in order of e, each started from the secant of the two previous solutions; sink(kind, index, state_file, e, residual, seconds) follows each"""
        import conv, time
        s0, xs = conv.load(s.start); pts = sorted([(e, "node", i) for i, e in enumerate(s.es)] + [(e, "held", i) for i, e in enumerate(s.held)]); hist = []
        for e, kind, i in pts:
            t = conv.Conv(s.Mc, s.Jc, 0.05, e); t0 = time.time()
            if len(hist) >= 2: (ea_, xa), (eb_, xb) = hist[-2], hist[-1]; xg = xb + (e - eb_) * (xb - xa) / (eb_ - ea_)
            elif hist: xg = hist[-1][1]
            else: xg = t.lift(s0, xs)
            x, r, st = t.newton(xg); hist.append((e, x))
            f = os.path.join(s.tmp, f"{kind}{i}_{e:.12f}.npz"); conv.save(f, t, x); sink(kind, i, f, e, r, time.time() - t0)


def cmd_escan():
    """--ea= --eb= --N= --J= --M= --Jc= --Mc= --start=STATE --tmp=DIR --out=JSONL [--held=-0.83,-0.37,0.37,0.83]: the Chebyshev coefficients in e of X', M, b = X'V_N and the centre on a piece, and the
    block test a = |1 - X'_d(e) M(e)| of the interpolating polynomial of each degree d at held-out points (smaller than 1 and the centre's error against the solved centre)"""
    import json
    ea, eb, N = float(KW["ea"]), float(KW["eb"]), int(KW["N"]); J, M = int(KW.get("J", 45)), int(KW.get("M", 17)); Jc, Mc = int(KW.get("Jc", 45)), int(KW.get("Mc", 21)); os.makedirs(KW["tmp"], exist_ok=True)
    held = [float(v) for v in KW.get("held", "-0.83,-0.37,0.37,0.83").split(",") if v]; pc = Piece(ea, eb, N, J, M, Jc, Mc, KW["start"], KW["tmp"], held)
    nodes_f, held_f = {}, {}
    def sink(kind, i, f, e, r, dt):
        print(f"{kind} {i} e {e:.9f} D {2 + 1 / e:.4f} |R| {r:.1e} {dt:.0f} s", flush=True); (nodes_f if kind == "node" else held_f)[i] = (f, e)
    pc.run(sink)
    vals = dict(X=[], Mw=[], G=[], x=[]); P0 = None
    for i in range(N):
        f, e = nodes_f[i]; P = Pt(f, J, M, **pc.dims); P.invert(); W = P.W; W.Xw = W.X * W.wB[:, None] / W.wB[None, :]; G = W.b_matrix()
        vals["X"].append(W.Xw.copy()); vals["Mw"].append(P.wmx()); vals["G"].append(G); vals["x"].append(vec_of(P)); print("node", i, "a_dag", opn(W.Xw), flush=True); del P
    # order of the stored values is by node index i of pc.es (ascending e); cheb_coeffs wants s_i = cos((2i+1)pi/2N), descending: reverse
    co = {k: cheb_coeffs(v[::-1]) for k, v in vals.items()}; nrm = lambda c: [float(np.linalg.norm(a, 2)) if np.ndim(a) == 2 else float(np.linalg.norm(a)) for a in c]
    out = dict(ea=ea, eb=eb, N=N, J=J, M=M, Jc=Jc, Mc=Mc, norms={k: nrm(c) for k, c in co.items()}, held=[])
    sh = lambda e: 2 * (e - ea) / (eb - ea) - 1
    for i in sorted(held_f):
        f, e = held_f[i]; P = Pt(f, J, M, **pc.dims); Mt = P.wmx(); xt = vec_of(P); s_ = sh(e); T = np.polynomial.chebyshev.chebvander(np.array([s_]), N - 1)[0]; rec = dict(e=e, s=s_, D=2 + 1 / e, deg=[], a=[], dx=[])
        for d in range(1, N):
            Xd = sum(T[k] * co["X"][k] for k in range(d + 1)); xd = sum(T[k] * co["x"][k] for k in range(d + 1)); I = np.eye(Mt.shape[0])
            rec["deg"].append(d); rec["a"].append(opn(I - Xd @ Mt)); rec["dx"].append(float(np.linalg.norm(xd - xt)))
        out["held"].append(rec); print(json.dumps(rec), flush=True); del P
    with open(KW["out"], "a") as fh: fh.write(json.dumps(out) + "\n")
    return 0


# ---------------------------------------------------------------- section 6: the whole box test in float64 on a piece
KSHARP = 89.96 / 88.5536        # K sharp over the K that kz2_of uses (far_weighted_whole.KSHARP, KOLD): the review's supremum over all n
R_NODE = 1.9e-16                # |X'PF| of the refined centre at D 100 (far_weighted_defect.py bound): what a centre refined with F in 200 bits leaves at a node
R_REST = 3.43e-16               # ||(1 - P)F||_w at D 100, the same


def dense_cd(P):
    """the dense rows-outside matrices of c (block columns of both signs and omega) and d (the other computed columns), weighted as far_weighted_whole.Whole.sym_op"""
    W = P.W; mt = W.mt; nc1 = mt.nc - 1; rows = W.rf; perm = np.searchsorted(rows, W.flip[rows])
    def mat(idx, om):
        A = mt.V[np.ix_(rows, idx)] * W.wr[rows][:, None] / W.wc[idx][None, :]; D = np.hstack([A, A.conj()[perm]])
        return np.hstack([D, (mt.V[rows, -1] * W.wr[rows])[:, None]]) if om else D
    return mat(W.cb[W.cb < nc1], True), mat(W.cx[W.cx < nc1], False)


def vb_weighted(P):
    """the block rows of the columns outside the block, both signs, weighted as Whole.b_matrix before X': G = X'[:, :n] @ VbW"""
    W = P.W; idx = W.cx[W.cx < W.mt.nc - 1]; return np.hstack([W.cols(idx, sg, W.rb) * W.wr[W.rb][:, None] / W.wc[idx][None, :] for sg in (1, -1)])


def ell_bound(most, cn):
    """the best (d, rho) of nk_box.py's inequality from the coefficient norms cn of the N-node interpolant: B = sum cn_k (rho^k + rho^-k)/2 on the ellipse"""
    N = len(cn); best = (np.inf, None, None, None, None)
    for rho in np.geomspace(1.05, 80.0, 90):
        B = sum(c * (rho ** k + rho ** -k) / 2 for k, c in enumerate(cn))
        for d in range(1, N):
            v = box_from_nodes(most, 0.0, d, N, B, rho)
            if v < best[0]: best = (v, d, rho, B, 2 * B * rho ** (-float(d)) / (rho - 1))
    return best


class BoxData:
    """per node of a piece: the weighted block matrix, the node's own inverse, the columns outside, the dense c and d, the strip operators and the state's constants"""
    def __init__(s, state, J, M, dims, J0=90):
        P = Pt(state, J, M, **dims); P.invert(); W = P.W; s.e, s.D = P.e, P.D; s.Mw = P.wmx(); s.X = P.X; s.wB = W.wB; s.Vb = vb_weighted(P); s.Dc, s.Dd = dense_cd(P)
        fw, fq, fwh = import_fw(); s.dH = fw.bound_high(P.fl, J, 2.0, float(J0))["Op"]; s.kz2 = kz2_of(P.fl) * KSHARP; s.ops = ops_sigma(P.fl, J, J0, SIGS); s.xv = vec_of(P)
        s.dims = dict(J=J, M=M, **dims)


def wX(X, wB):
    return X * wB[:, None] / wB[None, :]


def eval_K(bd, XK, wB, rows_n):
    """the entries of the test at one node for the polynomial inverse XK (unweighted): a, a_dag, b_N, c, d_N"""
    Xw = wX(XK, wB); n = rows_n; a = opn(np.eye(n + 1) - Xw @ bd.Mw); G = Xw[:, :n] @ bd.Vb; return dict(a=a, a_dag=opn(Xw), bN=opn(G), c=opn(bd.Dc), dN=opn(bd.Dd)), Xw, G


def box_run(KW, say=print):
    """--ea= --eb= --N= --Ks=2,3,4,6 --J= --M= --Jc= --Mc= --M2= (the columns computed; bQ is the model at --M2q) --start= --tmp= --out=JSONL: the whole test on one piece of e in float64.
    Centres at the N Chebyshev nodes (Newton), the node's own inverse X(e_i), X'_K(e) the Chebyshev series of the X(e_i) cut after K terms, the centre's series cut the same way;
    at each node a, a_dag, b_N, c, d_N with X'_K; sup over the piece by the ellipse inequality from the coefficient norms; dH, K Z2~ (K sharp, S -> 0) at the nodes; D2 from --d2=;
    bQ = a_dag sqrt 2 min_sigma Op_sigma e^(-sigma (M2q + 1 - M)) with sigma <= --cap= ; R = the centre's series tail after K terms (its coefficient norms, geometric beyond the N-node ones) + R_NODE."""
    import json
    ea, eb, N = float(KW["ea"]), float(KW["eb"]), int(KW["N"]); J, M = int(KW.get("J", 60)), int(KW.get("M", 21)); Jc, Mc = int(KW.get("Jc", J)), int(KW.get("Mc", M + 4)); Ks = [int(v) for v in str(KW.get("Ks", "2,3,4,6")).split(",")]; Kx = int(KW["Kx"]) if "Kx" in KW else None
    M2q, cap, d2 = int(KW.get("M2q", 160)), float(KW.get("cap", 0.19)), float(KW.get("d2", 0.08)); loss = KW.get("loss", "1") == "1"; os.makedirs(KW["tmp"], exist_ok=True); dims = dict(M2=M + 8, Lm=M + 8, N1=J + 6)
    held = [float(v) for v in KW.get("held", "-0.83,-0.37,0.37,0.83").split(",") if v]; pc = Piece(ea, eb, N, J, M, Jc, Mc, KW["start"], KW["tmp"], held); nf, hf = {}, {}
    def sink(kind, i, f, e, r, dt): say(f"{kind} {i} e {e:.9f} D {2 + 1 / e:.4f} |R| {r:.1e} {dt:.0f} s"); (nf if kind == "node" else hf)[i] = (f, e)
    pc.run(sink); nodes_ = [BoxData(nf[i][0], J, M, dims) for i in range(N)]; held_ = [BoxData(hf[i][0], J, M, dims) for i in sorted(hf)]; n = nodes_[0].Mw.shape[0] - 1; wB = nodes_[0].wB
    desc = lambda L: L[::-1]                                          # nodes are stored ascending in e; cheb_coeffs wants s_i = cos((2i+1) pi / 2N), descending in e
    CX = cheb_coeffs(desc([b.X for b in nodes_])); Cx = cheb_coeffs(desc([b.xv for b in nodes_])); xn = [float(np.linalg.norm(c)) for c in Cx]
    ratio = [xn[k + 1] / xn[k] for k in range(len(xn) - 1) if xn[k + 1] > 3e-12]; q = float(np.exp(np.mean(np.log(ratio[len(ratio) // 2:])))) if len(ratio) > 3 else 0.5
    T = lambda s_, K: np.polynomial.chebyshev.chebvander(np.array([s_]), K - 1)[0]; sh = lambda e: 2 * (e - ea) / (eb - ea) - 1; out = dict(ea=ea, eb=eb, N=N, J=J, M=M, Jc=Jc, Mc=Mc, M2q=M2q, cap=cap, xcoef=xn, q_fit=q, K=[])
    for K in Ks:
        XK = lambda e: sum(T(sh(e), K)[k] * CX[k] for k in range(K)); per = []; fa, fb, fc, fd = [], [], [], []
        for bd in nodes_:
            v, Xw, G = eval_K(bd, XK(bd.e), wB, n); per.append(v); fa.append(np.eye(n + 1) - Xw @ bd.Mw); fb.append(G); fc.append(bd.Dc); fd.append(bd.Dd)
        hv = [eval_K(bd, XK(bd.e), wB, n)[0] for bd in held_]
        most = {k: max(p[k] for p in per) for k in per[0]}; sup = {}; info = {}
        for key, f in (("a", fa), ("bN", fb), ("c", fc), ("dN", fd)):
            cn = [opn(c) for c in cheb_coeffs(desc(f))]; v, d, rho, B, eps = ell_bound(most[key], cn); sup[key] = v; info[key] = dict(d=d, rho=rho, B=B, eps=eps, factor=ez_factor(d, N), node_max=most[key], held_max=max([h[key] for h in hv] + [0.0]), coef=cn)
        sup["a_dag"] = most["a_dag"] * ez_factor(K - 1, N) if K - 1 < N else np.inf                  # X'_K is a polynomial of degree K - 1: no tail term
        kz2 = max(b.kz2 for b in nodes_); dH = max(b.dH for b in nodes_); bq = []
        for bd in nodes_:
            ops = bd.ops; k = M2q + 1 - M; bq.append(per[nodes_.index(bd)]["a_dag"] * np.sqrt(2) * min(op * np.exp(-g * k) for op, g in zip(ops, SIGS) if g <= cap + 1e-12))
        bQ = max(bq) * ez_factor(K - 1, N); adag = sup["a_dag"]
        a = sup["a"] + (adag * 4.06e-10 if loss else 0.0); bN = sup["bN"] + (adag * 3.93e-10 if loss else 0.0); dN = sup["dN"] + (LOSS["d_add"] if loss else 0.0)
        b = float(np.hypot(bN, bQ)); d = float(np.sqrt(dN ** 2 + d2 ** 2 + dH ** 2)); lt = ztest(a, b, sup["c"], d); Z = lt["Zmax"]; lam = lt["lam_max"]; al = allowed(Z, lam, adag, kz2)
        Kc = K if Kx is None else Kx; tail = sum(xn[Kc:]) + (xn[-1] * q / (1 - q) if q < 1 else np.inf); R = tail + R_NODE + lam * R_REST
        rec = dict(K=K, a=a, a_dag=adag, bN=bN, bQ=bQ, c=sup["c"], dN=dN, dH=dH, d2=d2, b=b, d=d, Z=Z, lam=lam, kz2=kz2, G2=G2_OF(lam), allowed=al, R=R, R_tail=tail, room=al / R if R > 0 else np.inf, closes=bool(Z < 1 and al > R and lt["ok"]), ell=info)
        out["K"].append(rec); say(json.dumps({k: v for k, v in rec.items() if k != "ell"}, default=float))
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(out, default=float) + "\n")
    return out


def cmd_box():
    box_run(KW); return 0


def main():
    cmd = POS[0] if POS else "ellipse"
    if cmd == "ellipse": return cmd_ellipse()
    if cmd == "constants": return cmd_constants()
    if cmd == "diffs": return cmd_diffs()
    if cmd == "escan": return cmd_escan()
    if cmd == "box": return cmd_box()
    if cmd == "perstate": return cmd_perstate()
    if cmd == "chain": chain_states(POS[1], KW["D"].split(","), int(KW.get("M", 33)), int(KW.get("J", 90)), float(KW.get("rho", 0.05)), KW["prefix"]); return 0
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
