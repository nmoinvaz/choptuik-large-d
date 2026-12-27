#!/usr/bin/env python3
"""far_box_plan.py: a measured plan for a certificate of every D in [100, 175] in the weighted norm (#89, proof/A_far_box_plan.md). *numerical evidence*, float64.
No 80-bit type is used (ARM Macs run it). Imports from far_weighted.py (Fields), far_weighted_whole.py (Mats, Whole, lam_test), far_weighted_quad.py (z2_star, cmd_phiabs) and conv.py
(the centre's continuation in D); the existing far_weighted files are not edited. Writes data/far_box_plan.csv (command `csv`). Run from solver/inner_conv; S is a conv.py state (.npz),
OUT a jsonl file outside the repository (raw output goes to the raw-data repository). Memory 1 to 4 GB per command at these sizes.

    far_box_plan.py ellipse [--mutate=nofactor]                      section 4: |P(s)|_2 <= max_i |P(s_i)|_2 / cos(pi d / 2N) on random and planted matrix polynomials; exit 1 when a check fails
    far_box_plan.py chain S --D=115,125,... --M=33 --prefix=P         the centre continued in D (conv.py Newton), P_<D>.npz
    far_box_plan.py near S --h=1e-9,1e-7 [--M=25 --J=60] --prefix=P   states at e0 +- h
    far_box_plan.py constants S --J= --M= --M2= --Lm= --N1= --out=OUT    a, a_dag, b_N, c, d_N, dH of one section (the grid of section 1 of the note: M2 = M + 24, Lm = M2 + 14, N1 = J + 12)
    far_box_plan.py perstate S --nu1=91,161 --out=OUT                  K Z2~, dH and the strip operators per J, D2 (far_weighted_quad.cmd_phiabs, minutes)
    far_box_plan.py check100 blk_full3.json C100.npz [--mutate=noweight]   the constants at D 100 against the `float` of blk_full3.json to 1 %; exit 1 when one fails (3 minutes)
    far_box_plan.py table --grids=G1,G2,.. --perstate=OUT [--csv=..]   section 1: the cheapest (J, M, M2) with Z <= 0.8 per D, certified strip (S) and float strip (F)
    far_box_plan.py diffs --states=C,P1,M1,P2,M2,.. --J=60 --M=21 --out=OUT   first and second differences of X' A(e) and X' V_N(e) in e
    far_box_plan.py escan --ea= --eb= --N= --J= --M= --Jc= --Mc= --start=S --tmp=DIR --out=OUT   Chebyshev coefficients in e on one piece, degree for a <= 0.05 at held-out points
    far_box_plan.py decay --escan=OUT                                  rates and degrees per piece
    far_box_plan.py width --D=150 --w0=1e-11 --steps=13 --xpp=690 ...  step (i): constant X', centre linear in e, doubling half widths; exit 1 unless a width passes and a larger one fails
    far_box_plan.py box --ea= --eb= --N= --Ks=3,4,5 ...                the whole test on one piece (centre, X'_K, a, b_N, b_Q, c, d_N, Z, R, the ellipse); K too small must fail; exit 1 when no K closes (--mutate=inverse0 | center)
    far_box_plan.py cost --blk=blk_full3.json; fftbench [--out=OUT]; plan --blk= --grids= --perstate= --escan= --csv=      sections 3 and 6 (table takes --blk= too)
    far_box_plan.py csv --grids= --perstate= --diffs= --escan= --widthlog= --box= --plan= --fft= --out=data/far_box_plan.csv"""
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
    mt = fwh.Mats(ff, J, M2, Lm, N1); t2 = time.time(); W = fwh.Whole(mt, J, M, fwh.wfun("H", 2.0, 1e12 if MUTATE == "noweight" else float(J0))); dag, a = W.block(); t3 = time.time()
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
        if i >= len(fs): break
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


def cheb_coeffs(vals, kmax=None):
    """Chebyshev coefficients c_k (k < kmax, default N) of the interpolant through the zeros of T_N, in the order of nodes() (values[i] at s_i = cos((2i+1) pi / 2N))"""
    N = len(vals); s = nodes(N); Tk = np.polynomial.chebyshev.chebvander(s, N - 1)
    c = [2.0 / N * sum(Tk[i, k] * vals[i] for i in range(N)) for k in range(N if kmax is None else kmax)]; c[0] = c[0] / 2; return c


def cheb_coeff_norms(vals, norm):
    """the same, one coefficient at a time: only the norms are kept"""
    N = len(vals); Tk = np.polynomial.chebyshev.chebvander(nodes(N), N - 1); out = []
    for k in range(N):
        c = 2.0 / N * sum(Tk[i, k] * vals[i] for i in range(N)); out.append(norm(c / 2 if k == 0 else c)); del c
    return out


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
        P = Pt(state, J, M, **dims); P.invert(); W = P.W; s.e, s.D = P.e, P.D; s.Mw = P.wmx(); s.X = P.X; s.wB = W.wB; s.Vb = vb_weighted(P); s.Dc, s.Dd = dense_cd(P); s.cN, s.dNn = opn(s.Dc), opn(s.Dd)
        fw, fq, fwh = import_fw(); s.dH = fw.bound_high(P.fl, J, 2.0, float(J0))["Op"]; s.kz2 = kz2_of(P.fl) * KSHARP; s.ops = ops_sigma(P.fl, J, J0, SIGS); s.xv = vec_of(P)
        s.dims = dict(J=J, M=M, **dims)


def wX(X, wB):
    return X * wB[:, None] / wB[None, :]


def eval_K(bd, XK, wB, rows_n):
    """the entries of the test at one node for the polynomial inverse XK (unweighted): a, a_dag, b_N, c, d_N"""
    Xw = wX(XK, wB); n = rows_n; a = opn(np.eye(n + 1) - Xw @ bd.Mw); G = Xw[:, :n] @ bd.Vb; return dict(a=a, a_dag=opn(Xw), bN=opn(G), c=bd.cN, dN=bd.dNn), Xw, G


def box_run(KW, say=print):
    """--ea= --eb= --N= --Ks=2,3,4,6 --J= --M= --Jc= --Mc= --M2= (the columns computed; bQ is the model at --M2q) --start= --tmp= --out=JSONL: the whole test on one piece of e in float64.
    Centres at the N Chebyshev nodes (Newton), the node's own inverse X(e_i), X'_K(e) the Chebyshev series of the X(e_i) cut after K terms, the centre's series cut the same way;
    at each node a, a_dag, b_N, c, d_N with X'_K; sup over the piece by the ellipse inequality from the coefficient norms; dH, K Z2~ (K sharp, S -> 0) at the nodes; D2 from --d2=;
    bQ = a_dag sqrt 2 min_sigma Op_sigma e^(-sigma (M2q + 1 - M)) with sigma <= --cap= ; R = the centre's series tail after K terms (its coefficient norms, geometric beyond the N-node ones) + R_NODE."""
    import json
    ea, eb, N = float(KW["ea"]), float(KW["eb"]), int(KW["N"]); J, M = int(KW.get("J", 60)), int(KW.get("M", 21)); Jc, Mc = int(KW.get("Jc", J)), int(KW.get("Mc", M + 4)); Ks = [int(v) for v in str(KW.get("Ks", "2,3,4,6")).split(",")]; Kx = int(KW["Kx"]) if "Kx" in KW else None
    mut = KW.get("mutate")                                                                  # inverse0: X' of one term; center: the centre of one term. Each must make the test fail
    if mut == "inverse0": Ks = [1]
    if mut == "center": Kx = 1
    M2q, cap, d2 = int(KW.get("M2q", 160)), float(KW.get("cap", 0.19)), float(KW.get("d2", 0.08)); loss = KW.get("loss", "1") == "1"; os.makedirs(KW["tmp"], exist_ok=True); dims = dict(M2=M + 8, Lm=M + 8, N1=J + 6)
    held = [float(v) for v in KW.get("held", "-0.83,-0.37,0.37,0.83").split(",") if v]; pc = Piece(ea, eb, N, J, M, Jc, Mc, KW["start"], KW["tmp"], held); nf, hf = {}, {}
    def sink(kind, i, f, e, r, dt): say(f"{kind} {i} e {e:.9f} D {2 + 1 / e:.4f} |R| {r:.1e} {dt:.0f} s"); (nf if kind == "node" else hf)[i] = (f, e)
    pc.run(sink); nodes_ = []; CX = []; Tk_ = np.polynomial.chebyshev.chebvander(nodes(N), N - 1)       # X'(e)'s series is summed as the nodes come, then X is dropped
    for i in range(N):
        b = BoxData(nf[i][0], J, M, dims); nodes_.append(b); j = N - 1 - i
        for k in range(max(Ks)): CX[k:k + 1] = [(CX[k] if k < len(CX) else 0) + 2.0 / N * Tk_[j, k] * b.X]
        b.X = None
    CX[0] = CX[0] / 2; held_ = [BoxData(hf[i][0], J, M, dims) for i in sorted(hf)]; n = nodes_[0].Mw.shape[0] - 1; wB = nodes_[0].wB
    desc = lambda L: L[::-1]                                          # nodes are stored ascending in e; cheb_coeffs wants s_i = cos((2i+1) pi / 2N), descending in e
    Cx = cheb_coeffs(desc([b.xv for b in nodes_])); xn = [float(np.linalg.norm(c)) for c in Cx]
    floor = float(np.median(xn[len(xn) // 2:])); clean = [k for k in range(len(xn)) if xn[k] > 5 * floor]; ks = max(clean) if clean else 0               # the float64 solves of the centre carry noise of this size in x
    rat = [xn[k + 1] / xn[k] for k in range(1, ks)] or [0.1]; q = float(np.exp(np.mean(np.log(rat[-3:]))))
    def x_tail(Kc):
        """what a centre series cut after Kc terms leaves: the clean coefficients from Kc on, then the geometric continuation of the last clean one (the noise floor is not counted)"""
        s_ = sum(xn[k] for k in range(Kc, ks + 1)); return s_ + (xn[ks] * q / (1 - q) if Kc <= ks else xn[ks] * q ** (Kc - ks) / (1 - q))
    T = lambda s_, K: np.polynomial.chebyshev.chebvander(np.array([s_]), K - 1)[0]; sh = lambda e: 2 * (e - ea) / (eb - ea) - 1; out = dict(ea=ea, eb=eb, N=N, J=J, M=M, Jc=Jc, Mc=Mc, M2q=M2q, cap=cap, xcoef=xn, q_fit=q, x_floor=floor, K=[])
    cd_info = {}                                                                                  # c and d_N do not depend on K: their ellipse bound once, then the dense rows are dropped
    for key, att, nm in (("c", "Dc", "cN"), ("dN", "Dd", "dNn")):
        most_ = max(getattr(b, nm) for b in nodes_); cn = cheb_coeff_norms(desc([getattr(b, att) for b in nodes_]), opn); v, d, rho, B, eps = ell_bound(most_, cn)
        cd_info[key] = (v, dict(d=d, rho=rho, B=B, eps=eps, factor=ez_factor(d, N), node_max=most_, held_max=max([getattr(b, nm) for b in held_] + [0.0]), coef=cn))
    for b in nodes_ + held_: b.Dc = b.Dd = None
    for K in Ks:
        XK = lambda e: sum(T(sh(e), K)[k] * CX[k] for k in range(K)); per = []; fa, fb = [], []
        for bd in nodes_:
            v, Xw, G = eval_K(bd, XK(bd.e), wB, n); per.append(v); fa.append(np.eye(n + 1) - Xw @ bd.Mw); fb.append(G)
        hv = [eval_K(bd, XK(bd.e), wB, n)[0] for bd in held_]
        most = {k: max(p[k] for p in per) for k in per[0]}; sup = {}; info = {}
        for key, f in (("a", fa), ("bN", fb)):
            cn = cheb_coeff_norms(desc(f), opn); v, d, rho, B, eps = ell_bound(most[key], cn); sup[key] = v; info[key] = dict(d=d, rho=rho, B=B, eps=eps, factor=ez_factor(d, N), node_max=most[key], held_max=max([h[key] for h in hv] + [0.0]), coef=cn)
        for key in ("c", "dN"): sup[key], info[key] = cd_info[key]
        del fa, fb
        sup["a_dag"] = most["a_dag"] * ez_factor(K - 1, N) if K - 1 < N else np.inf                  # X'_K is a polynomial of degree K - 1: no tail term
        kz2 = max(b.kz2 for b in nodes_); dH = max(b.dH for b in nodes_); bq = []
        for bd in nodes_:
            ops = bd.ops; k = M2q + 1 - M; bq.append(per[nodes_.index(bd)]["a_dag"] * np.sqrt(2) * min(op * np.exp(-g * k) for op, g in zip(ops, SIGS) if g <= cap + 1e-12))
        bQ = max(bq) * ez_factor(K - 1, N); adag = sup["a_dag"]
        a = sup["a"] + (adag * 4.06e-10 if loss else 0.0); bN = sup["bN"] + (adag * 3.93e-10 if loss else 0.0); dN = sup["dN"] + (LOSS["d_add"] if loss else 0.0)
        b = float(np.hypot(bN, bQ)); d = float(np.sqrt(dN ** 2 + d2 ** 2 + dH ** 2)); lt = ztest(a, b, sup["c"], d); Z = lt["Zmax"]; lam = lt["lam_max"]; al = allowed(Z, lam, adag, kz2)
        Kc = K if Kx is None else Kx; tail = x_tail(Kc)
        if "xpp" in KW: tail = ((eb - ea) / 2) ** 2 / 4 * float(KW["xpp"]) if Kc >= 2 else (eb - ea) / 2 * float(KW.get("xp", 29))   # a centre linear in e: the T_2 coefficient is w^2 x'' / 4 (one term: w x'); the nodes' own coefficients are below the float64 floor of x
        R = tail + R_NODE + lam * R_REST
        rec = dict(K=K, a=a, a_dag=adag, bN=bN, bQ=bQ, c=sup["c"], dN=dN, dH=dH, d2=d2, b=b, d=d, Z=Z, lam=lam, kz2=kz2, G2=G2_OF(lam), allowed=al, R=R, R_tail=tail, room=al / R if R > 0 else np.inf, closes=bool(Z < 1 and al > R and lt["ok"]), ell=info)
        out["K"].append(rec); say(json.dumps({k: v for k, v in rec.items() if k != "ell"}, default=float))
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(out, default=float) + "\n")
    return out


def cmd_box():
    """exit 1 when no K closes (--mutate=inverse0 or center must give that)"""
    o = box_run(KW); ok = any(r["closes"] for r in o["K"]); print("closes for K =", [r["K"] for r in o["K"] if r["closes"]], "exit", 0 if ok else 1); return 0 if ok else 1


# ---------------------------------------------------------------- step 2: the table over D from the grids
GAP_S, GAP_F = 58, 40          # Lm - M2 of the D 100 run (strip 0.19, leave_out 0.0103) and the same scaled by 0.19 / 0.32 for the float64 strip (not computed)
N1_S, N1_F = 50, 12            # N1 - J of the run (powers) and of the float64 box


def load_jsonl(f):
    import json
    return [json.loads(l) for l in open(f) if l.strip()]


def d2_at(ps, nu1):
    """D2 at harmonic nu1 by log-linear interpolation of the state's D2 values (perstate --nu1=)"""
    pts = sorted((int(k), v) for k, v in ps["d2"].items())
    if len(pts) == 1: return pts[0][1]
    (x0, y0), (x1, y1) = pts[0], pts[-1]; return float(np.exp(np.log(y0) + (np.log(y1) - np.log(y0)) * (nu1 - x0) / (x1 - x0)))


def z_model(g, ps, M2, strip):
    """Lemma E for the grid row g at M2: strip 'F' (float64, sigma <= 0.6, no losses) or 'S' (sigma <= 0.19 and the D 100 losses of the certified run)"""
    J, M = g["J"], g["M"]; adag = g["a_dag"]; ops = ps["ops"][str(J)]; cap = 0.6 if strip == "F" else SIGMA_STRIP; k = M2 + 1 - M
    bq, sg = bq_of(adag, ops, SIGS, k, cap); d2 = d2_at(ps, M2 + 2); dH = ps["dH"][str(J)]
    a, bN, dN = g["a"], g["bN"], g["dN"]
    if strip == "S": a += adag * 4.06e-10; bN += adag * 3.93e-10; dN += LOSS["d_add"]
    b = float(np.hypot(bN, bq)); d = float(np.sqrt(dN ** 2 + d2 ** 2 + dH ** 2)); lt = ztest(a, b, g["c"], d); Z = lt["Zmax"]; lam = lt["lam_max"]
    return dict(D=g["D"], J=J, M=M, M2=M2, strip=strip, a=a, a_dag=adag, bN=bN, bQ=bq, sigmaQ=sg, b=b, c=g["c"], dN=dN, d2=d2, dH=dH, d=d, Z=Z, lam=lam, ok=int(lt["ok"] and Z < 1),
                kz2=ps["kz2"] * KSHARP, allowed=allowed(Z, lam, adag, ps["kz2"] * KSHARP), n=(J + 1) * (M + 1) + 1)


def section_units(J, M, M2, strip):
    gap, n1 = (GAP_S, N1_S) if strip == "S" else (GAP_F, N1_F); Lm = M2 + gap; N1 = J + n1; nc = (J + 2) * ((M2 + 1) // 2) + 1; return dict(Lm=Lm, N1=N1, nc=nc, rows=(N1 + 1) * (Lm + 1), n=(J + 1) * (M + 1) + 1, units=nc * N1 * (Lm + 1) ** 2)


_BLK = {}


def _blk():
    """the JSON of the D 100 run (blk_full3.json of the raw folder I89-d100-block), from --blk="""
    import json
    if not _BLK:
        if "blk" not in KW: raise SystemExit("pass --blk=PATH/blk_full3.json (raw folder I89-d100-block of choptuik-large-d-raw2)")
        _BLK.update(json.load(open(KW["blk"])))
    return _BLK


def best_rows(grid, ps, zmax=0.8, strips=("F", "S"), M2s=range(30, 262, 2)):
    """for each strip the (J, M, M2) of the grid with Z <= zmax that has the smallest block cost (node_cost, the times of the D 100 run scaled by their cost laws)"""
    out = {}
    for st in strips:
        best = None
        for g in grid:
            for M2 in M2s:
                if M2 < g["M"] + 8: continue
                r = z_model(g, ps, M2, st)
                if r["Z"] <= zmax and r["ok"]:
                    u = section_units(g["J"], g["M"], M2, st); r.update(u); r["cost"] = node_cost(g["J"], g["M"], M2, u["Lm"], u["N1"], blk=_blk())["total"]
                    if best is None or r["cost"] < best["cost"]: best = r
        out[st] = best
    return out


def cmd_table():
    """--grids=g100.jsonl,g115.jsonl,... --perstate=perstate.jsonl --csv=data/far_box_plan.csv: the table of step 2"""
    import csv
    ps = {round(p["D"]): p for p in load_jsonl(KW["perstate"])}; rows = []
    for f in KW["grids"].split(","):
        g = load_jsonl(f)
        if not g: continue
        D = round(g[0]["D"])
        if D not in ps: print("no perstate for D", D); continue
        for g_ in g: g_["D"] = float(g_["D"])
        b = best_rows(g, ps[D], float(KW.get("zmax", 0.8)))
        for st, r in b.items():
            if r is None: print(f"D {D} strip {st}: no (J, M, M2) with Z <= {KW.get('zmax', 0.8)} in the grid"); continue
            rows.append(r); print(f"D {D} strip {st}: J {r['J']} M {r['M']} M2 {r['M2']} Lm {r['Lm']} N1 {r['N1']}: a_dag {r['a_dag']:.3e} b {r['b']:.3f} (bN {r['bN']:.3f} bQ {r['bQ']:.3f}@sigma {r['sigmaQ']:.2f}) c {r['c']:.4f} d {r['d']:.3f} (dN {r['dN']:.3f} D2 {r['d2']:.3f} dH {r['dH']:.3f}) lam {r['lam']:.3f} Z {r['Z']:.4f} KZ2 {r['kz2']:.0f} allowed {r['allowed']:.2e}")
    if "csv" in KW and rows:
        with open(KW["csv"], "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return 0


def cmd_width():
    """step 3 (i): the widest box with ONE X' (the mean of the inverses at the nodes) and a centre linear in e, round e_c = 1/(--D - 2). Ladder of half widths w = --w0 * 2^j: the box test of
    box_run (a, b_N, c, d_N from the nodes at 4 Chebyshev points of [e_c - w, e_c + w], sup by the ellipse inequality; R from --xpp, the norm of x'' measured on a wide piece). Prints
    pass/fail per w; the answer is the largest passing w, and 2 w must fail"""
    import json
    D = float(KW["D"]); ec = 1 / (D - 2); w0 = float(KW.get("w0", 1e-7)); steps = int(KW.get("steps", 14)); res = []
    for j in range(steps):
        w = w0 * 2 ** j; o = dict(KW); o.update(ea=ec - w, eb=ec + w, N=KW.get("N", 4), Ks="1", Kx="2", tmp=os.path.join(KW["tmp"], f"w{j}"), out=KW.get("out", os.devnull))
        r = box_run(o, say=lambda s_: None)["K"][0]; res.append(dict(w=w, dD=w * D * D, **{k: r[k] for k in ("a", "a_dag", "bN", "bQ", "c", "dN", "Z", "lam", "allowed", "R", "room", "closes")}))
        print(json.dumps(res[-1], default=float), flush=True)
        if not r["closes"] and j > 1 and not res[-2]["closes"]: break
    ok = [x for x in res if x["closes"]]; bad = [x for x in res if not x["closes"]]
    print("answer: largest passing half width", max(x["w"] for x in ok) if ok else None, "; first failing", min(x["w"] for x in bad) if bad else None)
    good = bool(ok) and bool(bad) and max(x["w"] for x in ok) < min(x["w"] for x in bad); print("exit", 0 if good else 1); return 0 if good else 1


# ---------------------------------------------------------------- step 4: the cost of a node, from the times of the D 100 run
FULL = dict(J=90, M=33, M2=167, Lm=225, N1=140)
FFT_GAIN = 3.8                  # fftbench: one product of the section's sweep, dense Toeplitz matmuls against a padded 2-D FFT, one thread, numpy
THREADS_RUN, THREADS_TARGET, EFF = 6.0, 20.0, 0.8          # the run used about 5 of 6 threads (495 % CPU); the target machine has 20 threads; efficiency of the extra threads assumed
NODE_SIDE_S = dict(refine=732.0, defect=280.0, fields_x12=1629.0, fields_main=1629.0, d2_cert=2937.0, centre_consts=600.0)   # mm5 and dh610 logs of I89-d100-block; fields_main and centre_consts are not logged: set equal to fields_x12 and 10 min


def dims(J, M, M2, Lm, N1):
    return dict(n=(J + 1) * (M + 1) + 1, nc=(J + 2) * ((M2 + 1) // 2) + 1, rows=(N1 + 1) * (Lm + 1), Lo=Lm + 1)


def step_units(d):
    """the cost laws of far_weighted_block_forecast.timing: section ~ cols N1 Lo^2, a and a_dag ~ n^3, b_N ~ n^2 2 cols, c ~ (2n)^2 rows, d_N ~ min(2 cols, rows)^2 max(2 cols, rows)"""
    n, nc, R, Lo = d["n"], d["nc"], d["rows"], d["Lo"]; N1 = R // Lo - 1
    return dict(section=nc * N1 * Lo ** 2, a=n ** 3, a_dag=n ** 3, bN=n ** 2 * 2 * nc, c=(2 * n) ** 2 * R, dN=min(2 * nc, R) ** 2 * max(2 * nc, R), float=n ** 2 * 2 * nc, rest=1.0)


def node_cost(J, M, M2, Lm, N1, threads=THREADS_TARGET, blk=None, shared=("tails",), fast=()):
    """seconds of one node's block program, step by step, from blk_full3.json's times scaled by the cost laws; `fast` may hold 'floatprod' (b_N from a float product with a bound: x 1/25),
    'fft' (section by FFT products: / FFT_GAIN, measured on one product only), 'dN_once' (c and d_N from one node per box). Peak memory from V, the dense rows of d_N and the Gram embedding"""
    import json
    blk = _blk() if blk is None else blk
    u0 = step_units(dims(**FULL)); u1 = step_units(dims(J, M, M2, Lm, N1)); sp = THREADS_RUN / (threads * EFF) if threads != THREADS_RUN else 1.0; tm = {}
    for k in ("section", "a", "a_dag", "bN", "c", "dN", "float"): tm[k] = blk["time"][k] * u1[k] / u0[k] * sp
    tm["rest"] = blk["time"]["rest"] * sp
    if "floatprod" in fast: tm["bN"] *= 0.04
    if "fft" in fast: tm["section"] /= FFT_GAIN
    d = dims(J, M, M2, Lm, N1); gib = lambda x: x / 2 ** 30; V = d["rows"] * d["nc"] * 16; dense = d["rows"] * 2 * d["nc"] * 16; gram = 3 * (2 * min(2 * d["nc"], d["rows"])) ** 2 * 8
    d0 = dims(**FULL); mem0 = d0["rows"] * d0["nc"] * 16 + d0["rows"] * 2 * d0["nc"] * 16 + 3 * (2 * min(2 * d0["nc"], d0["rows"])) ** 2 * 8; scale = blk["rss_mb"] / 1024 / gib(mem0)
    return dict(times=tm, total=sum(tm.values()), mem_gib=gib(V + dense + gram) * scale, **{k: d[k] for k in ("n", "nc", "rows")})


def cmd_cost():
    import json
    c = node_cost(**FULL, threads=THREADS_RUN); print("full case at 6 threads: total", round(c["total"]), "s (the run:", 16999, "s); memory", round(c["mem_gib"], 1), "GiB (the run: 41.9)")
    for k, v in c["times"].items(): print(f"  {k:8s} {v:9.0f} s  {100 * v / c['total']:5.1f} %")
    c20 = node_cost(**FULL); print("same on 20 threads (efficiency", EFF, "):", round(c20["total"]), "s =", round(c20["total"] / 3600, 2), "h"); return 0


def cmd_near():
    """states at e0 + h and e0 - h of the state POS[1] (same M, J): Newton from the state itself; prefix_p<h>.npz, prefix_m<h>.npz"""
    import conv
    s0, x0 = conv.load(POS[1]); e0 = s0.e
    if "M" in KW:
        t, x, r = solve_center((s0, x0), int(KW["M"]), int(KW["J"]), s0.rho, e0); conv.save(f"{KW['prefix']}_c.npz", t, x); s0, x0 = t, x; print("centre", f"|R| {r:.1e}", flush=True)
    for h in [float(v) for v in KW["h"].split(",")]:
        for tag, sg in (("p", 1), ("m", -1)):
            t, x, r = solve_center((s0, x0), s0.M, s0.J, s0.rho, e0 + sg * h); conv.save(f"{KW['prefix']}_{tag}{h:g}.npz", t, x); print(tag, h, f"|R| {r:.1e}", flush=True)
    return 0


# ---------------------------------------------------------------- step 7: the plan
BANDS = {1: [(100, 175, 100)], 2: [(100, 127.1, 100), (127.1, 175, 130)], 4: [(100, 111.9, 100), (111.9, 127.1, 115), (127.1, 147.2, 130), (147.2, 175, 150)],
         "130+": [(130, 175, 130)]}   # (D low, D high, grid D whose sizes it uses)
INFL = 1.10                                                                                                               # the ellipse factor 1/cos(pi d / 2N) allowed on the near columns


def x_series_K(xn, target=1e-14):
    """terms of the centre's Chebyshev series after which the tail is below target: the clean coefficients (above 5 times the float64 floor of the last three) as they are, then their geometric continuation"""
    floor = float(np.median(xn[len(xn) // 2:])); ks = max([k for k in range(len(xn)) if xn[k] > 5 * floor] or [1]); rat = [xn[k + 1] / xn[k] for k in range(1, ks)] or [0.1]; q = float(np.exp(np.mean(np.log(rat[-3:]))))
    for K in range(1, 60):
        tail = sum(xn[k] for k in range(K, ks + 1)) + (xn[ks] * q / (1 - q) if K <= ks else xn[ks] * q ** (K - ks) / (1 - q))
        if tail <= target: return K
    return 60


def pieces_K(escan, tol=0.05):
    """per escan piece: terms of X' for a <= tol at every held-out point (largest over them) and terms of the centre for a tail below 1e-14 (x_series_K)"""
    out = []
    for o in escan:
        kx = max(next((h["deg"][i] + 1 for i, v in enumerate(h["a"]) if v <= tol), len(h["a"]) + 1) for h in o["held"])
        out.append(dict(ea=o["ea"], eb=o["eb"], N=o["N"], K_X=kx, K_x=x_series_K(o["norms"]["x"])))
    return out


def nodes_for(K, extra=0, infl=INFL):
    """N for the polynomial X' of K terms (degree K - 1 + extra): 1/cos(pi d / 2N) <= infl on a_dag; the near columns b, c and d_N have degree 2 in the box test"""
    d = K - 1 + extra; return int(np.ceil(np.pi * d / (2 * np.arccos(1 / infl))))


def cmd_plan():
    """--grids= --perstate= --escan= --csv=: boxes, nodes, sizes, hours and GB for 1, 2 and 4 boxes, and the same with the sharing and repairs of section 4"""
    import csv
    ps = {round(p["D"]): p for p in load_jsonl(KW["perstate"])}; esc = pieces_K(load_jsonl(KW["escan"])); grids = {}
    for f in KW["grids"].split(","):
        g = load_jsonl(f)
        if g: grids[round(g[0]["D"])] = g
    rows = []
    for nb, bands in BANDS.items():
        for (dlo, dhi, gD) in bands:
            e_lo, e_hi = 1 / (dhi - 2), 1 / (dlo - 2); width = e_hi - e_lo
            same = [p for p in esc if abs((p["eb"] - p["ea"]) - (4.4237e-3 / (2 if nb == "130+" else nb))) < 2e-4]; Kx = max(p["K_X"] for p in same); Kc = max(p["K_x"] for p in same); K = max(Kx, Kc); N = nodes_for(K)
            if gD not in grids: print("no grid for D", gD, "- the configuration is skipped"); continue
            for strip in ("S", "F"):
                b = best_rows(grids[gD], ps[gD], 0.8, (strip,))[strip]
                if b is None: continue
                for variant, fast, shared in (("as run", (), False), ("shared tails", (), True), ("shared + float b_N", ("floatprod",), True), ("shared + float b_N + fft section", ("floatprod", "fft"), True)):
                    c = node_cost(b["J"], b["M"], b["M2"], b["Lm"], b["N1"], fast=fast); side = NODE_SIDE_S["refine"] + NODE_SIDE_S["defect"] + NODE_SIDE_S["fields_x12"] * (0 if shared else 1) + NODE_SIDE_S["fields_main"] + NODE_SIDE_S["centre_consts"] * (0 if shared else 1)
                    once = (NODE_SIDE_S["d2_cert"] + NODE_SIDE_S["fields_x12"] + NODE_SIDE_S["centre_consts"]) if shared else 0.0; sp = THREADS_RUN / (THREADS_TARGET * EFF)
                    t_node = c["total"] + (NODE_SIDE_S["d2_cert"] * (0 if shared else 1) + side) * sp; hours = (N * t_node + once * sp) / 3600
                    rows.append(dict(boxes=nb, D_lo=dlo, D_hi=dhi, strip=strip, variant=variant, K=K, N=N, J=b["J"], M=b["M"], M2=b["M2"], Lm=b["Lm"], N1=b["N1"], Z=b["Z"], t_node_h=t_node / 3600, hours=hours, mem_gib=c["mem_gib"]))
    for r in rows: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return 0


def cmd_fftbench():
    """one product of nk_point.Matrices.sweep at the full case's shape (141 powers, 226 harmonics, 48 columns): dense Toeplitz matmuls against the 2-D FFT convolution; writes a JSON line"""
    import json, time
    rng = np.random.default_rng(0); N1, Lo, nk, h = 141, 226, 48, 90
    X = rng.normal(size=(N1, Lo, nk)) + 1j * rng.normal(size=(N1, Lo, nk)); dd = np.abs(np.subtract.outer(np.arange(Lo), np.arange(Lo)))
    T = [(rng.normal(size=(Lo, Lo)) + 1j * rng.normal(size=(Lo, Lo))) * np.exp(-0.3 * dd) for d in range(N1)]
    F = rng.normal(size=(N1, 2 * h + 1)) + 1j * rng.normal(size=(N1, 2 * h + 1)); t = time.time(); out = np.zeros_like(X)
    for d, tt in enumerate(T): out[d:] += np.matmul(tt, X[:N1 - d])
    td = time.time() - t; t = time.time(); Q = P = 512; FX = np.fft.fft2(F, s=(Q, P), axes=(0, 1)); XX = np.fft.fft2(X, s=(Q, P), axes=(0, 1)); Y = np.fft.ifft2(FX[:, :, None] * XX, axes=(0, 1))[:N1, :Lo + 2 * h]; tf = time.time() - t
    o = dict(kind="fftbench", dense_s=td, fft_s=tf, gain=td / tf, shape=[N1, Lo, nk]); print(json.dumps(o))
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(o) + "\n")
    return 0


def cmd_decay_rows():
    return cmd_decay(quiet=True)


def cmd_decay(quiet=False):
    """--escan=escan.jsonl: per piece, the rate rho of the Chebyshev coefficients of X', the block, X'V_N and the centre (log-linear fit above the float64 floor), the degree for a <= 0.05 predicted
    from the tail of X' (a ~ |M_0| sum_{k > d} |X_k|) and the degree measured at the held-out points; prints them and returns 0"""
    rows = []
    for o in load_jsonl(KW["escan"]):
        h = (o["eb"] - o["ea"]) / 2; nm = o["norms"]; rec = dict(pieces=round(4.4237e-3 / (2 * h)), N=o["N"], ea=o["ea"], eb=o["eb"], D_lo=2 + 1 / o["eb"], D_hi=2 + 1 / o["ea"])
        for k, v in nm.items():
            floor = np.median(v[-3:]) * 5; ks = [i for i in range(len(v)) if v[i] > floor]; i1 = max(ks) if ks else 1; lo = 1
            slope = np.polyfit(np.arange(lo, i1 + 1), np.log(np.array(v[lo:i1 + 1])), 1)[0] if i1 > lo + 1 else np.nan; rec[f"rho_{k}"] = float(np.exp(-slope))
        X = nm["X"]; M0 = nm["Mw"][0]; pred = next((d for d in range(1, len(X)) if M0 * sum(X[d + 1:]) <= 0.05), None)
        meas = max(next((hh["deg"][i] for i, v in enumerate(hh["a"]) if v <= 0.05), np.nan) for hh in o["held"]); mc = max(next((hh["deg"][i] for i, v in enumerate(hh["dx"]) if v <= 1e-12), np.nan) for hh in o["held"])
        rec.update(deg_a_pred=pred, deg_a_meas=meas, deg_x_1e12=mc, adag=X[0], x1_over_h=nm["x"][1] / h, xpp=4 * nm["x"][2] / h ** 2); rows.append(rec)
        if not quiet: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()})
    return rows


def cmd_check100():
    """acceptance 1: the constants of section_constants at D 100 (the centre c90_73r of the certified run, J 90 M 33, a section with M2 57 and Lm 71) against the `float` entry of blk_full3.json
    (M2 167, Lm 225) to 1 % for a_dag, b_N, c and d_N; `a` is the rounding of the float product and is only required to be below 1e-6 in both. Exit 1 when one fails; --mutate=noweight (no weights) must"""
    import json
    ref = json.load(open(POS[1]))["float"]; o = section_constants(POS[2], 90, 33, int(KW.get("M2", 57)), int(KW.get("Lm", 71)), int(KW.get("N1", 102)), 90); bad = 0
    for k in ("a_dag", "bN", "c", "dN"):
        r = o[k] / ref[k] - 1; ok = abs(r) < 0.01; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {k}: mine {o[k]:.10g} float of blk_full3 {ref[k]:.10g} ({r:+.1e})")
    ok = o["a"] < 1e-6 and ref["a"] < 1e-6; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} a: mine {o['a']:.3g}, blk_full3 {ref['a']:.3g} (rounding of the float product, below 1e-6 in both)")
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(dict(kind="check100", mine=o, ref=ref, mutate=MUTATE), default=float) + "\n")
    print("exit", 1 if bad else 0); return 1 if bad else 0


def ellipse_rows():
    """the planted rows of section 5 for the CSV: the true maximum between nodes, the node maximum and the factor, per (d, N)"""
    rng = np.random.default_rng(7); fine = np.linspace(-1, 1, 20001); rows = []
    for d, N in ((5, 9), (11, 16), (14, 40), (20, 61), (60, 61)):
        best = None
        for s0 in np.linspace(0.0, 1.0, 241):
            c = extremal_poly(d, N, s0); mx = np.abs(np.polynomial.chebyshev.chebval(fine, c)).max(); nm = np.abs(np.polynomial.chebyshev.chebval(nodes(N), c)).max()
            if best is None or mx / nm > best[0]: best = (mx / nm, s0)
        rows.append(("ellipse", d, N, best[0], ez_factor(d, N)))
    return rows


def cmd_csv():
    """--grids= --perstate= --diffs= --escan= --widthlog= --box= --plan= --fft= --out=data/far_box_plan.csv: the long table (kind, D, J, M, M2, name, value) behind proof/A_far_box_plan.md"""
    import csv
    ps = {round(p["D"]): p for p in load_jsonl(KW["perstate"])}; R = []
    add = lambda kind, D, J, M, M2, name, v: R.append([kind, "" if D is None else f"{D:.4f}", J, M, M2, name, f"{v:.6g}" if isinstance(v, (float, np.floating)) else v])
    for f in KW["grids"].split(","):
        for g in load_jsonl(f):
            for k in ("a", "a_dag", "bN", "c", "dN", "dH", "t_section", "n"): add("grid", g["D"], g["J"], g["M"], g["M2"], k, g[k])
    for D, p in ps.items():
        add("state", p["D"], "", "", "", "KZ2_sharp", p["kz2"] * KSHARP)
        for J, v in p["dH"].items(): add("state", p["D"], J, "", "", "dH", v)
        for nu, v in p["d2"].items(): add("state", p["D"], "", "", nu, "D2", v)
    for f in KW["grids"].split(","):
        g = load_jsonl(f)
        if g and round(g[0]["D"]) in ps:
            for st, r in best_rows(g, ps[round(g[0]["D"])]).items():
                if r:
                    for k in ("a_dag", "bN", "bQ", "c", "d", "lam", "Z", "allowed", "Lm", "N1", "cost"): add(f"table_{st}", r["D"], r["J"], r["M"], r["M2"], k, r[k])
    for o in load_jsonl(KW["diffs"]):
        for p in o["ph"]:
            if abs(abs(p["de"]) - 1e-7) < 1e-9 and p["de"] > 0:
                add("diff", o["D"], o["J"], o["M"], "", "dA_per_e", p["dA_per_e"]); add("diff", o["D"], o["J"], o["M"], "", "dB_per_e", p["dB_per_e"])
        for s in o["second"]:
            if abs(s["h"] - 1e-5) < 1e-7: add("diff", o["D"], o["J"], o["M"], "", "d2A_per_e2", s["dA2_per_e2"]); add("diff", o["D"], o["J"], o["M"], "", "d2B_per_e2", s["dB2_per_e2"])
        add("diff", o["D"], o["J"], o["M"], "", "a_dag", o["a_dag"])
    for r in cmd_decay_rows(): 
        for k in ("rho_X", "rho_G", "rho_Mw", "rho_x", "deg_a_pred", "deg_a_meas", "deg_x_1e12", "xpp"): add("decay", r["D_lo"], f"pieces={r['pieces']}", f"D_hi={r['D_hi']:.1f}", r["N"], k, r[k])
    for f in [KW.get("widthlog", "")]:
        if f and os.path.exists(f):
            import json
            for l in open(f):
                if l.startswith("{"):
                    o = json.loads(l); [add("width", None, 75, 17, "", k, o[k]) for k in ("w", "a", "Z", "lam", "allowed", "R", "closes")]
    for f in [KW.get("box", "")]:
        if f and os.path.exists(f):
            for o in load_jsonl(f):
                for r in o["K"]:
                    for k in ("a", "a_dag", "bN", "bQ", "c", "dN", "dH", "Z", "lam", "allowed", "R", "room", "closes"): add(f"box_N{o['N']}", 2 + 1 / ((o["ea"] + o["eb"]) / 2), o["J"], o["M"], r["K"], k, r[k])
                    add(f"box_N{o['N']}", 2 + 1 / ((o["ea"] + o["eb"]) / 2), o["J"], o["M"], r["K"], "factor_a", r["ell"]["a"]["factor"])
    if os.path.exists(KW.get("fft", "")):
        for o in load_jsonl(KW["fft"]): add("fftbench", None, "", "", "", "dense_s", o["dense_s"]); add("fftbench", None, "", "", "", "fft_s", o["fft_s"]); add("fftbench", None, "", "", "", "gain", o["gain"])
    for r in ellipse_rows(): add("ellipse", None, r[1], "", r[2], "true_over_node_max", r[3]); add("ellipse", None, r[1], "", r[2], "bound_factor", r[4])
    if "plan" in KW and os.path.exists(KW["plan"]):
        for r in csv.DictReader(open(KW["plan"])):
            for k in ("K", "N", "t_node_h", "hours", "mem_gib"): add(f"plan_{r['strip']}_{r['variant'].replace(' ', '_')}", float(r["D_lo"]), r["J"], r["M"], r["M2"], f"{r['boxes']}boxes_{k}", float(r[k]))
    with open(KW["out"], "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["kind", "D", "J", "M", "M2", "name", "value"]); w.writerows(R)
    print(len(R), "rows ->", KW["out"]); return 0


def main():
    cmd = POS[0] if POS else "ellipse"
    if cmd == "ellipse": return cmd_ellipse()
    if cmd == "constants": return cmd_constants()
    if cmd == "diffs": return cmd_diffs()
    if cmd == "escan": return cmd_escan()
    if cmd == "csv": return cmd_csv()
    if cmd == "check100": return cmd_check100()
    if cmd == "decay": cmd_decay(); return 0
    if cmd == "fftbench": return cmd_fftbench()
    if cmd == "plan": return cmd_plan()
    if cmd == "near": return cmd_near()
    if cmd == "cost": return cmd_cost()
    if cmd == "width": return cmd_width()
    if cmd == "table": return cmd_table()
    if cmd == "box": return cmd_box()
    if cmd == "perstate": return cmd_perstate()
    if cmd == "chain": chain_states(POS[1], KW["D"].split(","), int(KW.get("M", 33)), int(KW.get("J", 90)), float(KW.get("rho", 0.05)), KW["prefix"]); return 0
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
