#!/usr/bin/env python3
"""far_weighted_whole.py: the whole bound of the all-harmonics certificate in the weighted mean-square norm H at one D, in float64 (#89, proof/A_far_d100.md).
*numerical evidence*. No interval arithmetic, no certificate. Needs numpy, scipy, python-flint (nk_point.py imports it); no longdouble, so ARM Macs run it.

Lemma E of proof/A_far_weighted.md: T = 1 - A'DF = [[a, b], [c, d]] on the block B (powers p <= J, odd harmonics |mu| <= M, and omega) and the rest, in
the norm of H (weights (1 + (p + |mu|)/J0)^s, omega weighted 1). The matrices of d Phi come from nk_point.Matrices (batched float64 products), fed with the
float64 fields of far_weighted.Fields in place of nk_point's enclosed ones. Inputs outside the computed columns are bounded as in the lemmas:
    harmonics above M2:  Lemma D1 (block rows, strip sigma) and D2 (other rows, far_weighted_quad.cmd_phiabs), powers above J + 1: Lemma C (far_weighted.bound_high).

    far_weighted_whole.py centre STATE.npz                                   F(centre) in H and in l1 (the Y0 of the test)
    far_weighted_whole.py run STATE.npz --M=33 --M2=109 --Lm=123 --J0=90,45 --d2=0.16192,0.16301 --label=.. --out=run.json
                                                                             the five numbers a, b, c, d, a_dag per J0 on one build of the columns (an hour)
    far_weighted_whole.py highterms run.json --state=STATE.npz [--M2= --r= --i=]   D1 (bQ) and Lemma C (dH) alone, in seconds
    far_weighted_whole.py table run.json --defect90=.. --defect45=.. --csv=data/far_weighted_whole.csv     the test and the defect it allows (K sharp, with and without the factor 1.22)
    far_weighted_whole.py scan run.json... --state=STATE.npz --r=0.04 --J0=90,45 --d2=0.16192,0.16301 --M2=85:260:6 [--defect90= --defect45=] [--csv=data/far_weighted_whole_scan.csv --append=1]
                                                                             bQ, b, Z and the needed defect at each M2 from the constants of a run
    far_weighted_whole.py lowd run.json --dH=100:0.6114,75:0.75,59:0.9 --defect90= --defect45= [--csv=data/far_weighted_whole_lowd.csv]
                                                                             forecast: the test with dH at lower D and everything else held at the run's value
    far_weighted_whole.py check [--mutate=drop|colnorm|noweight|noharm]      controls, exit 1 when one fails

Commands run from solver/inner_conv with the states of the raw folders I89-low-dh370/states and I89-d100-dh170."""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
MUTATE = KW.get("mutate")
sys.argv = [v for v in sys.argv if not v.startswith("--mutate")]      # nk_point reads its own --mutate from argv

import far_weighted as fw  # noqa: E402
import nk_point as nk  # noqa: E402


class FloatFields:
    """the fields nk_point.Matrices reads, as float arrays [power, harmonic + h] with no error bound"""
    def __init__(s, fl, N1, L):
        r, e, e1 = fl.r, fl.e, fl.e1; b = fl.b; s.st = fl; c, Y, Z, E, P = fl.c, fl.Y, fl.Z, fl.E, fl.P
        W = b.mul(c, Y); G = b.mul(c, Z); Y1 = Y + e1 * b.up(b.mul(E, Y)); Z1 = e * b.up(Z + e1 * b.up(b.mul(E, Z))); R1 = e1 * b.up(P - 2 * E)
        f = dict(c=c, W=W, G=G, Y1=Y1, Z1=Z1, R1=R1, Z=Z, Y=Y, E=E, P=P)
        s.f = {k: v[:N1 + 2] for k, v in f.items()}; s.err = {k: 0.0 for k in f}; s.w, s.e, s.rho = fl.w, fl.e, r


class Mats(nk.Matrices):
    """nk_point.Matrices on float fields: V[(j, mu), column], the columns the unit vectors at (q, nu), q <= J + 1, nu odd in 1..M2, then omega"""
    def __init__(s, ff, J, M2, Lm, N1, tol=2e-9):
        s.st, s.N1, s.Lm = ff, N1, Lm; mu = lambda l, p: (lambda v: v[v % 2 == p])(np.arange(-l, l + 1)); s.o, s.v = mu(Lm, 1), mu(Lm, 0)
        s.mi = mu(M2, 1); s.mi = s.mi[s.mi > 0]; s.J1 = J + 1; s.f, s.err = ff.f, ff.err
        w, e = float(ff.w), float(ff.e); s.w0, s.e0 = w, e; s.rf = r = float(ff.rho); j = np.arange(N1 + 2)[:, None]; e1 = e / (1 - e)
        s.b = 2 * (j + 1) / (2 * j + 2 + 1j * s.o[None] * w) / r; s.a = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * s.o[None] * w); s.h = 1 / (1 + e1 * (2 * j + 2))
        s.nc = (J + 2) * len(s.mi) + 1; s.cols = (np.repeat(np.arange(J + 2), len(s.mi)), np.tile(s.mi, J + 2)); s.m_it, s.rem = 0, 0.0
        s.q = nk.Norms(s, extra=True).q; s.ab, s.tol, s.pro = False, tol, False
        V = np.empty((N1 + 1, len(s.o), s.nc), s.dt); t0 = time.time(); s.t = []
        def put(c0, nk_, P): V[:, :, c0:c0 + nk_] = P; s.t.append((c0 + nk_, time.time() - t0))
        s.sweep(put); s.V = V.reshape((N1 + 1) * len(s.o), s.nc)
        s.jr, s.mr = np.repeat(np.arange(N1 + 1), len(s.o)), np.tile(s.o, N1 + 1)


def wfun(kind, s, J0, Jm=None):
    """weight of (power p, harmonic mu): 'H' (1 + (p + |mu|)/J0)^s, 'comb' (1 + p/Jp + |mu|/Jm)^s"""
    if kind == "comb": return lambda p, m: (1 + p / J0 + np.abs(m) / (J0 if Jm is None else Jm)) ** s
    return lambda p, m: (1 + (p + np.abs(m)) / J0) ** s


def opnorm(A, tol=1e-6):
    """the largest singular value of a dense matrix: the dense SVD when small, else Lanczos on A* A"""
    if min(A.shape) <= 600 and not hasattr(A, 'matvec'): return float(np.linalg.svd(A, compute_uv=False)[0])
    from scipy.sparse.linalg import svds
    return float(svds(A, k=1, tol=tol, return_singular_vectors=False)[0])


class Whole:
    """a, b, c, d of Lemma E in H for the block (powers <= J, odd |mu| <= M, omega) from the computed columns of d Phi (Mats)"""
    def __init__(s, mt, J, M, wf, mutate=None):
        s.mt, s.J, s.M, s.mut = mt, J, M, mutate; s.wf = wf; jr, mr = mt.jr, mt.mr; no = len(mt.o); s.no = no
        s.flip = jr * no + (no - 1 - (np.arange(len(jr)) % no)); s.wr = wf(jr, mr)
        s.inb = (jr <= J) & (np.abs(mr) <= M); s.rb = np.nonzero(s.inb)[0]; s.rf = np.nonzero(~s.inb)[0]
        cq, cn = mt.cols; s.cq, s.cn = np.append(cq, 0), np.append(cn, 0); s.nc = mt.nc
        s.cb = np.nonzero((cq <= J) & (cn <= M))[0]; s.cx = np.nonzero(~((cq <= J) & (cn <= M)))[0]
        s.wc = wf(cq, cn)

    def cols(s, idx, sign, rows):
        V = s.mt.V; return V[np.ix_(rows, idx)] if sign > 0 else V[np.ix_(s.flip[rows], idx)].conj()

    def block(s):
        """Mx = I - P dPhi on the block (both signs of nu), the omega column, the pin row; X' = Mx^-1"""
        mt, J, M = s.mt, s.J, s.M; rb = s.rb; n = len(rb); jr, mr = mt.jr[rb], mt.mr[rb]
        cid = {(int(q), int(v)): i for i, (q, v) in enumerate(zip(*mt.cols))}
        Mx = np.zeros((n + 1, n + 1), complex); Mx[:n, :n] = np.eye(n)
        for k in range(n):
            col = cid[(int(jr[k]), abs(int(mr[k])))]; Mx[:n, k] -= (mt.V[rb, col] if mr[k] > 0 else mt.V[s.flip[rb], col].conj())
        Mx[:n, n] = -mt.V[rb, -1]; Mx[n, np.nonzero((jr == 0) & (np.abs(mr) == 1))[0]] = 1
        s.n, s.Mx, s.cid = n, Mx, cid; s.wB = np.append(s.wr[rb], 1.0)
        Mw = Mx * s.wB[:, None] / s.wB[None, :]; s.Mw = Mw
        s.X = np.linalg.inv(Mx); Xw = s.X * s.wB[:, None] / s.wB[None, :]
        if s.mut == "noweight": Xw = s.X
        s.Xw = Xw; s.a_dag = opnorm(Xw); s.Mnorm = opnorm(Mw); s.a_dag_l1 = float(np.abs(Xw).sum(0).max())
        R = np.eye(n + 1) - s.X @ Mx; s.a = opnorm(R * s.wB[:, None] / s.wB[None, :]); s.R = None
        return s.a_dag, s.a

    def b_matrix(s):
        """X'_w times the block rows of the computed columns outside the block (both signs of nu), weighted by 1/w of the column: the matrix of b"""
        mt, n = s.mt, s.n; idx = s.cx[s.cx < mt.nc - 1]; parts = []; s.names = []
        for sign in (1, -1):
            G = np.empty((n + 1, len(idx)), complex)
            for a0 in range(0, len(idx), 256):
                ii = idx[a0:a0 + 256]; Vb = s.cols(ii, sign, s.rb) * (1 if s.mut == "noweight" else s.wr[s.rb][:, None])
                G[:n, a0:a0 + len(ii)] = s.Xw[:n, :n] @ Vb; G[n, a0:a0 + len(ii)] = s.Xw[n, :n] @ Vb
            parts.append(G / s.wc[idx][None, :]); s.names += [(int(mt.cols[0][i]), sign * int(mt.cols[1][i])) for i in idx]
        s.G = np.concatenate(parts, axis=1); return s.G

    def b_N(s):
        G = s.b_matrix(); op = opnorm(G); col = np.sqrt((np.abs(G) ** 2).sum(0)); k = int(col.argmax())
        s.b_col = float(col[k]); s.b_frob = float(np.sqrt((col ** 2).sum())); s.b_top = s.names[k]; s.b_cols_sorted = sorted(zip(col.tolist(), s.names), reverse=True)[:8]
        return float(col.max()) if s.mut == "colnorm" else op

    def sym_op(s, rows, idx, omega=False):
        """the operator from the unit vectors of the signed columns (idx, +) and (idx, -) (and omega) to the weighted rows, as a LinearOperator on
        dense complex vectors; the minus columns are the conjugate of the plus columns with the rows reflected, so one array is held"""
        from scipy.sparse.linalg import LinearOperator
        A = s.mt.V[np.ix_(rows, idx)] * s.wr[rows][:, None] / s.wc[idx][None, :]; perm = np.searchsorted(rows, s.flip[rows]); ni = len(idx); Ac = A.conj()
        w = (s.mt.V[rows, -1] * s.wr[rows]) if omega else None; nn = 2 * ni + (1 if omega else 0); pinv = np.argsort(perm)
        def mv(x):
            x = np.ravel(x); y = A @ x[:ni] + (Ac @ x[ni:2 * ni])[perm]
            return y + w * x[-1] if omega else y
        def rmv(y):
            y = np.ravel(y); x = np.concatenate([A.conj().T @ y, A.T @ y[pinv]])
            return np.append(x, np.vdot(w, y)) if omega else x
        return LinearOperator((len(rows), nn), matvec=mv, rmatvec=rmv, dtype=complex)

    def c_norm(s, rows=None):
        """T_FB: rows outside the block, block columns of both signs plus the omega column (weight 1)"""
        rows = s.rf if rows is None else rows; idx = s.cb[s.cb < s.mt.nc - 1]; return opnorm(s.sym_op(rows, idx, omega=True))

    def d_norm(s, rows=None):
        """T_FF: rows outside the block, the computed columns outside the block, both signs"""
        rows = s.rf if rows is None else rows; idx = s.cx[s.cx < s.mt.nc - 1]; return opnorm(s.sym_op(rows, idx))

    def region_cols(s, which):
        idx = s.cb if which == "B" else s.cx; idx = idx[idx < s.mt.nc - 1]; return [(idx, 1), (idx, -1)]


def lam_test(a, b, c, d):
    """Lemma E (A_far_weighted.md section 5): a lambda that puts the bound below 1 exists iff a, d < 1 and b c < (1 - a)(1 - d). Max norm: Z = max(a + b/lam,
    lam c + d); sum norm: Z = max(a + lam c, b/lam + d). Each is minimized over lambda on a grid"""
    lams = np.geomspace(max(b, 1e-9) / 100, max(b, 1) * 100, 6000) if c > 0 else np.array([1.0])
    Zmax = np.maximum(a + b / lams, lams * c + d); Zsum = np.maximum(a + lams * c, b / lams + d); i, j = int(Zmax.argmin()), int(Zsum.argmin())
    return dict(ok=bool(a < 1 and d < 1 and b * c < (1 - a) * (1 - d)), margin=(1 - a) * (1 - d) / max(b * c, 1e-300), Zmax=float(Zmax[i]), lam_max=float(lams[i]),
                Zsum=float(Zsum[j]), lam_sum=float(lams[j]))


def y0_needed(Z, a_dag, KZ2):
    """the largest Y0 in ||.||_w for which K Y0 + (Z - 1) R + Z2 R^2 / 2 < 0 has a root: (1 - Z)^2 / (2 a_dag K Z2~)"""
    return (1 - Z) ** 2 / (2 * a_dag * KZ2) if Z < 1 else 0.0


KZ2 = {90.0: 7.54e3, 45.0: 6.73e3}      # K Z2~ at S -> 0 with K 88.6 and 44.7, data/far_weighted_quad.csv (table of A_far_weighted_lemmas.md section 3)
KOLD = {90.0: 88.6, 45.0: 44.7}
KSHARP = {90.0: 89.96, 45.0: 45.17}     # sup over p, |mu| <= 900 (the independent review of Lemma G)
CONV = 1.22                             # a_dag is an l2 norm on the real coordinates of mu > 0; Z2 uses |Y|_w + |omega|: the review of Lemmas G and D bounds the cost in the product by 1.22


def needed(o, K=None):
    """the largest centre defect |F|_H the test allows at the run's Z (max norm), without and with the factor CONV on a_dag"""
    J0 = o["J0"]; K = K or KSHARP[J0]; z2 = KZ2[J0] / KOLD[J0]; Z = o["Zmax"]
    return y0_needed(Z, o["a_dag"], K * z2), y0_needed(Z, o["a_dag"] * CONV, K * z2)


def high_terms(state, J, M, M2, s, J0, r, N1, dag, Lop=90):
    """D1 (min over sigma of a_dag sqrt(2) Op_sigma e^{-sigma (M2 + 1 - M)}) and Lemma C. The fields carry only Lop harmonics: harmonics past the centre's own
    are rounding noise, and the strip weight e^{sigma |mu|} blows them up (Op_sigma is inf above sigma 0.26 at Lop 123 on the M 73 centre, 0.34 at Lop 90)"""
    fl = fw.Fields(state, r, max(N1 + 8, 130), Lop); sg = np.arange(0.0, 0.62, 0.02); ops = [fw.bound_high(fl, J, s, J0, sigma=g, kind="H", jh=0)["Op"] for g in sg]
    kq = M2 + 1 - M; v = [op * np.exp(-g * kq) for op, g in zip(ops, sg)]; i = int(np.argmin(v))
    return dag * np.sqrt(2) * v[i], float(sg[i]), fw.bound_high(fl, J, s, J0)["Op"]


def scan_m2(o, fl, M2s, d2, defect=None):
    """D1 and the test at each M2 of M2s for the constants of the run o (its a, a_dag, bN, c, dN, dH), with D2 = d2: bQ is the only entry that depends on M2"""
    sg = np.arange(0.0, 0.62, 0.02); ops = [fw.bound_high(fl, o["J"], o["s"], o["J0"], sigma=g, kind="H", jh=0)["Op"] for g in sg]; d = float(np.sqrt(o["dN"] ** 2 + d2 ** 2 + o["dH"] ** 2)); rows = []
    for M2 in M2s:
        k = M2 + 1 - o["M"]; v = [op * np.exp(-g * k) for op, g in zip(ops, sg)]; i = int(np.argmin(v)); bQ = o["a_dag"] * np.sqrt(2) * v[i]; b = float(np.hypot(o["bN"], bQ))
        lt = lam_test(o["a"], b, o["c"], d); n1, n3 = needed(dict(o, Zmax=lt["Zmax"]))
        rows.append(dict(J0=o["J0"], M2=M2, k=k, bQ=bQ, sigmaQ=float(sg[i]), b=b, d=d, closes=int(lt["ok"]), Zmax=lt["Zmax"], need=n1, need_conv=n3, **({"margin_conv": n3 / defect} if defect else {})))
    return rows


def run(state, J, M, M2, Lm, N1, s, J0s, r=0.04, d2s=None, label="", Lop=90):
    """the five numbers of Lemma E at one block, for each J0 of J0s on one build of the columns; d2s: sqrt(C R) of D2 at nu1 = M2 per J0 (from cmd_phiabs)"""
    t0 = time.time(); fl = fw.Fields(state, r, max(N1 + 8, 130), max(Lm, 40)); ff = FloatFields(fl, N1, fl.L); tf = time.time() - t0
    mt = Mats(ff, J, M2, Lm, N1); tm = time.time() - t0 - tf; outs = []
    for J0, d2 in zip(J0s, d2s or [None] * len(J0s)):
        t1 = time.time(); W = Whole(mt, J, M, wfun("H", s, J0), MUTATE); dag, a = W.block()
        bN = W.b_N(); bF = W.b_col; c = W.c_norm(); dN = W.d_norm(); bQ, gQ, dH = high_terms(state, J, M, M2, s, J0, r, N1, dag, Lop)
        b = float(np.sqrt(bN ** 2 + bQ ** 2)) if MUTATE != "drop" else bN
        d = float(np.sqrt(dN ** 2 + (d2 or 0.0) ** 2 + dH ** 2))
        out = dict(label=label, D=fl.D, J=J, M=M, M2=M2, Lm=Lm, N1=N1, s=s, J0=J0, n=W.n, a_dag=dag, a_dag_l1=W.a_dag_l1, a=a, bN=bN, bN_frob=W.b_frob, bN_col=bF, bQ=bQ, sigmaQ=gQ, c=c, dN=dN,
                   d2=d2, dH=dH, b=b, d=d, cond_w=dag * W.Mnorm, t_fields=tf, t_mats=tm, t_weight=time.time() - t1, top=W.b_top, top8=W.b_cols_sorted)
        out.update(lam_test(a, b, c, d)); out["lam_test_dN"] = lam_test(a, b, c, dN); outs.append(out)
    return outs


def centre(state, J0s=(90.0, 45.0), s=2.0, r=0.04, L=150, N=160, mutate=None):
    """F(centre) = Phi(Y) - Y on the box of the stored state, in H (the weight of each J0) and in l1; mutate=noharm drops the harmonic +-5 of every power of Y first"""
    fl = fw.Fields(state, r, N, L)
    if mutate == "noharm":
        Y = fl.Y.copy(); Y[:, fl.L + 5] = 0; Y[:, fl.L - 5] = 0; fl.Yn, _ = fw.ls.phi(fl.b, Y); F = fl.Yn - Y
    else: F = fl.Yn - fl.Y
    out = dict(D=fl.D, l1=float(np.abs(F).sum()), sup=float(np.abs(F).max()))
    for J0 in J0s: out[f"H{J0:g}"] = fw.wl2(F, fw.weights(F.shape[0], fl.L, s, J0))
    return out


def small_case(state=None):
    state = state or os.path.join(os.environ.get("I89_STATES", os.path.join(HERE, "..", "..", "..", "out-89hb", "raw0", "I89-low-dh370", "states")), "u_13_90_100.npz")
    return run(state, 12, 5, 11, 25, 22, 2.0, [90.0], d2s=[0.2], label="small")[0]


def check():
    """controls: the engine against Far.K columns, the block inverse, the operator norm against a dense SVD, the zero of the columns above J + 1, and the mutations of
    the task (drop, colnorm, noweight, noharm). Exit 1 when one fails, which every --mutate must cause"""
    state = os.environ.get("I89_STATE", os.path.join(HERE, "..", "..", "..", "out-89hb", "raw0", "I89-low-dh370", "states", "u_13_90_100.npz")); bad = []
    def ok(name, cond, val): print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}"); (None if cond else bad.append(name))
    o = small_case(state)
    fl = fw.Fields(state, 0.04, 100, 40); ff = FloatFields(fl, 22, fl.L); mt = Mats(ff, 12, 11, 25, 22); wf = wfun("H", 2.0, 90.0); Wh = Whole(mt, 12, 5, wf, MUTATE); dag, a = Wh.block()
    K = fl.far.K(fl.far.unit(5, 3)); i = [k for k in range(mt.nc - 1) if mt.cols[0][k] == 5 and mt.cols[1][k] == 3][0]
    ok("columns equal Far.K", np.abs(mt.V[:, i].reshape(23, -1) - K[:23][:, fl.L + mt.o]).max() < 1e-7, np.abs(mt.V[:, i].reshape(23, -1) - K[:23][:, fl.L + mt.o]).max())
    ok("block inverse a < 1e-6", a < 1e-6, a)
    sv = np.linalg.svd(Wh.Mw, compute_uv=False); ok("a_dag = 1 / sigma_min of the weighted block", abs(dag * sv[-1] - 1) < 1e-3, dag * sv[-1])
    bN = Wh.b_N(); Gd = np.linalg.svd(Wh.G, compute_uv=False)[0]
    ok("b_N is the operator norm of the weighted X' V", abs(bN - Gd) < 1e-6 * Gd, (bN, Gd))
    ok("operator norm above the largest column", Gd > Wh.b_col * 1.0001, (Gd, Wh.b_col))
    mt2 = Mats(ff, 13, 11, 25, 22); sel = (mt2.jr <= 12)
    ok("columns at power J + 2 leave rows j <= J zero", np.abs(mt2.V[sel][:, [k for k in range(mt2.nc - 1) if mt2.cols[0][k] == 14]]).max() < 1e-12, np.abs(mt2.V[sel][:, [k for k in range(mt2.nc - 1) if mt2.cols[0][k] == 14]]).max())
    rows = Wh.rf; idx = Wh.cx[Wh.cx < mt.nc - 1]; Dd = np.concatenate([Wh.cols(idx, sg, rows) * Wh.wr[rows][:, None] / Wh.wc[idx][None, :] for sg in (1, -1)], axis=1)
    sd = np.linalg.svd(Dd, compute_uv=False)[0]; dn = Wh.d_norm(); ok("d_N by the symmetric operator equals the dense SVD of both signs", abs(dn - sd) < 1e-5 * sd, (dn, sd))
    ok("b >= sqrt(bN^2 + bQ^2)", o["b"] >= np.sqrt(o["bN"] ** 2 + o["bQ"] ** 2) * (1 - 1e-12), (o["b"], o["bN"], o["bQ"]))
    ok("b_N is the operator norm of the run", abs(o["bN"] - Gd) < 1e-6 * Gd, (o["bN"], Gd))
    c = centre(state, mutate=MUTATE); ok("the centre's defect in H below 1e-2", c["H90"] < 1e-2, c)
    print("exit", 1 if bad else 0); return 1 if bad else 0


def main():
    import json
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"; a = [v for v in sys.argv[2:] if not v.startswith("--")]
    g = lambda k, d: type(d)(KW.get(k, d))
    if cmd == "run":
        J, M = g("J", 90), g("M", 13); M2 = g("M2", M + 24); Lm = g("Lm", M2 + 14); N1 = g("N1", J + 12)
        o = run(a[0], J, M, M2, Lm, N1, g("s", 2.0), [float(v) for v in KW.get("J0", "90").split(",")], g("r", 0.04),
                [float(v) for v in KW["d2"].split(",")] if "d2" in KW else None, label=KW.get("label", ""))
        print(json.dumps(o, default=str))
        if "out" in KW: open(KW["out"], "w").write(json.dumps(o, default=str, indent=1))
        return 0
    if cmd == "table":
        rows = []
        for fn in a:
            for o in json.load(open(fn)):
                dfct = float(KW["defect%d" % int(o["J0"])]); n1, n3 = needed(o)
                rows.append(dict(label=o["label"], J0=o["J0"], M=o["M"], M2=o["M2"], a=o["a"], a_dag=o["a_dag"], bN=o["bN"], bQ=o["bQ"], b=o["b"], c=o["c"], dN=o["dN"], D2=o["d2"], dH=o["dH"], d=o["d"],
                                 bc=o["b"] * o["c"], rhs=(1 - o["a"]) * (1 - o["d"]), closes=int(o["ok"]), Zmax=o["Zmax"], lam_max=o["lam_max"], Zsum=o["Zsum"], lam_sum=o["lam_sum"],
                                 defect=dfct, need=n1, need_conv=n3, margin=n1 / dfct, margin_conv=n3 / dfct, closes_all=int(o["ok"] and n3 > dfct)))
        for r in rows: print(json.dumps(r))
        if "csv" in KW:
            import csv
            with open(KW["csv"], "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        return 0
    if cmd == "scan":
        import csv
        lo, hi, st = [int(v) for v in KW.get("M2", "85:260:6").split(":")]; rows = []; d2 = {float(x): float(y) for x, y in zip(KW["J0"].split(","), KW["d2"].split(","))}
        fl = fw.Fields(KW["state"], float(KW.get("r", 0.04)), 130, int(KW.get("Lop", 90)))
        for fn in a:
            for o in json.load(open(fn)):
                dfct = float(KW["defect%d" % int(o["J0"])]) if "defect%d" % int(o["J0"]) in KW else None
                rows += [dict(r=float(KW.get("r", 0.04)), run=os.path.basename(fn), **x) for x in scan_m2(o, fl, range(lo, hi, st), d2[o["J0"]], dfct)]
        for x in rows: print(json.dumps(x))
        if "csv" in KW:
            with open(KW["csv"], "a" if KW.get("append") else "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0])); (None if KW.get("append") else w.writeheader()); w.writerows(rows)
        return 0
    if cmd == "lowd":
        import csv
        pts = [tuple(float(x) for x in v.split(":")) for v in KW["dH"].split(",")]; rows = []
        for fn in a:
            for o in json.load(open(fn)):
                dfct = float(KW["defect%d" % int(o["J0"])])
                for D, dH in pts:
                    d = float(np.sqrt(o["dN"] ** 2 + o["d2"] ** 2 + dH ** 2)); lt = lam_test(o["a"], o["b"], o["c"], d); n1, n3 = needed(dict(o, Zmax=lt["Zmax"]))
                    rows.append(dict(J0=o["J0"], D=D, dH=dH, d=d, closes=int(lt["ok"]), Zmax=lt["Zmax"], need_conv=n3, defect=dfct, margin_conv=n3 / dfct))
        for x in rows: print(json.dumps(x))
        if "csv" in KW:
            with open(KW["csv"], "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        return 0
    if cmd == "highterms":
        o = json.load(open(a[0])); o = o[int(KW.get("i", 0))] if isinstance(o, list) else o
        bQ, gQ, dH = high_terms(KW["state"], o["J"], o["M"], int(KW.get("M2", o["M2"])), o["s"], o["J0"], float(KW.get("r", 0.04)), o["N1"], o["a_dag"], int(KW.get("Lop", 90)))
        print(json.dumps(dict(bQ=bQ, sigmaQ=gQ, dH=dH))); return 0
    if cmd == "centre":
        o = centre(a[0], r=float(KW.get("r", 0.04)), mutate=MUTATE); print(json.dumps(o)); return 0
    if cmd == "check": return check()
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
