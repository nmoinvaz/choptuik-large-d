#!/usr/bin/env python3
"""far_weighted_block.py: the block's constants of the weighted norm H at D 100 with bounds on every float64 step (#89, proof/A_far_weighted_block.md).

Constants of Lemma E (proof/A_far_weighted.md section 5) that need the block: a, a_dag, b_N, c, d_N, the rows outside the computed box, the far harmonics of
the block rows (bQ) and the defect Y0 of the centre. The float64 section matrices are those of far_weighted_whole.py (nk_point.Matrices on float fields); here the
fields come from far_weighted_cert.py (enclosed, with remainders in its norm Om), and every float step is bounded:
    exact products with X' (python-flint, exact doubles), norms of float matrices by a verified Gram test (Higham's backward error of Cholesky, section 3 of the note),
    the rounding, the iteration, the fields' remainders and the paths that leave the box by Young/Schur bounds with the l1 weighted norms of the fields (section 2).
No 80-bit type is used (ARM Macs run it).

Commands, from solver/inner_conv; C the centre npz, F the pickle of `far_weighted_cert.py fields`, RAW a task folder of the raw-data clone:
    far_weighted_block.py section C F --J=24 --M=9 --M2=21 --Lm=101 --N1=36 --J0=24 --out=RAW/sec.npz     the float section matrices (the columns of dPhi), saved
    far_weighted_block.py bounds C F --sec=RAW/sec.npz --J0=24 --out=RAW/blk.json                            every constant of the block, certified, beside the float64 value
    far_weighted_block.py table RAW/blk.json --csv=data/far_weighted_block.csv                               the table of the note
    far_weighted_block.py tail C F --J=.. --Lm=.. --N1=..                                                    the rows outside the box, from the strip and power norms
    far_weighted_block.py y0 C F                                                                             the centre's defect in H, in balls
    far_weighted_block.py timing --sizes=..                                                                  times and memory of the steps at three sizes
    far_weighted_block.py check [--mutate=gram|tail|round|field|box|a|weight|sqrt2|y0]                       controls, exit 1 when one fails"""
import hashlib
import json
import os
import pickle
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]          # nk_point and far_weighted_whole read their own options from argv at import

import far_weighted_cert as fc  # noqa: E402
import far_weighted_whole as fwh  # noqa: E402
from flint import acb, acb_mat, arb, arb_mat, ctx  # noqa: E402

sys.argv = _argv
U = 2.0 ** -53
MARG = 1 + 1e-9
SELF_HASH = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
BALLPREC = 160


def gam(k):
    """gamma_k = k u/(1 - k u) with u = 2^-53, padded"""
    return k * U / (1 - k * U) * 1.01


# ------------------------------------------------------------------------------------------------------------- the fields, as float arrays and remainders
class Fields:
    """the fields of the centre as float arrays [power, harmonic + L] with their remainders in the norm Om of far_weighted_cert (weights X^p e^{SG |mu|}).
    c, Y, Z, E, P come from the enclosure; W = cY, G = cZ, Y1 = (1 + e1 u E) Y, Z1 = e u (1 + e1 u E) Z and R1 = e1 u (P - 2E) are formed from them in the same
    fixed point arithmetic, so each carries its own remainder"""
    def __init__(s, res):
        fc.setup(res["N"], res["L"], res["X"], res["SG"]); s.N, s.L, s.X, s.SG = res["N"], res["L"], res["X"], res["SG"]
        r = arb(1) / 25; e = arb(1) / 98; e1 = e / (1 - e); s.r, s.e, s.e1, s.omega, s.J, s.M = r, e, e1, res["omega"], res["J"], res["M"]
        c, Y, Z, E, P = (res[k] for k in "cYZEP"); up = lambda f: fc.fx_up(f, r)
        W = fc.fx_mul(c, Y); G = fc.fx_mul(c, Z)
        Y1 = fc.fx_add(Y, fc.fx_scale(up(fc.fx_mul(E, Y)), e1)); Z1 = fc.fx_scale(up(fc.fx_add(Z, fc.fx_scale(up(fc.fx_mul(E, Z)), e1))), e)
        R1 = fc.fx_scale(up(fc.fx_add(P, E, 1, -2)), e1)
        s.fx = dict(c=c, W=W, G=G, Y1=Y1, Z1=Z1, R1=R1, Z=Z, Y=Y, E=E, P=P)
        s.arr = {k: fc.field_array(v) for k, v in s.fx.items()}; s.rem = {k: float(v.e) for k, v in s.fx.items()}


class FloatFields:
    """the object nk_point.Matrices reads: ff.f[k] on N1 + 2 powers, no error (the errors are bounded in `errors`)"""
    def __init__(s, fl, N1):
        s.f = {k: v[:N1 + 2] for k, v in fl.arr.items()}; s.err = {k: 0.0 for k in fl.arr}; s.w, s.e, s.rho = fl.omega, float(fl.e), float(fl.r)


class _Unpickler(pickle.Unpickler):
    """far_weighted_cert.py fields wrote the pickle from __main__"""
    def find_class(self, module, name):
        return super().find_class("far_weighted_cert" if module == "__main__" else module, name)


def load_fields(path):
    with open(path, "rb") as fh: return Fields(_Unpickler(fh).load())


def section(fl, J, M, M2, Lm, N1, tol=1e-15):
    """the float section of dPhi: nk_point.Matrices on the enclosed fields' arrays (as far_weighted_whole.Mats)"""
    return fwh.Mats(FloatFields(fl, N1), J, M2, Lm, N1, tol=tol)


def selftest_fields(fl, state, r=0.04):
    """the enclosed arrays against far_weighted.Fields of the same centre (float64): the largest difference of each field's array"""
    sys.argv = sys.argv[:1]
    import far_weighted as fw
    f64 = fw.Fields(state, r, 151, 100); b = f64.b; Lf = f64.L; out = {}
    ref = dict(c=f64.c, Y=f64.Y, Z=f64.Z, E=f64.E, P=f64.P)
    for k, F in ref.items():
        A = fl.arr[k][:F.shape[0], fl.L - Lf:fl.L + Lf + 1]; out[k] = float(np.abs(A - F[:A.shape[0]]).max())
    return out


# ------------------------------------------------------------------------------------------------------------- certified norms of float matrices
def real_embed(H):
    """the symmetric real matrix [[Re H, -Im H], [Im H, Re H]] of a Hermitian H: same eigenvalues, each twice"""
    return np.block([[H.real, -H.imag], [H.imag, H.real]])


def verified_pd(A, mutate=None):
    """True when the real symmetric float matrix A (exact numbers) is positive definite, proved: with c the bound below, the float Cholesky of fl(A - c I) runs to
    completion, so by Higham's backward error theorem (Accuracy and Stability of Numerical Algorithms, 2nd ed., Thm 10.3) R^T R = fl(A - c I) + dA, |dA| <= gamma_{n+1} |R^T||R|,
    hence |dA|_2 <= gamma_{n+1} |R|_F^2 <= gamma_{n+1} (tr + n |dA|_2); the rounding of A - c I is at most u |A|_F; A = R^T R - dA - (rounding) + c I is positive definite when c exceeds both"""
    n = A.shape[0]; tr = float(np.trace(A))
    if tr <= 0 or n * gam(n + 1) > 0.25: return False
    c = gam(n + 1) * tr / (1 - n * gam(n + 1)) * 1.01 + 2 * U * float(np.linalg.norm(A)) * 1.01 + 1e-300
    if mutate == "gram": c = 0.0
    B = A - c * np.eye(n)
    try: np.linalg.cholesky(B)
    except np.linalg.LinAlgError: return False
    return True


def op_upper(M, mutate=None, deltas=(1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0)):
    """an upper bound of |M|_2 of the float matrix M (its entries taken as exact), proved: H = M^H M or M M^H (the smaller one) in float with the rounding of the product
    bounded by gamma_{k+4} |M|_F^2, then the smallest t of a ladder for which t I - H is positive definite (verified_pd). Returns (bound, float value)"""
    M = np.asarray(M, complex); k = max(M.shape); H = (M.conj().T @ M) if M.shape[0] >= M.shape[1] else (M @ M.conj().T)
    fro2 = float((np.abs(M) ** 2).sum()); egram = 2 * gam(k + 4) * fro2 * (1 if mutate != "gram" else 0); lam = float(np.linalg.eigvalsh(H)[-1]); m = H.shape[0]
    Hs = real_embed((H + H.conj().T) / 2)
    for d in deltas:
        t = lam * (1 + d) if mutate != "gram" else lam * (1 - 1e-3)
        if verified_pd(t * np.eye(2 * m) - Hs, mutate): return float(np.sqrt(t * (1 + 1e-14) + egram) * MARG), float(np.sqrt(lam))        # 1e-14: the rounding of t I - Hs on its diagonal
    return float("inf"), float(np.sqrt(lam))


def schur_upper(Aabs):
    """sqrt(max column sum x max row sum) of a non-negative float matrix (sums with relative margin 1e-9): an upper bound of the 2-norm"""
    return float(np.sqrt(Aabs.sum(0).max() * Aabs.sum(1).max())) * MARG


def to_acb(A):
    A = np.asarray(A, complex); return acb_mat(A.shape[0], A.shape[1], [acb(float(z.real), float(z.imag)) for z in A.ravel()])


def exact_matmul(A, B):
    """A B for float matrices (exact numbers) as a ball matrix, 160 bits: the products of doubles and their sums are exact in the ball when exponents stay within range.
    Returns (midpoint as complex128, upper bound of every entry's radius)"""
    old = ctx.prec; ctx.prec = BALLPREC
    try:
        C = to_acb(A) * to_acb(B); e = C.entries(); n, m = C.nrows(), C.ncols()
        mid = np.array([complex(float(z.real.mid()), float(z.imag.mid())) for z in e]).reshape(n, m)
        rad = max(float(z.real.rad()) + float(z.imag.rad()) for z in e) if e else 0.0
        return mid, rad, C
    finally: ctx.prec = old


def abs_upper(C):
    """float matrix of upper bounds of |entries| of an acb_mat"""
    n, m = C.nrows(), C.ncols(); e = C.entries()
    return np.array([float(z.abs_upper()) for z in e]).reshape(n, m) * MARG


# ------------------------------------------------------------------------------------------------------------- Young bounds: the errors of the float section
KEYS = ("c", "W", "G", "Y1", "Z1", "R1", "Z", "Y", "E", "P")


class Young:
    """l1 norms of the fields with the weights of the kernel bounds of the note (section 2): n_k = sum |f(m)| (1 + |m|_1/J0)^s e^{sigma |mu|} x^p over the whole enclosed array,
    plus the remainder of the enclosure (kappa times its Om norm) and the rounding of the array into float64. Op1 is nk_point.Norms' Op with g1 = (1 + 1/J0)^s on the integral
    and u, x on the power: an upper bound of the l1 and the l-infinity norm of the weighted abs-path kernel of d Phi, hence of its 2-norm (Schur)"""
    def __init__(s, fl, J0, sw=2.0):
        s.fl, s.J0, s.s = fl, float(J0), sw; s.g1 = (1 + 1 / s.J0) ** sw; s.rf = float(fl.r); s.e0 = float(fl.e); s.w0 = float(fl.omega)
        p = np.arange(fl.arr["c"].shape[0])[:, None]; mu = np.abs(np.arange(-fl.L, fl.L + 1))[None, :]; s.p, s.mu = p, mu
        s.base = (1 + (p + mu) / s.J0) ** sw; s.cache = {}
        a = fc.alpha_sup(arb(1) / 98, s.w0, 0, True); s.Amax = float(a.upper()) * MARG
    def norms(s, sigma=0.0, x=1.0, with_err=True):
        key = (sigma, x, with_err)
        if key not in s.cache:
            wt = s.base * np.exp(sigma * s.mu) * x ** s.p; kap = fc.kappa(s.J0, s.s, s.fl.X / x, s.fl.SG, sigma) if with_err else 0.0; out = {}
            for k in KEYS:
                m = float((np.abs(s.fl.arr[k]) * wt).sum()) * MARG; out[k] = m + (kap * s.fl.rem[k] + 2 * U * m) * MARG * (1 if with_err else 0)
            s.cache[key] = out
        return s.cache[key]
    def op1(s, n, x=1.0):
        """Op, Op_z (the column of omega) of the weighted abs-path kernel from the norms n; None when the iteration of d does not contract"""
        r = s.rf; aI = s.g1 * x * r / 2; bB = 1 / (r * x); q = n["Z1"] * bB * n["W"] * aI + n["R1"]
        if not q < 1: return None
        d0 = (n["Y1"] + n["Z1"] * bB * n["c"]) / (1 - q); back = n["G"] * aI + n["c"] * n["W"] * s.g1 / 2
        return dict(op=s.Amax * (n["c"] ** 2 * bB + d0 * back) * MARG, opz=s.Amax * (n["c"] + n["Z1"] / (1 - q) * back) * MARG, q=q, back=back, n=n)
    def opz_col(s, o):
        """the l1 norm of the omega column of the abs chain: (Op_z |Z| + A |G|)/omega"""
        n = o["n"]; return (o["opz"] * n["Z"] + s.Amax * n["G"]) / s.w0 * MARG


def errors(fl, mt, J, M, M2, Lm, J0, sw=2.0, sigmas=(0.05, 0.1, 0.15, 0.19), mutate=None):
    """the operator norms in H of what separates the float section from the exact one (Delta = exact - float), each a rigorous bound given the note's section 2:
    round (rounding of the chain: gamma times the abs-path kernel), iter (the iteration of d stopped after m_it steps), field (the enclosure's remainder and the array's
    rounding, as the difference of Op1), leave_out / leave_blk / leave_bb (paths that pass beyond harmonic Lm: rows anywhere, block rows, block rows and block columns) and the
    same for the column of omega"""
    Y = Young(fl, J0, sw); n0 = Y.norms(0.0, 1.0, False); nE = Y.norms(0.0, 1.0, True); o0 = Y.op1(n0); oE = Y.op1(nE)
    g = mt.gamma() * (0.0 if mutate == "round" else 1.0)
    out = dict(Amax=Y.Amax, op1=o0["op"], op1_err=oE["op"], gamma=g, m_it=mt.m_it)
    out["round"] = g * o0["op"]; out["round_omega"] = g * Y.opz_col(o0)
    wmax = ((1 + (mt.N1 + Lm) / J0) ** sw)
    ncols = 2 * mt.nc; out["iter"] = float(mt.rem) * np.sqrt(ncols) * wmax * 1.5; out["iter_omega"] = out["iter"]
    out["field"] = (oE["op"] - o0["op"]) * (0.0 if mutate == "field" else 1.0); out["field_omega"] = Y.opz_col(oE) - Y.opz_col(o0)
    best = {}
    for sg in sigmas:
        nn = Y.norms(sg, 1.0, True); oo = Y.op1(nn)
        if oo is None: continue
        for name, k in (("leave_out", Lm + 1 - M2), ("leave_blk", 2 * Lm + 2 - M2 - M), ("leave_bb", 2 * Lm + 2 - 2 * M), ("leave_out_b", Lm + 1 - M)):
            v = oo["op"] * np.exp(-sg * k) * (0.0 if mutate == "box" else 1.0)
            if name not in best or v < best[name][0]: best[name] = (v, sg)
        for name, k in (("leave_omega", Lm + 1), ("leave_omega_b", 2 * Lm + 2 - M)):
            v = Y.opz_col(oo) * np.exp(-sg * k) * (0.0 if mutate == "box" else 1.0)
            if name not in best or v < best[name][0]: best[name] = (v, sg)
    for k, (v, sg) in best.items(): out[k] = v; out[k + "_sigma"] = sg
    return out


# ------------------------------------------------------------------------------------------------------------- the constants
def dense_sym(W, rows, idx, omega=False):
    """the dense weighted matrix whose columns are the signed columns (idx, +), (idx, -) (and omega) in the rows `rows`: the matrix of Whole.sym_op"""
    A = W.mt.V[np.ix_(rows, idx)] * W.wr[rows][:, None] / W.wc[idx][None, :]; perm = np.searchsorted(rows, W.flip[rows]); parts = [A, A.conj()[perm]]
    if omega: parts.append((W.mt.V[rows, -1] * W.wr[rows])[:, None])
    return np.concatenate(parts, axis=1)


def wround(F):
    """what the float weights add to the 2-norm of a weighted float matrix: each entry has a relative error of at most 6 u"""
    return 6 * U * float(np.linalg.norm(F))


def residual_upper(X, Mx, wB):
    """an upper bound of |W (I - X Mx) W^-1|_2 with the product exact (balls of 160 bits) and the Schur test on the moduli"""
    old = ctx.prec; ctx.prec = BALLPREC
    try:
        n = X.shape[0]; P = to_acb(X) * to_acb(Mx); E = acb_mat(n, n, [acb(1 if i == j else 0) for i in range(n) for j in range(n)]) - P
        A = abs_upper(E) * (wB[:, None] / wB[None, :]) * (1 + 1e-9)
    finally: ctx.prec = old
    return schur_upper(A)


def product_weighted(X, V, wB, wc):
    """W_B X V W_c^-1 with the product X V exact: returns (float matrix, rounding bound of the float matrix in 2-norm)"""
    mid, rad, _ = exact_matmul(X, V); G = mid * wB[:, None] / wc[None, :]
    return G, wround(G) + rad * np.sqrt(G.size) * float(wB.max() / wc.min())


def block_constants(mt, J, M, M2, Lm, J0, sw=2.0, fl=None, mutate=None):
    """a, a_dag, b_N, c, d_N of the section: float64 (far_weighted_whole.Whole) and certified for the float matrices (op_upper, exact products), and, when the enclosed
    fields fl are given, with the bounds of `errors` added: every `cert` is an upper bound of the exact operator's norm on the section (a_dag: of the float X')"""
    wf = fwh.wfun("H", sw, float(J0)); W = fwh.Whole(mt, J, M, wf); t0 = time.time(); dag_f, a_f = W.block(); n = W.n; X, wB = W.X, W.wB
    out = dict(J=J, M=M, M2=M2, Lm=Lm, J0=J0, n=n, nc=mt.nc, rows=len(mt.jr)); tm = {}
    out["float"] = dict(a=a_f, a_dag=dag_f, bN=W.b_N(), c=W.c_norm(), dN=W.d_norm()); tm["float"] = time.time() - t0
    gm = "gram" if mutate == "gram" else None
    t0 = time.time(); Xw = X * wB[:, None] / wB[None, :] if mutate != "weight" else X.copy(); ub, _ = op_upper(Xw, gm); a_dag = ub + wround(Xw); tm["a_dag"] = time.time() - t0
    t0 = time.time(); a_hat = residual_upper(X, W.Mx, wB) * (0.0 if mutate == "a" else 1.0); tm["a"] = time.time() - t0
    t0 = time.time(); idx = W.cx[W.cx < mt.nc - 1]; parts = []; extra = 0.0
    for sg in (1, -1):
        Vb = W.cols(idx, sg, W.rb); G, ex = product_weighted(X[:, :n], Vb, wB, W.wc[idx]); parts.append(G); extra += ex
    G = np.concatenate(parts, axis=1); ub, _ = op_upper(G, gm); bN_hat = ub + extra; tm["bN"] = time.time() - t0
    t0 = time.time(); Cm = dense_sym(W, W.rf, W.cb[W.cb < mt.nc - 1], True); ub, _ = op_upper(Cm, gm); c_hat = ub + wround(Cm); tm["c"] = time.time() - t0
    t0 = time.time(); Dm = dense_sym(W, W.rf, idx, False); ub, _ = op_upper(Dm, gm); d_hat = ub + wround(Dm); tm["dN"] = time.time() - t0
    out["hat"] = dict(a=a_hat, a_dag=a_dag, bN=bN_hat, c=c_hat, dN=d_hat); out["time"] = tm
    if fl is not None:
        E = errors(fl, mt, J, M, M2, Lm, J0, sw, mutate=mutate); out["err"] = E
        core = E["round"] + E["iter"] + E["field"]; om = lambda leave: float(np.hypot(E["round_omega"] + E["iter_omega"] + E["field_omega"] + E["leave_omega_b"], 0.0))
        e_bb = np.hypot(core + E["leave_bb"], E["round_omega"] + E["iter_omega"] + E["field_omega"] + E["leave_omega_b"])
        e_N = core + E["leave_blk"]; e_c = np.hypot(core + E["leave_out_b"], E["round_omega"] + E["iter_omega"] + E["field_omega"] + E["leave_omega"]); e_d = core + E["leave_out"]
        out["cert"] = dict(a=a_hat + a_dag * e_bb, a_dag=a_dag, bN=bN_hat + a_dag * e_N, c=c_hat + e_c, dN=d_hat + e_d)
        out["errs_used"] = dict(e_bb=float(e_bb), e_N=float(e_N), e_c=float(e_c), e_d=float(e_d))
    return out


# ------------------------------------------------------------------------------------------------------------- Lemma C at a strip and a radius, in balls
def ms_xs(res, name, sigma, x, J0, sw, j, Ng=4096):
    """M_s(f; j) of the field `name` ('Y', 'c', 'Z', 'E', 'P' or 'PE') at the strip sigma and the radius x r, from the enclosure `res` as far_weighted_cert.ms_values does
    (grid maximum of the torus + its Lipschitz term + eps_s + kappa times the remainder + the array's rounding), with the coefficients times x^p"""
    fx = fc.fx_add(res["P"], res["E"], 1, -2) if name == "PE" else res[name]; F = fc.field_array(fx); F = F * (x ** np.arange(F.shape[0]))[:, None]
    ng = Ng
    while True:
        T, best, lip, S0 = fc.sup_torus_bound(F, sigma, ng)
        if lip < 0.01 * best or ng >= 8192: break
        ng *= 2
    J1 = J0 + j; kap = fc.kappa(J1, sw, res["X"] / x, res["SG"], sigma)
    return T + fc.eps_sum(F, sigma, J1, sw) + kap * float(fx.e) + 3e-16 * S0 * (1 + (res["N"] + res["L"]) / J1) ** sw


def near_op(res, J0, sigma=0.0, x=1.0, sw=2, jh=0, Ng=4096, mutate=None):
    """Lemma C's Op for inputs at every power (jh 0: the near bound) on the strip sigma and the radius x r; an arb upper bound, or None when the denominator is not positive"""
    ctx.prec = 200; J = res["J"]; r = arb(1) / 25 * arb(x); e = arb(1) / 98; e1 = arb(1) / 97; j = max(jh - 1, 0)
    m = {k: ms_xs(res, k, sigma, x, J0, sw, j, Ng) for k in ("Y", "c", "Z", "E", "PE")}
    if mutate == "strip": m = {k: ms_xs(res, k, 0.0, x, J0, sw, j, Ng) for k in m}
    o = fc.lemma_C(m, r, e, e1, res["omega"], J, J0, sw, jh)
    return None if o["Op"] is None else o["Op"].upper()


def d1_cut(res, a_dag, J0, M, M2, sigmas=(0.05, 0.1, 0.15, 0.19), sw=2, mutate=None):
    """bQ: the block rows of the columns at harmonics above M2 (Lemma D1): a_dag sqrt(2) Op_sigma e^{-sigma (M2 + 1 - M)}, the least over the strips of `sigmas`"""
    best = (float("inf"), None, None)
    for sg in sigmas:
        op = near_op(res, J0, sg, 1.0, sw, 0, mutate=mutate)
        if op is None: continue
        v = a_dag * (np.sqrt(2) if mutate != "sqrt2" else 1.0) * float(op) * np.exp(-sg * (M2 + 1 - M)) * MARG
        if v < best[0]: best = (float(v), sg, float(op))
    return best


def tail_rows(res, res_x, J, M, M2, Lm, N1, J0, sigmas=(0.05, 0.1, 0.15, 0.19), sw=2, mutate=None):
    """the rows outside the box, for the block columns (c) and the computed columns outside the block (d): harmonics |mu| > Lm by the strip (sqrt 2 Op_sigma e^{-sigma (Lm + 1 - nu)}),
    powers p > N1 by the radius x (x^{-(N1 - J)} Op_x, from the enclosure res_x made with a larger X; None when absent). Returns the bounds with the strip and x chosen"""
    out = {}
    for name, nu in (("c", M), ("d", M2)):
        best = (float("inf"), None, None)
        for sg in sigmas:
            op = near_op(res, J0, sg, 1.0, sw, 0)
            if op is None: continue
            v = np.sqrt(2) * float(op) * np.exp(-sg * (Lm + 1 - nu)) * MARG
            if v < best[0]: best = (float(v), sg, float(op))
        out[name + "_harm"] = best
    if res_x is not None:
        for name in ("c", "d"):
            best = (float("inf"), None, None)
            for x in [v for v in (1.02, 1.05, 1.1, 1.15, 1.19) if v < res_x["X"]]:
                op = near_op(res_x, J0, 0.0, x, sw, 0)
                if op is None: continue
                v = x ** -(N1 - J) * float(op) * MARG
                if v < best[0]: best = (float(v), x, float(op))
            out[name + "_pow"] = best
    return out


def y0_cert(res, J0s, sw=2):
    """the defect of the centre in H, in balls: F = A_e(c Z) - Y on the enclosure's box with the exact fixed point arrays (200 bits), the remainder of c Z times A's bound
    and kappa; Y itself is an exact array. Returns {J0: (upper bound, array part, remainder part)}"""
    ctx.prec = 200; fc.setup(res["N"], res["L"], res["X"], res["SG"]); N, L = res["N"], res["L"]; e = arb(1) / 98; w = arb(res["omega"])
    G = fc.fx_mul(res["c"], res["Z"]); Y = res["Y"]; sc = arb(2) ** -fc.PB; Amax = float(fc.alpha_sup(e, res["omega"], 0, True).upper()) * MARG
    d = np.zeros((N + 1, 2 * L + 1)); 
    for p in range(N + 1):
        for i in range(2 * L + 1):
            g = acb(arb(int(G.re[p, i])) * sc, arb(int(G.im[p, i])) * sc); y = acb(arb(int(Y.re[p, i])) * sc, arb(int(Y.im[p, i])) * sc)
            if g == 0 and y == 0: continue
            mu = i - L; A = (1 + e * (2 * p + 1)) / acb(2 * p + 1, mu * w); d[p, i] = float(abs(A * g - y).upper()) * MARG
    out = {}
    for J0 in J0s:
        p = np.arange(N + 1)[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]; wt = (1 + (p + mu) / J0) ** sw
        arr = float(np.sqrt(((d * wt) ** 2).sum())) * MARG; rem = Amax * fc.kappa(J0, sw, res["X"], res["SG"], 0.0) * float(G.e) * MARG
        out[J0] = (arr + rem * (0.0 if MUTATE == "y0" else 1.0), arr, rem)
    return out


# ------------------------------------------------------------------------------------------------------------- commands
def float_d1(state, J, M, M2, J0, a_dag, sigmas, sw=2.0, r=0.04, Lop=90, N1=40, grid=True):
    """far_weighted_whole.high_terms restricted to the strips `sigmas` (float64, fields cut at Lop harmonics): the value bQ of the same formula as d1_cut; grid: the 4096 grid of the
    certified code in place of far_weighted.sup_torus's 512, whose Lipschitz margin is 5 to 8 % of Op"""
    fl = fwh.fw.Fields(state, r, max(N1 + 8, 130), Lop); best = (float("inf"), None); orig = fwh.fw.sup_torus
    fwh.fw.sup_torus = lambda F, Ng=512: orig(F, 4096 if grid else Ng)
    try:
        for sg in sigmas:
            op = fwh.fw.bound_high(fl, J, sw, float(J0), sigma=sg, kind="H", jh=0)["Op"]; v = a_dag * np.sqrt(2) * op * np.exp(-sg * (M2 + 1 - M))
            if v < best[0]: best = (float(v), sg)
    finally: fwh.fw.sup_torus = orig
    return best


def rss_mb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def cmd_bounds(center, fields, o):
    J, M, M2, Lm, N1, J0 = (int(o[k]) for k in ("J", "M", "M2", "Lm", "N1", "J0")); sw = float(o.get("s", 2.0)); t0 = time.time()
    fl = load_fields(fields); res = _Unpickler(open(fields, "rb")).load(); resx = _Unpickler(open(o["fields_x"], "rb")).load() if o.get("fields_x") else None
    mt = section(fl, J, M, M2, Lm, N1, tol=float(o.get("tol", 1e-15))); t_sec = time.time() - t0
    out = block_constants(mt, J, M, M2, Lm, J0, sw, fl); out["time"]["section"] = t_sec
    t1 = time.time(); sig = tuple(float(v) for v in o.get("sigmas", "0.05,0.1,0.15,0.19").split(","))
    bq = d1_cut(res, out["hat"]["a_dag"], J0, M, M2, sig, int(sw)); out["bQ_cert"] = bq; out["bQ_float"] = float_d1(center, J, M, M2, J0, out["float"]["a_dag"], sig, sw, N1=N1)
    out["tail"] = tail_rows(res, resx, J, M, M2, Lm, N1, J0, sig, int(sw)); out["y0"] = {str(k): v for k, v in y0_cert(res, [J0], int(sw)).items()}
    out["y0_float"] = fwh.centre(center, J0s=(float(J0),))[f"H{float(J0):g}"]; out["time"]["rest"] = time.time() - t1; out["time"]["total"] = time.time() - t0; out["rss_mb"] = rss_mb()
    out["meta"] = dict(code=SELF_HASH, center=hashlib.sha256(open(center, "rb").read()).hexdigest(), fields=hashlib.sha256(open(fields, "rb").read()).hexdigest(), s=sw,
                       fields_remainder=fl.rem, python_flint="0.9.0")
    if "out" in o: json.dump(out, open(o["out"], "w"), indent=1, default=float)
    print_table(out); return 0


def print_table(o):
    f, h, c = o["float"], o["hat"], o.get("cert", {})
    print(f"J {o['J']} M {o['M']} M2 {o['M2']} Lm {o['Lm']} J0 {o['J0']} n {o['n']}")
    print(f"{'':8s}{'float64':>14s}{'matrix cert':>14s}{'certified':>14s}{'ratio':>10s}")
    for k in ("a", "a_dag", "bN", "c", "dN"): print(f"{k:8s}{f[k]:14.6e}{h[k]:14.6e}{c.get(k, float('nan')):14.6e}{c.get(k, float('nan')) / f[k]:10.4f}")
    print("bQ cert", o["bQ_cert"], "float (same strips)", o["bQ_float"]); print("tail", o["tail"]); print("y0 cert", o["y0"], "float", o["y0_float"]); print("time", o["time"], "rss MB", o["rss_mb"])


def main():
    cmd = POS[0] if POS else "check"
    if cmd == "bounds": return cmd_bounds(POS[1], POS[2], KW)
    if cmd == "table":
        import csv
        rows = []
        for fn in POS[1:]:
            o = json.load(open(fn)); print_table(o); c = o["cert"]; lab = os.path.basename(fn).replace(".json", "")
            for k in ("a", "a_dag", "bN", "c", "dN"): rows.append(dict(case=lab, J0=o["J0"], quantity=k, float64=o["float"][k], matrix_cert=o["hat"][k], certified=c[k], ratio=c[k] / o["float"][k]))
            rows.append(dict(case=lab, J0=o["J0"], quantity="bQ", float64=o["bQ_float"][0], matrix_cert="", certified=o["bQ_cert"][0], ratio=o["bQ_cert"][0] / o["bQ_float"][0]))
            rows.append(dict(case=lab, J0=o["J0"], quantity="Y0", float64=o["y0_float"], matrix_cert="", certified=o["y0"][str(o["J0"])][0], ratio=o["y0"][str(o["J0"])][0] / o["y0_float"]))
            for k, v in o["tail"].items(): rows.append(dict(case=lab, J0=o["J0"], quantity="tail_" + k, float64="", matrix_cert="", certified=v[0], ratio=""))
        if "csv" in KW:
            with open(KW["csv"], "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        return 0
    if cmd == "check": return check()
    print(__doc__); return 2


def weighted_diff(mtA, mtB, rows, J0, sw=2.0):
    """the 2-norm of W_r (V_A - V_B) W_c^-1 on the rows `rows` (indices into both) and all the computed columns of the positive harmonics (and omega)"""
    wf = fwh.wfun("H", sw, float(J0)); wr = wf(mtA.jr[rows], mtA.mr[rows]); cq, cn = mtA.cols; wc = np.append(wf(cq, cn), 1.0)
    D = (mtA.V[rows] - mtB.V[rows]) * wr[:, None] / wc[None, :]; return float(np.linalg.norm(D, 2))


def check():
    """the controls: each prints ok or FAIL, exit 1 on any FAIL; every --mutate=NAME makes the check of that name fail. Needs --center=C.npz and --fields=F.pkl (the enclosure of
    the same centre); about 2 minutes"""
    bad = []; mut = MUTATE
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    # 1 planted norm: P = H diag(s) H^T with the +-1 Sylvester matrix of order 128 has 2-norm 128 max(s)
    H = np.array([[1.0]])
    for _ in range(7): H = np.block([[H, H], [H, -H]])
    P = H @ np.diag(np.array([2.0 ** -i for i in range(128)])) @ H.T; ub, fv = op_upper(P, "gram" if mut == "gram" else None)
    ok("gram: op_upper of a planted matrix is above 128 and within 1e-6", 128 <= ub <= 128 * (1 + 1e-6), (ub, fv))
    # 2 exact products
    rng = np.random.default_rng(5); A = rng.standard_normal((30, 40)) + 1j * rng.standard_normal((30, 40)); B = rng.standard_normal((40, 20)) + 1j * rng.standard_normal((40, 20))
    mid, rad, _ = exact_matmul(A, B); ok("exact_matmul equals numpy to 1e-13, radius 0", np.abs(mid - A @ B).max() < 1e-13 and rad == 0.0, (np.abs(mid - A @ B).max(), rad))
    # 3 the residual of a planted pair: M = [[2, 1], [1, 1]], X' = M^-1 + 1e-3 ones
    Mp = np.array([[2.0, 1.0], [1.0, 1.0]]); Xp = np.array([[1.0, -1.0], [-1.0, 2.0]]) + 1e-3; w2 = np.ones(2)
    true = float(np.linalg.norm(np.eye(2) - Xp @ Mp, 2)); got = residual_upper(Xp, Mp, w2) * (0.0 if mut == "a" else 1.0)
    ok("a: residual_upper of a planted pair is above the 2-norm and within 2x", true * (1 - 1e-9) <= got <= 2 * true, (got, true))
    center, fields = KW["center"], KW["fields"]; fl = load_fields(fields); res = _Unpickler(open(fields, "rb")).load()
    d = selftest_fields(fl, center); ok("the enclosed arrays equal the float64 fields of far_weighted.Fields", max(d.values()) < 1e-11, d)
    J, M, M2, Lm, N1, J0 = 8, 5, 11, 131, 20, 45; sw = 2.0
    mt = section(fl, J, M, M2, Lm, N1); o = block_constants(mt, J, M, M2, Lm, J0, sw, fl, mut if mut in ("gram", "a", "field", "box", "round", "weight") else None)
    f, c = o["float"], o["cert"]
    for k in ("a_dag", "bN", "c", "dN"):
        fv = f[k]
        ok(f"{k}: certified is above float64 and within 5 % (matrix part {o['hat'][k]:.6e})", fv * (1 - 1e-9) <= c[k] <= fv * 1.05, (c[k], f[k], c[k] / f[k]))
    ok("a: certified a is below 1e-3 (it is the residual of the float inverse, not compared to the float value)", c["a"] < 1e-3, (c["a"], f["a"]))
    # 4 the fields' enclosure: a random perturbation of every array in the l1_w norm moves the section by at most Op1(n + delta) - Op1(n)
    Y = Young(fl, J0, sw); n0 = Y.norms(0.0, 1.0, False); rng = np.random.default_rng(7); ff = FloatFields(fl, N1); dl = {}; pert = {}
    wt = Y.base
    for k in KEYS:
        z = rng.standard_normal(fl.arr[k].shape) + 1j * rng.standard_normal(fl.arr[k].shape); z = z * np.exp(-0.3 * np.abs(Y.mu)) * (np.abs(fl.arr[k]) > 0)
        z *= 1e-7 / float((np.abs(z) * wt).sum()) * n0[k] ; dl[k] = float((np.abs(z) * wt).sum()); pert[k] = z
    ffp = FloatFields(fl, N1); ffp.f = {k: (fl.arr[k] + pert[k])[:N1 + 2] for k in KEYS}; mtp = fwh.Mats(ffp, J, M2, Lm, N1, tol=1e-15)
    allr = np.arange(len(mt.jr)); obs = weighted_diff(mtp, mt, allr, J0, sw); nn = {k: n0[k] + dl[k] for k in KEYS}; bound = (Y.op1(nn)["op"] - Y.op1(n0)["op"]) * (0.0 if mut == "field" else 1.0) + 1e-18
    ok("field: observed change of the section from perturbed fields is below the Op1 difference", obs <= bound, (obs, bound))
    # 4b the rounding of the chain: the same float32-rounded fields in a complex64 chain and a complex128 chain; the difference is rounding only, bounded by gamma with u = 2^-24
    f32 = FloatFields(fl, N1); f32.f = {k: v.astype(np.complex64) for k, v in f32.f.items()}; f64 = FloatFields(fl, N1); f64.f = {k: v.astype(complex) for k, v in f32.f.items()}
    m64 = fwh.Mats(f64, J, M2, Lm, N1, tol=1e-15); old = fwh.nk.Matrices.dt; fwh.nk.Matrices.dt = np.complex64
    try: m32 = fwh.Mats(f32, J, M2, Lm, N1, tol=1e-15)
    finally: fwh.nk.Matrices.dt = old
    obs = weighted_diff(m32, m64, allr, J0, sw); Er = errors(fl, m64, J, M, M2, Lm, J0, sw, mutate="round" if mut == "round" else None); bound = Er["round"] * 2.0 ** 29 + 1e-18
    ok(f"round: observed difference of a complex64 and a complex128 chain ({m32.V.dtype}) is below gamma Amax Op1 at u 2^-24", m32.V.dtype == np.complex64 and obs <= bound, (obs, bound))
    # 5 the iteration of d stopped early
    mtB = fwh.Mats(FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-1); obs = weighted_diff(mtB, mt, allr, J0, sw); wmax = (1 + (N1 + Lm) / J0) ** sw
    bound = (mtB.rem + mt.rem) * np.sqrt(2 * mtB.nc) * wmax * 1.5 * (0.0 if mut == "iter" else 1.0) + 1e-18
    ok(f"iter: observed change from stopping the iteration after {mtB.m_it} steps (not {mt.m_it}) is below E_iter", obs <= bound, (obs, bound, mtB.rem))
    # 6 the box: a section with fewer harmonics against the larger one on the common rows
    Ls = 31; mts = section(fl, J, M, M2, Ls, N1); common = np.nonzero(np.abs(mt.mr) <= Ls)[0]; rowsB = np.nonzero(np.abs(mts.mr) <= Ls)[0]
    wf = fwh.wfun("H", sw, float(J0)); D = (mt.V[common] - mts.V[rowsB]) * wf(mt.jr[common], mt.mr[common])[:, None] / np.append(wf(*mt.cols), 1.0)[None, :]; obs = float(np.linalg.norm(D, 2))
    Es = errors(fl, mts, J, M, M2, Ls, J0, sw, mutate="box" if mut == "box" else None); bound = Es["leave_out"] + Es["leave_omega"] + 1e-18
    ok(f"box: observed change from the harmonic box 131 to {Ls} is below leave_out", obs <= bound and (mut == "box" or obs > 1e-12), (obs, bound))
    # 7 the strip tail rows: the rows beyond harmonic Ls of the large section, for the block columns
    out_rows = np.nonzero(np.abs(mt.mr) > Ls)[0]; cb = np.nonzero((mt.cols[0] <= J) & (mt.cols[1] <= M))[0]; wr = wf(mt.jr[out_rows], mt.mr[out_rows]); wc = wf(mt.cols[0][cb], mt.cols[1][cb])
    obs = float(np.linalg.norm(mt.V[np.ix_(out_rows, cb)] * wr[:, None] / wc[None, :], 2)) * (1 if mut != "tail" else 1.0)
    tl = tail_rows(res, None, J, M, M2, Ls, N1, J0, mutate=None); bound = tl["c_harm"][0] * (1e-8 if mut == "tail" else 1.0)
    ok(f"tail: the rows beyond harmonic {Ls} of the block columns are below the strip bound", obs <= bound, (obs, bound))
    # 8 D1 (bQ) in balls against the float64 formula on the same grid and strips
    sig = (0.05, 0.1, 0.15, 0.19); bq = d1_cut(res, o["hat"]["a_dag"], J0, M, M2, sig, 2, mutate=mut if mut in ("sqrt2", "strip") else None); bf = float_d1(center, J, M, M2, J0, o["float"]["a_dag"], sig, sw, N1=N1)
    ok("bQ: certified D1 is not below the float64 value on the same grid (and within 5 %)", bq[0] >= bf[0] * (1 - 1e-4) and bq[0] <= 1.05 * bf[0], (bq[0], bf))
    # 9 Y0
    y = y0_cert(res, [J0])[J0]; yf = fwh.centre(center, J0s=(float(J0),))[f"H{float(J0):g}"]
    ok("y0: certified defect of the centre is above the float64 one", y[0] >= yf * (1 - 1e-9), (y, yf))
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
