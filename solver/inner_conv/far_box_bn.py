#!/usr/bin/env python3
"""far_box_bn.py: b_N by a float64 product with a proved bound of its rounding, in place of the exact product X' V_N (#89, proof/A_far_box.md section 1).

    far_box_bn.py estimate --center=C --fields=F --J= --M= --M2= --Lm= --N1= --J0= [--out=OUT.json]    what the bound adds to b_N on one case: actual error, bound, norms
    far_box_bn.py table EST1.json EST2.json ... --csv=data/far_box_bn_estimate.csv                  the estimates of the cases and the extrapolation to D 100 (n 3094, a_dag 8.9002e7)
    far_box_bn.py check --center=C --fields=F [--mutate=nobound|modulus|single|noradius]                     controls, exit 1 when one fails

The complex product G = X V (X: m x k, V: k x q) is formed from four real products, Gr = fl(fl(Xr Vr) - fl(Xi Vi)), Gi = fl(fl(Xr Vi) + fl(Xi Vr)), each a conventional real matrix product
(any order of summation, fused multiply-add allowed: Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., section 3.1 and Lemma 3.1, |fl(A B) - A B| <= gamma_k |A||B|, gamma_n =
n u/(1 - n u)). Then the real part has |fl(Gr) - Gr| <= gamma_{k+1} Sr, Sr = |Xr||Vr| + |Xi||Vi| (the one subtraction adds u), the imaginary part the same with Si = |Xr||Vi| + |Xi||Vr|, and
Sr, Si <= |X||V| entrywise (|xr vr| + |xi vi| <= |x||v| by Cauchy-Schwarz), so |fl(G) - G| <= sqrt(2) gamma_{k+1} |X||V| entrywise. No library complex routine (zgemm) is used.
The matrix S = |X||V| in the bound is a float product of nonnegative matrices: |x| comes from hypot (relative error taken as 4u), and fl(|X||V|) >= (1 - gamma_k)(1 - 4u)^2 |X||V|, so the bound
multiplies the float S by ROUND = (1 + 4u)^2/(1 - gamma_k) (u of the double-precision arithmetic of the bound). An underflow in the product adds at most 2^-1074 per operation (denormal spacing, u 2^-53)
or 2^-149 (float32), so 4(k + 1) of them are added to every entry; the program stops if an entry of |X|, |V| or S is not finite or if max|X| max|V| k exceeds 2^1000 (no overflow in any partial sum,
all of which are at most k max|X| max|V|). If X and V are balls of radii rX, rV around the float matrices used, the bound of the product of the balls' members is the rounding bound of the product of the
midpoints plus rX (|V| + rV) + |X| rV, which `product_bound` takes with `rX=`, `rV=`; here X and V are exact doubles, so both are 0.
The weighted 2-norm of the error is at most the Schur norm (or Frobenius norm) of the weighted bound matrix. Python-flint 0.9.0 (exact product in balls for the control), numpy.
The BLAS and its version are recorded by `check` (numpy's configuration).
No 80-bit type is used (ARM Macs run it)."""
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
sys.argv = _argv

MARG = fb.MARG
MUTS = ("nobound", "modulus", "single", "noradius", "nohypot", "nomargin")


def gam_u(k, u):
    return k * u / (1 - k * u) * 1.01


def product_bound(X, V, u=fb.U, mutate=None, rX=None, rV=None, mm=np.matmul):
    """the entrywise bound of fl(X V) formed from four real products at unit rounding u, in the unweighted entries (see the docstring); rX, rV: radii of X, V as balls (arrays of their shape) or None;
    mm: the matrix product used for the bound's own sums (a worst-case rounding one in the checks)"""
    k = X.shape[1]; uu = fb.U; eta = 2.0 ** -1074 if u < 2.0 ** -30 else 2.0 ** -149
    A = np.hypot(X.real, X.imag); B = np.hypot(V.real, V.imag)
    if mutate == "modulus": A = np.abs(X @ V); B = None
    if B is not None and not (np.isfinite(A).all() and np.isfinite(B).all() and A.max() * B.max() * k < 2.0 ** 1000): raise OverflowError("|X| or |V| not finite, or max|X| max|V| k >= 2^1000")
    P = A if B is None else mm(A, B)
    if not np.isfinite(P).all(): raise OverflowError("|X||V| not finite")
    P = P * ((1 + 4 * uu) ** 2 / (1 - gam_u(k, uu)))
    c = np.sqrt(2.0) * gam_u(k + 1, u)
    if mutate == "nobound": c = 0.0
    if mutate == "single": c = np.sqrt(2.0) * gam_u(2, u)
    if B is not None and mutate != "nohypot": P = P + 0.505 * eta * (A.sum(1)[:, None] + B.sum(0)[None, :])
    out = c * P * 1.01 + 4 * (k + 1) * eta
    if rX is not None or rV is not None:
        rX = np.zeros(X.shape) if rX is None else rX; rV = np.zeros(V.shape) if rV is None else rV
        if mutate != "noradius": out = out + (mm(rX, B + rV) + mm(A, rV)) * (1.0 if mutate == "nomargin" else 1 + gam_u(k + 2, uu))
    return out


def norm_upper(Bw):
    """an upper bound of the 2-norm of a nonnegative matrix: min of Schur and Frobenius, with the margin of the float sums"""
    return min(fb.schur_upper(Bw), float(np.linalg.norm(Bw)) * MARG)


def product_float(X, V, wB, wc, u=fb.U, dt=complex, mutate=None, rX=None, rV=None):
    """W_B X V W_c^-1 with the product X V from four real products in the real type of dt (rounding unit u): returns (float matrix, bound of the weighted error in 2-norm, entrywise weighted bound).
    The exact entries of X and V are the float numbers given, the weights are applied in float (fb.wround for them)"""
    rt = np.zeros(1, dt).real.dtype.type; Xr, Xi, Vr, Vi = (a.astype(rt) for a in (X.real, X.imag, V.real, V.imag))
    G = ((Xr @ Vr - Xi @ Vi) + 1j * (Xr @ Vi + Xi @ Vr)).astype(complex)
    Bw = product_bound(X, V, u, mutate, rX, rV) * wB[:, None] / wc[None, :]; Gw = G * wB[:, None] / wc[None, :]
    return Gw, norm_upper(Bw) + fb.wround(Gw), Bw


def b_parts(W, mt):
    """the blocks of b_N's matrix as in far_weighted_block.block_constants: [(X[:, :n], Vb_sign, wc)] for both signs"""
    n = W.n; idx = W.cx[W.cx < mt.nc - 1]; return [(W.X[:, :n], W.cols(idx, sg, W.rb), W.wc[idx]) for sg in (1, -1)], idx


def estimate(center, fields, J, M, M2, Lm, N1, J0, sw=2.0):
    t0 = time.time(); fl = fb.load_fields(fields); mt = fb.section(fl, J, M, M2, Lm, N1); t_sec = time.time() - t0
    wf = fb.fwh.wfun("H", sw, float(J0)); W = fb.fwh.Whole(mt, J, M, wf); dag, a = W.block(); n = W.n; wB = W.wB
    parts, idx = b_parts(W, mt); out = dict(J=J, M=M, M2=M2, Lm=Lm, N1=N1, J0=J0, n=n, ncols=2 * len(idx), a_dag=dag, t_section=t_sec)
    exact, flt, bnd = [], [], []; act = 0.0; t1 = time.time(); ex_t = 0.0; fl_t = 0.0
    for X, Vb, wc in parts:
        t2 = time.time(); mid, rad, _ = fb.exact_matmul(X, Vb); ex_t += time.time() - t2
        Gx = mid * wB[:, None] / wc[None, :]; exact.append(Gx)
        t2 = time.time(); Gf, bd, Bw = product_float(X, Vb, wB, wc, mutate=MUTATE if MUTATE in MUTS else None); fl_t += time.time() - t2; flt.append(Gf); bnd.append(Bw)
        act = max(act, float(np.linalg.norm(Gf - Gx, 2)))
    Ge = np.concatenate(exact, axis=1); Gf = np.concatenate(flt, axis=1); Bw = np.concatenate(bnd, axis=1)
    bN_exact, _ = fb.op_upper(Ge); bN_float, _ = fb.op_upper(Gf)
    out.update(bN_exact=bN_exact, bN_float_product=bN_float, err_actual=float(np.linalg.norm(Gf - Ge, 2)), bound_schur=fb.schur_upper(Bw), bound_frob=float(np.linalg.norm(Bw)) * MARG,
               bound_used=norm_upper(Bw) + fb.wround(Gf), t_exact=ex_t, t_float=fl_t, abs_prod_norm=fb.schur_upper(Bw) / (np.sqrt(2.0) * gam_u(n + 1, fb.U)), added=norm_upper(Bw) + fb.wround(Gf), added_over_bN=(norm_upper(Bw) + fb.wround(Gf)) / bN_exact)
    print(json.dumps(out), flush=True)
    if "out" in KW: json.dump(out, open(KW["out"], "w"), indent=1, default=float)
    return out


def down_matmul(A, B):
    """a matrix product with sequential sums and every operation rounded toward zero (the worst case for sums of nonnegative terms): the checks' stand-in for a BLAS"""
    A = np.asarray(A, float); B = np.asarray(B, float); out = np.zeros((A.shape[0], B.shape[1]))
    for i in range(A.shape[0]):
        for j in range(B.shape[1]):
            s = 0.0
            for a, b in zip(A[i], B[:, j]):
                p = a * b
                if Fraction(p) > Fraction(a) * Fraction(b): p = math.nextafter(p, 0.0)
                t = s + p
                if Fraction(t) > Fraction(s) + Fraction(p): t = math.nextafter(t, 0.0)
                s = t
            out[i, j] = s
    return out


def exact_moduli(Z):
    """|Z| entrywise as arb balls at 300 bits, as a list of lists"""
    from flint import arb, ctx
    ctx.prec = 300
    return [[(arb(float(z.real)) ** 2 + arb(float(z.imag)) ** 2).sqrt() for z in row] for row in Z]


def check_hypot(ok):
    """subnormal entries: hypot rounds |x| to a multiple of 2^-1074 (1 + i -> 1), so |X||V| in floats is 29% low; the bound must still be above sqrt(2) gamma_{k+1} |X||V| of the exact moduli"""
    from flint import arb
    eta = 2.0 ** -1074; k = 40; X = np.full((3, k), eta * (1 + 1j)); rng = np.random.default_rng(5); V = rng.uniform(0.5, 1.0, (k, 3)) * 1e300 + 0j
    Ax, Bx = exact_moduli(X), exact_moduli(V); bd = product_bound(X, V, mutate=MUTATE if MUTATE in MUTS else None)
    worst = np.inf
    for i in range(3):
        for j in range(3):
            P = sum((Ax[i][l] * Bx[l][j] for l in range(k)), arb(0)); need = float((P * float(np.sqrt(2.0) * k * fb.U)).upper()); worst = min(worst, bd[i, j] / need)
    ok("subnormal X against huge V: the bound is above sqrt(2) k u |X||V| of the exact moduli (smallest ratio)", worst >= 1.0, worst)


def check_margin(ok):
    """balls much larger than their centres, every sum of the bound rounded toward zero: the bound must be above the exact radius term plus the product's rounding"""
    from flint import arb
    rng = np.random.default_rng(6); m, k, q = 3, 120, 3; X = (rng.standard_normal((m, k)) + 1j * rng.standard_normal((m, k))); V = (rng.standard_normal((k, q)) + 1j * rng.standard_normal((k, q))); rX = 100 * np.hypot(X.real, X.imag); rV = np.hypot(V.real, V.imag)
    Ax, Bx = exact_moduli(X), exact_moduli(V); bd = product_bound(X, V, rX=rX, rV=rV, mm=down_matmul, mutate=MUTATE if MUTATE in MUTS else None); worst = np.inf; uu = fb.U
    for i in range(m):
        for j in range(q):
            E = sum((arb(float(rX[i, l])) * (Bx[l][j] + arb(float(rV[l, j]))) + Ax[i][l] * arb(float(rV[l, j])) for l in range(k)), arb(0)); P = sum((Ax[i][l] * Bx[l][j] for l in range(k)), arb(0))
            need = float((E + P * float(np.sqrt(2.0) * (k + 1) * uu)).upper()); worst = min(worst, bd[i, j] / need)
    ok("balls 100x their centres, sums rounded down: the bound is above the exact radius term plus the product's rounding (smallest ratio)", worst >= 1.0, worst)


def check():
    bad = []; mut = MUTATE
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    try: bl = np.show_config(mode="dicts")["Build Dependencies"]["blas"]; cfg = (bl.get("name"), bl.get("version"))
    except Exception: cfg = "unknown"
    print("numpy", np.__version__, "BLAS", cfg, flush=True)
    rng = np.random.default_rng(11); m, k, q = 40, 300, 50
    X = (rng.standard_normal((m, k)) + 1j * rng.standard_normal((m, k))) * 10.0 ** rng.uniform(-3, 6, (m, k)); V = (rng.standard_normal((k, q)) + 1j * rng.standard_normal((k, q))) * 10.0 ** rng.uniform(-3, 3, (k, q))
    X[:, 1::2] = -X[:, ::2][:, :X[:, 1::2].shape[1]] * (1 + 1e-9 * rng.standard_normal((m, X[:, 1::2].shape[1])))
    V[1::2] = V[::2][:V[1::2].shape[0]] * (1 + 1e-9 * rng.standard_normal((V[1::2].shape[0], q)))               # cancelling pairs: |X||V| >> |X V|
    one = np.ones(m); onec = np.ones(q)
    mid, rad, _ = fb.exact_matmul(X, V)
    for name, dt, u in (("complex128", complex, fb.U), ("complex64 (u 2^-24, bound x 2^29 of the 64-bit one)", np.complex64, 2.0 ** -24)):
        Xr = X.astype(dt).astype(complex); Vr = V.astype(dt).astype(complex); midr, radr, _ = fb.exact_matmul(Xr, Vr)
        G, bd, Bw = product_float(Xr, Vr, one, onec, u, dt, mut if mut in MUTS else None)
        err = float(np.linalg.norm(G - midr, 2))
        ok(f"{name}: the product's rounding is below the bound", err <= bd, (err, bd)); ok(f"{name}: the bound is within 1e5 of the rounding made", bd <= 1e5 * max(err, 1e-300), (bd, err))
    rX = 1e-9 * np.abs(X); rV = 1e-9 * np.abs(V); Xp = X + rX * np.exp(2j * np.pi * rng.random(X.shape)) * rng.random(X.shape); Vp = V + rV * np.exp(2j * np.pi * rng.random(V.shape)) * rng.random(V.shape)
    midp, _, _ = fb.exact_matmul(Xp, Vp); G, bd, _ = product_float(X, V, one, onec, fb.U, complex, mut if mut in MUTS else None, rX, rV)
    err = float(np.linalg.norm(G - midp, 2)); ok("balls of relative radius 1e-9 around X and V: the product of members is within the bound of the midpoints' float product", err <= bd, (err, bd))
    k = 300; d = 0.6 * 2.0 ** -23; Xp = np.tile(np.concatenate([[1.0], np.full(k - 1, d)]).astype(np.complex64), (8, 1)).astype(complex); Vp = np.ones((k, 8), complex)
    midp, _, _ = fb.exact_matmul(Xp, Vp); G, bd, _ = product_float(Xp, Vp, np.ones(8), np.ones(8), 2.0 ** -24, np.complex64, mut if mut in MUTS else None)
    err = float(np.linalg.norm(G - midp, 2)); ok("planted complex64 sum of 1 and 299 half-ulp-and-more terms: the rounding is below the bound and the bound is within 20x of it", err <= bd <= 20 * err, (err, bd))
    check_hypot(ok); check_margin(ok)
    if "fields" in KW:
        o = estimate(KW["center"], KW["fields"], 8, 5, 11, 40, 20, 45)
        ok("small case: the float product's error against the exact product is below the bound", o["err_actual"] <= o["bound_used"], (o["err_actual"], o["bound_used"]))
        ok("small case: the certified b_N with the float product (norm of the float matrix + bound) is above the exact product's and within 1e-6 of it", o["bN_exact"] * (1 - 1e-9) <= o["bN_float_product"] + o["bound_used"] <= o["bN_exact"] * (1 + 1e-6), (o["bN_float_product"] + o["bound_used"], o["bN_exact"]))
    print("exit", 1 if bad else 0); return 1 if bad else 0


def table():
    """one row per estimate JSON, then the row of the D 100 extrapolation: added = c(n) r a_dag with r the largest observed ratio |||X||V|||_w / a_dag (an extrapolation, numerical
    evidence; step 5 measures it at D 100)"""
    rows = []; rmax = 0.0
    for f in POS[1:]:
        o = json.load(open(f)); r = o["abs_prod_norm"] / o["a_dag"]; rmax = max(rmax, r)
        rows.append([f"J{o['J']}M{o['M']}", o["n"], o["ncols"], o["a_dag"], o["bN_exact"], o["err_actual"], o["bound_used"], r, o["t_exact"], o["t_float"]])
    n = 3094; dag = 8.9002e7; c = np.sqrt(2.0) * gam_u(n + 1, fb.U) * 1.01 * (1 + 4 * fb.U) ** 2 / (1 - gam_u(n, fb.U)) * MARG
    rows.append(["D100 extrapolated", n, "", dag, 0.54473, "", c * rmax * dag, rmax, 2532, ""])
    head = "case,n,ncols,a_dag,bN_exact,err_actual,bound_added,abs_prod_over_a_dag,t_exact_s,t_float_s"
    lines = [head] + [",".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) for r in rows]
    print("\n".join(lines))
    if "csv" in KW: open(KW["csv"], "w").write("\n".join(lines) + "\n")
    return 0


def main():
    cmd = POS[0] if POS else "check"
    if cmd == "estimate":
        return 0 if estimate(KW["center"], KW["fields"], *(int(KW[k]) for k in ("J", "M", "M2", "Lm", "N1", "J0"))) else 1
    if cmd == "table": return table()
    if cmd == "check": return check()
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
