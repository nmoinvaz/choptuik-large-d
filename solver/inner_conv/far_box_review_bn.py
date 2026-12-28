#!/usr/bin/env python3
"""far_box_review_bn.py: an independent check of the float complex product bound of far_box_bn.py (#89, proof/A_far_box_review.md section 3).

    far_box_review_bn.py run [--out=OUT.json] [--seeds=N] [--mutate=quarter|nomodulus|noradius|nofma]   exit 1 when a check fails
    far_box_review_bn.py blas                                                                           numpy's real product against arb, with the derived bound
    far_box_review_bn.py compare [--out=OUT.json]                                                      the same cases against far_box_bn.product_bound (the only import of its code)

Shares no code with far_box_bn.py in `run`. The arithmetic is software floating point with a p-bit significand (round to nearest even, unit u = 2^-p, an exponent floor emin
for subnormals) on python Fractions, so the rounding is exactly the model and the adversarial sums of a small p reach the bound. The exact value is the Fraction sum.
The product G = X V of complex matrices is formed as in far_box_bn: Gr = fl(fl(Xr Vr) - fl(Xi Vi)), Gi = fl(fl(Xr Vi) + fl(Xi Vr)), each real product a dot product summed in a
chosen order (sequential, reversed, a random permutation, pairwise tree, blocks of 4 with an FMA chain) with or without FMA.

Bound derived here: real part, |err| <= gamma_{k+1} Sr, Sr = |Xr||Vr| + |Xi||Vi|; imaginary part gamma_{k+1} Si, Si = |Xr||Vi| + |Xi||Vr|; the modulus
sqrt(2) gamma_{k+1} |X||V| (Cauchy-Schwarz Sr, Si <= |X||V|); underflow adds at most (4 k + 4) 2^emin_spacing/2 ... see `bound`. The moduli |X||V| are exact here (mpmath, 60 digits)."""
import itertools
import json
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp

KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
mp.mp.dps = 60
TWO = Fr(2)


def flog2(a):
    """floor(log2 a) of a positive Fraction"""
    n, d = a.numerator, a.denominator; e = n.bit_length() - d.bit_length()
    return e if a >= TWO ** e else e - 1


def rnd(x, p, emin):
    """x rounded to nearest even on the grid of a p-bit significand, spacing at least 2^emin (gradual underflow)"""
    if x == 0: return Fr(0)
    s = 1 if x > 0 else -1; a = abs(x); ex = max(flog2(a) - (p - 1), emin); q = a / TWO ** ex; n = q.numerator // q.denominator; rem = q - n
    if rem > Fr(1, 2) or (rem == Fr(1, 2) and n % 2): n += 1
    return s * n * TWO ** ex


def dot(xs, vs, p, emin, order, fma, rng):
    """fl(sum xs[t] vs[t]) in the chosen order"""
    idx = list(range(len(xs)))
    if order == "rev": idx.reverse()
    if order == "perm": rng.shuffle(idx)
    R = lambda v: rnd(v, p, emin)
    if order == "pairwise":
        def tree(ix):
            if len(ix) == 1: return R(xs[ix[0]] * vs[ix[0]])
            h = len(ix) // 2; return R(tree(ix[:h]) + tree(ix[h:]))
        return tree(idx)
    if order == "blocks":
        parts = []
        for b in range(0, len(idx), 4):
            s = Fr(0)
            for t in idx[b:b + 4]: s = R(xs[t] * vs[t] + s) if fma else R(s + R(xs[t] * vs[t]))
            parts.append(s)
        s = Fr(0)
        for v in parts: s = R(s + v)
        return s
    s = Fr(0)
    for t in idx: s = R(xs[t] * vs[t] + s) if fma else R(s + R(xs[t] * vs[t]))
    return s


def cprod(X, V, p, emin, rng, orders=("seq", "rev", "perm", "pairwise", "blocks"), fma=None):
    """float complex product of X (m x k) and V (k x q), entries pairs (re, im) of Fractions; returns the float entries and the exact ones, both as (re, im)"""
    m, k, q = len(X), len(X[0]), len(V[0]); G = [[None] * q for _ in range(m)]; E = [[None] * q for _ in range(m)]
    for i, j in itertools.product(range(m), range(q)):
        xr = [X[i][t][0] for t in range(k)]; xi = [X[i][t][1] for t in range(k)]; vr = [V[t][j][0] for t in range(k)]; vi = [V[t][j][1] for t in range(k)]
        f = (lambda: rng.random() < 0.5) if fma is None else (lambda: fma); od = lambda: rng.choice(orders)
        a = dot(xr, vr, p, emin, od(), f(), rng); b = dot(xi, vi, p, emin, od(), f(), rng); c = dot(xr, vi, p, emin, od(), f(), rng); d = dot(xi, vr, p, emin, od(), f(), rng)
        G[i][j] = (rnd(a - b, p, emin), rnd(c + d, p, emin))
        E[i][j] = (sum(x * y for x, y in zip(xr, vr)) - sum(x * y for x, y in zip(xi, vi)), sum(x * y for x, y in zip(xr, vi)) + sum(x * y for x, y in zip(xi, vr)))
    return G, E


def gamma(n, u): return n * u / (1 - n * u)


def moduli(X, V):
    """|X||V|, Sr, Si as mp.mpf matrices (60 digits)"""
    m, k, q = len(X), len(X[0]), len(V[0]); P = [[mp.mpf(0)] * q for _ in range(m)]; Sr = [[mp.mpf(0)] * q for _ in range(m)]; Si = [[mp.mpf(0)] * q for _ in range(m)]
    f = lambda z: mp.mpf(abs(z).numerator) / abs(z).denominator
    for i, j in itertools.product(range(m), range(q)):
        for t in range(k):
            (a, b), (c, d) = X[i][t], V[t][j]; P[i][j] += mp.sqrt(f(a) ** 2 + f(b) ** 2) * mp.sqrt(f(c) ** 2 + f(d) ** 2)
            Sr[i][j] += f(a) * f(c) + f(b) * f(d); Si[i][j] += f(a) * f(d) + f(b) * f(c)
    return P, Sr, Si


def bound(P, Sr, Si, k, u, emin, mutate=None, Pxv=None):
    """entrywise bounds of the modulus of the error: (simplified sqrt2 gamma_{k+1} |X||V| + underflow, split by parts). Underflow: every rounding to the subnormal grid has
    absolute error at most 2^(emin-1); a dot product has at most 2k of them (products and sums), the final subtraction one, and they are carried by factors (1 + u)^k <= 1.01"""
    kk = k + 1; g = gamma(kk, u); eta = mp.mpf(2) ** (emin - 1)
    if mutate == "quarter": g = gamma(max(1, k // 4) + 1, u)
    uf = 1.01 * (2 * k + 2) * eta * 2
    m, q = len(P), len(P[0]); simple = [[None] * q for _ in range(m)]; split = [[None] * q for _ in range(m)]
    for i, j in itertools.product(range(m), range(q)):
        pj = P[i][j] if mutate != "nomodulus" else Pxv[i][j]
        simple[i][j] = mp.sqrt(2) * g * pj + uf
        split[i][j] = mp.sqrt((g * Sr[i][j]) ** 2 + (g * Si[i][j]) ** 2) + mp.sqrt(2) * uf
    return simple, split


def exact_modulus(E):
    f = lambda z: mp.mpf(z.numerator) / z.denominator
    return [[mp.sqrt(f(z[0]) ** 2 + f(z[1]) ** 2) for z in r] for r in E]


def errors(G, E):
    m, q = len(G), len(G[0]); out = [[None] * q for _ in range(m)]
    for i, j in itertools.product(range(m), range(q)):
        dr = G[i][j][0] - E[i][j][0]; di = G[i][j][1] - E[i][j][1]; out[i][j] = mp.sqrt((mp.mpf(dr.numerator) / dr.denominator) ** 2 + (mp.mpf(di.numerator) / di.denominator) ** 2)
    return out


def randc(rng, p, emin, lo, hi, mm, kk, tie=0.0):
    """a complex matrix of p-bit floats with moduli scaled by 10^uniform(lo, hi)"""
    out = []
    for _ in range(mm):
        row = []
        for _ in range(kk):
            s = 10.0 ** rng.uniform(lo, hi)
            row.append(tuple(rnd(Fr(rng.gauss(0, 1) * s), p, emin) for _ in range(2)))
        out.append(row)
    return out


def planted(p, k, q=2):
    """X rows [1, d, ..., d] (real), V ones, d 0.6 of the spacing above 1 each step rounds up: the sum's error is 0.8 (k-1) u in the sequential order"""
    d = rnd(Fr(6, 10) * TWO ** (1 - p), p, -1000)
    X = [[(Fr(1), Fr(0))] + [(d, Fr(0))] * (k - 1)]; V = [[(Fr(1), Fr(0))] * q for _ in range(k)]
    return X, V


def cancel(rng, p, k, q=2):
    """k/2 terms of magnitudes 10^0 to 10^6 each with its negative, shuffled, plus a term 1: |X||V| is huge and |X V| is 1, but partial sums round"""
    X = [[]]; V = [[(Fr(1), Fr(0))] * q for _ in range(k)]; xs = []
    for t in range((k - 1) // 2):
        x = rnd(Fr(rng.random() * 10.0 ** rng.uniform(0, 6)) + Fr(1, 3), p, -1000); xs += [x, -x]
    xs.append(Fr(1)); rng.shuffle(xs); X[0] = [(x, Fr(0)) for x in xs]; return X, V[:len(xs)]


def run():
    rng = random.Random(int(KW.get("seed", "7"))); seeds = int(KW.get("seeds", "6")); res = []; bad = []
    def check(name, ok, val):
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {val}", flush=True); res.append(dict(name=name, ok=bool(ok), value=str(val)))
        if not ok: bad.append(name)
    worst = 0.0; worst_split = 0.0; n = 0; failed_simple = failed_split = 0
    fma = False if MUT == "nofma" else None
    for p, emin, (lo, hi), (m, k, q), tag in itertools.product((8, 11, 24), (-10 ** 6, -40), ((0, 0), (-3, 6), (-12, 12)), ((3, 30, 3), (2, 97, 2)), range(seeds)):
        if emin == -40 and p > 11: continue
        X = randc(rng, p, emin, lo, hi, m, k); V = randc(rng, p, emin, -lo, hi, k, q)
        if tag % 3 == 1:
            for i in range(m):
                for t in range(1, k, 2): X[i][t] = (-X[i][t - 1][0], -X[i][t - 1][1])
            for t in range(1, k, 2): V[t] = V[t - 1]
        G, E = cprod(X, V, p, emin, rng, fma=fma); P, Sr, Si = moduli(X, V); u = TWO ** -p; ee = errors(G, E); bs, bp = bound(P, Sr, Si, k, u, emin, MUT, exact_modulus(E))
        for i, j in itertools.product(range(m), range(q)):
            n += 1
            if bs[i][j] is None or ee[i][j] > bs[i][j]: failed_simple += 1
            if ee[i][j] > bp[i][j]: failed_split += 1
            if bs[i][j] is not None and bs[i][j] > 0: worst = max(worst, float(ee[i][j] / bs[i][j]))
            if bp[i][j] > 0: worst_split = max(worst_split, float(ee[i][j] / bp[i][j]))
    nb = 0; fb = 0; wb = 0.0
    for tag in range(seeds):
        p, k, m, q = 24, 40, 2, 2; X = randc(rng, p, -10 ** 6, -2, 2, m, k); V = randc(rng, p, -10 ** 6, -2, 2, k, q); mod = lambda z: mp.sqrt(mp.mpf(z[0].numerator) / z[0].denominator * (mp.mpf(z[0].numerator) / z[0].denominator) + (mp.mpf(z[1].numerator) / z[1].denominator) ** 2)
        rX = [[mod(z) * mp.mpf("1e-3") for z in r] for r in X]; rV = [[mod(z) * mp.mpf("1e-3") for z in r] for r in V]; pert = lambda z, r: tuple(c + Fr(rng.uniform(-0.5, 0.5)) * Fr(float(r)) for c in z)
        Xp = [[pert(z, rX[i][t]) for t, z in enumerate(r)] for i, r in enumerate(X)]; Vp = [[pert(z, rV[t][j]) for j, z in enumerate(r)] for t, r in enumerate(V)]
        G, _ = cprod(X, V, p, -10 ** 6, rng); _, Ep = cprod(Xp, Vp, p, -10 ** 6, rng); P, Sr, Si = moduli(X, V); bs, _ = bound(P, Sr, Si, k, TWO ** -p, -10 ** 6, MUT, exact_modulus(Ep)); ee = errors(G, Ep)
        for i, j in itertools.product(range(m), range(q)):
            ball = sum(rX[i][t] * (mod(V[t][j]) + rV[t][j]) + mod(X[i][t]) * rV[t][j] for t in range(k)) if MUT != "noradius" else 0
            nb += 1; fb += ee[i][j] > bs[i][j] + ball; wb = max(wb, float(ee[i][j] / (bs[i][j] + ball)))
    check(f"balls of relative radius 1e-3 around X and V ({nb} entries): the exact product of random members minus the float product of the midpoints is within bound + rX (|V| + rV) + |X| rV", fb == 0, f"{fb} entries above; largest ratio {wb:.3f}")
    fu = 0; wu = 0.0; nu = 0
    for tag in range(seeds):
        p, emin, k, m, q = 53, -1074, 40, 2, 2; X = randc(rng, p, emin, -163, -158, m, k); V = randc(rng, p, emin, -163, -158, k, q)
        G, E = cprod(X, V, p, emin, rng, fma=fma); P, Sr, Si = moduli(X, V); ee = errors(G, E); bs, bp = bound(P, Sr, Si, k, TWO ** -p, emin, MUT, exact_modulus(E))
        for i, j in itertools.product(range(m), range(q)):
            nu += 1; fu += ee[i][j] > bs[i][j]; wu = max(wu, float(ee[i][j] / bs[i][j]))
    check(f"double precision with products in the subnormal range (p 53, emin -1074, {nu} entries): error <= bound with the underflow term", fu == 0, f"{fu} entries above; largest error/bound {wu:.3f}")
    check(f"random and badly scaled complex products ({n} entries, p 8/11/24, with and without subnormals, cancelling pairs): error <= sqrt2 gamma_(k+1) |X||V| + underflow", failed_simple == 0, f"{failed_simple} entries above; largest error/bound {worst:.3f}")
    check("the same against the split bound sqrt((g Sr)^2 + (g Si)^2)", failed_split == 0, f"{failed_split} entries above; largest error/bound {worst_split:.3f}")
    for p, k in ((8, 20), (11, 300), (24, 3000)):
        X, V = planted(p, k); G, E = cprod(X, V, p, -1000, rng, orders=("seq",), fma=False); P, Sr, Si = moduli(X, V); ee = errors(G, E); u = TWO ** -p; bs, _ = bound(P, Sr, Si, k, u, -1000, MUT, exact_modulus(E))
        ok = all(ee[0][j] <= bs[0][j] for j in range(2)) if bs[0][0] is not None else False; tight = float(ee[0][0] / bs[0][0]) if bs[0][0] is not None else 0.0
        check(f"planted sequential sum 1 + {k - 1} terms of 1.2 u (p {p}): error {float(ee[0][0]):.4g} below the bound and the bound within 3.5x of it (ratio {tight:.3f})", ok and tight > 1 / 3 - 0.05, (float(ee[0][0]), None if bs[0][0] is None else float(bs[0][0])))
    p = 11; k = 101; X, V = cancel(rng, p, k); G, E = cprod(X, V, p, -1000, rng, orders=("seq", "rev", "perm"), fma=False); P, Sr, Si = moduli(X, V); ee = errors(G, E); u = TWO ** -p; bs, _ = bound(P, Sr, Si, k, u, -1000, MUT, exact_modulus(E))
    ok = all(ee[0][j] <= bs[0][j] for j in range(2)); xv = [mp.mpf(E[0][j][0].numerator) / E[0][j][0].denominator for j in range(2)]
    check(f"cancelling pairs (p {p}, k {k}): |X V| {float(abs(xv[0])):.3g}, |X||V| {float(P[0][0]):.3g}, error {float(ee[0][0]):.3g}: the bound holds", ok, float(bs[0][0]))
    if "out" in KW: json.dump(res, open(KW["out"], "w"), indent=1)
    print("exit", 1 if bad else 0); return 1 if bad else 0


def compare():
    """the cases of `run` against far_box_bn.product_bound (float arrays, u as given): its bound must be at least the actual error, entry by entry, and at least our simple bound"""
    import numpy as np
    sys.argv = sys.argv[:1] + [v for v in sys.argv[1:] if not v.startswith("--mutate")]
    import far_box_bn as bn
    rng = random.Random(3); bad = []; worst = 0.0; n = 0; res = []
    for p, (lo, hi), (m, k, q), tag in itertools.product((8, 11, 24), ((0, 0), (-3, 6), (-12, 12)), ((3, 30, 3), (2, 97, 2)), range(4)):
        emin = -10 ** 6; X = randc(rng, p, emin, lo, hi, m, k); V = randc(rng, p, emin, -lo, hi, k, q)
        if tag % 2 == 1:
            for i in range(m):
                for t in range(1, k, 2): X[i][t] = (-X[i][t - 1][0], -X[i][t - 1][1])
            for t in range(1, k, 2): V[t] = V[t - 1]
        G, E = cprod(X, V, p, emin, rng); ee = errors(G, E); u = float(TWO ** -p)
        Xn = np.array([[complex(float(a), float(b)) for a, b in r] for r in X]); Vn = np.array([[complex(float(a), float(b)) for a, b in r] for r in V])
        B = bn.product_bound(Xn, Vn, u=u, mutate=KW.get("mutate"))
        for i, j in itertools.product(range(m), range(q)):
            n += 1
            if not (ee[i][j] <= B[i][j]): bad.append((p, i, j, float(ee[i][j]), float(B[i][j])))
            if B[i][j] > 0: worst = max(worst, float(ee[i][j] / B[i][j]))
    nu = 0; fu = 0
    for tag in range(4):
        X = randc(rng, 53, -1074, -163, -158, 2, 40); V = randc(rng, 53, -1074, -163, -158, 40, 2); G, E = cprod(X, V, 53, -1074, rng); ee = errors(G, E)
        Xn = np.array([[complex(float(a), float(b)) for a, b in r] for r in X]); Vn = np.array([[complex(float(a), float(b)) for a, b in r] for r in V]); B = bn.product_bound(Xn, Vn, u=2.0 ** -53, mutate=KW.get("mutate"))
        for i, j in itertools.product(range(2), range(2)): nu += 1; fu += not (ee[i][j] <= B[i][j])
    print(f"p 53, emin -1074, products in the subnormal range: {nu} entries, {fu} above far_box_bn's bound"); bad += [None] * fu
    n32 = 0; f32 = 0
    for tag in range(4):
        X = randc(rng, 24, -149, -45, -42, 2, 40); V = randc(rng, 24, -149, 24, 28, 40, 2); G, E = cprod(X, V, 24, -149, rng); ee = errors(G, E)
        Xn = np.array([[complex(float(a), float(b)) for a, b in r] for r in X]); Vn = np.array([[complex(float(a), float(b)) for a, b in r] for r in V]); B = bn.product_bound(Xn, Vn, u=2.0 ** -24, mutate=KW.get("mutate"))
        for i, j in itertools.product(range(2), range(2)): n32 += 1; f32 += not (ee[i][j] <= B[i][j])
    print(f"p 24, emin -149 (float32 subnormals) with huge V: {n32} entries, {f32} above far_box_bn's bound"); bad += [None] * f32
    X, V = planted(8, 100); G, E = cprod(X, V, 8, -1000, rng, orders=("seq",), fma=False); ee = errors(G, E); B = bn.product_bound(np.array([[complex(float(a), float(b)) for a, b in r] for r in X]), np.array([[complex(float(a), float(b)) for a, b in r] for r in V]), u=2.0 ** -8, mutate=KW.get("mutate"))
    pl = bool(ee[0][0] <= B[0][0]); print(f"entries {n}; entries where far_box_bn's bound is below the actual error: {len(bad)}; largest error/bound {worst:.3f}; planted p 8: error {float(ee[0][0]):.4g}, bound {B[0][0]:.4g}, holds {pl}")
    for b in bad[:5]: print("  ", b)
    ok = not bad and pl; print("exit", 0 if ok else 1)
    if "out" in KW: json.dump(dict(entries=n, below=len(bad), worst_ratio=worst, planted_holds=pl), open(KW["out"], "w"), indent=1)
    return 0 if ok else 1


def blas():
    """the machine's numpy/BLAS product in float64 (and float32), formed from four real products as far_box_bn does, against the exact product in arb (python-flint, 400 bits), with the bound derived here"""
    import numpy as np
    from flint import acb, acb_mat, arb, ctx
    ctx.prec = 400; rng = np.random.default_rng(5); worst = 0.0; bad = 0; n = 0
    for dt, u, rt in ((np.complex128, 2.0 ** -53, np.float64), (np.complex64, 2.0 ** -24, np.float32)):
        for m, k, q, lo, hi in ((6, 50, 5, 0, 0), (6, 400, 5, -3, 6), (4, 3000, 4, -6, 6), (9, 777, 3, -8, 8)):
            X = ((rng.standard_normal((m, k)) + 1j * rng.standard_normal((m, k))) * 10.0 ** rng.uniform(lo, hi, (m, k))).astype(dt); V = ((rng.standard_normal((k, q)) + 1j * rng.standard_normal((k, q))) * 10.0 ** rng.uniform(-hi, -lo + 1, (k, q))).astype(dt)
            X[:, 1::2] = -X[:, :k // 2 * 2:2][:, :X[:, 1::2].shape[1]]; V[1::2] = V[::2][:V[1::2].shape[0]]
            Xr, Xi, Vr, Vi = (np.ascontiguousarray(a, dtype=rt) for a in (X.real, X.imag, V.real, V.imag)); G = (Xr @ Vr - Xi @ Vi) + 1j * (Xr @ Vi + Xi @ Vr)
            tc = lambda A: acb_mat(A.shape[0], A.shape[1], [acb(float(z.real), float(z.imag)) for z in A.ravel()]); E = (tc(X) * tc(V)).entries()
            g = (k + 1) * u / (1 - (k + 1) * u)
            for i in range(m):
                for j in range(q):
                    z = E[i * q + j]; err = abs(complex(G[i, j]) - complex(float(z.real.mid()), float(z.imag.mid()))); pr = sum((abs(acb(float(X[i, t].real), float(X[i, t].imag))) * abs(acb(float(V[t, j].real), float(V[t, j].imag))) for t in range(k)), arb(0))
                    ex = z - acb(G[i, j].real.item(), G[i, j].imag.item()); err = float(abs(ex).upper()); b = float(np.sqrt(2) * g * pr.upper()); n += 1; bad += err > b; worst = max(worst, err / b)
    print(f"numpy {np.__version__}: {n} entries of float64 and float32 products against the exact arb product: {bad} above the bound sqrt2 gamma_(k+1) |X||V|; largest error/bound {worst:.3g}"); print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "run"
    sys.exit(run() if cmd == "run" else compare() if cmd == "compare" else blas() if cmd == "blas" else (print(__doc__) or 2))
