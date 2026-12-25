#!/usr/bin/env python3
"""no_echo_chords.py [--m=20] [--J=1500] [--roots=60,140] [--csv=FILE] [--even] [--mutate=reduction|band]: the solutions without an echo at D = infinity.

(1) phi = r ln t + f, phi_s = DDphi, c_s = kappa^2 c, D = (1/c) d/dt: with z = t/sqrt(2s), k = sqrt(2s) Dphi, A = z c, ' = (1/c) d/dz they are
    k' = r - A k,  A' = 1 - k^2     (sympy; --mutate=reduction flips a sign and must fail).
(2) With x = r^2, k^2 = x zeta and A k = r(1 + g) the solution regular at s = 0 is g = sum g_j zeta^j, 2 zeta g g' = g + g^2 - zeta + x zeta^2:
    g_1 = 1,  g_2 = 1 - x,  g_j = (j-1) sum_i g_i g_(j-i),  j >= 3.   At x = 0 this is Stein's recursion for connected chord diagrams.
(3) Late sign at x = 2 and at x = 2m + 1, m = 1, 2, ..., in ball arithmetic; - at 2 and (-1)^(m+1) at 2m + 1 (positive below
    x = 1, one flip per zero passed) puts a zero between neighbors. (At x = 2m the signs do not
    alternate: they stop at x = 18, since the zeros drift toward 2j - 1/2; --even shows it and fails.) If g_i/g_(i-1) is in [i, 3i] for I0 < i <= J, J >= 2 I0 + 2, J >= 100, |g_i| <= K 3^i i! for i <= J and J >= 2 + 50 K, then by
    induction the ratios stay in the band and the sign is kept for all j > J. --mutate=band asks for the opposite signs.
(4) The zeros of g_j as polynomials in x, isolated by FLINT (numerical evidence for the limit)."""
import csv
import sys

import sympy as sp
from flint import arb, ctx, fmpz_poly

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); bad = 0


def reduction():
    z, r = sp.symbols("z r"); s, t = sp.symbols("s t", positive=True); f, C = sp.Function("f"), sp.Function("C"); Z = t / sp.sqrt(2 * s); c = C(Z); ph = r / 2 * sp.log(s) + f(Z)
    D = lambda e: sp.diff(e, t) / c; sub = lambda e: e.doit().subs(t, z * sp.sqrt(2 * s)).doit(); k = sp.diff(f(z), z) / C(z); g = -1 if kw.get("mutate") == "reduction" else 1
    a = sp.simplify(sub(2 * s * (sp.diff(ph, s) - D(D(ph)))) - (r - g * z * C(z) * k - sp.diff(k, z) / C(z)))                       # k' = r - A k
    b = sp.simplify(sub(2 * s * (sp.diff(c, s) - D(ph)**2 * c)) - (C(z) * (1 - k**2) - sp.diff(z * C(z), z)))                       # A' = 1 - k^2
    K, x, y = sp.symbols("k x zeta"); G = sp.Function("g")(y); A = r * (1 + G) / K; e = 2 * y * G * sp.diff(G, y) - (G + G**2 - y + r**2 * y**2)
    dA = sp.diff(r * (1 + sp.Symbol("G")) / K, K); Gy = sp.Symbol("Gy"); g0 = sp.Symbol("G")                                         # dA/dk (r - A k) = 1 - k^2
    q = (dA + r * Gy * (2 * K / r**2) / K) * (r - r * (1 + g0)) - (1 - K**2); q = sp.simplify(q.subs(K, sp.sqrt(y) * r) * y * r**2 / r**2)
    p = sp.simplify(q + (2 * y * g0 * Gy - (g0 + g0**2 - y + r**2 * y**2))); return a, b, p


def series(x, J):
    g = [arb(0), arb(1), 1 - arb(x)]
    for j in range(3, J + 1):
        h = sum((g[i] * g[j - i] for i in range(1, (j - 1) // 2 + 1)), arb(0)) * 2
        g.append((j - 1) * (h + (g[j // 2]**2 if j % 2 == 0 else 0)))
    return g


if __name__ == "__main__":
    res = reduction(); ok = all(e == 0 for e in res); bad += not ok; print("reduction to k' = r - Ak, A' = 1 - k^2 and to the equation of g:", res, "OK" if ok else "FAIL")
    ctx.prec = 3000; J = int(kw.get("J", 1500)); rows = []; fac = [arb(1)]
    for i in range(1, J + 1): fac.append(fac[-1] * i)
    for m in range(0, int(kw.get("m", 20)) + 1):
        if "even" in kw and m == 0: continue
        x = 2 * m if "even" in kw else 2 * m + 1 if m else 2; g = series(x, J); I0 = J
        while I0 > 1 and g[I0] / g[I0 - 1] > I0 and g[I0] / g[I0 - 1] < 3 * I0: I0 -= 1
        K = max((abs(g[i]) / (arb(3)**i * fac[i]) for i in range(1, J + 1)), key=lambda v: float(v.upper())); sg = 1 if g[J] > 0 else -1 if g[J] < 0 else 0; want = (-1)**((m if 'even' in kw else m + 1) + (kw.get("mutate") == "band"))
        good = J >= max(100, 2 * I0 + 2) and J >= 2 + 50 * K and sg == want; bad += not good; rows.append([x, sg, I0 + 1, J, f"{float(K.upper()):.4g}", "OK" if good else "FAIL"])
        print(f"x = {x}: late sign {'+' if sg > 0 else '-'}, band from {I0 + 1}, K = {float(K.upper()):.4g}  {'OK' if good else 'FAIL'}", flush=True)
    if "roots" in kw:
        js = [int(v) for v in kw["roots"].split(",")]; G = [None, fmpz_poly([1]), fmpz_poly([0, 1])]; ctx.prec = 600
        for j in range(3, max(js) + 1): G.append((j - 1) * sum((G[i] * G[j - i] for i in range(1, j)), fmpz_poly([0])))
        for j in js:
            r = [z for z, e in G[j].complex_roots()]; re = sorted(float((1 - z.real).mid()) for z in r if z.imag == 0); print(f"g_{j}: degree {G[j].degree()}, {len(re)} real zeros, the smallest x: {[round(v, 6) for v in re[:7]]}")
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["x", "late_sign", "band_from", "J", "K", "verdict"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
