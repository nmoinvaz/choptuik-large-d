#!/usr/bin/env python3
"""why_review_css.py: own check of Propositions 1 and 2 of notes/WHY_2K_MINUS_1.md, D = infinity, no echo (#1335).

Shares no code with why_count.py. The equations are derived here. With s = r^2 / (2n), d_l = c^-1 d_t, phi_s = d_l^2 phi and c_s = (d_l phi)^2 c,
phi = -r ln(-t) + f(z), z = s / t^2, g = (r + 2 z f') / c, u = (-t)^-nu U(z), w = (nu U + 2 z U') / c give
    c' = c g^2,  c h = g + 2 z g' (h = f'),  c g = r + 2 z h,  c U' = (1 + nu) w + 2 z w',  c w = nu U + 2 z U'.
Power series in z at the center, U(0) = 1, c(0) = 1; the only free number is r.
Check 1 (Proposition 1): U_N(nu) r / (nu f_N) = 1 + O(nu) for N = 1..40 at r = 1.7 (nu = 1e-20, threshold 1e-15).
Check 2 (Proposition 2): the miss of a series is the limit of its coefficient over 4^N Gamma(N + shift - 1/2 - r^2/2), shift 0 for f and nu for U,
with the 1/N term removed by 2 a_N - a_(N/2). It finds the first solution r_1 (zero of the miss S of f between 1.5 and 2), then the zero nu of the
weak miss near 0 at r_1 + eps, eps = +-0.02, and requires nu / (r_1 eps) = 1 within 1e-3 (the deviation is 2e-4 at N = 120, 240, the default, and 2e-5 at 240, 480).
    why_review_css.py [--N=240] [--mutate=weak|law]
Exit 0 when both pass. --mutate=weak changes (1 + nu) to (1 - nu) in the weak equation (check 2 fails; check 1 is a first-order statement in nu and does not see it); --mutate=law asks for nu = 1.02 r_1 eps
(check 2 fails). mpmath, 40 digits; no float64 solve."""
import sys

import mpmath as mp

mp.mp.dps = 40
kw = {a.split("=")[0][2:]: a.split("=")[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
MUT = kw.get("mutate", "")
N2 = int(kw.get("N", 240))
N1 = N2 // 2


def background(r, N):
    c = [mp.mpf(1)]; g = [mp.mpf(r)]; h = []; g2 = [g[0] ** 2]
    for n in range(N):
        h.append((2 * n + 1) * g[n] - sum(c[i] * h[n - i] for i in range(1, n + 1)))
        c.append(sum(c[i] * g2[n - i] for i in range(n + 1)) / (n + 1))
        g.append(2 * h[n] - sum(c[i] * g[n + 1 - i] for i in range(1, n + 2)))
        g2.append(sum(g[i] * g[n + 1 - i] for i in range(n + 2)))
    return c, g, h


def weak(c, nu, N):
    sg = -1 if MUT == "weak" else 1
    U = [mp.mpf(1)]; w = [mp.mpf(nu)]
    for n in range(N):
        U.append(((1 + sg * nu + 2 * n) * w[n] - sum(c[i] * (n - i + 1) * U[n - i + 1] for i in range(1, n + 1))) / (n + 1))
        w.append((nu + 2 * (n + 1)) * U[n + 1] - sum(c[i] * w[n + 1 - i] for i in range(1, n + 2)))
    return U


def miss_S(r):
    c, g, h = background(r, N2)
    q = lambda n: h[n - 1] / n / (mp.mpf(4) ** n * mp.gamma(n - mp.mpf(1) / 2 - r ** 2 / 2))
    return 2 * q(N2) - q(N1)


def miss_V(nu, r):
    c, g, h = background(r, N2)
    U = weak(c, nu, N2)
    m = lambda n: U[n] / (mp.mpf(4) ** n * mp.gamma(n + nu - mp.mpf(1) / 2 - r ** 2 / 2))
    return (2 * m(N2) - m(N1)) / nu


def main():
    ok = True
    r = mp.mpf("1.7")
    c, g, h = background(r, 40)
    nu = mp.mpf("1e-20")
    U = weak(c, nu, 40)
    dev = max(abs(U[n] * r / nu / (h[n - 1] / n) - 1) for n in range(1, 41))
    print(f"Proposition 1: max over N = 1..40 of |U_N r / (nu f_N) - 1| = {mp.nstr(dev, 3)} at nu 1e-20, r 1.7")
    good = dev < mp.mpf("1e-15"); print("  " + ("ok" if good else "FAIL")); ok &= good
    r1 = mp.findroot(miss_S, (mp.mpf("1.5"), mp.mpf("2.0")), solver="anderson", tol=1e-18)
    print(f"first solution: r_1 = {mp.nstr(r1, 14)}, miss {mp.nstr(miss_S(r1), 3)}")
    for eps in ("0.02", "-0.02"):
        eps = mp.mpf(eps); rr = r1 + eps
        nu = mp.findroot(lambda x: miss_V(x, rr), (r1 * eps * mp.mpf("0.9"), r1 * eps * mp.mpf("1.1")), solver="secant", tol=1e-16)
        ratio = nu / (r1 * eps)
        want = mp.mpf("1.02") if MUT == "law" else 1
        print(f"Proposition 2: eps {eps}: zero nu {mp.nstr(nu, 10)}, nu / (r_1 eps) = {mp.nstr(ratio, 8)}")
        good = abs(ratio - want) < mp.mpf("1e-3"); print("  " + ("ok" if good else "FAIL")); ok &= good
    print("ALL OK" if ok else "FAILED")
    sys.exit(0 if ok else 1)


main()
