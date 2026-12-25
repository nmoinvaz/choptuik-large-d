#!/usr/bin/env python3
"""no_echo_proof.py [--mutate=eq|sign|obstruct]: the algebra behind notes/NEW_MATH.md's theorem on the smooth solutions without an echo.

Field equations (form S, proof in hp/src/form_s.rs): fields c, p, m of x, n = D - 2, q = ((x - c)p^2 + (x + c)m^2)/x,
  x c' = c q,   (x - c) p' x = c(q p - p + n/2 (p + m)),   (x + c) m' x = c(-q m + m - n/2 (p + m)),
B = 1/a^2 = (n - 1)/(n - 1 + q).  With y = c/x, w = y - 1, b = r/sqrt(2n), psi = w p/b, Q = r^2/n, N = n/(2(1 - Q)), kappa = 2N/n - 1:
S1  b = ((c - x)p - (c + x)m)/(2x) is constant.                      S2  x q' = (n - 1 + q)(p^2 + m^2 - q), so q > 0 outside the center.
S3  (w(w+2) + kappa (w + psi)^2) dpsi/dw = 2N((1 + w)psi - w).       S4  q w(w+2) = 2b^2 (2w(1 - psi) - psi^2) and (1 - q) w(w+2) = (1 - Q)(w(w+2) + kappa (w+psi)^2).
S5  the curve tangent to the fast direction is w = kappa psi^2/(4N - 2) + ..., and kappa/(4N - 2) < 1/2.
S6  kappa t^2 - (2N - 1) = N(2N - 1)((4 - n)N - 2)/(n (N - 1)^2), t = (2N - 1)/(N - 1).
S7  the slow curve psi = sum a_k w^k: a_1 = N/(N - 1), 2(N - k)a_k = R_k = (k - 1 - 2N)a_(k-1) + kappa [w^k](w + psi)^2 psi'.
E   exact rational R_k at N = k: positive for n = 2 (k >= 2) and n = 3 (k >= 3), and the pairs of one sign for other n."""
import sys
from fractions import Fraction

import sympy as sp

mut = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None); bad = 0


def check(name, ok):
    global bad
    bad += not ok; print(f"{name}: {'OK' if ok else 'FAIL'}")


def obstruction(n, k):
    """R_k at N = k, exactly"""
    N = Fraction(k); ka = 2 * N / n - 1; a = [Fraction(0), N / (N - 1)]; t = [Fraction(0), 1 + a[1]]; t2 = [Fraction(0), Fraction(0), t[1]**2]
    for j in range(2, k + 1):
        R = (j - 1 - 2 * N) * a[j - 1] + ka * (-1 if mut == "obstruct" else 1) * sum(t2[i] * (j - i + 1) * a[j - i + 1] for i in range(2, j + 1))
        if j == k: return R
        a.append(R / (2 * (N - j))); t.append(a[j]); t2.append(sum(t[i] * t[j + 1 - i] for i in range(1, j + 1)))


if __name__ == "__main__":
    x, c, p, m, n, N, w, s, k = sp.symbols("x c p m n N w psi k", positive=True); h = n / 2 if mut != "eq" else n / 3; z = lambda e: sp.simplify(sp.together(e)) == 0
    q = ((x - c) * p**2 + (x + c) * m**2) / x; D = {c: c * q, p: c * (q * p - p + h * (p + m)) / (x - c), m: c * (-q * m + m - h * (p + m)) / (x + c), x: x}
    d = lambda f: sum(sp.diff(f, v) * e for v, e in D.items()); b = ((c - x) * p - (c + x) * m) / (2 * x); y = c / x; W = y - 1; psi = W * p / b; Q = 2 * b**2; ka = Q / (1 - Q); NN = n / (2 * (1 - Q))
    check("S1 first integral", z(d(b))); check("S2 q's equation", z(d(q) - (n - 1 + q) * (p**2 + m**2 - q)))
    check("S3 planar equation", z((W * (W + 2) + ka * (W + psi)**2) * d(psi) - 2 * NN * ((1 + W) * psi - W) * d(W)))
    check("S4 q in the plane", z(q * W * (W + 2) - Q * (2 * W * (1 - psi) - psi**2)) and z((1 - q) * W * (W + 2) - (1 - Q) * (W * (W + 2) + ka * (W + psi)**2)))
    K = 2 * N / n - 1; F = w * (w + 2) + K * (w + s)**2; G = 2 * N * ((1 + w) * s - w); g = sp.symbols("g"); e = sp.expand((F - 2 * g * s * G).subs(w, g * s**2)).coeff(s, 2)
    g0 = sp.solve(e, g)[0]; check("S5 fast curve", z(g0 - K / (4 * N - 2)) and z(sp.Rational(1, 2) - g0 - (N * (n - 1) / n) / (2 * N - 1)))
    t = (2 * N - 1) / (N - 1); check("S6 inequality", z(K * t**2 - (2 * N - 1) - N * ((4 - n) * N - 2) * (2 * N - 1) / (n * (N - 1)**2) * (1 if mut != "sign" else -1)))
    a = sp.symbols("a1:5"); ps = sum(v * w**(i + 1) for i, v in enumerate(a)); E = sp.expand((w * (w + 2) + K * (w + ps)**2) * sp.diff(ps, w) - 2 * N * ((1 + w) * ps - w)); ok = z(E.coeff(w, 1) - (2 * a[0] - 2 * N * a[0] + 2 * N)); th = sp.expand((w + ps)**2 * sp.diff(ps, w))
    for j in (2, 3, 4): ok &= z(E.coeff(w, j) - (2 * (j - N) * a[j - 1] + (j - 1 - 2 * N) * a[j - 2] + K * th.coeff(w, j)))
    check("S7 recursion", ok); sg = lambda v: "+" if v > 0 else "-" if v < 0 else "0"
    r2, r3 = "".join(sg(obstruction(2, k)) for k in range(2, 41)), "".join(sg(obstruction(3, k)) for k in range(2, 41)); check(f"E  n = 2, k = 2..40: {r2[:6]}...; n = 3: {r3[:6]}...", set(r2) == {"+"} and r3[0] == "0" and set(r3[1:]) == {"+"})
    for nn in (4, 5, 6, 8, 10, 14, 20, 28, 40):
        lo = nn // 2 + 1; row = "".join(sg(obstruction(nn, k)) for k in range(lo, lo + 24)); i = [lo + j for j in range(23) if row[j] == row[j + 1] != "0"]; print(f"   n = {nn}, k = {lo}..{lo + 23}: {row}   a root in (k, k + 1) for {len(i)} of 23 k")
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
