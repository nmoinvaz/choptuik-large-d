#!/usr/bin/env python3
"""no_echo.py [--D=inf,4,5,12] [--K=300] [--count=4] [--shoot] [--csv=FILE]: continuously self-similar solutions, phi = r ln(-t) + f(x), of the
Einstein-scalar equations that are analytic at the center and at the light cone (phi normalized by Ric = d phi d phi).

Each r gives one solution regular at the center; its series in x^2 has the light cone as its nearest singularity, unless r is one of a discrete list.
At such an r the late coefficients change sign, and that sign is what this script bisects on, at two orders K. At D = infinity the series is
U = 1 + s eta U + 2 eta (eta U)' - s(s-1) eta (eta^2 U^2)', s = 1 + r (solver/newmath/no_echo_eqs.py), whose coefficients grow like 2^k k!.
--shoot repeats finite D by another route: Runge-Kutta from the center and from the cone's own series, matched between them.
Controls: r = sqrt((D-2)/(D-1)) (the flat homogeneous solution) must be the first of the list; --mutate=cone drops the term with n/2 and must lose it."""
import csv
import math
import sys

import numpy as np
from flint import arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); ctx.prec = int(kw.get("prec", 700)); Z = arb(0)


def conv(a, b, k, lo=0): return sum((a[i] * b[k - i] for i in range(lo, k + 1)), Z)


def dinf(r, K):
    s = 1 + r; g = s * (s - 1); u, q = [arb(1)], [arb(1)]
    for k in range(K):
        u.append((s + 2 * k + 2) * u[k] - (g * (k + 1) * q[k - 1] if k else 0)); q.append(conv(u, u, k + 1))
    return u


def center(n, r, K, mutate=None):
    """c = sum c_j x^2j (c_0 = 1), p = E + O, m = E - O with E = sum E_j x^2j, O = sum O_j x^(2j+1), O_0 = r/sqrt(2n)"""
    h = n if mutate != "cone" else n / 2; c, E, O = [arb(1)], [Z], [r / (2 * arb(n)).sqrt()]; EE, OO, EO, cc = [Z], [O[0]**2], [Z], [arb(1)]
    for j in range(1, K):
        E.append(((2 * j - 1) * O[j - 1] - sum((c[j - i] * (2 * j + h - 1) * E[i] for i in range(1, j)), Z)) / (2 * j + h - 1)); EE.append(conv(E, E, j)); EO.append(sum((E[i] * O[j - i] for i in range(1, j + 1)), Z))
        c.append((conv(EE, c, j, 1) + conv(OO, c, j - 1) - 2 * conv(EO, cc, j, 1)) / j); cc.append(conv(c, c, j))
        O.append(E[j] - sum((c[j - i] * O[i] for i in range(j)), Z)); OO.append(conv(O, O, j))
    return c, E, O


def sign(n, r, K, mutate=None):
    v = (dinf(r, K) if n is None else center(n, r, K, mutate)[2])[-1]; return (v > 0) - (v < 0)


def roots(n, K, count, mutate=None, step=0.05, top=None):
    out, x = [], arb("0.31"); s = sign(n, x, K, mutate)
    while len(out) < count and x < (top or 6):
        y = x + arb(step); t = sign(n, y, K, mutate)
        if s * t < 0:
            a, b = x, y
            for _ in range(60):
                m = ((a + b) / 2).mid(); f = sign(n, m, K, mutate); a, b = (m, b) if f == s else (a, m)
            out.append(float(((a + b) / 2).mid()))
        x, s = y, t
    return out


def rhs(x, y, n):
    c, p, m = y; q = ((x - c) * p * p + (x + c) * m * m) / x
    return [c * q / x, c * (q * p - p + n / 2 * (p + m)) / (x * (x - c)), c * (-q * m + m - n / 2 * (p + m)) / (x * (x + c))]


def cone(n, mh, K):
    """c, p, m in powers of t = x - 1 with c = 1 at x = 1, p from regularity there; every order linear in its three unknowns"""
    q0 = 2 * mh * mh; y = [[1.0], [-(n / 2) * mh / (q0 - 1 + n / 2)], [mh]]

    def res(k):
        L = k + 1; C, P, M = (np.array((v + [0.0] * L)[:L]) for v in y); X = np.zeros(L); X[0] = 1; X[1:2] = 1
        mu = lambda *f: __import__("functools").reduce(lambda a, b: np.convolve(a, b)[:L], f); d = lambda a: np.append(np.arange(1, L) * a[1:], 0.0); cS = mu(C, mu(X - C, P, P) + mu(X + C, M, M)); xc = mu(X, C); w = n / 2 * mu(xc, P + M)
        return [(mu(X, X, d(C)) - cS)[k - 1], (mu(X, X, X - C, d(P)) - mu(cS, P) + mu(xc, P) - w)[k], (mu(X, X, X + C, d(M)) + mu(cS, M) - mu(xc, M) + w)[k - 1]]
    for k in range(1, K + 1):
        for i, j in ((0, 0), (2, 2), (1, 1)):   # c_k, m_k, p_k in turn
            [y[a].append(0.0) for a in range(3) if len(y[a]) == k]; r0 = res(k)[j]; y[i][k] = 1.0; y[i][k] = -r0 / (res(k)[j] - r0)
    return y


def shoot(n, r, K=14, eps=0.05, mid=0.5):
    from scipy.integrate import solve_ivp
    from scipy.optimize import fsolve
    c, E, O = ([float(a) for a in v] for v in center(n, arb(r), 60)); xs = 0.05
    xc = next(x for x in np.linspace(0.5, 4, 3501) if np.polyval(c[::-1], x * x) < x); mh = float(np.polyval(E[::-1], xc**2) - xc * np.polyval(O[::-1], xc**2))

    def F(v):
        c, E, O = ([float(a) for a in w] for w in center(n, arb(v[0]), 12)); x = xs * v[1]; ev = lambda a: np.polyval(a[::-1], x * x)
        a = solve_ivp(rhs, (xs, mid), [ev(c) / v[1], ev(E) + x * ev(O), ev(E) - x * ev(O)], args=(n,), rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
        b = solve_ivp(rhs, (1 - eps, mid), [np.polyval(w[::-1], -eps) for w in cone(n, v[2], K)], args=(n,), rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
        return a - b
    s, info, ok, _ = fsolve(F, [r * (1 + 1e-4), xc, mh], xtol=1e-13, full_output=True); return s, np.abs(info["fvec"]).max(), ok


if __name__ == "__main__":
    K, count, bad, rows = int(kw.get("K", 300)), int(kw.get("count", 4)), 0, []; mut = kw.get("mutate")
    for D in kw.get("D", "inf,4,5,12").split(","):
        n = None if D == "inf" else int(D) - 2; a, b = roots(n, K, count, mut), roots(n, K - 40, count, mut); first = 1.0 if n is None else math.sqrt(n / (n + 1))
        ok = bool(a) and abs(a[0] - first) < 1e-12; bad += not ok; print(f"D {D}: first {a[0] if a else None} against {first:.12f} {'OK' if ok else 'FAIL'}")
        for j, r in enumerate(a):
            e = abs(r - b[j]) if j < len(b) else float("nan"); line = f"   r_{j} = {r:.12f}   change from K {K - 40} to {K}: {e:.1e}"
            if "shoot" in kw and n and j and e < 1e-6:
                s, res, good = shoot(n, r); good = good == 1 and abs(s[0] - r) < 1e-6; bad += not good; line += f"   shooting {s[0]:.10f} (residual {res:.0e}) {'OK' if good else 'FAIL'}"
            print(line, flush=True); rows.append([D, j, f"{r:.15g}", f"{e:.1e}", K])
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["D", "j", "r", "change_K", "K"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
