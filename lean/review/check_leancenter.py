#!/usr/bin/env python3
"""leancenter (#1329, rows 67 to 69 of proof/FORMAL.md): independent check of DSS/EchoFreeCenter.lean,
DSS/EchoFreeStart.lean and DSS/EchoFreeNode.lean. It shares with the Lean only the statements: its recursion for
the centre series is not the Lean's (it solves the four coefficient equations of E1 to E4 at each order as a
4 x 4 linear system with exact fractions, from plain truncated products), and its ODE solver is RK4.

 (a) The centre series (n > 1, datum a): b_0 = c_0 = 1, p_1 = a, m_1 = -a. Exact rational checks to order K:
     p_2 = m_2 = a/(n + 1); (c - X) p - (c + X) m = 2 a X (beta constant); X ((n-1)(b-1) - p^2 - m^2) + c (p^2 - m^2)
     = 0 (the constraint M = 0); |b_i| rho^i <= 2, |c_i| rho^i <= 2, |p_i| rho^i <= 1, |m_i| rho^i <= 1 for
     rho = X0 / (4 (|a| + 1)), X0 = 1 / (40 (n + 1)^2) (the radius of the majorant argument).
 (b) The start in the cone: chi = 1 - psi, y = c/x, psi = (y - 1) p / a at small x: 0 < chi, y chi < 1, g > 0,
     chi/x -> n/(n + 1).
 (c) The plane system: RK4 from the start down to y = 1 + 1e-4 stays in 0 < chi < 1/y with g > 0 and psi <= sqrt(2 w),
     for kappa = 2N/n - 1; and the series curve at a larger x agrees with the integrated curve (this checks the
     field, S3, against the series, which does not use it).
 (d) The divisors 2i + 2Nj - 2 and 2i + 2Nj - 2N of the node, i + j >= 2: smallest values and growth like i + j on
     a compact interval of N without whole numbers.
 (e) The slow curve at the node (N not whole): the series of (S7) has radius > 0 (ratio test) and solves the plane
     system.
 (f) A solution of the plane system next to it differs by C w^N (1 + o(1)): (psi - psi0)/w^N is convergent: its differences
     shrink geometrically along w = 4e-3 ... 1e-4 (RK4 from w = 4e-3).

Run from lean/:   ~/venv/bin/python review/check_leancenter.py          exit 0
Mutations, each of which must exit 1:
    --mutate=eq3        (a) E3 with n/3 in place of n/2
    --mutate=p2         (a) p_2 = a/n in place of a/(n + 1)
    --mutate=rho        (a) a radius 10^6 times too large
    --mutate=hhat       (a) the claim (c - X) p - (c + X) m = a X
    --mutate=cone       (b) the start above the barrier y chi = 1
    --mutate=ode_sign   (c) the plane system with the opposite sign
    --mutate=kappa      (c) kappa = 2N/n in place of 2N/n - 1
    --mutate=divisor    (d) N = 3 (whole)
    --mutate=slow       (e) the recursion with (j - 1 + 2N) in place of (j - 1 - 2N)
    --mutate=dev_N      (f) the exponent N + 1 in place of N in the deviation
"""
import math
import sys
from fractions import Fraction as F

import mpmath as mp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def check(name, ok):
    global bad
    bad += not ok
    print(f"{name}: {'OK' if ok else 'FAIL'}")


def mul(u, v, top):
    out = [F(0)] * (top + 1)
    for i, x in enumerate(u[: top + 1]):
        if x == 0:
            continue
        for j, y in enumerate(v[: top + 1 - i]):
            out[i + j] += x * y
    return out


def pad(u, top):
    return (u + [F(0)] * (top + 1))[: top + 1]


def add(u, v):
    return [x + y for x, y in zip(u, v)]


def sub(u, v):
    return [x - y for x, y in zip(u, v)]


def scal(s, u):
    return [s * x for x in u]


def dxd(u, top):
    """X u' as a list."""
    return [F(k) * u[k] if k < len(u) else F(0) for k in range(top + 1)]


def residuals(n, b, c, p, m, j):
    """Coefficient j of the four equations E1 to E4 (left minus right) for the lists b, c, p, m of length j + 1."""
    top = j
    X = pad([F(0), F(1)], top)
    one = pad([F(1)], top)
    bm1 = sub(b, one)
    G = scal(n - 1, mul(c, bm1, top))
    P = add(mul(p, p, top), mul(m, m, top))
    pm = add(p, m)
    half = n / 2 if mut != "eq3" else n / 3
    e1 = sub(dxd(c, top), G)
    e2 = sub(dxd(b, top), sub(mul(b, P, top), scal(n - 1, mul(b, bm1, top))))
    r3 = add(sub(mul(G, p, top), mul(c, p, top)), scal(half, mul(c, pm, top)))
    e3 = sub(mul(mul(X, sub(X, c), top), dxd_plain(p, top), top), r3)
    r4 = add(add(scal(-1, mul(G, m, top)), mul(c, m, top)), scal(-half, mul(c, pm, top)))
    e4 = sub(mul(mul(X, add(X, c), top), dxd_plain(m, top), top), r4)
    return [e1[j], e2[j], e3[j], e4[j]]


def dxd_plain(u, top):
    """u' as a list (coefficient k is (k + 1) u_(k+1))."""
    return [F(k + 1) * u[k + 1] if k + 1 < len(u) else F(0) for k in range(top + 1)]


def solve4(A, r):
    """Solve A u = r exactly (Gaussian elimination)."""
    n = 4
    M = [row[:] + [r[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next(i for i in range(col, n) if M[i][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        M[col] = [x / M[col][col] for x in M[col]]
        for i in range(n):
            if i != col and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[col])]
    return [M[i][n] for i in range(n)]


def center_series(n, a, K):
    b = [F(1), F(0)]
    c = [F(1), F(0)]
    p = [F(0), a]
    m = [F(0), -a]
    for j in range(2, K + 1):
        def res(u):
            return residuals(n, b + [u[0]], c + [u[1]], p + [u[2]], m + [u[3]], j)

        r0 = res([F(0)] * 4)
        cols = []
        for i in range(4):
            e = [F(0)] * 4
            e[i] = F(1)
            r = res(e)
            cols.append([r[k] - r0[k] for k in range(4)])
        A = [[cols[i][k] for i in range(4)] for k in range(4)]
        u = solve4(A, [-x for x in r0])
        b.append(u[0])
        c.append(u[1])
        p.append(u[2])
        m.append(u[3])
    return b, c, p, m


def rho0(n, a):
    X0 = 1 / (2 * 20 * (n + 1) ** 2)
    return X0 / (4 * (abs(a) + 1))


# (a) -------------------------------------------------------------------------------------------------------------
K = 36
samples = [(F(3, 2), F(1, 3)), (F(2), F(1, 5)), (F(7, 3), F(1, 2)), (F(5), F(3, 10)), (F(11, 10), F(2, 3))]
series = {}
for n, a in samples:
    b, c, p, m = center_series(n, a, K)
    series[(n, a)] = (b, c, p, m)
    top = K
    X = pad([F(0), F(1)], top)
    bb, cc, pp, mm = (pad(s, top) for s in (b, c, p, m))
    pm = add(pp, mm)
    pq = sub(mul(pp, pp, top), mul(mm, mm, top))
    P = add(mul(pp, pp, top), mul(mm, mm, top))
    Mhat = add(mul(X, sub(scal(n - 1, sub(bb, pad([F(1)], top))), P), top), mul(cc, pq, top))
    Hhat = sub(mul(sub(cc, X), pp, top), mul(add(cc, X), mm, top))
    claim = scal(2 * a if mut != "hhat" else a, X)
    p2 = a / (n + 1) if mut != "p2" else a / n
    check(f"n={n} a={a}: p_2 = m_2 = a/(n+1)", p[2] == p2 and m[2] == p2)
    check(f"n={n} a={a}: b_2 = 2 a^2/(n+1)", b[2] == 2 * a * a / (n + 1))
    check(f"n={n} a={a}: (c - X) p - (c + X) m = 2 a X to order {K}", Hhat == claim)
    check(f"n={n} a={a}: X((n-1)(b-1) - p^2 - m^2) + c (p^2 - m^2) = 0 to order {K}", all(x == 0 for x in Mhat))
    rho = float(rho0(n, a)) * (1e6 if mut == "rho" else 1)
    ok = all(
        abs(float(b[i])) * rho**i <= 2
        and abs(float(c[i])) * rho**i <= 2
        and abs(float(p[i])) * rho**i <= 1
        and abs(float(m[i])) * rho**i <= 1
        for i in range(K + 1)
    )
    check(f"n={n} a={a}: majorant bounds for rho = {rho:.3e}", ok)

# the radius of convergence by the ratio of late coefficients (information only; the Lean proves rho0 > 0)
n0, a0 = samples[0]
b, c, p, m = series[(n0, a0)]
rad = min(float(abs(c[i] / c[i + 2])) ** 0.5 for i in range(K - 8, K - 2) if c[i + 2] != 0) if any(c[K - 4:]) else None
print("estimated radius (ratio test on c):", rad, " rho0:", float(rho0(n0, a0)))

# (b), (c) -------------------------------------------------------------------------------------------------------
mp.mp.dps = 30


def curve(n, a, x):
    b, c, p, m = series[(n, a)]
    C = sum(mp.mpf(c[i].numerator) / c[i].denominator * mp.mpf(x) ** i for i in range(len(c)))
    P = sum(mp.mpf(p[i].numerator) / p[i].denominator * mp.mpf(x) ** i for i in range(len(p)))
    y = C / x
    chi = 1 - (y - 1) * P / mp.mpf(a.numerator) * mp.mpf(a.denominator)
    return y, chi


for n, a in samples[:4]:
    N = n / (2 * (1 - 2 * a * a))
    kap = 2 * N / n - 1 + (1 if mut == "kappa" else 0)
    x1 = mp.mpf(1) / 50
    y1, chi1 = curve(n, a, x1)
    if mut == "cone":
        chi1 = 1 / y1 + mp.mpf(1) / 100
    g1 = 2 * (y1 - 1) * chi1 - (1 - chi1) ** 2
    check(f"n={n} a={a}: start 1 < y, 0 < chi, y chi < 1, g > 0 at x = 1/50",
          y1 > 1 and chi1 > 0 and y1 * chi1 < 1 and g1 > 0)
    xs = mp.mpf(1) / 10**4
    ys, chis = curve(n, a, xs)
    check(f"n={n} a={a}: chi/x -> n/(n+1) at x = 1e-4", abs(chis / xs - mp.mpf(n.numerator) / (n.numerator + n.denominator)) < 1e-2)

    sgn = -1 if mut == "ode_sign" else 1

    def f(y, chi):
        return sgn * (-2 * float(N) * (1 - y * chi)) / (y * y - 1 + float(kap) * (y - chi) ** 2)

    # RK4 from y1 down to 1 + 1e-4 in steps in a variable that resolves the end point
    y = float(y1)
    chi = float(chi1)
    ok = True
    minG = 1e9
    steps = 200000
    yend = 1 + 1e-4
    h = (yend - y) / steps
    for _ in range(steps):
        k1 = f(y, chi)
        k2 = f(y + h / 2, chi + h * k1 / 2)
        k3 = f(y + h / 2, chi + h * k2 / 2)
        k4 = f(y + h, chi + h * k3)
        chi += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        y += h
        g = 2 * (y - 1) * chi - (1 - chi) ** 2
        minG = min(minG, g)
        if not (chi > 0 and y * chi < 1 and g > 0):
            ok = False
            break
    psi_end = 1 - chi
    check(f"n={n} a={a}: RK4 to y = 1 + 1e-4 in the cone with g > 0 (min g = {minG:.3e}), psi = {psi_end:.4f} <= sqrt(2w)",
          ok and 0 <= psi_end <= math.sqrt(2e-4) + 1e-9)
    # agreement of the series curve with the integrated curve between x2 and x1 (field against series)
    x2 = mp.mpf(1) / 30
    y2, chi2 = curve(n, a, x2)
    yy = float(y1)
    cc = float(curve(n, a, x1)[1])
    steps2 = 20000
    h2 = (float(y2) - yy) / steps2
    for _ in range(steps2):
        k1 = f(yy, cc)
        k2 = f(yy + h2 / 2, cc + h2 * k1 / 2)
        k3 = f(yy + h2 / 2, cc + h2 * k2 / 2)
        k4 = f(yy + h2, cc + h2 * k3)
        cc += h2 * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        yy += h2
    check(f"n={n} a={a}: series curve at x = 1/30 equals the ODE solution from x = 1/50 (|diff| = {abs(cc - float(chi2)):.2e})",
          abs(cc - float(chi2)) < 1e-6)

# (d) the divisors of the node -------------------------------------------------------------------------------------
def divisors(N, M):
    d1 = min(abs(2 * i + 2 * N * j - 2) / (i + j) for i in range(M + 1) for j in range(M + 1) if 2 <= i + j <= M)
    d2 = min(abs(2 * i + 2 * N * j - 2 * N) / (i + j) for i in range(M + 1) for j in range(M + 1) if 2 <= i + j <= M)
    return d1, d2


for N in ([3.0] if mut == "divisor" else [2.5, 3.3, 7.45, 1.2]):
    d0 = min(abs(N - round(N)), 0.5)
    d1, d2 = divisors(N, 120)
    check(f"N={N}: min (2i + 2Nj - 2)/(i + j) = {d1:.4f} >= 1, min (2i + 2Nj - 2N)/(i + j) = {d2:.4f} >= "
          f"min(1, d0/N) = {min(1, d0 / N):.4f}", d1 >= 1 - 1e-12 and d2 >= min(1, d0 / N) - 1e-12 and d2 > 1e-9)

# (e) the slow curve at the node -------------------------------------------------------------------------------------
def slow_series(n, N, K):
    kap = 2 * N / n - 1
    a = [F(0), N / (N - 1)]
    for j in range(2, K + 1):
        t = [a[i] + (1 if i == 1 else 0) for i in range(len(a))] + [F(0)]
        sq = mul(t, t, j)
        cub = sum(sq[mm] * F(j - mm + 1) * (a[j - mm + 1] if j - mm + 1 < len(a) else F(0)) for mm in range(2, j + 1))
        sign = 1 if mut == "slow" else -1
        R = (j - 1 + sign * 2 * N) * a[j - 1] + kap * cub
        a.append(R / (2 * (N - j)))
    return a


for n, N in [(F(3, 2), F(7, 2)), (F(5, 2), F(10, 3)), (F(2), F(5, 2))]:
    Kk = 40
    a = slow_series(n, N, Kk)
    # residual of (w (w + 2) + kappa (w + psi)^2) psi' - 2N ((1 + w) psi - w) to order Kk
    kap = 2 * N / n - 1
    top = Kk
    X = pad([F(0), F(1)], top)
    psi = pad(a, top)
    w_psi = add(X, psi)
    dpsi = dxd_plain(psi, top)
    lhs = mul(add(mul(X, add(X, pad([F(2)], top)), top), scal(kap, mul(w_psi, w_psi, top))), dpsi, top)
    rhs = scal(2 * N, sub(mul(add(pad([F(1)], top), X), psi, top), X))
    res = sub(lhs, rhs)
    check(f"n={n} N={N}: the slow series solves the plane system to order {Kk - 1}", all(x == 0 for x in res[:Kk]))
    ratios = [abs(float(a[j]) / float(a[j + 1])) for j in range(Kk - 6, Kk - 1) if a[j + 1] != 0]
    check(f"n={n} N={N}: ratio test radius > 0 (late |a_j/a_(j+1)| = {min(ratios):.3f})", min(ratios) > 1e-3)

# (f) a curve next to the slow curve: psi - psi0 = C w^N (1 + o(1))
n, N = F(3, 2), F(7, 2)
a = slow_series(n, N, 40)
kap_f = float(2 * N / n - 1)
Nf = float(N if mut != "dev_N" else N + 1)


def psi0(w):
    return sum(float(a[j]) * w**j for j in range(len(a)))


def Fld(w, psi):
    return 2 * float(N) * ((1 + w) * psi - w) / (w * (w + 2) + kap_f * (w + psi) ** 2)


w0 = 4e-3
c0 = 0.7
y = psi0(w0) + c0 * w0**float(N)
ws = [w0]
ys = [y]
steps = 20000
import math as _m
lw = [_m.log(w0) + (_m.log(1e-5) - _m.log(w0)) * i / steps for i in range(steps + 1)]
for i in range(steps):
    w1, w2 = _m.exp(lw[i]), _m.exp(lw[i + 1])
    h = w2 - w1
    k1 = Fld(w1, y)
    k2 = Fld(w1 + h / 2, y + h * k1 / 2)
    k3 = Fld(w1 + h / 2, y + h * k2 / 2)
    k4 = Fld(w2, y + h * k3)
    y += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    if i % 4000 == 3999:
        ws.append(w2)
        ys.append(y)
ratios = [(ys[i] - psi0(ws[i])) / ws[i] ** Nf for i in range(len(ws))]
print("r(w) = (psi - psi0)/w^N at w =", [f"{w:.1e}" for w in ws], "->", [f"{r:.4f}" for r in ratios])
dd = [abs(ratios[i + 1] - ratios[i]) for i in range(len(ratios) - 1)]
check("the deviation psi - psi0 over w^N converges (successive differences shrink by 2 at each step, first four)",
      all(dd[i + 1] < 0.5 * dd[i] for i in range(3)) and abs(ratios[3]) > 0.1)

print("exit", 1 if bad else 0)
sys.exit(1 if bad else 0)
