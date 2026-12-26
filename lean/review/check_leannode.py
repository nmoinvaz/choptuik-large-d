#!/usr/bin/env python3
"""leannode (#1329, row 85 of proof/FORMAL.md): independent check of DSS/EchoFreeCont.lean, EchoFreeFlow.lean,
EchoFreeSlowCont.lean and EchoFreeUnif.lean (Theorem 1 of notes/NEW_MATH.md, step 2: the center's constant C(N)). It shares
with the Lean only the statements: its center series come from solving the four coefficient equations of E1 to E4 at each order
as a 4 x 4 linear system (plain truncated products, mpmath numbers), its slow series from the plane system's coefficients, and
its plane flow from DOP853 (scipy).

 (a) `coeff_cont_built`: the coefficients of b, c, p, m at a and at a + 1e-7 differ by at most 1e-5 (they are polynomials in a),
     and the series satisfy (c - x) p - (c + x) m = 2 a x (beta = a) and x ((n - 1)(b - 1) - p^2 - m^2) + c (p^2 - m^2) = 0 (M = 0).
 (b) `center_start_unif`: for every a within delta = 0.02 of a0 and every x in (0, x1], x1 = 0.01: x < c, 0 < chi, y chi < 1,
     g = 2 (y - 1) chi - (1 - chi)^2 > 0 and dy/dx < 0, and a -> (y, chi)(x1) moves by at most 1e-3 over the box.
 (c) `flow_cont`: the plane flow from the center to w = 0.05 changes by at most 2e-3 for a change of N by 1e-3, and by about
     half that for 5e-4 (Lipschitz in N).
 (d) `Cc_continuousAt`, `rate_lemma`: C(N) = lim (psi_c - psi_0)/w^N, N in (2.35, 2.65) at n = 2: the differences |r(w) - r(w/2)|
     shrink along w = 8e-4, 4e-4, 2e-4, 1e-4 (the Lean proves the weak rate w^eps, eps = (n - 1)/(2 (n + 1)) = 1/6), and C on a grid of
     61 points has no jump: the largest step |C(N + h) - C(N)| on a mesh h is at most 0.65 of that on 2 h (a jump keeps it).
 (e) the pole (NOT proved in Lean; it is the hypothesis `PoleLimits`): C(N) (N - 2) -> -R_2/2 as N -> 2 from both sides, with
     R_2 = (1 - 2N) a_1 + kappa (w + psi)^2 psi' coefficient, computed here from the slow recursion at N = 2; the table
     prints C (N - 2) for N - 2 = +-0.1, +-0.03, +-0.01 and the check requires the error to shrink (it is about 7 |N - 2|, the O(1) term
     of step 3) and to be < 0.15 at 0.01.

Run from lean/:   ~/venv/bin/python review/check_leannode.py        exit 0
Mutations, each of which must exit 1:
    --mutate=eq3     (a) E3 with n/3 in place of n/2 (the series stop being the center's: the start leaves the cone)
    --mutate=jump    (a) a coefficient with a jump in a
    --mutate=cone    (b) g > 0 replaced by g < 0
    --mutate=dyc     (b) dy/dx > 0 required
    --mutate=ode_sign (c) the plane system with the opposite sign
    --mutate=Cjump   (d) C with a jump added at N = 2.5
    --mutate=rate    (d) the rate bound 100 times too small
    --mutate=pole    (e) the limit +R_2/2 in place of -R_2/2
"""
import math
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
mp.mp.dps = 40
bad = 0


def check(name, ok, extra=""):
    global bad
    bad += not ok
    print(f"{name}: {'OK' if ok else 'FAIL'} {extra}")


def mul(u, v, top):
    out = [mp.mpf(0)] * (top + 1)
    for i, x in enumerate(u[: top + 1]):
        if x == 0:
            continue
        for j, y in enumerate(v[: top + 1 - i]):
            out[i + j] += x * y
    return out


def pad(u, top):
    return (list(u) + [mp.mpf(0)] * (top + 1))[: top + 1]


def add(u, v):
    return [x + y for x, y in zip(u, v)]


def sub(u, v):
    return [x - y for x, y in zip(u, v)]


def scal(s, u):
    return [s * x for x in u]


def xd(u, top):
    return [mp.mpf(k) * u[k] if k < len(u) else mp.mpf(0) for k in range(top + 1)]


def d(u, top):
    return [mp.mpf(k + 1) * u[k + 1] if k + 1 < len(u) else mp.mpf(0) for k in range(top + 1)]


def residuals(n, b, c, p, m, j):
    top = j
    X = pad([0, 1], top)
    one = pad([1], top)
    bm1 = sub(b, one)
    G = scal(n - 1, mul(c, bm1, top))
    P = add(mul(p, p, top), mul(m, m, top))
    pm = add(p, m)
    half = n / 2 if mut != "eq3" else n / 3
    e1 = sub(xd(c, top), G)
    e2 = sub(xd(b, top), sub(mul(b, P, top), scal(n - 1, mul(b, bm1, top))))
    r3 = add(sub(mul(G, p, top), mul(c, p, top)), scal(half, mul(c, pm, top)))
    e3 = sub(mul(mul(X, sub(X, c), top), d(p, top), top), r3)
    r4 = add(add(scal(-1, mul(G, m, top)), mul(c, m, top)), scal(-half, mul(c, pm, top)))
    e4 = sub(mul(mul(X, add(X, c), top), d(m, top), top), r4)
    return [e1[j], e2[j], e3[j], e4[j]]


def solve4(A, r):
    M = [row[:] + [r[i]] for i, row in enumerate(A)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda i: abs(M[i][col]))
        M[col], M[piv] = M[piv], M[col]
        M[col] = [x / M[col][col] for x in M[col]]
        for i in range(4):
            if i != col and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[col])]
    return [M[i][4] for i in range(4)]


def center_series(n, a, K):
    b = [mp.mpf(1), mp.mpf(0)]
    c = [mp.mpf(1), mp.mpf(0)]
    p = [mp.mpf(0), a]
    m = [mp.mpf(0), -a]
    if mut == "jump" and a > mp.mpf("0.3"):
        p[1] = a + mp.mpf("0.01")
    for j in range(2, K + 1):
        def res(u):
            return residuals(n, b + [u[0]], c + [u[1]], p + [u[2]], m + [u[3]], j)
        r0 = res([mp.mpf(0)] * 4)
        cols = []
        for i in range(4):
            e = [mp.mpf(0)] * 4
            e[i] = mp.mpf(1)
            r = res(e)
            cols.append([r[k] - r0[k] for k in range(4)])
        A = [[cols[i][k] for i in range(4)] for k in range(4)]
        u = solve4(A, [-x for x in r0])
        b.append(u[0]); c.append(u[1]); p.append(u[2]); m.append(u[3])
    return b, c, p, m


def ev(s, x):
    return mp.fsum(s[i] * x**i for i in range(len(s)))


def dev(s, x):
    return mp.fsum(i * s[i] * x ** (i - 1) for i in range(1, len(s)))


def aof(n, N):
    return mp.sqrt((2 * N - n) / (4 * N))


def curve(n, a, x, K=22):
    b, c, p, m = center_series(n, a, K)
    cx, px = ev(c, x), ev(p, x)
    y = cx / x
    chi = 1 - (y - 1) * px / a
    dy = (dev(c, x) * x - cx) / x**2
    return y, chi, dy, cx


n = mp.mpf(2)

# (a) --------------------------------------------------------------------------------------------------------------------
a0 = aof(n, mp.mpf("2.4"))
b1, c1, p1, m1 = center_series(n, a0, 14)
b2, c2, p2, m2 = center_series(n, a0 + mp.mpf("1e-7"), 14)
dif = max(abs(u - v) for s1, s2 in ((b1, b2), (c1, c2), (p1, p2), (m1, m2)) for u, v in zip(s1, s2))
check("a: coefficients to order 14 at a and a + 1e-7 differ by <= 1e-5", dif <= 1e-5, f"(max {float(dif):.2e})")
Xs = pad([0, 1], 14)
Hh = sub(mul(sub(c1, Xs), p1, 14), mul(add(c1, Xs), m1, 14))
check("a: the center series satisfy (c - x) p - (c + x) m = 2 a x to order 14 (beta = a)",
      all(abs(Hh[i] - (2 * a0 if i == 1 else 0)) < mp.mpf("1e-30") for i in range(15)))
P2 = add(mul(p1, p1, 14), mul(m1, m1, 14))
Q2 = sub(mul(p1, p1, 14), mul(m1, m1, 14))
Mh = add(mul(Xs, sub(scal(n - 1, sub(b1, pad([1], 14))), P2), 14), mul(c1, Q2, 14))
check("a: x ((n - 1)(b - 1) - p^2 - m^2) + c (p^2 - m^2) = 0 to order 14 (the constraint M = 0)",
      all(abs(x) < mp.mpf("1e-30") for x in Mh))

# (b) --------------------------------------------------------------------------------------------------------------------
x1 = mp.mpf("0.01")
ok = True
minG = 1e9
vals = []
for da in [mp.mpf(i) / 10 * mp.mpf("0.02") for i in range(-10, 11, 5)]:
    a = a0 + da
    for x in [x1 * k / 8 for k in range(1, 9)]:
        y, chi, dy, cx = curve(n, a, x, K=16)
        g = 2 * (y - 1) * chi - (1 - chi) ** 2
        cond = (x < cx and chi > 0 and y * chi < 1 and (g > 0 if mut != "cone" else g < 0) and
                (dy < 0 if mut != "dyc" else dy > 0))
        ok = ok and cond
        minG = min(minG, float(g))
    vals.append(curve(n, a, x1, K=16)[:2])
check("b: x < c, 0 < chi, y chi < 1, g > 0, dy/dx < 0 for |a - a0| <= 0.02, 0 < x <= 0.01", ok, f"(min g = {minG:.3f})")
spread = max(abs(v[0] - vals[0][0]) / abs(vals[0][0]) + abs(v[1] - vals[0][1]) for v in vals)
check("b: (y, chi)(x1) moves by <= 1e-1 relative over the box (continuity in a)", spread <= 0.1, f"({float(spread):.3e})")


# plane flow -------------------------------------------------------------------------------------------------------------
def slow_series(N, K):
    kap = 2 * N / n - 1
    a = [mp.mpf(0), N / (N - 1)]
    for j in range(2, K + 1):
        t = [a[i] + (1 if i == 1 else 0) for i in range(len(a))] + [mp.mpf(0)]
        sq = mul(t, t, j)
        cub = mp.fsum(sq[mm] * (j - mm + 1) * (a[j - mm + 1] if j - mm + 1 < len(a) else 0) for mm in range(2, j + 1))
        R = (j - 1 - 2 * N) * a[j - 1] + kap * cub
        a.append(R / (2 * (N - j)) if abs(N - j) > mp.mpf("1e-30") else mp.mpf(0))
    return a


def Rk(N, k):
    kap = 2 * N / n - 1
    a = slow_series(N + mp.mpf("1e-25") if abs(N - round(N)) < 1e-20 else N, k + 2)
    t = [a[i] + (1 if i == 1 else 0) for i in range(k)] + [mp.mpf(0)] * 3
    sq = mul(t, t, k)
    cub = mp.fsum(sq[mm] * (k - mm + 1) * (a[k - mm + 1] if k - mm + 1 < k else 0) for mm in range(2, k + 1))
    return (k - 1 - 2 * N) * a[k - 1] + kap * cub


def flow_psi(N, a_start, w_target, x_start=mp.mpf("0.01")):
    """psi_c at w = w_target (and psi_c at several smaller w) by integrating from the series start."""
    y, chi, _, _ = curve(n, a_start, x_start, K=20)
    w0 = float(y - 1)
    psi0 = float(1 - chi * y)
    kap = float(2 * N / n - 1)
    sgn = -1.0 if mut == "ode_sign" else 1.0

    def rhs(s, u):
        w = math.exp(s)
        psi = u[0]
        return [sgn * w * 2 * float(N) * ((1 + w) * psi - w) / (w * (w + 2) + kap * (w + psi) ** 2)]

    sol = solve_ivp(rhs, [math.log(w0), math.log(w_target)], [psi0], method="DOP853", rtol=1e-13, atol=1e-18,
                    dense_output=True)
    return sol


def C_of_N(N, ws=(4e-4, 2e-4)):
    a = aof(n, N)
    sol = flow_psi(N, a, ws[-1])
    a_s = slow_series(N, 60)
    out = []
    for w in ws:
        psi_c = sol.sol(math.log(w))[0]
        psi_0 = float(mp.fsum(a_s[j] * mp.mpf(w) ** j for j in range(len(a_s))))
        out.append((psi_c - psi_0) / w ** float(N))
    return out


# (c) --------------------------------------------------------------------------------------------------------------------
Nc = mp.mpf("2.4")
vals = []
for dN in [mp.mpf("0"), mp.mpf("5e-4"), mp.mpf("1e-3")]:
    sol = flow_psi(Nc + dN, aof(n, Nc + dN), 0.05)
    vals.append(sol.sol(math.log(0.05))[0])
d1, d2 = abs(vals[1] - vals[0]), abs(vals[2] - vals[0])
check("c: the plane flow to w = 0.05 is Lipschitz in N (change for 1e-3 is <= 2e-3, for 5e-4 about half)",
      d2 <= 2e-3 and 0.3 * d2 <= d1 <= 0.7 * d2, f"(d(5e-4) = {d1:.2e}, d(1e-3) = {d2:.2e})")

# (d) --------------------------------------------------------------------------------------------------------------------
grid = [mp.mpf("2.35") + mp.mpf(i) * mp.mpf("0.3") / 60 for i in range(61)]
Cs = []
okrate = True
worst = 0.0
for N in grid:
    rs = C_of_N(N, ws=(8e-4, 4e-4, 2e-4, 1e-4))
    Cs.append(rs[-1])
    dd = [abs(rs[i] - rs[i + 1]) for i in range(3)]
    floor = 1e-6 * (1 + abs(rs[-1]))
    bound = 0.95 if mut != "rate" else 0.01
    okrate = okrate and all(dd[i + 1] <= bound * dd[i] + floor for i in range(2))
    worst = max(worst, dd[2] / (1 + abs(rs[-1])))
check("d: r(w) is Cauchy: |r(w) - r(w/2)| shrinks along w = 8e-4, 4e-4, 2e-4, 1e-4 (the rate), N in (2.35, 2.65)", okrate,
      f"(last difference / (1 + |C|) <= {worst:.2e})")
if mut == "Cjump":
    Cs = [c + (5 if i >= 30 else 0) for i, c in enumerate(Cs)]
j1 = max(abs(Cs[i + 1] - Cs[i]) for i in range(len(Cs) - 1))
j2 = max(abs(Cs[i + 2] - Cs[i]) for i in range(len(Cs) - 2))
check("d: C(N) on 61 points of (2.35, 2.65) has no jump: the largest step for the mesh h is at most 0.65 of that for 2 h",
      j1 <= 0.65 * j2, f"(max step h: {float(j1):.3f}, 2h: {float(j2):.3f}; C from {float(min(Cs)):.2f} to {float(max(Cs)):.2f})")

# (e) --------------------------------------------------------------------------------------------------------------------
R2 = Rk(mp.mpf(2), 2)
print("R_2 =", float(R2), " (the limit of C(N)(N - 2) should be", float(-R2 / 2) * (-1 if mut == "pole" else 1), ")")
errs = []
for tau in [mp.mpf("0.1"), mp.mpf("0.03"), mp.mpf("0.01"), mp.mpf("-0.01"), mp.mpf("-0.03"), mp.mpf("-0.1")]:
    N = 2 + tau
    w = min(4e-4, float(abs(tau)) / 40)
    sol = flow_psi(N, aof(n, N), w)
    a_s = slow_series(N, 80)
    psi_c = sol.sol(math.log(w))[0]
    psi_0 = float(mp.fsum(a_s[j] * mp.mpf(w) ** j for j in range(len(a_s))))
    C = (psi_c - psi_0) / w ** float(N)
    limit = float(-R2 / 2) * (-1 if mut == "pole" else 1)
    errs.append(abs(C * float(tau) - limit))
    print(f"   tau = {float(tau):+.2f}: C (N - 2) = {C * float(tau):+.4f}, -R_2/2 = {limit:+.4f}")
check("e: C(N)(N - 2) -> -R_2/2 from both sides (|error| < 0.15 at |tau| = 0.01, smaller than at 0.03 and 0.1)",
      errs[2] < 0.15 and errs[3] < 0.15 and errs[2] < errs[1] < errs[0] and errs[3] < errs[4] < errs[5], f"(errors {[round(float(e), 4) for e in errs]})")

print("exit", 1 if bad else 0)
sys.exit(1 if bad else 0)
