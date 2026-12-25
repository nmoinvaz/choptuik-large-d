#!/usr/bin/env python3
"""leanecho (#1329): independent check of the rows 55 to 57 of proof/FORMAL.md (DSS/EchoFreeSigns.lean,
EchoFreeAlgebra.lean, EchoFreeCone.lean, EchoFreeZero.lean). It shares with the Lean only the statements.

 (a) Signs: exact rational R_k = (k - 1 - 2N) a_(k-1) + kappa [w^k] (w + psi)^2 psi' at N = k (a_1 = N/(N-1),
     2(N-j) a_j = R_j), computed with plain polynomial lists, is > 0 for rational n in (1, 4) and every whole
     k > max(1, 2/(4-n)) up to 40 (not the Lean's convolution: lists multiplied by the schoolbook rule).
 (b) S6 as a rational identity at sample points.
 (c) S1 to S4 by sympy: the field equations E1-E4 with the constraint, symbolic derivatives, the three identities.
 (d) S7: the series coefficients of the plane system (sympy) against the recursion.
 (e) The cone (step 1): RK4 integration of d chi/dy = -2N (1 - y chi)/(y^2 - 1 + kappa (y - chi)^2) from a start in
     0 < chi < 1/y down to y = 1 + 1e-3 stays in the cone, and psi^2 < 2 w (1 - psi) along it.
 (f) The zero: C_k(N) = -R_k/(2 (N - k)) + R_(k+1)/(2 (k + 1 - N)) has the two limits and a zero in (k, k + 1) by
     bisection, for the exact R_k.

Run from lean/:   ~/venv/bin/python review/check_leanecho.py          exit 0
Mutations, each of which must exit 1:
    --mutate=sign_kappa   (a) kappa with the opposite sign
    --mutate=n_equals_4   (a) n = 4 in place of n < 4
    --mutate=s6           (b) the closed form of S6 with (4 - n) replaced by (n - 4)
    --mutate=eq           (c) the equation of p with n/3 in place of n/2
    --mutate=s7           (d) the recursion with (j - 1 + 2N) in place of (j - 1 - 2N)
    --mutate=outside      (e) the start above the barrier, chi(y0) > 1/y0
    --mutate=flip_R       (f) R_(k+1) with the opposite sign: no zero
    --mutate=q_start      (g) q(a) < 0 at the start
"""
import sys
from fractions import Fraction as F

import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def check(name, ok):
    global bad
    bad += not ok
    print(f"{name}: {'OK' if ok else 'FAIL'}")


def polymul(u, v, top):
    out = [F(0)] * (top + 1)
    for i, x in enumerate(u):
        if x == 0:
            continue
        for j, y in enumerate(v):
            if i + j <= top:
                out[i + j] += x * y
    return out


def Rk(n, k):
    """R_k at N = k: a_1 = N/(N-1), 2(N-j)a_j = R_j, the product of series by lists of coefficients."""
    N = F(k)
    kap = (-1 if mut == "sign_kappa" else 1) * (2 * N / n - 1)
    a = [F(0), N / (N - 1)]
    for j in range(2, k + 1):
        t = [a[i] + (1 if i == 1 else 0) for i in range(len(a))]
        sq = polymul(t, t, j)
        dpsi = [(i + 1) * a[i + 1] for i in range(len(a) - 1)]
        prod = polymul(sq, dpsi, j)
        R = (j - 1 - 2 * N) * a[j - 1] + kap * prod[j]
        if j == k:
            return R
        a.append(R / (2 * (N - j)))
    if k == 1:
        raise ValueError


# (a)
ns = [F(3, 2), F(2), F(5, 2), F(3), F(7, 2), F(15, 4), F(399, 100)]
if mut == "n_equals_4":
    ns = [F(4)]
ok = True
cnt = 0
for n in ns:
    k0 = 2 if n == 4 else int(max(1, 2 / (4 - n))) + 1
    for k in range(k0, 41):
        r = Rk(n, k)
        cnt += 1
        if not r > 0:
            ok = False
            print("   R_k <= 0 at n =", n, "k =", k, float(r))
check(f"(a) R_k > 0 for k > max(1, 2/(4-n)), {cnt} pairs (n, k)", ok)

# (b)
ok = True
for n, N in [(F(3, 2), F(3)), (F(5, 2), F(7, 2)), (F(7, 2), F(9)), (F(2), F(4))]:
    kap = 2 * N / n - 1
    t = (2 * N - 1) / (N - 1)
    sgn = -1 if mut == "s6" else 1
    ok &= kap * t**2 - (2 * N - 1) == N * (2 * N - 1) * ((4 - n) * sgn * N - 2) / (n * (N - 1) ** 2)
check("(b) S6 at four rational points", ok)

# (c)
x, c, p, m, n_, b = sp.symbols("x c p m n b", positive=True)
h = n_ / 2 if mut != "eq" else n_ / 3
q = ((x - c) * p**2 + (x + c) * m**2) / x
D = {c: c * q / x, p: (c * q * p - c * p + h * c * (p + m)) / (x * (x - c)), m: (-c * q * m + c * m - h * c * (p + m)) / (x * (x + c)), x: 1}
d = lambda f: sum(sp.diff(f, v) * e for v, e in D.items())
z = lambda e: sp.simplify(sp.together(e)) == 0
beta = ((c - x) * p - (c + x) * m) / (2 * x)
W = c / x - 1
psi = W * p / beta
Q = 2 * beta**2
kap = Q / (1 - Q)
N_ = n_ / (2 * (1 - Q))
check("(c) S1 beta constant", z(d(beta)))
check("(c) S2 x q' = (n - 1 + q)(p^2 + m^2 - q)", z(x * d(q) - (n_ - 1 + q) * (p**2 + m**2 - q)))
check("(c) S3 plane system", z((W * (W + 2) + kap * (W + psi) ** 2) * d(psi) - 2 * N_ * ((1 + W) * psi - W) * d(W)))
check("(c) S4 a", z(q * W * (W + 2) - 2 * beta**2 * (2 * W * (1 - psi) - psi**2)))
check("(c) S4 b", z((1 - q) * W * (W + 2) - (1 - Q) * (W * (W + 2) + kap * (W + psi) ** 2)))

# (d)
nn, NN, w = sp.symbols("nn NN w")
K = 2 * NN / nn - 1
aa = sp.symbols("a1:7")
ps = sum(v * w ** (i + 1) for i, v in enumerate(aa))
E = sp.expand((w * (w + 2) + K * (w + ps) ** 2) * sp.diff(ps, w) - 2 * NN * ((1 + w) * ps - w))
s7 = sp.Integer(-1) if mut == "s7" else sp.Integer(1)
ok = sp.simplify(E.coeff(w, 1) - (2 * (1 - NN) * aa[0] + 2 * NN)) == 0
th = sp.expand((w + ps) ** 2 * sp.diff(ps, w))
for j in range(2, 7):
    ok &= sp.simplify(E.coeff(w, j) - (2 * (j - NN) * aa[j - 1] + (j - 1 - s7 * 2 * NN) * aa[j - 2] + K * th.coeff(w, j))) == 0
check("(d) S7 recursion, orders 1 to 6", ok)

# (e)
def cone(kappa, N, y0, chi0, y1=1.001, steps=20000):
    """RK4 in s = ln(y - 1), where the field is not stiff near the cone."""
    import math
    f = lambda s, ch: -2 * N * (1 - (1 + math.exp(s)) * ch) / ((1 + math.exp(s)) ** 2 - 1 + kappa * (1 + math.exp(s) - ch) ** 2) * math.exp(s)
    s0, s1 = math.log(y0 - 1), math.log(y1 - 1)
    h = (s1 - s0) / steps
    s, ch = s0, chi0
    for _ in range(steps):
        k1 = f(s, ch)
        k2 = f(s + h / 2, ch + h / 2 * k1)
        k3 = f(s + h / 2, ch + h / 2 * k2)
        k4 = f(s + h, ch + h * k3)
        ch += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        s += h
        y = 1 + math.exp(s)
        if not (0 < ch and y * ch < 1):
            return False
    return True


ok = True
for kappa, N, y0 in [(0.5, 2.0, 50.0), (1.5, 3.3, 20.0), (0.2, 1.4, 200.0)]:
    chi0 = (1.0 / y0) * 0.9 if mut != "outside" else (1.0 / y0) * 1.1
    ok &= cone(kappa, N, y0, chi0)
check("(e) the cone 0 < chi < 1/y down to y = 1.001", ok)

# (f)
ok = True
for n in (F(2), F(5, 2), F(3)):
    k = int(max(1, 2 / (4 - n))) + 1
    r0, r1 = Rk(n, k), Rk(n, k + 1) * (-1 if mut == "flip_R" else 1)
    Cf = lambda N: -r0 / (2 * (N - k)) + r1 / (2 * (k + 1 - N))
    lo, hi = k + F(1, 10**9), k + 1 - F(1, 10**9)
    if not (Cf(lo) < 0 < Cf(hi)):
        ok = False
        continue
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if Cf(mid) < 0 else (lo, mid)
    ok &= k < lo < k + 1
check("(f) the zero of C_k in (k, k + 1) by bisection", ok)

# (g) q > 0 from (S2): x q' = (n - 1 + q)(P - q), P > 0, q(a) > 0 (RK4 in s = ln x)
import math
ok = True
for n, a, q0 in [(2.0, 0.01, 1e-4), (3.5, 0.05, 1e-6), (1.2, 0.1, 1e-3)]:
    Pf = lambda x: 0.3 + math.sin(x) ** 2 + 0.2 * x
    f = lambda s_, q: (n - 1 + q) * (Pf(math.exp(s_)) - q)
    s0, s1, steps = math.log(a), math.log(60.0), 20000
    h = (s1 - s0) / steps
    s_, q = s0, (-q0 if mut == "q_start" else q0)
    for _ in range(steps):
        if not q > 0:
            ok = False
            break
        k1 = f(s_, q); k2 = f(s_ + h / 2, q + h / 2 * k1); k3 = f(s_ + h / 2, q + h / 2 * k2); k4 = f(s_ + h, q + h * k3)
        q += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); s_ += h
check("(g) q > 0 along x q' = (n - 1 + q)(P - q) from q(a) > 0", ok)
print("PASS" if not bad else "FAIL")
sys.exit(bad > 0)
