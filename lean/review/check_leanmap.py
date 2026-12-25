#!/usr/bin/env python3
"""#1329 (leanmap, rows 61 to 63): a check of the map F of proof/A_all.md §2, §3 and §6 that shares only the statements
with lean/DSS (NKAlgebra .. NKFinal). Pure Python (complex floats), no Lean, no numpy.

The model is the algebra of §2 cut at the power J and at the harmonic M (a series is a list of lists a[j][m+M]). On
it the script builds F(Y, ω; e) as the note writes it (E the fixed point of Φ by iteration, c = exp(½∫E), W = cY,
Z = B(ω)W, F = (Y − A_e(ω)(cZ), Y_{0,1} + Y_{0,−1})), and checks

  deriv    F′(x)h of the note's formula (the chain rule of `dFgen`, d from the linearized equation of §6) against central
           differences of F, for e = 0 and for e = 1/198;
  volterra Φ(E) − Φ(E′) vanishes below the power n + 1 when E − E′ vanishes below n (`Van.Phi_sub`);
  bounds   |(1+ea)/(a+iμω)| ≤ 1+e for real ω, |a/(a+iμω)| ≤ Kc(ω) = 2 + 2|Im ω|/|Re ω| for complex ω (`norm_rrf_le`);
  parity   F maps series with odd harmonics only to series with odd harmonics only (`parityPres`);
  submult  ‖fg‖ ≤ ‖f‖‖g‖ for the weight ρ^j (1+|μ|)^k (`norm_mul_le'`);
  sigma    σ (the sign (−1)^μ) is multiplicative on series whose product is not cut (`sigma_mul`);
  lemma1   at a point (u, θ) the sums of the series satisfy (c) (1+2e₁)E + 2e₁ u ∂_u E = P + e₁ u E (P − E) and
           (d) 2u ∂_u c = c u E (`lemma1`, `hasDerivAt_ev_integ`), and are 2π-periodic in θ (`evT_period`).

    python3 review/check_leanmap.py                 exit 0
    python3 review/check_leanmap.py --mutate=NAME   exit 1, for each NAME in
                                                    dc omega d B volterra bounds parity submult sigma lemma1
"""
import cmath
import math
import random
import sys

J, M = 8, 7
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
random.seed(1329)


def zero():
    return [[0j] * (2 * M + 1) for _ in range(J + 1)]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def sub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scal(c, a):
    return [[c * x for x in r] for r in a]


def mul(a, b):
    out = zero()
    for i in range(J + 1):
        for k in range(J + 1 - i):
            for p in range(2 * M + 1):
                x = a[i][p]
                if x == 0:
                    continue
                for q in range(2 * M + 1):
                    m = p + q - M
                    if 0 <= m <= 2 * M and b[k][q] != 0:
                        out[i + k][m] += x * b[k][q]
    return out


def U(a):
    out = zero()
    for j in range(J):
        out[j + 1] = list(a[j])
    return out


def integ(a):
    out = zero()
    for j in range(J):
        out[j + 1] = [x / (j + 1) for x in a[j]]
    return out


def mu(m):
    return m - M


def Bop(w, a):
    out = zero()
    for j in range(J):
        for m in range(2 * M + 1):
            c = 2 * (j + 1) / (2 * j + 2 + 1j * mu(m) * w)
            if MUT == "B":
                c = 2 * j / (2 * j + 2 + 1j * mu(m) * w) if j else 0
            out[j][m] = c * a[j + 1][m]
    return out


def dBop(w, a):
    out = zero()
    for j in range(J):
        for m in range(2 * M + 1):
            out[j][m] = -2 * (j + 1) * 1j * mu(m) / (2 * j + 2 + 1j * mu(m) * w) ** 2 * a[j + 1][m]
    return out


def Aop(e, w, a):
    out = zero()
    for j in range(J + 1):
        for m in range(2 * M + 1):
            out[j][m] = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * mu(m) * w) * a[j][m]
    return out


def dAop(e, w, a):
    out = zero()
    s = -1 if MUT == "omega" else 1
    for j in range(J + 1):
        for m in range(2 * M + 1):
            out[j][m] = -s * (1 + e * (2 * j + 1)) * 1j * mu(m) / (2 * j + 1 + 1j * mu(m) * w) ** 2 * a[j][m]
    return out


def Hop(e, a):
    e1 = e / (1 - e)
    return [[x / (1 + e1 * (2 * j + 2)) for x in r] for j, r in enumerate(a)]


def expo(a):
    out, term = zero(), zero()
    out[0][M] = term[0][M] = 1
    for n in range(1, 30):
        term = scal(1 / n, mul(term, a))
        out = add(out, term)
    return out


def fields(e, w, Y, E):
    c = expo(scal(0.5, integ(E)))
    W = mul(c, Y)
    Z = Bop(w, W)
    P = scal(0.5, add(mul(Y, Y), scal(e, U(mul(Z, Z)))))
    return c, W, Z, P


def Phi(e, w, Y, E):
    c, W, Z, P = fields(e, w, Y, E)
    e1 = e / (1 - e)
    Uterm = U(mul(E, sub(P, E))) if MUT != "volterra" else mul(E, sub(P, E))
    return Hop(e, add(P, scal(e1, Uterm)))


def Efix(e, w, Y):
    E = zero()
    for _ in range(J + 3):
        E = Phi(e, w, Y, E)
    return E


def Fmap(e, w, Y):
    E = Efix(e, w, Y)
    c, W, Z, P = fields(e, w, Y, E)
    G = mul(c, Z)
    return sub(Y, Aop(e, w, G)), Y[0][M + 1] + Y[0][M - 1]


def dF(e, w, Y, h1, hw):
    E = Efix(e, w, Y)
    c, W, Z, P = fields(e, w, Y, E)
    G = mul(c, Z)
    e1 = e / (1 - e)
    Y1 = mul(add(zero_one(), scal(e1, U(E))), Y)
    Z1 = scal(e, U(mul(add(zero_one(), scal(e1, U(E))), Z)))
    R1 = scal(e1, U(sub(P, scal(2, E))))
    d = zero()
    for _ in range(J + 3):
        if MUT == "d":
            break
        Id = scal(0.5, integ(d))
        dZ = add(Bop(w, add(mul(W, Id), mul(c, h1))), scal(hw, dBop(w, W)))
        d = Hop(e, add(add(mul(Y1, h1), mul(Z1, dZ)), mul(R1, d)))
        if e == 0:
            d = mul(Y, h1)
    if e == 0 and MUT != "d":
        d = mul(Y, h1)
    dc = mul(c, scal(0.5, integ(d)))
    if MUT == "dc":
        dc = zero()
    dW = add(mul(dc, Y), mul(c, h1))
    dZ = add(Bop(w, dW), scal(hw, dBop(w, W)))
    dG = add(mul(dc, Z), mul(c, dZ))
    first = sub(h1, add(Aop(e, w, dG), scal(hw, dAop(e, w, G))))
    return first, h1[0][M + 1] + h1[0][M - 1]


def zero_one():
    o = zero()
    o[0][M] = 1
    return o


def rand_odd(scale):
    a = zero()
    for j in range(3):
        for m in range(2 * M + 1):
            if mu(m) % 2 and abs(mu(m)) <= 3:
                a[j][m] = scale * complex(random.uniform(-1, 1), random.uniform(-1, 1))
    return a


def maxdiff(a, b):
    return max(abs(x - y) for r, s in zip(a, b) for x, y in zip(r, s))


fails = []


def check(name, ok, detail=""):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        fails.append(name)


# deriv
for e in (0.0, 1 / 198):
    w = 3.8 + 0.0j
    Y, h1 = rand_odd(0.05), rand_odd(0.05)
    hw = 0.3 + 0.2j
    t = 1e-5
    Fp = Fmap(e, w + t * hw, add(Y, scal(t, h1)))
    Fm = Fmap(e, w - t * hw, sub(Y, scal(t, h1)))
    fd1 = scal(1 / (2 * t), sub(Fp[0], Fm[0]))
    fd2 = (Fp[1] - Fm[1]) / (2 * t)
    f1, f2 = dF(e, w, Y, h1, hw)
    err = max(maxdiff(fd1, f1), abs(fd2 - f2))
    check(f"deriv e={e:.5f}", err < 1e-6, f"max error {err:.2e}")

# volterra
w, e = 3.8 + 0j, 1 / 198
for n in (1, 2, 3):
    Y = rand_odd(0.05)
    Ea = zero()
    Eb = zero()
    for j in range(n, 6):
        for m in range(2 * M + 1):
            Ea[j][m] = random.uniform(-0.1, 0.1)
            Eb[j][m] = random.uniform(-0.1, 0.1)
    D = sub(Phi(e, w, Y, Ea), Phi(e, w, Y, Eb))
    low = max((abs(x) for j in range(n + 1) for x in D[j]), default=0)
    check(f"volterra n={n}", low < 1e-12, f"order {n + 1} part {low:.1e}")

# bounds
worst, worstK = 0.0, 0.0
for wr in (0.5, 1.0, 3.82, 7.0):
    for e in (0.0, 1 / 198):
        for j in range(0, 80):
            a = 2 * j + 1
            for m in range(-400, 401, 3):
                worst = max(worst, abs((1 + e * a) / (a + 1j * m * wr)) / (1 + e))
for wc in (3.8 + 0.3j, 2.0 - 1.1j, 0.7 + 2.5j):
    K = 2 + 2 * abs(wc.imag) / abs(wc.real)
    if MUT == "bounds":
        K /= 3
    for j in range(0, 60):
        a = 2 * j + 1
        for m in range(-600, 601, 2):
            worstK = max(worstK, abs(a / (a + 1j * m * wc)) / K)
check("bounds real omega", worst <= 1 + 1e-12, f"max ratio {worst:.6f}")
check("bounds complex omega", worstK <= 1 + 1e-12, f"max ratio {worstK:.4f}")

# parity
w, e = 3.8 + 0j, 1 / 198
Y = rand_odd(0.05)
if MUT == "parity":
    Y[0][M] = 0.04
F1, _ = Fmap(e, w, Y)
ev = max(abs(F1[j][m]) for j in range(J + 1) for m in range(2 * M + 1) if mu(m) % 2 == 0)
check("parity", ev < 1e-12, f"even part {ev:.1e}")


# submult
def wnorm(a, rho=0.7, k=2):
    s = 0.0
    for j in range(J + 1):
        for m in range(2 * M + 1):
            wt = rho ** j * (1 + abs(mu(m))) ** k
            if MUT == "submult":
                wt = rho ** j * 2.0 ** (-abs(mu(m)))
            s += abs(a[j][m]) * wt
    return s


worst = 0.0
for _ in range(30):
    f, g = rand_odd(1.0), rand_odd(1.0)
    f[1][M] = g[2][M + 1] = 0.5
    worst = max(worst, wnorm(mul(f, g)) / (wnorm(f) * wnorm(g)))
check("submult", worst <= 1 + 1e-12, f"max ratio {worst:.4f}")


# sigma
def sig(a):
    return [[(-1) ** abs(mu(m)) * x for m, x in enumerate(r)] for r in a]


f, g = rand_odd(1.0), rand_odd(1.0)
f[0][M] = 0.3
g[1][M + 2] = 0.2
lhs, rhs = sig(mul(f, g)), mul(sig(f), sig(g))
if MUT == "sigma":
    rhs = mul(sig(f), g)
check("sigma", maxdiff(lhs, rhs) < 1e-12, f"max difference {maxdiff(lhs, rhs):.1e}")

# lemma1 (c), (d) at a point
def ev(a, u, th):
    return sum(a[j][m] * u ** j * cmath.exp(1j * mu(m) * th) for j in range(J + 1) for m in range(2 * M + 1))


e, w = 1 / 198, 3.8 + 0j
Y = rand_odd(0.05)
E = Efix(e, w, Y)
c, W, Z, P = fields(e, w, Y, E)
e1 = e / (1 - e)
u0, th, hh = 0.3, 0.7, 1e-5
Eu = (ev(E, u0 + hh, th) - ev(E, u0 - hh, th)) / (2 * hh)
cu = (ev(c, u0 + hh, th) - ev(c, u0 - hh, th)) / (2 * hh)
Ev, Pv, cv = ev(E, u0, th), ev(P, u0, th), ev(c, u0, th)
k2 = 3 if MUT == "lemma1" else 2
lhs_c = (1 + 2 * e1) * Ev + 2 * e1 * u0 * Eu
rhs_c = Pv + e1 * u0 * Ev * (Pv - Ev)
check("lemma1 (c)", abs(lhs_c - rhs_c) < 1e-6, f"difference {abs(lhs_c - rhs_c):.1e}")
check("lemma1 (d)", abs(k2 * u0 * cu - cv * u0 * Ev) < 1e-6, f"difference {abs(k2 * u0 * cu - cv * u0 * Ev):.1e}")
per = abs(ev(Y, u0, th + 2 * math.pi) - ev(Y, u0, th))
check("lemma1 period", per < 1e-12, f"difference {per:.1e}")

if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("all checks passed")
