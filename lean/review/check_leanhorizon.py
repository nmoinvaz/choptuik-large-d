#!/usr/bin/env python3
"""#1329 (leanhorizon, rows 109 to 111): a check of the statements of `lean/DSS/HorizonExponent.lean` and
`HorizonPerturbed.lean` that shares only the statements with the Lean. Pure Python: exact fractions wherever the algebra is
rational. A function K = exp(L) is carried as its logarithm L, which is rational for g piecewise linear (the integral of g is
piecewise quadratic), so "K exp(-(1 - gbar) s) is T-periodic" is the exact identity L(s + T) - L(s) = (1 - gbar) T. Floats
only where an exp of an integral is needed (the forced equation, item 5).

    python3 review/check_leanhorizon.py                 exit 0
    python3 review/check_leanhorizon.py --mutate=NAME   exit 1, for each NAME in
                                                        eps_shift mean_half mean_b eps_formula sign d_control slope pert forced

  eps_shift    items 1-3: the exponent eps + 1/10 in place of eps gives a function that is NOT periodic in log (so not bounded)
  mean_half    items 1-3: the mean of g over a quarter of a period in place of the period
  mean_b       item 4: b' = b (2 p^2 - g) with b NOT periodic (the mean of (log b)' is not 0): the means of g and 2 p^2 differ
  eps_formula  item 3: eps = (n/2 - 1 - x)/(1 - x) (a sign wrong) is not the periodic exponent
  sign         item 6: the sign of eps tested against D < 4 - x in place of D < 4 - 2x
  d_control    item 6: D = 4 - x with x = 1/10 does not give eps = 0
  slope        item 6: the integrand (K^(-eps))^2 without the factor 1/K does not decay for eps < 0
  pert         item 8: delta = 1/(1 + s), not integrable, leaves the bound
  forced       item 5: an initial value off by 1e-3 gives a solution that is not periodic
"""
import math
import sys
from fractions import Fraction as F

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(name): return MUT == name


# ---- a periodic g: piecewise linear, period T = 1, g = A0 + C0 * tri(s); tri rises 0 -> 1 on [0, 1/2], falls on [1/2, 1]
T = F(1)
A0, C0 = F(1, 10), F(1, 5)


def tri_int(u):
    """integral of tri over [0, u], 0 <= u <= 1"""
    return u * u if u <= F(1, 2) else F(1, 2) - (1 - u) ** 2


def tri_int_s(s):
    k = s // 1
    return k * F(1, 2) + tri_int(s - k)


def G(s):
    """integral of g from 0 to s (exact)"""
    return A0 * s + C0 * tri_int_s(s)


gbar = A0 + C0 / 2
if mut("mean_half"):
    gbar = 4 * G(T / 4) / T  # the mean over a quarter of a period (wrong)
n = F(3, 2)


def eps(n, x):
    if mut("eps_formula"):
        return (n / 2 - 1 - x) / (1 - x)
    return (n / 2 - 1 + x) / (1 - x)


EPS = eps(n, gbar)
grid = [F(k, 16) for k in range(0, 16 * 8)]

# ---- items 1 to 3: K = exp(L), L(s) = s - G(s) + L0 ; mu = exp(M), M(s) = (1 - n/2) s - G(s) + M0
# the product |mu| K^d is exp(M + d L); it is bounded for all s iff M + d L is periodic.
def L(s): return s - G(s)
def M(s): return (1 - n / 2) * s - G(s)


check("item 1: log K - (1 - gbar) s is periodic", all(L(s + T) - (1 - gbar) * (s + T) == L(s) - (1 - gbar) * s for s in grid))
check("item 2: log mu - (1 - n/2 - gbar) s is periodic",
      all(M(s + T) - (1 - n / 2 - gbar) * (s + T) == M(s) - (1 - n / 2 - gbar) * s for s in grid))
d = EPS + (F(1, 10) if mut("eps_shift") else 0)
check("item 3: log(|mu| K^eps) is periodic, hence bounded above and below",
      all((M(s + T) + d * L(s + T)) == (M(s) + d * L(s)) for s in grid))
d2 = EPS + F(1, 10)
drift = M(10 * T) + d2 * L(10 * T) - (M(0) + d2 * L(0))
check("item 3 control: with eps + 1/10 the log drifts by (1 - gbar)/10 per unit of s (NOT bounded)",
      drift == (1 - gbar) / 10 * 10 * T, f"drift over 10 periods {float(drift):.4f}")
check("item 3: 1 + eps = n/(2 (1 - x))", 1 + EPS == n / (2 * (1 - gbar)) if not mut("eps_formula") else False)

# ---- item 4: b' = b (2 p^2 - g), b positive and periodic => mean g = mean 2 p^2
def tri(s):
    u = s - s // 1
    return 2 * u if u <= F(1, 2) else 2 * (1 - u)


def simpson_period(f):
    """exact integral over [0, 1] of a function that is a polynomial of degree <= 3 on [0, 1/2] and on [1/2, 1]"""
    h = F(1, 2)
    return sum(h / 6 * (f(a) + 4 * f(a + h / 2) + f(a + h)) for a in (F(0), h))


P0, P1 = F(1, 20), F(1, 10)
def p(s): return P0 + P1 * tri(s)
bshift = F(1, 2) if mut("mean_b") else F(0)  # mean of (log b)' is 1/2 - 1/2 + bshift
def dlogb(s): return tri(s) - F(1, 2) + bshift
def gq(s): return 2 * p(s) ** 2 - dlogb(s)  # g defined by b' = b (2 p^2 - g)
mean_g, mean_2p2 = simpson_period(gq), simpson_period(lambda s: 2 * p(s) ** 2)
check("item 4: mean g = mean 2 p^2 when log b is periodic", mean_g == mean_2p2, f"{mean_g} vs {mean_2p2}")
check("item 4: x = mean 2 p^2 >= 0", mean_2p2 >= 0)

# ---- item 6: signs, on a grid of exact (D, x) with 0 <= x < 1
bad = []
for xi in range(0, 20):
    x = F(xi, 20)
    for Di in range(60, 200):
        D = F(Di, 20)
        e = eps(D - 2, x)
        cut = 4 - x if mut("sign") else 4 - 2 * x
        if (e < 0) != (D < cut): bad.append(("neg", D, x))
        if (e == 0) != (D == cut): bad.append(("zero", D, x))
        if D > 3 and not e > F(-1, 2): bad.append(("half", D, x))
        if D >= 4 and not e >= 0: bad.append(("nonneg", D, x))
        if D >= 4 and (D > 4 or x > 0) and not e > 0: bad.append(("pos", D, x))
        if 1 + e != (D - 2) / (2 * (1 - x)): bad.append(("form", D, x))
check("item 6: eps < 0 iff D < 4 - 2x, eps = 0 iff D = 4 - 2x, eps > -1/2 for D > 3, eps >= 0 for D >= 4, eps > 0 for D > 4 or x > 0",
      not bad, str(bad[:2]))
x = F(1, 10)
Dz = 4 - x if mut("d_control") else 4 - 2 * x
check("item 6 control: D = 4 - 2x with x = 1/10 gives eps = 0", eps(Dz - 2, x) == 0, f"D {Dz}")
check("item 6 control: D = 4 with x = 1/10 gives eps > 0", eps(F(4) - 2, x) > 0)
check("item 6: the bound eps > -1/2 is sharp at D = 3, x = 0", eps(F(1), F(0)) == F(-1, 2))

# the integral of (K^(-eps))^2 / K ds = exp(-(2 eps + 1) L) ds with L ~ (1 - gbar) s: partial integrals on [0, 40] and [40, 80]
def tail(Dv, xv, with_k=True):
    ee = eps(Dv - 2, xv)
    a = -(2 * ee + (1 if with_k else 0)) * (1 - xv)
    h = 1e-2
    f = lambda s: math.exp(a * s)
    t1 = sum(f(i * h) * h for i in range(0, 4000)); t2 = sum(f(i * h) * h for i in range(4000, 8000))
    return t1, t2
t1, t2 = tail(F(7, 2), F(1, 10), with_k=not mut("slope"))
check("item 6: the tail of the slope integral for D = 7/2, x = 1/10 is below 1e-3 of the head", t2 < 1e-3 * t1, f"{t1:.4g} {t2:.4g}")
t1, t2 = tail(F(16, 5), F(0), with_k=False)
check("item 6 control: without 1/K and eps < 0 the integrand grows (tail > head)", t2 > t1, f"{t1:.4g} {t2:.4g}")
t1, t2 = tail(F(3), F(0), with_k=True)
check("item 6 control: at D = 3, x = 0 (eps = -1/2) the integrand is constant (tail = head): not integrable", abs(t2 - t1) < 1e-9 * t1)

# ---- item 8: delta, delta2 integrable on [0, infinity): |W| <= (1 + |eps|) B + L + |eps| L2
B = max(abs(G(s) - gbar * s) for s in grid)   # |Pf| over one period (grid max) ; exact, periodic
Lint = F(1)  # int_0^inf 1/(1 + s)^2
dd = (lambda s: 1 - 1 / (1 + s)) if not mut("pert") else None
bound = (1 + abs(EPS)) * B + Lint + abs(EPS) * Lint
ok = True
for s in [F(k, 16) for k in range(0, 2000, 7)] + [F(10) ** j for j in (3, 6, 12)]:
    Pf = G(s) - gbar * s
    if mut("pert"):
        Dd, Dd2 = F(math.log(1 + float(s))), F(math.log(1 + float(s)))
    else:
        Dd, Dd2 = dd(s), dd(s)
    W = -(1 + EPS) * Pf + Dd + EPS * Dd2
    ok &= abs(W) <= bound + F(1, 100)  # the grid maximum of Pf is within 1/100 of the true one
check("item 8: |W| <= bound for delta = delta2 = 1/(1 + s)^2 up to s = 1e12", ok, f"bound {float(bound):.4f}")
Wbig = (1 + float(EPS)) * math.log(1 + 1e12)   # W for delta = delta2 = 1/(1 + s) at s = 1e12, up to the bounded part
check("item 8 control: delta = 1/(1 + s) leaves the bound (log(1 + 1e12) = 27.6)", Wbig - (1 + abs(float(EPS))) * float(B) > float(bound),
      f"{Wbig:.2f} > {float(bound):.2f}")

# ---- item 5: m' = (1 - g - n/2) m - (n/2) p has exactly one periodic solution (n/2 - 1 + gbar != 0), found from m0 = P_T/(1 - E_T)
def trif(s):
    u = s - math.floor(s)
    return 2 * u if u <= 0.5 else 2 * (1 - u)


def gfl(s): return float(A0) + float(C0) * trif(s)
def pfl(s): return float(P0) + float(P1) * trif(s)
nf = float(n)
def rhs(s, m): return (1 - gfl(s) - nf / 2) * m - nf / 2 * pfl(s)


def rk4(m, s0, s1, steps):
    h = (s1 - s0) / steps; s = s0
    for _ in range(steps):
        k1 = rhs(s, m); k2 = rhs(s + h / 2, m + h / 2 * k1); k3 = rhs(s + h / 2, m + h / 2 * k2); k4 = rhs(s + h, m + h * k3)
        m += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); s += h
    return m


N = 4000
PT = rk4(0.0, 0.0, 1.0, N)
ET = math.exp(float((1 - n / 2) - gbar))   # exp of the integral of 1 - g - n/2 over one period
m0 = PT / (1 - ET) + (1e-3 if mut("forced") else 0.0)
mT = rk4(m0, 0.0, 1.0, N); m2T = rk4(mT, 1.0, 2.0, N)
check("item 5: the solution from m0 = P_T/(1 - E_T) is periodic", abs(mT - m0) < 1e-9 and abs(m2T - m0) < 1e-9,
      f"m0 {m0:.9f} m(T)-m0 {mT - m0:.2e}")
mo = rk4(m0 + 1e-2, 0.0, 1.0, N)
check("item 5: any other initial value is not periodic (difference grows by E_T - 1 per period)",
      abs((mo - (m0 + 1e-2)) - 1e-2 * (ET - 1)) < 1e-9 and abs(1e-2 * (ET - 1)) > 1e-5)
check("item 5: n/2 - 1 + gbar != 0 here", n / 2 - 1 + gbar != 0)

# resonance, n/2 - 1 + gbar = 0 (eps = 0, D = 4 - 2x): E_T = 1, so m(T) - m(0) = P_T whatever m(0) is. No periodic solution unless P_T = 0.
nf = float(2 * (1 - gbar))
PT_res = rk4(0.0, 0.0, 1.0, N)
check("item 5 (not in Lean): at n/2 - 1 + gbar = 0 the forced equation has no periodic solution, m(T) - m(0) = P_T != 0",
      abs(math.exp(float((1 - F(nf).limit_denominator(10 ** 9) / 2) - gbar)) - 1) < 1e-12 and abs(PT_res) > 1e-4, f"P_T {PT_res:.4e}")

print("exit", 1 if fails else 0)
sys.exit(1 if fails else 0)
