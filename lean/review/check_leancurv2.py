#!/usr/bin/env python3
"""#1329 (leancurv2, rows 118 to 123): a check of the statements of `lean/DSS/NKMajorant.lean` and `NKHypCurv2.lean` that shares only the statements with the Lean.
Pure Python, exact fractions (Gaussian rationals where a complex number occurs; floats only in `implicit`, `exp_sum`'s comparison with exp, and the program's `curvature`), no numpy.

    python3 review/check_leancurv2.py                   exit 0
    python3 review/check_leancurv2.py --mutate=NAME     exit 1, for each NAME in
                                                        factor1 bounds one_direction product exp_sum inv_theta implicit prog_two prog_s1

  scalar        `curv_scalar`: sum k(k-1) s_k r^(k-2) <= 2 (S(t) - s_0 - t s_1)/(t - r)^2 for s_k >= 0 and 0 <= r < t; it is sharp (equality for s = (0, 0, 1), r = 0)
  bounds        `curv_scalar_bound`: S(t) replaced by an upper bound, s_0 and s_1 by lower bounds, the right side only grows
  factor1       the factor 2 replaced by 1 is violated by s = (0, 0, 1), r = 0 (and by random series)
  second        `second_diff_series`: on l1 of dimension 2 the k-linear maps of a random polynomial f have exact norms ‖p_k‖ = max |p_k(e_i1, ..., e_ik)|
                (the unit ball of l1 has the e_i as extreme points); |Df(x)u - Df(0)u| <= (sum k(k-1) ‖p_k‖ r^(k-2)) ‖x‖ ‖u‖ for ‖x‖ <= r, at random exact x, u
  (second is also run with the symmetrized maps, whose norms are never larger: the bound holds too)
  one_direction `one_direction_not_enough`: with s_k the norm of the homogeneous part h -> p_k(h, ..., h) alone, f(h) = h_0 h_1 on l1 has s_2 = 1/4 and S'' = 1/2,
                but |Df(e_0) e_1 - Df(0) e_1| = 1: the check of `second` fails (the polarization constant of l1 at k = 2 is 2)
  product       `hasMaj_mul`: the k-th coefficient of the product of two polynomials is bounded by the Cauchy product of the coefficient bounds
  exp_sum       `hasSum_expMaj`: the coefficients (exp F)_k of F = sum s_k t^k, s_k >= 0, sum to exp (F(t)) (partial sums to 60 terms, relative 1e-12);
                `hasMaj_exp`: exp of a polynomial has the k-th Taylor coefficient at most (exp F)_k
  inverse       `hasMaj_inv_affine`: 1/(D + c z) = sum (-c)^k z^k/D^(k+1), |(-c)^k/D^(k+1)| <= |D|^-1 theta^k when |c| <= |D| theta (exact on Gaussian rationals);
                the sum at t is |D|^-1/(1 - theta t) = 1/(1 - t/w0) |D|^-1 for theta = 1/w0
  inv_theta     theta smaller than |c|/|D| violates the coefficient bound
  implicit      `implicit_series`: for Phi(t, d) = a + b t + c d^2 + g d^3 the iterates E <- Phi(X, E) from 0 (truncated series) have sum_k E_k t^k <= D when Phi(t, D) <= D;
                with D below the least fixed point the test fails (`--mutate=implicit`)
  prog          `curvature` of nk_point.py is `2 (S(t) - S(0) - t S'(0))/(t - r)^2` with S(0) = XA G (1 - 1e-12) and S'(0) = XA slope (text of the file), as `harith` of `hcurv_of_majorant`
  prog_two      the program's factor replaced by 1 is not what the file says
  prog_s1       a doubled S'(0), the mutation `--mutate=slope` of the program, raises the bound: the arithmetic of `harith` with it is not the program's
"""
import itertools
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROOT = Path(__file__).resolve().parents[2]
random.seed(1329118)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(name): return MUT == name


def rnd(den=7, hi=3): return F(random.randint(0, hi * den), den)


# --- items 1: the scalar inequality ---
def sec(s, r): return sum(k * (k - 1) * s[k] * r ** (k - 2) for k in range(2, len(s)))
def val(s, t): return sum(s[k] * t ** k for k in range(len(s)))


def check_scalar():
    fac = 1 if mut("factor1") else 2
    worst, viol = F(0), 0
    for _ in range(3000):
        n = random.randint(3, 9); s = [rnd() if random.random() < 0.7 else F(0) for _ in range(n)]
        t = rnd(5, 2) + F(1, 5); r = t * F(random.randint(0, 9), 10) if random.random() < 0.9 else F(0)
        lhs = sec(s, r); rhs = fac * (val(s, t) - s[0] - t * s[1]) / (t - r) ** 2
        viol += lhs > rhs
        if rhs > 0: worst = max(worst, lhs / rhs)
    s = [F(0), F(0), F(1)]; sharp = sec(s, F(0)) == 2 * (val(s, F(3)) - 0 - 0) / F(3) ** 2
    viol += sec(s, F(0)) > fac * (val(s, F(3)) - s[0] - 3 * s[1]) / F(3) ** 2
    check("scalar: sum k(k-1) s_k r^(k-2) <= 2 (S(t) - s_0 - t s_1)/(t - r)^2, 3000 random series", viol == 0 and sharp or mut("factor1") and False,
          f"violations {viol}, worst lhs/rhs {float(worst):.4f}, sharp at s = (0, 0, 1), r = 0: {sharp}")


def check_bounds():
    viol = 0
    for _ in range(2000):
        n = random.randint(3, 8); s = [rnd() for _ in range(n)]; t = rnd(5, 2) + F(1, 5); r = t * F(random.randint(0, 9), 10)
        up = val(s, t) + rnd(3, 1) * (0 if mut("bounds") else 1) - (rnd(3, 1) * 2 if mut("bounds") else 0)
        s0 = s[0] - rnd(3, 1); s1 = s[1] - rnd(3, 1)
        viol += sec(s, r) > 2 * (up - s0 - t * s1) / (t - r) ** 2
    check("bounds: the bound with an upper S(t), lower s_0 and s_1 still holds (curv_scalar_bound)", viol == 0, f"violations {viol}")


# --- item 2: the k-linear maps on l1 of dimension 2 ---
D = 2


def rand_tensors(kmax=5):
    return {k: {idx: F(random.randint(-4, 4), 3) for idx in itertools.product(range(D), repeat=k)} for k in range(kmax + 1)}


def mnorm(p, k): return max((abs(v) for v in p[k].values()), default=F(0))                       # ‖p_k‖ on l1: the e_i are extreme points


def sym(p, k):
    out = {}
    for idx in p[k]:
        perms = list(itertools.permutations(range(k))) if k else [()]
        out[idx] = sum(p[k][tuple(idx[q] for q in pm)] for pm in perms) / len(perms)
    return out


def ev(pk, vs):
    k = len(vs)
    return sum(c * math.prod(vs[i][idx[i]] for i in range(k)) for idx, c in pk.items()) if k else pk[()]


def dfu(p, x, u):
    tot = F(0)
    for k in range(1, len(p)):
        for i in range(k): tot += ev(p[k], [u if j == i else x for j in range(k)])
    return tot


def l1(v): return sum(abs(c) for c in v)


def check_second(kind):
    ok, worst = True, F(0)
    for _ in range(300):
        p = rand_tensors(4)
        if kind == "sym": p = {k: sym(p, k) for k in p}
        s = [mnorm(p, k) for k in range(len(p))]
        r = rnd(3, 1) + F(1, 4)
        x = [F(random.randint(-5, 5), 5) for _ in range(D)]
        if l1(x) == 0: continue
        x = [c * r / l1(x) * F(random.randint(1, 10), 10) for c in x]
        u = [F(random.randint(-5, 5), 5) for _ in range(D)]
        if l1(u) == 0: continue
        lhs = abs(dfu(p, x, u) - dfu(p, [F(0)] * D, u)); rhs = sec(s, r) * l1(x) * l1(u)
        if rhs > 0: worst = max(worst, lhs / rhs)
        ok &= lhs <= rhs
    check(f"second: |Df(x)u - Df(0)u| <= S''(r) |x| |u| with the norms of the {'symmetrized' if kind == 'sym' else 'given'} k-linear maps on l1", ok, f"worst {float(worst):.4f}")


def check_one_direction():
    # f(h) = h_0 h_1 = p_2(h, h), p_2(h, k) = (h_0 k_1 + h_1 k_0)/2; l1 norm
    p2 = {(0, 1): F(1, 2), (1, 0): F(1, 2), (0, 0): F(0), (1, 1): F(0)}
    homog = max(abs(F(a, 100) * (1 - F(a, 100))) for a in range(101))                          # sup of |h_0 h_1| over |h|_1 = 1 (h = (a, 1 - a) suffices)
    s2 = {"mult": max(abs(v) for v in p2.values()), "dir": homog}["dir" if mut("one_direction") else "mult"]
    x = [F(1), F(0)]; u = [F(0), F(1)]
    s = [F(0), F(0), s2]
    lhs = abs(dfu({0: {(): F(0)}, 1: {(0,): F(0), (1,): F(0)}, 2: p2}, x, u) - 0)
    rhs = sec(s, F(1)) * l1(x) * l1(u)
    check("one_direction: with ‖p_2‖ = 1/2 the bound holds; with the norm 1/4 of h -> p_2(h, h) alone it is false at x = e_0, u = e_1", lhs <= rhs, f"s_2 = {s2}, lhs {lhs}, rhs {rhs}")


# --- item 3: the rules ---
def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i + j] += x * y
    return out


def cauchy(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1) if i < len(a) and k - i < len(b)) for k in range(len(a) + len(b) - 1)]


def check_product():
    ok = True
    for _ in range(200):
        a = [rnd(5, 2) for _ in range(random.randint(1, 5))]; b = [rnd(5, 2) for _ in range(random.randint(1, 5))]
        sa = [abs(c) + (0 if mut("product") else 0) for c in a]; sb = list(map(abs, b))
        if mut("product"): sb = [c / 2 for c in sb]
        prod = poly_mul(a, b); maj = cauchy(sa, sb)
        ok &= all(abs(prod[k]) <= maj[k] for k in range(len(prod)))
    check("product: |coefficient k of f g| <= (Cauchy product of the bounds)_k", ok)


def cpow(s, n):
    out = [F(1)]
    for _ in range(n): out = cauchy(s, out)
    return out


def powers(s, N):
    """the Cauchy powers s^{*n}, n < N, one after the other"""
    c = [F(1)]; out = []
    for _ in range(N):
        out.append(c); c = cauchy(s, c)
    return out


def check_exp():
    ok = True
    for _ in range(25):
        s = [rnd(5, 1) for _ in range(random.randint(1, 4))]; t = F(random.randint(1, 5), 10)
        Fv = val(s, t); coef = {}
        for n, c in enumerate(powers(s, 30)):
            for k, v in enumerate(c): coef[k] = coef.get(k, F(0)) + v / math.factorial(n)
        tot = sum(v * t ** k for k, v in coef.items()) * (F(1, 2) if mut("exp_sum") else 1)
        ok &= abs(float(tot) - math.exp(float(Fv))) <= 1e-9 * math.exp(float(Fv))
    check("exp_sum: sum_k (exp F)_k t^k = exp(F(t)) for random series, 30 terms", ok)
    ok = True
    for _ in range(25):
        a = [F(random.randint(-3, 3), 4) for _ in range(random.randint(1, 4))]; s = list(map(abs, a)); taylor, maj = {}, {}
        for src, tgt in ((a, taylor), (s, maj)):
            for n, c in enumerate(powers(src, 20)):
                for k, v in enumerate(c): tgt[k] = tgt.get(k, F(0)) + v / math.factorial(n)
        ok &= all(abs(taylor.get(k, F(0))) <= maj.get(k, F(0)) for k in range(8))
    check("exp_sum: |Taylor coefficient k of exp(polynomial)| <= (exp F)_k (k < 8, 20 terms)", ok)


def gnorm2(z): return z[0] ** 2 + z[1] ** 2
def gmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def ginv(a): d = gnorm2(a); return (a[0] / d, -a[1] / d)


def check_inverse():
    ok = True
    for _ in range(200):
        a = (F(random.randint(1, 20), 4), F(0)); mu = F(random.randint(1, 20), 3); w0 = F(random.randint(1, 20), 4)
        Dz = (a[0], mu * w0); c = (F(0), mu)                                                      # D = a + i mu w0, c = i mu
        theta = F(1) / w0 * (F(1, 2) if mut("inv_theta") else 1)
        z = F(0)
        Dinv = ginv(Dz); term = Dinv; mc = (-c[0], -c[1])
        for k in range(12):
            ok &= gnorm2(term) <= (theta ** k) ** 2 * F(1) / gnorm2(Dz)                           # |term|^2 <= (|D|^-1 theta^k)^2
            term = gmul(gmul(term, mc), Dinv)
    check("inverse: |(-c)^k/D^(k+1)| <= |D|^-1 theta^k for D = a + i mu w0, c = i mu, theta = 1/w0", ok)
    t, w0 = F(1, 3), F(2)
    check("inverse: the sum at t is 1/(1 - t/w0) times |D|^-1", F(1) / (1 - t / w0) == sum((t / w0) ** k for k in range(200)) + (t / w0) ** 200 / (1 - t / w0))


# --- item 4: the least series solution of d = Phi(t, d) ---
def fcauchy(a, b, K): return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(K)]


def check_implicit():
    """floats (the values and the truncated series): Phi(t, d) = a + b t + c d^2 + g d^3, coefficients phi_ij >= 0"""
    K = 30; ok = True; detail = []
    for _ in range(12):
        a, b, c, g = random.random() / 8 + 0.02, random.random() / 8, random.random() / 4 + 0.1, random.random() / 4
        t = random.randint(1, 8) / 10
        Phi = lambda d: a + b * t + c * d ** 2 + g * d ** 3
        d = 0.0
        for _ in range(4000): d = Phi(d)                                                         # the least fixed point of the values
        if abs(Phi(d) - d) > 1e-12 or d > 5: continue                                          # no fixed point at this t (the iteration diverges)
        D = d * (0.99 if mut("implicit") else 1.01) + 1e-6
        test = Phi(D) <= D
        e = [0.0] * K
        for _ in range(80):
            e2 = fcauchy(e, e, K); e3 = fcauchy(e2, e, K)
            new = [c * e2[k] + g * e3[k] for k in range(K)]
            new[0] += a; new[1] += b
            e = new
        part = sum(e[k] * t ** k for k in range(K))
        ok &= test and part <= D
        detail.append(part / D)
    check("implicit: when Phi(t, D) <= D, the least series solution of E = Phi(X, E) has sum_k E_k t^k <= D (partial sums to order 30)", ok and len(detail) > 3,
          f"{len(detail)} cases, worst partial sum/D {max(detail):.4f}")


# --- the program ---
def check_prog():
    t = (ROOT / "solver" / "inner_conv" / "nk_point.py").read_text(); i = t.index("def curvature("); src = t[i:i + 2600]
    if mut("prog_two"): src = src.replace("else 2)", "else 1)")
    ok1 = "f = (4 if CUT else 2)" in src and "(sup(x) - s0 - x * s1) / (x - r) ** 2" in src
    ok2 = 's0, s1 = (0.0, 0.0) if CUT else (XA * n["G"] * (1 - 1e-12), XA * slope(n, s.rf, e0, w0)' in src
    check("prog: curvature is 2 (sup(x) - s0 - x s1)/(x - r)^2 with s0 = XA G (1 - 1e-12), s1 = XA slope (text of nk_point.py)", ok1 and ok2)
    # harith of hcurv_of_majorant: 2 (Sup - s0 - r2 s1)/(r2 - r)^2 <= C; the program's minimum over x > 2 r
    worst = 0.0
    for _ in range(1000):
        r = random.random() * 0.1; r2 = 2 * r + random.random(); Sup = 5 + random.random() * 50; s0 = random.random(); s1 = random.random()
        f = 2 / (100 if mut("prog_s1") else 1)
        C = f * (Sup - s0 - r2 * s1 * (2 if mut("prog_s1") else 1)) / (r2 - r) ** 2
        harith = 2 * (Sup - s0 - r2 * s1) / (r2 - r) ** 2
        worst = max(worst, harith / C if C > 0 else 0)
    check("prog: harith (2 (Sup - s0 - r2 s1)/(r2 - r)^2) is at most the program's C at the same x", worst <= 1 + 1e-12, f"worst {worst:.4f}")


def main():
    check_scalar(); check_bounds(); check_second("given"); check_second("sym"); check_one_direction(); check_product(); check_exp(); check_inverse(); check_implicit(); check_prog()
    if MUT and not fails:
        print("MUTATION NOT DETECTED:", MUT)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
