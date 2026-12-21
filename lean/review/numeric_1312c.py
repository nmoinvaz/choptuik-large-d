#!/usr/bin/env python3
"""#1312: numeric check of the n-monotonicity steps of B8's constants (proof/B8_constants.md Lemmas D and W,
proof/B_chain.md Lemma D', FORMAL.md row 46, `DSS/ConstantsMonotone.lean`), by mpmath at 40 digits. It shares with the
Lean proof only the statements.

Checks:
 (a) Lemma W on random finite sums with complex-vector coefficients (support m >= m0, m - 2j <= w), random x and n:
     |p(x)| <= theta^m0 X^w sum_j (sum_m |p_jm|) rho^j; and the tight case (one term, j = 0, m = m0 = w), where
     it is an equality;
 (b) Lemma D: rho_max(n) = (1 + R'_n)^2/n with R'_n = (kappa1 n/(cos kappa ln n))^(1/2) is decreasing along a grid of n
     from 1.01 to 1e30 (kappa = 0.3, kappa1 = 0.6);
 (c) a sum of c_i n^(e_i) with c_i >= 0, e_i <= 0 is at most its value at n0 for n >= n0;
 (d) Lemma D': Z_B = R'_{n0}^2/n0 = kappa1/(cos kappa ln n0) = 0.0085 and Z_B cos kappa = 0.008120 at ln n0 = 73.89,
     and R'_n^2 <= Z_B n on a grid of n >= n0, and rho <= rho_max(n0) there.

Run from lean/:   ~/venv/bin/python review/numeric_1312c.py            exit 0
Mutations, each of which must exit 1:
    --mutate=W_minus_one   (a) with X^(w-1)
    --mutate=ln_up         (b) with ln n in the numerator of R'_n^2
    --mutate=pos_exponent  (c) with positive exponents
    --mutate=kappa1        (d) with kappa1 = 0.5
"""
import random
import sys

import mpmath as mp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
mp.mp.dps = 40
ok = True


def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name)
    ok &= bool(cond)


rng = random.Random(1312)
kap, kap1 = mp.mpf("0.3"), mp.mpf("0.5" if mut == "kappa1" else "0.6")
a = kap1 / mp.cos(kap)


def Rp(n):
    return mp.sqrt(a * n * (mp.log(n) if mut == "ln_up" else 1 / mp.log(n)))


def rho_max(n):
    return (1 + Rp(n)) ** 2 / n


# (a) Lemma W
def W_case(J, M, m0, w, x, n, coef):
    X = 1 + abs(x)
    th = abs(x) / X
    lhs = [mp.mpc(0)] * len(next(iter(coef.values())))
    for (j, m), v in coef.items():
        for t in range(len(v)):
            lhs[t] += v[t] * (1 / mp.mpf(n)) ** j * x ** m
    lhs = mp.sqrt(sum(abs(t) ** 2 for t in lhs))
    wexp = w - 1 if mut == "W_minus_one" else w
    rho = X ** 2 / n
    rhs = th ** m0 * X ** wexp * sum(mp.sqrt(sum(abs(t) ** 2 for t in v)) * rho ** j for (j, m), v in coef.items())
    return lhs, rhs


worst = mp.mpf(10)
for trial in range(300):
    J, M = rng.randint(1, 4), rng.randint(1, 8)
    m0, w = rng.randint(0, 3), rng.randint(-2, 6)
    coef = {}
    for j in range(J):
        for m in range(M):
            if m >= m0 and m - 2 * j <= w and rng.random() < 0.7:
                coef[(j, m)] = [mp.mpc(rng.uniform(-3, 3), rng.uniform(-3, 3)) for _ in range(3)]
    if not coef:
        continue
    x = mp.mpc(rng.uniform(-30, 30), rng.uniform(-30, 30)) * mp.mpf(10) ** rng.randint(-3, 1)
    n = mp.mpf(10) ** rng.uniform(-1, 8)
    l, r = W_case(J, M, m0, w, x, n, coef)
    worst = min(worst, r / l if l != 0 else mp.mpf(10))
check("(a) Lemma W on 300 random sums: rhs/lhs >= 1 (min %s)" % mp.nstr(worst, 6), worst >= 1 - mp.mpf(10) ** -30)
x = mp.mpf(7)
l, r = W_case(1, 1, 2, 2, x, 5, {(0, 2): [mp.mpf(1)]})
check("(a) tight case j = 0, m = m0 = w: equality", abs(l - r) <= mp.mpf(10) ** -30 * l)

# (b) Lemma D
ns = [mp.mpf("1.01") * mp.mpf(10) ** (k / mp.mpf(4)) for k in range(0, 4 * 30)]
vals = [rho_max(n) for n in ns]
check("(b) rho_max decreasing on the grid", all(vals[i] > vals[i + 1] for i in range(len(vals) - 1)))

# (c) sums
bad = 0
for trial in range(200):
    k = rng.randint(1, 5)
    c = [mp.mpf(rng.uniform(0, 5)) for _ in range(k)]
    e = [mp.mpf(rng.uniform(0.1, 3)) if mut == "pos_exponent" else -mp.mpf(rng.uniform(0, 3)) for _ in range(k)]
    n0 = mp.mpf(10) ** rng.uniform(-1, 3)
    n = n0 * mp.mpf(10) ** rng.uniform(0, 3)
    if sum(ci * n ** ei for ci, ei in zip(c, e)) > sum(ci * n0 ** ei for ci, ei in zip(c, e)) * (1 + mp.mpf(10) ** -30):
        bad += 1
check("(c) sum c_i n^e_i at n >= n0 is at most at n0 (violations: %d of 200)" % bad, bad == 0)

# (d) Lemma D'
n0 = mp.exp(mp.mpf("73.89"))
ZB = Rp(n0) ** 2 / n0
print("   Z_B = %s, Z_B cos kappa = %s, rho_max(n0) = %s" % (mp.nstr(ZB, 8), mp.nstr(ZB * mp.cos(kap), 8), mp.nstr(rho_max(n0), 8)))
check("(d) Z_B = kappa1/(cos kappa ln n0) = 0.0085 (to 3 digits)", abs(ZB - mp.mpf("0.0085")) < mp.mpf("0.00005"))
check("(d) Z_B cos kappa = 0.008120 (to 4 digits)", abs(ZB * mp.cos(kap) - mp.mpf("0.008120")) < mp.mpf("0.0000005"))
ns2 = [n0 * mp.mpf(10) ** (k / mp.mpf(3)) for k in range(0, 60)]
check("(d) R'_n^2 <= Z_B n on the grid n >= n0", all(Rp(n) ** 2 <= ZB * n * (1 + mp.mpf(10) ** -30) for n in ns2))
check("(d) rho at |x| = R'_n is at most rho_max(n0) on the grid",
      all((1 + Rp(n)) ** 2 / n <= rho_max(n0) * (1 + mp.mpf(10) ** -30) for n in ns2))
print("PASS" if ok else "FAIL", "(mutation: %s)" % mut if mut else "")
sys.exit(0 if ok else 1)
