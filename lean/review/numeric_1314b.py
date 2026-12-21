#!/usr/bin/env python3
"""#1314: numeric checks of row 45 of proof/FORMAL.md (`DSS/B5Geometry.lean`, `DSS/B5Kernels.lean`: Lemmas 4 and 5 of
proof/B5_inner.md §3). It shares with the Lean proofs only the statements.

Lemma 4 (geometry). Random κ ∈ (0, π/4], r, Z, U ∈ 𝒩, s ≥ 0, λ ≥ 1 (a fifth of the samples at the extreme case, U real,
s = |U| sin κ): V = λ(U + s d) lies in the sector, |V| ≥ cos κ/Z, 1/V is in r ≤ |z| ≤ Z/cos κ, 0 ≤ arg z ≤ α;
|e^{(U_s − U)/2}| = e^{−as}; c ≤ sin κ; |U|²/|U + s d|² ≤ e^{2c⁺s/|U|}; ℓ strictly decreases along both moves.
Lemma 5 (kernels). With g(t) = G|t|^q (the bound attained), the three integrals are computed by mpmath quad, with |dt|
from the numerical derivative of the path, and compared with the bounds; the slow and b-mode bounds are attained to
within 10⁻³ (r tiny), so a wrong constant is caught.

Run from lean/:   ~/venv/bin/python review/numeric_1314b.py            exit 0
Mutations, each of which must exit 1:
    --mutate=cos_bound    Lemma 4.1: |V| ≥ 1/Z in place of cos κ/Z
    --mutate=ratio_c      Lemma 4.3: c in place of c⁺ in the exponent
    --mutate=beta         Lemma 4.4: β = 3π/4 + κ/2
    --mutate=d_plus       Lemma 4.1: d = e^{+iα} in place of e^{−iα}
    --mutate=fast_a       Lemma 5: the fast bound with a in place of b = a − (q+2) sin κ Z
    --mutate=slow_den     Lemma 5: the slow bound with q + 2 in place of q + 1 in the denominator
    --mutate=bmode_half   Lemma 5: the b-mode bound with 1/(n+1) in place of 2/(n+1)
"""
import cmath
import math
import random
import sys

import mpmath as mp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


# ----------------------------------------------------------------------------------------------------------
# Row 45, Lemma 4
rng = random.Random(1314)


def dvec(kappa):
    al = math.pi / 2 + kappa
    return cmath.exp((1j if mut == "d_plus" else -1j) * al)


def arg(x):
    return cmath.phase(x)


n4 = 0
for _ in range(20000):
    kappa = rng.uniform(0.01, math.pi / 4)
    al = math.pi / 2 + kappa
    d = dvec(kappa)
    r = rng.uniform(0.01, 1.0)
    Z = rng.uniform(0.05, 2.0)
    if 1 / Z > 1 / r:
        continue
    rho = rng.uniform(1 / Z, 1 / r)
    th = rng.uniform(-al, 0)
    U = rho * cmath.exp(1j * th)
    s = rng.uniform(0, 3 / r)
    lam = rng.uniform(1, 4)
    if _ % 5 == 0:      # the extreme case: U on the positive real axis, s = |U| sin κ, where |U + s d| = |U| cos κ
        th, rho, lam = 0.0, 1 / Z, 1.0
        U = rho * cmath.exp(1j * th)
        s = rho * math.sin(kappa)
    V = lam * (U + s * d)
    if abs(V) > 1 / r:
        continue
    n4 += 1
    # 4.1
    if not (-al - 1e-12 <= arg(V) <= 1e-12):
        fail("4.1 sector: arg V = %.4f, α = %.4f" % (arg(V), al)); break
    low = (1 if mut == "cos_bound" else math.cos(kappa)) / Z
    if abs(V) < low - 1e-12:
        fail("4.1 |V| = %.5f < %.5f" % (abs(V), low)); break
    z = 1 / V
    if not (r - 1e-12 <= abs(z) <= Z / math.cos(kappa) + 1e-12 and -1e-12 <= arg(z) <= al + 1e-12):
        fail("4.1 in z"); break
    # 4.3
    a = math.sin(kappa) / 2
    if abs(abs(cmath.exp((U + s * d - U) / 2)) - math.exp(-a * s)) > 1e-12 * max(1, math.exp(-a * s)):
        fail("4.3 |exp| = e^{-as}"); break
    c = -(U.conjugate() * d).real / abs(U)
    if c > math.sin(kappa) + 1e-12:
        fail("4.3 c ≤ sin κ: c = %.5f" % c); break
    cp = c if mut == "ratio_c" else max(c, 0)
    if abs(U) ** 2 / abs(U + s * d) ** 2 > math.exp(2 * cp * s / abs(U)) * (1 + 1e-12):
        fail("4.3 ratio: c = %.4f, s/|U| = %.4f" % (c, s / abs(U))); break
    # 4.4
    beta = (3 * math.pi / 4 if mut == "beta" else 5 * math.pi / 4) + kappa / 2
    ell = lambda W: (cmath.exp(1j * beta) * W).real
    if s > 1e-6 and not ell(U + s * d) < ell(U):
        fail("4.4 ℓ along d"); break
    if lam > 1 + 1e-6 and not ell(lam * U) < ell(U):
        fail("4.4 ℓ along λ"); break
print("Lemma 4: %d samples" % n4)

# ----------------------------------------------------------------------------------------------------------
# Row 45, Lemma 5
mp.mp.dps = 20


def fast_integral(kappa, U, q, G, se):
    d = mp.exp(-1j * (mp.pi / 2 + kappa))
    z = 1 / U
    t = lambda s: 1 / (U + s * d)
    f = lambda s: abs(mp.exp(1 / (2 * t(s)) - 1 / (2 * z))) * G * abs(t(s)) ** q * abs(mp.diff(t, s))
    return mp.quad(f, mp.linspace(0, se, 12))


kappa = mp.pi / 4
q = 10
Z = mp.mpf("0.03")
a = mp.sin(kappa) / 2
b = a - (q + 2) * mp.sin(kappa) * Z
G = 1
for th in (0.0, -0.5, -1.0, -1.5):
    U = (1 / Z) * mp.exp(1j * th)
    I = fast_integral(kappa, U, q, G, 400)
    bound = G * abs(1 / U) ** (q + 2) / (a if mut == "fast_a" else b)
    ratio = I / bound
    print("fast: arg U = %5.2f  integral %.4e  bound %.4e  ratio %.3f" % (th, I, bound, ratio))
    if not I <= bound * (1 + 1e-9):
        fail("fast bound violated at arg U = %.2f: ratio %.3f" % (th, ratio))
# the slow and the b-mode bounds
for qq in (-0.5, 0.0, 1.5):
    zz = mp.mpf("0.8")
    r = mp.mpf("1e-6")
    I = mp.quad(lambda rho: rho ** qq, [r, zz])
    bound = zz ** (qq + 1) / (qq + (2 if mut == "slow_den" else 1))
    print("slow: q = %4.1f  integral %.6f  bound %.6f  ratio %.4f" % (qq, I, bound, I / bound))
    if not I <= bound * (1 + 1e-9):
        fail("slow bound violated at q = %s" % qq)
for n in (3, 10, 98):
    zz = mp.mpf("0.8")
    r = mp.mpf("1e-8")
    P = (n + 1) / mp.mpf(2)
    S = 1
    I = mp.quad(lambda rho: (rho / zz) ** P * S / rho, [r, zz])
    bound = (1 if mut == "bmode_half" else 2) / mp.mpf(n + 1) * S
    print("b-mode: n = %3d  integral %.6f  bound %.6f  ratio %.4f" % (n, I, bound, I / bound))
    if not I <= bound * (1 + 1e-9):
        fail("b-mode bound violated at n = %d" % n)

print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
