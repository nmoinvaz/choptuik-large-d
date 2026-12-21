#!/usr/bin/env python3
"""#1314: sympy and mpmath check of row 44 of proof/FORMAL.md (`DSS/CharVariable.lean`, Lemma B3.1 of proof/B3_borel.md
§2.1). It shares with the Lean proofs only the statements.

Φ(x) = ½ Log(x²/(1 − x²)), Ω = {Re x > 0} ∖ [1, ∞), Σ = {|Im w| < π/2}, Ψ(w) = e^w (1 + e^{2w})^(−1/2).
 (a) sympy: Φ′(x) = 1/(x(1 − x²)), which has no zero.
 (b) mpmath, 20000 random x ∈ Ω (including points close to the slit, the imaginary axis and ∞): Φ(x) ∈ Σ and
     Ψ(Φ(x)) = x; 20000 random w ∈ Σ: Ψ(w) ∈ Ω and Φ(Ψ(w)) = w, to 30 digits.
 (c) on (0, 1) and ℝ: Φ is real, increasing, Φ(x) → ∓∞ at 0 and 1, and Ψ(w) ∈ (0, 1).
 (d) the boundary values: Φ(x₀ + iε) for ε = 10⁻³⁰ against the claimed limits at x₀ = it (t = 0.3, 1, 5), at −it,
     and at the two sides of the slit (x₀ = 1.5, 3, 40); the real parts have the stated signs.
 (e) the control: a point of [1, ∞) (x = 2) gives Im Φ = π/2, not in Σ.

Run from lean/:   ~/venv/bin/python review/numeric_1314c.py            exit 0
Mutations, each of which must exit 1:
    --mutate=deriv_sign    (a) Φ′ = 1/(x(1 + x²))
    --mutate=denominator   (b) T = x²/(1 + x²) in place of x²/(1 − x²)
    --mutate=psi_plus      (b) Ψ with (1 + e^{2w})^(+1/2)
    --mutate=no_slit       (b) sample x with Re x > 0 only, slit included
    --mutate=axis_sign     (d) the limit at it with −iπ/2
    --mutate=slit_re       (d) the real part at the slit with the sign reversed
"""
import random
import sys

import mpmath as mp
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True
mp.mp.dps = 60


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


def T(x):
    return x ** 2 / (1 + x ** 2 if mut == "denominator" else 1 - x ** 2)


def Phi(x):
    return mp.log(T(x)) / 2


def Psi(w):
    return mp.exp(w) * (1 + mp.exp(2 * w)) ** (mp.mpf(1) / 2 if mut == "psi_plus" else -mp.mpf(1) / 2)


# (a)
xs = sp.symbols("x")
deriv = sp.simplify(sp.diff(sp.log(xs ** 2 / (1 - xs ** 2)) / 2, xs))
want = 1 / (xs * (1 + xs ** 2 if mut == "deriv_sign" else 1 - xs ** 2))
if sp.simplify(deriv - want) != 0:
    fail("(a) Φ′ = %s, want %s" % (deriv, want))
else:
    print("(a) Φ′ = 1/(x(1 − x²)) = %s" % deriv)

# (b)
rng = random.Random(1314)


def random_omega():
    while True:
        kind = rng.random()
        if kind < 0.3:
            x = mp.mpc(rng.uniform(1e-3, 50), rng.choice([-1, 1]) * 10 ** rng.uniform(-12, 1))   # near the real axis
        elif kind < 0.5:
            x = mp.mpc(10 ** rng.uniform(-12, -1), rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2))  # near the axis
        elif kind < 0.7:
            x = mp.mpc(rng.uniform(1e-3, 1e4), rng.uniform(-1e4, 1e4))                              # large
        else:
            x = mp.mpc(rng.uniform(1e-3, 3), rng.uniform(-3, 3))
        if mut == "no_slit":
            return mp.mpc(rng.uniform(1.0, 5.0), 0)
        if x.imag == 0 and x.real >= 1:
            continue
        return x


n_bad = 0
for _ in range(20000):
    x = random_omega()
    w = Phi(x)
    if not abs(w.imag) < mp.pi / 2:
        fail("(b) Φ(x) ∉ Σ at x = %s: Im = %s" % (mp.nstr(x, 8), mp.nstr(w.imag, 8)))
        n_bad += 1
    elif abs(Psi(w) - x) > mp.mpf(10) ** -25 * max(1, abs(x)):
        fail("(b) Ψ(Φ(x)) ≠ x at x = %s" % mp.nstr(x, 8))
        n_bad += 1
    if n_bad > 3:
        break
for _ in range(20000):
    a = rng.uniform(-12, 12)
    b = rng.uniform(-1, 1) * mp.pi / 2 * (1 - 10 ** -rng.uniform(1, 12))
    w = mp.mpc(a, b)
    x = Psi(w)
    if not (x.real > 0 and not (x.imag == 0 and x.real >= 1)):
        fail("(b) Ψ(w) ∉ Ω at w = %s" % mp.nstr(w, 8))
        n_bad += 1
    elif abs(Phi(x) - w) > mp.mpf(10) ** -20 * max(1, abs(w)):
        fail("(b) Φ(Ψ(w)) ≠ w at w = %s" % mp.nstr(w, 8))
        n_bad += 1
    if n_bad > 3:
        break
print("(b) 20000 points each way checked")

# (c)
prev = None
for k in range(1, 200):
    x = mp.mpf(k) / 200
    v = Phi(x)
    if abs(v.imag) > mp.mpf(10) ** -30:
        fail("(c) Φ not real on (0, 1) at %s" % x)
    if prev is not None and not v.real > prev:
        fail("(c) Φ not increasing at %s" % x)
    prev = v.real
if not (Phi(mp.mpf(10) ** -20).real < -40 and Phi(1 - mp.mpf(10) ** -20).real > 20):
    fail("(c) Φ does not tend to ∓∞ at the ends of (0, 1)")
for w in (-40, -3, 0, 2, 40):
    v = Psi(mp.mpf(w))
    if not (abs(v.imag) < mp.mpf(10) ** -30 and 0 < v.real < 1):
        fail("(c) Ψ(%s) = %s not in (0, 1)" % (w, v))
print("(c) (0, 1) <-> R checked")

# (d)
eps = mp.mpf(10) ** -30
for t in (mp.mpf("0.3"), mp.mpf(1), mp.mpf(5)):
    lim = mp.log(t ** 2 / (1 + t ** 2)) / 2 + 1j * (-mp.pi / 2 if mut == "axis_sign" else mp.pi / 2)
    v = Phi(mp.mpc(eps, t))
    if abs(v - lim) > mp.mpf(10) ** -25:
        fail("(d) Φ(it) limit at t = %s: %s, claimed %s" % (t, mp.nstr(v, 12), mp.nstr(lim, 12)))
    if not lim.real < 0:
        fail("(d) real part at it should be negative")
    v2 = Phi(mp.mpc(eps, -t))
    lim2 = mp.log(t ** 2 / (1 + t ** 2)) / 2 - 1j * mp.pi / 2
    if abs(v2 - lim2) > mp.mpf(10) ** -25:
        fail("(d) Φ(−it) limit at t = %s: %s" % (t, mp.nstr(v2, 12)))
for y in (mp.mpf("1.5"), mp.mpf(3), mp.mpf(40)):
    re = mp.log(y ** 2 / (y ** 2 - 1)) / 2 * (-1 if mut == "slit_re" else 1)
    up = Phi(mp.mpc(y, eps))
    dn = Phi(mp.mpc(y, -eps))
    if abs(up - (re + 1j * mp.pi / 2)) > mp.mpf(10) ** -25 or abs(dn - (re - 1j * mp.pi / 2)) > mp.mpf(10) ** -25:
        fail("(d) slit limits at %s: up %s, down %s, claimed Re %s" % (y, mp.nstr(up, 12), mp.nstr(dn, 12), mp.nstr(re, 12)))
    if not re > 0:
        fail("(d) real part at the slit should be positive")
print("(d) boundary values checked")

# (e)
v = mp.log(T(mp.mpc(2, 0))) / 2
if not abs(v.imag - mp.pi / 2) < mp.mpf(10) ** -30:
    fail("(e) control: Im Φ(2) = %s" % v.imag)

print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
