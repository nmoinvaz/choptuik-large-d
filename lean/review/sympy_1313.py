#!/usr/bin/env python3
"""#1313: sympy and mpmath check of rows 49–51 of proof/FORMAL.md (`DSS/KolExponents.lean`, `DSS/KellerSegel.lean`,
`DSS/FreeFieldFacts.lean`). It shares with the Lean proofs only the statements.

Row 49 (Kol's exponents). From the polynomial P(s) = s² + n s + 2n alone:
 (a) its roots are (−n ± √(n² − 8n))/2, and s₊ expands in 1/n as −2 − 4/n − 16/n² − 80/n³ − 448/n⁴ − …, by sympy's series
     and by the fixed-point iteration s = −2 − s²/n (a second method, no square root), to order n⁻⁹;
 (b) |s₊ − (−2 − 4/n − 16/n² − 80/n³)| ≤ 1032/n⁴ for n = 16 … 10⁶ and n⁴ (s₊ − that) → −448 (mpmath, 100 digits at n = 10⁹);
 (c) P(s)/n → s + 2 (sympy limit).
Row 50 (the explicit Keller–Segel profile). With S₀ = 4/(D − 2 + x²) from the note's script (explicit_profile.py,
linearization_check.py): (d) the steady residual is 0, and at α the residual is −(α − 2) S₀; (e) ψ_g = 2 S₀ + x S₀′ has
the linearized residual −2 (λ − 1) ψ_g = −16 (λ − 1)(D − 2)/q², so 0 at λ = 1 and −24 (D − 2)/(5 q²) at λ = 1.3
(the note's printed output); (f) S₀(0) = 4/(D − 2) = 2z/D at z = 2D/(D − 2) and x² S₀ → 4.
Row 51 (free-field facts). (g) mpmath: with s = iμω, C(1, s) = Γ(s + ½)/(Γ((1+s)/2) Γ(1 + s/2)) is the coefficient of
(1 − t)^(−1/2−s) in ₂F₁((1+s)/2, (2+s)/2; 1; t) as t → 1 (checked at t = 1 − 10⁻⁴⁰, to 10⁻¹⁹ relative), and non-zero
(|C| ≥ 0.1 for μ = 1, 3, 5 and ω = 0.3 … 4); (h) Σ_{k ≥ N} C(k, N) λ^(k−N) = (1 − λ)^(−N−1) for real and complex λ,
N = 0 … 9, by direct summation of 4000 terms (|λ| ≤ 0.8), and 2^(N+1) at λ = 1/2.

Run from lean/:   ~/venv/bin/python review/sympy_1313.py            exit 0
Mutations, each of which must exit 1:
    --mutate=coef80      (a) 79 in place of 80
    --mutate=bound_small (b) 100 in place of 1032
    --mutate=limit_s     (c) the limit s in place of s + 2
    --mutate=geom        (d) D in place of D + 1 in the profile equation
    --mutate=lam13       (e) ψ_g as a solution at λ = 1.3
    --mutate=cross       (f) z = 2D/(D + 2)
    --mutate=kappa2      (g) C(2, s) in place of C(1, s)
    --mutate=series_N    (h) (1 − λ)^(−N) in place of (1 − λ)^(−N−1)
"""
import sys

import mpmath as mp
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


# ---- (a)–(c): row 49
n, s, x = sp.symbols("n s x", positive=True)
P = s ** 2 + n * s + 2 * n
roots = sp.solve(P, s)
sp_plus = (-n + sp.sqrt(n ** 2 - 8 * n)) / 2
if not any(sp.simplify(r - sp_plus) == 0 for r in roots):
    fail("(a) s_plus is not a root of P")
ser = sp.series(sp_plus.subs(n, 1 / x), x, 0, 10).removeO()
coef = [sp.nsimplify(ser.coeff(x, j)) for j in range(0, 10)]
c3 = 79 if mut == "coef80" else 80
want = [-2, -4, -16, -c3] + [-448]
if coef[:5] != [sp.Integer(v) for v in want]:
    fail("(a) series coefficients %s, want %s" % (coef[:5], want))
# second method: fixed point of s = -2 - s^2 x, as a series in x = 1/n
t = sp.Integer(-2)
for _ in range(12):
    t = sp.expand(-2 - sp.expand(t ** 2) * x)
    t = sum(t.coeff(x, j) * x ** j for j in range(0, 10))
fp = [t.coeff(x, j) for j in range(0, 10)]
if fp != coef:
    fail("(a) fixed-point series %s differs from sympy's %s" % (fp, coef))
print("(a) s_plus series:", [int(c) for c in coef[:6]])

mp.mp.dps = 50
bnd = 100 if mut == "bound_small" else 1032
for nn in [16, 17, 20, 32, 100, 10 ** 3, 10 ** 4, 10 ** 6]:
    nn = mp.mpf(nn)
    sp_ = (-nn + mp.sqrt(nn ** 2 - 8 * nn)) / 2
    a = -2 - 4 / nn - 16 / nn ** 2 - 80 / nn ** 3
    if abs(sp_ - a) > bnd / nn ** 4:
        fail("(b) |s_plus - a| = %s > %s/n^4 at n = %s" % (mp.nstr(abs(sp_ - a), 5), bnd, nn))
mp.mp.dps = 100
nn = mp.mpf(10) ** 9
lim = nn ** 4 * ((-nn + mp.sqrt(nn ** 2 - 8 * nn)) / 2 - (-2 - 4 / nn - 16 / nn ** 2 - 80 / nn ** 3))
if abs(lim + 448) > mp.mpf(10) ** -4:
    fail("(b) n^4 (s_plus - a) -> %s, want -448" % mp.nstr(lim, 12))
print("(b) n^4 (s_plus - a) at n = 1e9 (the next term is -2688/n):", mp.nstr(lim, 12))

nlim = sp.symbols("N", positive=True)
lim_c = sp.limit((s ** 2 + nlim * s + 2 * nlim) / nlim, nlim, sp.oo)
want_c = s if mut == "limit_s" else s + 2
if sp.simplify(lim_c - want_c) != 0:
    fail("(c) P(s)/n -> %s, want %s" % (lim_c, want_c))
print("(c) P(s)/n ->", lim_c)

mp.mp.dps = 50
# ---- (d)–(f): row 50
D, lam, al = sp.symbols("D lam alpha", positive=True)
q = D - 2 + x ** 2
S0 = 4 / q
S1 = sp.diff(S0, x)
S2 = sp.diff(S0, x, 2)
geo = D if mut == "geom" else D + 1
res_al = sp.simplify(S2 - (al * S0 - D * S0 ** 2 + x * S1 * (1 - S0) - geo * S1 / x))
if sp.simplify(res_al.subs(al, 2)) != 0:
    fail("(d) the steady residual at alpha = 2 is %s" % sp.factor(res_al.subs(al, 2)))
if sp.simplify(res_al + (al - 2) * S0) != 0:
    fail("(d) the residual at alpha is %s, not -(alpha - 2) S0" % sp.factor(res_al))
psi = 2 * S0 + x * S1


def lin(l):
    return sp.simplify(sp.diff(psi, x, 2) + (D + 1) * sp.diff(psi, x) / x + (S0 - 1) * x * sp.diff(psi, x)
                       + (2 * D * S0 + x * S1 - 2 - 2 * l) * psi)


if sp.simplify(lin(1)) != 0:
    fail("(e) psi_g does not solve the linearized equation at lam = 1: %s" % sp.factor(lin(1)))
r13 = sp.factor(lin(sp.Rational(13, 10)))
if mut == "lam13":
    if r13 != 0:
        fail("(e) psi_g taken as a solution at 1.3 leaves %s" % r13)
elif sp.simplify(r13 + sp.Rational(24, 5) * (D - 2) / q ** 2) != 0:
    fail("(e) the residual at 1.3 is %s, not -24 (D - 2)/(5 q^2)" % r13)
if sp.simplify(psi - 8 * (D - 2) / q ** 2) != 0:
    fail("(e) psi_g is not 8 (D - 2)/q^2")
zc = 2 * D / (D + 2) if mut == "cross" else 2 * D / (D - 2)
if sp.simplify(2 * zc / D - S0.subs(x, 0)) != 0:
    fail("(f) 2 z/D = %s differs from S0(0) = %s" % (sp.simplify(2 * zc / D), S0.subs(x, 0)))
if sp.limit(x ** 2 * S0, x, sp.oo) != 4:
    fail("(f) x^2 S0 does not tend to 4")
print("(d)-(f): residual at 1.3 =", r13)

# ---- (g), (h): row 51
mp.mp.dps = 50


def C(nn, sv):
    return mp.gamma(mp.mpf(nn + 1) / 2) * mp.gamma(sv + 1 - mp.mpf(nn) / 2) / (mp.gamma((1 + sv) / 2) * mp.gamma((2 + sv) / 2))


nsel = 2 if mut == "kappa2" else 1
smallest = mp.inf
for mu in (1, 3, 5):
    for w in (mp.mpf("0.3"), mp.mpf(1), mp.mpf("1.7"), mp.mpf("3.82"), mp.mpf(4)):
        sv = 1j * mu * w
        Cv = C(nsel, sv)
        smallest = min(smallest, abs(Cv))
        a, b = (1 + sv) / 2, (2 + sv) / 2
        tt = 1 - mp.mpf(10) ** -40
        # the coefficient of (1 - t)^(-1/2 - s) in 2F1(a, b; 1; t), read at t near 1
        coeff = mp.hyp2f1(a, b, 1, tt) * (1 - tt) ** (mp.mpf(1) / 2 + sv)
        if abs(coeff - Cv) > mp.mpf(10) ** -17 * abs(Cv):
            fail("(g) mu=%d w=%s: coefficient %s differs from C(%d, s) = %s" % (mu, w, mp.nstr(coeff, 12), nsel, mp.nstr(Cv, 12)))
if smallest < 0.1:
    fail("(g) |C(1, s)| = %s < 0.1" % mp.nstr(smallest, 5))
print("(g) smallest |C(1, i mu w)| over mu = 1, 3, 5, w = 0.3 ... 4:", mp.nstr(smallest, 8))

mp.mp.dps = 30
for Nn in range(0, 10):
    for lv in (mp.mpf("0.5"), mp.mpf("-0.7"), mp.mpc("0.3", "0.4"), mp.mpc("-0.5", "0.6"), mp.mpc("0.8", 0)):
        tot = mp.mpf(0)
        for k in range(Nn, 4000):
            tot += mp.binomial(k, Nn) * lv ** (k - Nn)
        want = (1 - lv) ** (-(Nn if mut == "series_N" else Nn + 1))
        if abs(tot - want) > mp.mpf(10) ** -15 * abs(want):
            fail("(h) N=%d lambda=%s: sum %s, want %s" % (Nn, lv, mp.nstr(tot, 12), mp.nstr(want, 12)))
    h = sum(mp.binomial(k, Nn) * mp.mpf("0.5") ** (k - Nn) for k in range(Nn, 4000))
    if abs(h - mp.mpf(2) ** (Nn + (0 if mut == "series_N" else 1))) > mp.mpf(10) ** -15 * h:
        fail("(h) at lambda = 1/2 the sum is %s, want 2^(N+1) at N = %d" % (mp.nstr(h, 12), Nn))
print("(h) binomial series checked for N = 0 ... 9")

print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
