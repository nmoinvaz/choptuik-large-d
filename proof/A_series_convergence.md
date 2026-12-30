# A_series_convergence: the series in s at finite D converges (#1329)

Status words as in [AGENTS.md](../AGENTS.md). Code `proof/check_series_convergence.py`; its outputs are
`series_convergence_coeffs.csv`, `series_convergence_radius.csv`, `series_convergence_bound.csv` and
`series_convergence.svg`. Lean: `lean/DSS/ModeShiftConvMaj.lean`, rows 178 and 179 of [FORMAL.md](FORMAL.md).

**Verdict.** At finite D > 3 (0 < e < 1) the series in s of [A_all_modes_shift.md](A_all_modes_shift.md) section 5
converges for data φ₀ and a₀ = e^τα₀ that are bounded and analytic in a strip around the real τ axis. This is *proved*
below by hand, by majorant sequences, and was reviewed once (section 6), with a radius that is explicit and very small
(about 10⁻⁶ in X for e = 1/2, and about 4·10⁻⁵ e for small e). The observed radius is 5·10⁴ to 8·10⁵ times larger
(section 5). At e = 0 the argument fails, and the numbers show the growth that is expected there. The sum is
regular at the center (section 2). So for every D > 3 each such echoing history of the field at the center belongs to a
genuine solution near the center. *Not shown*: that it reaches the light cone, which is what picks the period.

## 1. Prior work

Nothing here is claimed as new. Convergence is what the theory of nonlinear Fuchsian equations leads one to expect.

| Work | What it states | Covers our system as written? |
|---|---|---|
| R. Gérard, H. Tahara, Publ. RIMS 29, 121 (1993), read as Theorem 1 of Tahara, arXiv 2110.08433 | (t∂_t)^m u = F(t, x, (t∂_t)^i ∂_x^α u), F holomorphic, F and its derivatives in the arguments with α ≠ 0 zero at t = 0, u = 0. If no characteristic exponent is a positive integer, there is exactly one holomorphic solution with u(0, x) = 0 | For one equation. See below |
| M. S. Baouendi, C. Goulaouic, Comm. Pure Appl. Math. 26, 455 (1973) | linear equations of this type; the text was not read, only secondary sources | Linear only |
| H. Yamane, arXiv math/0601308, Proposition 4.1 | `t v_tt + 2 v_t` = a quadratic nonlinearity: a unique analytic solution for analytic v(0, x), by the theorem of Gérard and Tahara | One equation |
| S. Kichenassamy; A. D. Rendall (arXiv gr-qc/0109011, gr-qc/0004044, 1709.09710), introductions only | Fuchsian form `t∂_t u + N(x) u = t f(...)`, used for singularities in gravity | First-order systems; ours has two τ-derivatives |

Our wave equation times X has the form of the first row, once the start φ₀ is subtracted, with the exponents 0 and −(1 −
e)/(2e), and neither is a positive integer. It is coupled to two equations of first order in X, for a and 𝓔, and the
theorem as stated is for one equation. Section 4 proves the statement for the three equations together, with an explicit
radius.

## 2. The scaled system

With ζ = φ_s, S = κ² + 2esζ² the three equations of section 5 of the other note read, coefficient by coefficient in s,
as there. Put α = e^{−τ} a, E = e^{−2τ} 𝓔, κ = e^{−τ} k, S = e^{−2τ} 𝒮, s = e^{2τ} X, θ = ∂_τ, e₁ = e/(1−e).
Every factor e^{±τ} cancels, so the data a₀, φ₀ need only be bounded and analytic. Stage n computes, in this order:

- a_n = −(1/n) Σ_{j<n} 𝓔_{n−1−j} a_j
- k_n = Σ_{j≤n} a_{n−j} (θ − 2j) φ_j
- 𝒮_n = Σ_j k_j k_{n−j} + 2e Σ_{i+l=n−1} (i+1)(l+1) φ_{i+1} φ_{l+1}
- (1 + 2e₁(n+1)) 𝓔_n = 𝒮_n/2 + 2e₁ Σ_{j<n} 𝓔_j (𝒮/2 − 𝓔)_{n−1−j}
- (n+1)(1 + e + 2en) φ_{n+1} = Σ_j a_{n−j} (θ − 1 − 2j) k_j − 2e Σ_{j=1}^{n} j φ_j 𝓔_{n−j}

The momentum constraint a(θ − 2 − 2X∂_X)𝓔 = k φ_X (1 − e + 2eX𝓔) follows from the others (the proposition above).
`check_series_convergence.py` holds it to a relative residual of at most 3·10⁻¹⁰⁴ (cos, e = 1/2) and 10⁻⁶² in
every case (`series_convergence_coeffs.csv`, column `resid`).

**Regular at the center.** Here s = r²/(2n) with n = D − 2, and c = α/a in the polar-areal metric −α²dt² + a²dr² + r²dΩ.
The metric equation above is the equation of a with a² = 1 + 2e₁sE (*checked symbolically*,
`check_series_convergence_second.py`; [A_all_spacetime.md](A_all_spacetime.md) has the same form with u = 2es/t²). So
where the series converge, φ, α and a are analytic in r² and a = 1 at r = 0: the solution is smooth at the center.

**Limit of that check.** The constraint does not see the sign of the shift law α_s = −Eα, since a factors out of it. The
sign is taken as given in the note above and is not tested by the constraint. The proof of section 4 uses absolute
values only, so convergence does not depend on it. The controls `momentum`, `wave` and `metric` (section 6) break the
constraint; no control breaks that sign.

## 3. Norms and the first lemma

For 0 < δ ≤ ρ₀ let ‖f‖_δ be the supremum of |f| over |Im τ| ≤ ρ₀ − δ. Cauchy's estimate gives, for 0 < d < δ,
‖θf‖_δ ≤ ‖f‖_{δ−d}/d. At stage n take d = δ/(n+2). Then (1 + 1/(n+1))^m ≤ e² < 8 for m ≤ 2n+1, with Euler's e². (Here
e² is the square of the base of the logarithm, not of e = 1/(D − 2).) Let A = ‖a₀‖, B = ‖φ₀‖ on the strip of width ρ₀,
and c = 8 + 2ρ₀.

**Lemma 1.** Define F, G, H, P, Σ by the recursions with equality (the code's `majorant()`), with F₀ = B, G₀ = A:

- G_n = (1/n) Σ_{j<n} P_{n−1−j} G_j
- H_n = (n+2) c Σ_j G_{n−j} F_j
- Σ_n = Σ_j H_j H_{n−j} + 2e Σ_{i+l=n−1} (i+1)(l+1) F_{i+1} F_{l+1}
- P_n = [Σ_n/2 + 2e₁ Σ_{j<n} P_j (Σ_{n−1−j}/2 + P_{n−1−j})] / (1 + 2e₁(n+1))
- F_{n+1} = [(n+2) c Σ_j G_{n−j} H_j + 2e Σ_{j=1}^{n} j F_j P_{n−j}] / ((n+1)(1 + e + 2en))

Then for every δ ∈ (0, ρ₀]: ‖φ_n‖_δ ≤ F_n δ^{−2n}, ‖a_n‖_δ ≤ G_n δ^{−2n}, ‖k_n‖_δ ≤ H_n δ^{−2n−1},
‖𝓔_n‖_δ ≤ P_n δ^{−2n−2}, ‖𝒮_n‖_δ ≤ Σ_n δ^{−2n−2}.

*Proof.* Induction on n, in the order of stage n. For k_n, one θ costs ‖φ_j‖_{δ−d}/d ≤ e²(n+2) F_j δ^{−2j−1}, and the
term 2jφ_j costs at most 2ρ₀(n+2) F_j δ^{−2j−1}, since δ ≤ ρ₀ and j ≤ n; this is the factor c. The same count gives
(θ − 1 − 2j)k_j ≤ (n+2) c H_j δ^{−2j−2} in the φ_{n+1} equation. The other equations have no derivative. The powers of δ
add up as the exponents say. ∎

Status: *proved* (by hand). The bound is an inequality for each n; the code's `class_check` evaluates both sides to
n = 400 as a check of the algebra below, not as part of the proof.

## 4. The convolution lemma, the class, and the radius

**Lemma 2 (convolution).** For a, b ∈ {2, 3} and n ≥ 0,
Σ_{i+k=n} (i+1)^{−a} (k+1)^{−b} ≤ 32 (n+1)^{−min(a,b)}.

*Proof.* In each term one of the two indices has index+1 ≥ (n+1)/2. That term is at most 2^b (n+1)^{−b} (i+1)^{−a} (or
the same with a and b exchanged), and Σ (i+1)^{−2} ≤ 2. This gives 2·2^b (n+1)^{−b} + 2·2^a (n+1)^{−a} ≤ 32
(n+1)^{−min(a,b)}. ∎ *Proved* by hand and in Lean (`conv_bound`, `conv_class`; row 178). `all` and `bound` print the
worst ratio of the two sides for n ≤ 400 (0.1099, the line `convolution lemma`).

**The class.** For n ≥ 1 look for constants f, g, h, s, p and K with

- F_n ≤ f K^{n−1} (n+1)^{−3}, G_n ≤ g K^{n−1} (n+1)^{−3},
- H_n ≤ h K^{n−1} (n+1)^{−2}, Σ_n ≤ s K^{n−1} (n+1)^{−2}, P_n ≤ p K^{n−1} (n+1)^{−3}.

With H₀ = 2cAB, Σ₀ = H₀², P₀ = Σ₀ / (2(1 + 2e₁)), R₀ = Σ₀/2 + P₀, take

| Constant | Value |
|---|---|
| f | 32 c² A² B / (1 + e) |
| g | 8 P₀ A |
| h | 3c (Bg + Af) |
| s | 2 (2 H₀ h + 2e κ f²), κ = 32 |
| p | s/(2e₁) + 8 P₀ R₀ |
| r̂ | s/2 + p |

The base cases n = 1 hold with equality for F₁ and G₁ (F₁ = f/8, G₁ = g/8) and by the choice of h, s, p. The step from
n−1 to n is closed by Lemma 2 and five conditions on K. Each was derived by hand, in the order G_n, H_n, Σ_n, P_n,
F_{n+1} of the stage:

1. κ g f / K ≤ B g + A f (for H; uses (n+2)/(n+1) · 2 ≤ 3 for n ≥ 2).
2. κ h² / K ≤ 2 H₀ h + 2 e κ f² (for Σ).
3. (4/K) [P₀ r̂ + R₀ p + κ p r̂ / K] ≤ p/2 (for P; uses (n+1)²/n² ≤ 9/4 ≤ 4 and 2e₁/(1 + 2e₁(n+1)) ≤ 1/(n+1)).
4. g K ≥ 2 [P₀ g + A p + κ p g / K] (for G; uses (n+1)³/n⁴ ≤ 27/16 ≤ 2 for n ≥ 2).
5. f K ≥ (81c/(16e)) [g H₀ + A h + κ g h / K] + (27/16) f [P₀ + κ p / K] (for F; uses
   (n+1)(1 + e + 2en) ≥ 2en(n+1), max over n ≥ 1 of (n+2)⁴/(n(n+1)³) = 81/8, 2e/(1 + e + 2en) ≤ 1/2 and
   (n+2)³/(n+1)³ ≤ 27/8).

Conditions 1 to 3 hold for large K, and 4 and 5 are of the form (increasing in K) ≥ (decreasing in K), so the admissible
K form a ray. `constants()` finds its left end by bisection in floating point (the values below are not rounded
outward). The theorem needs only that some K satisfies the five, and any larger K does too.

**Theorem (status: *proved* by hand; with the five conditions checked as numbers).** Let 0 < e < 1, and let a₀, φ₀ be
analytic and bounded on |Im τ| ≤ ρ₀. Take K as above. Then for each δ ∈ (0, ρ₀] the series Σ φ_n X^n, Σ a_n X^n,
Σ 𝓔_n X^n converge absolutely and uniformly on |Im τ| ≤ ρ₀ − δ, |X| < δ²/K. Their sums are analytic, and they solve the
wave, metric and shift equations, and by section 2 the constraint.

*Proof.* Lemma 1 and the class give ‖φ_n‖_δ ≤ f K^{n−1} δ^{−2n}, and likewise for a_n and 𝓔_n. So the series have
radius at least δ²/K in X, uniformly on the strip. Termwise differentiation holds by the same bound. The equations hold
coefficient by coefficient, and so hold for the sums. ∎

*Assumed*: the data are analytic and bounded in the strip. Invertibility of α₀ is not needed for the series. The
radius is δ²/K in X, and |s| < e^{2τ} δ²/K at real τ with δ = ρ₀.

**Size of K.** K·e stays between 2.3·10⁴ and 8·10⁵ for e from 1/2 to 10⁻⁴ (`series_convergence_bound.csv`), so
K = O(1/e). The gain (1 + e + 2en)(n+1) ~ 2en² is the source of that: the F step divides by it, and the conditions 5
carry the factor 81c/(16e). At e = 0 the gain is only n+1 against two derivatives. The class needs a gain that grows
like n², which is what the factor 1/e in condition 5 stands for. Without it the estimate gives no radius, and the
control of section 5 shows growth of that kind.

## 5. The numbers

Every figure in this section is in the CSVs named above, written by `check_series_convergence.py all`. The data are
φ₀ = cos τ, α₀ = e^{−τ} (a₀ = 1) at e = 1/2 and other e; `mix` is a sum of three cosines; `pole` is the Poisson kernel
truncated at 40 modes with r = 0.35, which is analytic in a strip and not entire. Arithmetic is python-flint balls at
256 bits (two precisions, 256 and 384, for the first and sixth row). Column `root` is ‖φ_N‖₁^{1/N}, with ‖·‖₁ the sum of
the moduli of the Laurent coefficients, which bounds the sup over real τ. `R_obs` = 1/root is an estimate at finite N,
not a limit. `growth` is root(N) / root(N/2).

| case | e | N | root | growth | R_obs | K | R_proved | R_obs / R_proved |
|---|---|---|---|---|---|---|---|---|
| cos | 1/2 | 60 | 3.330 | 1.100 | 3.00·10⁻¹ | 1.60·10⁶ | 1.40·10⁻⁶ | 2.1·10⁵ |
| cos | 1/4 | 60 | 6.293 | 1.151 | 1.59·10⁻¹ | 2.05·10⁶ | 1.10·10⁻⁶ | 1.4·10⁵ |
| cos | 1/8 | 60 | 11.47 | 1.225 | 8.72·10⁻² | 2.50·10⁶ | 9.01·10⁻⁷ | 9.7·10⁴ |
| cos | 1/16 | 60 | 19.68 | 1.326 | 5.08·10⁻² | 3.05·10⁶ | 7.37·10⁻⁷ | 6.9·10⁴ |
| cos | 1/32 | 60 | 31.06 | 1.461 | 3.22·10⁻² | 3.88·10⁶ | 5.80·10⁻⁷ | 5.6·10⁴ |
| cos | 1/50 | 60 | 39.56 | 1.561 | 2.53·10⁻² | 2.23·10⁶ | 4.48·10⁻⁷ | 5.6·10⁴ |
| mix | 1/2 | 40 | 5.794 | 1.100 | 1.73·10⁻¹ | 2.71·10⁶ | 2.07·10⁻⁷ | 8.3·10⁵ |
| mix | 1/50 | 40 | 51.87 | 1.562 | 1.93·10⁻² | 8.56·10⁶ | 6.57·10⁻⁸ | 2.9·10⁵ |
| pole | 1/2 | 24 | 4.904 | 1.142 | 2.04·10⁻¹ | 1.13·10⁶ | 3.18·10⁻⁷ | 6.4·10⁵ |
| pole | 0 (control) | 24 | 50.37 | 1.981 | 1.99·10⁻² | none | none | none |

**What the observed radius is.** In s/t² it is 1/(2(D − 2)), the light cone r = |t|, moved by the solution's gravity
(`series_edge.py`, `series_edge.csv`). All distances here are x² = r²/t² = 2s/(et²).

- Without gravity the terms are known in closed form. With φ₀ = cos τ the coefficient n of X is a product over j < n of
  (2j − i)(2j + 1 − i)/((j + 1)(1 + e + 2ej)), so the series is a hypergeometric function of x², singular at x² = 1
  only.
- With gravity, the root test at order 60 gives what those terms give at the same order, times the place of the
  solution's own light cone. That place is the closed ray dx/dτ = 1/a − x, found from a without using the terms of φ.
  The bar, the
  cone's range widened by 0.01, was set after trial runs at D = 4, 10 and 34.

| D | read from 60 terms | the same without gravity | ratio | light cone of the solution |
|---|---|---|---|---|
| 4 | 1.2010 | 1.1606 | 1.0348 | 1.0365 to 1.0751 |
| 6 | 1.2712 | 1.2347 | 1.0296 | 1.0257 to 1.0621 |
| 10 | 1.3945 | 1.3672 | 1.0199 | 1.0149 to 1.0380 |
| 18 | 1.6264 | 1.6061 | 1.0126 | 1.0080 to 1.0208 |
| 34 | 2.0605 | 2.0446 | 1.0078 | 1.0042 to 1.0109 |
| 52 | 2.5276 | 2.5130 | 1.0058 | 1.0027 to 1.0071 |

This is *numerical evidence* that the series holds out to the light cone, not a proof. The readings at order 60 are far
from the limit at large D (2.5 at D = 52), which is why the closed form is needed to compare. A pole or cut at complex s
nearer than the cone is not excluded by a proof.

What the numbers do and do not show:

- The observed radius is at least the proved one in every row, as it must be. The check can fail: the control `bound`
  (section 6) makes the majorant exceed the class.
- The root test alone does not separate convergence from divergence at N = 60. Its growth rises as e falls, from 1.100
  at e = 1/2 to 1.561 at e = 1/50, and the e = 0 control (1.981 at N = 24) is not far above it. The theorem is what
  settles convergence at e > 0. The rise is consistent with a radius that shrinks with e, which the bound also has.
- The e = 0 control uses the truncated Poisson kernel because entire data (cos τ) at e = 0 would converge, and
  strip-analytic data are the case where the heat-like gain (n+1)φ_{n+1} ≈ a₀² θ²φ_n gives factorial growth. Its growth
  of 1.981 over orders 12 to 24 only fits that; it does not prove divergence.
- The proved radius is not tight: R_obs/R_proved runs from 5.6·10⁴ to 8.3·10⁵. This bound is for existence of the
  solution and is not meant to locate the singularity.
- **Not done**: a stored real solution at one finite D. The data are the analytic ones above. Whether the solutions
  that are regular at the center have φ₀ bounded in a strip is not tested here.

The picture gives each e by its dimension D = 2 + 1/e.

![How fast the terms grow by order, and how far out the series is safe](series_convergence.svg)

## 6. Commands and controls

From the repository root, with python-flint 0.9.0. The script needs no 80-bit longdouble.

| Command | Exit | Decisive line |
|---|---|---|
| `python3 proof/check_series_convergence.py all` | 0 | `pass` (about 9 min on 3 processes) |
| `python3 proof/check_series_convergence.py all --check` | 0 | `pass`; compares the CSVs to 10⁻⁶ relative |
| `all --only cos:1/2 --mutate=momentum` | 1 | constraint residual 96 at n = 60 |
| `... --mutate=wave` | 1 | constraint residual 2.1·10⁻² at n = 60 |
| `... --mutate=metric` | 1 | constraint residual 2.65 at n = 60 |
| `... --mutate=gain` | 1 | root grows 2.084-fold from n = 30 to 60, over 1.6 |
| `bound --mutate=bound` | 1 | class bound fails for S and P at e = 1/1000, ratio 10¹⁵⁰ |
| `bound --mutate=conv` | 1 | convolution lemma, worst ratio 3.517 |
| `bound --mutate=kappa` | 1 | convolution lemma, worst ratio 41.775 |
| `python3 proof/check_series_convergence_second.py` | 0 | `pass` (about a minute); a second program that shares only the CSVs |
| `... --mutate=drop` | 1 | constraint residual 1.6·10⁻² at e = 1/2 |
| `... --mutate=bound` | 1 | at K/10⁶ the majorant leaves the class |
| `... --mutate=center` | 1 | the equation of a is not met |
| `python3 proof/series_edge.py --check` | 0 | `pass` (about 25 s) |
| `... --mutate=dim` | 1 | D + 1 in the closed form: the ratio leaves the cone's range |
| `... --mutate=ray` | 1 | the ray sent the other way |
| `python3 proof/plot_series_convergence.py --check` | 0 | `pass`; the picture is what the CSVs give |

The second program computes φ₀ to φ₁₆ at e = 1/2, 1/8 and 1/50 in another arithmetic (within 5·10⁻¹⁰ of the CSV, the
digits stored there), K from the five conditions (all six rows), and the majorant to order 120. In the same review the
two lemmas and the five conditions were derived again by hand.

Thresholds written before the run: root growth at most 1.6, residual at most 10⁻⁴⁰, agreement of the two precisions at
most 10⁻⁴⁰, control growth at least 1.6.

## 7. Lean

`lean/DSS/ModeShiftConvMaj.lean` proves, without `sorry` and with the three standard axioms only
(`review/Axioms_leanconvmaj.lean`): `sum_inv_sq` (Σ_{i<m} (i+1)⁻² ≤ 2 − 2/(m+1)), `sum_inv_pow`, `split_term`,
`conv_bound`, `conv_class` (Lemma 2), and `quad_class`: a nonnegative sequence with u₀ = 0, u₁ ≤ x/4 and
u_n ≤ Σ_{i+k=n} u_i u_k stays under x K^{n−1} (n+1)^{−2} when K ≥ 32x. `review/MustFail_leanconvmaj.lean` has one false
statement for each of the six theorems with a proof script, and 8 errors in all.

Not formalized: the five coupled sequences of section 4, the Cauchy estimates, and the passage from the bound to the
analytic sums. Lean covers the scalar inequality at the center of the closure, not the theorem.

## 8. What is not shown

- That the solution reaches the light cone (section 5 has numerical evidence) and is smooth there. This is what selects
  the data and the period.
- That the stored solutions have φ₀ and a₀ analytic in a strip. This was not measured.
- Convergence at e = 0, and anything at e = 0 beyond the control of section 5.
- The sign of the shift law, which the constraint does not test (section 2).
- Sharp constants.
