# EXISTENCE_CONE: toward an existence proof of solution 1 by the cone route, D = 4 and D = 3.46 (#1335)

**Verdict.** Not proved. The closing test passes at D = 4 (5.3×10⁻⁵, where 1 is allowed) and at D = 3.46 (0.142) with
constants S and K₂ that were measured in float64. With Hernanz's proved constants it fails by factors of 10⁹ and 10¹¹.
A proof needs proved constants of about the measured size, and the distance of the orbit to the stored field in the norm
that [RING_END_PROOF.md](RING_END_PROOF.md) uses. *Numerical evidence.*

Issue [#1335](https://github.com/nmoinvaz/choptuik-large-d/issues/1335). This note is stage 1: the theorem on paper,
with every bound the code must supply, at real k = D − 2 in (1, 2]. Nothing in it is certified: §6.4 gives what the code
ran and what each number is. The status of each line is one of AGENTS.md's words (*proved* by hand, *checked
symbolically*, *certified*, *conditional*, *numerical evidence*), or **to supply**: a bound that a program has to
enclose, with its code named in the last column of §5.

The method is that of M. Hernanz's technical report of 22 December 2026 (Hernanz), which treats D = 4 (k = 2): cone
data on analytic ellipses, a multiple-shooting Newton–Kantorovich argument on the half-period map, and a majorant on
profiles over shells of the ellipse for every constant of the argument. Hernanz's text was read in full. None of his
programs was run. Where the text below says "Hernanz (n)" it means his equation or lemma n, quoted as data. At k ≠ 2 the
equations, the operator list and the bounds differ from his, and the differences (§2, §5) are derived here.

## 1. What is to be proved

Let k = D − 2, 1 < k ≤ 2, and let N_k be the map of §2. The half-period map is Φ_T, the semiflow of
`∂σ x = ∂s((1 − s) x) + N_k(x)` on analytic cone data x = (q, W), and J(q, W) = (−q, W).

**Theorem (to be certified at D = 4, then at D = 3.46).** There are T > 0 and x₀ ∈ X = A(E_η*)² with J Φ_T(x₀) = x₀,
within a stated distance r of a stated polynomial candidate x̄ (an enclosure of x₀ and of T), with 2T the minimal
period. The echoing period is Δ = 2T − 2∫₀ᵀ W(σ, 0) dσ (checked symbolically for every real k, §2), enclosed with T.

What the code would prove, if every row of §5 is supplied, is this existence statement for the cone-data equations. It
does not prove the spectral count (Hernanz §6), the threshold hypersurface, or that the solution is the one the stored
solution approximates, except through the distance of stage 6. A statement about D = 3.46 is a statement about the
equations continued in D (§2), not about a spacetime in a whole number of dimensions.

Stored values at D = 4 to compare with (data, from Hernanz and from `hp/data`): T = 1.0575045656374633 (his enclosure
[1.05750456563746331, …32]), Δ = 3.445452402227821…822, and the largest half-period multiplier μ₁ ∈ [100.1487,
100.1582].

## 2. The equations at real k

Notation: s ∈ E_η, s = 0 the centre, s = 1 the anchor; A_p f(s) = ∫₀¹ θᵖ f(θ s) dθ = s^{−p−1} ∫₀ˢ tᵖ f(t) dt, the
inverse of `s ∂s + (p + 1)` on functions analytic at 0; Ψ = A₁q.

| Function | Defining equation at real k | Operator | ‖A_p‖ | At k = 2 |
|---|---|---|---|---|
| ρ = s a | ρ″ = W ρ′ − (2/k) Ψ² ρ, ρ′(0) = 1 (a = A₀ρ′) | A₀, A₁ | 1, 1/2 | Hernanz (14) |
| ĉ = a′/a, c = s ĉ | ĉ = A₁[W(1 + c) − (2/k) s Ψ² − s ĉ²] | A₁ | 1/2 | Hernanz (11) |
| χ = exp ∫ κ, κ = W − 2ĉ | χ = 1 + s A₀[κ χ] | A₀ | 1 | same |
| β | β + k A_{k−2}[c β] = (k − 1) A_{k−2} χ | A_{k−2} | 1/(k − 1) | A₀ |
| Z | Z + (k/2) A_{k/2−1}[c Z] = (k/2) A_{k/2−1}[β Ψ] | A_{k/2−1} | 2/k | A₀ |
| M̂ | M̂ + (k − 1) A_k[c M̂] = (2/k) A_k[Ψ² β/χ] | A_k | 1/(k + 1) | A₂ |
| β̂ = (β − 1)/s | β̂ = A_{k−1}[(k − 1) χ̂ − k ĉ β], χ̂ = A₀[κ χ] | A_{k−1} | 1/k | A₁ |

The cone map:

```
G   = β Ψ − (1 + c) Z                      Z′ = (k/2) G / s        Ψ′ = (q − 2Ψ) / s
β′  = (k − 1)(χ̂ − β̂) − k ĉ β
c′  = W (1 + c) − (2/k) s Ψ² − ĉ (1 + c)
N_q = (k/2) [β′ Ψ + β̂ (q − 2Ψ) − c′ Z − (k/2) ĉ G] + (k/2 − 1)(Ψ′ − Z′)
N_W = −2 Z Ψ + k (k − 1) χ M̂
```

`∂σ q = ∂s((1 − s) q) + N_q`, `∂σ W = ∂s((1 − s) W) + N_W`; the scale equation is d ln ℓ/dσ = −1 + W(σ, 0) for every k.

Status of §2:

- The derivation of every cone equation and of N from the covariant equations Ric = 2 dφ dφ in D = k + 2 for real k:
  *checked symbolically* (warped-product Ricci formulas against the explicit metric at k = 2, 3; then exact reduction of
  every second derivative and evaluation at random jets in 40-digit arithmetic, largest residual 7.4e-40 over k = 2,
  3/2, 23/20, 7/5, 9/5, 3), `solver/rt/cone_realD_check.py`, which with `--mutate=` on each coefficient exits 1.
  Evaluation at random jets is a check, not a proof; the identities are polynomial in finitely many jet variables, so a
  proof is a finite symbolic computation that has not been run.
- The regularized forms in the last row and in `β′`, and the split of N_q above, are derived here by hand from the
  `β` equation (put β = 1 + s β̂, divide by s) and are *checked* by `cone_cert_bounds.py ident` in float64 (§6.1).
- At k = 2 these equations are Hernanz (11)–(12): `cone_realD_check.py` writes (11)–(12) literally and finds the same
  residuals. The extra term `(k/2 − 1)(Ψ′ − Z′)` of N_q has coefficient 0 at k = 2 and **does not occur in his text**.
  For k < 2 it contains two divisions by s (in Ψ′ and Z′), of functions that vanish at s = 0. They are bounded by
  the maximum modulus principle (B6 below), not by a hat equation.
- The operators that change with k are A_{k−2} (norm 1/(D − 3): 1.0 at D = 4, 2.17 at D = 3.46), A_{k/2−1} (2/k),
  A_k and A_{k−1}. All need p > −1, which holds for k > 1. The coefficient of the c term in the β equation is
  k/(k − 1) before the factor (k − 1) is taken in, k after. Both the norm and the coefficient diverge as D → 3 in the
  unhatted form; the hatted equation for β̂ has norm 1/k and no divergence, so the bounds below use β = 1 + s β̂
  wherever a majorant needs β. This is the reason the real-D constants may worsen more slowly than 1/(D − 3).

## 3. Spaces and norms (as Hernanz §3, §5.1; independent of k)

- Ellipses E_η with foci −1/4 and 21/20: s_c = 2/5, h = 13/20, s = s_c + h cosh(η′ + iθ). η* = 0.215, η_a = 0.22,
  η_e = 0.21913 (his values; they are inputs, not results, and may be changed at D = 3.46).
- X_η = A(E_η)², sup norm, the pair norm max(‖q‖, ‖W‖). X = X_η*.
- ℓ¹_η: f = Σ f_m T_m((s − s_c)/h), ‖f‖ = Σ |f_m| cosh(m η). On pairs the sum of the two. Then ‖f‖_∞,E_η ≤ ‖f‖_ℓ¹η and
  |f_m| ≤ 2 e^{−mη} ‖f‖_∞,E_η (m ≥ 1) (Chebyshev coefficients of a function analytic on E_η, Trefethen, Approximation
  Theory and Approximation Practice, Thm 8.1; to be read, not recalled, before the note is final), so ‖f‖_ℓ¹η* ≤ C*_a
  ‖f‖_∞,E_ηa with C*_a = 1 + 2 Σ_m e^{−m η_a} cosh(m η*) ≤ 2/(1 − e^{−(η_a − η*)}) (a closed form in arb).
- The orbit is anchored at the ingoing ray V = 0, so s = 1 is in E_η and the whole orbit is analytic on E_η*.
  The orbit's coefficients decay at 0.44–0.51 per degree at D 4 to D 3.46 (numerical evidence, float64,
  [EXISTENCE_LOW_D.md](../notes/EXISTENCE_LOW_D.md) §3), above η* = 0.215; this is the margin that the choice of η* uses
  and it is to be measured again with the certified candidate.

## 4. The map and the closing test

Windows: w = T̄/70, groups of two windows, G = 35 nodes x̄_i = x̄(t_i), t_i = i T̄/G (Hernanz (40), his choice; G and
the degree are parameters of the run). The unknowns are x₀, …, x_{G−1} ∈ X and T; the equations

```
F_{i+1} = Φ_i(x_i) − x_{i+1}      (0 ≤ i ≤ G − 2)
F_0     = J Φ_{G−1}^{(T)}(x_{G−1}) − x_0
F_ψ     = ψ(x_0) − ψ(x̄_0)
```

where Φ_i is the semiflow over group i and Φ^{(T)} over the last group plus T − T̄; the sign change of q at the half
period is the J in F_0 (a control, §7, removes it). ψ is the value of one component at one real point, the component and
point of the largest velocity of x̄ at σ = 0. 𝒳 = X^G × ℝ with the maximum norm.

**Newton–Kantorovich (Hernanz Prop. 17; proved by hand there, k-free).** F ∈ C¹(B(z̄, ρ)), L = DF(z̄) invertible with
inverse 𝒮, ‖F(z̄)‖ ≤ ε, ‖DF(z) − DF(z̄)‖ ≤ K₂ ‖z − z̄‖. If 4 ‖𝒮‖² K₂ ε ≤ 1, then F has exactly one zero in the closed
ball of radius r about z̄ for every r < ρ with 2 ‖𝒮‖ ε ≤ r ≤ 1/(2 ‖𝒮‖ K₂); upper bounds of ‖𝒮‖ and ε may stand in.

The three constants, as he obtains them and as this note plans to:

- ε = max_i ‖F_i‖: the distance, at the end of a group, between the true trajectory through x̄_i and x̄_{i+1}. From the
  tube lemma (B9) with ρ = 0 and the residual and jumps of x̄ (B10).
- K₂: from the tube with ρ = 1e-5 and a bound L_i of DΦ_i from X to bounded analytic functions on E_η(t); Schwarz's
  lemma (Hernanz (53)) gives `‖DΦ_i(z) − DΦ_i(x̄_i)‖ ≤ (2 L_i/ρ) ‖z − x̄_i‖`; the last group adds two terms for T
  (Hernanz §5.6).
- ‖𝒮‖: through the bordered single-shooting operator
  `ℳ = [[J U(G,0) − I, v], [ψ, 0]]` on ℓ¹_η* × ℝ, with U(c,b) = the linearized flow from node b to node c along the true
  trajectories in the tube, 𝗏 = J f(Φ_{G−1}(x̄_{G−1})) the derivative of F₀ in T. A finite block ℳ_fin on degree ≤ k₁ is
  inverted (A = A_fin ⊕ (−I)); Z₁ = ‖I − A ℳ‖ < 1 gives ℳ⁻¹ r = A r + ε′, ‖ε′‖ ≤ Z₁/(1 − Z₁) ‖A r‖ (Hernanz (43)–(44)).
  The right sides, bounded only on E_η*, split at degree k₁ into a low part, inverted exactly, and a high part,
  propagated once around the cycle by the majorant (Hernanz (45)–(47)): `‖𝒮‖ ≤ max_c (Λ^lo_c + Λ^hi_c)/(1 − ε^hi)`.

For orientation, Hernanz's numbers at D = 4: degree (352, 54) (Chebyshev, Taylor in time), k₁ = 300, ρ = 1e-5, Z₁ ≤
3.11e-2, ‖𝒮‖ ≤ 7.84e5, ε ≤ 1.9e-28, K₂ ≤ 2.5e9, 4‖𝒮‖²K₂ε ≤ 1.2e-6, r ≤ 2.9e-22. The float64 measurement of
[EXISTENCE_LOW_D.md](../notes/EXISTENCE_LOW_D.md) §3 found the actual S and K₂ at D 4 to be 3.2e3 and 7.5. The majorant
is what turns them into 7.8e5 and 2.5e9, and the degree needed follows from the majorant's constants, not from the
measured ones: 352 with his, 87 with the measured.

## 5. The bounds the code must supply

B1–B9 are lemmas to be proved by hand here; B10–B16 are the numbers that programs must enclose. "k enters" says where
the real exponent p ∈ {k − 2, k/2 − 1, k − 1, k, 0, 1} or a coefficient in {2/k, k, k/2, k − 1, k(k − 1)} appears.

| # | Statement at real k | k enters | Status | Supplied by |
|---|---|---|---|---|
| B1 | A_p is bounded on A(E) for every convex E ∋ 0 with norm 1/(p + 1), p > −1: A_p f(s) = ∫₀¹ θᵖ f(θ s) dθ and θ s ∈ E | p = k − 2 > −1 iff k > 1; norm 1/(D − 3) | *proved*: one line | `cone_cert_bounds.py a_norm` (samples, §6.1) |
| B2 | Transport S(t) f(s) = e^{−t} f(1 − e^{−t}(1 − s)) is a contraction, ‖S(t)‖ = e^{−t}; the ellipse schedule η(t) with η′ ≤ υ(η) of Hernanz (24) keeps E_η(t) inside the image; υ(η) = min_θ [h sinh η cosh η − (1 − s_c) sinh η cos θ] / [h (sinh²η + sin²θ)] > 0 | none | *proved* (Hernanz Lemma 8); υ to be **supplied** by arb min over θ | `cone_cert_bounds.py transport` |
| B3 | ℓ¹_η norms and C*_a (§3) | none | *proved* (Trefethen, as above); constant to be **supplied** in arb | `cone_cert_bounds.py ell1` |
| B4 | Volterra lemma. (a) Γ = exp ∫₀ˢ κ, ‖1 + ∫ κ y − y‖ ≤ d, G ≥ ‖Γ‖‖1/Γ‖ ⇒ ‖Γ − y‖ ≤ d(1 + s̄‖κ‖G). (b) Riccati: with d = A₁[W + s(W y − (2/k)Ψ² − y²)] − y, 𝖠 = ‖d‖(1 + s̄‖κ‖G/3), 𝖡 = s̄ G/3 and 4𝖠𝖡 < 1, the equation for ĉ has an analytic solution with ‖ĉ − y‖ ≤ 2𝖠. (c) For y = A_j[g − ℓ c y]: ‖y − ỹ‖ ≤ ‖A_j[g − ℓ c ỹ] − ỹ‖ (1 + ℓ ‖c‖ G_a^ℓ/(j + 1)), G_a ≥ ‖a‖‖1/a‖, with (j, ℓ) ∈ {(k − 2, k), (k/2 − 1, k/2), (k, k − 1), (k − 1, k)} | 2/k in (b); ℓ and j in (c); ℓ‖c‖ is the real power of a | *proved* (Hernanz Lemma 18 proof, the kernel (a(s′)/a(s))^ℓ (s′/s)^j/s and ∫ θ^j = 1/(j + 1) hold at real j > −1, ℓ > 0; a = exp ∫ ĉ so aˡ is single valued); G values to be **supplied** | `cone_cert_bounds.py volterra` |
| B5 | Profiles. For f ∈ A(E), p_f(ξ) = sup over ξĒ of \|f\| (nondecreasing): p_{A_p f}(ξ) ≤ ξ^{−(p+1)} ∫₀^ξ tᵖ p_f(t) dt; p_{f g} ≤ p_f p_g; p_{S(t) f}(ξ) ≤ e^{−t} p_f((1 − e^{−t}) g₁ + e^{−t} ξ); the Volterra solve of Hernanz Lemma 19(d) with exponent p | p real > −1 | *proved* (Hernanz Lemma 19, same proof) | `cone_cert_bounds.py profile` |
| B6 | Division by s. If f ∈ A(E) and f(0) = 0 then f/s ∈ A(E) and, by the maximum modulus principle on ξĒ, p_{f/s}(ξ) ≤ p_f(ξ)/(ξ m) with m = min over ∂E of \|s\| (the shells are dilates of E about 0, so \|s\| ≥ ξ m on ξ∂E). For E_η* the minimum is m = 0.1110 (min over θ of \|s_c + h cosh(η* + iθ)\|, float64 scan; to be enclosed), so 1/m = 9.01 | the term (k/2 − 1)(Ψ′ − Z′) of N_q, absent at k = 2 | *proved*: one line (maximum modulus). Hernanz's text has the hat equations for k = 2 only | `cone_cert_bounds.py divs` |
| B7 | The positive majorant B̄ of DN_k (Appendix A at real k): replace each coefficient by its profile, each A_p by the scalar operator of B5, each sign by +, and solve each linear Volterra equation by B5. The linearized equations are listed in §5.1 | every exponent and coefficient of §2; the extra term via B6 | *derived here by hand*; each equation *checked* against finite differences of N in float64; the majorant *numerical evidence* against samples (stage 2) | `cone_cert_bounds.py majorant` |
| B8 | Lemma 20 (majorant step): Q ≥ 𝖳P + 𝗁𝖳[B̄Q + R̄] bounds the profile of the solution over a step; the propagated bound (52) | none | *proved* (Hernanz Lemma 20) | `cone_cert_majorant.py` (written; its growth, §6.3, is too large to certify K₂) |
| B9 | Tube (Hernanz Lemma 21): runs with data ρ, sources bounding the candidate's residual, the jumps added at window ends and the inflated majorant B̄⁺ (needs 2·rec·δχ·sup\|1/χ\| < 1/2; the χ term gets the factor 0.56) bound the distance of every solution through a ρ-ball to the candidate, give \|a\| ≥ exp(−s̄(sup\|ĉ_x̄\| + 2 rec δĉ)) and L_i | the cone functions involved are those of §2; the added division of B6 enters B̄⁺ | *proved* for k = 2 (Hernanz); the proof uses the structure N = products + A_p solves + 1/χ + exp ∫; at real k there is one more operation, division by s of a function vanishing at 0, to be inserted in his argument (*conditional* on that insertion until written out in the final note) | `cone_cert_majorant.py` |
| B10 | Candidate enclosure. A Taylor–Chebyshev polynomial x̄ on each window with ball coefficients; enclosures of the cone functions through B4 (a)–(c) in the order of §2; the residual sup\|r\| ≤ ε_r and the jumps and \|J x̄(T̄) − x̄(0)\| ≤ ε_j on E_ηa | all exponents | to be **supplied** | `cone_cert_window.py` (stage 3) |
| B11 | Linear pass. Propagators U(c, b) of ∂σ v = ∂s((1 − s) v) + B(σ) v on polynomials of degree ≤ n_c, as triples (P, D, x) with an entrywise polynomial error D and an outside-polynomial bound x; composition identity V(n,b) − P(n,b) = Σ_a V(n,a+1)[V_a P(a,b) − P(a+1,b)] (Hernanz (56)–(57)) with absolute values taken of the composed matrices | B(σ) = DN_k at real k | the identity *proved* (exact algebra); the entries *numerical evidence* with a rounding bound (§6.3, §6.4), not enclosed | `cone_cert_linear.py` |
| B12 | Z₁ = ‖I − Aℳ‖ on ℓ¹_η* × ℝ < 1 from the finite block, plus the columns above k₁ bounded by the tail estimate and one majorant run from the profile of ê_m on the shells | all | Z₁'s linear part from `cone_cert_linear.py closing` (§6.4); the part above k₁ not supplied | `cone_cert_linear.py`, `cone_cert_close.py` |
| B13 | ‖𝒮‖ from (47) | all | not supplied; the measured value stands in (§6.4) | `cone_cert_close.py` |
| B14 | K₂ from (53) and the Cauchy estimates for T (§4), with c₁ = 1 + (1 + s̄)/d₁ + B̄ and d₁ = h sinh(η*)(η_m − η*) | all | not supplied; the measured value stands in (§6.4) | `cone_cert_close.py` |
| B15 | The closing test: 4 ‖𝒮‖² K₂ ε ≤ 1, r = 2 ‖𝒮‖ ε < ρ, r ≤ 1/(2 ‖𝒮‖ K₂) | — | arithmetic | the same |
| B16 | T, Δ enclosures; minimal period; (H1) the regularity of the solutions near the orbit (Hernanz §5.6, only needed for what follows the existence) | Δ = 2T − 2∫W(σ,0) at every k | T from r; Δ and minimality to be **supplied** | the same |

### 5.1 The tangent cone map at real k

Differentiating §2 in the direction (δq, δW), with κ = W − 2ĉ, c₁ = 1 + c, y = Ψ δβ + β δΨ − Z s δĉ, h = k/2 − 1
(derived by hand; each line is checked against finite differences of `cone_core.Cone.N` in float64, §6.1):

```
δΨ   = A₁ δq
δĉ   = A₁[c₁ δW − (4/k) s Ψ δΨ + s κ δĉ]
δχ   = χ ∫₀ˢ (δW − 2 δĉ)
δβ   = A_{k−2}[(k − 1) δχ − k β s δĉ − k c δβ]
δZ   = A_h[(k/2)(y − c δZ)]
δM̂   = A_k[(2/k) δF − (k − 1)(M̂ s δĉ + c δM̂)],   δF = (2Ψβ/χ) δΨ + (Ψ²/χ) δβ − (Ψ²β/χ²) δχ
δχ̂   = A₀[κ δχ + χ (δW − 2 δĉ)]
δβ̂   = A_{k−1}[(k − 1) δχ̂ − k ĉ δβ − k β δĉ]
δβ′  = (k − 1)(δχ̂ − δβ̂) − k ĉ δβ − k β δĉ
δc′  = c₁ (δW − δĉ) + (W − ĉ) s δĉ − (4/k) s Ψ δΨ
δG   = y − c₁ δZ
δN_q = (k/2)[Ψ δβ′ + β′ δΨ + (q − 2Ψ) δβ̂ + β̂ (δq − 2δΨ) − Z δc′ − c′ δZ − (k/2)(ĉ δG + G δĉ)]
       + (k/2 − 1)[(δq − 2δΨ)/s − (k/2) δG/s]
δN_W = −2 Ψ δZ − 2 Z δΨ + k (k − 1)(M̂ δχ + χ δM̂)
```

At k = 2 these are Hernanz's Appendix A (the division terms vanish; his `a^{−2} A₀[a² …]` forms are the
integrating-factor solutions of the same Volterra equations). The coefficient functions that occur are Ψ, sΨ, ĉ, c, c₁,
κ, χ^{±1}, β, Z, M̂, β̂, β′, c′, q − 2Ψ, W − ĉ, G, Ψβ/χ, Ψ²/χ, Ψ²β/χ². In the majorant the equations for δĉ, δβ, δZ, δM̂
keep their Volterra form and are bounded by B5; δχ is bounded through its own integral form.

## 6. Tests of the bounds before use (stage 2) and what stage 3 onward adds

### 6.1 Samples (stage 2)

`solver/proof/cone_cert_bounds.py` tests, in float64, the bounds B1, B3, B4(b), B4(c), B5(a) and B6 and the formulas of
§2 and §5.1. Sup norms are taken on the boundary of an ellipse (the maximum principle), on random analytic data
(Chebyshev coefficients with random signs decaying at 0.25 to 2 per degree), so every ratio below is a sample over a
bound and a value above 1 is a defect. Small results are in `solver/proof/data/cone_cert_bounds.json`; the logs are in
the run folder `r1/`. Command line from `solver/proof`:
`python3 cone_cert_bounds.py all --json=data/cone_cert_bounds.json` (exit 0, PASS).

| Check | Largest sample / bound | What it is |
|---|---|---|
| B1 A_p norm | 1.000000 | 5 values of k, 7 exponents each, 41 functions each; f = 1 attains the bound |
| B5 profile of A_p f | 0.999985 | 241 shells, k = 2, 1.46, 1.05 |
| B6 division by s | 0.916 | m = 0.111005, 1/m = 9.0086 (float64 scan of the boundary) |
| B3 coefficient bound, ℓ¹ constant | 0.409, 0.0157 | C*_a = 201.84 against its closed form 401.00 |
| B4(c) Volterra, planted | 0.957 | 18 cases, (j, ℓ) at k = 2, 1.46, 1.2 |
| B4(b) Riccati, planted | 0.472 | 4 cases, 4𝖠𝖡 between 1.2e-3 and 7.7e-3 |
| §2 hat identities | 5.7e-13 absolute | D 4, 3.46, 3.2 |
| §5.1 linearization against `cone_core`'s exact Jacobian | 6.3e-13 relative | D 4, 3.46, 3.2 |

Controls (each makes its mode exit 1): `--mutate=div10` (every bound divided by 10) fires in B1 (ratio 10.0), B5
(9.99985), B6 (9.16), B3 (4.09), B4(c) (9.57) and B4(b) (4.72); `--mutate=norm` (1/(p + 1) → 1/(p + 2)) fires in B1
(21.0) and B5 (20.96); `--mutate=nosign` (the (k/2 − 1) term of N_q dropped from the linearization) and
`--mutate=cterm` (one coefficient off by 1e-6 relative) fire in §5.1 (ratios 9×10⁸ and 312 of the 1e-9 threshold).

**Not tested here:** the assembled majorant B̄ of B7 against samples of DN(x)v (it needs the shell profiles of the
orbit's cone functions and the Volterra solves of B5(d) with the real exponents), the majorant step of B8 and the tube
of B9. Stage 4 does not start before they are. Nothing in the table says more than that the sampled functions obey
the inequalities; the lemmas' proofs are what bound the supremum.

### 6.2 One window in ball arithmetic (stage 3)

`solver/proof/cone_cert_window.py` encloses N_k at one slice (the cone functions of §2 as ball polynomials in the
Chebyshev basis of the ellipse space, each implicit function by a midpoint solve plus the defect lemmas B4(a)–(c) and
B6, then N_q and N_W). `solver/proof/cone_cert_series.py` builds, order by order in the time variable τ, a Taylor
candidate x(τ) = Σ x_i τ^i of one window and encloses its residual r = ∂τx − Lx − N(x) on the ellipse space for τ in [0,
w] (w = T/70, 0.015107 at D 4). The norm of a series is Σ‖f_i‖w^i plus a remainder that holds the lemma bounds and the
products' orders above K. The numbers below are enclosures in ball arithmetic, by a program that has no independent
review, as bounds on the residual of the stated candidate, with `cone_cert_window.py` and `cone_cert_series.py` as the
trusted code (python-flint 0.9.0, FLINT 3.6.0, 256 bits unless said otherwise). They are *not* an enclosure of the
orbit: the data are the stored window-0 state cut at degree 12 (`--cut`), since the stored n = 80 coefficients carry
float64 noise that the ball arithmetic would amplify; a certified orbit needs an arb Newton-converged state and is not
made here.

| Run | n | K | prec | ‖r‖_q | ‖r‖_W | Taylor x(w) against float64 flow | Time (sweep, enclosure) |
|---|---|---|---|---|---|---|---|
| D 4 | 160 | 30 | 256 | 1.33e-15 | 8.98e-16 | 2.6e-12 | 42 s, 10 s |
| D 4, half step | 160 | 30 | 256 | 2.45e-17 | 1.66e-17 | 1.9e-12 | 50 s, 12 s |
| D 4 | 160 | 30 | 512 | 1.33e-15 | 8.98e-16 | 2.6e-12 | 87 s, 12 s |
| D 4 | 350 | 54 | 256 | 1.97e-42 | 1.33e-42 | 1.6e-12 | 766 s, 114 s, 0.58 GB |
| D 3.46 | 160 | 30 | 256 | 9.79e-4 | 3.37e-4 | 1.9e-12 | 49 s, 12 s |
| D 3.46 | 350 | 54 | 256 | 2.76e-26 | 9.50e-27 | 1.7e-12 | 729 s, 87 s, 0.80 GB |

The float64 flow is `cone_core`'s Lawson–RK4 with 400 steps; the 1e-12 is its own error, not the enclosure's. Halving
the step lowers the residual bound 54-fold; doubling the bits leaves it unchanged, so the bounds are not limited by the
arithmetic. The D 3.46 window needs a higher degree than D 4 at the same K: at (350, 54) its bound is 2.8e-26 against
2.0e-42 at D 4.

What the residual bound is: the sum of the Taylor-order terms of the residual (at n 350, K 54 every order's term is
below 1.5e-51 and the order-K term is 1.5e-51) and the remainder, which is dominated by the lemma bounds. The lemma
bounds are pessimistic by about nine orders against the observed difference between two degrees (stage 3 slice test:
1e-21 to 3e-17 observed, 1.7e-17 to 2.8e-8 bound at n 100 against 130), and this is the amplification of
B4(a)–(c): ĉ's error is multiplied by about 2e4 to reach χ and by 44 and 55 for β and Z.

**Cost of the whole, forecast.** The first forecast priced the 706 columns of Hernanz's finite block as single sweeps
at 256 bits (1100 s per column and window: 1260 h on 12 processes). It is superseded by the method of his §5.5, §6.3
below: all columns at once as float64 matrix products with a rounding bound.

### 6.3 The linear pass and the majorant (second part)

**Linear pass.** `solver/proof/cone_cert_linear.py`. On one window the tangent map B(σ) is formed in the weighted
Chebyshev coefficient space (degree n_c = 400, matrices of size 802) at 21 Chebyshev times from the window's verified
series, interpolated in time, with the fixed matrices of A_p, of the integral and of multiplication by s computed once
in ball arithmetic and rounded to float64. Each of 8 substeps per window is a Taylor recurrence of order 36 for the
fundamental matrix. Rounding is bounded, not carried: the same recurrence on absolute values with the factor 1 + 4γ_N
(γ_N = N u / (1 − N u) for the conventional product, `cone_cert_linear.gamma`), and substeps compose by (56)–(57) of
Hernanz with the absolute values of the composed matrices. The interpolation of B in time is **estimated** (against the
exact B at an extra time), not bounded, so the linear pass is *numerical evidence* with a rounding bound, not
*certified*. Control `--mutate=nogamma` (γ = 0) must fail a comparison with an exact product (exit 1).

| Item | Predicted (17:24 UTC) | Measured |
|---|---|---|
| One substep, 802 × 802, order 36, one BLAS thread, load average 14–24 | 100 s | 50–70 s |
| One window at n 96 on one process | 1.1 h | 592 s |
| 70 windows at n_c 400, 9 processes | 15.5 CPU-h | 5016 s on 9 processes (436–722 s per window), 3587 s on 7 (350–365 s) |

**Majorant.** `solver/proof/cone_cert_majorant.py` forms B7 (profiles of the coefficient functions on shells of 6000
gauges, factor 1 + 1e-9, the profile of s·f as the smaller of two bounds) and B8 (the step Q ≥ 𝖳P + h𝖳[B̄Q + R̄] on the
moving grid, domination verified). Test against samples of DN(x)v for 8 random families on the development window: the
largest sample over majorant is 6.3e-3 (exit 0); `--mutate=div10` (profiles of Ψ, β, Z, χ, M̂ divided by 10) gives 1.99
and exits 1 with FAIL majorant.

What it gives is useless for K₂. With a constant start profile 1e-5 over ONE window of 65 steps the profile at gauge 1
is 9.99e6 (q) and 2.97e7 (W), a growth of about 1e12 (e^28) per window. Hernanz's whole half period grows by e^29. The
operator B̄ applied to the constant function 1 at gauge 1 gives 5.5e4 (q input) and 1.5e5 (W input), where the true gain
of DN is about 50; with the Volterra kernels set to zero it is still 2.7e3 to 2.7e4. So the term-by-term positive
majorant is 40 to 1000 times looser than his, which must use the structure of the equations (integrating-factor forms
`a^{−2} A₀[a² …]`, signs kept inside A₀) that §5.1 replaces by the equations' Volterra form. The product of 35 groups'
growth would ask ε below 1e-37 where the window residuals are about 1e-26. K₂, the tubes (B9) and the closing test of §4
are therefore **not** certified here. They are reported as measured constants only (§6.4).

### 6.4 The candidate, the linear pass and the closing numbers at D 4

**Candidate orbit.** `solver/proof/cone_cert_orbit.py` (`jac`, `jacst`, `start`, `run`). A group is two windows; the 35
groups' nodes X_i carry the cone data in the Chebyshev basis. Each pass encloses Φ_i(X_i) in arb (series of §6.2) and
forms the node residuals R_i = Φ_i(X_i) − X_{i+1} and R_34 = Φ_34(X_34) − J X_0. The step is a chord step of the
bordered block system (a phase row; the monodromies of the groups in float64, `jacst`, taken at the state being
corrected, not at an earlier one). The levels raised the degree and the time order from (96, 14) at 192 bits to (352,
54) at 256 bits.

| Log | Level (n, K, bits) | Passes (time each) | max\|R\| from → to |
|---|---|---|---|
| L1 | (96, 14, 192) | 5 (156–166 s) | 3.3e-9 → 1.4e-16 |
| L2 | (160, 24, 192) | 3 (577–707 s) | 2.3e-16 → 1.8e-18 |
| L3 | (224, 34, 192) | 2 (2341, 2476 s) | 1.8e-18 → 5.8e-19 |
| L4 | (288, 44, 256) | 2 (7109, 6867 s) | 5.8e-19 → 2.4e-19 |
| L5 | (288, 44, 256) | 1 step and pass (6556 s) | 2.4e-19 → 5.7e-20 |
| L6 | (288, 44, 256) | 1 step and pass (7138 s), step at the state's own monodromies | 5.7e-20 → 6.9e-28 |
| L7 | (352, 54, 256) | 1 pass, no step (20726 s on 7 processes, 4500–4900 s a group) | 6.9e-28 |

L1 to L5 ended when a step cut max|R| by less than 10 (the chord's Jacobian was then the one of an earlier orbit;
`jacst` takes it at the state, and L6's step cut by 8.2e7). L6 did not reach a floor, and no further step was made (the
closing test below is *numerical evidence* only, so a further pass at (352, 54) was not spent on it). T and Δ from the
70 windows of the last pass, `cone_cert_orbit.py delta` (256 bits; Δ = 2T − 2∫W(σ, 0)dσ):

| Quantity | Value | Compared with |
|---|---|---|
| T | 1.05750456563746331380831011360608324270 | Hernanz's [1.05750456563746331, …32] inside; 1.0575045656374633 to 1e-16 |
| Δ | 3.445452402227821349971511945556315283290 | his [3.445452402227821, …822] inside; `hp/data/delta_all.csv` D 4 row: difference 3.07e-26, the row's err 1.1e-22 |

The agreement of T and Δ with the published values is a check of the candidate, not a bound on its distance to an orbit.
With the integral of W left out (`--mutate=nointegral`) the command exits 1 (FAIL delta).

**Linear pass.** `cone_cert_linear.py orbit` on the 70 windows at n_c 400, then `closing` (matrix M = [[JU − I, v₀], [ψ,
0]] on the phase-fixed monodromy U). The two runs on the windows of the pass at (288, 44) and at (352, 54) agree to the
digits printed:

| Quantity | (288, 44) windows | (352, 54) windows |
|---|---|---|
| Largest eigenvalue μ₁ of J U | 100.15346556 (inside [100.1487, 100.1582]) | 100.15346556 |
| Next eigenvalues | 2.87917722, 1.0, 0.34732145, −0.21410093 | the same |
| cond M | 1.702e4 | 1.702e4 |
| max\|I − A M\| (A = float64 inverse of M) | 3.174e-13 | 1.724e-13 |
| Z₁ linear part | 2.0821e-6 | 2.0821e-6 |
| max D (the interpolation estimate of B in time) | 3.731e-8 | 3.731e-8 |

Z₁ here is the linear part only, from the float64 matrix with the rounding bound of §6.3, and the interpolation of B in
time is estimated: *numerical evidence*. The BLAS check (`cone_cert_linear.py blas`: float64 products against exact
ones, worst 9.39 u\|A\|\|B\| against an allowed 200) exits 0, and `--mutate=nogamma` exits 1.

**Closing test.** `cone_cert_close.py` forms ε = 10 × max over groups (weighted ℓ¹ node residual, with weight cosh(η*
m), plus w times the enclosed window residuals r_q + r_W of the group's two windows). S and K₂ are inputs. The majorant
of §6.3 cannot supply them, so the test is run twice, with the measured constants (S = 3.2e3, K₂ = 7.5,
notes/EXISTENCE_LOW_D.md) and with Hernanz's (S = 7.84e5, K₂ = 2.5e9):

| | Measured | Hernanz's |
|---|---|---|
| ε (node 1.735e-14, window part 5.2e-18) | 1.735e-13 | 1.735e-13 |
| 4 S² K₂ ε | 5.3e-5 (passes) | 1.07e9 (fails) |
| r = 2 S ε | 1.1e-9 | 2.7e-7 |
| ε allowed | 3.3e-9 | 1.6e-22 |

The node residual is dominated by coefficients 50 to 288 (about 1e-28 each, weighted by cosh(0.215 m) up to 1e13), which
the chord step has not removed. Hernanz's ε at (352, 54) is 1.9e-28 in his norm. The residual here would need to be 1e-9
times smaller. A further step at (352, 54) would cut it, as the step at (288, 44) did, but the closing test with his
constants also needs S and K₂ certified, which this code does not do, so the step was not made. With the measured
constants the test would close the proof only if the measured S and K₂ were bounds; they are float64 measurements.
**What this is: *numerical evidence* that a closing test at (352, 54) passes with the measured constants. It is not a
proof.** `--mutate=eps1e-6` (ε set to 1e-6) exits 1 (FAIL close).

By Cauchy's estimate on the ellipse (η* = 0.215, distance d = 1.45e-2 from [−0.25, 1] to its boundary) the j-th
s-derivative of the correction to the cone data is bounded by j! r / d^j, with the measured constants 1.1e-9, 7.7e-8,
1.1e-5, 2.2e-3 for j = 0 to 3. These bound the cone data (q, W), not the field a(x). The map from cone data to a(x) on
0.30 ≤ x ≤ 0.46 and the distance to the stored solution (stage 6) are **not done**.

### 6.5 The same at D 3.46

The cone data are on [−0.25, 1.05] (s_b = 1.05); the division by s of B6 enters. Every number below that passes through
it is *conditional* on the insertion of §8, 1, which is not written out. The starting state is the stored solution of D
3.46 (notes/EXISTENCE_LOW_D.md); the chord steps are the ones of §6.4, taken at the state's own monodromies.

| Log | Level (n, K, bits) | Passes (time each) | max\|R\| from → to |
|---|---|---|---|
| L1 | (96, 14, 192) | 4 (364–477 s) | 2.1e-9 → 9.8e-14 |
| L2 | (160, 24, 192) | 3 (2065–2260 s) | 1.6e-13 → 1.4e-16 |
| L3, L3b | (224, 34, 192) | 2 and 2 (5885–8307 s) | 1.4e-16 → 1.6e-25 |
| L4f | (224, 34, 192) | 1 pass, no step | 1.6e-25 |
| L5f | (288, 44, 192) | 1 pass with windows (4274 s) | 3.9e-27 |
| L6 | (352, 54, 256) | 1 pass with windows (17398 s on 11 processes, 4100–4800 s a group) | 3.9e-27 |

T = 1.06732218107779263468945642662544804056 (L5f and L6 agree to all 38 digits). The linear pass
(`cone_cert_linear.py`, n_c 400, 8 substeps, order 44 recurrence, windows of L5f) gives the largest eigenvalue μ₁ of J U
= 219.68008547 (notes: 219.7), then 2.90758308, 1, 0.34392826, −0.23624754; cond M 8.689e4, max\|I − A M\| 2.648e-12, Z₁
linear part 3.793e-5, max D 3.028e-7 (interpolation estimate). Same status as §6.4: float64 matrices with the rounding
bound, interpolation estimated.

**The windows.** The enclosed window residual r_q + r_W depends on the window much more than at D 4. At (288, 44) it is
1e-10 in windows 0 to 11, rises to 1e-1 at window 32 and falls to 1e-14 at window 69: the closing test fails by 7e7 (ε
1.5e-2 against 2.1e-10 allowed). At (352, 54) windows 24 to 33 are still 4e-8 to 1e-6 (even windows; the odd window of a
group is 20 to 100 times smaller), and the test fails by 8.2e2 (`r2/lin/close_D346c.json`). So the groups of windows 20
to 39 (groups 10 to 19) were passed again at (416, 64, 256), `cone_cert_orbit.py run --groups=LO:HI`, from the L5f state
(an input at the state's own coefficients, at higher degree; the other groups keep (352, 54)):

| Window | 24 | 28 | 30 | 32 | 36 |
|---|---|---|---|---|---|
| r_q + r_W at (352, 54) | 3.7e-8 | 2.0e-7 | 5.7e-7 | 1.1e-6 | 6.2e-8 |
| r_q + r_W at (416, 64) | 4.8e-13 | 9.3e-12 | 2.1e-11 | 2.4e-12 | 4.9e-13 |

The passes took 8548 s (group 16, one process), 7295 s (groups 10 to 15, six processes) and 7283 s (groups 17 to
19, three processes). Their residuals max\|R\| are 2.6e-27, 2.1e-27 and 3.9e-27. The groups are merged with
`cone_cert_close.py --R2 --win2`: the node residual and the two windows of each group are replaced by the ones at (416,
64). A mixed degree is allowed because the nodes are the same Chebyshev coefficients, padded with zeros, in the same
weighted space; the claim made for the merge is the one made for the rest, *numerical evidence*.

**Closing test** (`r2/lin/closing_D346d.log`, `close_D346d.json`), with the measured constants S = 5.26e3, K₂ = 42.0
(notes/EXISTENCE_LOW_D.md §3), and Hernanz's:

| | Measured | Hernanz's |
|---|---|---|
| ε (node 1.054e-14, window part 3.06e-12) | 3.06e-11 | 3.06e-11 |
| 4 S² K₂ ε | 0.142 (passes) | 1.9e11 (fails) |
| r = 2 S ε | 3.2e-7 | 4.8e-5 |
| ε allowed | 2.1e-10 | 1.6e-22 |

The ε of the merge is 6.9 times below the allowed one. **What this is: *numerical evidence* that the closing test passes
at D 3.46 with the measured S and K₂, which are float64 measurements, not bounds; with the constants of Hernanz's
majorants it fails by 1e11.** The test is as in §6.4 not a proof, and the statement is about the equations continued in
D. `--mutate=eps1e-6` exits 1 (FAIL close, `r2/ctl/close_D346_eps1e-6.log`). The first run of the same command on the
unmerged (352, 54) windows exits 1 (FAIL close, 4 S² K₂ ε = 8.2e2): the test can fail on this data.

By Cauchy's estimate (d = 1.508e-2) the j-th s-derivative of the correction to the cone data is bounded by j! r / d^j,
with the measured constants 3.2e-7, 2.1e-5, 2.8e-3, 0.56 for j = 0 to 3. These bound the cone data. Stage 6, the
distance to the stored solution in a norm of a and three x-derivatives on 0.30 ≤ x ≤ 0.46, is **not done**: the map from
the cone data to a(x) is not written, and the 4e-11 the ring proof needs is not met by these cone-data numbers (the
bound r is 3.2e-7, so the exact orbit is not shown to lie within 4e-11 of the candidate in any norm here).

## 7. Controls (each exits 1 with a FAIL line for its own reason)

Slice, `cone_cert_window.py --D=4 --n=100 --n2=130 --cut=12 --npz=...`: `--mutate=coef` (a coefficient of N_q off by
1e-6, FAIL float64_comparison), `--mutate=tail` (product and multiplication-by-s tails dropped, FAIL
enclosure_vs_higher_degree), `--mutate=nodefect` (all lemma defects zeroed, FAIL on the ĉ distance to the higher
degree), and an npz of another D (FAIL state_of_another_D). Window series, `cone_cert_series.py --D=4 --n=60 --n2=90
--K=24 --cut=12 --npz=...` (log `r1/series_controls.log`):

| Control | Mode | Exit | FAIL line |
|---|---|---|---|
| none | | 0 | PASS series |
| 1. One coefficient of the equations changed by 1e-6 | `--mutate=coef` | 1 | residual_sample, float64 residual 2.3e-5 against 1.5e-19 |
| 3. Residual enclosure with its tail dropped | `--mutate=tail` | 1 | higher_degree, distance 5.7e-10 against 3.8e-19 |
| 4. A majorant divided by 10 | `cone_cert_bounds.py --mutate=div10` | 1 | §6.1 |
| 5. The state of another D | `--D=3.46` with the D 4 file | 1 | state_of_another_D |
| 2. The jump without the change of sign | `cone_cert_orbit.py run --mutate=nojump` at (96, 14, 192) | 1 | max\|R\| 8.555 → 3.629e3, did not fall by 10 (`r2/ctl/nojump.log`) |
| Chord step left out | `--mutate=nochord` | 1 | max\|R\| 3.301e-9 → 3.804e-9, did not fall by 10 |
| Rounding bound left out | `cone_cert_linear.py blas --mutate=nogamma` | 1 | FAIL against an exact product |
| Phase row left out | `cone_cert_linear.py closing --mutate=nophase` | 1 | FAIL singular |
| Integral of W left out of Δ | `cone_cert_orbit.py delta --mutate=nointegral` | 1 | FAIL delta |
| ε set to 1e-6 | `cone_cert_close.py --mutate=eps1e-6` | 1 | FAIL close |
| Closing test on the unmerged D 3.46 windows | `cone_cert_close.py --R=state_D346_L6.pkl.R --win=win_D346c --S=5.26e3 --K2=42.0` | 1 | FAIL close, 4 S² K₂ ε = 8.2e2 |
| ε set to 1e-6, D 3.46 merge | `cone_cert_close.py ... --R2 --win2 --mutate=eps1e-6` | 1 | FAIL close |

## 8. Assumptions (named)

1. Hernanz's Lemmas 8, 19, 20, 21 and Prop. 17 hold as he proves them, with the k-dependent changes B4–B7, B9 above. His
   proofs were read, not re-run; for B9 the insertion of the division of B6 is **not written out**, so every number
   that passes through B9 at k < 2 is *conditional* on it.
2. The cone equations at real k are the field equations in D = k + 2 continued in D (the statement of the whole is about
   them, §1).
3. python-flint 0.9.0 / FLINT 3.x ball arithmetic; the pitfall `arb(0, r)**k` is avoided by writing products. The
   versions are recorded in every run's JSON.
4. Where a program uses float64 with an inflation factor (Hernanz: 1 + 1e-9 on every majorant evaluation) the claim
   *certified* needs the argument that the inflation exceeds the accumulated rounding; it is to be written beside the
   program. A program that uses arb throughout needs none.
5. The Schwarz-lemma form of K₂ requires the flow to be analytic in the complex ball of radius ρ about x̄_i (B9).
6. S and K₂ in the closing tests of §6.4 and §6.5 are the measured values of notes/EXISTENCE_LOW_D.md §3, float64
   numbers and not bounds; the merge of §6.5 mixes two degrees across groups of the same weighted space.

## 9. Reproduce

```
python3 solver/rt/cone_realD_check.py            # §2 derivation of N at real k, exit 0; --mutate=beta etc. exit 1
python3 solver/proof/cone_cert_bounds.py ident   # §2 hat identities and §5.1, float64
```

From `solver/proof`, with an orbit file of `solver/rt` (the raw-data repository, folder `I1335-exactcert-dh610`, has the
logs and the orbit files' names):

```
python3 cone_cert_window.py --D=4 --n=100 --n2=130 --cut=12 --npz=orb4_n80.npz            # slice, PASS
python3 cone_cert_series.py --D=4 --n=350 --K=54 --cut=12 --npz=orb4_n80.npz              # window, PASS, 15 min
python3 cone_cert_series.py --D=4 --n=60 --n2=90 --K=24 --cut=12 --mutate=coef --npz=...  # exit 1
```

From `solver/proof`, the D 4 candidate and the numbers of §6.4 (orbit and window files are in `r2/` of the task's output
folder; the raw-data repository folder has the logs and small results, and states what it omits):

```
python3 cone_cert_orbit.py jacst --state=S.pkl --out=J.npz   # monodromies at the state's nodes
python3 cone_cert_orbit.py run --state=S.pkl --jac=J.npz --n=352 --K=54 --prec=256 --iters=0 --procs=7 --final=WIN
python3 cone_cert_orbit.py delta --dir=WIN                 # T and Delta against the published values, exit 0
python3 cone_cert_linear.py ops --D=4 --nc=400 --out=ops.npz
python3 cone_cert_linear.py orbit --ops=ops.npz --dir=WIN --out=LIN --procs=7
python3 cone_cert_linear.py closing --ops=ops.npz --out=LIN --nwin=70
python3 cone_cert_close.py --R=S.pkl.R --win=WIN --out=close.json
```

From `solver/proof`, the D 3.46 numbers of §6.5 (`--sb=1.05`; the folders are those of `r2/d346/` of the output folder):

```
python3 cone_cert_orbit.py run --state=S.pkl --jac=J.npz --n=352 --K=54 --prec=256 --iters=0 --procs=11 --final=WIN_C
python3 cone_cert_orbit.py run --state=S.pkl --jac=J.npz --n=416 --K=64 --prec=256 --groups=10:16 --procs=6 --final=WIN_D --out=PART1.pkl   # and 16:17, 17:20
python3 cone_cert_close.py --R=S.pkl.R --win=WIN_C --R2=PART1.pkl.R,PART2.pkl.R,PART3.pkl.R --win2=WIN_D --sb=1.05 --S=5.26e3 --K2=42.0   # exit 0
```

(`--R2` takes the `.R` files of the `--groups` runs, comma separated; the three runs of §6.5 wrote to one `WIN_D`.)
