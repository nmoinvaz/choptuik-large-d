# Is the certified solution a spacetime, and is it the critical one? Review of A_all_spacetime.md (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. The checks here were written without the code of
`spacetime_check.py`. This note itself is not reviewed. Status words as in [AGENTS.md](../AGENTS.md). Nothing that
rests on `nk_cert.py` or `nk_point.py` is *certified* yet. Code: `solver/inner_conv/einstein_check.py`,
`mode_pilot.py`, `center_compare.py`.

## 1. Verdict

- **A spacetime?** Yes, if the certificate at the same finite D is right. Then the fields of [A_all.md](A_all.md) are an
  exact solution of Einstein's equations with a massless scalar field, regular at the center and real analytic through
  the past light cone. At D = ∞ itself there is no spacetime. But the D = ∞ certificate alone gives one in every
  dimension above some bound (section 4), with a bound that is not made explicit there.
- **No wrong statement was found** in [A_all_spacetime.md](A_all_spacetime.md). One proof has a step to repair (section
  2, finding 1), one condition is stronger than needed (2), and three remarks are out of date or too cautious (3 to 5).
- **The two small gaps close on paper** (section 3): smoothness in θ, and the uniqueness and place of the cone.
- **"The critical solution"?** Not yet. Its meaning in the literature is one growing mode, and that is not proved. A
  float64 pilot (section 5) finds the count at D = ∞ and at D = 1000: growth rates 0, 1 and one physical rate, 2 and
  2.003004530880. It suggests that a proof at D = ∞ costs about a day of computing, and that one proof there serves every
  large D.

## 2. The independent check

`einstein_check.py` computes the Christoffel symbols and the Ricci tensor of −c²b dt² + b dr² + r²dΩ_n² from their
definitions at n = 2, 3, 4, 5 and uses the equations in the form R_ab = 2n ∂_aφ ∂_bφ, □φ = 0. The first note used the
Einstein tensor and closed formulas from `struct_common.py`. What the two share: sympy, and the text of A_all.md 1.

| part | what is shown | status |
|---|---|---|
| 1 | the Ricci tensor for generic b(t, r), c(t, r), affine in n: n = 2, 3 fix it, n = 4, 5 test it | *checked symbolically* |
| 2 | with the fields put in, symbolic n: φ_tr = φ_rt, □φ = 0, the angular equation R_θθ = 0, and R_tr − 2nφ_tφ_r = nK/(2rb) | *checked symbolically* |
| 3 | the four equations give u∂_u(u^{(n−1)/2} c K/b) = 0. K is analytic at u = 0, so K = 0 for n > 1: the momentum constraint | *checked symbolically*, then *proved* |
| 4 | with K = 0, the tt and rr equations | *checked symbolically*, at 6 random rational points of the jet space in exact arithmetic |
| 5 | series solutions at D = 1000, 250, 100, 60, 45: every component at 60 × 48 points, u from 0 to 0.036, through the cone | *numerical evidence* |

In part 5 the largest residual is 1.5×10⁻⁸ (D = 1000) to 8.8×10⁻⁸ (D = 45) of the largest term for the momentum
constraint, which is not imposed, and at most 3.1×10⁻⁷ for the others (13 harmonics). On the cone the mean of 1 − c_x is
the rate at which light rays leave it. The full solver has the same number as the rate of its gauge mode
(`hp/data/lam_gauge.csv`): 0.934098 here and 0.9340983 there at D = 100.

**Findings on A_all_spacetime.md**, numbered so they can be picked:

1. **Proposition 3b, the period map.** The proof uses the forward map P on [x_−, x_+]. A ray that starts at x_+ can leave
   x < x_ρ within one period (neighbors separate by up to e^{2π/ω} ≈ 5), and then P(x_+) is not defined. The backward map
   works: see Lemma C below. The result stands.
2. **The uniqueness condition e x_ρ‖cE‖ < 1** is stronger than needed and fails near n = 40. It is enough that c_x < 1 for
   1 ≤ x ≤ c_max (Lemma C). There c_x is at most 0.016, 0.059, 0.13, 0.20 and 0.25 at D = 1000, 250, 100, 60 and 45
   (*numerical evidence*).
3. **"No finite n has been run: its map has e = 0"** (section 0) is out of date: `nk_point.py` has the finite-n map
   (A_all.md 6). Its norm needs e‖c‖²/ρ < 1, so it cannot reach n below about 60 (A_all.md 6). "Expected D ≳ 35 to 65"
   should read D ≳ 62 for this norm.
4. **Y(0, ·) ≢ 0 needs no assumption** (sections 0 and 7.3). The equations read forward give every coefficient from Y(0, ·)
   and ω, so Y(0, ·) ≡ 0 gives Y ≡ 0, which is not in the ball around a center with ‖Ȳ‖ ≈ 12.
5. **The extension beyond ρ is not needed for "critical"** (section 5, missing item 2). What happens at x ≤ x_h depends
   only on data at x ≤ x_h, because the cone is a characteristic. The extension matters for a different claim, that the
   solution has a naked singularity.

Exact, given a solution of the four equations with the stated convergence: Statements 1 and 2, Lemma 3a, Proposition 3b
as repaired, Statement 3. Resting on the unreviewed certificate: that such a solution exists, its Δ, and its uniqueness
in a ball. Resting on float64 fields: the numbers c_max and c_x, so also the D from which the cone lies inside. The
certificate can give both, since max c ≤ ‖c‖ and ‖c‖ is in its output.

## 3. The two small gaps

Notation of A_all.md: 𝒜_ρ, A_e, B, H, I f = ½∫₀^u f, and q < 1 the contraction constant of the equation for E.

**Lemma H (smoothness in θ).** *Let (Y, ω) be a zero of F at some e ≥ 0, with q < 1 at the radius ρ. Then for every k and
every ρ′ < ρ, Σ (1+|μ|)^k |f_{j,μ}| ρ′^j is finite for f = Y, Z, E, c.* So (H₂) follows from the certificate.

*Proof.* Let S_s f(u, θ) = f(u, θ+s), an isometry of 𝒜_r that respects products and commutes with A_e, B, H and I. The curve
s ↦ S_s f is C^k in 𝒜_r exactly when the sum above, with r for ρ′, is finite (dominated convergence one way, Fatou's lemma
the other).

1. For r ≤ ρ the constant q at the radius r is at most q at ρ. So near Y in 𝒜_r the equation for E has one solution, which
   depends analytically on Y, and so do c, Z and G = cZ. This map commutes with S_s. If s ↦ S_s Y is C^k in 𝒜_r, then so
   is s ↦ S_s G.
2. Y = A_e G, so |μ||Y_{j,μ}| ≤ ω⁻¹(1+e(2j+1))|G_{j,μ}|. For r′ < r the factor (1+e(2j+1))(r′/r)^j is bounded. So if
   s ↦ S_s G is C^k in 𝒜_r, then s ↦ S_s Y is C^{k+1} in 𝒜_{r′}.

Start from k = 0 at ρ and go through k steps with radii between ρ′ and ρ. ∎ At e = 0 no radius is lost. *Proved.*

**Lemma H′ (analytic in θ, and a little beyond ρ).** *Suppose the inequalities of Lemma 2 of A_all.md hold strictly, and the
bound Op of the paths is finite with q < 1 for some weight e^{σ₁|μ|}, σ₁ > 0, and for some x₁^j, x₁ > 1. Then the zero
has finite norm with the weight e^{σ|μ|}ρ₁^j for some σ > 0 and ρ₁ > ρ.* The program evaluates Op at such weights, so
the hypotheses are part of its run.

*Proof.* Let K = 1 − F′(x₀), let M_{s,p} bound the paths with harmonic shift s and power shift p, uniformly in the column.
By the Cauchy–Schwarz inequality the two finite bounds give q < 1 and Σ M_{s,p}(e^{σ₁s}x₁^p)^{1/2} < ∞. In the norm with the
weight w = e^{σ|μ|}(ρ₁/ρ)^j, a column of K has size at most e^{σs₀}(ρ₁/ρ)^{p₀} times its old size plus the sum of the
weighted M_{s,p} over s > s₀ or p > p₀. Let σ → 0 and ρ₁ → ρ, then s₀, p₀ → ∞: the largest column tends to the old one,
uniformly over all columns. X′ is a finite matrix plus the identity, so the same holds for Z, and R and C are continuous
in the weight. So for σ and ρ₁ − ρ small the contraction closes in the weighted space with the same r. Its fixed point is
in the old ball, where the zero is unique. ∎ *Proved.* So b, c and φ are real analytic in (t, r) for t < 0 and
r ≤ |t|√(nρ), and the metric is real analytic in Cartesian coordinates, at the center and across the cone.

**Lemma C (the cone).** *Let m be the largest c(u, θ) for real 0 ≤ u ≤ ρ and suppose e m² < ρ. Then ωx′ = x − c(e x², θ) has a
2π-periodic solution x_h. Every periodic solution in 0 ≤ x < √(ρ/e) satisfies 1 ≤ x ≤ m, so e ≤ u_h ≤ e m² < ρ. If c_x < 1
for 1 ≤ x ≤ m, where c_x = e x cE, then x_h is the only one, and it is the only ingoing radial light ray that stays in
r < |t|√(nρ) and reaches (t, r) = (0, 0).*

*Proof.* c ≥ 1, so x − c ≤ 0 at x = 1, and x − c ≥ 0 at x = m. Backward in θ no solution leaves [1, m], and c is defined
there because e m² < ρ. The backward period map is continuous and maps [1, m] into itself, so it has a fixed point. At a
maximum or minimum of a periodic solution x′ = 0, so x = c lies in [1, m]. If x₁ < x₂ are two solutions in [1, m] with
δ = x₂ − x₁, then ωδ′ ≥ (1 − max c_x)δ, so δ grows exponentially: two periodic ones cannot exist, and any other solution
leaves [1, m]. Below 1, ωx′ ≤ x − 1 takes it to the center x = 0. Above m, ωx′ ≥ x − m takes it out of r < |t|√(nρ). ∎
*Proved*, given the numbers m and max c_x. Both fall to 1 and to 0 like 1/n, so they hold for all large n without a
computation.

## 4. From D = ∞ to every large D

**Proposition L** (*proved*, *conditional* on the D = ∞ certificate). *There are N₀ and C such that for every real n ≥ N₀ the
map F of A_all.md 6 has exactly one zero (Y_n, ω_n) in the certified ball, and |(Y_n, ω_n) − (Y_∞, ω_∞)| ≤ C/n. For each
integer D ≥ N₀ + 2 it is a spacetime with every property of A_all_spacetime.md 5. In particular |Δ(D) − Δ∞| ≤ C′/D.*

*Proof.* On a ball around the center, F at e differs from F at e = 0 by O(e) in norm, with its first two derivatives:

- A_e − A₀ multiplies by e(2j+1)/(2j+1+iμω), of modulus at most e.
- H − 1 is not small, but E enters c and W only through I E, and there I(1 − H) multiplies by at most ρe₁. Every other
  place where E enters has a factor e or e₁, and E is bounded because its contraction constant is O(e).
- c, W, Z and cZ are analytic functions of I E and Y.

So the numbers R, Z, C of Lemma 2 change by O(e), and the strict inequalities survive for small e with the same X′. The
distance is O(e) because F_e(x_∞) = F_e(x_∞) − F₀(x_∞) = O(e). For large n, e m² < ρ and c_x < 1 hold (Lemma C), and
Lemma H applies. ∎

This is the argument that [CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md) 4 sketched. **What `nk_box.py` adds is the
value of N₀.** If its boxes cover 0 ≤ 1/n ≤ 1/N₀, the theorem reads: *for every D ≥ N₀ + 2 there is a discretely
self-similar solution of Einstein's equations with a massless scalar field, regular at the center and real analytic
through its past light cone, with the enclosed Δ(D), and Δ(D) → Δ∞.* It would replace Corollary C's limit. It would not say
that the solution is unique among all echoing solutions, that it is critical, or anything about D < N₀ + 2.
