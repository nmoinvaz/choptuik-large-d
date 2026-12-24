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
*Proved*, given the numbers m and max c_x. Since x ≤ m on the strip, both e m² and max c_x fall like 1/n, so the two
conditions hold for all large n without a computation.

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

## 5. Growing modes: the set-up and the pilot

**What a mode is here.** Perturb Y by e^{λτ}h(u, θ), τ = −ln(−t). Then ω∂_θ becomes ω∂_θ + λ in the two evolution equations.
The equations for E and c have no time derivative and do not change. So h is a mode exactly when h = K(λ)h, where K(λ) is
the derivative K of A_all.md 6 with the two diagonals

```math
A_\lambda = \frac{1+e(2j+1)}{2j+1+\lambda+i\mu\omega},\qquad B_\lambda:\ u^{j+1}\mapsto\frac{2(j+1)}{2j+2+\lambda+i\mu\omega}\,u^j .
```

So yes: the linearized problem is again a fixed point with diagonal multipliers in the same Banach space, and
`nk_point.py` needs a change in two lines to form it. The facts that make a count possible, for Re λ > −1 (*proved*,
given a zero (Y, ω)):

1. K(λ) is analytic in λ. It has no poles, unlike the full solver's determinant, whose horizon series has some.
2. 1 − K(λ) is Fredholm of index 0. At e = 0 K(λ) is compact. At e > 0 and Re λ ≥ 0 the bounds "high powers" and "high
   harmonics" of A_all.md 6 hold with μω + Im λ for μω, so they are below 1 for J and M₂ large when e‖c‖²/ρ and its
   companion terms are. Then 1 − K(λ) is an invertible operator plus one of finite rank.
3. K(λ+2iω) = e^{−2iθ}K(λ)e^{2iθ}, and the modes with even harmonics in h are those with odd ones at λ + iω. So a strip of
   height 2ω holds every spherical mode once.
4. The gauge is c = 1 at the center, so t is proper time there, and the only gauge mode left is the shift of t: λ = 1
   with h = (2T+1+ω∂_θ)Y. The shift of θ is λ = 0 with h = Y_θ. At D = ∞ the shift of r² (LARGE_D.md, Proposition 5) is
   λ = 2. All three are exact. The solver's gauge pins the cone, so its gauge rate is 0.9927 at D = 1000 and not 1.
5. K(λ) at e tends to K(λ) at e = 0 in norm, with an error O(e) that is uniform in Re λ ≥ −½ and Im λ in a period. The
   terms are those of Proposition L.

**Theorem M** (*proved*, *conditional* on the D = ∞ certificate and on the count at D = ∞). *Suppose that at D = ∞ the only
singular points of 1 − K(λ) with Re λ ≥ −δ, up to shifts by 2iω, are 0, 1 and 2, each simple. Then for all n above some N₁
the solution of Proposition L has exactly three there: 0, 1 and a real simple λ(n) with |λ(n) − 2| ≤ C/n.* So it has
exactly one physical growing mode among the spherical perturbations in 𝒜_ρ, and γ = 1/λ(n) → 1/2. *Proof.* Gohberg and
Sigal's operator form of Rouché's theorem (1971; I read secondary statements of it, not the paper) keeps the count under
the O(e) change. By 4, 0 and 1 stay. The third is real, because λ̄ is a singular point when λ is. ∎

**The pilot** (*numerical evidence*, float64). `mode_pilot.py` forms K(λ) on j ≤ J, |μ| ≤ M from a state of `conv.py`. The
forecast was committed first (section 9).

PILOT_TABLE

**Why a proof looks cheap.** The inverse of 1 − K(λ) is large on the contour, up to 10⁸, but only in about four
directions: at most 4 singular values are below 0.1. With those four set aside as a border (a Schur complement), the
bordered inverse is at most 12 in the column-sum norm at D = ∞, ρ = 0.045, and the contour to Re λ = 16 splits into about
65 arcs on which one inverse serves (`--arcs=-0.1:16:4`). From Re λ = 112 on, ‖K(λ)‖ < 1 by norms alone (`--norms=1`).
`nk_cert.py` already bounds the paths that leave the block and return with weights ‖X′‖ of 5×10⁵ to 8×10⁶ at λ = 0
(`solver/inner_conv/data/nk_review_runs.csv` on branch wip/i361-nk-review), so its tail bounds are of the strength this
needs.

## 6. The large gaps

### (a) Exactly one growing mode

- *To prove.* At D = ∞: no singular point of 1 − K(λ) with Re λ ≥ −δ other than 0, 1, 2, each simple. Theorem M then gives
  every large D. For a given range of n: the same count for each box of 1/n.
- *Method.* On the contour Re λ from −0.1 to 112, height 2ω, show |X′_λ(K(λ) − PK(λ)P)| < 1 with P the block and X′_λ the
  bordered inverse of the block. By Gohberg and Sigal the count is then that of the finite matrix, whose determinant on
  each arc is that of a 4 × 4 matrix with explicit series in λ. The winding must come out as 3. Since 0, 1 and 2 are known
  exactly, they are then simple and there is nothing else.
- *What exists.* The fields, the tails and the block matrices of `nk_cert.py` (D = ∞) and `nk_point.py` (finite D), with
  2j+1+λ and 2j+2+λ for 2j+1 and 2j+2. New: the border, the arcs and the 4 × 4 determinant.
- *Cost.* About 80 arcs (65 from the pilot, and some more from Re λ = 16 to 112), each like one run of `nk_cert.py`, which
  takes 1 to 4 minutes with 5 or 6 threads (A_all.md 5). That is 2 to 6 hours at D = ∞ on one machine, and I allow three times
  that for arcs that must be split. The basis is a float64 pilot with 350 unknowns, not a run of the bounds.
- *What the count would not cover.* (i) Modes that are smooth but not analytic at the cone. The literature's count asks
  for regularity at the center and at the cone, and the full solver asks for a convergent series there. Finite smoothness
  is not enough: the singular branch at the cone has the exponent (n/2 − λ)/λ_g − 1 ([MODE_COUNT.md](../notes/MODE_COUNT.md) 1),
  so at large n it has many derivatives for every λ. That C^∞ modes are analytic is plausible by the method of Galkowski
  and Zworski (Proc. London Math. Soc. 123, 498 (2021)) and Petersen and Vasy (Commun. Math. Phys. 402, 2547 (2023));
  I read abstracts only. (ii) Non-spherical modes. (iii) Nonlinear evolution near the threshold.

### (b) Beyond |u| = ρ

- *To prove.* For x from √(ρ/e) to ∞: b stays finite and x − c stays positive. Then regularity at t = 0, and further to the
  Cauchy horizon.
- *Method.* A page-long estimate fails. In the p equation the growth rate is about nc/(2x(x−c)), and its integral from x_ρ
  is about 50 at n = 60 and 110 at n = 1000 (`einstein_check.py --only=6`), so the bound grows by e^{50} or more. The true solution does not grow like that,
  because p + m stays small. The power series cannot be carried there either: with w = −t/√(t² + κr²) as the variable, the
  nearest singularities (|u| ≈ 0.09, 127° from the axis) stay inside |1 − w| < 1 for every κ, and t = 0 is at |1 − w| = 1. A
  Fourier–Chebyshev expansion on an interval of w, the method of Reiterer and Trubowitz at D = 4, is the natural choice,
  with the certificate's fields at |u| = ρ as data.
- *What exists.* The certificate's fields at |u| = ρ, with all derivatives by Lemma H′. No code for the exterior.
- *Cost.* I have no basis for a number: there is not even a float64 solution there. The first step is one.
- *Value.* Not needed for "critical" (finding 5). Needed for "naked singularity".

### (c) The branch the full solver follows

- *To prove.* That the zeros at all 0 ≤ 1/n ≤ 1/N₀ form one curve. Overlapping boxes of `nk_box.py` with unique zeros give
  this at once, by continuity. That a floating-point solution lies on the curve is a comparison, not a theorem.
- *What exists.* Y(0, ·) and ω determine the solution. At D = 1000 `center_compare.py` finds the full solver's 48-harmonic
  solution and the series with 23 harmonics to differ by 4.8×10⁻¹⁴ in Y(0, ·), of size 5.8, and by 2.5×10⁻¹⁴ in ω
  (*numerical evidence*). The solver's center data cannot be continued to |u| = ρ by the forward recursion: the difference grows about
  tenfold per power. Δ agrees to 10⁻⁹ or better at five D from 100 to 100000 (CONVERGENT_SERIES.md 2).
- *Cost.* Minutes per D once a certificate at that D exists: check that the solver's Y(0, ·) and ω lie within r plus the
  center's error.
- *Not covered.* Below n ≈ 60 this norm stops. The branch from there to D = 4, where Reiterer and Trubowitz's solution is,
  needs another variable, such as v = u/(u + a) of `conv_v.py`.

### (d) All large D at once

Section 4. The soft statement needs only the D = ∞ certificate. The explicit N₀ is `nk_box.py`'s.

## 7. The gaps ranked by value over effort

| rank | gap | value | effort |
|---|---|---|---|
| 1 | review of the D = ∞ certificate (running elsewhere) | everything rests on it | not mine to estimate |
| 2 | (c) compare the stored solutions with each certified ball | ties the theorem to every number in the tables | minutes per D |
| 3 | (a) the count at D = ∞ | with Theorem M: one growing mode and γ → 1/2 for every large D | 2 to 6 hours of computing, up to 18, plus new code |
| 4 | (d) an explicit N₀ | "every large D" becomes "every D ≥ N₀ + 2" | `nk_box.py` |
| 5 | (a) the count in boxes of 1/n | an explicit bound for one growing mode | the same count once per box |
| 6 | (a)(i) smooth modes are analytic | closes the definition of a mode | on paper, with the two cited papers to read first |
| 7 | (b) the exterior | the naked singularity | a new solver, then a new certificate |
| 8 | non-spherical modes, nonlinear stability | "critical" for collapse in general | open problems; no estimate |

After 1, 3 and 4 one may write: *for every D ≥ N₀ + 2 there is a discretely self-similar solution with exactly one growing
spherical mode that is analytic through the past light cone.* That is the literature's definition of a critical solution,
restricted to spherical symmetry and to analytic modes.
