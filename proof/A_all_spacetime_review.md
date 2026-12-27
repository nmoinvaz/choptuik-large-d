# Is the certified solution a spacetime, and is it the critical one? Review of A_all_spacetime.md (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. The checks here were written without the code of
`spacetime_check.py`. It was written before the certificates it rests on were reviewed; they are now (the table of
[A_all.md](A_all.md)). Status words as in [AGENTS.md](../AGENTS.md). Code: `solver/inner_conv/einstein_check.py`,
`mode_pilot.py`, `center_compare.py`.

## 1. Verdict

- **A spacetime?** Yes, if the certificate at the same finite D is right. Then the fields of [A_all.md](A_all.md) are an
  exact solution of Einstein's equations with a massless scalar field, regular at the center and real analytic through
  the past light cone. Such certificates close at D = 200, 300, 500, 1000, 10000 and 100000 (A_all.md 6) and for every
  real D ≥ 175 (A_all.md 7; the second program, [A_all_box_second.md](A_all_box_second.md), from D = 200). At D = ∞
  itself there is no spacetime. But the D = ∞ certificate alone gives one in every dimension above some bound (section
  4), with a bound that is not made explicit there.
- **No wrong statement was found** in [A_all_spacetime.md](A_all_spacetime.md). One proof has a step to repair (section
  2, finding 1), one condition is stronger than needed (2), and three remarks are out of date or too cautious (3 to 5).
- **The two small gaps close on paper** (section 3): smoothness in θ, and the uniqueness and place of the cone.
- **"The critical solution"?** Its meaning in the literature is one growing mode. A float64 pilot (section 5) finds one
  physical growing mode at D = ∞, 1000, 100 and 45, among spherical modes that are analytic at the cone. The count at D
  = ∞ has since been *certified* ([A_all_modes.md](A_all_modes.md)). By Theorem M it serves every D above some bound,
  and [A_all_modes_box.md](A_all_modes_box.md) gives it, 10026/13 = 771.23…. Modes that are not spherical are not
  covered.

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

1. **Proposition 3b, the period map.** The proof uses the forward map P on [x_−, x_+]. A ray that starts at x_+ can
   leave x < x_ρ within one period (neighbors separate by up to e^{2π/ω} ≈ 5), and then P(x_+) is not defined. The
   backward map works: see Lemma C below. The result stands.
2. **The uniqueness condition e x_ρ‖cE‖ < 1** is stronger than needed and fails near n = 40. It is enough that c_x < 1
   for 1 ≤ x ≤ c_max (Lemma C). There c_x is at most 0.016, 0.059, 0.13, 0.20 and 0.25 at D = 1000, 250, 100, 60 and 45
   (*numerical evidence*).
3. **"No finite n has been run: its map has e = 0"** (section 0) is out of date: `nk_point.py` has the finite-n map
   (A_all.md 6). Its norm needs e‖c‖²/ρ < 1, so it cannot reach n below about 60 (A_all.md 6). "Expected D ≳ 35 to 65"
   should read D ≳ 62 for this norm.
4. **Y(0, ·) ≢ 0 needs no assumption** (sections 0 and 7.3). The equations read forward give every coefficient from Y(0,
   ·) and ω, so Y(0, ·) ≡ 0 gives Y ≡ 0, which is not in the ball around a center with ‖Ȳ‖ ≈ 12.
5. **The extension beyond ρ is not needed for "critical"** (section 5, missing item 2). What happens at x ≤ x_h depends
   only on data at x ≤ x_h, because the cone is a characteristic. The extension matters for a different claim, that the
   solution has a naked singularity.
6. **The cone's numbers there use the D = ∞ fields**, as the note says. With the solutions at finite D, c_max(ρ =
   37/1024) rises from 1.188 to 1.193 at D = 45, and e c_max² = 0.0331 is still below ρ = 0.0361. The mean of x_h is
   1.084.

Exact, given a solution of the four equations with the stated convergence: Statements 1 and 2, Lemma 3a, Proposition 3b
as repaired, Statement 3. Resting on the certificate: that such a solution exists, its Δ, and its uniqueness in a ball.
Resting on float64 fields: the numbers c_max and c_x, so also the D from which the cone lies inside. The certificate
can give both, since max c ≤ ‖c‖ and ‖c‖ is in its output.

## 3. The two small gaps

Notation of A_all.md: 𝒜_ρ, A_e, B, H, I f = ½∫₀^u f, and q < 1 the contraction constant of the equation for E.

**Lemma H (smoothness in θ).** *Let (Y, ω) be a zero of F at some e ≥ 0, with q < 1 at the radius ρ. Then for every k
and every ρ′ < ρ, Σ (1+|μ|)^k |f_{j,μ}| ρ′^j is finite for f = Y, Z, E, c.* So (H₂) follows from the certificate.

*Proof.* Let S_s f(u, θ) = f(u, θ+s), an isometry of 𝒜_r that respects products and commutes with A_e, B, H and I. The
curve s ↦ S_s f is C^k in 𝒜_r exactly when the sum above, with r for ρ′, is finite (dominated convergence one way,
Fatou's lemma the other).

1. For r ≤ ρ the constant q at the radius r is at most q at ρ. So near Y in 𝒜_r the equation for E has one solution,
   which depends analytically on Y, and so do c, Z and G = cZ. This map commutes with S_s. If s ↦ S_s Y is C^k in 𝒜_r,
   then so is s ↦ S_s G.
2. Y = A_e G, so |μ||Y_{j,μ}| ≤ ω⁻¹(1+e(2j+1))|G_{j,μ}|. For r′ < r the factor (1+e(2j+1))(r′/r)^j is bounded. So if
   s ↦ S_s G is C^k in 𝒜_r, then s ↦ S_s Y is C^{k+1} in 𝒜_{r′}.

Start from k = 0 at ρ and go through k steps with radii between ρ′ and ρ. ∎ At e = 0 no radius is lost. *Proved.*

**Lemma H′ (analytic in θ, and a little beyond ρ).** *Suppose the inequalities of Lemma 2 of A_all.md hold strictly, and
the bound Op of the paths is finite with q < 1 for some weight e^{σ₁|μ|}, σ₁ > 0, and for some x₁^j, x₁ > 1. Then the
zero has finite norm with the weight e^{σ|μ|}ρ₁^j for some σ > 0 and ρ₁ > ρ.* The program evaluates Op at such weights,
so the hypotheses are part of its run.

*Proof.* Let K = 1 − F′(x₀), let M_{s,p} bound the paths with harmonic shift s and power shift p, uniformly in the
column. By the Cauchy–Schwarz inequality the two finite bounds give q < 1 and Σ M_{s,p}(e^{σ₁s}x₁^p)^{1/2} < ∞. In the
norm with the weight w = e^{σ|μ|}(ρ₁/ρ)^j, a column of K has size at most e^{σs₀}(ρ₁/ρ)^{p₀} times its old size plus the
sum of the weighted M_{s,p} over s > s₀ or p > p₀. Let σ → 0 and ρ₁ → ρ, then s₀, p₀ → ∞: the largest column tends to
the old one, uniformly over all columns. X′ is a finite matrix plus the identity, so the same holds for Z, and R and C
are continuous in the weight. So for σ and ρ₁ − ρ small the contraction closes in the weighted space with the same r.
Its fixed point is in the old ball, where the zero is unique. ∎ *Proved.* So b, c and φ are real analytic in (t, r) for
t < 0 and r ≤ |t|√(nρ), and the metric is real analytic in Cartesian coordinates, at the center and across the cone.

**Lemma C (the cone).** *Let m be the largest c(u, θ) for real 0 ≤ u ≤ ρ and suppose e m² < ρ. Then ωx′ = x − c(e x², θ)
has a 2π-periodic solution x_h. Every periodic solution in 0 ≤ x < √(ρ/e) satisfies 1 ≤ x ≤ m, so e ≤ u_h ≤ e m² < ρ. If
c_x < 1 for 1 ≤ x ≤ m, where c_x = e x cE, then x_h is the only one, and it is the only ingoing radial light ray that
stays in r < |t|√(nρ) and reaches (t, r) = (0, 0).*

*Proof.* c ≥ 1, so x − c ≤ 0 at x = 1, and x − c ≥ 0 at x = m. Backward in θ no solution leaves [1, m], and c is defined
there because e m² < ρ. The backward period map is continuous and maps [1, m] into itself, so it has a fixed point. At a
maximum or minimum of a periodic solution x′ = 0, so x = c lies in [1, m]. If x₁ < x₂ are two solutions in [1, m] with
δ = x₂ − x₁, then ωδ′ ≥ (1 − max c_x)δ, so δ grows exponentially: two periodic ones cannot exist, and any other solution
leaves [1, m]. Below 1, ωx′ ≤ x − 1 takes it to the center x = 0. Above m, ωx′ ≥ x − m takes it out of r < |t|√(nρ). ∎
*Proved*, given the numbers m and max c_x. Since x ≤ m on the strip, both e m² and max c_x fall like 1/n, so the two
conditions hold for all large n without a computation.

## 4. From D = ∞ to every large D

**Proposition L** (*proved*, *conditional* on the D = ∞ certificate). *There are N₀ and C such that for every real n ≥
N₀ the map F of A_all.md 6 has exactly one zero (Y_n, ω_n) in the certified ball, and |(Y_n, ω_n) − (Y_∞, ω_∞)| ≤ C/n.
For each integer D ≥ N₀ + 2 it is a spacetime with every property of A_all_spacetime.md 5. In particular |Δ(D) − Δ∞| ≤
C′/D.*

*Proof.* On a ball around the center, F at e differs from F at e = 0 by O(e) in norm, with its first two derivatives:

- A_e − A₀ multiplies by e(2j+1)/(2j+1+iμω), of modulus at most e.
- H − 1 is not small, but E enters c and W only through I E, and there I(1 − H) multiplies by at most ρe₁. Every other
  place where E enters has a factor e or e₁, and E is bounded because its contraction constant is O(e).
- c, W, Z and cZ are analytic functions of I E and Y.

So the numbers R, Z, C of Lemma 2 change by O(e), and the strict inequalities survive for small e with the same X′. The
distance is O(e) because F_e(x_∞) = F_e(x_∞) − F₀(x_∞) = O(e). For large n, e m² < ρ and c_x < 1 hold (Lemma C), and
Lemma H applies. ∎

This is the argument that [CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md) 4 sketched. **What `nk_box.py` adds is
the value of N₀.** If its boxes cover 0 ≤ 1/n ≤ 1/N₀, the theorem reads: *for every D ≥ N₀ + 2 there is a discretely
self-similar solution of Einstein's equations with a massless scalar field, regular at the center and real analytic
through its past light cone, with the enclosed Δ(D), and Δ(D) → Δ∞.* It would replace Corollary C's limit. It would not
say that the solution is unique among all echoing solutions, that it is critical, or anything about D < N₀ + 2.

## 5. Growing modes: the set-up and the pilot

**What a mode is here.** Perturb Y by e^{λτ}h(u, θ), τ = −ln(−t). Then ω∂_θ becomes ω∂_θ + λ in the two evolution
equations. The equations for E and c have no time derivative and do not change. So h is a mode exactly when h = K(λ)h,
where K(λ) is the derivative K of A_all.md 6 with the two diagonals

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
3. K(λ+2iω) = e^{−2iθ}K(λ)e^{2iθ}, and the modes with even harmonics in h are those with odd ones at λ + iω. So a strip
   of height 2ω holds every spherical mode once.
4. The gauge is c = 1 at the center, so t is proper time there, and the only gauge mode left is the shift of t: λ = 1
   with h = (2T+1+ω∂_θ)Y. The shift of θ is λ = 0 with h = Y_θ. At D = ∞ the shift of r² (LARGE_D.md, Proposition 5) is
   λ = 2. All three are exact. The solver's gauge pins the cone, so its gauge rate is 0.9927 at D = 1000 and not 1.
5. K(λ) at e tends to K(λ) at e = 0 in norm, with an error O(e) that is uniform in Re λ ≥ −½ and Im λ in a period. The
   terms are those of Proposition L.
6. The certificate already gives that 0 is simple. Its derivative F′ in (Y, ω) has an inverse, and ∂_ω acts on the
   equation as ∂_λ does on h = Y_θ. If 0 were not simple, F′ would have a kernel.

**Theorem M** (*proved*, *conditional* on the D = ∞ certificate and on the count at D = ∞). *Suppose that at D = ∞ the
only singular points of 1 − K(λ) with Re λ ≥ −δ, up to shifts by 2iω, are 0, 1 and 2, each simple. Then for all n above
some N₁ the solution of Proposition L has exactly three there: 0, 1 and a real simple λ(n) with |λ(n) − 2| ≤ C/n.* So it
has exactly one physical growing mode among the spherical perturbations in 𝒜_ρ, and γ = 1/λ(n) → 1/2. *Proof.* Gohberg
and Sigal's operator form of Rouché's theorem (1971, Theorem 2.2, read in translation;
[LIT_REVIEW.md](../notes/LIT_REVIEW.md), last section) keeps the count under the O(e) change. By 4, 0 and 1 stay. The
third is real, because λ̄ is a singular point when λ is. Far to the right there are none, uniformly in small e: K(λ) has
A_λ as its last factor, |A_λ| ≤ e + 1/(1 + Re λ), and B_λ is no larger than at λ = 0, so ‖K(λ)‖ < 1. ∎

**The pilot** (*numerical evidence*, float64). `mode_pilot.py` forms K(λ) on j ≤ J, |μ| ≤ M from a state of `conv.py`.
The forecast was committed first (section 9).

The zeros, as distances from 0 and 1, and the physical rate beside the full solver's (`hp/data/gamma_form_s.csv`,
`gamma_all.csv`; exact at D = ∞):

| D | harmonics of the state | J, M | zero near 0 | zero near 1 | physical rate | known |
|---|---|---|---|---|---|---|
| ∞ | 17 | 36, 17 | below 10⁻¹² | below 10⁻¹² | 2.000000000000 | 2.000000000000 |
| 1000 | 17 | 36, 17 | −1.0×10⁻¹² | below 10⁻¹² | 2.003004530881 | 2.003004530881 |
| 61.021123 | 13 | 40, 13 | +2.9×10⁻⁷ | +9.1×10⁻⁷ | 2.043535883265 | 2.043535896327 |
| 45.050722 | 13 | 40, 13 | +3.1×10⁻⁴ | +6.8×10⁻⁴ | 2.056724492342 | 2.056738610147 |

The winding of det(1 − K) round the strip, which counts the modes in it. "Same" is |Im λ| ≤ ω/2 and "other" is the same
strip about Im λ = ω (the modes with even harmonics). The physical mode is in "same", with 0 and 1:

| D | J, M | Re λ | same | other | largest inverse on the contour |
|---|---|---|---|---|---|
| ∞ | 36, 17 | −0.1 to 112 | 3 | 0 | 8×10⁷ |
| 1000 | 36, 17 | −0.1 to 112 | 3 | 0 | 1×10⁸ |
| 100 | 24, 13 | −0.1 to 16 | 3 | 0 | 8×10⁹ |
| 100 | 36, 13 | −0.1 to 16 | 3 | 0 | 3×10⁹ |
| 45.050722 | 24, 13 | −0.1 to 16 | 6 | 2 | 1×10¹⁰ |
| 45.050722 | 30, 13 | −0.1 to 16 | 4 | 3 | 3×10¹¹ |
| 45.050722 | 44, 13 | −0.1 to 16 | 3 | 0 | 2×10¹³ |
| 45.050722 | 54, 13 | −0.1 to 16 | 3 | 0 | 1×10¹³ |

- At D = ∞, 1000 and 100 the count is 3 and 0: the shifts of θ and t, and one physical mode.
- **At D = 45 a block with too few powers counts wrong**: 6 and 2 with 24 powers, 4 and 3 with 30. With 44 and 54 it is
  3 and 0. The paths that raise the power fall only like (e c²/ρ)^j there. So the extra zeros come from the cut. A proof
  must bound the powers left out, and near D = 45 this norm cannot (A_all.md 6).
- At D = 45 and 61 the runs with `--want` exit 1. The zeros at D = 45 miss 0 and 1 by up to 7×10⁻⁴, and at both the
  known vectors miss their criterion. The states have 13 harmonics, too few there: the inverse near a zero is 10⁸ to
  10¹⁰.
- n times the change of K(λ) from D = ∞, in the largest column sum of the block, is 75, 79 and 80 at D = 100, 1000 and
  10000 (λ = 0.5), and 118, 129 and 130 at λ = 1 + iω/2 (`--limit`). So the error in point 5 is O(1/n) in the pilot too.

All numbers of this section: [mode_pilot.csv](../solver/inner_conv/data/mode_pilot.csv), written by the runs of section
8.

**Why a proof looks cheap.** The inverse of 1 − K(λ) is large on the contour, up to 10⁸, but only in about four
directions: at most 4 singular values are below 0.1. With those four set aside as a border (a Schur complement), the
bordered inverse is at most 13.3 in the column-sum norm at D = ∞, ρ = 0.045, and 77 arcs, on each of which one inverse
serves, cover the contour to Re λ = 112 (`--arcs=-0.1:112:4`; 75 arcs at D = 1000). From there on ‖K(λ)‖ < 1 by norms
alone (`--norms=1`). `nk_cert.py` already bounds the paths that leave the block and return with weights ‖X′‖ of 5×10⁵ to
8×10⁶ at λ = 0 (`solver/inner_conv/data/nk_review_runs.csv` on branch wip/i361-nk-review), so its tail bounds are of the
strength this needs.

## 6. The large gaps

### (a) Exactly one growing mode

- *To prove.* At D = ∞: no singular point of 1 − K(λ) with Re λ ≥ −δ other than 0, 1, 2, each simple. Theorem M then
  gives every large D. For a given range of n: the same count for each box of 1/n.
- *Method.* On the contour Re λ from −0.1 to 112, height 2ω, show |X′_λ(K(λ) − PK(λ)P)| < 1 with P the block and X′_λ
  the bordered inverse of the block. By Gohberg and Sigal the count is then that of the finite matrix, whose determinant
  on each arc is that of a 4 × 4 matrix with explicit series in λ. The winding must come out as 3. Since 0, 1 and 2 are
  known exactly, they are then simple and there is nothing else.
- *What exists.* The fields, the tails and the block matrices of `nk_cert.py` (D = ∞) and `nk_point.py` (finite D), with
  2j+1+λ and 2j+2+λ for 2j+1 and 2j+2. New: the border, the arcs and the 4 × 4 determinant.
- *Cost.* 77 arcs in the pilot, each like one run of `nk_cert.py`, which takes 1 to 4 minutes with 5 or 6 threads
  (A_all.md 5). That is 1.3 to 5 hours at D = ∞ on one machine. I allow three times that, up to 15 hours, for arcs that
  must be split. The basis is a float64 pilot with 558 unknowns, not a run of the bounds. The code is not written.
- *What the count would not cover.* (i) Modes that are smooth but not analytic at the cone. The literature's count asks
  for regularity at the center and at the cone, and the full solver asks for a convergent series there. Finite
  smoothness is not enough: the singular branch at the cone has the exponent (n/2 − λ)/λ_g − 1
  ([MODE_COUNT.md](../notes/MODE_COUNT.md) 1), so at large n it has many derivatives for every λ: about D/2 for a
  growing one ([A_all_modes_smooth.md](A_all_modes_smooth.md) 3). That C^∞ modes are analytic is plausible by the method
  of Galkowski and Zworski (Proc. London Math. Soc. 123, 498 (2021)) and Petersen and Vasy (Commun. Math. Phys. 402,
  2547 (2023)); I read abstracts only. (ii) Non-spherical modes. (iii) Nonlinear evolution near the threshold.

### (b) Beyond |u| = ρ

- *To prove.* For x from √(ρ/e) to ∞: b stays finite and x − c stays positive. Then regularity at t = 0, and further to
  the Cauchy horizon.
- *Method.* A page-long estimate fails. In the p equation the growth rate is about nc/(2x(x−c)), and its integral from
  x_ρ is about 50 at n = 60 and 110 at n = 1000 (`einstein_check.py --only=6`), so the bound grows by e^{50} or more.
  The true solution does not grow like that, because p + m stays small. The power series cannot be carried there either:
  with w = −t/√(t² + κr²) as the variable, the nearest singularities (|u| ≈ 0.09, 127° from the axis) stay inside
  |1 − w| < 1 for every κ, and t = 0 is at |1 − w| = 1. A Fourier–Chebyshev expansion on an interval of w, the method of
  Reiterer and Trubowitz at D = 4, is the natural choice, with the certificate's fields at |u| = ρ as data.
- *What exists.* The certificate's fields at |u| = ρ, with all derivatives by Lemma H′. No code for the exterior.
- *Cost.* I have no basis for a number: there is not even a float64 solution there. The first step is one.
- *Value.* Not needed for "critical" (finding 5). Needed for "naked singularity".

### (c) The branch the full solver follows

- *To prove.* That the zeros at all 0 ≤ 1/n ≤ 1/N₀ form one curve. Overlapping boxes of `nk_box.py` with unique zeros
  give this at once, by continuity. That a floating-point solution lies on the curve is a comparison, not a theorem.
- *Done since this review was written.* The boxes exist: the zeros form one family for every real D ≥ 200 and at D = ∞
  ([A_all.md](A_all.md) 7, reviewed in [A_all_box_review.md](A_all_box_review.md) and, from 200 to 299.6, in
  [A_all_box4_review.md](A_all_box4_review.md)), and the second program `nk_box_second.py` gives one family for every
  real D ≥ 200 ([A_all_box_second.md](A_all_box_second.md) 12 and 14 to 16; reviewed in
  [A_all_box_low_review.md](A_all_box_low_review.md), [A_all_box_49_review.md](A_all_box_49_review.md) and
  [A_all_box_second_d200_review.md](A_all_box_second_d200_review.md)). The comparison of a stored
  solution with the certified ball is made at D = 2231 and the other rungs of the ladder in
  [ALL_HARMONICS_MAP.md](../notes/ALL_HARMONICS_MAP.md) 7: ω agrees to 8.5×10⁻¹⁸ and Y(0, ·) to 2.6×10⁻¹³ over all
  harmonics, which is 0.083 of r. It is a comparison of digits of the first row, not of the rows j ≥ 1, so "the computed
  solution lies in the ball" is still not proved.
- *What exists.* Y(0, ·) and ω determine the solution. At D = 1000 `center_compare.py` finds the full solver's
  48-harmonic solution and the series with 23 harmonics to differ by 4.8×10⁻¹⁴ in Y(0, ·), of size 5.8, and by 2.5×10⁻¹⁴
  in ω (*numerical evidence*). The solver's center data cannot be continued to |u| = ρ by the forward recursion: the
  difference grows about tenfold per power. Δ agrees to 10⁻⁹ or better at five D from 100 to 100000
  (CONVERGENT_SERIES.md 2).
- *Cost.* Minutes per D once a certificate at that D exists: check that the solver's Y(0, ·) and ω lie within r plus the
  center's error.
- *Not covered.* Below n ≈ 60 this norm stops. The branch from there to D = 4, where Reiterer and Trubowitz's solution
  is, needs another variable, such as v = u/(u + a) of `conv_v.py`.

### (d) All large D at once

Section 4. The soft statement needs only the D = ∞ certificate. The explicit N₀ is `nk_box.py`'s. At single D,
`nk_point.py` closes at D = 100000, 10000, 1000, 500, 300 and 200 (A_all.md 6, the table of runs), and the explicit N₀
exists: every real D ≥ 200 by `nk_box.py` (A_all.md 7) and by `nk_box_second.py`
([A_all_box_second.md](A_all_box_second.md) 14 to 16, reviewed in the reviews named under (c)).

## 7. The gaps ranked by value over effort

| rank | gap | value | effort |
|---|---|---|---|
| 1 | a second implementation of the D = ∞ certificate | everything rests on it | not mine to estimate. The independent review is done and did not break it (`proof/A_all_review.md` on wip/i361-nk-review, cd504f1a2). Done since: `nk_second.py` and `nk_box_second.py` are second programs ([A_all.md](A_all.md) table) |
| 2 | (c) compare the stored solutions with each certified ball | ties the theorem to every number in the tables | minutes per D |
| 3 | (a) the count at D = ∞ | with Theorem M: one growing mode and γ → 1/2 for every large D | 1.3 to 5 hours of computing, 15 with splitting, plus new code. Done: [A_all_modes.md](A_all_modes.md) |
| 4 | (d) an explicit N₀ | "every large D" becomes "every D ≥ N₀ + 2" | `nk_box.py`; no box had closed by A_all.md 7 at 34fc5c69d. Done: every real D ≥ 200, see (c) |
| 5 | (a) the count in boxes of 1/n | an explicit bound for one growing mode | the same count once per box. Done: [A_all_modes_box.md](A_all_modes_box.md), every real D ≥ 10026/13 |
| 6 | (a)(i) smooth modes are analytic: *proved* for modes analytic at the center, which have the full radius ([A_all_modes_disc.md](A_all_modes_disc.md): Theorem 1 at D = ∞, Theorem 2 from D 200 up for a series that reaches past the cone). Open: smooth but not analytic modes at D = ∞, and, below D = 10026/13, a series that stops before the cone. From D = 10026/13 up the boundedness of the evolution over one period on a radial Sobolev space, hypothesis (HF) of [A_all_modes_smooth.md](A_all_modes_smooth.md), is *proved* ([A_all_modes_energy.md](A_all_modes_energy.md), Theorem E) | closes the definition of a mode | on paper, with the two cited papers to read first |
| 7 | (b) the exterior | the naked singularity | a new solver, then a new certificate |
| 8 | non-spherical modes, nonlinear stability | "critical" for collapse in general | open problems; no estimate |

After 1, 3 and 4 one may write: *for every D ≥ N₀ + 2 there is a discretely self-similar solution with exactly one
growing spherical mode that is analytic through the past light cone.* That is the literature's definition of a critical
solution, restricted to spherical symmetry and to analytic modes.

## 8. Commands

From `solver/inner_conv/`, Python 3.14 with sympy, numpy and scipy (`center_dd.py` needs hp's kernel). The states:

    conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz
    conv.py go inf17.npz 13:46:0.05:1000,13:50:0.05:250,13:54:0.052:100,13:60:0.054:60,13:66:0.056:45 --out=st
    conv.py go st_13_60_60.npz 13:60:0.054:61.021123,13:64:0.056:50.007491,13:66:0.056:45.050722 --out=st
    conv.py go inf17.npz 17:46:0.05:1000 --out=st
    conv.py go inf17.npz 17:46:0.05:10000 --out=st
    conv.py go st_17_46_1000.npz 23:46:0.05:1000 --out=st
    PYTHONPATH=../../hp center_dd.py solver_D1000.json 24 21 release_ls_h31_D1000.0000.npz
        (the state: raw-data repository, I1098-mac-a/ladder_records/D1000/)

| command | exit |
|---|---|
| `einstein_check.py --only=1`, `--only=2,3,4`, `--only=6` | 0 each |
| `einstein_check.py --only=5 --state=S`, S = st_13_46_1000, st_13_50_250, st_13_54_100, st_13_60_60, st_13_66_45 | 0 each |
| `einstein_check.py --only=1 --mutate=angular` | 1 |
| `einstein_check.py --only=2,3,4 --mutate=`kinetic, sign, energy, power | 1 each |
| `einstein_check.py --only=5 --state=st_13_54_100.npz --mutate=`omega, kinetic | 1 each |
| `einstein_check.py --only=6 --mutate=angle` | 1 |
| `mode_pilot.py inf17.npz --zeros=0,1,2 --want=0,1,2 --rho=0.045` | 0 |
| `mode_pilot.py st_17_46_1000.npz --zeros=0,1,2.003 --want=0,1,2.003004530880695 --rho=0.045` | 0 |
| the same without `--rho`, with `--mutate=`half, energy, center | 1 each |
| `mode_pilot.py st_13_60_61.021123.npz --zeros=0,1,2.0435 --want=0,1,2.0435358963267 --box=40:13 --rho=0.045` | **1** |
| `mode_pilot.py st_13_66_45.050722.npz --zeros=0,1,2.0567 --want=0,1,2.0567386101472 --box=40:13 --rho=0.045` | **1** |
| `mode_pilot.py S --box=36:17 --rho=0.045 --count=-0.1:112:-0.5:0.5,-0.1:112:0.5:1.5 --want=3,0`, S = inf17, st_17_46_1000 | 0 each |
| `mode_pilot.py st_13_54_100.npz --box=J:13 --rho=0.045 --count=-0.1:16:-0.5:0.5,-0.1:16:0.5:1.5 --want=3,0`, J = 24, 36 | 0 each |
| the same on st_13_66_45.050722.npz, J = 44, 54 | 0 each |
| the same on st_13_66_45.050722.npz, J = 24, 30 | **1** each |
| `mode_pilot.py st_17_46_1000.npz --count=2.5:8:-0.5:0.5 --want=1 --box=24:13` (a wrong count must fail) | 1 |
| `mode_pilot.py S --limit=inf17.npz --box=24:13 --rho=0.045`, S = st_13_54_100, st_17_46_1000, st_17_46_10000 | 0 each |
| `mode_pilot.py inf17.npz --arcs=-0.1:112:4 --box=30:17 --rho=0.045`; `--arcs=-0.1:16:4 --norms=1 --box=24:13 --rho=0.045` | 0 each |
| `center_compare.py st_23_46_1000.npz solver_D1000.json` | 0 |
| the same with `--mutate=phase` | 1 |

The exits in bold are failures of the pilot itself, not controls (section 5). `--limit`, `--arcs` and `--norms` only
print numbers and have no criterion, so their exit 0 shows nothing.

Four of these runs (Re λ to 112 at D = ∞ and 1000, J = 36 at D = 100, J = 54 at D = 45) went through a pipe that hid the
exit code. Their 0 is read from the last line, "all ok", which the program prints exactly when it exits 0.

## 9. The forecast, and what came out

Committed at 34fddf802, 08:06 UTC, before the first run of `mode_pilot.py`:

| forecast | outcome |
|---|---|
| D = ∞: zeros at 0, 1, 2 within 10⁻⁶ | yes, within 5×10⁻¹² with the block of the forecast. A first run with the smaller block 24, 13 missed by up to 2.4×10⁻⁵ |
| D = 1000: zeros at 0, 1, 2.0030045309 within 10⁻⁶, none at the solver's gauge rate | yes, within 4×10⁻¹¹ |
| windings 3 and 0 for Re λ up to 8 | yes at D = ∞. At D = 1000 the strips run went further, to 16 and 112: 3 and 0 |
| control half: 1 and the physical rate move by more than 10⁻² | **half right**: the zero at 1 is gone, but the physical rate moves by only 4.9×10⁻³ |
| control center: not a mode | yes, its residual is 0.17 |

The D = 45, 61 and 100 runs were not in the forecast. The time in the forecast's own heading, 08:15, was a guess and is
wrong. The commit's clock is the record.

## 10. Text proposed for other files

- A_all_spacetime.md 0: replace "No finite n has been run: its map has e = 0" by "`nk_point.py` has the finite-n map
  (A_all.md 6)", and "no certificate has been run at finite n" (9) likewise. Replace "(H₂) should follow from (H)" by
  "(H₂) follows from the certificate: A_all_spacetime_review.md, Lemma H".
- A_all_spacetime.md 3, Proposition 3b: replace its last part and its proof by Lemma C.
- A_all.md 6, after "Lemma 1 holds with these equations": "What such a zero says about spacetimes is in
  A_all_spacetime.md and its review. The D = ∞ certificate alone gives a zero for every large n
  (A_all_spacetime_review.md, Proposition L)."
- CONVERGENT_SERIES.md 1: "The past light cone lies at u = 1/n up to the gauge" by "at u_h(θ) = x_h(θ)²/n, x_h the
  periodic solution of ωx′ = x − c; at D = 45 the mean of x_h is 1.084".
