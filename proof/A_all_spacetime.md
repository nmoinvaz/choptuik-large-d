# What a fixed point of the center series says about spacetimes (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Reviewed once, with its own checks, in
[A_all_spacetime_review.md](A_all_spacetime_review.md): no wrong statement found, one proof repaired, the review's own
checks run without `spacetime_check.py`. No second implementation of `spacetime_check.py`. The review's own note is not
reviewed. Status words as in [AGENTS.md](../AGENTS.md). Nothing here says a result is new. Code:
`solver/inner_conv/spacetime_check.py` (53 checks, exit 0; `--mutate=` kappa, signM, gth, dict, exponent, series, cone,
each exit 1), `solver/inner_conv/cone_margin.py` (data: `data/cone_margin.csv`). The equations: [A_all.md](A_all.md) 1.

## 0. The hypothesis

**(H)** n = D − 2 ≥ 2, e = 1/n, e₁ = 1/(n−1), ρ > 0, ω > 0, and real fields Y, Z, E, c on u ∈ [0, ρ], θ ∈ ℝ with Y, Z
odd and E, c even in θ-harmonics, all in 𝒜 of [A_all.md](A_all.md) 2, that solve the four equations of A_all.md 1 for
|u| ≤ ρ, with c(0, θ) = 1 and Y(0, ·) ≢ 0. Also **(H₂)**: Y, Z, E, c and all their θ-derivatives converge absolutely for
|u| ≤ ρ′ < ρ. (H₂) follows from the certificate: [A_all_spacetime_review.md](A_all_spacetime_review.md), Lemma H.

(H) is a hypothesis. At D = ∞ (e = 0) `nk_cert.py` closes it, and a second program closes it again
([A_all_second.md](A_all_second.md)). `nk_point.py` has the finite-n map (A_all.md 6), and `nk_box.py` takes all n above
a bound at once (A_all.md 7); both are reviewed ([A_all_finite_review.md](A_all_finite_review.md),
[A_all_box_review.md](A_all_box_review.md)). Every statement below is *conditional* on (H) and (H₂), except the
identities that say so.

## 1. From the fields to the metric and the scalar field

Take κ = 2n, that is G_ab = 2n(∂_aφ ∂_bφ − ½g_ab(∂φ)²) and □φ = 0, and t < 0:

```math
ds^2 = -c^2 b\,dt^2 + b\,dr^2 + r^2 d\Omega_n^2,\quad b = a^2 = 1 + e_1 uE,\quad u = \frac{e r^2}{t^2},\quad
\theta = -\omega\ln(-t).
```

So α = ca, ξ = √u, x = r/|t| = √n ξ, and t is the proper time at the center (c(0, θ) = 1). The solver's gauge c(1, θ) =
1 differs by a time change t → h(t) with h(λt) = λh(t); it keeps Δ. The rest:

| quantity | in the fields |
|---|---|
| p = r(Φ + Π), m = r(Φ − Π), Φ = ∂_rφ, Π = a∂_tφ/α | p − m = ξY, p + m = uZ/√n |
| Φ, Π | ξZ/(2n\|t\|), Y/(2√n\|t\|), so ∂_tφ = cΠ |
| φ | f₀(θ) + (4√n)⁻¹ ∫₀^u Z du, with ωf₀′ = Y(0, θ)/(2√n) |
| scalar curvature at r = 0 | R = κ(∂φ)² = −Y(0, θ)²/(2t²) |

f₀ is periodic because Y has odd harmonics only. Put Ω_ρ = {t < 0, 0 ≤ r < |t|√(nρ)}.

**Statement 1** (*proved*, *checked symbolically*, under (H)). Every component of the Einstein-scalar equations holds on
Ω_ρ: tt, rr, tr, the sphere components and □φ. The momentum constraint is implied. *Proof.* Write H, S, M for the
residuals of the Hamiltonian, slicing and momentum equations, E_ab = G_ab − κT_ab.

1. For generic α(t, r), a(t, r), φ(t, r) and n = 2, 3, 4 by brute-force curvature (`struct_common.py`): E^t_t =
   −(n/rb)H, E^r_r = (n/rb)S, E_tr = (n/r)M. G^θ_θ has the closed form of `thth_formula` (checked at n = 2, 3, 4). The
   two identities ∇_aE^a_t = −κ(□φ)φ_t and ∇_aE^a_r = −κ(□φ)φ_r hold, and for symbolic n from the closed forms.
2. The four equations of A_all.md 1 are the Hamiltonian, the slicing equation, φ_tr compatibility and the wave equation,
   for symbolic n, once the dictionary above is put in. The check solves them for ∂_ξY, ∂_ξZ, ∂_ξE, ∂_ξc and finds each
   residual zero. φ's formula above is exactly the Z equation, since ωZ_θ = 2∂_u(cY − uZ).
3. With H = S = 0 and □φ = 0, the t identity is ∂_r(α a⁻¹ r^{n−1} M) = 0. In the variables of the fields,
   ∂_ξ(c ξ^{n−1} M̂) = 0, where M̂ = (ωA_θ + xA_x)/A − c(p² − m²)/(2x). The check shows this from the four equations,
   for symbolic n. M̂ is analytic at ξ = 0 and n − 1 ≥ 1, so cξ^{n−1}M̂ = 0 there and M̂ ≡ 0. (At n = 1, D = 3, this
   fails: the constant need not vanish.)
4. With E^t_t = E^r_r = E_tr = 0 and □φ = 0, the r identity gives (n/r)E^θ_θ = 0. ∎

*End to end.* The four equations determine a formal series from any Y(0, θ) and any ω. Put it into the metric
(n = 2, 3, 4, 9; Y(0, θ) = 0.9 cos θ − 0.3 cos 3θ, ω = 1.37; 50 digits): tt, rr, φ_tr, wave, the momentum constraint and
G^θ_θ − κT^θ_θ vanish through ξ⁸. The momentum constraint is not among the four equations, so this is not circular.

## 2. The center

**Statement 2** (*proved*, under (H), (H₂)). The metric and φ are C^∞ in (t, X), X ∈ ℝ^{n+1}, and analytic in X, for
every D ≥ 4, odd or even. *Proof.* In Cartesian-like coordinates g = −c²b dt² + dX² + (b−1)(X·dX)²/r² (pull-back
checked at n = 2: `spacetime_check.py` 5). It is smooth if c²b and (b−1)/r² = e₁eE/t² are smooth in X. Both are analytic
in u = e|X|²/t², so they are analytic in |X|². No odd power of r occurs, in any D. φ is analytic in u by its formula.
There is no shift, so g_{ti} = 0. The sign: b ≥ 1 and c ≥ 1 (§3). ∎ Y is odd in ξ and Z even, and only y² and σ² enter
the metric, so the parity of D plays no part. The center is a regular point for all t < 0.

## 3. The past light cone

An ingoing radial null ray has dr/dt = −c. With x = r/|t| and τ = −ln(−t), dx/dτ = x − c(x, ωτ) (checked). The cone of
the singular point (t, r) = (0, 0) is the ray that reaches it, so x stays finite as τ → ∞. In general
**u_h = e c(u_h, θ)² is false**: the cone is the periodic solution x_h(θ) of

```math
\omega\,x_h' = x_h - c(x_h, \theta), \qquad u_h(\theta) = e\,x_h(\theta)^2,
```

and x_h = c only where x_h′ = 0. (In the solver's gauge c(1, θ) = 1 and the cone is the line x = 1 = c.)

**Lemma 3a** (*proved*, under (H)). E ≥ 0, hence a ≥ 1 and c ≥ 1 non-decreasing in u, α = ca ≥ 1. *Proof.* Fix θ. The
equation for E reads 2e₁uE_u = P(1 + e₁uE) − E(1 + 2e₁ + e₁uE) (checked), with P = ½(Y² + euZ²) ≥ 0, and E(0) = P(0)/(1
+ 2e₁) ≥ 0. If E < 0 on (u₀, u₁] and E(u₀) = 0, then near u₀ the right side is ≥ −E(1 + 2e₁ + e₁uE) > 0, so E′ > 0, and
E cannot go below 0. c = exp(½∫E) ≥ 1. ∎

**Proposition 3b** (*proved*, under (H)). Let m = sup{c(u, θ) : 0 ≤ u ≤ ρ} (at most ‖c‖). If **e m² < ρ**, in particular
if e‖c‖² < ρ, then there is a periodic ray x_h, and every periodic ray with u ≤ ρ satisfies 1 ≤ x ≤ m. So
e ≤ u_h(θ) ≤ e m² < ρ for all θ. If also c_x < 1 for 1 ≤ x ≤ m, where c_x = e x cE, then x_h is the only one, and the
only ray in this region that reaches the point (0, 0). Rays below it hit the center and rays above it leave the region.
*Proof.* Backward in θ no ray leaves [1, m], since x − c ≤ 0 at x = 1 and x − c ≥ 0 at x = m. So the backward period
map takes [1, m] into itself and has a fixed point. The rest is Lemma C of
[A_all_spacetime_review.md](A_all_spacetime_review.md). ∎

**Statement 3** (*proved*, under (H), (H₂) and e m² < ρ). The fields are analytic in u on |u| ≤ ρ′ and C^∞ in θ, so
the solution is C^∞ across the cone and analytic in r at fixed t, and it solves every equation there (Statement 1). No
condition is imposed at the cone: convergence of the series is the selection. The equations are singular only on
x = c, and the solution passes through it.

*Size of the condition* (*numerical evidence*, `cone_margin.py`, D = ∞ fields from `conv.py` at 21 harmonics, 46
powers). It is the fields at e = 0, but E at finite n differs by O(e).

| ρ | ‖Y‖ | ‖c‖ | c_max | n above which e‖c‖² < ρ | n above which e c_max² < ρ |
|---|---|---|---|---|---|
| 37/1024 | 11.56 | 1.444 | 1.188 | 57.7 | 39.1 |
| 41/1024 | 12.90 | 1.537 | 1.203 | 59.0 | 36.1 |
| 46/1024 | 15.10 | 1.685 | 1.221 | 63.2 | 33.2 |

The cone itself, from the cone ODE with these fields (`data/cone_curve.csv`, ρ = 37/1024): at n = 40, u_h lies in
[0.0289, 0.0300] against ρ = 0.0361, e c_max² = 0.0353, mean x_h = 1.085 and c_x ≤ 0.23 on the cone. At n = 250,
u_h ≈ 0.0041. The D = ∞ series has radius 0.069 (`data/conv_solutions.csv`). The method does not reach D = 4: the
nearest singularities lie at |u| = 0.09 to 0.10 ([CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md) 3) and u_h ≈ e c²
is above 0.5 for n = 2. The theorem below is for the D where (H) holds: every real D ≥ 175 ([A_all.md](A_all.md) 7),
where e m² ≤ 0.011661 < ρ is certified ([A_finite_D.md](A_finite_D.md) 6). Below D = 200 no certificate exists, and
the table's n gives D ≳ 39 for e c_max² < ρ and D ≳ 62 for e‖c‖² < ρ.

## 4. Beyond u = ρ

Put x_ρ = √(ρ/e). For x ≥ x_ρ − η the system is, in x with θ ∈ S¹,

```math
p_x = -\frac{\omega\,p_\theta}{x - c} + \frac{(G - c)p + \tfrac n2 c(p+m)}{x(x-c)},\quad
m_x = -\frac{\omega\,m_\theta}{x + c} + \dots,\quad x\,c_x = (n-1)c(b-1),\quad x\,b_x = b[p^2 + m^2 - (n-1)(b-1)],
```

with G = (n−1)c(b−1). It has two transport equations with real speeds ω/(x ∓ c) and two ODEs in x. It is symmetric
hyperbolic in x as long as x − c > 0, and e c_max² < ρ gives x_ρ − c ≥ x_ρ − c_max > 0 at the start.

- *Proved with a page* (*proved*, with the local theory *cited*: Kato's theorem for symmetric hyperbolic systems, in
  H^s(S¹), s ≥ 3). From the data at x₀ < x_ρ with x₀ > c_max, which is smooth by (H₂), there is a unique smooth solution
  on [x₀, x₁), x₁ > x₀, equal to the series inside where they overlap (uniqueness for the same system on x > c). It
  continues while ‖p, m‖_{C¹}, b and (x − c)⁻¹ stay bounded. By comparison b ≥ 1 persists, since x b_x = b(p² + m²) ≥ 0
  at b = 1. So c_x ≥ 0 and c ≥ 1 persist, and a ≥ 1.
- *Needs a new computation.* (i) A bound on p, m for all x. Along its ray p grows with the rate c[(n−1)(b−1) + n/2 −
  1]/(x(x−c)), so no page-long bound. (ii) That x − c stays positive: c_x = (n−1)c(b−1)/x can exceed 1 if b − 1 is
  large. (iii) The limit x → ∞ (t → 0 at fixed r > 0) and the asymptotics there. A validated integration from x_ρ to a
  large x and a tail estimate would do it. [BEYOND_LIGHT_CONE.md](../notes/BEYOND_LIGHT_CONE.md) is a feasibility study
  of the numerics.
- *At D = 4.* The abstract of Reiterer and Trubowitz (CMP 368, 143 (2019)) says their solution is real analytic on an
  open neighborhood of the past light cone. I read the abstract and the repository's notes on their text
  ([LIT_REVIEW.md](../notes/LIT_REVIEW.md) R1, whose exterior estimates were skimmed). I do not know how far past the
  cone they continue.

## 5. The theorem, and what it is not

**Theorem** (*conditional* on (H), (H₂), e c_max² < ρ; at D = ∞ there is no e, so nothing is claimed there). For this
D = n + 2 there is a spherically symmetric solution (g, φ) of G_ab = 2n(∂_aφ ∂_bφ − ½g_ab(∂φ)²), □φ = 0 on Ω_ρ, which is

1. discretely self-similar: g(λt, λr) = λ²g(t, r) and φ(λt, λr) = φ(t, r) for λ = e^{−Δ}, Δ = 2π/ω;
2. regular at the center for every t < 0, smooth in Cartesian coordinates (Statement 2);
3. smooth across its past light cone r = x_h(θ)|t|, which lies in Ω_ρ (Statement 3), with a ≥ 1 and α ≥ 1;
4. singular at (0, 0): R(t, 0) = −Y(0, θ)²/(2t²) is unbounded as t → 0⁻;
5. the only one in the ball of the finite-n analog of Lemma 2 of A_all.md, with Δ ∈ 2π/[ω̄ − r, ω̄ + r] (ω̄ the center,
   r the radius).

At D = ∞ the same ball gives Δ = 1.6438937451 ± 3.7×10⁻¹¹ (A_all.md 5; a second program closes on it too, A_all.md
table). The ± is the radius of the ball in which the zero is unique, a rigorous enclosure only if the certificate is.

**Missing before it is "the critical solution":**
1. Exactly one growing mode: a statement about the linearization on the whole solution, not just Ω_ρ
   ([MODE_COUNT.md](../notes/MODE_COUNT.md)). Not touched here.
2. The solution beyond Ω_ρ (§4), up to x = ∞, and the right asymptotics. Without it, "the spacetime" is a wedge.
3. That this solution is the one the numerical family Δ(D) follows: a continuation in n from the certified point to the
   computed values, by the implicit function theorem on the same map. Not done.
4. Uniqueness only inside the ball. The equations have other echoing solutions (second, third, ...), at other Δ and with
   larger |Y|. They are excluded by distance, not by a theorem.
5. That collapse of generic initial data near the threshold approaches it (Choptuik's scaling). A theorem about the
   dynamics, not about the solution.

## 6. Against Theorem B(1), C and Corollary C

The older route is [C_selection.md](C_selection.md) and the README table "What is proved, and how".

| | older route | this route |
|---|---|---|
| equations | the M-harmonic model: θ truncated to \|μ\| ≤ M for the large-D system | the exact Einstein-scalar system, every harmonic and power |
| selection | the inner Stokes multipliers vanish (Conjecture 1); light-cone analyticity of the outer solution | the series converges to \|u\| = ρ; no multiplier |
| assumes | Braaksma's theorem (B4); matching lemmas B5, B6, B8 | the review of `nk_cert.py`; (H₂) |
| range | Theorem B(1): n ≥ e^{62.5}, M = 1; Theorem A(M): M = 1, 3, 5, 7, D = ∞ | the D where (H) is certified and e c_max² < ρ holds: every real D ≥ 175 and D = ∞ (section 3) |
| result | exactly one parameter in the box, \|p_n − p*\| ≤ e^{41.12}/n | existence, and uniqueness inside one ball |

*Disappear:* Braaksma's theorem, the truncation in harmonics (Theorem A(M) has M ≤ 7, and in `conv.py` the period moves
by 4×10⁻⁵ from M = 7 to 21 harmonics: 1.6438517 against 1.6438937451,
[CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md) 2), the threshold e^{62.5}, the matching at the light cone, and
the exponential weights e^{π|ν|ω/2} of the multipliers.

*Not covered:* (a) the whole range n → ∞: Theorem B(1) and its bound e^{41.12}/n are a statement for every large n,
while this route gives one n, or a range by continuation that is not done. (b) Corollary C, Δ∞ as the limit of Δ(D): a
statement about D = ∞ plus the continuation of 3 above. (c) Conjecture 1, Propositions 1–5 and γ∞ = 1/2: nothing here
settles or uses them, except that the series' convergence is a proposed form of the same selection. (d) The excited
solutions of Theorem A(M = 3): not run. (e) Theorem B(1)'s statement is about a model and does not give a spacetime.

## 7. Everything assumed

1. (H), (H₂) and the hypothesis e c_max² < ρ; at D = ∞ the certificate of `nk_cert.py`, which a
   second program closes again ([A_all_second.md](A_all_second.md)).
2. κ = 2n, a scalar field of one component, no potential; D = n + 2 ≥ 4 (n ≥ 2 in the momentum step).
3. Y(0, ·) ≢ 0, for the singularity. The center of the ball has Y₀,±₁ ≠ 0. A solution with Y(0, ·) ≡ 0 is flat
   space only if the series is unique, which is not shown here.
4. The cone's uniqueness needs e x_ρ ‖cE‖ < 1; at D = ∞ the norms alone do not give it (‖E‖ ≤ ‖Y‖²/2 is crude).
   Existence and the bound u_h < ρ do not need it.
5. Local existence beyond ρ is cited (Kato), not proved. R–T's extent beyond the cone is not read. The finite-n numbers
   of §3 are the D = ∞ fields; with the finite-n solutions at D = 1000 to 45 max c_x on 1 ≤ x ≤ m is 0.016 to 0.25 (the
   review, section 2).
6. Statement 1 is checked at n = 2, 3, 4 by brute-force curvature and for symbolic n through the closed forms of G^t_t,
   G^r_r, G_tr, G^θ_θ (the last confirmed by the r identity); the series check uses mpmath at 50 digits.
