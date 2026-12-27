# Review of A_all_modes_shifts: the blow-up time and the echo phase (#361, S2)

Reviewed: [A_all_modes_shifts.md](A_all_modes_shifts.md) (commit bdd1fa8cd), with the results it quotes: section 1 of
[A_all.md](A_all.md), sections 1, 2, 4, 5 and 7 of [A_all_modes_energy.md](A_all_modes_energy.md) and its review,
[A_all_modes_multiplicity.md](A_all_modes_multiplicity.md) with its review, section 1 of
[A_all_modes_box.md](A_all_modes_box.md) and Lemma H′ of [A_all_spacetime_review.md](A_all_spacetime_review.md). Program
of this review: `solver/inner_conv/review_shifts.py` (mpmath, Fractions and numpy; shares no code with
`shift_action.py`). Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-27. The reviewer derived
items 1 to 3 below from A_all.md 1 alone before reading the note. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

**No error was found in the group, the weights, the two derivatives, the norm identity, the continuity and the
non-differentiability on F_k, or in the matrix diag(ω, −1).** Each was rederived independently and agrees with the note.
One statement is wrong as written and has no consequence (finding 1). Two gaps matter for what the note is used for:
the functionals ℓ_i and the monodromy are defined on F_k(X) while the family 𝒟 lands in F_k(X₀) (finding 2), and the
degree step of section 5 solves an equation that is not the one corrected data need (finding 3). Three are one-line
repairs (4, 5, 6) and two are wording (7, 8). Nothing here touches L6.

| # | rank | where | finding and repair |
|---|---|---|---|
| 1 | wrong (sign; nothing depends on it) | §5 "For existence by degree" | "its degree is sign det 𝔐 = −1". 𝔐 has its columns in the order (s, b) and its rows in the order (ℓ₀, ℓ₁). G₀ is written as a function of (b, s), whose Jacobian is [[0, ω], [−1, 0]] with determinant +ω, so the degree is +1 in the order (b, s) and −1 only in the order (s, b). Repair: "its degree is ±1 (the sign of det 𝔐 = −ω in the order (s, b)); only that it is not 0 is used". |
| 2 | gap | §2 "Choice", §4 Claim, §5 table | M, P, ℓ_i and Theorem E are for F_k(X), X = 1.6. The family 𝒟 maps into F_k(X₀), X₀ = (1 − β₀)X, and the note says Theorem E is "not re-proved" there. ℓ_i ∈ F_k(X)* is not defined on F_k(X₀): an element of F_k(X₀) does not determine one of F_k(X). So the 2 × 2 matrix of §4 is the matrix of functionals on a space that 𝒟 does not reach. Repair, either (a) state Theorem E at X₀: its proof uses X only through the flux sign (X₀ ≥ sup c on [0, X₀], and sup c = 1.008 there), through sups over [0, X] that fall with X, through the compact inclusion and through O1, none of which needs X = 1.6, and the three modes are the same because an eigenvector of M_{X₀} outside the disc r_ess is analytic by Lemma B, so it lies in E and is an eigenvector of M_X; then ℓ_i are those of P_{X₀}; or (b) keep ℓ_i of F_k(X) and put them on F_k(X₀) through ℓ̃_i = ℓ_i U(τ₀ + σ₀, τ₀) with σ₀ so that the determinacy boundary of [0, X₀] reaches X (σ₀ ≈ 0.1 at speed ≥ 0.54, the note's own number). (b) needs an energy estimate for the flow from F_k(X₀) to F_k(X) on the cone, which is not in the energy note. |
| 3 | gap (plan) | §5 "For existence by degree" | G_w(b, s) = (ℓ₀, ℓ₁)(𝒟(b, s, w)) = a is solved for (b, s) with w fixed. That says the *data* d = 𝒟(b, s, w) have the components a on the two modes. Corrected data need the other problem: d fixed in frame 0 at τ₀, and (b, s) such that w = Λ_p⁻¹d − y₁(τ₀ + s + ln p) has no component on the modes at its own time τ* = τ₀ + s + ln p, whose projection is that of M_{τ*}, not of M_{τ₀}. Its domain also differs: w = Λ_{1/p}d needs d on [0, x/p], so for b > 0 (p < 1) w lives on [0, pX₀] only, and ℓ must be taken on that space. Joint continuity of (p, d) ↦ Λ_{1/p}d is all that degree needs, so the plan survives, but the text should state which of the two problems it solves. Repair: replace "G_w(b, s) = a has a solution for every such w" by "for every such w there are (b, s) with (ℓ₀, ℓ₁)(𝒟(b, s, w)) = a; this is a statement about the data family. For a given datum the unknowns are (b, s) in w(b, s) = Λ_{1/p}d − y₁(τ*), with ℓ the functionals of M_{τ*} on F_k(pX₀); not carried out". |
| 4 | gap | §3 (b) | "C¹ from F_(k+1) to F_k" needs ∂_w𝒟 = Λ_p to be continuous in the operator norm of L(F_(k+1), F_k), not strongly. It is: for p, p′ in a compact set, Λ_p − Λ_p′ = ∫_{p′}^p r⁻¹Λ_r(1 + x∂_x)dr, and (1 + x∂_x): F_(k+1) → F_k is bounded by (X + n + k) (the note's bound). Add this sentence. The partials ∂_b𝒟, ∂_s𝒟 are continuous in F_k by (a). |
| 5 | gap | §3 (a), (d) | (d) takes "y ∈ F_k with P_ky discontinuous at x₀" without showing it exists, and uses that Λ_p is a C₀ semigroup on F_k(X) for p ≤ 1 (§3 (a) gives it: the bound p^(−(n−1)/2) and strong continuity at X′ = X, since Λ_p y on [0, X] uses y on [0, pX]). Repair: "e.g. Π = (x − x₀)₊^k φ, Ψ = 0, φ smooth with φ = 1 near x₀ and 0 on [0, x₀/2]: P_iΠ is bounded for i ≤ k, so y ∈ F_k, and P_kΠ jumps by k! at x₀". `review_shifts.py` computes the F_k difference quotient of this y for k = 1, 2: it grows as \|p − 1\|^(−1/2) (fitted slope −0.500 at both k), and for m = k + 1 stays bounded (slope 0.000). |
| 6 | wording, with a consequence | §2 end ("only for s large enough") and §3 (d) | For p > 1 the old solution is needed on [0, pX] at τ₀ + s + ln p. The slowest outgoing characteristic moves at x − c < x, while pX moves at speed X per unit of ln p. So at s = 0 the margin pX − X_det(ln p) is c(p − 1) > 0 for every p > 1 and every c > 0, not only for small s, and the least s is positive. (Model c = 1.0084, constant: least s 0.0167 at p = 1.01 and 0.0485 at p = 1.03; `review_shifts.py` check 5.) For p < 1 with s + ln p < 0 the flow is backward and is not defined. So the solution-level S_{b,s} on data at τ₀ is defined on no neighborhood of (b, s) = (0, 0): it needs s ≥ s_min(b) with s_min(b) > 0 for b < 0. This is the reason for 𝒟 and X₀, and the note should say it in these words. |
| 7 | wording | §3 (d), parenthesis | "the bounded nonlocal terms being bounded on every level (energy 4)". Energy 4 says H is bounded on every level and I is not bounded on level 0; the terms with I need Lemma P, so 𝔏 is bounded F_(k+1) → F_k for k ≥ k₁ only. Repair: "bounded on F_k for k ≥ k₁ (energy 4, Lemma P)". |
| 8 | wording | §3, §4 | y₁(τ) = (Y₁, Z₁) is the profile of solution 1, but Y₁, Z₁ are (1 + e₁uE)Y and its analogue in box.md 1 and multiplicity 1. Use y_sol or ȳ. "S1" in §4 and §5 is the step S1 of notes/THRESHOLD_THEOREM.md 2: say "the multiplicity note" there. |

## What was rederived (item 1), before reading the note

From A_all.md 1 alone (equations (2u∂_u + 1 + ∂_τ)Y = (1 + e(2u∂_u + 1))(cZ), u(2u∂_u + 2 + ∂_τ)Z = 2u∂_u(cY), the E
equation and c_u = ½Ec):

- **The group.** A solution that blows up at t = b is, in the variables of blow-up 0, f(u, τ) ↦ p^w f(p²u, τ + ln p)
  with p = 1/(1 + b e^τ): e^(−τ_b) = e^(−τ) + b, ξ_b = ξp. Time translation and the scaling of the equations (τ ↦ τ + s)
  generate the rest. Same formula as the note, same sign of ln p.
- **The covariance.** With q = ln p, q′ = p − 1, one has (2u∂_u + a + ∂_τ)[p^w f(p²u, τ + q)] = p^w[p(2u′∂_u′ + ∂_τ′)f +
  (a + w(p − 1))f], covariant exactly for a = w, with the factor p^(w+1). The weights follow: Y = 1 (equation 1 has a =
  1 and the right side (1 + e(2u∂_u + 1))G has no ∂_τ), Z = 2 (a = 2; the factor u costs p⁻², and the output weight 3 −
  2 = 1 matches 2u∂_u(cY)), E = 2 (P = ½(Y² + e uZ²) has weight 2 both ways), c = 0 (c_u = ½Ec has weight 2 both sides,
  and c(0) = 1 is kept). Ψ = e x Z has weight 1, like Π. `review_shifts.py` check 1 tests the covariance of the operator
  to 8×10⁻³¹ (30 digits) for a test function that solves nothing; `--mutate=weight` and `lnp` exit 1.
- **The derivatives.** ∂_sSf = f_τ = ω∂_θf; ∂_bSf = −e^τ(2u∂_u + w + ∂_τ)f. At solution 1 the first is ω times the mode
  λ = 0 (v₀ = ∂_θy), the second is −e^τ times a periodic function: −1 times the mode λ = 1, and with equations 1 and 2
  its (Y, Z) part is −e^τ((1 + e(2u∂_u + 1))G, 2u∂_u W). Check 2: central differences against the formulas, 1.4×10⁻¹⁹;
  `--mutate=bsign` exits 1.
- **The dilation on F_k.** d and d* are homogeneous of degree 1 under x ↦ px (the n/x term is), so P_i(Λ_py) =
  p^(1+i)(P_iy)(px) for Λ_p(Π, Ψ)(x) = p(Π, Ψ)(px), and ‖P_iΛ_py‖²_[0,X′] = p^(2i+1−n)‖P_iy‖²_[0,pX′]. Check 3 is exact
  in Fractions for n = 5, 6, 7, i ≤ 4, both types, p = 3/4, 5/4, 9/10 (relative difference 0); `--mutate=exp` (2i − n)
  exits 1. The exponent is the energy rate of the transport term, (n + 1) − 2(k + 1) at level k, with p = e^(−δ).
  Consequences: Λ_p uses only [0, pX] of the data for p < 1, and has norm at most p^(−(n−1)/2) there; there is no τ in
  the identity.
- **Regularity.** Λ_p is a semigroup for p ≤ 1 (Λ_pΛ_q = Λ_pq), strongly continuous on F_k(X) with the polynomials of O1
  dense (any real n ≥ 3 and every k, in the pair space with Ψ = x·(polynomial in x²)), and its orbit is differentiable
  at p = 1 exactly on {y: x∂_xy ∈ F_k}, which needs level k + 1. The jump example confirms that this domain is not F_k
  (finding 5).

## Item 2: what each proved statement needs

| statement of the note | needs | where it is proved | covers the use? |
|---|---|---|---|
| S maps solutions to solutions (§1) | the equations of A_all 1 only | by hand; rederived above | yes, every D, every τ, p > 0 |
| ∂_s, ∂_b are the modes λ = 0, 1 (§1) | v₀, v₁ ∈ 𝒜₁(ρ)² | box.md 1; multiplicity 5 | yes; D ≥ 10026/13 for what follows |
| ‖P_iΛ_py‖ identity, Λ_p bounds (§3) | d, d* homogeneous; k > (n − 1)/2 | by hand; exact check | yes: k ≥ k₁ > (n + 3)/2 (energy 6) |
| continuity of 𝒟 (§3 (a)) | polynomials dense in F_k(X) for the k used | energy review O1: n ≥ 3, real, every k | yes; the case p > 1 is handled by X₀, finding 6 |
| C¹ from F_(k+1) (§3 (b)) | (1 + x∂_x): F_(k+1) → F_k; operator-norm continuity of Λ_p | energy 2 for P_i(x∂_xy); finding 4 | yes after finding 4 |
| analytic orbit into F_k (§3 (c)) | y₁ analytic in (u, τ) beyond ρ and in a strip; E(r) → F_k(X₀) bounded for r > eX² | A_all_spacetime_review 3 Lemma H′; multiplicity review finding 3 | yes: p²r < ρ since eX² ≤ 3.33×10⁻³ and p ≤ 1.031 |
| not differentiable on F_k (§3 (d)) | a y ∈ F_k with P_ky jumping; the semigroup | finding 5; check 4 | yes after finding 5 |
| m₀, m₁ eigenvectors of M for 1 and e^T, nonzero (§4 (i), (ii)) | δ_v(τ + T) = −e^(λT)δ_v(τ); the profile is antiperiodic, so the linearization is T-periodic and M_{τ₀} and M_0 are related by AB and BA; Θ injective | multiplicity 3 (Prop 3), 5; here (i) | yes at X; not at X₀ (finding 2) |
| each of the three simple, rank P = 3 (§4) | the count and the identification | multiplicity Theorem 3, Corollary | yes for D ≥ 10026/13, F_k(X) with X = 1.6, k ≥ k₁; the multiplicity note proves it for X, base time 0 |
| ℓ_i continuous on F_k(X₀) (§4 Claim) | P of M on F_k(X₀) | not proved | **no**: finding 2 |
| M at τ₀ on F_k(X₀) is covered by Theorem E | Theorem E at X₀ | energy 7 is stated at X = 1.6 | **no**: finding 2 |
| the sign of the degree (§5) | orientation | — | finding 1 |

Direction of time: the family 𝒟 uses y₁ at τ* < τ₀ or > τ₀, which is fine since y₁ is a given analytic profile on all of
ℝ. The linearized flow is used only forward (U(σ, τ₀), σ ≥ 0): the outgoing characteristics x ± c make backward
evolution lose the outer region, and the note says so (§2, "backward when s + ln p < 0, which does not exist on F_k").
The statement is right, and finding 6 states the domain in numbers.

## The test (item 3)

From `solver/inner_conv`, 4 s, exit 0 (`ulimit -v 3000000`, `nice -n 10`):

    review_shifts.py

Checks, each able to fail: 1 covariance, 2 first derivatives, 3 exact norm identity, 4 growth of the F_k difference
quotient when P_k jumps (k = 1, 2), 5 determinacy margin for p > 1. Exit 1, each: `--mutate=weight` (check 1), `lnp`
(1), `bsign` (2), `exp` (3), `smooth` (4: the "jump" function is C^k, so the slope must be 0 and the test fails),
`speed` (5). The check shares with the note only the statement it tests. Float64 for check 4 and 5, Fractions and
30-digit mpmath for the others; no np.longdouble.

## What this review did not do

It did not run `shift_action.py` or reproduce its residuals (3.5×10⁻⁸ and others); they test the equations on the state,
and the covariance here is a test of the algebra. It did not re-prove Theorem E at X₀ (finding 2), and it did not read
Glogić, Hilditch and Wallauch or Merle, Raphaël, Rodnianski and Szeftel, so §5's account of them is not checked. The
statement of the multiplicity note that a root space of M_E is one-dimensional rests on the certified count of box.md;
it was read, not rerun.
