# Review of A_all_modes_multiplicity: each counted mode is simple (#361, S1)

Reviewed: [A_all_modes_multiplicity.md](A_all_modes_multiplicity.md) (commit 0bf872f92), with the inputs it quotes:
sections 1 and 2 of [A_all_modes_smooth.md](A_all_modes_smooth.md), section 1 and Theorem 2 of
[A_all_modes_disc.md](A_all_modes_disc.md), sections 5 and 7 of [A_all_modes_energy.md](A_all_modes_energy.md), sections
1 and 2 of [A_all_modes_box.md](A_all_modes_box.md). Program of this review: `solver/inner_conv/review_multiplicity.py`
(numpy and scipy, shares no code with `mode_multiplicity.py`). Written by Claude (Anthropic) under Nathan Moinvaziri's
direction, 2026-12-27. The reviewer had not seen the note before step 1 below. Status words as in
[AGENTS.md](../AGENTS.md).

## Verdict

**No error was found that changes the Theorem, the three simplicity statements or the Corollary.** The statements follow
from the inputs the note names, with the repairs below. One justification is wrong as written and has no consequence
(finding 1). Three gaps are one-line repairs (2, 3, 4). The note's own check (section 7) tests the identity of section 1
and the counts. Nothing runs Θ, v_z, Lemma 4.1 or Lemma 4.2 on the real operator, and the review's toy test covers only
their logic in finite dimensions (finding 6).

| # | rank | where | finding and repair |
|---|---|---|---|
| 1 | wrong (justification; nothing depends on it) | §3, "The map Θ", line 145 | "Σ(j + \|μ\|)\|h_{i,jμ}\|ρ^j < ∞, so u∂_u h_i ∈ 𝒜(ρ)". The right side of (D₁ + λ₀)h_i = a[GId + ck]_i − h_{i−1} carries a = 1 + e(2j + 1), which is not bounded on 𝒜(ρ). For large j, h_{i,jμ} ≈ e f_{jμ} with f = GId + ck ∈ 𝒜(ρ) only, so Σ j\|f_j\|ρ^j can diverge. Repair: claim it for every r′ < ρ, since (j + 1)(r′/ρ)^j is bounded. That is all that is used: the equations are needed on \|u\| ≤ r < ρ, and Lemma 4.2 gives the summability again. |
| 2 | gap | §2 Prop 2 (b), (c); §6 (2) | A root function φ of order m lives in the space of the count (𝒜(s), one s ∈ [r, ρ]). The v_i of (b) are in 𝒜(s)², not in 𝒫 = 𝒜(ρ)². Section 6 (2) closes this in one clause ("by Lemma 4.1 and Proposition 2"). Repair, one line in (b): Ξ(λ₀)h_i = −Σ_{l ≥ 1}(1/l!)Ξ^{(l)}(λ₀)h_{i−l}, and Ξ^{(l)}(λ₀) is bounded on 𝒜(ρ), so if h₁, …, h_{i−1} ∈ 𝒜(ρ) then Lemma 4.1 (with f the right side) gives h_i ∈ 𝒜(ρ), and k_i = the Taylor coefficient of −P₂₂⁻¹P₂₁φ. |
| 3 | gap | §5, "The space F" | Lemma B needs j: E → F_k, the restriction to [−X, X] with X = 1.6, to be defined, so R = √(r/e) > X, that is r > eX². The note takes any r ∈ (e m², ρ), and e m² < eX² (m = 1.5376 < X). Repair: for F take r ∈ (eX², ρ]; e X² ≤ 3.33×10⁻³ (energy 3) < ρ = 41/1024, and Theorem 2's conditions hold on all of (e m², ρ]. Part 2 of the Theorem is then for this E(r) and is the same for every such r. |
| 4 | gap (input not listed) | §6 "Rests on" (2) | Theorem 2 of disc.md has the hypothesis "fields in 𝒜(ρ₁), ρ₁ > ρ" (its Lemma 4 uses it at s = ρ). It is Lemma H′ of A_all_spacetime_review.md 3, whose hypotheses are "part of the run". Section 6 lists q(s) < 1 and e‖c‖_s² < s only. Also Theorem 2 is stated for Re λ > −0.1 and used on Re λ = −0.1; the proof is for Re λ ≥ σ = −0.1 (disc 1.1, Lemma 3 and Lemma 4 use only that), and section 5 of the note says so. Add both to the list. |
| 5 | wording | §4 "Application to v_z"; §1 | (a) "take r′ ∈ (e m², ρ)" must read e m² < r′ < r″ < r < ρ, with r the radius of E: Lemma 4.2 gives only r′ < r″ < r. (b) 𝒜₁ (odd harmonics) is used in 𝒫 and defined only in A_all.md 2; say it. (c) M_E = −U(T, 0) is based at τ = 0 (θ = 0): Θv = v(·, 0). Say it in the Theorem, since the Corollary's P_F depends on the base point. |
| 6 | gap in the checks (no text changes) | §7 | The check covers Prop 1 (identity, linearization) and the counts. Nothing tests Θ, v_z, Lemma 4.1, 4.2 or Lemma B on the real operator, so those rest on the proof alone. The toy test below shows the proofs' formulas in finite dimension (signs, S₀, the Fourier sum), not the infinite-dimensional steps. |
| 7 | scope | Corollary | C(D, k) is not computed, and k ≥ k1(D) (461 at D = 10026/13, 1060 at D = 2002, energy 6) is large. The Corollary is therefore a statement about every fixed D, not uniform in D. Say it, if the thresholds need a D-uniform bound. |

## 1. Step 1: my own derivation, from the equations of section 1 only

Perturbation e^{λτ}(h, k)(u, ωτ), so ∂_τ → λ + iμω on the coefficient (j, μ). From the E equation,
(1 + e₁(2j + 2))d = δP + e₁u[d(P − E) + E(δP − d)] with δP = Yh + euZk, so

    d = H[(1 + e₁uE)(Yh + euZk) + e₁u(P − 2E)d] = (1 − HR₁)⁻¹H(Y₁h + Z₁k),
    Y₁ = (1 + e₁uE)Y, Z₁ = eu(1 + e₁uE)Z, R₁ = e₁u(P − 2E), H = 1/(1 + e₁(2j + 2)).

With c = exp(½∫₀^u E), δc = c·Id. The first equation gives (2j + 1 + λ + iμω)h_j = a_j[G Id + ck]_j, a_j = 1 + e(2j +
1). The second, at the coefficient of u^{j+1}, gives (2j + 2 + λ + iμω)k_j = 2(j + 1)[W Id + ch]_{j+1}. So (h, k) is a
mode iff L_e(h, k) = λ(h, k) with L_e as in the note's section 1: **my formulas agree with the note's** (D₁, D₂, a, H,
Y₁, Z₁, R₁, Q, and the position of λ). Elimination: d depends on k through Z₁, k on d through W Id, the loop raises the
power of u by at least 1 (Z₁ and I raise by 1, Q lowers by 1, (1 − HR₁)⁻¹ does not lower), so the second block P₂₂ = λ +
D₂ − QWId_k is invertible coefficientwise, and Σ = P₁₁ − P₁₂P₂₂⁻¹P₂₁ = (λ + D₁)(1 − K) with K of box.md 1, since A =
a/(λ + D₁) and the pair (d, z) of box.md 1 is the solution of the second row. The factorization into triangular blocks
and diag(Σ, P₂₂) is the note's.

## 2. Step 2: what each lemma needs and where it is proved

| lemma of the note | needs | where proved | covers |
|---|---|---|---|
| Prop 1 (a) | q(s) < 1, ‖H‖ ≤ 1, ‖B_λ‖_s ≤ β/s, β = 20/19, Re λ ≥ −0.1 | disc 1.1, 4.2 | every s ∈ (e m², ρ] (q rises with s; certified q(ρ) ≤ 0.9 × 20/19 = 0.947, q_ball 6); any Im λ, since \|2j + 2 + λ + iμω\| ≥ 2j + 2 + Re λ. Rederived: ‖B_λWId_k‖ ≤ ½β‖Z₁‖‖W‖/(1 − ‖R₁‖) < 1 is q < 1. |
| Prop 1 (b), Prop 2 | Ξ = 1 − K analytic, Fredholm, invertible at large Re λ on Re λ > −0.1 | box 2 (analytic Fredholm, quoted) | the strip −ω < Im λ ≤ ω is all of the cylinder; λ and λ + 2iω are isomorphic (multiplication by e^{2iθ} commutes with every multiplier in L_e). |
| Lemma 4.1 | ‖K_tt‖_s < 1 for s = r and ρ, same J, M | disc Lemmas 3, 4 (rederived below) | needs e‖c‖_s² < s, q(s) < 1 at s = r, ρ; both hold on (e m², ρ]. The head is finite, so K_th h_h ∈ 𝒜(ρ). At Re λ = −0.1 by finding 4. |
| Lemma 4.2 | V antiperiodic in τ, Lipschitz in θ uniformly on \|u\| ≤ r″ | Cauchy and Parseval (rederived) | Σ_{μ odd} μ⁻² = π²/4, so the constant π/2 is right. Radii: r′ < r″ < r (finding 5). |
| Prop 3 (a), (b) | Volterra equation unique in C([0, T]; E); N^l v bounded on \|u\| ≤ r | smooth 2, Theorem A (3) | r ∈ (e m², ρ]. δ_v is a classical solution on \|u\| < ρ (finding 1 for the boundary). |
| Prop 3 (c) | M_E compact; w_z′ = 𝔏w_z − T⁻¹w_{S₀z} in the open disc; v_z ∈ 𝒫 | smooth 2, Lemma 4.1, 4.2 | z ∈ V ⊂ E, so w_z is a finite sum of U(τ, 0)S₀^l z, each classical on the open disc; the Lipschitz bound uses Cauchy on \|x\| ≤ R″ < R and the bounded zero-order terms. |
| Corollary | r_ess(M_F) < e^{−0.1T}; Lemma B; Gelfand | energy 5, 7; smooth 2 | E → F_k needs R > X (finding 3). Lemma B's circle \|μ\| = e^{−0.1T} lies in Ω since both essential spectra are in the disc of radius r_ess(M_F). |

Rederived without the note: Lemma 3's constant κ_J (the factor of A: (1 + e(2p + 1))/(2p + 1 + σ) ≤ e + (1 − eσ)/(2p + 1
+ σ), d₀, β_g, the 1/(j + 1) from I on a power ≥ j); the algebra of β_k < −0.1 ⇔ k(1 − m_x) > (n − 1)/2 + C0 + 0.1; the
proof of Lemma B (P_F j = jP_E, density, finite-dimensional range closed); the filtration count in Prop 2 (c), Σ_s dim
V_s = Σ block sizes and #{κ_j ≥ s} = dim V_s; the sign M_E = −U(T, 0) and the bijection of the strip with μ₀ = e^{λ₀T}
(even harmonics at λ are odd ones at λ + iω, whose μ₀ is −e^{λT}); (M_E − μ₀) = μ₀TNφ(TN) with φ(x) = Σx^k/(k + 1)!
invertible; the derivative w′ − 𝔏w = e^{λ₀τ}(λ₀ − L_e)v, giving (L_e − λ₀)v_z = T⁻¹v_{S₀z}; that v_z(T) = −v_z(0), so
the extension is continuous. **Not rederived:** Theorem A step (4) (compactness), Theorem E (the energy estimate), the
Gohberg–Sigal theory, the certified numbers, the transport equation of smooth 1.

## 3. Step 3: attempts to break Prop 3 (c) and Lemma 4.1

*A second vector of a chain (Prop 3 (c)).* The worry: for z in V but not an eigenvector, w_z(τ) = U(τ, 0)e^{−S₀τ/T}z may
not be Lipschitz in τ, since U(τ, 0) does not smooth in τ for general data in E. It is, because the estimate is in the
open disc on the u-variable: the equation gives ∂_τw in terms of w_x and the bounded terms, w_x is bounded on |x| ≤ R″ <
R by Cauchy, and −T⁻¹w_{S₀z} is one more bounded term (S₀z ∈ V). The extra term is why S₀ appears; with the wrong sign
of S₀ the extension is not continuous (the toy test fails at once, `--mutate=sign`). The step after the Lipschitz bound
for a later vector is Lemma 4.1 with f the right side built from v_{S′z} ∈ 𝒫 (induction on the nilpotency index), as the
note says; I found no hole. For Jordan blocks of size 3 the logarithm of the unipotent part has the term −N²/2
(`--mutate=logterm` drops it and fails).

*Lemma 4.1.* The tail equation t = K_tt t + K_th h_h + P_tf has a solution in 𝒜(ρ) and is unique in 𝒜(r) because
‖K_tt‖_r < 1. The same J and M must serve both s = r and s = ρ: Lemma 3 gives κ_J(s) → e‖c‖_s²/s < 1 for both and Lemma
4 a high M for each, so the maximum of the two works. No gap. (Lemma 4 has no value for M; irrelevant for the proof.)

## 4. The toy test (`review_multiplicity.py`, 7 s, exit 0)

x′ = A(t)x of dimension 3, A = Q′Q⁻¹ + QBQ⁻¹, Q(t) = e^{iωt}(1 + ε S(t)) antiperiodic in T = π/ω, ω = 1.3, ε = 0.1, S
with the harmonics 0, ±2ω (random, seed 7), a random unitary mixing of the components, B with a Jordan block at λ₀ =
0.35 + 0.4i (inside the strip). Three variants: `jordan2` (block of size 2 and a simple λ₁), `diag` (two independent
vectors at λ₀), `jordan3` (one block of size 3). The flow U(t, 0) is from DOP853 (rtol 10⁻¹³), not from Q: it agrees
with Q e^{BT}Q(0)⁻¹ to 2×10⁻¹³ (`flow` line of the log). L is the Hill matrix of odd harmonics |μ| ≤ 61. M = −U(T, 0).
Checks, each with its bound (log `review_multiplicity.log` of the raw folder `I361-multiplicity-review`):

| check | jordan2 | diag | jordan3 |
|---|---|---|---|
| root space of L (Riesz projection): rank, Jordan sizes | 2, [2] | 2, [1, 1] | 3, [3] |
| M Θ − μ₀ Θ e^{TN} on 𝒢 (Prop 3 a) | 1.8×10⁻¹³ | 3.5×10⁻¹⁴ | 2.2×10⁻¹³ |
| Θ injective on 𝒢; dim V(μ₀) = dim 𝒢; range Θ𝒢 = V (b, c) | yes; yes; 8×10⁻¹⁵ | yes; yes; 6×10⁻¹⁵ | yes; yes; 5×10⁻¹⁶ |
| v_z antiperiodic, \|v(T) + v(0)\| | 4.5×10⁻¹⁴ | 5.4×10⁻¹⁶ | 4.4×10⁻¹⁴ |
| (L − λ₀)v_z − v_{S₀z}/T in the harmonics | 2.4×10⁻¹³ | 1.8×10⁻¹³ | 2.4×10⁻¹³ |
| Θv_z = z; span of the v_z = 𝒢 | 2.3×10⁻¹⁴; 2.3×10⁻¹⁴ | 1.9×10⁻¹⁴; 6.9×10⁻¹⁵ | 3.1×10⁻¹⁴; 1.6×10⁻¹⁴ |
| winding of det Σ round λ₀ (order of the zero), Σ the Schur complement on h | 2 | 2 | 3 |
| nullity of Σ(λ₀) = number of blocks | 1 | 2 | 1 |
| chain (h₁, h₂): ‖Σφ‖/ε² at ε = 10⁻², 10⁻³ | 2.2, 2.2 | | |

(In `diag` h is the first two components so that P₂₂ stays invertible at λ₀; with one component the pencil has an
eigenvalue of L₂₂ at λ₀, which the note's Prop 1 excludes for L_e.) *Controls*, each exits 1: `--mutate=sign`
(e^{+S₀τ/T}; 8 checks fail, the extension of v_z jumps by 4.9), `noS` (M = +U(T, 0); 12), `logterm` (S₀ = N without
−N²/2; 5, at jordan3 only), `phi1` (the root function h₁ alone where order 2 is claimed; ‖Σφ‖/ε² = 4.4×10² at ε = 10⁻³).
The unmutated run exits 0.

**What this shows.** In finite dimension the statements of Prop 2 and Prop 3 are true with the note's formulas: the sign
S = −1, the Jordan structure of N going to that of M, Θ onto V and injective, the v_z construction with S₀ = log of the
unipotent part, and the order of the zero of the Schur complement equal to the root-space dimension. **What it does not
show:** that the infinite-dimensional steps (boundedness of P₂₂⁻¹, Lemma 4.1, 4.2, the compactness of M_E) hold. They
are proved in the note and rederived above, not computed.

## 5. Proposed sentences for the note

- §3, after "classical solution": "…so Σ(j + |μ|)|h_{i,jμ}|r′^j < ∞ for every r′ < ρ (a is not bounded on 𝒜(ρ)), and the
  equations hold on |u| < ρ."
- Prop 2 (b), at the end: "The v_i are in 𝒫: Ξ(λ₀)h_i = −Σ_{l≥1}Ξ^{(l)}(λ₀)h_{i−l}/l! ∈ 𝒜(ρ) when h₁, …, h_{i−1} ∈ 𝒜(ρ),
  and Lemma 4.1 gives h_i ∈ 𝒜(ρ); then k_i follows from Prop 1 (a)."
- "The space F": "Take r ∈ (eX², ρ], so that R = √(r/e) > X = 1.6 and the restriction E → F_k is defined."
- §6 (2): add "the fields lie in 𝒜(ρ₁), ρ₁ > ρ (Lemma H′ of A_all_spacetime_review.md 3), and the proof of Theorem 2
  holds for Re λ ≥ −0.1".
