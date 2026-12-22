# Review of the draft reduction in P6_scope.md §9.3 (#365)

An independent review of [P6_scope.md](P6_scope.md) §9.3, "Draft reduction of Theorem B in the strip-analytic setting".
Written 2026-12-22 by Claude (Anthropic) for t5, as a reviewer who did not write §9.3. It has not been read by a
mathematician. Status words as in AGENTS.md. Line numbers are those of the checkout at 26792a40, before the
corrections were made in P6_scope.md.

Read: P6_scope.md §§1, 3, 8, 9; PROOF.md §§1–7; proof/C_selection.md (Summary, §§1–4, 6, 7, 9–13);
proof/B_chain.md (§§0, 2, 3, 8); proof/B3_borel.md §2.7 and §3; proof/B8_constants.md §§5, 10; proof/B_tail.md §§1–2,
6; proof/B_tail_M7.md §8.4; notes/LIT_REVIEW.md §§6.1, 6.2; and the scripts they cite where this note says so.

**Not read: the two Xie–Tanveer papers.** A web search found no copy on Tanveer's Ohio State page, only the publisher
record. Every statement below about what ARMA or CPAM contain is LIT_REVIEW.md §6.2's, not checked here. That covers
the sector −π/8 < arg η < 5π/8, the data point arg η₁ = 5π/8, and Theorems 4.2, 4.9, 4.16 and 4.18.

## Verdict

**§9.3 is not yet precise and complete enough to close #365 on "a precise reduction to named open problems".** Its
shape is right: the chain B1 to B7 and the three obstacles are real. Three statements in it are wrong or undefined as
written, and one open problem is missing from its list.

1. The Target says a solution exists "exactly when S(F, ω) vanishes". At finite n the condition is S + R_n = 0, with
   R_n of relative size O(μ²ω²/n) at harmonic μ (C_selection.md:507).
2. The multiplier space is never defined, and the three phrases that name it ("its dual", "the weighted dual space of
   §1.1", "the weighted multiplier space") describe three different spaces. The dual of X_σ cannot be the target of an
   isomorphism (finding 2).
3. Item 7 asks for "the 1/n correction small in operator norm". That is false from X_σ to the multiplier space at the
   same σ. The corrections carry two θ-derivatives per power of 1/n (finding 1, settled question 1). So the
   implicit function theorem needs an analytic-scale argument, and that is a fourth open problem, beside items 3, 4
   and 7. "Item 7 is (★) under another name" is too strong: (★) belongs to item 8.
4. Item 4's number is off, and its mechanism is not the one B8 uses (finding 5).
5. Lemmas L and P, hypothesis (H8) and the transport of Proposition 3 in X_σ are used by the chain and not listed
   (finding 4).

With the corrected sentences below, §9.3 would be a fair statement of the reduction. #365 can then close on it, with
the fourth problem named. I found no circular dependence and no hypothesis of the Target that the nine items cannot in
principle supply. Items 8 and 9 are inputs, not steps (see the dependency diagram).

## The nine items

"Precise" asks whether the statement can be proved or refuted as written. "Status" is judged from the cited note or
script, which I opened. "Source" asks whether the cited lemma says what §9.3 says it does.

| # | Statement precise? | Status right? | Source agrees? | Finding |
|---|---|---|---|---|
| 1 | No. "K orders", "uniform in the harmonics" and the norm are not given | Partly. The formal series is *proved* for any F, with no truncation (Proposition 1; `largeD_expand.py` takes F as a free function). The bounds in X_σ′ are open | B3.7 is for finitely many harmonics and its proof uses ‖∂_θ f‖ ≤ M‖f‖ (B3_borel.md:353). It does not carry over | Order k carries 2k θ-derivatives. Settled question 1 |
| 2 | No. "Does the computation use the truncation" has the answer no, and what is wanted is a spectral statement on X_σ | *Checked symbolically* is right, and `fast_eigenvalues.py` is already the untruncated statement. For M ≥ 3 the lemma is *proved* by hand and in Lean (`FastEigenvaluesM.lean`) | Yes, C_selection.md §3.2. "Xie–Tanveer's single phase" is LIT_REVIEW.md §6.2's, unchecked | Settled question 2. The unbounded O(1) transport ωx∂_θ is what B2 does not address |
| 3 | No. "the weighted dual space of §1.1": §1.1 defines no weighted space and the dual is the wrong one | Open: right | C_selection.md §2 (lines 171–188) and §4.1 (line 329) give the Costin and Braaksma hypotheses as §9.3 says | Finding 2 |
| 4 | Roughly. "values in a θ-strip" and "uniform in the harmonics" are undefined | *Proved* for each fixed M without n₀(M), *certified* for M = 1: right (C_selection.md §13) | The cited B8 works in ℓ¹ over a finite harmonic space and bounds the transport by ‖Ω‖ = M\|ω\| (B8_constants.md §10, line 574) | Finding 5. The label moves by πω on the Stokes line, not πω/2 |
| 5 | Roughly. "uniformly in M" has no norm | B5.0 *proved*, B5(1) *proved* given (H8), B5(2) given B5(1), M = 1 *certified*: right. (H8) and Lemma L are missing from the item | B5.0 is pointwise in θ (`inner_corrections.py` uses fields of (ξ, θ)), so it holds untruncated: yes. B5.1 gives a factor κ with \|κ\| ∝ e^{∓πμω} (C_selection.md §10.1) | Finding 4 |
| 6 | Roughly | "Non-resonance is numerical evidence" understates it. Untruncated it is *proved* at leading order by the gauge e^Π: Λ_μ = n/2 − 1 − iμω + ⟨F²⟩ + O(1/n), differences exactly (ν − μ)ω ≥ 2ω = 7.64 (C_selection.md §12). 6.89 is the truncated models' outermost harmonic | Lemma LC and Lemma J *certified* for M = 1: yes (B_chain.md §§13–14) | Finding 8 |
| 7 | No. The isomorphism and the weighted space are undefined | "Open": right. But "in content it is Lemma T's (T1) and (★)" is wrong | B7 *certified* for M = 1 with Lemma P: yes (B_chain.md §8) | Findings 1, 2, 3 |
| 8 | Yes, as an input | Stale. Theorem A(7) is *certified* (P6_scope.md §8, line 805; F810), so "M = 1, 3 and 5" omits 7 | "both papers take theirs from Combescot et al.": yes (LIT_REVIEW.md §6.2) | Finding 7 |
| 9 | Yes | Open, not part of Theorem B: right | CPAM Theorem 1.3, LIT_REVIEW.md §6.2: yes | None |

## Where the chain uses each item

```
 8 simple zero of S(∞) ─────────────────────────────────────────────┐ (hypothesis of the Target)
                                                                    │
 1 formal outer series ─► 4 continuation to the Stokes line ─► 5 matching ─► 6 light cone ─► 7 implicit function
        │                      ▲ uses 2 (kernel)                ▲ uses 3        uses 2           theorem
        └── 2 slow–fast ───────┴───────────────────────────────┘ (inner multipliers S)
 9 a priori class: not used by the Target
```

- **Existence "exactly when the jump vanishes"**: items 1 → 4 → 5 → 6. Item 1 gives the series, item 4 carries the
  centre-regular solution to the Stokes line, item 5 equates its jump with the inner multiplier up to (I + R)S + E, and
  item 6 turns "analytic at the light cone" into "the jump vanishes" (Lemma J). Items 2 and 3 are used inside 4, 5
  and 6: the kernel of item 4 and the fast eigenvalue of item 6 are item 2, and the definition of S is item 3.
- **Branch of zeros**: item 7, which needs item 8's isomorphism and items 3 to 6 for the map and its derivative.
- **Not used**: item 9, and item 8 only as a hypothesis. The note's wording "the lemmas it would need" covers both,
  and should say so.

## Missing or wrong points, by severity

1. **High. Item 7's smallness claim is false at the same σ.** Quote (line 923): "with the 1/n correction small in
   operator norm". The correction at harmonic μ is O(s²/n) with s = iμω (C_selection.md:507), unbounded in μ. In the
   outer series each power of 1/n carries two θ-derivatives, and the linear top term is the heat-kernel series
   exp(εω²x²∂_θ²/2) (question 1). In X_σ the loss is any δ = σ − σ′ > 0 with constant O(1/(nδ²)), but never δ = 0. A
   contraction around the zero cannot close in one space of the scale. A Nirenberg–Nishida-type argument, or an
   exact smoothing estimate, is a fourth open problem. Replace the sentence by: "with the 1/n correction small as a
   map from X_σ × ℝ to W_{σ′} for every σ′ < σ, of norm O(1/(n(σ − σ′)²)). It is not small from X_σ × ℝ to W_σ, since
   its relative size at harmonic μ is O(μ²ω²/n). The implicit function theorem then needs an argument that tolerates
   this loss, and none is listed." And replace "Item 7 is (★) under another name" by "(★) is item 8's input
   (Lemma T). Item 7 needs it and, besides, this loss."
2. **High. The multiplier space.** §1.1 (line 53): "the multipliers in its dual". The dual of X_σ is the space of
   sequences with sup_ν \|S_ν\| e^{−σ\|ν\|} < ∞. It is not separable, so no bounded linear map from the separable
   X_σ × ℝ is onto it. B_tail.md §6 (line 275) uses another weight: the normalised multipliers Ŝ_ν = Γ(α_ν)Γ(β_ν)S_ν,
   so that the linear part is the identity on harmonics. The B5.1 matching factor adds a third weight, e^{∓πμω}
   (C_selection.md §10.1). Corrected sentence for §1.1 and item 3: "the multipliers, normalised as Ŝ_ν =
   Γ(α_ν)Γ(β_ν)S_ν (B_tail.md §6), lie in W_σ = {Ŝ : Σ \|Ŝ_ν\| e^{σ\|ν\|} < ∞}, a weighted ℓ¹ space like X_σ. The raw
   S_ν of a profile in X_σ grow like e^{(πω/2 − σ)\|ν\|} and are in no dual of X_σ." State once which label the weights
   refer to: the inner one (S_ν), the outer one (κ_ν S_ν, with the extra e^{∓πμω}), or the light-cone coefficient.
3. **High. The Target is misstated.** Quote (lines 873–874): "exists exactly when the multiplier sequence S(F, ω)
   vanishes". C_selection.md §6(1) has C_n = κ[S + R_n] = 0. Corrected: "exists exactly when S(F, ω) + R_n(F, ω) = 0,
   with R_n the explicit correction of C_selection.md §6(1)". Also name the class: "near the formal 1/n solution"
   needs a norm (X_σ′ for the profile, the remainder norm of B8), because uniqueness only holds inside it.
4. **Medium. Unlisted pieces of the chain.** B_chain.md's Theorem B(1) uses four things that §9.3 has no row for.
   - *Lemma L* (B_chain.md §2): the labels of fast-type solutions, with ‖R̃‖ ≤ 0.353 < 1. The untruncated form is
     ‖R̃‖_W < 1, the near-identity of the label map on W. Its generator 𝒢 = [F²·] − 3/2 − ω∂_θ is unbounded on X_σ.
   - *Lemma P* (§8.2): the link between Theorem A's Jacobian J_D and the multiplier's. Item 7's isomorphism is for S,
     and Theorem A certifies J_D. Untruncated, Lemma P is a backward adjoint in an infinite system.
   - *(H8)* and *Lemma D′* (fixed matching radius), which B5(1) takes from B8.
   - *Proposition 3, the exact transport.* Untruncated, ωx∂_θ cannot be a perturbation in X_σ. It must be solved as a
     flow (a shift in θ), and a complex shift costs strip width (finding 5).

   Add them to items 4, 5 and 7, or as items 4a, 5a and 7a.
5. **Medium. Item 4's number and mechanism.** Quote (lines 906–907): "Along the way the label moves by an imaginary
   amount that reaches πω/2, as in item 3." Measured from the centre data, the label of a point x at large \|x\| is
   θ − ω ln(1 − x²), whose imaginary part is ω(π − 2 arg x) (`arc_weight.py`, check 5). It is πω/2 = 6.004 at the
   anti-Stokes direction and πω = 12.008 on the Stokes line x > 1, where B5(2) works (u* = 0.0081). The
   difference from the inner label θ − 2ω ln ξ is the constant πω of the half-monodromy, the e^{∓πμω} of κ. B8 does
   not pay a strip: it bounds the transport by the operator norm ‖Ω‖ = M\|ω\| in ℓ¹ (B8_constants.md §10, line 574),
   which is item 1's derivative loss. Corrected: "Measured from the centre, the label moves by ω(π − 2 arg x): πω/2 at
   the anti-Stokes direction and πω on the Stokes line. B8 bounds the transport by ‖Ω‖ = M\|ω\|, so untruncated it
   needs the exact shift flow. Whether the Gaussian localisation of the fast kernel near s = x (γ_F in
   B8_constants.md §5) removes the strip cost was not checked."
6. **Medium. Item 1's wording.** Quote (lines 881, 886–887): "bounds uniform in the harmonics" and "Status: not written
   for the untruncated model." Corrected: "The formal series exists for any F (Proposition 1). Order k carries 2k
   θ-derivatives, so bounds in X_σ′ hold at fixed K for every σ′ < σ, with constants ∝ (σ − σ′)^{−2K}, and are not
   uniform in the harmonics at σ′ = σ. B3.7's proof uses ‖∂_θ f‖ ≤ M‖f‖ and does not carry over; the top linear term's
   coefficient 1/(2^{k−1}k!) suggests, but does not prove, Gevrey-1 growth in X_σ′ with t₁ ∝ (σ − σ′)²."
7. **Medium. Item 8 is stale.** Quote (line 932): "Theorem A(M) *certified* for M = 1, 3 and 5". Corrected: "M = 1, 3,
   5 and 7 (M = 7 on the 0.15 path, §8 and F810)". The same staleness is in §1.2's table, lines 85–86 ("M = 7 and M = 9"
   and "Theorem A(M = 7) on B ... not done"), which concern the box version and should say so.
8. **Low. Item 6's non-resonance.** Quote (lines 919–920): "Non-resonance is *numerical evidence* for every M tested:
   exponent differences at least 6.89 apart in imaginary part". Corrected: "Untruncated, the leading exponents are
   exactly Λ_μ = n/2 − 1 − iμω + ⟨F²⟩ + O(1/n) (gauge e^Π, *proved*, C_selection.md §12), so differences are
   (ν − μ)ω, at least 7.64. The 6.89 is the truncated models' outermost harmonic. Uniformity of the O(1/n) in μ is
   open." The O(1/n) is likely O(μ²/n) again.
9. **Low. §9.1's weight.** See the check below. "Both routes meet the weight e^{π\|μ\|ω/2}" is a lower bound for the
   Xie–Tanveer route: their sector extends to 5π/8, a label shift of 5πω/8 = 7.50 (unchecked against the paper).
10. **Low. The closing paragraph (lines 940–943).** "The named open problems are items 3, 4 and 7" should read
    "items 3, 4 and 7, and the derivative loss of finding 1, with the M-uniform forms of items 1, 5 and 6." Item 7
    cannot be both "(★) under another name" and the place where the implicit function theorem is applied.
11. **Low. Reality and phase.** The count "X_σ × ℝ against the multiplier space" needs a line: F real with odd
    harmonics, complex multipliers on μ > 0, the phase quotiented out (C_selection.md Summary). PROOF.md §5 B.6 also
    quotients the λ = 1 mode. In label variables that is the same shift, but §9.3 should say so.

## The two settled questions

### 1. Does each order of the outer expansion cost strip width through θ-derivatives? Yes, two derivatives per order

`solver/proof/review_365/outer_derivatives.py` runs `solver/largeD_expand.py` (Proposition 1, F a free function of θ,
no truncation) and counts θ-derivatives in every monomial. The tuning functions K_j and the frequencies w_j stay free.

| Order k | max derivatives in D_k | in S_k | in B_{k+1} | in G_k |
|---|---|---|---|---|
| 1 | 2 | 1 | 0 | 0 |
| 2 | 4 | 3 | 2 | 2 |
| 3 | 6 | 5 | 4 | 4 |
| 4 | 8 | 7 | 6 | 6 |

Also checked: K_j enters D_k with 2(k − j) derivatives, and the linear top term of D_k is
w₀^{2k} F^{(2k)} x^{2k+1} / (2^{k−1} k!), for k ≤ 4. That is the series of exp(ε w₀² x² ∂_θ²/2).

- **What it costs.** There is no fixed width per order. At fixed K the loss is any δ = σ − σ′ > 0, with constant
  ∝ δ^{−2K}. Cauchy's estimate gives ‖F^{(2k)}‖_{σ′} ≤ (2k)! δ^{−2k}‖F‖_σ, and with the top coefficient the order-k term
  is about (2k − 1)!! (εω²x²/δ²)^k ~ k! (2εω²x²/δ²)^k. That is Gevrey-1, as B3.7 says, with t₁ ∝ δ². This is a
  plausibility argument from the top linear term only. It is not a proof.
- **What it does not allow.** The 1/n corrections are not small in operator norm from X_σ to X_σ (finding 1).
- **Control.** `--mutate=w0` sets w₀ = 0, which removes the transport: 13 checks fail, exit 1. `--mutate=claim` asserts
  one derivative per order: 7 checks fail, exit 1.

### 2. Does Lemma B2's computation use the truncation? No

`solver/proof/review_365/b2_untruncated.py`, three parts.

- **A, pointwise in θ.** The order-n part of the system has no θ-derivative. At fixed θ it is the 4 × 4 system of
  `fast_eigenvalues.py` with c a free symbol. The n → ∞ limit of J/n on the slow manifold has the characteristic
  polynomial t²(t − c²/(x(x² − c²)))(t + 1/x) for symbolic c. It does not depend on ω or on the θ-derivative symbols,
  and the eigenvalues are right for complex c (c = 9/10 + i/7 and c = 1 + i). No projection is involved.
- **B, the M = 3 model.** With every product projected as in C_selection.md §1 (odd harmonics |μ| ≤ 3 in p and m, even
  |ν| ≤ 4 in b and c), the order-n Jacobian on the slow manifold is 18 × 18. Its spectrum equals {λ_u(γ_i)}, the four
  eigenvalues γ_i of the Toeplitz matrix of c, then −1/x five times and 0 nine times, to 4×10⁻³⁰ (30 digits). The γ_i
  lie in [min c, max c].
- **C, what changes untruncated.** The truncation enters in the counts 2N, 2N + 1, 4N + 1, and in "Hermitian, between
  min c and max c". On X_σ, multiplication by c has the spectrum c(closed strip |Im θ| ≤ σ), not [min c, max c]. For
  c − 1 = 0.1 cos 2θ at σ = 1, ‖(c − 1)^k‖^{1/k} at k = 60 is 0.3806, against 0.1 cosh 2 = 0.3762 (strip) and 0.1
  (real line). So the fast eigenvalues λ_u(γ), γ in the strip's image of c, fill a region, not an interval. They stay
  O(ε) from 1 only if c − 1 = O(ε) holds on the strip, which is item 1's bound.
- **What B2 does not cover.** The O(1) transport ωx∂_θ, which is unbounded on X_σ and splits the repeated fast
  eigenvalue (C_selection.md §3.2, point 4).
- **Controls.** `--mutate=theta_n` (θ-derivative terms scaled by n) fails part A, `--mutate=sign` (A = x² + xC) fails
  part B at deviation 3.3, `--mutate=realline` fails part C. All exit 1.

## §9.1: the weight at the arc

`solver/proof/review_365/arc_weight.py`, mpmath at 30 digits, ω = 3.82213590.

| Quantity | Value | Where |
|---|---|---|
| anti-Stokes line of e^{−1/(2u)} | arg ξ = π/4 (root search 0.785398163397) | check 1 |
| Im θ₀ there, θ₀ = θ − 2ω ln ξ | −πω/2 = −6.0038, weight e^{6.0038\|μ\|} | check 2 |
| label shift at arg η = −π/8, π/2, 5π/8 | 1.50, 6.00, 7.50 | check 3 |
| β at which F's singularities reach the label | σ_F/(2ω) = 0.1869 (σ_F = 1.4289) | check 4 |
| the bar σ ≤ 0.736 | β ≤ 0.0963 = 5.52° of arg ξ (11.0° of arg u) | check 4 |
| outer label, Im, at arg x = 0⁺, π/8, π/4 | 12.008, 9.006, 6.004 (= ω(π − 2 arg x)) | check 5 |
| outer minus inner label | πω = 12.008, for every arg x | check 5 |

**§9.1's claim holds**: the arc from the Stokes line to the anti-Stokes line moves the label by πω/2 = 6.0, and a
solution fixed on a sector reaching past arg η = π/2 meets e^{π\|μ\|ω/2} at least. Three refinements.
- The sector of ARMA Theorem 4.2 runs to 5π/8, so the weight met is up to e^{7.50\|μ\|} (from LIT_REVIEW.md §6.2;
  unchecked).
- "5.5° of the Stokes line" is in arg ξ. In arg u, the Borel variable's direction, it is 11°.
- The shift πω/2 is relative to the inner label. Relative to the centre data it is up to πω (finding 5).

Controls: `--mutate=anti` (anti-Stokes line at arg ξ = π/2) and `--mutate=label` (θ − ω ln ξ, no factor 2) both exit 1.

## Discrepancies found in the notes

The first two and the corrections of the findings are now in P6_scope.md. The other two are open.

- P6_scope.md §1.2, lines 85–86, and §9.3 line 932: Theorem A(7) is *certified* (§8 and F810), the rows say not done.
- P6_scope.md line 53 ("the multipliers in its dual") against B_tail.md line 275 ("the dual weights e^{−π\|ν\|ω/2}"):
  the two are different spaces.
- PROOF.md §5 B.6 quotients the θ shift and the scale shift; C_selection.md's counting quotients the phase only.
- PROOF.md says "Lemma B2 is checked symbolically" and C_selection.md §3.2 says "proved". Both are right, for
  different cases: the sympy script is pointwise (any F, untruncated) and the hand and Lean proofs are for M.

## What I did not check

- Every statement about the contents of the two Xie–Tanveer papers.
- The Lean files, only their names and headers. Lemma B6′'s Volterra proof, B8's constants, the Krawczyk
  certificates: taken from the notes.
- Whether B8's contraction can avoid the strip cost of finding 5 by localisation. Whether the full outer series is
  Gevrey-1 in X_σ′. Both are open, not refuted.

## Reproduce

From the repository root, under `nice -n 10`:

```
python3 solver/proof/review_365/outer_derivatives.py --order 4     # 2 min; exit 0
python3 solver/proof/review_365/outer_derivatives.py --mutate=w0   # exit 1
python3 solver/proof/review_365/outer_derivatives.py --mutate=claim
python3 solver/proof/review_365/b2_untruncated.py                  # seconds; exit 0
python3 solver/proof/review_365/b2_untruncated.py --mutate=theta_n # and sign, realline: exit 1
python3 solver/proof/review_365/arc_weight.py                      # exit 0
python3 solver/proof/review_365/arc_weight.py --mutate=anti        # and label: exit 1
```
