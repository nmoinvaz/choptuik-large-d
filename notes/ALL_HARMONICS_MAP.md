# What the all-harmonics certificate settles in the old proof plan (#89, #361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. **Not reviewed.** Status words as in
[AGENTS.md](../AGENTS.md). For the box of [proof/A_all.md](../proof/A_all.md) section 7 the word is *closes*, not
*certified*, until the last control has been read. Nothing here says a result is new. Code: `solver/inner_conv/`
`center_from_state.py`, `center_ball.py` and `box_rate.py` (section 9).

## Verdict

1. **`A_all.md` is a different theorem from every row of the old plan, and it settles few of them.** It proves, with
   every power and every harmonic and no Stokes multiplier, that near an explicit center the equations of its section 1
   have exactly one zero at D = ∞, at D = 200, 300, 500, 1000, and (closes) at every real D ≥ 200. Of the 49
   rows below: 2 are *settled by A_all.md*, 23 are *no longer needed for existence but still a statement of its own*,
   13 are *still needed* and 11 are *not comparable* (`map_rows.py` counts them). The seven links of P7 are one row
   there and are taken apart in section 6, where L4 and L6 are closed in the new reading.
2. **(a) The selection rule is not touched.** `A_all.md` contains no multiplier, no Borel sum and no Braaksma. It says
   that a solution with a convergent center series exists and is unique in a ball. That S₁ = 0 picks the same solution
   is stated nowhere as a theorem. It is a heuristic in `CONVERGENT_SERIES.md` 1, and it has *numerical evidence* at
   M = 1, 3, 5, 7 (to 10⁻¹⁰, and to 4×10⁻²¹ for the second solution at M = 3) and at M = ∞ (P5's conditional box
   contains the center). Section 3 gives an argument for one direction at fixed M, *conditional* on Braaksma's theorem,
   and a conjecture for the other.
3. **(b) Uniqueness is local**: in a ball of radius r (6.14×10⁻¹³ on the box), and by Lemma 2's own inequalities in one
   of radius (1 − Z)/C = 9.0×10⁻¹⁰ on the box (`box_rate.py`). Section 4 lists seven things it does not exclude. The
   most important: the third echoing solution has a series of radius 0.036, below ρ = 0.040, so it is outside the space
   although it is analytic at its light cone.
4. **(c) The family is continuous on [0, 1/2000] and real-analytic on (0, 1/2000]** (Propositions C1, C2, section 5;
   proofs given, unreviewed). Δ(D) → Δ(∞) follows, with no rate from continuity alone. The box alone gives
   |Δ(D) − Δ(∞)| ≤ 10.38/(D − 2) + 5.3×10⁻¹³, a rate with a floor. A rate O(1/n) with no floor needs the box at a
   second radius ρ′ > ρ; the D = ∞ certificate at ρ′ = 46/1024 exists, the finite-e box does not.
5. **(d) Of the seven links of `P7_scope.md`** L4 and L6 are closed in the new reading, L3 and L2 are closed for the new
   class only, L1 for the new selection condition at D = ∞, L5 is open, L7 is not used (section 6). The D range: every
   real D ≥ 200 (boxes, by two programs, both reviewed). There is no certificate below 200.
6. **Are the computed solutions the certified ones?** At D = 2231, a stored full-solver state against the center of a
   single-D run that closes here (J 60, M 31, Z = 0.557, r = 3.07×10⁻¹², exit 0): ω agrees to 8.5×10⁻¹⁸ and to
   1.6×10⁻¹⁸ against the box polynomial; Y(0, ·) agrees to 1.7×10⁻¹⁶ in harmonics 1 to 19 and to 2.6×10⁻¹³ over all
   harmonics, which is 0.083 of r. The state's p1 carries no harmonic above its freeze at 25, so that last number is
   the solver's cut. A state at D = 2230 or 2232 is 6.8×10⁻⁶ away, 2×10⁶ r. **This is a comparison of digits of the
   first row only.** The rows j ≥ 1 are not data: the forward recursion multiplies the cut's 2.6×10⁻¹³ by 6×10⁵ in three
   powers, and even the resolved harmonics (μ ≤ 15) and ω alone carry the difference below the uniqueness radius only to
   j = 7. So "the computed solution lies in the ball" is not proved. Section 7.

## 1. What `A_all.md` states, as used here

Notation as in [proof/A_all.md](../proof/A_all.md): e = 1/n = 1/(D − 2), X = 𝒜₁ × ℂ with |(Y, ω)| = ‖Y‖ + |ω|,
‖Y‖ = Σ|Y_(j,μ)|ρ^j over every j ≥ 0 and every odd μ, F(Y, ω) = (Y − A_e(cZ), Y_(0,1) + Y_(0,−1)), ρ = 41/1024 unless
said.

- **T1 (D = ∞, section 5).** For ρ = 37, 41, 46 over 1024 there are a center x₀ with finitely many coefficients and a
  matrix X′ with R = |X′F(x₀)|, |1 − X′F′(x₀)| ≤ Z, |X′F″| ≤ C on the ball of radius r about x₀, such that Lemma 2
  applies (rows 1 to 3 of the table there, `nk_cert.py`, exit 0 each; `--mutate=square`, `shift` and `inverse` exit 1).
- **T2 (single D, section 6).** The same at D = 1000, 500, 300 and 200 with the finite-n map (`nk_point.py`; the D = 200
  row is in the table of `A_all.md` 6 and not in `data/nk_runs.csv`); the rows
  at 10⁴ and 10⁵ used float weighted norms and are being repeated, so they are not counted.
- **T3 (the box, section 7).** For every real e in [0, 1/2000] there is exactly one zero of F_e within r = 6.14×10⁻¹³
  of an explicit polynomial center x̄(e) (degree 11, `data/nk_box1.json`), with Z = 0.7009, C = 3.31×10⁸ and
  R = 9.17×10⁻¹⁴ valid for all e of the box. This box covers D = ∞ and every real D ≥ 2002. Three more boxes reach
  every real D ≥ 200 (`A_all.md` 7), and a second program closes on the same range. `nk_box.py` exits 0; its
  controls (`--mutate=center`, `inverse0`) fail with Z = 1278 and 19299.
- **T4 (Lemma 1).** A real zero gives a solution of the four equations of section 1, a power series in u convergent for
  |u| < ρ and smooth in θ, with y odd under a half period.
- **T5 ([A_all_spacetime.md](../proof/A_all_spacetime.md) and its review).** Under (H), (H₂) and e·m² < ρ the solution
  is a spacetime: every component of the Einstein-scalar equations holds, it is regular at the center for D ≥ 4, and it
  is analytic across its past light cone. At the certified solution e·‖c‖² is about 1.2×10⁻³ for e ≤ 1/2000, against
  ρ = 0.040. (H₂) follows from the certificate (Lemma H of the review).

The equations are exact: `form_check.py` (section 1 of `A_all.md`) and `spacetime_check.py` check them against the
covariant ones. There is no 1/n expansion and no truncation in harmonics.

Status of the inputs: the header of `A_all.md` names a review for each row. Reviews exist
([A_all_box_review.md](../proof/A_all_box_review.md), [A_all_finite_review.md](../proof/A_all_finite_review.md),
[A_all_second.md](../proof/A_all_second.md), [A_all_spacetime_review.md](../proof/A_all_spacetime_review.md),
[A_all_box_low_review.md](../proof/A_all_box_low_review.md),
[A_all_modes_box_review.md](../proof/A_all_modes_box_review.md)). I did not redo them. Everything below inherits that
status.

## 2. The rows

Verdicts, in the words of the task: **SETTLED** is *settled by A_all.md*; **STANDS** is *no longer needed for existence
but still a statement of its own*; **NEEDED** is *still needed*; **NC** is *not comparable*. A row says what in T1 to T5
bears on it. Where the verdict depends on how "the selection condition" is read, the row says which reading: R-conv
is "the center series converges" and R-S is "S₁ = 0 (with the tuned harmonics' multipliers)".

### 2.1 PROOF.md section 1, and the README's Conjecture 1

| # | Old statement | Bears on it | Verdict | Why |
|---|---|---|---|---|
| A0 | Conjecture 1: ω∞ = 2π/Δ∞ is selected by the vanishing of the Stokes multipliers of the n-free inner problem | T3 at e = 0 gives ω∞ = 3.8221359049580501 ± 6.1×10⁻¹³ as the frequency of the one solution with a convergent series | NEEDED | R-conv is proved to select; R-S is the conjecture, and the equivalence is link (a) of section 3 |
| A1 | Theorem A: for the M-harmonic model there is a box with S_ν = 0 for odd \|ν\| ≥ 3 and S₁ has exactly one zero, simple. *Certified* for M = 1, 3, 5, 7 assuming Braaksma | T1 has all harmonics and no S. Its D = ∞ zero is not a zero of any S₁^(M) | STANDS | A(M)'s zero (M = 7: ω/ω∞ = 1.0000255632 by `conv.py`) is not T1's (1.0000000030): they differ by the truncation. A(M) is the only rigorous statement about multipliers, and T1 neither implies nor uses it |
| A2a | Theorem B, existence: for all large n there is a DSS solution, regular at the center, analytic across the light cone | T3 and T5: for every real D ≥ 200 a solution of the exact equations, analytic in \|u\| < ρ and across the cone | SETTLED | Section 2.5, argument 1. Conditional on T5's (H), (H₂); n ≥ 198 |
| A2b | Theorem B: F_n → F(A*, ω*) | Proposition C1: Y_n → Y_∞ in ‖·‖ as n → ∞ | SETTLED for F_∞ := T1's center; NEEDED for F_∞ = F(A*, ω*) | Section 2.5, argument 2. Whether T1's center is the profile of a zero of S₁ is link (a) |
| A2c | Theorem B: ω_n = ω* + O(1/n) | the box alone gives a rate with a floor (verdict item 4) | NEEDED | The O(1/n) with a constant needs the box at ρ′ > ρ (Proposition C3, an argument) |
| A2d | Theorem B: uniqueness of the branch near (A*, ω*), in the class 𝒦_h of Lemma LC | T3: one zero in a ball in 𝒜₁ | NC | The classes differ. 𝒦_h is a neighborhood of the formal 1/n series in B8's weighted norms. The ball of T3 is a neighborhood of a center series in ‖·‖. Neither contains the other as far as anything shows |
| A2e | Theorem B(1): analytic at the cone ⇔ C_(n,μ) = κ(S_μ + O(1/n)) = 0 for odd μ ≤ M | T5: analytic at the cone because the series converges | NC | There is no C_(n,μ) in `A_all.md`. The characterization is the link between R-S and R-conv at finite n |
| A2f | Theorem B(3), the converse: a convergent sequence of such solutions has S(F∞, ω∞) = 0 | nothing: T3 is a uniqueness in a ball | NEEDED | A sequence far from x̄(e) is not excluded (section 4) |
| A3a | Corollary C: if the computed solutions D = 8.25 to 67.77 form the branch of Theorem B, then ω∞ = ω* | section 6 | NEEDED | Both "form the branch" and "ω* a zero of S" are open |

### 2.2 proof/C_selection.md section 13, first table

| # | Old statement (status there) | Bears on it | Verdict | Why |
|---|---|---|---|---|
| B1 | H-a1, H-a2 (outer Borel plane), false as stated, replaced by (H-σ) | none | NC | T1 to T3 have no outer series and no Borel plane |
| B2 | B3: the outer 1/n series is Gevrey-1 (*proved*); actual solution = B8 on the real segment | none | STANDS | A statement about the 1/n series of the M-model. T3 has no expansion in 1/n. Whether Δ(D) has an asymptotic series at e = 0 is not shown by the box (section 5) |
| B3 | B4: inner multipliers defined and analytic in (A, ω) (*cited*, Braaksma) | none | NEEDED | It defines S_μ. Section 3's argument uses it. It is not needed for T1 to T3 |
| B4 | B5.0: exact equations = inner problem + n⁻¹𝒬₁ + n⁻²𝒬₂ (*proved*, *checked symbolically*) | `form_check.py` checks the exact equations in another form | STANDS | Both check equations. T3's are the exact ones with no split |
| B5 | B5.1: fast variable, label continuation, matching factor κ | none | STANDS | The matching of the M-model |
| B6 | B5(1): sectorial identification on 𝓜^± (*certified* for M = 1, n ≥ e^{73.89}) | none | STANDS | Matching between the inner and the outer solution, for one harmonic |
| B7 | B5(2): the label of the outer jump is (I + R)S + E_n (*certified* for M = 1) | none | STANDS | The same |
| B8 | B6: light-cone matching (*proved* up to a block diagonalization) | T5 | NC | T5 passes through the cone by convergence. There is no matching and no Frobenius branch |
| B9 | B8: global continuation (*certified* for M = 1, n ≥ e^{62}) | T3 covers \|u\| ≤ 0.040, past B8's u* = 0.013 | STANDS | B8 continues the solution in the norms of the formal series. T3 controls the one solution in the disc of radius ρ in u with no formal series |
| B10 | Lemma P and B7 (M = 1): one parameter in Theorem A's box, \|p_n − p*\| ≤ e^{41.12}/n | T3's contraction | STANDS | The same role (an implicit function theorem) in another space. The bound e^{41.12}/n is for M = 1 and n ≥ e^{62.5} |
| B11 | (H-LC), (H-G), (H-J): the center-regular solution in the light-cone gauge continues to the half-discs at x = 1, with the gauge offset small, and the jump vanishes with its label | T5 for the one solution | NC | These are statements about the family in the parameter p, with bounds uniform in p. T5 is about one solution. For that solution (H-LC) holds, by T5 |

### 2.3 proof/C_selection.md section 13.1, links of Theorem B(1)

| # | Link (Threshold in n) | Bears on it | Verdict | Why |
|---|---|---|---|---|
| L-A | Theorem A(M = 1): the zero p* of S₁, simple (none) | T1 | STANDS | A zero of S₁ for M = 1 is not a zero of F |
| L-B1 | B1(1): formal 1/n series (*proved*) | none | STANDS | |
| L-B2 | B2: slow-fast structure (*proved*) | none | STANDS | |
| L-B3 | B3, formal half: Gevrey-1 outer series | none | STANDS | |
| L-B4 | B4, B4.P: multipliers defined, analytic in (A, ω) | none | NEEDED | As B3 above |
| L-B50 | B5.0, B5.1 | none | STANDS | |
| L-B8 | B8(1): continuation to 𝒟′_n with remainder bounds (n ≥ e^{62}) | T3 | STANDS | As B9 above |
| L-H8 | (H8): B8's output in B5(1)'s form (n ≥ e^{73.89}) | none | STANDS | |
| L-B51 | B5(1): W = O(1/n) on the matching domain (n ≥ e^{73.89}) | none | STANDS | |
| L-L | Lemma L: the inner jump is a fast-type solution | none | STANDS | |
| L-B52 | B5(2): label form, ‖R̃‖ ≤ 0.353, \|Ẽ\| ≤ e^{76.94}/n | none | STANDS | |
| L-P | Lemma P: Theorem A's J_D equals ℓ̃·(multiplier) | none | NEEDED | It links the certified Jacobian to the multiplier. Any proof of link (a) at M = 1 would use it |
| L-B7 | B7: exactly one zero of the selection condition in X (n ≥ e^{89.75}, now e^{62.5}) | T3 | STANDS | One zero in a ball of the selection condition R-S, for M = 1. T3 is R-conv, all M, n ≥ 198 |
| L-E | (E): analytic at x = 1 ⇔ Ψ_out ≡ 0 on the Stokes segment (*proved* given (H-LC)) | T5 | NC | A step of the M-model chain |
| L-LC | Lemma LC: the solution in the light-cone gauge (n ≥ e^{73.89}) | T5 | NC | The family, as B11 |
| L-J | Lemma J: the outer jump vanishes if its label does | none | NC | The family, as B11 |
| L-B6 | B6, B6′: light-cone coefficient (B6′ *proved*; B6 up to a block diagonalization) | none | STANDS | Not needed by Theorem B(1) as written there |
| L-S1 | The coefficient of 1/n, S^{(1)}, not computed | the box gives the first-order slope of Δ in e | NC | Δ′(0) = 10.375 is the slope of Δ in e. S^{(1)} is the 1/n term of the multiplier |
| L-Bra | Assumed: Braaksma's theorem | none | NEEDED | Needed only for R-S |

### 2.4 notes/PROOF_QUEUE.md, P1 to P9

| # | Item (status there) | Bears on it | Verdict | Why |
|---|---|---|---|---|
| P1 | Theorem B(1) for M = 1, n ≥ e^{62.5} (*certified* assuming Braaksma, reviewed) | T3 | STANDS | A theorem about a model and R-S |
| P1L | The light cone, gaps (a) to (c) (*certified*, M = 1) | T5 for one solution | NC | The family, as B11 |
| P2 | Reviews and second implementations of the old certificates (stopped, partly done) | the reviews of `A_all.md` | NC | They review other code. The new code has its own reviews, and the last control of the box is not yet read |
| P3 | Theorem A(M = 5), and A(7) | T1 | STANDS | As A1 |
| P4 | σ₁₅ at three values of ω: evidence for the zero of S₁ at ω/ω∞ = 0.999975 to 1.00005 | T1's ω/ω∞ = 1.0000000030 lies inside | NEEDED | It is the evidence for R-S at M = ∞ and it agrees with T1. It is *numerical evidence*, with the planted-truth caveats of `PLANTED_SELECTION.md` |
| P8 | σ₁₆ (range 0.999980 to 1.000014) | the same | NEEDED | As P4 |
| P9 | σ₁₇, σ₁₈ (hull 0.999992 to 1.000004), σ₁₉ to σ₂₄ in P5 | the same | NEEDED | As P4. T1's value is inside every range |
| P5 | A rigorous type bound for S₁ (the entire-function route); conditional box \|A − 2.719205325\| ≤ 10⁻⁴, \|ω/ω∞ − 0.99999999\| ≤ 10⁻⁴ | T1's A = 2.7192053326 and ω/ω∞ = 1.0000000030 (`conv_solutions.csv`) lie inside | NEEDED | It is the only route to S₁ at M = ∞. Its box *contains* T1's center: the S₁ zero of the amplitude series (`solver/proof/`, no code shared with `conv.py`) and the convergent-series zero agree to the box's 10⁻⁴. That is *numerical evidence* for link (a), and the box is conditional on (H₀), (H_σ), (H_T), (H_ω) |
| P6 | Uniformity in the number of harmonics (gap (b)), inequality (★) | T1 to T3 | STANDS | T1 to T3 do not meet gap (b): high harmonics gain 1/(2j + 1 + iμω) in the backward map, and the tail is bounded by `cut`, `back`, `high` and `wide`. Gap (b) stays for R-S, where the weights e^{π\|ν\|ω/2} grow. The notes say so at `CONVERGENT_SERIES.md` 1 |
| P7 | Corollary C: the computed branch is the branch of the theorem (seven links) | section 6 | NEEDED | L5 open; L1 and L2 closed for R-conv only |

### 2.5 The settled rows: both statements and the argument

**A2a.** *Old:* "for all sufficiently large n there is a discretely self-similar solution, regular at the centre and
analytic across the light cone" ([PROOF.md](../PROOF.md) 1). *New:* T3 and T5.

*Argument.* Fix a real e in [0, 1/198], the boxes of `A_all.md` 7 (T3 is the first). They give a real zero (Y, ω) of
F_e. By T4 it is a solution of the four equations with series convergent in |u| < ρ. By T5's Statement 1 every
component of the Einstein-scalar equations holds. The solution is regular at the center for D ≥ 4 (Statement 2), and its
past light cone is the periodic ray x_h with e ≤ u_h ≤ e·m² < ρ (Proposition 3b). With ‖c‖ = 1.5348, the norm
`nk_point.py` prints for the center at D = 2231 (1.537 at D = ∞), e·m² ≤ e‖c‖² is below 1.3×10⁻³ for e ≤ 1/2000.
[A_all_spacetime.md](../proof/A_all_spacetime.md) 3 gives the n from which e‖c‖² < ρ holds. The fields are
analytic in |u| < ρ′ for ρ′ < ρ, and smooth in θ, so the solution is analytic across the cone (Statement 3).
It is for the exact equations, all harmonics, and n ≥ 198. It does not give Theorem B's other clauses.
*Conditional* on (H), (H₂), whose proofs are in the reviews, and on the status of T3.

**A2b.** *Old:* "F_n → F(A*, ω*)". *New:* Proposition C1 below: the zero x*(e) is continuous in e with values in X, so
Y*(e) → Y*(0) and ω*(e) → ω*(0) as e → 0. This settles convergence to T1's center. It does not say that T1's center is
F(A*, ω*) for a zero of S₁: that is link (a).

**P7 L4** is argued in section 6, **L6** in section 5.

## 3. (a) The selection rule

**What `A_all.md` says.** Nothing about S₁. A search of the file for Stokes, multiplier, Borel, Braaksma finds none (its
one hit for S₁ is the shift s₁ of a path). None of PROOF.md, `PROOF_QUEUE.md` and `C_selection.md` mentions `A_all.md`
or `CONVERGENT_SERIES.md` (a search for both names finds nothing in them). What `A_all.md` proves is that a zero of F
exists and is unique in a ball. The word "selection" is used in `A_all_spacetime.md` 3 ("No condition is imposed at the
cone: convergence of the series is the selection") and in `series_second.md` 1.5 (what picks the period is that the
series at the center converges, as at n = ∞). Both are about R-conv.

**What links the convergent series to S₁ = 0, as the notes record it.**

1. `CONVERGENT_SERIES.md` 1: "When every multiplier vanishes nothing is left to make [the coefficients] grow, and the
   series should converge." That is a heuristic. Its section 4 lists as *not shown* that the solution found this way
   is the one the numerical family converges to (item 2), the converse and uniqueness (item 3).
2. `A_all_spacetime.md` 6(c): "the series' convergence is a proposed form of the same selection."
3. Numbers (*numerical evidence*, not a link):

| comparison | values | difference | source |
|---|---|---|---|
| M = 1, `conv.py` against the stored Stokes zero | ω/ω∞ 0.7769940136 | 9.7×10⁻¹² in ω (`conv.py check`, exit 0) | this run |
| M = 3, first solution | A 2.7264758856, ω/ω∞ 1.0156030949 | 3×10⁻¹¹ in A, 6×10⁻¹¹ in ω/ω∞ against the stored zero | `conv.py zero first`, this run |
| M = 5, first solution | A 2.7185791892, ω/ω∞ 0.9992284032 | the ten printed digits equal those of A(M = 5)'s box, A 2.71857918921174, ω/ω∞ 0.999228403206567 | `conv.py zero`; A_lemmas_M.md |
| M = 7, first solution | A 2.7192377412, ω/ω∞ 1.0000255632 | 4×10⁻¹¹ in A, 1×10⁻¹² in ω/ω∞ against the stored zero | `conv.py zero first`, this run |
| M = 3, second solution, at 500 bits | A 3.77059458050512828441054 | 4.1×10⁻²¹ (`conv_mp.py check`, exit 0) | this run |
| M = ∞, S₁ from the amplitude series (P5) against the convergent series | A 2.719205325 ± 10⁻⁴, ω/ω∞ 0.99999999 ± 10⁻⁴ (conditional box) | T1's A is inside, 7.6×10⁻⁹ from the box's center, which is where the fits put the zero and not a bound | PROOF_QUEUE P5, `conv_solutions.csv` |

The M = 3 second-solution line is the strongest: Newton's method on the convergent-series system at M = 3, started at
the certified zero of A(M = 3), ends 4.1×10⁻²¹ from it, which is about the digits the certified value is stored to. The
two zeros are found by computations that share the model's equations and no code.

**What I think holds, and what it needs.** Two arguments, neither reviewed.

*Convergent ⇒ S_ν = 0 for every ν* (fixed M, *conditional* on Braaksma's theorem). The inner formal series is the
series at u = 0 of the same equations (`C_selection.md` Summary: a finite meromorphic system in u = ξ², 1-summable).
S_ν is the coefficient of the first exponential in the difference of the two lateral Borel sums. A formal series that
converges in |u| < ρ₀ has a sum analytic in a full disc. That sum is asymptotic to the series in every sector, and a
sector of opening more than π allows no added multiple of a decaying exponential. So both lateral sums equal it and
their difference is zero. This uses that the lateral sums are the unique solutions with the series as asymptotic
expansion in a sector of that opening, which is part of Braaksma's theorem.

*All S_ν = 0 ⇒ convergent* (fixed M, *conjecture*). The fast exponent is e^{−1/(2ξ²)} for every harmonic ν, with the θ₀
label carrying ν, so all multipliers sit on one singular direction (the positive real axis of the Borel plane) and
every singulant is a multiple of 1/2. If the first alien derivative vanishes for every ν, the bridge equations should
make the higher ones vanish, the Borel transform is then entire, and with exponential type the coefficients are
geometric. Two steps are not written: the bridge-equation step and the type bound. The second is a statement of the
kind that route A3 (P5) is trying to prove for S₁ itself.

**What remains for M = ∞.** The multipliers are not defined (gap (a) for the strip-analytic case, gap (b)). The honest
form of the link is R-conv as the definition, with the first argument as its meaning at each fixed M. Corollary C asks
for R-S, which needs at least the second argument and uniformity in M.

## 4. (b) What local uniqueness does not exclude

T1 to T3 say that F has one zero in a ball. The ball has radius r = 6.14×10⁻¹³ (box), and by the inequalities of Lemma 2
the zero is the only one in a ball of radius (1 − Z)/C = 9.04×10⁻¹⁰, which is 1472 r (`box_rate.py`, exit 0; this uses C
as the file gives it, found for radius r. By the Cauchy estimate behind it, C(r) = 4S/(r₂ − r)², so for a larger radius
it is multiplied by ((r₂ − r)/(r₂ − r_u))², which is 1 + 2×10⁻⁹ for r₂ near 1; the file does not store r₂, and the
radius is any one below (1 − Z)/C). Not excluded:

1. **Other zeros of F farther away.** Lemma 2 says nothing outside the ball.
2. **The excited echoing solutions.** The second, third and fourth solutions at D = ∞ have other Δ and larger |Y(0, ·)|
   (`conv.py` ZEROS: A = 3.77, 4.32, 5.00 at M = 3). The second one has *numerical evidence* only
   ([A_all.md](../proof/A_all.md) 8, no certificate). They are "excluded by distance, not by a theorem"
   (A_all_spacetime 5, item 4).
3. **Solutions outside the space.** The series radius falls with the amplitude: 0.07, 0.049, 0.036
   (`CONVERGENT_SERIES.md` 3). The third solution has radius 0.036 < ρ = 0.040. It is a solution regular at the center
   and, if its series radius is the one measured, analytic at its light cone (the cone is at u about e·c², below 10⁻³),
   and it is not in 𝒜 for this ρ. So
   "analytic at the light cone" is a larger class than "series convergent to ρ". T3 does not say that the solution it
   finds is the only one analytic at the cone.
4. **Solutions with other symmetry.** 𝒜₁ has odd harmonics only (y odd under a half period). Solutions with even
   harmonics in Y, or with a period of Δ/2 or 2Δ in the same variable, are not in X.
5. **Complex zeros are excluded only in the ball.** X is complex, so the ball excludes complex ω and complex
   coefficients near the center, and the real structure is only proved there (Lemma 2, last sentence).
6. **One curve in e.** T3 gives one zero for each e, within the ball of that e, and does not say that they lie on one
   curve. Proposition C1 does, and it needs the common radius (section 5).
7. **Different gauge.** The gauge is c(0, θ) = 1 and Y_(0,1) + Y_(0,−1) = 0, which fix a time scale and an origin of θ.
   Any other solution of the same spacetime is the same zero. Not an exclusion, but it limits what "unique" means:
   unique modulo the two symmetries.

## 5. (c) The family in e

Take a box [a, b] that closes, with center x̄(e) and inverse X′(e) polynomial in e, and with Z, C, R and r valid for
every real e of the box. Put κ = Z + C r_u < 1 for a radius r_u in Lemma 2's range (for example (1 − Z)/C·(1 − ε); the
file's C is for radius r, see section 4), and G_e(x) = x − X′(e)F_e(x).

**Hypotheses to check.** (i) x̄ and X′ are continuous in e: they are polynomials. (ii) |X′(e)| is bounded on the box:
the box bounds it. (iii) For a fixed x in X, e ↦ F_e(x) is continuous: A_e is a linear function of e with
‖A_e − A_e′‖ ≤ |e − e′|; E(e) is the fixed point of Φ_e, which is a contraction with q < 0.9 (the program stops
otherwise), the map (E, e) ↦ Φ_e(E) is continuous in e for fixed E because H_e = diag(1/(1 + e₁(2j + 2))) tends to
H_e′ strongly (dominated convergence: each term of ‖(H_e − H_e′)f‖ is at most 2|f_j|ρ^j and tends to zero), and then
|E(e) − E(e′)| ≤ |Φ_e(E(e′)) − Φ_e′(E(e′))|/(1 − q). The operator H_e is not norm-continuous in e at e = 0: its
difference from the identity acts as e₁(2j + 2) on the power j, which is unbounded in j. So the strong sense is all
there is at 0.

**The two routes the task names.** *Uniqueness and compactness*: a closed ball of X is not compact, and the sequence
x*(e_k) has no a priori decay of its coefficients uniform in k, so a convergent subsequence is not available; the
contraction below replaces it and needs no compactness. *The implicit function theorem at each e*: it needs F_e(x)
to be differentiable in e. That holds for e > 0 (Proposition C2) and fails at e = 0, where H_e − 1 is not small in
operator norm. So the IFT gives analyticity on (0, b] and the contraction gives continuity at 0.

**Proposition C1 (continuity).** x*(e), the zero in B(x̄(e), r_u), is a continuous function [a, b] → X. In particular
ω*(e) and Δ = 2π/ω*(e) are continuous in e, including e = 0 (D = ∞) when a = 0.

*Proof.* Fix e′ and let e → e′. For e close to e′, B(x̄(e), r_u) contains x*(e′), because |x̄(e) − x̄(e′)| → 0 and
|x*(e′) − x̄(e′)| ≤ r < r_u. Both x*(e) and x*(e′) are in the convex ball B(x̄(e), r_u), where G_e contracts with
constant κ. So

```math
|x^*(e) - x^*(e')| = |G_e(x^*(e)) - G_{e'}(x^*(e'))| \le \kappa|x^*(e) - x^*(e')| + |X'(e)F_e(x^*(e'))|,
```

since G_e′(x*(e′)) = x*(e′) and G_e(x*(e′)) − x*(e′) = −X′(e)F_e(x*(e′)). Then F_e′(x*(e′)) = 0, so the last term is
|X′(e)(F_e(x*(e′)) − F_e′(x*(e′)))| → 0 by (ii) and (iii). Hence |x*(e) − x*(e′)| ≤ (1 − κ)⁻¹ times that. ∎

**Proposition C2 (analytic on e > 0).** x*(e) is real-analytic on (0, b].

*Proof.* Fix e₀ > 0. For complex e with |e − e₀| < e₀/2, Re e₁ > 0, so |1 + e₁(2j + 2)| ≥ 1 and the derivative of each
diagonal entry of H_e in e is at most about 4/(e₀²·m) with m = 2j + 2. So e ↦ H_e is an analytic function with values in
the bounded operators on 𝒜. A_e is linear in e, and (ω, Y) ↦ F is analytic near real ω ≠ 0 (A_all.md 2). E(e, Y, ω) is
an analytic function by the analytic contraction principle. So (x, e) ↦ F_e(x) is analytic from a neighborhood of
(x*(e₀), e₀) in X × ℂ to X. Its derivative in x is invertible: |1 − X′F′| ≤ Z < 1 and X′ is invertible (proof of Lemma
2). The implicit function theorem gives an analytic branch through (x*(e₀), e₀). By uniqueness in the ball it equals
x*(e) near e₀. ∎

The radius of analyticity is of order e₀: the poles of H_e at e₁ = −1/(2j + 2) accumulate at 0. So the argument gives
nothing at e = 0, and I do not claim that Δ(D) is analytic in 1/D at 0 (`C_selection.md` 6 quotes "Δ(D) is analytic
in 1/D" as a double-double finding).

**Does Δ(D) → Δ(∞), and with what rate?** The limit: yes, by C1 at e = 0. A rate from the box alone: the box says
|ω*(e) − w(e)| ≤ r for the polynomial w, so |Δ(e) − Δ(0)| ≤ e·max|Δ′| + 2·(2π/ω_min²)·r, with Δ = 2π/w:

| quantity | value | source |
|---|---|---|
| Δ(∞), from w(0) | 1.6438937451253575 ± 2.64×10⁻¹³ | `box_rate.py` |
| Δ(2002), from w(1/2000) | 1.649069145382026 ± 2.66×10⁻¹³ | the same |
| Δ′(e) at 0, and the largest on 201 grid points | 10.37528563, the same | the same |
| bound | \|Δ(e) − Δ(0)\| ≤ 10.3753 e + 5.32×10⁻¹³ | the same |
| e at which the two terms are equal | 5.1×10⁻¹⁴, D = 1.9×10¹³ | the same |

So the box gives a rate O(e) with an explicit constant, down to D of about 2×10¹³ and with a floor of 5.3×10⁻¹³ below
it. The maximum of Δ′ is over a grid, not a bound. `A_all.md` 7 quotes Δ(∞) ± 6.3×10⁻¹³ and Δ(2002) ± 3.0×10⁻¹³. I
get ± 2.64×10⁻¹³ and 2.66×10⁻¹³ from the file's r (δΔ = Δ δω/ω), and do not know where the quoted ± come from.

**Proposition C3 (a rate, an argument).** Suppose x*(e) ∈ 𝒜_{ρ′} for a ρ′ > ρ, with ‖x*(e)‖_{ρ′} ≤ K for all e in the
box. Then for e, e′ in the box |x*(e) − x*(e′)| ≤ (1 − κ)⁻¹ ‖X′‖ L |e − e′| with
L = (sup_j (2j + 2)(ρ/ρ′)^j + 1)·K′, K′ depending on K. *Sketch.* ‖(H_e − H_e′)f‖_ρ ≤ |e₁ − e₁′| sup_j[(2j + 2)
(ρ/ρ′)^j] ‖f‖_ρ′, and the rest of F_e − F_e′ is Lipschitz in e in ρ-norm. Apply the proof of C1 along a chain of
overlapping balls. This gives Δ(D) − Δ(∞) = O(1/n) with an explicit constant. **It needs the box at ρ′**: the D = ∞
certificate closes at ρ′ = 46/1024 (A_all.md 5, row 3, with Z = 0.739 and C = 8.76×10⁶) and its r (7.9×10⁻⁹) is below
the uniqueness radius of the ρ row there, so the zero of the ρ row has finite ρ′ norm at D = ∞. A box at ρ′ for e > 0
was not run, and the constant was not computed.

## 6. (d) Corollary C and the seven links of `P7_scope.md`

The original Corollary C: a certified finite-D solution z_c lies in Theorem B's class at n_c ≥ n₀, and agrees with the
computed solution there; so the computed branch is Theorem B's, whose ω converges to the zero of S₁. In the new
reading R-conv replaces R-S and the class is T3's ball. "Closed" below is *closes* for T1 to T3 and means nothing else.

| link | old meaning | closed now? | for which D | by what |
|---|---|---|---|---|
| L1 | A(∞): the untruncated S₁ has one simple zero in a box containing ω∞ | R-conv: yes. R-S: no | D = ∞ | T1: one zero of F, within 2.56×10⁻¹¹ (ρ = 37/1024) of the center, with \|1 − X′F′\| ≤ Z < 1, so F′ is invertible and the zero is simple once the last component of F has removed the shift of θ. R-S is A(∞) with gap (b) (P5 conditional) |
| L2 | Theorem B for the solvers' equations, every harmonic, with an explicit n₀ | for the class of T3: yes. For B's statements (characterization, converse, rate): no | single D: 200, 300, 500, 1000, 2231; every real D ≥ 200 (n ≥ 198) | T2, T3, T5 and the boxes of `A_all.md` 7. Not covered: D < 200 |
| L3 | n₀ ≤ n_c for a D_c that a solver reaches | closed for the boxes' n₀ = 198 | the ladder records of `I1098-mac-a` hold states from D = 250 to 32000 and beyond, so 2231 to 10⁴ are stored | T3. For B's own n₀ (e^{62.5}) still open |
| L4 | a certified solution z_c of the full equations at D_c | yes | 200, 300, 500, 1000, 2231 (this run, r = 3.07×10⁻¹²), every real D ≥ 200 | T2, T3, section 7. "Certified" read as *closes* |
| L5 | z_c lies in Theorem B's uniqueness class at n_c | open | none | Section 7: the first row agrees to 2.6×10⁻¹³, the rows j ≥ 1 are not data, and the class of B is another class (A2d) |
| L6 | Theorem B's solutions form one branch in n | yes for the T3 branch, which the boxes of `A_all.md` 7 join | every real D ≥ 200 and D = ∞ | Proposition C1 |
| L7 | Braaksma's theorem | not used by T1 to T3 | | needed only for R-S (section 3) |

**Corollary C in the new reading** (*conditional* on the status of T3; and L5): the certified family has a limit
Δ(∞) = 1.6438937451253575 ± 2.6×10⁻¹³ as D → ∞ (C1), the 15 rows of `hp/data/delta_all.csv` with D > 2002 agree with
the box's enclosure of Δ(D) to 2.7×10⁻¹⁸ (`nk_box_compare.py`, in `A_all.md` 7), and at D = 2231 the stored state's
ω and first row agree with the certified center (section 7). The identification of "the computed solution at D" with
"the zero of F near x̄(e)" is L5, a comparison of digits.

**#89.** The text of #89 and its "Done when" are not in the repository, and I cannot read GitHub's issues. The task that
was given for its first step says the aim is "a computer-assisted existence proof of the self-similar critical solution
at one finite D" (not in the repository; t5 should check it against the issue). If that is the "Done when": it is **met
in the sense of L4** by T2 (D = 200 to 1000) and the single-D run at D = 2231 (this note), for the exact equations with
every harmonic, in the class of T3, with *closes* for *certified*; for "critical" in the sense of one growing mode it is
met from D = 1114 up, and it is **not met** for "the computed solution", which is L5. The count at D = ∞ is
`A_all_modes.md` (reviewed in `A_all_modes_review.md`). The count at finite D is `A_all_modes_box.md` (reviewed in
`A_all_modes_box_review.md` and `A_all_modes_box2_review.md`): exactly one growing physical mode for every D ≥ 1114,
*certified*. Below D 1114 it is not certified.

## 7. Are the computed solutions the certified ones?

**Data.** The independent full solver (`hp/`) is in the raw-data repository, folder `I1098-mac-a/ladder_records/` (the
runs of #1098 on the Mac). States at D = 1000, 2231, 2828, 3214, 4000, 10000 (`release_ls_h*_D*.0000.npz`), each form S
with M = 48 harmonics, 8 octo-double parts, with meta: freeze 25 (kfreeze), held [27, 29, 31]. D = 2231 is above 2002.
The folder holds the equations' solutions as `direct_s.jsonl` records too; I used the states.

**The extraction.** `center_from_state.py` reads Y(0, ·) and ω from the state's p1, c0 and Δ with numpy and mpmath
(the kernel `hpkernel` is not installed here and `center_dd.py` needs it). The series at the center has m₁ = −p₁
(`hp/src/model.rs`, `centre_series`), so y₁ = 2p₁ and the first row needs no series. The clock conversion
(c = c₀(τ) at the center to c(0, θ) = 1) is `center_dd.py`'s, ported line for line. *Planted test*
(`--selftest`): a known Y(0, ·) seen through a planted clock, with the origin of θ moved by 0.37 as well, is recovered
to 4×10⁻²⁷; with the origin of θ left as it comes (`--mutate=nogauge`) it fails; without the clock
(`--mutate=noclock`) it fails. `center_compare.py` then reads the output as it reads `center_dd.py`'s. At D = 1000
`center_compare.py` against a 23-harmonic `conv.py` state (its last Newton step is 2×10⁻¹¹) gives 6.2×10⁻¹³ over all
harmonics to 95 and 1.5×10⁻¹³ to harmonic 21 (`center_ball.py`), where the review's `center_dd.py` found 4.8×10⁻¹⁴ to
harmonic 21 and |Δω| of 2.5×10⁻¹⁴ (mine: 1.3×10⁻¹³). The same order and not the same number: the float64 center is
the limit on both, so this does not show that the two extractions agree beyond 10⁻¹³.

**The center.** `nk_point.py st_27_46_2231.npz 2231 60 31 --Jc=130 --Mc=71 --M2=101 --save=…` (the start is a `conv.py`
state at M = 27). It ran 625 s and 4.4 GB and **closes** (exit 0): R = 6.79×10⁻¹³, Z = 0.5572, C = 3.16×10⁸, r =
3.07×10⁻¹², Δ = 1.64853856654 ± 3.96×10⁻¹², so the radius of uniqueness by Lemma 2 is (1 − Z)/C = 1.40×10⁻⁹. The log:
`[625 s] CLOSES: D 2231 J 60 M 31 rho 41/1024: one solution within 3.1e-12 of the centre`. The file written by `--save`
is the center. The run is a repeat of the D = 1000 and 2000 rows of `nk_runs.csv` at a D that has a stored state. The ±
is r = 2R/(1 − Z), the radius `nk_point.py` uses in Lemma 2 (the zero is the only one in that ball), a rigorous
enclosure only if the certificate is.

**The comparison** (`center_ball.py`, exit 0), norm = Σ|ΔY_(0,μ)| over both signs of μ plus |Δω|:

| quantity | value |
|---|---|
| Δ, solver | 1.64853856653737, inside the enclosure 1.64853856654 ± 3.96×10⁻¹² |
| \|ω_solver − ω_center\| | 8.5×10⁻¹⁸ |
| \|ω_solver − ω of the box polynomial at this D\| | 1.6×10⁻¹⁸ (the box's radius is 6.14×10⁻¹³) |
| 2 Σ\|ΔY_(0,μ)\|, μ ≤ 9, 15, 19 | 1.2×10⁻¹⁷, 1.2×10⁻¹⁷, 1.7×10⁻¹⁶ |
| the same, μ ≤ 21, 25, all | 5.2×10⁻¹⁵, 2.6×10⁻¹³, 2.6×10⁻¹³ |
| j = 0 distance (sum plus \|Δω\|) against r = 3.07×10⁻¹² | 2.56×10⁻¹³ = 0.083 r = 1.8×10⁻⁴ of the uniqueness radius |

Beyond harmonic 19 the extracted first row degrades: the ratio of consecutive coefficients is 0.05764 + 0.00421i in
the center up to harmonic 51, and in the solver's row it leaves that value at the step 17 → 19 and has the other sign
at 21 → 23. In the stored state p1 has no harmonic above 23 (every harmonic from 25 on is below 10⁻⁴⁸), which is the
frozen layout of `hp/src/model.rs` (p1 pinned in the high harmonics). So the solver's Y(0, ·) is cut where the true
coefficients are 6×10⁻¹⁴ (μ = 23) and 4×10⁻¹⁵ (μ = 25), and the clock conversion spreads the cut over the harmonics
below it. The 2.6×10⁻¹³ is that cut as I read it (I did not test the reading, for example by moving the freeze). The
center's own mass above harmonic 25 is 4.4×10⁻¹⁶. Below harmonic 19 the agreement is 10⁻¹⁶ to 10⁻¹⁸.

**Must-fail controls** (`center_ball.py`, all exit 1): the center's ω moved by 10⁻⁹ (`--mutate=shift`); a center at a
neighboring D, 2230 and 2232 (`conv.py` states): j = 0 distance 6.81×10⁻⁶ against r = 3.07×10⁻¹² (2×10⁶ r), with
|Δω| = 4.8×10⁻⁶; a center at the next rung, D = 2828: 3.2×10⁻³.

**What is proved and what is a comparison.**

| claim | status |
|---|---|
| F at D = 2231 has exactly one zero within 3.07×10⁻¹² of the saved center, and only one within 1.40×10⁻⁹ | *closes* (Lemma 2, `nk_point.py`); the second part uses C(r)·((r₂ − r)/(r₂ − r_u))², and the log gives r₂ = 0.93, so C grows by 3×10⁻⁹ in relative size and the radius is 1.40×10⁻⁹ to 8 digits. `nk_point.py` was not run at r_u |
| a solution of the exact equations with convergent series, real Y, within that radius of the center in ‖·‖ is that zero | follows from the first (Lemma 2) |
| the stored state's ω equals the zero's to 10⁻¹⁷ | comparison of digits: it is 8.5×10⁻¹⁸ from the center, which is within r of the zero |
| the first row of the stored state is near the zero's | comparison of digits: 2.6×10⁻¹³ from the center's first row, which is within r = 3.07×10⁻¹² of the zero's (Lemma 2), so within 3.3×10⁻¹² of the zero's. The margin to the uniqueness radius is 1.4×10⁻⁹ |
| the rows j ≥ 1 of the stored state | **not data**. The forward recursion (conv.py's, float64) turns the first-row difference 2.6×10⁻¹³ into 1.6×10⁻⁷ at j = 3, 5.4×10⁻³ at j = 6 and 46 at j = 9; the center's own first row, recursed in float64, differs from its own rows by 9×10⁻¹⁴ at j = 3 (rounding alone) |
| "the stored solution lies in the ball" | **not proved**. It needs the rows j ≥ 1 of an exact solution near the stored one, that is an a posteriori bound for the solver's solution, which does not exist in the repository |

**How far the stored digits go in j.** `center_ball.py --rows=12` makes the rows j ≥ 1 from the stored first row and ω
by `conv.py`'s forward recursion (float64) and takes the sum over μ of |difference|·ρ^j against the center's own rows.
The columns are the three readings: the solver's whole first row, its harmonics up to 19 with the center's above
(`--splice=19`), and up to 15 (`--splice=15`). The last column is the float64 recursion's own noise (the center's first
row recursed against its own rows).

| j | whole row | μ ≤ 19 | μ ≤ 15 | float64 noise |
|---|---|---|---|---|
| 0 | 2.56×10⁻¹³ | 1.6×10⁻¹⁶ | 3.6×10⁻¹⁸ | 0 |
| 1 | 3.97×10⁻¹¹ | 1.7×10⁻¹⁴ | 8.4×10⁻¹⁸ | 4.8×10⁻¹⁶ |
| 2 | 3.08×10⁻⁹ | 8.9×10⁻¹³ | 2.6×10⁻¹⁶ | 1.5×10⁻¹⁵ |
| 3 | 1.61×10⁻⁷ | 3.1×10⁻¹¹ | 5.7×10⁻¹⁵ | 9.0×10⁻¹⁴ |
| 4 | 6.30×10⁻⁶ | 8.5×10⁻¹⁰ | 9.8×10⁻¹⁴ | 5.0×10⁻¹² |
| 5 | 2.00×10⁻⁴ | 1.9×10⁻⁸ | 1.4×10⁻¹² | 2.2×10⁻¹⁰ |
| 7 | 1.24×10⁻¹ | 5.6×10⁻⁶ | 1.8×10⁻¹⁰ | 2.3×10⁻⁷ |
| 8 | 2.52 | 8.1×10⁻⁵ | 1.7×10⁻⁹ | 6.3×10⁻⁶ |

The sum over j of a column stays below the uniqueness radius 1.4×10⁻⁹ to j = 1 (whole row), j = 4 (μ ≤ 19) and j = 7 (μ
≤ 15). Past that the difference of a nonzero first row grows without a bound, so the formal series of stored data is
never in the ball, and the question "is the stored solution in the ball" has no answer from data. (The noise column
compares one recursion with the center's stored rows. The other columns compare two recursions whose rounding is nearly
the same and cancels, which is why they can lie below it.) The growth is about tenfold per power for the resolved
harmonics, as the review of the spacetime note says (A_all_spacetime_review.md 6(c)), and about 85 per power for the
cut, which sits at harmonic 23. What can be stated is the first-row comparison, with the uniqueness radius as margin
(5000 times the first-row distance), under the premise that the stored solution approximates an exact solution of the
equations in X.

**Other rungs.** D = 2828, 3214, 4000, 10000: single-D centers from `nk_point.py --centre=1` (float64, 80 s each, J 50,
M 27, no certificate), and the box polynomial for ω. Only D = 2231 has a closing certificate here, so for the others
the distances are not compared with a radius.

| D | \|Δω\| to the single-D center | \|Δω\| to the box polynomial | 2 Σ\|ΔY_(0,μ)\|, μ ≤ 19 | all μ |
|---|---|---|---|---|
| 2231 | 8.5×10⁻¹⁸ | 1.6×10⁻¹⁸ | 1.7×10⁻¹⁶ | 2.6×10⁻¹³ |
| 2828 | 8.8×10⁻¹⁵ | 6.2×10⁻¹⁸ | 2.2×10⁻¹⁵ | 2.3×10⁻¹³ |
| 3214 | 8.8×10⁻¹⁶ | 5.7×10⁻¹⁸ | 3.2×10⁻¹⁵ | 3.3×10⁻¹³ |
| 4000 | 2.4×10⁻¹⁶ | 3.2×10⁻¹⁹ | 3.2×10⁻¹⁶ | 1.9×10⁻¹³ |
| 10000 | 2.1×10⁻¹⁵ | 4.9×10⁻¹⁹ | 1.8×10⁻¹⁵ | 2.2×10⁻¹³ |

The box polynomial's ω is the better center: the single-D float64 centers are off by 10⁻¹⁵ to 10⁻¹⁴ in ω. The solver's
ω is within 6×10⁻¹⁸ of the polynomial at every rung, against the box radius 6.14×10⁻¹³.

**To ask t5 for.** A center file of the box (the polynomial x̄(e) of `nk_box.py`, `poly.json` and `X.npy`) would let
every D of the ladder be compared with the box's own center, and not with a single-D one. `data/nk_box1.json` holds ω
only.

## 8. Not done

- `A_all.md` and its companions are reviewed since; the table at the top of [A_all.md](../proof/A_all.md) names each
  review.
- No certificate at the other ladder D (the run is 10 minutes and 4.4 GB at J 60, M 31).
- `nk_point.py` at the uniqueness radius (only the relative change of C, 3×10⁻⁹, is computed above), and the box at ρ′
  for Proposition C3.
- No comparison of the solver's fields at x = 0.3 to 0.7 with the certified fields (the solver's series is the same
  recursion, and its nodes after the first come from integrating it).
- The two arguments of section 3 are not written to the standard of a proof.

## 9. Commands

From `solver/inner_conv/`, with `~/venv/bin/python`, in a scratch folder for the outputs. RAW is a clone of the raw-data
repository made with `git clone --filter=blob:none --no-checkout https://github.com/nmoinvaz/choptuik-large-d-raw`, with
`git sparse-checkout set I1098-mac-a/ladder_records/D2231` and a checkout of it. The state's key in the JSON is
`D2231/release_ls_h25_D2231.0000`.

| command | exit |
|---|---|
| `box_rate.py data/nk_box1.json` | 0 |
| the same with `--mutate=slope` | 1 |
| `center_from_state.py --selftest` | 0 |
| `center_from_state.py --selftest --mutate=nogauge`, and `--mutate=noclock` | 1 each |
| `center_from_state.py solver_D2231.json RAW/I1098-mac-a/ladder_records/D2231/release_ls_h25_D2231.0000.npz` | 0 |
| `conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz` | 0 |
| `conv.py go inf17.npz 17:46:0.05:2231,17:46:0.05:2828 --out=st`, then `conv.py go st_17_46_2231.npz 27:46:0.05:2231 --out=st` | 0 |
| `conv.py go st_27_46_2231.npz 27:46:0.05:2232,27:46:0.05:2230 --out=stn` | 0 |
| `nk_point.py st_27_46_2231.npz 2231 60 31 --Jc=130 --Mc=71 --M2=101 --save=nk_full2231.json` (625 s, 4.4 GB) | 0 (CLOSES) |
| `center_ball.py solver_D2231.json D2231/release_ls_h25_D2231.0000 nk_full2231.json --r=3.07e-12 --box=data/nk_box1.json` | 0 |
| the same with `--mutate=shift`; with `stn_27_46_2230.npz`, `stn_27_46_2232.npz` or `st_27_46_2828.npz` instead of the center | 1 each |
| `conv.py check`, `conv_mp.py check` | 0, 0 |
| `map_rows.py` (from the root: `python3 solver/inner_conv/map_rows.py`) | 0 |
| `map_rows.py --mutate=drop` | 1 |

`map_rows.py` counts the rows of section 2 and checks the numbers quoted in the Verdict.
