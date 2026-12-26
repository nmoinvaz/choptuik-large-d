# OLD_ISSUES: which of the six oldest open issues still matter (#363, #364, #366, #1076, #89, #1128)

Written 2026-12-26 by Claude (Anthropic, Sonnet 5.5) for t5, under Nathan Moinvaziri's direction. Not reviewed. A
reading task: nothing was run and nothing is closed. The issues are read to their last comment (2026-12-24). Every
number is quoted from the file or finding named beside it, except those marked (arith). Status words as in
[AGENTS.md](../AGENTS.md).

## Verdicts

| issue | would finishing add something not proved? | domain of the new statement | statement that would change | recommendation |
|---|---|---|---|---|
| #89 | **yes**, below D 150 | all-harmonics solution at one D in 40 to 60: existence, local uniqueness, Δ. Not "inside Theorem B's basin" | main.tex Theorem 1 (Dlow = 200), first bullet of "Limits"; README | rewrite |
| #363 | barely | D = ∞, S₁ as an amplitude series: one zero in a box of radius 10⁻⁴. Selection side only | PROOF.md §4 (A.3), PROOF_QUEUE P5 row | rewrite as a budgeted go/no-go |
| #364 | yes, but little | selection rule (not existence) at finite n, 3-harmonic model, n ≥ e^{102.5} = 10^{44.5} (arith) | README row "Theorem B(M), Corollary C"; PROOF.md §5. None in main.tex | rewrite: B(3) only |
| #366 | **no** | none: no named lever reaches the target at M = 1, and the second way joins different equations | none | close |
| #1076 | **no** | a count of zeros of the 3-harmonic multiplier, *numerical evidence*, one solver | DIRECTION_REVIEW §2.3 only | close |
| #1128 | one sub-question | M = 3, 5 join of two series, D 200 to 1000, *numerical evidence* | notes/FACTORED_FORM_S.md only | rewrite |

"Not proved" is judged against section 0, with each theorem's hypotheses checked against the issue.

## 0. What the all-harmonics line covers, and what it does not

Covered ([A_all.md](../proof/A_all.md), main.tex Theorems 1 to 6):
- One echoing solution of the **exact** equations (every harmonic, no projection) for every real D ≥ 200 and D = ∞,
  unique in a ball (radius 6.14×10⁻¹³ on the first box, 7.11×10⁻¹³ on D 200 to 299.6, F1023). |Δ(D) − Δ∞| ≤
  10.3753/(D−2) + 5.32×10⁻¹³ for D ≥ 2002. Single D at 300 to 10⁵ by two programs (F963), and at 175 and 150 (F1061).
- One growing mode for every D ≥ 1114 (F966, A_all_modes_box.md). A second echoing solution at D = ∞.
- At **D = ∞ only**: the M-harmonic systems for every odd M (Theorem T, T′, A_all_truncation.md), and at fixed M a
  convergent center series exactly when every multiplier vanishes (F973, *conditional* on Braaksma).

Not covered, and each of the six issues falls under one of these:
1. **The M-harmonic model at finite n.** Its D = ∞ period differs from the real one: Δ₁ = 2.115709672 (+4.7×10⁻¹), Δ₃ =
   1.618637988 (−2.5×10⁻²), Δ₅ = 1.645163153 (+1.3×10⁻³) against Δ∞ = 1.643893745 (the truncation table of main.tex).
   The all-harmonics family does not solve the model, and no continuation joins two sets of equations.
2. **The selection rule.** A_all.md has no multiplier. That the zero of S₁ and the convergent-series solution coincide
   at M = ∞ is *numerical evidence* only ([ALL_HARMONICS_MAP.md](ALL_HARMONICS_MAP.md) §3, main.tex "Selects").
3. D < 150 (PROOF_QUEUE P12). 4. Global uniqueness (map §4). 5. Link L5, that the computed solution lies in the
   certified ball: at D 2231 only the first row agrees, to 2.6×10⁻¹³ (map §7).

## 1. #363: a proved type bound for the coefficients of S₁

1. **Asks.** Prove |σ_k| ≤ C a^k/Γ(k+b) beyond the computed orders, the hypothesis (H_T) of P5.
2. **Done.** Given (H₀), (H_σ), (H_T), (H_ω), S₁ has one simple zero in |A − 2.719205325| ≤ 10⁻⁴, |ω/ω∞ − 0.99999999| ≤
   10⁻⁴ (P5_cert.md, reviewed). σ₂₂ exceeds the k ≤ 12 calibration (ratios 1.050, 1.027, 1.003 at the three ω nodes,
   PROOF_QUEUE P5). The bounded-kernel route stops at order 3 (F708, negative). The Cauchy route needs a circle
   |x| = R ≥ 12 with K = 22 (F835). R = 2 and 5 close. R = 12 does not: 0.10 rad is open near arg x = −1.37 (F921) and
   was not bridged (F936). **Left:**
   - Close |x| = 12 or 13 at M = 3: a tuning that passes |S₁| ≳ 10⁵ at arg x = −π/4 and a read of S₁ where it is small
     (P5_scope.md §7.6). One sector is 25 to 35 min, 16 are about 2 h on 4 processes if none stalls; the last gap was
     forecast at 8.5 h (F921).
   - A validated version, about 800 discs at 100 bits or more ("a guess from widths"); the enclosures (H_σ) and (H_ω);
     and the harmonic tail, which "comes back in another form" (§7.6).
3. **Adds.** The issue says "conditional-free". That fails twice. The circle bounds S₁ of a 3-harmonic Galerkin
   truncation, not the σ_k of all harmonics (P5_scope.md §7 intro). And (H_σ) and (H_ω) stay. At best: Theorem A(∞),
   *conditional* on those two. Its box contains the certified center (A 2.7192053326, ω/ω∞ 1.0000000030, map §2.4),
   so the selection side would predict Δ∞ to 4 digits against 18 certified. No new existence, uniqueness, Δ(D) constant
   or mode count, and no proof of "convergent ⇒ S = 0" at M = ∞; the order of limits stays open
   ([B_tail.md](../proof/B_tail.md) §3). It changes PROOF.md §4 (A.3) and the P5 row; main.tex needs at most a sentence.
4. **Recommendation: rewrite** as one budgeted attempt at the |x| = 12 circle, ending in a result or in H_T as a stated
   hypothesis. The payoff is a 10⁻⁴ coincidence, and the issue's own "done when" allows a negative outcome.

## 2. #364: Theorem B(M), M = 3 then 5

1. **Asks.** The finite-n selection theorem for the M-harmonic model: for n ≥ n₀ exactly one p_n near the multiplier's
   zero gives a solution analytic at the light cone.
2. **Done.** B(1): certified for n ≥ e^{62.5}, within e^{41.12}/n of Theorem A's zero, assuming Braaksma (F949). B(3):
   *conditional*, n ≥ e^{102.5}, within e^{77.7}/n (F943). `b3_chain.sh` reruns its 58 links in 23 min on 4 processes
   (F951, [B3_chain.md](../proof/B3_chain.md)). B8(3), Lemma LC(3), J1(3) and the J-arc are certified with second
   readers (F861, F865, F872, F938, F947, F950). **Left for B(3)** (B3_chain.md §1, rows "nobody", "no program", "one
   reader"): H1 Braaksma, cited; A2 and A4 (the factor 10⁶ for η, and M = 1's δ); H9, the antisymmetry of k and Ψ_out;
   H7, (S1)'s n₁ and (N), no program; H8, ℓ̃'s remainder, no derivation; H10, the degree step with its exact constant,
   one reader (ln n₀ 101.55 to 101.65 against 102.5).
   **Left for B(5):** all of it. The estimate of ln n₀ is 89.6, 240.7, 492.8 at M = 1, 3, 5, a fit of a + 16.65 M² to
   2.2% (F799); M = 7 gives about 867 (F801). At M = 135, the least M of Theorem T′, the fit gives 3.0×10⁵ (arith): an
   extrapolation of three points, not a bound.
3. **Adds.** A selection theorem at finite n for a 3-harmonic model, for D above 10^{44.5} (arith). Nothing in section 0
   covers it: the all-harmonics theorem solves other equations (section 0, item 1). It touches no theorem of main.tex
   and cannot reach the all-harmonics selection, since n₀ has no bound uniform in M (gap (b), P6). It changes the
   README row "Theorem B(M), Corollary C" (open) and PROOF.md §5.
4. **Recommendation: rewrite** as B(3) alone, ending in its named hypotheses proved or stated. M = 5 only raises n₀.

## 3. #366: an explicit threshold n₀ reachable by a certified D

1. **Asks.** Lower Theorem B(1)'s n₀ to a D a solver reaches, or join it to a certified solution by continuation.
2. **Done.** n₀ went from e^{89.75} to e^{62.5} (F949, chain E7 at u* = 0.01359556,
   [B1_ustar.md](../proof/B1_ustar.md)). ln n₀ = 1/(2u*) + other terms: 36.78 and 25.72 at E7 (arith). On this chain u*
   cannot pass lemma S's real domain, 0.01366 (B1_ustar.md §0), so the first term stays at 36.60 or more (arith), n
   above 10^{15.9} (arith). The levers of [P7_scope.md](P7_scope.md) §4.2 are "not started", and no note claims a route
   to ln n₀ ≈ 5.5. The lowest certified D is 200, ln 198 = 5.29 (arith).
3. **Adds nothing.** The two aims against section 0:
   - "n₀ below the certified D" holds for the all-harmonics family (every n ≥ 198, so every n ≥ e^{62.5}). But B(1)'s
     class is the 1-harmonic model, with Δ₁ = 2.116 against 1.644 at D = ∞, and the family is not in it.
   - "Continuation from the certified D" fails by hypothesis, not by cost: the two sets of equations differ.
   What is left is link L5 for the exact equations, which needs a Theorem B uniform in M: #364's and P6's.
4. **Recommendation: close.** No named lever takes M = 1 to ln n₀ ≈ 5.3, and the second aim joins different equations.

## 4. #1076: the guard-blocked points of the M = 3 count, in extended precision

1. **Asks.** Value #1021's seven guard-blocked M = 3 points with an mpmath inner solve, so the recount leaves no leaf.
2. **Done.** Built 2026-11-22 to 24: `inner_mp.py`, `value_mp.py` with checks and mutations, `argcount.py --m3mp`,
   `zero_mp.py`. Both excited zeros of the box are located (F232) and certified as Theorem A(3) zeros
   ([A_lemmas_M.md](../proof/A_lemmas_M.md) §7.1, #1079). No finding records a recount with 0 leaves. The open part
   moved: the last box (A 3.6623 to 3.9123, ω/ω∞ 0.2065 to 0.3065) has no guard problem. Its NW quarter on the known
   zero's sheet has no zero (F890). The lower half has folds at A 3.70780 and 3.73951 and 9 to 23 roots at the corners,
   and 110 pieces did not close (F904). **Left** (DIRECTION_REVIEW §2.3): SW and SE through their folds, NE, the second
   sheet's NW.
3. **Adds nothing to a theorem.** The count is of zeros of the 3-harmonic multiplier, *numerical evidence*, one inner
   solver. Its only named use is evidence for global uniqueness (L5), and it cannot serve: of the excited M = 3 zeros
   tried at M ≥ 5, none is shown to persist (DIRECTION_REVIEW §2.3; [EXCITED_ZEROS_M3.md](EXCITED_ZEROS_M3.md)). The
   zero known to persist to M = 9 is the second solution's (3.7706, 1.1286, series_second.md), certified at D = ∞ by
   A_all.md §8. Other all-harmonics solutions are sought with `nk_point.py`.
4. **Recommendation: close.** The guard fix is done, and the box left is a fold problem of a truncation no theorem uses.

## 5. #89: a certified finite-D solution at one D in 40 to 60

1. **Asks.** A computer-assisted existence proof at one D (say 40 to 60): a reviewed enclosure of the solution and of Δ
   containing our double-double value, inside the basin of Theorem B's construction.
2. **Done.** For the exact equations: every real D ≥ 200, with two programs and reviews (F1023); D 175 and 150 one by
   one, reviewed (F1061); 224 stored solver values at D 200 to 299.6 all lie inside the enclosures (main.tex §Checks).
   Below 150 the present space fails: no form of it closes at D 60, and it does not close at D 100 (F986). An explicit
   inverse of the far operator cuts the D 60 defect from 1.09 to 0.135, and the certificate still fails by the
   harmonic cuts (F995). The 3-harmonic form-S truncation at D 50 has one zero in a box of radius 10⁻²⁰⁰ (F843), which
   says nothing about the full equations; a radii polynomial stalls (F848, F858, F866).
   **Left** ([A_FINITE_D_LOW.md](A_FINITE_D_LOW.md) §5):
   - A weighted ℓ² (Hardy space) norm for the far space, "a conjecture about a route": Lemmas 3 to 8 derived again, the
     quadratic remainder and near columns open. It is the one route the note finds to D 40 to 60.
   - Or 120 powers and a centre with M ≥ 45: the symbol then closes from about D 85 (untested; not D 40 to 60).
   - Cost data: float64 forecast at D 100, 1.27 GB and 27 min; certificate at D 2231, 625 s and 4.4 GB; D 140 and 130
     need about 100 and 116 powers (F1061). Then a second program and a review, as D 175 and 150 had.
3. **Adds.** New: existence, local uniqueness and a Δ enclosure below D 150, where the papers have only D = 4
   (Reiterer–Trubowitz), 150 and 175. It changes Theorem 1's Dlow and the first bullet of "Limits" in main.tex. Not
   obtainable this way: "inside Theorem B's basin", which is link L5. ALL_HARMONICS_MAP.md §6 reads the issue's "done
   when" as met "in the sense of L4". That holds at D 200 to 1000, not at D 40 to 60.
4. **Recommendation: rewrite** as "certify the all-harmonics solution at one D at most 100, then at most 60", dropping
   Theorem B's basin. Only the range is still open, and L5 belongs to #364.

## 6. #1128: a D-uniform estimate from form S

1. **Asks.** Whether form S (slaved metric, factored horizon) yields a proof estimate uniform in D, in four questions.
2. **Done.** Q1: the slaving solve has ‖L⁻¹‖₂ ≤ 1/(n−1+q_min) (F815), reviewed (F820). Q2: the selection block's inverse
   is 10³⁰ to 10⁴⁰ (notes/SLAVING_REVIEW.md), so a radii polynomial needs ‖F‖ below about 10⁻⁸⁰, against 1.5×10⁻¹⁹
   stored at D 250. Q3, Q4: F994, F820. A join with A₀ alone cannot fix Δ (F831). With the horizon band kept, σ_min
   falls like n⁻³ (M = 3, D 30 to 1000), not derived (F837, F850). The M = 5 join converges at 26 D (F882). The
   projected join tends to Theorem A(M)'s zero at M = 3 and 5, within 6.4×10⁻⁶ from D ≥ 200 (F917). Its weak block does
   not tend to A(M)'s Jacobian (F941), and the 256-bit Stokes derivative does not make the comparison pass (F956).
   **Left:** the outer factor W, blocks at D above 500 with a resolved gap (the join gives none at 700 and 1000), M = 5
   uniqueness, and σ ≥ c n⁻³ with the pole taken out. Then a proof, with no estimate.
3. **Adds.** The issue's aim, a D-uniform radii-polynomial bound, is met for D ≥ 200 by the box (Theorem 1, analytic in
   1/n, Chebyshev nodes), in the all-harmonics space and without form S. What no theorem gives is a finite-D
   *selection* statement: that the finite-D M = 3 or 5 solution is the one Theorem A(M)'s zero selects, at D near 10³
   rather than n ≥ e^{102.5}. Domain: M ≤ 8, D ≥ 200, *numerical evidence* at best. No statement in the papers changes.
4. **Recommendation: rewrite** as the one question left, "does the weak block, with W computed, tend to D_k's rows at
   M = 3 for D 500 to 1000?", and post Q1 to Q4's answers. Two attempts (F941, F956) failed.

## 7. The three most valuable next steps

| rank | step | needs | why this rank |
|---|---|---|---|
| 1 | #89 rewritten: the all-harmonics certificate at one D ≤ 100, then ≤ 60 | the Hardy-ℓ² far norm and Lemmas 3 to 8 again; a new far-space code with a second program and a review; float64 forecast at D 100 is 1.27 GB and 27 min; certificate cost unknown | the only item that moves a theorem's domain (Dlow = 200) into the range of the solver data |
| 2 | #364 rewritten: B(3) with its open hypotheses (A2, A4, H7 to H10) proved or stated | by-hand proofs for H7 to H10 and A2, A4, then readers; `b3_chain.sh` is 23 min on 4 processes | bounded work, and the only rigorous selection statement beyond M = 1. Value is limited by the model and by n₀ = e^{102.5} |
| 3 | #363 as a budgeted go/no-go on the \|x\| = 12 circle | a tuning that passes \|S₁\| ≳ 10⁵ at arg x = −π/4 and a read of S₁ where small; hours per sector, 4 processes | it decides whether H_T is a theorem in reach. Later attempts ended in walls (F921, F936), so cap it |

## 8. Stale or wrong in the notes (reported, not fixed)

- ALL_HARMONICS_MAP.md §6 says #89's text is not in the repository and reads its "done when" as met. The issue asks for
  one D in 40 to 60 and Theorem B's basin: neither is met.
- PROOF_QUEUE P7 row says B(3) is "scoped (2026-12-18)"; B3_chain.md has it *conditional* at ln n₀ = 102.5 (F943, F951).
- PROOF_QUEUE P5 row stops at order 3 for #363 and has none of the circle work (F835 to F936). B3_chain.md §1 lists no
  reader of `jarc_cert.py` (H5), and F950 reports a second one.
- #1128's body still says "Not started. No machine and no helper assigned"; its comments show twelve findings.
