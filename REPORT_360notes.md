# REPORT: notes corrected on the proofs (#360, #361, #89, #1128)

Branch `wip/i360-notes-true`, base `origin/main` ca016c132. Machine dh610-fedora. Started 2026-12-25 00:42 UTC.

## Verdict

Five commits, all on the edit list, all lints exit 0. Items 1, 2, 5 and 6 are done as asked. Item 3 is done from
the notes themselves, because the diffs it names do not exist: `ALL_HARMONICS_MAP.md` holds no proposed diff and no
P10 to P13 on any branch. Item 4 could not be done as "add to a section", because that section is not on main: I wrote
an addendum instead.

## Commits

| hash | title |
|---|---|
| 4d9d5ca40 | notes: correct P7_scope's n0 to the certified e^62.5 |
| 006770917 | notes: state Braaksma's use and the series link as read |
| b48351188 | notes: record the all-harmonics line as P10 to P13 with its status |
| 21aa01a16 | notes: add the proofs of the mode count and the early collapse work |
| bcfae1113 | notes: correct the Cicortas-Kehle reference, add Bizon 2611.21767 |

The last commit of the branch is `REPORT_360notes.md` (drop it).

## Commands

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 198 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 53 results in the reference |
| `check_links.py` | 0 | 1851 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `make_doc_index.py write` | 0 | wrote notes/README.md (110 notes); git status clean afterwards |
| `check_csv_makers.py` | 0 | 335 tracked CSVs, 280 named by a script |
| `check_la_sites.py` (solver/proof) | 0 | 3081 sites, 0 left, 0 stale exemptions |
| `check_numbers.py --selftest`, base (origin/main) | 0 | 0 items differ; 11m37s |
| `check_numbers.py --selftest`, final tree | 0 | 0 items differ; 13m42s (forecast about 12 min, scored in `forecast.md`) |

`wrap_prose.py --since origin/main` passed here, so the `--since HEAD` fallback was used only between commits.

## Item by item

1. **P7_scope n0.** e^65 and e^89.75 in the live text became e^62.5 (chain E7, the number `check_numbers.py` pins), at
   lines 10, 39, 40, 60, 498, 506; line 21 reads "reach 62.5 (chain E7)". The history of 89.75 in section 4.1 is left.
   Places in README and papers (propose only, not edited):
   - README.md:54 "n = D − 2 ≥ e<sup>65</sup>"; README.md:520 names e<sup>89.75</sup> for the first chain (history).
   - paper/math/main.tex: lines 75-76, 137-138, 167, 1018 (B7 n ≥ e^{89.75}), 1391-1393 (Theorem B(1): n₀ = e^{89.75},
     e^{67.84}/n). Lines 1015-1016, 1020-1021, 1345, 1378-1379 and 1400 hold other certificates' numbers (e^{73.89},
     e^{62}, e^{76.94}).
   - paper/physics/main.tex:645 (e^{89.75}).
   - Also stale, not on my list: `proof/B3_scope.md` 1784-1785 (e⁶⁵·⁴, e⁶⁵·⁷, a forecast), `proof/B_chain.md` §§1, 8
     and 15 (the statement with e^{89.75} stands as history, §§15 to 17 supersede it), and the row "Lemma P and B7" in
     C_selection §13, which now carries both.
2. **B3_borel §7, C_selection §4.1.** Reason and "checked against the paper" replaced by what pp. 517, 523 and 525 say
   (Definition 2 and Theorem 1: singular directions from the eigenvalues of the invertible leading blocks, here ½I of
   size M + 1, no multiplicity condition; level-0 block unrestricted). Braaksma's proof, §§3 to 8, is *not read*. The
   series link at fixed M (converges iff y⁺ ≡ y⁻) is stated as in `A_stokes_link.md`: *proved*, *conditional* on
   Braaksma, Levinson cited. At M = ∞ the link stops. Finding: the sentence "the series converges iff every multiplier
   vanishes" is not verbatim in either file; what was wrong was the stated reason (only the formal series is summed) and
   "checked against the paper", as `A_stokes_link_review.md` says. Also saying "checked against the paper" (not edited):
   `notes/LAYER_B_DOCS.md:14`, `notes/CONSISTENCY_AUDIT.md:1555`.
3. **All-harmonics line.** **Premise false:** `ALL_HARMONICS_MAP.md` (every branch version) has no diffs for PROOF.md,
   PROOF_QUEUE.md or C_selection.md, and no P10 to P13. I wrote the rows myself from the map's NEEDED rows and the
   reviews, and checked each against the notes it cites:
   - P10: certificate with every harmonic, D = ∞ and every real D ≥ 6292/21 = 299.6; second program for every real
     D ≥ 279.8, reviewed (`A_all_box_low_review.md`: three gaps, none changes a number; the J = 72 intervals and the
     three centres were not rerun, 11.2 GB).
   - P11: Theorem T′ from M = 135, reviewed (one text gap; "135 is the method's value" is wrong wording, 123 works with
     the same lemmas). Odd M 41, 43, 47–59, 63–99, 103–133 have no certificate.
   - P12: the second solution at D = ∞ (one program; 8 of 11 faulty copies still close); single D = 300, 1000, 10⁴, 10⁵,
     two programs, reviewed. **The "one gap being closed"** of the review is the cone line (it bounds the center's c,
     not the solution's; the reviewer's bound closes it, *proved* by hand, numbers *numerical evidence*), plus a join
     test blind to distances ≤ 1e-11. Fixes are on `wip/i89-finite-d-close`.
   - P13: mode count *certified* at D = ∞; the count for every D ≥ 2002 is **not closed** (box line Re λ = −0.1 reached
     Im λ = 3.215 of 3.822 at 22:00 UTC 24 Dec; N₁ = 2.6×10¹² is *numerical evidence*, no review).
   PROOF.md gets one paragraph, C_selection a new §13.0 table. The files are on wip branches only, so they appear as code
   spans, not links. `A_all.md` is a different theorem from the old plan (no S₁ in it). I did not read the newest
   `modes-s2/s345/dd` branches' code, only that their `A_all_modes_box.md` still says "Not reviewed".
4. **LIT_REVIEW.** The section "The count of growing modes, by method" is on `wip/i361-convergent`, not on main
   (which has no "by method"), so I added an addendum with the rows. W7 (2509.12435) and W9 (Lanford) are copied from
   that branch's entries and marked "not reread here". Read here: Choptuik 1993, page 1 of the PRL, as an image (a copy
   found by search). Eq. (5) is a′/a + (a² − 1)/(2r) − 2πr(Π² + Φ²) = 0, the Hamiltonian constraint as a first-order
   equation in the areal radius r; Eq. (4) is the slicing condition; the paper never names it "Hamiltonian" and it does
   not cite Bardeen–Piran (refs. [1] to [9] checked). Bardeen–Piran: abstract only, through a search summary (ADS did
   not load). Goldwirth–Piran: not read; what the addendum says (first published numerical study, characteristic
   formulation with Christodoulou's data on an outgoing null hypersurface) is Clark and Pimentel's account in
   2612.11898, which I read. Clark and Pimentel's three papers: recorded as quoted in `SELECTION_PRIOR.md` and L24 on the
   branch.
5. **REF_CHECK, YANG_MILLS_AI, AGENTS.** Cicortas–Kehle, arXiv:2412.09540, is Arch. Ration. Mech. Anal. 250, article
   37 (2026), doi 10.1007/s00205-026-02194-4: confirmed by the Springer, arXiv, INSPIRE and MIT pages as search results
   (pages not opened). Main has no such REF_CHECK row; I added it. Bizoń 2611.21767, "Existence of a third
   self-similar solution of the Yang–Mills equation in high even dimensions" (submitted 16 Nov 2026): abstract only
   via search; added as N6 (no AI stated in what was read). The AGENTS.md sentence now says only the cloud machines lack
   shell web access.
6. **Issue tables.** Below.

## Issue tables ("Done when" against what stands today)

### #360 Certify the M = 7 and M = 9 truncations

Done when: a certified simple zero at M = 7 (then 9) with the M = 5 run's controls and an independent review, or the
obstruction named.

| part | stands today | file |
|---|---|---|
| M = 7 zero certified | Theorem A(7), *certified*, assuming Braaksma | `proof/A_lemmas_M.md`, #360 comments |
| controls | the M = 5 run's controls repeated | `proof/A_lemmas_M.md` |
| independent review at M = 7 | done (F810), a CAPD second integrator confirms | `proof/A7_review.md` |
| M = 9 | nothing certified; the cost is known (384 bits, outer width about 1e-24, about 29 h a box, 32 to 60 h for five) and the boxes are on hold for the series method; *numerical evidence* | `notes/P6_scope.md` 8.8 |
| other zeros | A(3) certified at the 2nd, 3rd and 4th echoing zeros; the coverings are not rerun by a second program | #360 comment of 24 Dec |
| a wrong angle | the one-harmonic branch point is −2.2044, not −2.1198; what uses it is still being traced | `proof/A_certify.md` 12.1 |
| missing for closing | M = 9 certificate, or the obstruction written; t5 may take the all-harmonics route (T′ from M = 135 and the per-M runs to 39) as the account of why M = 9 is not the route | `proof/A_all_truncation2.md` (branch) |

### #361 The harmonic-tail lemma (★)

Done when: a proof (*proved*, or *certified* with the trusted code named), reviewed independently, or a written account
of why the approach fails.

| part | stands today | file |
|---|---|---|
| (★) for all ν | open; not proved | `proof/B_tail_M7.md` 8.4 |
| route 3, tail bound | *certified*, *conditional* on the model, L1 to L5 and Lemma U: to order 1435 and every odd ν ≥ 553 by Lemma Z; reviewed (F924, F927, F930, F932) | `proof/route3_*.md` |
| on an interval of ω | X_ν ≤ T_ν for odd ν ≥ 101 within a relative 7.8×10⁻⁴ of ω₀; second reader agrees; r_max not shown on the interval | `proof/route3_interval.md`, `route3_interval_review.md` |
| a different route | the convergent series, all harmonics at once: *certified* at D = ∞ and D ≥ 279.8, reviewed | `proof/A_all.md` and companions (branch) |
| link to the selection rule | fixed M: converges iff y⁺ ≡ y⁻, *proved*, *conditional* on Braaksma; M = ∞: no link | `proof/A_stokes_link.md` (branch), `notes/ALL_HARMONICS_MAP.md` §3 |
| truncations to the full solution | Theorem T′ from M = 135, reviewed; odd M 41 to 133 uncovered | `proof/A_all_truncation2.md` |
| missing | (★) itself; a statement that the all-harmonics solution is the zero of S at M = ∞; a written decision on whether the all-harmonics line is the "account" | |

### #89 A finite-D critical solution for Corollary C

Done when: a certified enclosure of the solution and of Δ at that D, containing our double-double value, reviewed.

| part | stands today | file |
|---|---|---|
| D 40 to 60 | none: M = 3 problem at D 50 certified to 58 decimals, full equations not covered; no usable uniqueness radius at D 50 (horizon series amplifies an error near order 19 by 10¹⁵) | `notes/FACTORED_FORM_S.md` 13.9 |
| weights | binomial weights remove the factor (10¹⁰, radius estimate 5e-12), *numerical evidence*, tail term exact (F892) | `solver/factored_s/join2_weight.py` |
| range of D | one certificate covers ±1e-5 to ±4e-5; D has to become an unknown | #89 comment of 23 Dec |
| other D | D = 300, 1000, 10⁴, 10⁵ certified by two programs, containing the stored double-double Δ (relative offsets ≤ 1.1e-9 of the radius), reviewed with one gap (the cone line, proved by hand by the reviewer) | `proof/A_finite_D.md`, `A_finite_D_review.md` (branch) |
| basin of Theorem B | not met: D ≥ 279.8 is far from D 40 to 60, and Theorem B(1)'s n₀ = e^{62.5} is not reached at any D here | `notes/P7_scope.md` |
| missing | a certificate at D 40 to 60 or a rewritten target (D = 300 to 10⁵ with a new "Done when"); t5 decides |

### #1128 A D-uniform proof estimate from form S

Four questions, "Done when" is the list.

| question | stands today | file |
|---|---|---|
| 1. ‖L⁻¹‖ ≤ C/(n − 1) | answered, reviewed (F815) | `notes/SLAVING_REVIEW.md` |
| 2. does #89's setup simplify in form S | partly: join of two series; M = 3 conditioning falls like a power of D; M = 5 join converges at 26 values of D from 50 to 500 (F882); join tends to the theorem's zero (F917), *numerical evidence*; the weak block does not tend to Theorem A(M)'s jump Jacobian (F941); fast-mode Stokes derivative D_k computed in 256 bits at M = 3 and 5, the comparison does not pass (F956). No D-uniform radii-polynomial bound | `notes/FACTORED_FORM_S.md` 17, 18 |
| 3. what RT's framework gives versus form S | not answered in a comment | `notes/RT_FORMULATION.md` |
| 4. D-independent reduction at the horizon | not answered | #1126's `FACTORED_FORM_S.md` |
| missing | questions 3 and 4; the outer factor W; the join at D 700 and 1000 with a resolved gap |

## Not done

- No rerun of any certificate; the item 3 text rests on the reviews' stated verdicts.
- The `modes-s2`, `s345` and `dd` branches' computations were not read.
- Bardeen–Piran, Goldwirth–Piran: abstracts not read. W7 and W9: copied from the branch's records.
- README and the papers: only proposals above.
- `notes/LAYER_B_DOCS.md`, `CONSISTENCY_AUDIT.md`, `B_chain.md`, `B3_scope.md`: stale text found, not edited (not on the list).

## Anything wrong in the notes

- The task's premise (diffs and P10 to P13 in the map) does not hold on any branch.
- "Checked against the paper" for Braaksma: wrong in B3_borel, C_selection; still in LAYER_B_DOCS and CONSISTENCY_AUDIT.
- n₀ = e^{65} (P7_scope, README:54) and e^{89.75} (papers, README:520, B_chain statement) against the certified e^{62.5}.
- A_all_truncation2's claim that 135 is the method's value: 123 works with the same lemmas (its own review).
- `A_all_truncation.md` §9.2 and `A_finite_D.md` are marked "not reviewed" in their own text; T′'s note says so though a review exists.
- AGENTS.md said the shell cannot reach websites; it can here (curl fetched PDFs). Some pages (ADS, HUJI) refuse by Cloudflare.

## Proposed findings row (at most 400 characters)

friction: A task named diffs "proposed in ALL_HARMONICS_MAP.md" and entries P10 to P13 that exist on no branch; premise unchecked before the brief. Also the "by method" LIT_REVIEW section named in the task is on a wip branch, not on the base. Rule: name the file's branch and commit in a brief, and check the premise first. Status: numerical evidence (grep over every branch version).

## Proposed issue comment (for t5)

Notes corrected on branch `wip/i360-notes-true` (commits 4d9d5ca40 to bcfae1113): Braaksma's hypotheses stated as read (pp. 517, 523, 525; the proof is not read) and the fixed-M link between the series and the multipliers stated as *proved*, *conditional*; n₀ = e^{62.5} in P7_scope; the all-harmonics results entered as P10 to P13 with their review status. The count of growing modes at every D ≥ 2002 is not closed. Done-when tables for #360, #361, #89 and #1128 are in the report.
