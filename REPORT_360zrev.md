# REPORT 360zrev: independent review of the simple-zero lemma (#360, P3 and P6)

Machine dh610-fedora, branch `wip/i360-simple-zero-review` (base 25ae09fdd), started 2026-12-24 21:15 UTC, report 00:42
UTC (cap 02:15). Review: `proof/A_simple_zero_review.md` (150 lines). Program:
`solver/inner_conv/simple_zero_review_check.py` (no longdouble).

## Verdict

**The lemma stands, conditional as the note says; no finding is wrong.** Four gaps and six wordings. The verdict line
misses two conditions: H1 for the doubled system, and the identification of the program's cut system with the model of
A_lemmas_M §1 (A_cut_second Lemma M, *proved*, not reviewed; `nk_cut_second_model.py` exit 0). Reviewed M: 1 to 7
(boxes, no H1) and odd M ≥ 261 (Theorem T). Odd M 135 to 259 need T′ reviewed; the first program's runs (1 to 37, 45,
61, 101, 199) and the second's (1 to 25) are unreviewed; **45 odd values (39 to 43, 47 to 59, 63 to 99, 103 to 133) have
neither run nor theorem.**

## Findings (full text and diffs in the review)

| # | rank | finding |
|---|---|---|
| 1 | gap | verdict lacks H1 for the doubled system and the model identification |
| 2 | gap | doubled leading matrix: B maps into and vanishes on the fast block; K0 only at M 1, 3 (mine: M 1 to 21, ≤ 3.0e-69) |
| 3 | gap | Lemma R: "the same A†" at ρ′ (finite block conjugated, same tail); name the inequality and norm |
| 4 | wording | phase: sound; one sentence |
| 5 | wording | the proof does not use the large-order relation; only §8 K2, K3 (about L) do |
| 6 | gap | ‖J⁻¹δJ‖ < 0.1: step ratio 0.41 (M 1), 0.81 (M 3), so noise, not truncation; use ‖J⁻¹E‖ < 1/2 with controls; K5 rows do not reproduce to two digits |
| 7 | wording | K6 ratio 8.7 is inside the box's own radius; nothing wrong |
| 8 | wording | title says multipliers, the proof is about f(u1; a); §11(b) of A_all_truncation needs a pointer |
| 9 | wording | list the 45 uncovered M |
| 10 | wording | simple_zero_check.py dies by ZeroDivisionError on a singular J |

(a) kernel vector at ρ′: sound. (b) doubled system: sound, one sentence short. (c) phase: sound. (d) not needed by the
proof.

## Commits

```
e59cdb719 proof: review A_simple_zero, the multipliers' Jacobian lemma (also SOFTWARE.md file count 84)
1be89c6fa simple_zero_review_check: add leading, Jacobian and coverage checks
```
(plus REPORT_360zrev.md in a last commit of its own)

## Commands and exit codes (from solver/inner_conv, venv-1294, nice 19, one thread)

| command | exit | decisive line |
|---|---|---|
| `simple_zero_check.py --csv=base.csv` | 0 | all criteria passed; M 1 386 s, M 3 1914 s |
| `--mutate=leading` | 1 | M 1 K0 2.0e-3, M 3 K0 5.9e-3 |
| `--mutate=sign` | 1 | K1 9.0 (M 1), 6.6 (M 3); K3, K4 |
| `--mutate=moved` | 1 | K2 two_windows 1.4e-3 (M 1), 8.9 (M 3); K4; K5 Newton step 2.6e-3 |
| `--mutate=column` | 1 | M 3 K6 jump_vs_certified 1.06 |
| `--mutate=deep` | 1 | K5 Newton step 2.0e-5 (M 1), 3.2e-7 (M 3); ‖J⁻¹δJ‖ 3.3, 2.4 |
| `simple_zero_review_check.py --M=1,3,5,7,9` | 0 | R0 ≤ 4.7e-70; R1 planted; R2 note's list equals csv |
| same `--M=11,15,21` | 0 | R0 ≤ 3.0e-69 |
| `--mutate=dc0` (M 1,3,5) | 1 | R0 2.0e-3, 5.9e-3, 1.2e-2 |
| `--vary=v0`, `--vary=dv0` | 0 | R0 unchanged (1.1e-71): not mutations; the forecast of exit 1 was wrong |
| `--mutate=noise` / `singular` / `cover` | 1 / 1 / 1 | Neumann 21.4 / 16.3 / list differs (199 dropped) |
| `--M=1 --real=1,3` | 0 | ratio 0.41, 0.81; Neumann 4.7e-5, 0.096 |
| `--plant=jumpsign --M=1` | 1 | K5 newton_step_of_jump_at_zero (494 s) |
| `--plant=dupcol --M=1` | 1 | ZeroDivisionError: matrix is numerically singular; no criterion fired |
| `nk_cut_second_model.py --M=1,3,5,9` | 0 | same model |
| same `--M=1,3 --mutate=early --product=cY` | 1 | systems 1 and 2 DIFFER at u¹, harmonic −3 |
| `wrap_prose.py --since origin/main` | **1** | `A_all_truncation.md: 1 prose lines over 120, 0 at origin/main`; not mine (base is 290 commits ahead of main); `--since HEAD` exit 0 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 2013 links, 0 broken |
| `make_doc_index.py write`, then `check` | 0 | pass |
| `check_csv_makers.py` | 0 | 362 tracked CSVs (none added) |
| `check_la_sites.py` (solver/proof) | 0 | 3005 sites, 0 left |

The forecast (forecast.md) was scored: K5 rows do not reproduce digit for digit, v0 and dv0 do not fail, the step ratio
is not 4.

## Not done

- No fix to the note or its program (diffs proposed in the review). No check of T′, §9.2 or the second program.
- The K5 jump rows' run-to-run variation (cause unknown: machine, thread count or integrator noise) was not isolated;
  one rerun only.
- H1's hypotheses were read from the note, not from Braaksma's paper.

## Wrong or missing in the notes

- A_simple_zero: verdict conditions (finding 1); K5 table rows to two digits do not reproduce (6); the new criterion's
  threshold was chosen after the numbers.
- A_all_truncation §11 (b) says simplicity does not follow for M > 7; A_simple_zero says it does, given H1.
- A_all_truncation.md has one prose line over 120 characters (breaks `wrap_prose.py --since origin/main` on this base).

## Proposed findings row (<= 400 characters)

F-360zrev,2026-12-24,"*conditional*: A_simple_zero stands (no wrong finding; 4 gaps, 6 wordings); needs H1 for the
doubled system and the cut-model identification in its verdict. Reviewed M: 1-7, odd >= 261; odd 39-43, 47-59, 63-99,
103-133 uncovered. Jump checks are integrator noise (step ratio 0.4, 0.8), Neumann 0.096 at M 3."

## Proposed issue comment (#360)

Independent review of the simple-zero lemma (`proof/A_simple_zero_review.md`, branch `wip/i360-simple-zero-review`): no
step is wrong. Kernel vector at ρ′, the doubled system, the phase and the large-order relation all hold; the proof does
not use the last. The verdict should add H1 for the doubled system and the identification of the program's cut system
with the model. Covered: M 1 to 7 and odd M ≥ 261 (reviewed); odd M 135 to 259 only if T′ passes review; odd M 39 to 43,
47 to 59, 63 to 99 and 103 to 133 are not covered. The new jump criterion should be ‖J⁻¹E‖ < 1/2 with controls, since
the step differences are noise (ratios 0.41 and 0.81).
