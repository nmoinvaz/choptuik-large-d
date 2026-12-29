# Report #1326: do the tones of the averaged background meet at finite D?

Machine dh610-fedora, branch wip/i1326-fintones, from 2026-12-29 06:55 UTC to 08:45 UTC. Raw folder:
choptuik-large-d-raw2 `I1326-fintones-dh610/` (commit d9e504a). Note: notes/MODE_TONES_FINITE_D.md. All results are numerical evidence.

## Verdict

The averaged pair does not meet at finite D. With c replaced by its echo mean c0 (and its harmonics as a stack) in the
l = 0 test-field equation at finite e, the first pair's sq stops at 0.83, 0.70 and 0.64 (solutions 2, 3, 4 at D 18.06,
24.48, 30.54), while the solved sq crosses 0 at 19.23, 25.70, 32.26 (x 0.375, 0.400, 0.414). The model's front stays 2.
The missing term is a conjecture: the metric variation (the model carries 35-42% of the solved O(e) slope of sq). The 2 x 2
twin block does not give t5's P(h); the high-k curve model has limits (x 0.4: mean 2.24-2.30, sq 0.82-0.84) far from the
brief's 1.733 and 0.030, and its distance to the limit is not 1/k alone (1/k and 1/omega^2 are one fit at fixed x).

## Commits (wip/i1326-fintones, tip c43363864)

15 commits from f1a7ebfa4 to c43363864, `git log origin/main..HEAD` (the middle ones: forecast v1/v2/v3, score, twin,
slopes, forms, merge, high rows and the note). No REPORT_fintones.md commit yet; it is the last one.

## Commands (from solver/newmath unless noted; exit code, decisive line)

| command | rc | decisive line |
|---|---|---|
| `check` | 0 | 12 checks PASS (e = 0 reproduces the table to 3e-7; float/arb 5e-10; stored high row 4e-10) |
| `check --mutate=` c1, half, shift, sign, ecoef, e0, twin, chain, arbe, omega | 1 each | fails 6, 5, 3, 2, 2, 2, 1, 1, 1, 1 of 12 (checks/check_summary.txt) |
| `forecast`, `score`, `twin`, `twin_dots`, `slopes`, `forms` | 0 | CSVs of the note; logs in the raw folder |
| `high` float k 6-10, `high --arb=1` k 12-20 (4 runs) | 0 | k 20 x 0.1 mean 2.1856, sq 1.4057, dJ8 0 |
| `merge` | 0 | 24 rows with dJ8 below 1e-4; fits written |
| root: check_csv_makers, make_doc_index write/check, wrap_prose --since origin/main, proof_status_lint, check_links | 0 | all pass |
| solver/proof: check_la_sites | 0 | 0 left |

## Not done

- k 50 and 100 (arb cost grows as J^3; k 20 took 37 min). Fits use k 6-16 (x 0.3, 0.4) and 6-20 (x 0.1); x 0.2 and 0.35 only to k 10 and 8.
- The term-by-term split of the missing e terms (`ablate` at J 30, M 15 does not converge the tones).
- Solved rows of solution 5 below D 104.6 and of solution 6 are not scored (no solved rows, or not converged in J).
- t5's near-line P(h) (h 0.17-0.3) cannot be tested: the model's h stays above 0.78, and those rows are not in my files.
- Solutions 5-6 at low D in J 120 are not converged: forecast CSV only.

## Wrong or odd in the notes and inputs

- The brief's "x 0.43, k/(D-2) = 0.147" does not match rho = x/(4(1-x)) (0.189).
- cone_law_J.csv has no x for most chain states.
- The first forecast CSV had a tone-selection fault found after scoring; v2 and v3 were made after seeing scores, so the forecast is not blind.
- The curve's c0 grows 0.1-0.4 per dot faster than a state's, so the high rows are a model, not the solved solutions.

## Proposed findings row

numerical evidence, #1326: the frozen-metric averaged pair (l = 0 test field, echo-mean c0, finite e) does not meet: sq stays 0.64-0.83 at the solved meetings; front stays 2; metric variation conjectured missing; curve-model limits at x 0.4 are sq 0.82-0.84 and mean 2.24-2.30.

## Proposed issue comment

The averaged equation at finite e (test-field l = 0 with the echo mean c0, harmonics as a stack) goes to the published one at e = 0 (checked to 3e-7). At finite D its first pair does not meet: sq is 0.83, 0.70, 0.64 where the solved pair of solutions 2, 3, 4 has become real (D 18.06, 24.48, 30.54). The front stays exactly 2; the solved front falls to 1.56, 1.45, 1.39. The model carries 35-42% of the solved O(e) slope of sq. The twin block does not give P(h). The curve model at k 6-20 has limits far from the extrapolated ones, and 1/k and 1/omega^2 coincide at fixed x. Note and CSVs: branch wip/i1326-fintones; raw I1326-fintones-dh610.
