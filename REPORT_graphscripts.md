# #1326 graphscripts: report

All results are computed (numerical evidence); nothing here is proved.

## Verdict

All five statements reproduce from tracked tables through `solver/newmath/center_ringing.py`: `check` exits 0, every `--mutate=` exits 1, `plot --check` passes. Six numbers differ from the quoted ones by more than the last digit; each has a traced cause and its own bar (table in notes/CENTER_RINGING.md), except that the 13 missing points of statement 5 are read from a commit message and not checked point by point. The beat study found no wave of frequency sqrt(n(8 - n)(F^2 - 1)): q = (pi/s)^2/(F^2 - 1) is 1.70 to 1.94 in the first pair at D 3.8 to 5, not 7 to 16.

## Commits (branch wip/i1326-graphscripts, from origin/main)

| Commit | What |
|---|---|
| b0a7468b9 | newmath: the program, its CSV and SVG |
| 24910571f | notes: CENTER_RINGING.md, index rows in SOFTWARE.md and notes/README.md |
| 2a5e26e72 | newmath: the `beat` command and its CSV rows (its body lines are over 72 characters; not amended, as pushed) |
| last | REPORT_graphscripts.md (drop it) |

Raw folder: choptuik-large-d-raw3 `I1326-graphscripts-dh370/` (501518a5e): forecast.md (with scoring), r1, r2 outputs, the course table used.

## Commands (from the worktree, `--table=` the branch table of wip/i1326-course, tip 14f9b7f8d)

| Command | Exit | Decisive line |
|---|---|---|
| `course` | 0 | largest spread 5.9 % (4 lengths after), 1.3 % before |
| `left` | 0 | L 6.881, 5.257, 4.493, 3.815, 3.546; two ok DIFF lines (L at D 4.5; 10 % times at D 6) |
| `part` | 0 | planted fit recovers alpha 2, beta 1 to 1e-9; beta/alpha 0.488, 0.542, 0.479, 0.497 |
| `ring` | 0 | turns and swings match; one turn at D 6, 7 |
| `rate` | 0 | 251 points in this table (quoted 264) |
| `check` | 0 | all five |
| `write`, `plot`, `plot --check` | 0 | 1675 rows; svg equals the CSV's render |
| `beat` | 1 by design | H1, H2, H3 as forecast; H4 at D 4 +5.1 % against bar 5 % |
| `rate --table=/nonexistent` | 2 | input missing |
| mutations `course unit`, `left rate`, `part beta`, `ring sign`, `rate unused`, each alone and through `check` | 1 (all ten) | r2/mutations.txt |
| `beat --mutate=fm` | 1 | planted wave gives 25.7, 28.8, 32 instead of 12 |

Lints from the repo root, all exit 0: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py, make_doc_index.py check, check_csv_makers.py, check_terms.py, solver/proof/check_la_sites.py.

## Differences from the quoted numbers

| Quoted | Here | Cause |
|---|---|---|
| L 5.27 at D 4.5 | 5.257 | the quoted one is the two-point estimator from solutions 4 and 5 (5.274) |
| 10 % apart 1.6 at D 6 | 1.652 | quoted times read between the rows x = 0.2, 0.5, 1, 1.5...; read so, 1.607. This reading is inferred from the quick script's printed rows |
| alpha 2.47 (D 4), 2.06 (D 5) | 2.426, 2.045 with the fitted end | the quick scripts used hand-rounded common ends; with them alpha and beta match (2.467, 2.055, 1.957, 2.097). alpha moves 1.7 % for a 0.003 move of the end, so it is sensitive; beta/alpha much less |
| 264 points in 5 | 251 | commit 26dbfbfc3 of the table drops unsolved states; solution 5 at D 3.4 and solution 6 at D 3.8 have no row. The earlier table is not kept, so the 13 are unverified |
| beat 1.14, 1.58 at D 4.5, 5 | 1.09/1.05, 1.38/1.36 | defined as the time between the first two turns, not the mean spacing |

## Not done

- The 13 missing points of statement 5 are not matched one by one.
- The beat's leading form only was tested; the terms after the dots of the asked formula were not given.
- No derivation for L(D), beta/alpha, the least rate, or the first beat (q near 1.8).

## Wrong or odd in the notes

- The task names `center_course_table.csv`; the branch file is `solver/newmath/center_course.csv`, and a different file of that name exists on main. The program takes `--table=PATH`.
- The merge-batch477 worktree the quick scripts read is gone; the tracked harmonics CSVs gave the quoted numbers, so I take them as the same data.
- The forecast's `--mutate=sign` for the beat could not fire (it leaves spacings and absolute ratios unchanged); `fm` is the control.
- The quoted beat 0.75 / 0.74 to 0.75 at D 4: solution 5 gives 0.784 (solution 6: 0.746).

## Relations

R251 sharpened (course in units of l, least rates); R209 and R080 near. New rows without an id: (a) the time left at a reversal over l is L(D) - a e^(-h/2), L = 6.88, 5.26, 4.49, 3.82, 3.55 at D 4, 4.5, 5, 6, 7; (b) neighbors part like exp(alpha x - beta h), beta/alpha 0.479 to 0.542; (c) the first beat after a reversal has q = (pi/s)^2/(F^2 - 1) near 1.8 at D 3.8 to 5, so no wave sqrt(n(8 - n)(F^2 - 1)); damping ratio of the first swing 0.40 to 0.15 from D 3.8 to 5.

## Proposed findings row

numerical evidence: the center's course around a reversal is one curve in units of l (solutions 3 to 6, D 4); time left L(D) = 6.88 to 3.55 (D 4 to 7); beta/alpha 0.48 to 0.54; first-swing damping 0.40 to 0.15 (D 3.8 to 5); no n(8 - n) wave fits the beat. Program: center_ringing.py, note CENTER_RINGING.md.

## Proposed issue comment

#1326 graphscripts: solver/newmath/center_ringing.py (branch wip/i1326-graphscripts) reproduces the five statements from tracked tables; `check` exits 0 and every `--mutate=` exits 1. Differences from the quoted numbers (L at D 4.5, 10 % time at D 6, alpha at D 4 and 5, 251 against 264 points) have traced causes, listed in notes/CENTER_RINGING.md. The beat has no frequency sqrt(n(8 - n)(F^2 - 1)): q is 1.70 to 1.94 in the first pair at D 3.8 to 5. Raw: choptuik-large-d-raw3 `I1326-graphscripts-dh370/`.
