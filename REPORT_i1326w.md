# #1326 walk2 on dh170 (REPORT_i1326w)

## Verdict

PARTIAL. The control passed. Four points are in the table: solution 7 at D 11.75 (start test not run), solution 8 at D
16.9, solution 9 at D 21 again and solution 11 at D 25 (the last three complete). Solution 10 below D 21 is NOT solved
(three runs did not converge, cause not found). Round 2 (7 at 11.3, 8 at 16.2, 9 at 18.3, 10 at 19.3, 11 at 24) did not
start: dh170 is about three times slower than the Mac mini, and the cap of 9 hours ended the time. Exact commands for it
are in `cmds.md` (copied to the raw folder).

## Commits (branch `wip/i1326-walk2`, the last commit is the copy of this report)

- `c05f2fdfa` data: solution 7 at D 11.75 and solution 8 at D 16.9 solved on dh170 (2 rows)
- `fc0698867` data: solution 9 at D 21 solved again on dh170 with its return test (1 row)
- `b0673edf0` data: solution 11 at D 25 solved on dh170 with its return test (1 row; replaces the earlier row of D 25,
  which had no step in points and no return test)

Raw output: `I1326-walk2-dh170` in choptuik-large-d-raw2. Three early pushes contained `md-107a-site`, `__pycache__` and
series text states by mistake; they were removed in later commits but stay in history (no force push is allowed there).

## Results

| Point | Period | Forecast miss (forecast minus found) | M step | Points step | Return test | Time, peak |
|---|---|---|---|---|---|---|
| control 7 at 12.2 | 5.2183909356845 | against 5.218390946: -1.0e-8 (bound 1e-7: pass) | | | | 1150 s, 7.02 GB |
| 7 at 11.75 | 5.4432030751329 | +5.6e-7 (forecast +3e-7) | -2.9e-7 | +6.0e-13 | not run (start 1.8e-7 off) | 2497 s of solves, 10.64 GB |
| 8 at 16.9 | 4.0275816700721 | -9.1e-7 (forecast -1.5e-6) | +1.0e-9 | -1.0e-9 | returns 5.9e-22, start 4.0e-5 off | 1123 s, 6.54 GB |
| 9 at 21 | 3.4953975150669 | -1.68e-6 (forecast -1.7e-6) | +1.8e-11 | -1.9e-11 | returns 4.1e-16, start 3.5e-5 off | 822 s, 7.63 GB |
| 11 at 25 | 3.2795316698791 | -6.1e-7 | +1.7e-10 | -2.5e-10 | returns 3.8e-11, start 3.3e-5 off, back to +1.0e-12 (stop 1e-11, not the tool's 1e-14) | 576 s, 12.7 GB |
| 10 at 20.2 and 20.8 | not solved | | | | | |

Each miss is the polynomial in ln(D - 3) through the five nearest points above, against the solved period. No miss was
ten times the one before (largest ratio 2.4). The table error of 7 at 11.75 is 8.7e-7, from the miss, not an enclosure.
The period of 9 at 21 is +4.6e-10 from the series row 3.495397514611.

## Commands, exit codes and decisive lines

Run in the worktree `~/Worktrees/choptuik-large-d/wip-i1326-walk2` with `nice -n 10`.

| Command | Exit | Decisive line |
|---|---|---|
| `log_colloc.py rows --mutate=one` (control) | 1 | fires as it must |
| `log_colloc.py rows` | 0 | table rewritten, merged by `mergerows.py` |
| `wrap_prose.py --since origin/main` | 0 | 0 of 352 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 56 results in the reference |
| `check_links.py` | 0 | 3024 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 3215 sites, 0 left |
| `check_csv_makers.py` | 0 | 736 tracked CSVs: 659 named by a script |
| `make_doc_index.py write` | 0 | wrote notes/README.md (170 notes); no file changed |
| `back11.py` (return of 11 at D 25, stop 1e-11) | 0 | from -3.3e-05 off back to 3.2795316698801, +1.0e-12 from the stored, last step 2e-12 |

## Not done

- Solution 10 at D 20.2, 20.8 and every point below: three runs failed. One state to D 20.2 (9 steps, ended at 3.6074
  against forecast 3.8034, 41 min); one state to D 20.8 (4 steps, 3.6729 against 3.7013, 18 min); three states (D 21,
  22, 23, as the note says) to D 20.2: 85 min, 23 factorings, no result, stopped by me. D 22 and D 23 at M 105 solved on
  the way (+1.5e-9 and +2.7e-10 from the series rows); they are not table points.
- Start test (1e-5) of solution 7 at D 11.75.
- Round 2, all five points.
- Solution 9 at D 20.2 is not a point of this walk and was not touched.

## Wrong or missing in the notes

1. The brief said the series states of solution 10 at D 22 and 23 were in no folder. They are in raw2
   `I1326-s1011low-mm5/walk10/states/` (`s10_D22_M89_J1320_a0.048.txt`, `s10_D23_M89_J1140_a0.048.txt`), and those of 11
   at D 24 to 26 in `walk11/states/`.
2. `log_inputs.py back` stops Newton at 1e-14 (`s.newton(X, 20, 1e-14, ...)`). For solution 11 at D 25 the floor is
   about 3e-12, so it runs all 20 iterations at about 520 s: the note's `$TEST back $X --off=1e-5` timed out at 2 h
   (exit 124). With the stop at 1e-11 it takes 45 min. The tool should take `--tol`.
3. `log_colloc.py rows OUT.csv SRC...` rewrites the whole table from the sources given, so adding a row to
   `points_log_s6_s11.csv` needs all earlier sources, or a merge (`mergerows.py` in the out folder does it by (solution,
   D)).
4. The hc link to `nathans-macbook-air-m5-3/t5` returned "not connected" on every try; no message reached t5 until the
   end.
5. A solve of 10 from one state does not converge at 0.8% or 3.5% off the period. The note's three-state start is
   needed. I do not know why the three-state start also failed at D 20.2 (its first M 105 solve showed 1/condition 1e-8
   to 3e-8 in blocks 1 and 2 with a shift of 136 at every factoring).

## Proposed findings row (status: numerical evidence, partial)

#1326 walk2 dh170: control 7@12.2 passes (-1.0e-8); 7@11.75, 8@16.9, 9@21 (again), 11@25 solved, steps below 1e-9 except 7 (-2.9e-7); returns 5.9e-22 (8), 4.1e-16 (9). 10 below D 21 not solved in three runs, cause open. log_inputs back needs --tol (11 times out). Round 2 not run.

## Proposed issue comment

dh170 (6 threads, M 89 to 113) walked solutions 7 to 11 below their lowest D. Control 7 at D 12.2: period 5.2183909357,
-1.0e-8 from 5.218390946. New rows in `hp/data/points_log_s6_s11.csv` (branch wip/i1326-walk2): 7 at 11.75
(5.4432030751), 8 at 16.9 (4.0275816701), 9 at 21 (3.4953975151), 11 at 25 (3.2795316699). Solution 10 at D 20.2 and
20.8 did not converge from one or three states; 7 at 11.3, 8 at 16.2, 9 at 18.3, 10 at 19.3 and 11 at 24 were not run.
Raw: I1326-walk2-dh170 in choptuik-large-d-raw2.
