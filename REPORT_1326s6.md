# Report 1326s6: the sixth echoing solution over D (#1326)

## Verdict

There is a grid row at 20 values of D from 45 to 519, but the grid is not the way to get this solution's values.
Its high harmonics are tied, and against the center series of wip/i1326-six (every harmonic free) it is off:

| rows | grid minus series |
| --- | --- |
| 48 points, D 63 to 120 | at most 2.2e-6 |
| 32 points, D 82 to 519 | at most 1.1e-5 |
| 32 points, D 45 to 58 | 3e-5 to 1.6e-3 |
| D 40 (not a row) | -6.0e-3 |

The rows' own checks did not show this: at D 92 they gave 8.9e-7 where the distance is 1.0e-5. The error column now
takes the distance from the series where that is larger. Source: hp/data/points_1326s6_series.csv.

The task's starting goal of D 74 to 1291 and below D 46 was not reached on the grid. t5 ended it: above, another
runner solves by the series; the low end, the series has D 40 and 42 directly.

## Commits (wip/i1326-s6-all, base origin/main 25ad750de)

59e6f0038, 3a013e2e9, b1674af58 (cherry-pick of 62a89a791, t5's order), cadf60357, 288db3234, 79c2740ea,
ce90a8c29, dc3d6580f, 63f62b517, b9c2d5104, 03bbf5b57, 0c3a5ae3f, and this report.

## Commands

Run from hp/. The table command and its --also list are in the docstring of sixth_walk.py.

| command | exit | decisive line |
| --- | --- | --- |
| fourth_solution_low.py table ... --csv | 0 | 20 rows, PASS |
| table ... --check | 0 | 20 rows, PASS |
| table ... --check --mutate=bump --bump=1e-2 | 1 | out of line: D 105 is -6.6e-03 from its neighbours |
| table ... --check --mutate=bump | 1 | points_1326s6.csv differs from the rows rebuilt |
| sixth_vs_series.py NODES.csv | 0 | held rows met to 3.7e-14: PASS |
| sixth_vs_series.py NODES.csv --mutate=node | 1 | held rows met to 1.4e-6: FAIL |
| sixth_walk.py ... --mutate=jump | 2 | STOP, Delta is -1.00e+00 from the guess |
| sixth_grid.py ... --mutate=ties (D 63) | 1 | NOT SOLVED |
| sixth_grid.py ... --ks_check=30 (D 63) | 1 | horizon rows move 1.0e-16 |
| fourth_solution_low.py ham ... | 0 | D 120 constraint 4.8e-15 |
| fourth_solution_low.py ham ... --mutate=swap | 1 | largest residual 1.5e-04, FAIL |
| horizon_ks_check.py STATE --kc2=420, every row's state | 0 | center rows move at most 6e-67 |
| horizon_ks_check.py STATE --first-node=0.25 | 1 | center rows move by 1.5e+02 |
| wrap_prose.py --since origin/main | 0 | 0 files gained long prose lines |
| proof_status_lint.py, check_links.py, make_doc_index.py check | 0 | 0 lines, 0 broken, pass |
| solver/proof/check_la_sites.py | 0 | 0 left |
| check_csv_makers.py | 0 | 495 tracked CSVs |

horizon_ks_check.py is from 40f17e2f3 of origin/wip/i1328-fourth-low and ran from a scratch copy.

## Not done

- No row below D 45. D 35 did not solve. D 36.12, 37.32 and 40 solved on 32 points but fail the neighbor check, and
  D 40 is 6.0e-3 from the series. Their states are in the raw folder.
- No row above D 519. No 64-point solve. The 48-point D 40 was stopped unfinished.
- 11 free harmonics did not solve at D 68, 105 and 120; D 82, 92 and 140 were stopped. D 40 with 13 free did not
  converge. The re-tie solves at D 36.12, 40 and 45 were stopped unfinished.
- The batches with 11 free harmonics, the re-tie solves and the series checks had no written forecast.

## Wrong or missing in the notes

- hp/ladder_8up_march74.py's 1.6359223 +- 7e-8 at D 74 is 2.2e-6 from the center series (1.6359201). The march rows
  of D 62 to 72 miss it too (notes/SIX_ALL_D.md on wip/i1326-six).
- ladder_reduce.py takes the tied ratios from the start state. A second solve on the solved state's own quotients
  therefore repeats harmonics 9 and 11 and tests nothing about them. Neither its docstring nor ECHO_LADDER.md says so.
- At |F| <= min(1e-31, 1e-13 / gain) ladder_reduce.py can accept a start before any step, so a check with more free
  harmonics can pass without solving for them (seen at D 140 and 170).

## Proposed findings row

Numerical evidence: grid solves of solution 6 with tied harmonics are off the center series by 6e-3 at D 40, 1.6e-3
at D 47 and 1e-5 at D 82 and 92, up to 11 times their own error estimate. ladder_reduce.py takes its ties from the
start state, so a second solve on a state's own quotients repeats harmonics 9 and 11 and is no check of them.

## Proposed issue comment

Solution 6 on the grid: 20 rows from D 45 to 519 (hp/data/points_1326s6.csv on wip/i1326-s6-all). The tied harmonics
do not fit: against the center series the rows are within 2.2e-6 on 48 points, 1.1e-5 on 32 points from D 82, and
1.6e-3 below D 58. Use the series for values.
