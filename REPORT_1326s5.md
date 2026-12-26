# REPORT: fifth echoing solution below D 45 (#1326, #1328), t4k on dh170

**Verdict.** Partial, stopped by t5 at 01:55 UTC. The fifth was walked from D 49 to D 33.25 on 32 points (24 rows, Δ(33.25) =
2.1760964754); every row is "preliminary", none is a table value. No 48-point value below D 46 converged. The 32-point grid
error is 3.3e-6 at D 46 and about 6.3e-5 at D 38 (the unconverged 48-point solve), so the rows serve as a control for the
all-harmonics-free center series, not as results.

Branch `wip/i1326-fifth-low`, tip is the commit that adds `REPORT_1326s5.md`. Raw folder `I1326-fifth-dh170`. Started 16:09 UTC 25 Dec.

## Commits
| commit | what |
|---|---|
| f12fe8691 | `fourth_low_walk.py --sol` |
| 903434f63 | `fourth_solution_low.py --sol` |
| 07c80ba16 | `--grade` and `--center` (center_move column) in `fourth_solution_low.py` |
| e548baa6a, c82243d80 | `fifth_solution_low.csv`, `notes/FIFTH_SOLUTION_LOW.md` (52 lines), notes index |

## Commands, exit codes
| command | exit | decisive line |
|---|---|---|
| `fourth_solution_low.py table RAW --sol=5 --grade=preliminary --bar=1e-6 --center=ks_all.jsonl` | 0 | 24 rows, PASS |
| same with `--mutate=bump` | 1 | out of line: Gundlach D 40.5 is +1.0e-06 from its neighbours |
| `horizon_ks_check.py STATE --kc2=420`, 25 states | 0 each | horizon move at most 7.3e-40, center move at most 1.2e-66 (bound 1e-24) |
| same with `--first-node 0.25` (control) | 1 | center rows move by 8.0 |
| `sixth_grid.py` on stored D 46 | 0 | change 3.8e-33, 347 s at 2 threads |
| same with `--mutate ties` | 1 | NOT SOLVED: the iteration fails |
| `wrap_prose.py --since origin/main` | 0 | 0 of 264 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 53 results in the reference |
| `check_links.py` | 0 | 2314 links checked, 0 broken |
| `make_doc_index.py check` / `write` | 0 / 0 | check: pass |
| `check_csv_makers.py` | 0 | 494 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 3081 sites, all exempt |

## Walk (32 points, ladder_reduce held approach, kf 13, kc 330, ks 500, first node 0.15, last node 0.7)
D 49 to 33.25 in 24 points, 400 to 1700 s each. Stops: D 40.5 (miss 1.4e-7 over floor 1e-7), D 34.5 (miss 5.6e-7 over 5e-7:
two states 0.0625 apart gave weights of size 80, so the 1e-8 seed scatter alone is 8e-7). Both were scatter, not jumps. Fixes: floor
5e-7, then only states 0.5 or more apart and floor 2e-6.

## 48 points
- Lifts by `ladder_reduce` stalled (kf 13) or took over 5900 s (kf 5) and returned the 32-point Δ.
- `sixth_grid.py` reproduces stored D 46; from the resampled 32-point D 46 state it stalled at Δ 1.9025124400, |F| 8e-7, 4.7e-7 from stored (85 steps).
- D 38 the same way: Δ 2.0511903128, |F| 6.7e-17, still moving 7e-8 between outer steps; stopped on t5's call. Not in the CSV.

## What is not done
No 48-point rows below D 46, no error column, nothing below D 33.25, last node 0.8 not tested, the second D 38 try not finished.
Forecast F6 to F8 in `forecast.md` are scored only in part (F8 scored; F6, F7 scored by the walk's stops above).

## Anything wrong in the notes
Nothing found. The 32-to-48 grid effect grows from 3.3e-6 (D 46) to 6.3e-5 (D 38); it is quoted in the note as one unconverged value.

## Proposed findings row
`2026-12-26,dh170,"#1326 fifth: 32-point walk D 49 to 33.25 done, preliminary; 48-point lifts below D 46 did not converge, D 38 unconverged -6.3e-5 from the 32-point row; superseded by the all-harmonics-free center series. Numerical evidence."`

## Proposed issue comment
The fifth was walked on 32 points from D 49 to 33.25 (24 rows, hp/data/fifth_solution_low.csv, grade preliminary, center series check in a column). The 32-point rows sit 3.3e-6 (D 46) to about 6.3e-5 (D 38, unconverged 48-point solve) above the 48-point values, so they are a control for the all-harmonics-free center series, not results. Note: notes/FIFTH_SOLUTION_LOW.md, raw folder I1326-fifth-dh170.
