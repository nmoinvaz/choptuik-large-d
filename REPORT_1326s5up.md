# REPORT: solution 5 on 48 points (#1326), t4b, dh370-fedora, ended 2026-12-26 about 02:00 UTC

## Verdict
Four 48-point rows, all graded "tied tail" (high harmonics of p1 tied to the state's own quotients, not every harmonic
free), so none counts as solved under the new rule. The table of record is the series solver's. The rows serve as
checks:

| D | kf | Delta | error (kf 5 to 9 change, a size, no bound) |
|---|---|---|---|
| 45 | 9 | 1.9180441161992292123 | 5.1e-9 |
| 46 | 5 | 1.9025119658770705854 | none (one stage) |
| 47 | 9 | 1.8876756059356513449 | 4.9e-9 |
| 74 | 9 | 1.6431440706271613958 | 2.4e-9 |

Center check (`horizon_ks_check.py --kc2=420`, ks 500 and 650, kc 330 and 420, bound 1e-24): moved 0.0 at all four,
exit 0. The series solver's D 74 value is 1.643144249 (M 33), 1.8e-7 above the 48-point kf 9 value. Rows were not
accepted under the brief's rule: kf 13 was not reached at any D, so "two more freed harmonics move Delta by less than
the error" is untested.

## Commits (branch wip/i1326-s5-up, tip f29fee117, pushed)
0c530a304 points_walk; 0e8f99f6a fourth_solution_low points (now unused by the table); 12afe0241 note draft with the
sixth_grid test; f29fee117 points_1326s5up_csv, hp/data/points_1326s5up.csv, notes/POINTS_1326s5up.md and indexes.
Raw: I1326-1326s5up, commit f1000b97d.

## Commands and exits
| command | exit | decisive line |
|---|---|---|
| points_1326s5up_csv.py RAW --csv=data/points_1326s5up.csv | 0 | 4 rows, PASS |
| same with --check=data/points_1326s5up.csv | 0 | 4 rows, PASS |
| same with --check --mutate=bump | 1 | out of line: D 46.0 is +1.0e-03 from the other rows |
| horizon_ks_check.py D 46, D 47, D 74, D 45 states | 0 each | ok true, moved 0.0 |
| wrap_prose.py --since origin/main | 0 | 0 of 264 files gained prose lines over 120 |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 2313 links checked, 0 broken |
| make_doc_index.py write, then check | 0 | check: pass (before write: exit 1, stale) |
| check_csv_makers.py (--mutate=plant) | 0 (1) | 494 tracked CSVs |
| solver/proof/check_la_sites.py | 0 | 3081 sites, 0 left |

sixth_grid.py on solution 5: null check solved (3.8e-33), `--mutate=ties` exit 1 (not solved), five other starts fail
(note).

## Not done
- kf 13 at every D; D 47 never had a passed walk row (its cap ended it in the kf 13 stage).
- D 63, 68, 105, 120, 140, 200, 250 and everything above D 74; the D = infinity limit; crossings with solutions 1 to
  4.
- Last node 0.8 at any D; 64-point check; `--shift=1e-4` check; constraint column (no ham.json); seconds column.
- series_to_grid.py compare at D 250 (the grid solve was stopped by t5's order).
- Raw push every 6 h: first push came at the end, not at 6 h.

## Wrong in earlier messages and notes
- My 20:52 and 23:45 reports gave D 74 kf 5 as 1.6431440838718 and D 45 kf 5 as about 1.9180522. Those were base-point
  or intermediate values. The kf 5 stage states hold 1.6431440730118 (D 74) and 1.9180441110610 (D 45).
- forecast.md's time paragraph (20 to 60 min a point) was wrong: 5 h a point. Its D 250 section is unscored (run
  stopped).
- fourth_solution_low.py `points` needs passed rows of walk.jsonl; no walk gave one. hp/points_1326s5up_csv.py
  replaces it for this table. points_walk.py's per-D `--cap` covers all stages (D 47 was killed in kf 13 at the
  default 14400 s), and it fails at a D whose own state is in `--states` with mixed grids (D 74 IndexError in
  second_walk.py).
- The table check is coarse: four rows, misses 1.7e-6 and 3.2e-6 against bar 1e-5, dominated by the gap to D 74.

## Proposed findings row (numerical evidence)
4 solution-5 rows on 48 points, tied tail, kf 9: D 45 1.91804411620, D 47 1.88767560594, D 74 1.64314407063 (kf 5 D 46
1.90251196588); kf 5 to 9 steps 2e-9 to 5e-9; center check moved 0.0; D 74 series value differs by 1.8e-7.

## Proposed issue comment
Solution 5 on 48 points (tied tail, not counted as solved): D 45, 46, 47, 74 as in hp/data/points_1326s5up.csv on
wip/i1326-s5-up (f29fee117), raw I1326-1326s5up. kf 5 to 9 steps are 2e-9 to 5e-9; kf 13 not reached. The center check
moved 0.0 at each. The series D 74 value is 1.8e-7 from the grid value.
