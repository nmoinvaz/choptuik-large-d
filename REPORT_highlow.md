# highlow: solutions 12, 15 and 20 at low D (#1326)

## Verdict

**E010 is right and the law is wrong where solution 15 was computed, but only up to x = k/(D - 2) = 0.33** (numerical
evidence). At D 58.79, 53.97, 50.68 and 48, Delta is within 0.01% of E010 and limit_next's law is 0.47% to 0.73% high.
E010 was not fitted on D 50.68 or 48, where it is off by 0.001% and 0.006%. Above x = 0.6, where the two differ by 2.5% and
more, nothing was computed.

**No point counts yet**, so points_log_s15.csv is a header only. M 57 is too few harmonics below D 54.

| D | x | Delta | M, J | last M step | E010 | law above by |
|---:|---:|---:|---|---:|---:|---:|
| 58.7946 | 0.264 | 1.939614392402 | 57, 1700 | none | 1.939802 | 0.475% |
| 53.9674 | 0.289 | 2.045736707772 | 81, 1300 | -5.1e-5 | 2.045737 | 0.566% |
| 50.6788 | 0.308 | 2.131022621806 | 69, 1300 | -1.6e-3 | 2.131008 | 0.646% |
| 48 | 0.326 | 2.210205271729 | 81, 1300 | +5.7e-5 | 2.210328 | 0.729% |

M 81's two values: 2.045736707772 at D 53.97 and 2.210205271729 at D 48.

## Commits (wip/i1326-highlow)

    d62b6c6b1 highlow: tabulate series points against the law and E010
    10e11921c highlow: record solution 15 at D 58.79 and 53.97
    b46dd2bb0 highlow: require a J step and an M step before a point counts
    981e7c4ec highlow: J 1700 barely moves solution 15 at D 48
    2ee31d5e7 highlow: M 69 brings solution 15 at D 48 onto E010
    db003183f highlow: tabulate the change of Delta with the harmonic count
    4fffa4ba7 highlow: record M 81 at D 53.97 and the harmonics rule
    b6309aae1 highlow: M 69 at D 50.68 agrees with E010
    e6ae5eb3b highlow: record M 81 at D 48
    0daf11fc1 highlow: say how far in x the solution 15 points reach

10e11921c calls two points accepted on J agreement alone. b46dd2bb0 withdraws that.
Raw: folder I1326-highlow-mm5 of choptuik-large-d-raw2.

## Commands

From the worktree, R = the raw folder. Full commands are in data/csv_makers.csv.

| command | exit | decisive line |
|---|---:|---|
| highlow_points.py 15 R/walks/*.csv --D=... | 0 | 0 of 4 points count |
| highlow_points.py --harmonics=... R/walks/*.csv R/walks_earlier/*.csv | 0 | 13 changes with M |
| highlow_points.py --selftest | 0 | all planted cases ok |
| highlow_points.py --selftest --mutate=bar | 1 | FAIL planted fails: counts |
| highlow_points.py --selftest --mutate=rate | 1 | counts at 117: 141 |
| check.py (R/run), D 118.216 against itself | 0 | Delta moves by 0.0e+00 |
| check.py, same, --mutate=shift | 1 | Delta moves by 2.0e-06 |
| check.py D 48, J 1300 to 1700 at M 57 | 1 | moves by 4.0e-06 |
| check.py D 53.97, J 1300 to 1700 at M 69 | 0 | moves by 0.0e+00 |
| check.py D 53.97, M 57 to 69 (walk15 checks) | 1 | moves by 8.7e-05 |
| check.py D 53.97, M 69 to 81 | 1 | moves by 5.1e-05 |
| check.py D 50.68, M 57 to 69 | 1 | moves by 1.6e-03 |
| check.py D 48, M 57 to 69 | 1 | moves by 6.5e-03 |
| check.py D 48, M 69 to 81 | 1 | moves by 5.7e-05 |

wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py, make_doc_index.py write and check,
solver/proof/check_la_sites.py and check_csv_makers.py: all exit 0.

## Still running

M 69 J 1300 at D 58.7946 (series/batch5.sh, 2 threads, started 05:02 UTC, about 90 min). It is the only M step that point
lacks. RESUME.md in out-highlow says how to put it into the tables.

## Not done

- Solution 12: no finite-D state exists, and it was not attempted.
- The low-D solver does not take solution 15 over at D 53.97 (cone exponent 59.65; six runs on five grids, none solved).
- The walk stops at D 48. D 43, 39.5 and 34 were not run.
- No start test, returns or residual for series points. J is not stepped above M 69.
- No law of the needed harmonic count against x: the extrapolations (M 177 at D 53.97, M 93 at D 48) contradict each other.

## Things to fix elsewhere (not changed)

- E010's fit data hold solution 15 at D 53.97 as 2.0456165727 (J 1000, suspect=0). J 1300 gives 2.0457000652 at the same
  M 57, and M 81 gives 2.0457367078.
- The task names hp/data/points_log_s9.csv, which is not on main. The columns follow points_log_s6_s11.csv.
- hp/plot_all_solutions.py names 11 solutions, so a point log in hp/data with solution 12 or higher raises IndexError. The
  new CSVs are in solver/inner_conv/data/.
- out-limit/low_dx.py imports from the worktree wip-i1336-rust, and has no harmonic-count check.
- s9_k used about 18 GB, not the 8 GB in the task.
- No running label or started comment was put on the issue (the task said to comment on none).

## Proposed findings row

Numerical evidence: solution 15 at D 48 to 58.79 (k/(D-2) 0.26 to 0.33), series solver: Delta is within 0.01% of E010, and
the law of limit_next is 0.47 to 0.73% high. No point meets 1e-6 in M: M 57 is short by 6.5e-3 at D 48, and M 69 to 81
still moves 6e-5. k/(D-2) above 0.6 is untested.

## Proposed issue comment

Solution 15 was computed at D 58.79, 53.97, 50.68 and 48 (numerical evidence). Delta agrees with formula E010 to 0.01%; the
calculated law is 0.47% to 0.73% high. These reach only k/(D - 2) = 0.33, so the range above 0.6, where the two differ most,
is still untested. 57 harmonics are too few below D 54, and no point meets 10⁻⁶ in the harmonic count yet. Solution 12 was
not attempted.
