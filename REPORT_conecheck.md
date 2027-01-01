# #1326: stored periods where the light cone's piece was short

**No stored period among the 18 rows was off by more than its stored error.** Six rows move by more than 1e-8, the
largest by 1.85e-7 (solution 6 at D 8.25). None moves by more than 1e-6. The six have new values in
`hp/data/points_log_s4.csv` and `points_log_s6_s11.csv`.

## Commits (wip/i1326-conecheck)

- `33e3c56ae` notes: record the re-solve of stored rows with short cone pieces
- `0e9aeb9db` hp: correct six echoing periods solved with short cone pieces
- `a211ec5d8` notes: limit the cone-point rule to solves with a measured exponent

Raw output: choptuik-large-d-raw2, `I1326-conecheck-macm3`, up to `66663d3b`.

## Table

Steps are the stored period minus the other run's, as in the CSVs. "stored error too small" has 14 rows to judge; the
other 4 had no stored error. The M step ran only for rows that moved by more than 1e-8.

| solution | D | M | cone before | cone | stored period | stored error | new period | new minus stored | step in M | step in points | new error | tail ratio before | after | stored error too small | s | GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 5.62 | 109 | 41 | 90 | 9.436286673533 | none | 9.436286656334 | -1.7e-08 | -1.5e-08 | -9.4e-09 | 4.5e-08 | none | 4e-24 | no error stored | 1893 | 9.9 |
| 4 | 5.75 | 109 | 41 | 90 | 9.123274702073 | none | 9.123274669014 | -3.3e-08 | +3.1e-08 | +2.7e-08 | 9.3e-08 | none | 4e-24 | no error stored | 2554 | 9.3 |
| 4 | 6.6 | 81 | 38 | 90 | 7.481069794262 | 1.4e-06 | 7.481069794263 | +1.9e-12 | none | -2.7e-08 | none | none | 8e-38 | no | 663 | 5.3 |
| 4 | 7 | 81 | 44 | 90 | 6.908310122774 | 1.6e-07 | 6.908310122851 | +7.7e-11 | none | -1.5e-10 | none | none | 2e-34 | no | 562 | 5.5 |
| 4 | 7.5 | 73 | 36 | 90 | 6.321292761727 | 4.5e-08 | 6.321292761628 | -9.9e-11 | none | +8.0e-13 | none | none | 3e-38 | no | 460 | 4.3 |
| 4 | 8 | 65 | 20 | 90 | 5.843296296477 | 9.7e-09 | 5.843296296889 | +4.1e-10 | none | +1.0e-13 | none | none | 4e-41 | no | 472 | 3.4 |
| 4 | 8.5 | 65 | 26 | 90 | 5.447632836344 | 1.4e-08 | 5.447632836320 | -2.4e-11 | none | +0.0e+00 | none | none | 2e-39 | no | 450 | 3.5 |
| 4 | 10 | 57 | 32 | 90 | 4.588931518346 | 2.0e-09 | 4.588931518312 | -3.3e-11 | none | +0.0e+00 | none | none | 2e-37 | no | 309 | 3.0 |
| 4 | 12 | 57 | 28 | 90 | 3.881116805972 | 3.4e-10 | 3.881116805645 | -3.3e-10 | none | +6.6e-12 | none | none | 2e-36 | no | 260 | 3.0 |
| 6 | 8.25 | 137 | 47 | 110 | 7.595979264851 | 4.6e-07 | 7.595979080303 | -1.8e-07 | -3.6e-08 | -3.5e-09 | 1.1e-07 | none | 2e-25 | no | 6425 | 17.4 |
| 6 | 8.5 | 129 | 48 | 110 | 7.293821082644 | 2.3e-07 | 7.293821077095 | -5.5e-09 | none | -6.5e-10 | none | none | 3e-28 | no | 4400 | 15.5 |
| 6 | 8.8 | 113 | 44 | 110 | 6.965464551429 | 1.5e-06 | 6.965464536528 | -1.5e-08 | +1.7e-09 | -1.9e-09 | 5.2e-09 | none | 2e-27 | no | 4254 | 14.2 |
| 6 | 9.1 | 105 | 43 | 106 | 6.669478851222 | 3.6e-07 | 6.669478861289 | +1.0e-08 | +9.7e-10 | +1.0e-09 | 2.9e-09 | none | 5e-26 | no | 3490 | 12.0 |
| 6 | 9.7 | 89 | 39 | 106 | 6.157768183616 | none | 6.157768268221 | +8.5e-08 | -1.5e-08 | -3.8e-09 | 4.6e-08 | none | 2e-27 | no error stored | 1882 | 8.6 |
| 6 | 10.5 | 81 | 37 | 106 | 5.604912256082 | none | 5.604912248022 | -8.1e-09 | none | -4.1e-08 | none | none | 6e-25 | no error stored | 944 | 6.5 |
| 6 | 11 | 81 | 64 | 106 | 5.316800078970 | 1.8e-07 | 5.316800078342 | -6.3e-10 | none | +0.0e+00 | none | none | 6e-21 | no | 1135 | 7.0 |
| 8 | 15.5 | 113 | 77 | 90 | 4.382107916571 | 4.0e-07 | 4.382107917054 | +4.8e-10 | none | -1.6e-12 | none | 1e+01 | 2e-03 | no | 1491 | 9.6 |
| 8 | 16.2 | 105 | 71 | 90 | 4.194853140445 | 1.9e-07 | 4.194853140416 | -2.9e-11 | none | +0.0e+00 | none | 3e+00 | 1e-04 | no | 1043 | 8.5 |

## Commands

| what | command | exit | decisive line |
|---|---|---|---|
| known case, D 8, 84 points | `tool/gate.py r1/known.jsonl ... within` | 0 | 7.9279553589863, +2.69e-9 from stored |
| its control | same with `--mutate=shift` | 1 | FAIL, +1.00e-6 |
| control, 60 points, start 1e-6 off | `tool/gate.py r2/control.jsonl ... differs` | 0 | 7.9279563607864, +1.00e-6 from stored |
| its control | same with `--mutate=shift` | 1 | FAIL, difference 0 |
| rows and steps | `tool/sched.py` | 43 logs end `rc 0` | ALL DONE 04:05 UTC |
| return tests, 1e-7 off | `tool/back.sh` | 0, 0, 0 | see below |
| table and CSV rows | `tool/table.py CODE r2 OUT --write` | 0 | moved by more than 1e-8: 6, 1e-7: 1, 1e-6: 0; too small: 0 of 14 |
| its control | `--mutate=shift` | 1 | 12 FAIL lines |
| cone-point counts | `tool/rule.py` | 0 | 272 records; M points or more gives a ratio below 1 |
| its control | `--mutate=half` | 1 | FAIL in 74 records |

All of `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` and
`write`, `check_la_sites.py`, `check_csv_makers.py` and `check_numbers.py` (3326 of 3326) exit 0. origin/main merges
cleanly into the branch.

Return tests:

| solution, D | start off | back to the stored new period within |
|---|---|---|
| 4, 5.75 | -9.1e-7 | +2.3e-13 |
| 6, 9.7 | -6.2e-7 | -8.9e-16 |
| 8, 16.2 | -4.2e-7 | +0.0 |

Solves ran up to three at once on 6 threads, scheduled for 18 GB in all. The largest peaked at 17.4 GB. No row was left
out. Once, at 21:30 UTC on 31 December, the separate peaks of three solves running together add to 19.2 GB. The log does
not say whether they peaked at the same time.

## Not done, and limits

- The new rows at D 5.62, 8.25, 8.8 and 9.1 have no return test. The old rows at 8.25, 8.8 and 9.1 had a `start_off`,
  and 8.25 and 9.1 a `map_step` (2.9e-11 and -1.8e-15, far below the new errors). The new solves measured neither.
- 12 rows have no M step. Two of them move by more than 1e-8 when the other pieces get 10% more points: 6 at D 10.5
  (4.1e-8, no stored error) and 4 at D 6.6 (2.7e-8, stored error 1.4e-6). 6 at D 10.5 should get an M step.
- `tail ratio before` is `none` in most rows because the stored records do not hold it.

## To fix elsewhere (not touched)

- `solutions_all_D.csv` and `solutions_by_method.csv` still hold the six old periods.
- `solver/cauchy/data/cone_data.csv` rows for 6 at D 9.1 were made at the old period (1.0e-8 from the new one).
- The `missing` column still says "start 1e-5 off" after a return test 1e-7 off: `lacks()` asks for 1e-5.
- Relation R195 is too strong, see below.

## Forecast

49 of 54 calls right. Wrong: 6 at D 8.5, 8.8 and 9.7 at 1e-8, and 4 at D 7 at 1e-8 and 1e-7. Run times were
forecast badly: the known case took 3 times its forecast, and the rows ended 6 h early.
Score in `forecast.md`.

## Proposed findings row

> Numerical evidence: 18 stored periods of solutions 4, 6 and 8, solved again with 90 to 110 points at the light cone
> (20 to 77 before), were none off by more than their stored error. Six moved by 1e-8 to 1.85e-7 and have new values.
> A ratio above 1 at the cone does not by itself make a period wrong.

## Relations

**R195, new wording.**

- relation: "If the last coefficients at the light cone exceed the smallest singular value, the equations may not fix
  the period, and it can stay near its start with no warning. A ratio above 1 does not by itself make it wrong."
- how_well: "solution 6 at D 8: ratio 6e4 keeps a start's 1e-6; ratio 5e4 from the stored state ends 2.7e-9 off. 18
  stored periods solved again with ratios below 3e-3 move at most 1.85e-7. Solution 8 at D 23: ratio below 1 gives
  1e-10, ratio 1.1e6 gives no solution"
- findings: F1229 F1078 and the row above. Status and source unchanged.

**New row.**

| column | value |
|---|---|
| topic | Computation |
| thing_a | points on the light cone's piece of the logarithmic grid |
| thing_b | harmonics M and exponent p |
| relation | For a ratio below 1 the cone's piece needs about 0.3 M points for p below 8 and 0.75 M for p 8 to 25. Above p = 25, 0.8 M is not always enough. |
| kind | law |
| status | numerical evidence |
| valid_for | solves that record `cone_tail`, p measured |
| how_well | 183 solves with p; of 272 in all, the 23 with M points or more all have a ratio below 1 |
| findings | the row above |
| source | notes/LOW_D_MATH.md |

## Proposed issue comment

> No stored period of the rows solved again was off by more than its stored error. Six of 18 move by 1e-8 to 1.85e-7
> and have new values; none moves by more than 1e-6.
>
> | criterion | result |
> |---|---|
> | known case repeats within 1e-8 | +2.69e-9 |
> | control does not settle on it | +1.00e-6 |
> | rows solved with at least 90 points at the cone | 18 of 18, every ratio below 3e-3 |
> | return test at one row of each solution | 3 of 3 |
> | corrected rows in the CSVs | 6 |
>
> Raw output: choptuik-large-d-raw2 `I1326-conecheck-macm3`, `66663d3b`. Recommended: an M step for solution 6 at
> D 10.5; regenerate `solutions_all_D.csv`.

## Scratch

`out-conecheck/dir` holds 55 GB of factor files. Nothing reads them now.
