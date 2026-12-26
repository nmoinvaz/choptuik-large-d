# 1326s3: the third echoing solution below D 14 (win2)

## Verdict

Partly done. Solution 3 has 12 rows in Gundlach's form from D 16.5157 down to 10.5, numerical evidence. One row
(D 14.2032) has both checks, four have one, and seven are 32-point walk values with a borrowed error of 1.5e-6 to
3.1e-6. D 3 was not reached. The RT form was not solved. The walk was ended at D 10 on t5's order, to free cores.

Started 2026-12-25 16:32 UTC, report written 2026-12-26 04:11 UTC.

## Rows

| D | Delta | error | M | grade |
|---|---|---|---|---|
| 16.5157 | 2.773104323 | 3.4e-8 | 48 | preliminary |
| 14.2032 | 3.032570736 | 2.1e-7 | 64 | value |
| 14.0157 | 3.058128583 | 3.1e-6 | 48 | preliminary |
| 14 | 3.060305733 | 3.1e-6 | 32 | walk |
| 13.8282 | 3.084525646 | 3.1e-6 | 32 | walk |
| 13.5 | 3.132883880 | 3.1e-6 | 32 | walk |
| 13 | 3.212336639 | 1.5e-6 | 48 | preliminary |
| 12.5 | 3.299700420 | 1.5e-6 | 32 | walk |
| 12 | 3.396244136 | 1.5e-6 | 32 | preliminary |
| 11.5 | 3.503508037 | 1.5e-6 | 32 | walk |
| 11 | 3.623409139 | 1.5e-6 | 32 | walk |
| 10.5 | 3.758336713 | 1.5e-6 | 32 | walk |

## 48-point values against the series

`scripts/compare_series.py` in raw, against `hp/data/points_series_low.csv` of `wip/i1326-low-cone` (337c5430f).
Only D 16.5157 has a 48-point value of mine and a series value. The other common D are on 32 points.

| D | points | kf | grid minus series | row's error | series' error |
|---|---|---|---|---|---|
| 16.5157 | 48 | 23 | +8.3e-9 | 3.4e-8 | 8.5e-10 |
| 13.8282 | 32 | 13 | -4.1e-7 | 3.1e-6 | 3.4e-9 |
| 12 | 32 | 15 | -1.8e-6 | 1.5e-6 | 1.2e-8 |

At D 12 the difference is over my row's error: that error is a size from kf alone. My 48-point values at D 14.2032,
14.0157 and 13 have no series value at the same D.

## Commits

Branch `wip/i1326-s3-low`, from origin/main 25ad750de. The report commit is last.

```
ac6a1363a hp: take form S's center and Delta columns in quad above M 48   (cherry-pick of 62a89a791)
00030d3c3 lowD: add third_s3.py, the third solution below D 14 by damped Newton
848cffd1a lowD: take third_s3's quad columns only when asked
e5b3b4751 lowD: record Delta's first-order change under longer series
1eb0648f6 lowD: take at least one step before a solve counts as ended
5352261fd lowD: put third_s3's last node at 0.8
b3f73e585 lowD: take ladder_solve's step cap in third_s3, add its RT driver
8b53a70c1 lowD: read ladder_reduce's records in the table's --records=jsonl
f94060e18 lowD: add third_s3_lift.py, a walk state solved on a finer grid
151999b13 lowD: give the command that writes points_1326s3.csv
253f804fa lowD: let a walk row borrow the larger gap beside it in points_1326s3
aa4111831 lowD: keep 32-point solves with a zero tail out of points_1326s3
4c44857fb lowD: leave a check folder's seconds blank in points_1326s3
6a860aa7d lowD: give points_1326s3 rows only to states that pass the center check
2fc94c21b lowD: add the third solution's points from D 16.5157 to 12.5
b5b5ad173 notes: record what the third solution's accuracy below D 14 rests on
ac80791a1 lowD: add the third solution's points at D 14, 12 and 11.5
9215b29a7 lowD: take only ties built on c5/c3 into points_1326s3
20c8372a0 lowD: redo the third solution's points to D 11 with ties on c5/c3
5c3c42feb lowD: add the third solution's point at D 10.5
63078a51a lowD: accept a third_s3 step only when |F| is at the tolerance
2a0a46671 notes: give the third solution's points below D 14 and their limits
c495280c3 notes: index the note on the third solution below D 14
```

Raw: folder `I1326-1326s3`, tip c97d6d35b. RT start states in `states_for_rt/` (a348f5276, D 14.2032 to 11).

## Commands and exit codes

Table commands run from `hp/`, with `T = fourth_solution_low.py table RAW/I1326-1326s3 --records=jsonl --solution=3`.

| command | exit | decisive line |
|---|---|---|
| `T --csv=data/points_1326s3.csv` | 0 | `12 rows, PASS` |
| `T --check=data/points_1326s3.csv` | 0 | `12 rows, PASS` |
| `T --mutate=bump` | 1 | rows out of line with their neighbors |
| `third_s3.py ... --D=13 --tol=1e-30 --it=3 --mutate=sign` | 1 | `NOT SOLVED \|F\| 1.0e-19` |
| the same, `--mutate=none` | 0 | `SOLVED \|F\| 2.7e-38` |
| `compare_series.py ROWS SERIES` | 0 | the table above |
| `horizon_ks_check.py` on D 13 M 48, node 0.1 | 1 | center rows move 4.6e-20 |
| `horizon_ks_check.py` on D 14.2032 M 64, node 0.1 | 1 | center rows move 2.5e-10 |
| `wrap_prose.py --since origin/main` | 0 | |
| `proof_status_lint.py` | 0 | `0 lines listed` |
| `check_links.py` | 0 | `0 broken` |
| `make_doc_index.py check` | 0 | |
| `check_csv_makers.py` | 0 | |
| `solver/proof/check_la_sites.py` | 0 | `0 left` |

`third_s3_rt.py --mutate=coef` was not run: the script gave no solved state.

## Not done

- D below 10.5, and so D 10, 8, 7, 6, 5, 4, 3.5, 3.1, 3.05, 3.01. D 10 was in progress when the walk was ended.
- The RT form. `rtshoot newton` from D 14.2032 reached |F| 1.4e-7 on 64 points of t, then Delta wandered from 3.032572
  to 3.032554 with 16 to 39 directions dropped. The mapped start had harmonics to 18 only, over a floor of 4e-6.
- 96 points.
- The 48-point checks at D 12 and 14 and the kf 15 check at D 11, ended unfinished.
- Steps 2 and 3 of the task in RT variables: taken over elsewhere (dh370, and the series).

## Things found wrong

1. A tie built on a high ratio keeps the start state's value. With `ladder_reduce.py --tail=11`, c11/c9 of the start
   was up to 25% off the solution's, and two starts at D 11.5 gave Delta 1.6e-5 apart. With `--tail=5 --quot=` they
   agree to 1e-9. Other solves that tie on a ratio above c5/c3 should be checked from a second start.
2. `ladder_reduce.py walk` averages states node by node without checking that their nodes match. A mix of last nodes
   0.7 and 0.8 gave a start with |F| 0.5, and the walk went to Delta 4.19.
3. The center series at x = 0.1 had not converged at D 13 (48 points) and D 14.2032 (64 points). At D 11 a walk from
   0.1 started with |F| 1e40.
4. `notes/THIRD_SOLUTION_LOW.md` (`merge/i1326-third-14`) quotes D 16.5157 as 2.77310348 ± 3.4e-7. That is the kf 13
   value; kf 23 gives 2.7731043228, 8.4e-7 more.
5. My `third_s3.py` reported "solved" after any tiny step, so its sign control passed. Fixed in 63078a51a. Every
   recorded solve had |F| at or below its tolerance.
6. On a 32-point grid, p1's harmonics held at zero put Delta off by up to 6e-4 at D 13.

## Proposed findings row (numerical evidence)

Numerical evidence (#1326): solution 3 on the grid, 12 D from 16.5157 to 10.5, e.g. D 14.2032 3.0325707(2), D 12
3.396244(2), D 10.5 3.758337(2). Below D 14 the tail of p1 decides the error: a tie built on c11/c9 keeps the start's
value and moves Delta by 2e-5; built on c5/c3, two starts agree to 1e-9. notes/POINTS_1326s3.md

## Proposed issue comment

Solution 3 on the grid now has rows from D 16.5157 down to D 10.5 (`hp/data/points_1326s3.csv`,
`notes/POINTS_1326s3.md`). All are numerical evidence.

| scenario | expected behavior |
|---|---|
| D 14.2032 | 3.0325707, error 2e-7, two kf and two grids |
| D 13 to 10.5 | errors 1.5e-6 to 3.1e-6; most rows are 32-point walk values |
| against the series at D 16.5157, 13.8282, 12 | agrees to 8e-9, 4e-7 and 2e-6 |
| a tied p1 tail | build it on c5/c3 (`--tail=5`), or Delta depends on the start state |
| D below 10.5, RT form | not solved on the grid |
