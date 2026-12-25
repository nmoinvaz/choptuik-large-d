# The third echoing solution below D 45 (#1326, #1328)

**Verdict.** The third solution continues smoothly from D 45 down to D 14.2 with Delta rising from 1.8716 to 3.0326.
Form S (Gundlach's form, `hp/form_s.py`) with 32 points in tau counts to D 28.1407; RT's equations (`solver/rt/shoot`)
carry it on with 48 and 64 points. Below D 15.2 RT's Delta has an error of about 1e-5 that does not fall with M. The
table is `hp/data/third_solution_low.csv` (made by `hp/third_low_csv.py`), the graph `hp/three_solutions.svg`.

## What was run

- **Form S, M 32, D 45 to 28.14:** `hp/third_low_walk.py` (adaptive step, kfreeze 13, kc 400, ks 504, node layouts in
  [THIRD_SOLUTION_LOW_FORECAST.md](THIRD_SOLUTION_LOW_FORECAST.md)). Higher kfreeze by `hp/ratio_start.py`; counted
  points end at D 28.1407, kf 29.
- **Form S, M 32, D 28.14 to 13.5:** the same walk at kfreeze 13 only. These states start the RT solves; they are not in
  the CSV (kf 13, below the counting rule kf 21).
- **RT, M 48:** each form S state mapped to RT (`solver/rt/rt_shoot_map.py`), then `rtshoot-n newton` with cuts down to
  1e-2. Solved to D 18.0157 (constraint below 1e-5); from D 17.64 the constraint is 1.2e-5 to 3.6e-4 and the stage is
  "NOT done" at D 15.89 and below.
- **RT, M 64:** regrid the M 48 state, `rtshoot-t newton --cut=1e-2`, about 6 min on 3 threads. One M 96 check at D
  15.1407.

## Form S against RT

| D | S M 32 | S M 48 | RT M 48 | RT M 64 | S M 48 - RT, last M |
|---|---|---|---|---|---|
| 24.1407 | 2.30582612739 | 2.30582612449 | 2.30582613134 | | -6.9e-9 |
| 22.1407 | | lift fails, \|F\| 0.35 | 2.39401466909 | 2.39401466908 | |
| 19.6407 | 2.5323888011 | 2.53238895932 | 2.53238879990 | 2.53238878669 | +1.73e-7 |

The two forms move apart as M grows at D 19.64: S rises by 1.6e-7 from M 32 to 48, RT falls by 1.3e-8 from M 48 to 64.
At D 24.14 S moves 2.9e-9 away from RT. RT is the reference from D 25 down; the M 48 lifts of form S stop there
(the kf 21 ratio start has max \|F\| 8.8e-3 at D 24.14).

## RT values

| D | M 48 | M 64 - M 48 | M 64 constraint | left out (M 48 / 64 / 96) |
|---|---|---|---|---|
| 25.1407 | 2.26742594396 | +2.4e-13 | 2.9e-8 | 94 / 128 |
| 19.1407 | 2.56493515618 | -1.8e-9 | 5.2e-7 | 93 / 128 |
| 17.6407 | 2.67520238092 | +4.7e-8 | 1.3e-6 | |
| 16.5157 | 2.77310314467 | +8.4e-8 | 3.0e-6 | |
| 15.1407 | 2.91606474506 (constraint 1.4e-4) | +2.2e-6 | 8.8e-6 | 94 / 127 / 192 |
| 14.2032 | 3.03256090 (not solved, 3.5e-4) | +1.8e-6 | 2.1e-5 | 91 / 127 |

M 96 at D 15.1407 differs from M 64 by +5.6e-11 and has constraint 9.5e-6. The constraint does not fall with M, and
the directions left out by the cut grow with M (91-94, 127-128, 192), so the part of the solution they hold is not
fixed. This is a discrepancy, not an explanation: a residual left-out effect or a near-root would both do.

## Where the RT values stop being exact

At D below 15.2 RT M 64 minus form S M 32 is -5.8e-6 (D 14.20), -1.1e-5 (14.58), +2.4e-6 (14.95), +4.2e-6 (15.14),
-4.4e-7 (15.89). The form S M 32 values lie on a quartic in 1/(D-2) to 1e-7 through the same D, and M 48 moves form S by
9.4e-7 at D 14.20. So the scatter is RT's, of the size of its constraint. A restart of D 15.89 from another M 48 iterate
moves Delta by 1.3e-8; the scatter is not start dependence. M 96 agrees with M 64 only because it is regridded from it.
The CSV error column is therefore the largest distance to any other solve at the same D, not the last change of M.

## Where the walk stops

- Form S M 32: reaches D 13.5 without failure at the time of writing (`walk13j`); the form stops being counted at M 32
  below D 28.14 because M 48 does not lift (D 22.14, 24.14).
- RT: the M 48 solve does not finish below D 16 (constraint 1e-4 and up, 90 directions left out); M 64 finishes at
  constraint 2.1e-5 at D 14.2. The limit is the constraint, not the grid, series or step.

## Forecasts

Scored in [THIRD_SOLUTION_LOW_FORECAST.md](THIRD_SOLUTION_LOW_FORECAST.md). Held: D 14.2032 forecast 3.0325, found
3.0325627; D 15 forecast 2.9324, quartic through the M 64 rows 2.93245; M 64 needed from D 16-17. Missed: the
extrapolating starts, the M 48 ladder at D 24.14, RT against form S M 48 within 1e-7 at D 14.2 (6.7e-6 for M 64).

## Facts for the next run

- `rtshoot-t` is built from the other agent's tip 4d9fae76a with `--features all-sizes`; it lacks b092a87f8 and agrees
  with `rtshoot-n` at M 48 to 1e-26 (D 19.14).
- `rt_shoot_map.py` exits 1 when its ray check is above 1e-11 (D 15.89 and below), though it writes the file.
- A mapped M 32 start does not converge at M 64; regrid a solved M 48 state, or the last iterate of an unsolved one.
- Extrapolating (`predict`) from solved states misses by \|F\| 3e-2.
