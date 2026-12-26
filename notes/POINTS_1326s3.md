# The third echoing solution below D 14 (#1326)

**Verdict.** DRAFT.

`hp/data/points_1326s3.csv` has the rows, written by `hp/fourth_solution_low.py table RAW/I1326-1326s3 --records=jsonl
--solution=3` from the raw-data folder `I1326-1326s3`. All values are in Gundlach's form, numerical evidence, no bound.
The RT form is not solved.

## 1. Method

- Newton slides along kf + 1 weak directions, so each D is solved by `hp/ladder_reduce.py --approach=held`, which holds
  them and then closes them one continuation step at a time. From a predicted start plain Newton fails.
- p1's harmonics above 11 (`--tail=11`) are tied by one fixed set of quotients (`--quot`, `runs/wq32n08/quot.json`).
  The walk is on 32 points with kf 13. The checks are kf 15 with `--tail=13`, and 48 points.
- The last node is 0.8. `ladder_reduce.py walk` averages states node by node without checking that their nodes match:
  a mix of 0.7 and 0.8 gave a start with |F| 0.5.

## 2. What the accuracy rests on

p1's tail decides the error below D 14. At D 13:

| points, kf, p1 harmonics above the tail's start | Delta |
|---|---|
| 48, 21, held at zero | 3.2123366388 |
| 32, 13, fixed quotients | 3.2123350450 |
| 32, 15, fixed quotients | 3.2123344946 |
| 32, 21, held at zero | 3.2126998 |
| 32, 17, held at zero | 3.2129853 |
| 32, 13, quotients read from the walk's own start | 3.2123537680 |

So a 32-point solve with a zero tail gives no row. A row graded `walk` in the CSV has no check of its own: its error is
the difference between 32 and 48 points at the nearest D that has both. `preliminary` has one of the two checks, `value`
both. The errors are sizes, not bounds.

**Center series.** The check of `hp/horizon_ks_check.py --kc2` (commit 40f17e2f3, branch `wip/i1328-fourth-low`) is run
on every row's state, and a state that fails gives no row. Two failed at first node 0.1 and were solved again at 0.07:

| D, points | center rows move | Delta at 0.07 less Delta at 0.1 |
|---|---|---|
| 13, 48 | 4.6e-20 | +6e-20 |
| 14.2032, 64 | 2.5e-10 | -9.7e-11 |

**Last node.** 0.7 to 0.8 moved Delta by +2.9e-8 at D 14.2032 (48 points) and +4.1e-7 at D 13.8282 (32 points).

## 3. Not done, and why

- **RT form.** `rtshoot newton` from the 48-point state at D 14.2032, on 64 points of t, reached |F| 1.4e-7. It then
  dropped 16 to 39 weak directions a step and Delta wandered from 3.032572 to 3.032554. The mapped start has harmonics
  to 18 only, over a floor of 4e-6.
- **96 points.** Not run: 64 points at D 14.2032 is 4.5e-8 above 48, under the row's kf error of 2.1e-7.

## 4. Differences from earlier results

- `notes/THIRD_SOLUTION_LOW.md` (branch `merge/i1326-third-14`) gives D 16.5157 as 2.77310348 ± 3.4e-7. Here 48 points
  give 2.7731043228 with kf 23, and at kf 13 reproduce 2.77310348. The difference, 8.4e-7, is kf's.
- At D 14.2032 its kf 13 value, 3.032569377749, is 1.36e-6 below 3.0325707361, inside its quoted 6.7e-6.
