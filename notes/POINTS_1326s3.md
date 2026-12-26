# The third echoing solution below D 14 (#1326)

**Verdict.** DRAFT.

Rows: `hp/data/points_1326s3.csv`, written by `hp/fourth_solution_low.py table RAW/I1326-1326s3 --records=jsonl
--solution=3` (raw-data folder `I1326-1326s3`). All are in Gundlach's form, numerical evidence; errors are sizes.

## 1. Method

- Plain Newton slides along kf + 1 weak directions, so each D is solved by `hp/ladder_reduce.py --approach=held`.
- p1's harmonics above kf, to 23, are tied (`--tail=5 --quot=`, ratios from c5/c3 and the quotients of
  `runs/wq32/quot.json`). The walk is on 32 points with kf 13; the checks are kf 15 and 48 points.
- The last node is 0.8. The first is 0.1 down to D 12 and 0.07 from D 11.5 down.
- `ladder_reduce.py walk` averages states node by node without checking that their nodes match.

## 2. What the accuracy rests on

A solve keeps the tie ratios of its start state, and harmonics from 7 up lie partly in the weak directions:

| solve | Delta |
|---|---|
| D 11.5, two starts, tie on c11/c9 | 3.503497495 and 3.503513166 |
| D 11.5, two starts, tie on c5/c3 | 3.503508036 and 3.503508037 |
| D 13, 48 points, kf 21, zero above | 3.2123366388 |
| D 13, 32 points, kf 13, tied on c5/c3 | 3.2123351023 |
| D 13, 32 points, kf 21 or 17, zero above | 3.2126998 or 3.2129853 |

So a 32-point solve with a zero tail, or a tie above c5/c3, gives no row. Grade `value` has two kf and a second grid,
`preliminary` one of them, `walk` neither: its error is borrowed from the nearest D that has one.

**Center series.** Each row's state passes `horizon_ks_check.py --kc2` (40f17e2f3 of `wip/i1328-fourth-low`). Two
failed at first node 0.1: D 13 on 48 points (4.6e-20) and D 14.2032 on 64 (2.5e-10). At 0.07 their Delta moved by
+6e-20 and -9.7e-11. At D 11 a walk from 0.1 started with |F| 1e40.
**Last node.** 0.7 to 0.8 moved Delta by +2.9e-8 at D 14.2032 on 48 points.

## 3. Not done

- **RT form.** `rtshoot newton` from D 14.2032 reached |F| 1.4e-7 on 64 points of t; then Delta wandered from 3.032572
  to 3.032554 with 16 to 39 directions dropped. The mapped start had harmonics to 18 only, over a floor of 4e-6.
- **96 points**: not run.

## 4. Differences from `notes/THIRD_SOLUTION_LOW.md` (`merge/i1326-third-14`)

- D 16.5157: it gives 2.77310348 ± 3.4e-7 (kf 13, reproduced here). kf 23 gives 2.7731043228, 8.4e-7 more.
- D 14.2032: its kf 13 value 3.032569377749 is 1.36e-6 below 3.0325707361, inside its quoted 6.7e-6.
