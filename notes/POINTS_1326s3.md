# The third echoing solution below D 14 (#1326)

**Verdict.** 12 rows from D 16.5157 down to 10.5, numerical evidence: one with both checks, four with one, and seven
32-point walk values with a borrowed error of 1.5e-6 to 3.1e-6. D 3 is not reached and the RT form is not solved.
Rows: `hp/data/points_1326s3.csv`, written by `hp/fourth_solution_low.py table RAW/I1326-1326s3 --records=jsonl
--solution=3`. All are in Gundlach's form; errors are sizes, not bounds.

## Method
- Plain Newton slides along kf + 1 weak directions, so each D is solved by `hp/ladder_reduce.py --approach=held`.
- p1's harmonics above kf, to 23, are tied (`--tail=5 --quot=`, from c5/c3 and `runs/wq32/quot.json`). The walk is on 32
  points with kf 13; the checks are kf 15 and 48 points. `walk` averages states without checking that their nodes match.
- The last node is 0.8. The first is 0.1, or 0.07 at D 11.5 and below and in two re-solves.

## What the accuracy rests on
A solve keeps the tie ratios of its start state, and harmonics from 7 up lie partly in the weak directions.

| solve | Delta |
|---|---|
| D 11.5, two starts, tie on c11/c9 | 3.503497495 and 3.503513166 |
| D 11.5, two starts, tie on c5/c3 | 3.503508036 and 3.503508037 |
| D 13, 48 points, kf 21, zero above | 3.2123366388 |
| D 13, 32 points, kf 13, tied on c5/c3 | 3.2123351023 |
| D 13, 32 points, kf 21 or 17, zero above | 3.2126998 or 3.2129853 |

- Each row's state passes `horizon_ks_check.py --kc2` (40f17e2f3). D 13 on 48 points and D 14.2032 on 64 failed at
  first node 0.1; at 0.07 their Delta moved by +6e-20 and -9.7e-11.
- Last node 0.7 to 0.8: Delta +2.9e-8 at D 14.2032 on 48 points.
- Against `points_series_low.csv` (337c5430f of `wip/i1326-low-cone`), grid minus series: +8.3e-9 at D 16.5157 (48
  points), -4.1e-7 at 13.8282, -1.8e-6 at 12, the last over that row's 1.5e-6.

## Not done, and differences
- RT from D 14.2032: |F| 1.4e-7 on 64 points of t, then Delta wandered from 3.032572 to 3.032554. The mapped start had
  harmonics to 18 only, over a floor of 4e-6.
- The walk was ended at D 10, unfinished, to free the machine; so were the 48-point checks at D 12 and 14 and the kf 15
  check at D 11. 96 points were not run.
- `notes/THIRD_SOLUTION_LOW.md` (`merge/i1326-third-14`) gives D 16.5157 as 2.77310348 ± 3.4e-7, its kf 13 value
  (reproduced here); kf 23 gives 2.7731043228. Its D 14.2032 kf 13 value is 1.36e-6 low, inside its quoted 6.7e-6.
