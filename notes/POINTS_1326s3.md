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

