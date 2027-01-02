# The light-cone test of the log-radius periods

## Verdict

Every row that fails the test either has a second period that agrees within its stated error, or passes with more points at the cone, except
solution 10 at D 18 (and solution 4 at D 5.18, where only the flow program checks it and the stored state is still to be factored).

**Solution 10 at D 18 does not hold.** With 132 points at the cone in place of the row's 124, its period is 4.2540715653338 at M 137
(-4.6e-9 from the row) and 4.2540715445900 at M 145 (-2.5e-8), and the row's error is 1.9e-9. The ratio was not brought below 1 either (2.0 at
M 137; the M 145 solve had not printed its ratio when this was written). The lowest D at which solution 10 passes in the table is 18.5
(ratio 4e-04). Proposed: end Table V at 18.5 and grade D 18 preliminary. D 18.5 was not solved again with more points at the cone, so its
error, 1.8e-9, is not confirmed here.

| solution, D | row ratio | what holds it | difference from the row (row error) | proposed grade |
|---|---|---|---|---|
| 3, 4.5 | 8 | flow | -2.5e-10 (7.6e-9) | solved |
| 5, 6.4 | 2e+08 | flow, two grids, starts +-0.003 in h (this task) | -3.8e-9 (1.1e-7) | solved |
| 6, 9.4 | 1.005 | M 105 N 217, ratio 1.1e-9 (this task); M 97 N 198, ratio 1.5e-6 | +4.1e-10, +2.0e-9 (2.9e-7) | solved |
| 6, 8.5 | 147 | M 129 N 308, ratio 3e-28 (I1326-conecheck-macm3) | -5.5e-9 (2.3e-7) | solved |
| 6, 7.4 / 7.6 / 7.8 | 177 / 8 / 6 | flow | -1.0e-12 / +5.0e-13 / +3.0e-13 | solved |
| 8, 15.5 | 10 | M 113 N 207, ratio 1.8e-3 (I1326-conecheck-macm3) | +4.8e-10 (4.0e-7) | solved |
| 8, 16.2 | 3 | M 105 N 207, ratio 1.0e-4 (I1326-conecheck-macm3) | -2.9e-11 (1.9e-7) | solved |
| 10, 18 | 1 | nothing: its own program moves with more points at the cone | -4.6e-9 at M 137, -2.5e-8 at M 145 (1.9e-9) | preliminary |

No other program disagrees with a row by more than the row's stated error. The series columns that differ by more are inside the series'
own error. The solution 5 flow solve at D 6.8 (neighbor of 6.4) agrees too, -4.2e-8 (1.6e-5).

## Rows without a recorded ratio

Their ratio comes from factoring the stored state again (`from` = stored), or, where no state of the row's layout is stored, from the
earlier solve with more points at the cone (`from` = again). 3 rows have neither yet: solution 4 at D 5.18, solution 5 at D 6.6, solution 5 at D 6.25.

## Table

`hp/data/points_log_ratio.csv`, one row for each of the 120 rows of `points_log_*.csv`: 100 pass, 16 fail, 1 has ratio 1 to one digit, 3 have no ratio.
Of the 78 solved rows of `solutions_all_D.csv` with this program as best: 67 pass on their own solve, 9 fail, 1 has ratio 1 to one digit (solution 10 at D 18), 1 has no ratio yet (solution 4 at D 5.18).

## Commits

`wip/i1326-ratio`: `4c9950bc3` hp: add the table script for the light-cone test; `7abfd0f6a` hp: tabulate the light-cone ratio of every log-radius period; `d108dc037` hp: fill the light-cone ratios from more stored states; `cae4c019b` hp: add light-cone ratios from further stored states

Raw: choptuik-large-d-raw3 `I1326-ratio-mm5` `c73eafd` (a new folder, so it went to the third repository and not the second).

## Commands

| command | exit | decisive line |
|---|---|---|
| `python3 hp/log_ratio.py write <raw2> <raw3>/I1326-ratio-mm5` | 0 | wrote 120 rows to hp/data/points_log_ratio.csv |
| `python3 hp/log_ratio.py check` | 0 | ok 0 problems |
| `python3 hp/log_ratio.py check --mutate=ratio` | 1 | FAIL 2 problems |
| `python3 check_csv_makers.py` | 0 | 162 registry rows |
| `flow_period` for solution 5 at D 6.4, four runs (`s5_6.4/run.sh`) | 0 | period 9.46522885980685776860986 on the fine grid |

The python is `~/Source/venv-1326k/bin/python`.

## Not done

- Solution 10 at D 18 at M 145: two Newton steps done, still running; its ratio will be in `s10_18/r.jsonl`.
- The 3 rows without a ratio: their stored states are queued or running, detached. `NEXT.md` in the raw folder says how to finish and
  publish; nothing publishes by itself.

## Wrong in the data

- `solver/newmath/flow67_periods.csv`, solution 4 D 5: the period reads 1.1169551460686437 and should be 11.169551460686437 (its own
  difference column, -3.56e-12, matches the latter). Not edited.
- `points_log_s6_s11.csv`, solution 6 D 10.5 (preliminary, no error): with more points at the cone (I1326-conecheck-macm3, ratio 6e-25)
  the period is -8.1e-9 from the row, although the row's own ratio, 0.38, passes.

## Proposed findings row

numerical evidence: the log-radius periods that fail the light-cone test agree with the flow program or pass with more points at the cone,
except solution 10 at D 18 (period moves -2.5e-8 against an error of 1.9e-9), so solution 10's end is D 18.5. (#1326)

## Proposed issue comment

Light-cone ratio of every log-radius period is now in `hp/data/points_log_ratio.csv`. Rows that fail it are confirmed by the flow program or
by a solve with more points at the cone, except solution 10 at D 18: its period moves by -2.5e-8 with more points at the cone, beyond its error of 1.9e-9. It should be
preliminary, with 18.5 as the end.
