# The size of the field at the center against the period (#1326)

## Verdict

**a(D) is not found, so no second relation and no periods come from it.** The slope dA/dh falls with the solution's
number from solution 2 on at every one of the 38 D from 4 to 46 with two slopes or more (numerical evidence). Its limit
is not fixed: the four forms with a limit forecast the highest slope within 0.014 up to D 16 and end 0.11 to 0.29 apart
at D 6 to 20.

- **The slopes quoted with the task are all reproduced** (D 4 to 7), and the last D 6 slope is 0.71980, as forecast at
  0.7196.
- **Without a fit,** large D gives a limit of u/2 = 0.599839 (u = coth u). Nothing contradicts it from D 4 to 30, and
  nothing confirms it.
- **Refuted:** sqrt(2/(D-2)) at D 4 to 5.75, and equal wave sizes at finite D (m² = 2 - n/4) at D 10.5 to 14.

Note: `notes/CENTER_SIZE.md`. Graph: `solver/newmath/center_size.svg`. Branch `wip/i1326-sizelaw`, tip 23811999e (before
this report's own commit).

## Commits

```
e9fae05b5 newmath: read the size at the center from stored states
65cff4b91 newmath: tabulate the size at the center against the half period
d8f19283b newmath: forecast the highest slope at each D from the ones below
d141dca83 newmath: bound the slope's limit at each D and solve the fits in dd
cd5d8dcb5 newmath: draw the slope against 1/k with the fitted forms
e129d1ad5 newmath: count the table and set the slopes against the large-D law
16ca8482a CENTER_SIZE: record the size at the center against the period
4e3f6460b CENTER_SIZE: say where the flow reader's program comes from
b7c46e564 newmath: stop the guesses for a(D) replacing the state lister
23811999e CENTER_SIZE: count only the D that can show the slope falling
```

## Commands

Run from the worktree's root (`out-sizelaw/cs.sh` adds the raw clones, `flow_period`, one thread and nice 10).

| command (`center_size.py ...`) | exit | decisive line |
|---|---|---|
| `read` | 0 | 662 rows; `center_size.csv` byte for byte as committed |
| `agree` | 0 | five PASS lines by kind, medians 6.5e-10 to 4.0e-08; solution 5 D 6 flow 3.9921019723 |
| `agree --mutate=norm` | 1 | FAIL flow against log, median 9.5e-02 |
| `agree --mutate=half` | 1 | FAIL flow against rt, median 5.0e-01 |
| `agree --mutate=periodic` | 1 | FAIL flow against rt, median 3.5e+00 |
| `agree --mutate=twice` | 1 | FAIL flow against log, median 5.0e-01 |
| `agree --mutate=coarse` | 1 | FAIL flow against log, median 3.9e-04 |
| `count` | 0 | 662 rows, 535 points, of which 40 weak |
| `holdout` | 0 | planted data: largest error 1.0e-11; 100 forecasts |
| `holdout --mutate=planted` | 1 | planted data: largest error 5.1e-03 |
| `score` | 0 | D <= 16: 1/(k+q) median 7.5e-04, the slope before 1.8e-02 |
| `limit` | 0 | PASS the slope falls with k at every D from 4 to 46 with two slopes or more (38) |
| `limit --mutate=swap` | 1 | FAIL the slope falls with k ... not at D 6 |
| `limit --mutate=shift` | 1 | FAIL at D 6 and at D 7, the solved step rises to the step above |
| `plot --check` | 0 | center_size.svg matches the table |

| repository check | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 457 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4707 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | 157 registry rows, no CSV unnamed |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions, 0 false premises |

## Not done

- **Stage 4:** a(D) and b(D) as functions of n. Each form has its own values (`center_size_limits.csv`), and they
  disagree.
- **Stage 5:** periods of solutions 4 to 6 without a fitted number. What is computed is the step of
  PERIOD_CLOSURE.md at D 6 and 7 (within 0.8 % for h of solutions 4 to 6 from solution 3), which is known, and the
  same step at u/2 for D 4 and 5 (h of solution 5 off by +17 % and +4 %).
- **Table:** of 1429 points of `solutions_all_D.csv` (solutions 1 to 11, D 3.3 to 60), 935 have no state read, 758 of
  them solution 1. Its double-double states are not among the four kinds.
- **Two kinds of state to 1e-6:** not met for solution 5 at D 6 (RT is 3.6e-05 from flow), at solution 5 D 11.5
  (1.8e-06) and at solution 4 D 30 (1.8e-06).
- **The F1 forms were not blind.** The slopes had been seen when they were written down.
- **No forecast was written for the `agree` runs,** which take about 15 minutes with the five faults.
- **`read` took 16 minutes** against a forecast of under 10.
- No raw output: the table and the fits are tracked CSVs.

## A fault found and fixed

From the `limit` commit on, a second function named `candidates` replaced the one that lists state files, so `read`
crashed. The committed table was made before that. `read` was run again on the fixed script.

## Wrong or missing in the notes

- The task names `notes/SOLUTIONS_LOW_D.md`, which does not exist.
- Some stored RT states miss the equation that their solver does not impose, with a small residual of their own: 54
  of the 228 RT rows of `center_size.csv` miss by more than 1e-7, up to 0.048. Where a second kind of state exists, A
  differs by up to 6e-4.
- The RT state of solution 5 at D 6 has a period 1.8e-06 from the solved table's.
- `hp/data/solutions_all_D.csv` lacks 30 points of solution 6 that have flow states (D 5.2 to 7.5, raw2
  `I1326-flow6-mm5`).

## relations.csv

- **R098** (size at the center against the period, the phase relation): neither confirmed nor changed.
- **New rows** (without ids):

```
Center,slope of the size at the center against half the period,solution number k,"It falls from each solution to the next, from solution 2 on. Its limit is not fixed by the solved ones.",order,numerical evidence,"solutions 2 to 11, D 4 to 46","forms that forecast the highest slope within 0.014 end 0.11 to 0.29 apart at D 6 to 20",,,notes/CENTER_SIZE.md,
Center,limit of that slope at large k,sqrt(2/(D-2)),"The slope falls below it, so it is not the limit.",none,refuted,"D 4 to 5.75","the last solved slope is below it at all 14 solved D there",,,notes/CENTER_SIZE.md,
```

## Proposed findings row

> (numerical evidence) The slope of the largest sqrt2 |phi| at the center against h, between solutions k and k+1, falls
> with k from solution 2 on at all 38 D from 4 to 46 with two slopes or more. The solved ones do not fix its limit:
> forms forecasting the highest slope within 0.014 end 0.11 to 0.29 apart at D 6 to 20.

## Proposed issue comment

> The slope dA/dh between neighbor solutions falls with k at every D from 4 to 46 with two or more, but its limit a(D)
> is not fixed by solutions 2 to 11, so there is no second relation yet and no periods from it (notes/CENTER_SIZE.md,
> branch wip/i1326-sizelaw).
>
> | D | slopes from 2–3 on | limits of four forms |
> |---|---|---|
> | 6 | 0.777, 0.750, 0.731, 0.720 | 0.57 to 0.68 |
> | 7 | 0.772, 0.737, 0.715, 0.700 | 0.52 to 0.66 |
> | 16 | 0.960, 0.877, 0.824, 0.787, 0.760 | 0.38 to 0.67 |
>
> Large D gives u/2 = 0.5998 (u = coth u) with no fit, which the data neither confirm nor refute.
