# flow_period on multishoot: report (#1326), 2027-01-01 06:28 UTC

## Verdict

The module solves all 14 accepted periods of flow_period.csv within their stated errors and within 9e-17 of the own
loop, so the own loop can go. It is slower: 2.4 times the own loop's seconds over the 14 rows (23 648 s against 9 845
s), and 5 of the 14 solves stop at the module's own correction floor and report "not converged" although their periods
agree. The module-only branch passes `selftest`, its five mutations and `check`. The owner decides on it.

Branches (both pushed; not merged, no PR):

| branch | tip | what |
|---|---|---|
| wip/i1326-flowms | ee96b3b82 | `engine=multi` beside the own loop; `flow_engines.py`, `flow_engines.csv` |
| wip/i1326-flowms-only | 2a61d9f16 | the module is the only engine |

The last commit of each branch (`REPORT_flowms.md`) is this file. Raw output: `I1326-flowms-dh610/` in
choptuik-large-d-raw2, commits e464811d and 4c6b5d48.

## Commits on wip/i1326-flowms (over origin/main a4ba05fa6)

```
ee96b3b82 newmath: take flow_engines rows from the grid a run used
c3d367f81 newmath: run the module's controls at D 7 in flow_engines.py
34d8846e5 newmath: record the module's and the own loop's periods on 14 rows
7d64ba3b0 newmath: check the module's step bound and derivatives on a state
c011ef5dd newmath: compare flow_period's engines on the accepted periods
a90d251f9 newmath: add multishoot's closed orbits as engine=multi of solve
```

The only-branch commit: `2a61d9f16 newmath: make multishoot the only engine of flow_period`.

## Stage 1: Cargo and engine=multi

`multishoot = "=15.1.0"` beside `multidouble = "=10.9.0"`. Cargo.lock holds one multidouble entry (checked:
`grep -A1 'name = "multidouble"' Cargo.lock` gives one). The adapter was read and changed: a radius hook for the
`radius` control, a solve loop that regrids, and the check command `multicheck`.

## Stage 2: grids

The module keeps grids fixed in a solve. `multi::solve` solves, chooses the grids again (`regrid`), and solves again if
any changed. **Frequency: 0 of 14.** Every module solve logs "grids unchanged: 1 solves".

## Stage 3: the 14 periods (`flow_engines.py table`, flow_engines.csv)

Finest grid of each row, cfl 2.5, start moved by 0.1 %. "status" is the last run's; "floor" means the module stopped
with its 2-norm correction between 1.0e-17 and 2.1e-17 (its tol_dz is 1e-17, I set `tol` = 1e-17 in the driver) and its
residual far below, so it reports not converged. The ± is the stated error of flow_period_solves.csv (a spread over
grids), not an enclosure.

| solution, D | module − own | module − accepted (stated error) | module status (last run) | Newton steps module \| own (full + same matrix) | seconds module \| own | module seconds, r2 |
|---|---|---|---|---|---|---|
| 4, 4 | 5.22e-18 | 2.84e-15 (3.4e-11) | solved (r2), correction 9.8e-21 | 4 \| 2 + 2 | 3296 \| 1252 | 3296 |
| 4, 5 | -3.96e-19 | 1.62e-16 (7.5e-11) | solved (r2), correction 2.9e-19 | 3 \| 2 + 2 | 1217 \| 1012 | 1217 |
| 5, 6 | 3.90e-17 | 1.55e-13 (7.0e-10) | solved (r2), correction 8.6e-17 | 4 \| 2 + 3 | 2206 \| 782 | 2206 |
| 5, 6.125 | 4.87e-17 | 3.74e-13 (3.8e-10) | solved (r2), correction 4.4e-17 | 4 \| 2 + 3 | 1906 \| 721 | 1906 |
| 5, 6.25 | 8.87e-17 | 4.71e-14 (1.7e-10) | solved (r2), correction 1.1e-17 | 5 \| 3 + 3 | 1324 \| 968 | 1324 |
| 5, 6.35 | 8.67e-17 | 1.38e-13 (5.8e-11) | floor (r2), correction 1.4e-17 | 5 \| 3 + 5 | 1556 \| 755 | 1556 |
| 5, 6.4205 | -2.32e-17 | 2.05e-14 (3.9e-11) | floor (r2), correction 1.3e-17 | 8 \| 3 + 4 | 2065 \| 693 | 2065 |
| 5, 6.5 | -6.61e-18 | -6.18e-14 (3.8e-11) | floor (r4), correction 1.5e-17 | 2 \| 3 + 3 | 868 \| 679 | 2047 |
| 5, 6.6 | -1.86e-17 | -2.67e-15 (3.6e-11) | floor (r4), correction 2.1e-17 | 2 \| 3 + 2 | 941 \| 480 | 1842 |
| 5, 6.7 | -2.82e-17 | -1.65e-14 (4.3e-11) | solved (r2), correction 1.7e-17 | 5 \| 2 + 5 | 1163 \| 488 | 1163 |
| 5, 6.7947 | -4.44e-17 | -6.90e-15 (5.1e-11) | solved (r2), correction 8.7e-18 | 5 \| 2 + 6 | 790 \| 539 | 790 |
| 5, 7 | -3.36e-17 | 1.49e-14 (4.5e-11) | solved (r2), correction 1.6e-17 | 5 \| 2 + 5 | 831 \| 380 | 831 |
| 5, 7.25 | -3.16e-17 | -1.51e-14 (7.2e-11) | solved (r4), correction 1.2e-17 | 1 \| 2 + 6 | 276 \| 349 | 1438 |
| 5, 7.5 | -1.60e-17 | -1.37e-14 (2.2e-10) | floor (r4), correction 1.0e-17 | 1 \| 2 + 3 | 710 \| 747 | 1967 |

Rows 6.5, 6.6, 7.25 and 7.5 take their module times and Newton steps from r4, a continuation of the r2 state. Their r2
times are in the last column. The ratio of seconds is a noisy measure: the machine carried a load of about 20 from other
jobs.

Command: `python3 solver/newmath/flow_engines.py check`: exit 0, PASS. Its limits: module − accepted within the stated
error, module − own within 1e-12, a floor row's correction within 3e-17. **The 3e-17 limit was set after the run**
(three times the own loop's tolerance), to admit the five floor rows. Controls: `check --mutate=multi`, `error`,
`stored`, `floor` each exit 1.

## Stage 4: controls through the module

| command | exit | decisive line |
|---|---|---|
| `flow_engines.py controls r5 --run`, mutate=field (D 7, cfl 2.5) | 1 (fails, as required) | not solved, period 1.2e-5 from the known one |
| mutate=edge | 1 (as required) | not solved, 4.55e-7 off |
| mutate=radius | 0 (reported only) | period 2.2e-11 from the known one: **the period does not show it at cfl 2.5**, because the module's error test refuses long steps; at cfl 5 (selftest) the solve does not converge (exit 1) |
| `flow_period multicheck` none | 0 | stable 0.25, error test off: 3 steps refused with the bound, 0 without; its first step 1092.1 times the bound |
| multicheck mutate=radius | 1 | fails |
| multicheck mutate=tangent | 1 | fails |

Derivative against differences of the steps (multicheck, unmutated): start 1.37e-17 of 3.18, time 1.57e-19.
The module's stability limit refuses a step that is too long: shown by the forced path above.

## Stage 5: module only

Removed: step, radius, evolve, fixed, jacobian, linear, correct, newton, tableau.rs (70 lines added and 489 removed over
six files against wip/i1326-flowms, \`git diff --stat\`). `multi.rs` keeps `radius` (an unmutated power iteration) as
the independent bound of `multicheck`, so one such function stays, in a test path only.

| command (only branch, build target5) | exit |
|---|---|
| `flow_period.py selftest` | 0 (r6 before the rebase, r7 after) |
| `selftest --mutate=radius`, `tangent`, `edge`, `field`, `stored` | 1 each (r7) |
| `flow_period.py check` | 0; mutations period, error, moved, known, pole each 1 (r6) |
| `flow_engines.py check` | 0 |

## Lints (only branch)

`wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` (after
`write`), `check_csv_makers.py`, `solver/proof/check_la_sites.py`: exit 0 each.

## Not done, or weaker than wanted

- 5 of 14 module solves end at the floor and are accepted by a limit I chose after the run. The crate's `converged` is
  false for them.
- The radius mutation is not caught by the period at cfl 2.5; `multicheck` catches it.
- r4's four rows have their times from a continuation, not a solve from the start.
- `flow_period.py` (about line 317) still parses the own loop's log format, for old runs. Not removed.
- Timings are from a loaded machine.
- `solver/newmath/flow_period/README.md` still says "exact linearization of its time steps" and has no module keys. I
  did not edit it.
- flow_engines.csv's own-loop seconds for D 6.25 and 7 come from the rerun on the finer grids main gained after r2;
  main's accepted periods for those two rows changed with them (module − accepted +4.7e-14 and +1.5e-14).

## Things in the crate in the way (not changed)

1. `OrbitReport.converged` is false at a 2-norm correction floor of 1.0e-17 to 2.1e-17 (above `tol_dz` 1e-17) while the
   residual is 1e-20 to 1e-28. Smallest case: solution 5, D 6.35, G2 file in `in/`, `engine=multi`, `tol=1e-17` (r2
   log). A per-component test or a floor rule on the residual would accept it.
2. The module takes 3 to 8 full Newton steps where the own loop takes 2 to 3 plus 2 to 6 cheap steps on a held matrix,
   which is where the time goes. I did not test whether a chord step in `ClosedOrbit` would close the gap.

## Forecast scoring

In `forecast.md`. Misses: the seconds ratio (forecast 1.5–2.2, got 2.4), the wall time (1 h, got about 3 h), the floor
stops (not forecast), and the radius control at cfl 2.5 (the 40 % branch).

## Relations (RELATIONS.md, relations.csv)

- R199 (half period is the flow of H, DSS solution returns as −H after Δ/2): the second implementation of its flow
  agrees with the first to 9e-17 on 14 rows, so it **confirms** the equality at these rows. The two implementations
  share the equations (`stage`, `tangent`) and the grids, and differ in the time steps, the derivative of the steps and
  the Newton loop. They are not independent of the model.
- Checked with no row to change: R202.

New rows (no id):

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well |
|---|---|---|---|---|---|---|---|
| Echoing period | flow_period's own time steps and Newton loop | multishoot's closed orbit | the periods are equal | equality | numerical evidence | solutions 4 and 5, D 4 to 7.5, cfl 2.5 | 9e-17 over 14 rows |

## Proposed findings row (status: numerical evidence)

F5xx, flow_period on multishoot 15.1.0: 14 of 14 periods within their stated errors and 9e-17 of the own loop, 2.4 times
the seconds, grids never re-chosen; 5 solves stop at a 1–2e-17 correction floor and the crate calls them not converged.
Numerical evidence.

## Proposed issue comment

flow_period now has a module engine (wip/i1326-flowms) and a module-only branch (wip/i1326-flowms-only). All 14 accepted
periods agree with the module within the stated errors and with the own loop within 9e-17; the module takes 2.4 times
the time, and five solves end at its 1e-17 correction floor. Raw: I1326-flowms-dh610 in choptuik-large-d-raw2.
