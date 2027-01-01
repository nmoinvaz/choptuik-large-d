# polar_period: the Rust port (#1326)

## Verdict

Solutions 1 and 2 at D 4 pass: the Rust program meets the flow program's periods to 2e-16 and 3e-14, inside the flow
program's errors of 6e-14 and 2e-12. Solution 3 is not established, and the double-double matrix does not cure it.

The Newton matrix is now applied in double-double, and its step is right: what the linear system does not predict falls
as e^2 over 12 decades of the step factor e. At the best state (residual 9.8e-9) only e below about 1e-12 is linear,
because the step is 3e12 times the residual.

Branch `wip/i1326-polar2` from origin/main. It does not hold `polar.cpp`, so merge it instead of `wip/i1326-second5`.

## Stages

| stage | result |
|---|---|
| a | M 96 and 128 equal the C++ values to 7e-22 and 5e-22 |
| b | solution 2 on four grids, M 192 to 288, and from moved starts (+-3e-13) |
| c | not achieved; 11.3249723454424207 was not met from any start |
| d | not run: (c) failed, and the fields need radial degree 323 to 1024 or more |
| e | controls and mutations below |

## Commits

- 43a8fa7dc polar_period: add the note, tables and Python scripts
- 649dc40c1 polar_period: port the program to Rust
- 2b1721a4c polar_period: run the scripts on the Rust program
- 6bf715f1e polar_period: count a run at its floor as converged
- ee0dc3eec polar_period: apply the floor rule and the tighter residual bound
- 359ff4033 polar_period: print each solve's step and add a damping limit
- ec8da974a polar_period: probe the Newton step
- f9e9474b1 polar_period: list the probe's mutation
- b354f3452 polar_period: run the controls to the program's own tolerance
- 3047fde1d polar_period: add confirm runs and fail on a drift disagreement
- 2c275d046 polar_period: tabulate the probe and draw it
- 47176b1e4 polar_period: report the periods and where solution 3 stops
- 3143e01e6 polar_period: add confirm of solution 2 and the last moved start

6bf715f1e's title says "count a run at its floor as converged", but it holds only an import and a rewrite of the note's
method section. The rule itself is in ee0dc3eec.

## Commands

From `solver/newmath/polar_period`.

| command | exit | decisive line |
|---|---|---|
| `runs.py ... --solution 1` | 0 | four grids and two moved starts converged |
| `runs.py ... --solution 1 --drift` | 0 | each drift agrees with its solve |
| `runs.py ... --drift --mutate adjoint` | 1 | DISAGREES |
| `runs.py ... --solution 1 --confirm` | 0 | accepted; starts differ by 5.7e-21, finer grid by 5.1e-13 |
| `runs.py ... --solution 1 --confirm --mutate coarse` | 1 | REJECTED, finer grid by 9.9e-6 |
| `runs.py ... --solution 2 --confirm` | 0 | accepted; starts differ by 6.4e-13, finer grid by 5.9e-8 |
| `table.py check --solutions 1,2` | 0 | all checks pass |
| `table.py check --solutions 1,2 --mutate grid\|moved\|other\|shift` | 1 each | FAIL |
| `table.py check` | 1 | FAIL solution 3: 0 grids / nothing converged |
| `plot.py --check` | 0 | svg agrees with the table |
| `plot.py --check --mutate` | 1 | differs |
| `eqs_check.py` | 0 | all checks pass |
| `eqs_check.py --mutate=ucoef\|vcoef\|sigma\|beta\|momentum\|action` | 1 each | FAIL |
| `controls.py ... --set coefficient` | 0 | fired: momentum residual 6.2e-5 and 5.4e-5, plain 2.0e-13 |
| `controls.py ... --set coefficient --mutate same` | 1 | did not fire |
| `controls.py ... --set kink` | 1 | did not fire, as in C++ |
| `POLAR_PROBE=1` on solution 1 | 0 | the step is Newton's; e^2.00 |
| `POLAR_PROBE=1 ... --mutate step` | 1 | e^1.00 |

From the root, each exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py` (0 broken),
`make_doc_index.py check`, `check_csv_makers.py`, and `check_la_sites.py` in `solver/proof`.

## What is not done

- Solution 3. Moved starts from the state at 11.3249790: -0.1 % is refused, +0.1 % is refused after one damped step (Δ from 11.33630 to 11.34026). From the flow program's
  fields: M 320 wandered, M 128 to 256 are under-resolved. A second grid was therefore never reached.
- Solutions 4 and 5 were not run.
- Drift and weak singular values come from the factors in double. For solution 3 those leave 3.3e6 of a right side of
  size 1, so the values give an order of magnitude only.
- `confirm` was not run on solution 3: it has no converged state.

## Things to know

- The arithmetic and the solver library are now the ones flow_period uses (multidouble 10.11.0 and multisolver 0.12.1,
  against 10.9.0 and 0.12.0). The C++ program's own double-double and solvers were independent of them. The note says
  so; the C++ logs in raw2 I1326-polar-mm5 remain as that cross-check (solution 1 to 1e-21, solution 2 within 3e-12).
- `--mu` and `--damp full` of the C++ program were dropped. Without them Newton's method does not hold the weak
  directions of solution 3, and the state at 11.3249790 is the C++ program's, not this one's. It started from the flow
  program's fields and period, so it is no independent value.
- SOFTWARE.md conflicts with origin/main (its folder list). `make_doc_index.py write` after the merge sets it right.
- `make_doc_index.py` needs Python 3.14.

## Raw output

choptuik-large-d-raw2, folder `I1326-polar2-mm5`, commit a14cc44c.

## Relations

- R199: sharpen. Add: "a program in polar slices, with the same arithmetic and solver library, meets solutions 1 and 2
  at D 4 to 2e-16 and 3e-14".
- R202: no change. Solution 3 in polar slices fails in a way that fits it, which is not shown.

New row, without an id:

```
Echoing period,the residual of a solve,the period of solution 3 in polar slices at D = 4,"The Newton step, with the matrix applied in double-double, is right but 3e12 times the residual, and linear only for a fraction 1e-12 of itself. So a small residual does not fix the period.",condition,numerical evidence,"solution 3, D 4, M 320",one state; drift 3.2e13 per unit of residual,,,notes/POLAR_PERIOD.md,
```

## Proposed findings row

numerical evidence: polar slices in double-double meet the flow periods of solutions 1 and 2 at D 4 to 2e-16 and 3e-14
(four grids, moved starts). Solution 3 is not established: the double-double Newton step is right but linear only to
1e-12 of itself at residual 9.8e-9.

## Proposed issue comment

A second program, in polar slices and double-double (now in Rust), meets the periods of solutions 1 and 2 at D 4.
Solution 3 is not established: a double-double Newton matrix does not help, since the step is linear only to 1e-12 of
itself. Solutions 4 and 5 were not run. Branch `wip/i1326-polar2`, notes/POLAR_PERIOD.md.
