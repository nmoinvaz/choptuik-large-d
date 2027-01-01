# Second program for the periods at D = 4 (#1326)

**Verdict** (*numerical evidence*). There is no second check of solution 5. A second program finds the flow program's
periods of solutions 1 and 2, on four grids each and from converged states moved by ±0.1 %. Solution 3 is not
established, and solutions 4 and 5 were not run.

| solution | flow program | this program, finest grid | difference | status |
|---|---|---|---|---|
| 1 | 3.445452402227821 | 3.445452402227821 (M 128) | 4e-16 | agrees |
| 2 | 7.696308522514200 | 7.696308522516539 (M 288) | 2e-12 | agrees; last grid change 2e-11 |
| 3 | 11.324972345442 | 11.324979029438 (M 320) | 7e-6 | not established |
| 4, 5 | | not run | | |

The differences are between two programs. The last grid change is the grid error. None of them is an enclosure.

What stops it: the residual stops fixing the period. It moves by 1.6e5, 1.1e11 and 3.2e13 per unit of residual for
solutions 1, 2 and 3 (M 128, 256, 320). For solution 3 the converged state's own residual moves it by 0.17, and a start
moved by +0.1 % stays at 11.3337952 (residual 5e-6, not converged). The states and residuals are double-double, the
Newton matrix is double.

## Commits

Branch `wip/i1326-second5`, `git log origin/main..`. Program: `solver/newmath/polar_period/`. Note:
`notes/POLAR_PERIOD.md`, with the graph `polar_period.svg`. Raw output: folder `I1326-polar-mm5` of
choptuik-large-d-raw2, commit 2c318673.

## Commands and exit codes

Run in `solver/newmath/polar_period/` with the venv python. `O` is `/Users/nathan/Source/out-second5`.

| command | exit | decisive line |
|---|---|---|
| `eqs_check.py` | 0 | `all checks pass` |
| `eqs_check.py --mutate=ucoef`, `vcoef`, `sigma`, `beta`, `momentum`, `action` | 1 each | |
| `table.py check --solutions 1,2` | 0 | `all checks pass` |
| `table.py check --solutions 1,2 --mutate grid` | 1 | `FAIL solution 1: grids differ` |
| `... --mutate moved` | 1 | `FAIL solution 1: moved start -0.001 does not return` |
| `... --mutate other` | 1 | `FAIL solution 1: differs from the flow program` |
| `... --mutate shift` | 1 | `FAIL solution 1: the residual does not fix the period` |
| `table.py check --solutions 3` | 1 | `FAIL solution 3: the residual does not fix the period` |
| `controls.py ... --set coefficient` | 0 | `the control fired in every case` |
| `controls.py ... --set coefficient --mutate same` | 1 | `the control did not fire: ucoef, vcoef` |
| `controls.py ... --set kink` | 1 | `the control did not fire: enrich 1.5, enrich 1.629, enrich 1.70, beyond 1.2,24` |
| `runs.py ... --solution 1 --drift` (M 96) | 0 | `solve 1.299e+05 agrees` |
| `runs.py ... --solution 1 --drift --mutate adjoint` (M 96) | 1 | `DISAGREES` |
| `plot.py --check` | 0 | `agrees with the table` |
| `plot.py --check --mutate` | 1 | `DIFFERS from the table` |

From the root: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py write`
and `check`, `check_csv_makers.py`, and `check_la_sites.py` in `solver/proof` each exit 0.

## The two controls asked for

- One coefficient changed by 1e-4: **fired**. The period moves by 2e-4 and 4e-4, the momentum residual rises from 2e-13
  to 6e-5.
- A kink allowed at the cone: **did not fire**. Every widened function space gave the smooth period again (within
  2.2e-9). So "only smooth functions enter" rests on how the program is built, not on a control.

## What is shared

The areal radius, multiple shooting over a half period with Newton's method, and the starting fields. The first start of
each solution also took the flow file's period, and its converter evolves the Bondi equations between the file's
clocks. At M 192 solution 2 leaves that period by 1e-6 and comes back as M rises. A start moved before it has converged
does not return, so the moved runs start from this program's own converged states.

The stored half period of solution 5 appeared once on screen, when the header of its start file was printed. No run used
it.

## Not done

- Solutions 4 and 5.
- A double-double Newton matrix, the next thing to try.
- Solution 3 on other final grids, and from a start moved by -0.1 %.
- multisolver 0.12.1 was not used; the drift is computed in `polar.cpp`.
- No issue label or comment.

## Wrong in the notes

Nothing found. This program neither confirms nor refutes the flow program's 11.324972345442.

## Relations

- R087 (smoothness on the cone selects the periods): consistent. A program that holds only smooth fields finds the flow
  program's periods of solutions 1 and 2. Its kink control does not show that a non-smooth field would change them.
- R202 (double precision cannot fix a higher solution's period): sharpened for D = 4. "Double-double residuals with a
  Newton matrix in double do not fix it for solution 3 either: 3e13 per unit of residual."

New rows, without id:

| column | row 1 | row 2 |
|---|---|---|
| topic | Computation | Computation |
| thing_a | period Δ of solutions 1 and 2 at D 4 | how far Δ moves per unit of residual |
| thing_b | polar-slice program | solution number at D 4 |
| relation | A second program in polar slices finds the flow program's periods. | 1.6e5, 1.1e11, 3.2e13 for solutions 1, 2, 3 in polar slices. |
| kind | equality | law |
| status | numerical evidence | numerical evidence |
| valid_for | D 4, solutions 1 and 2 | D 4, solutions 1 to 3, one discretization |
| how_well | 4e-16 and 2e-12 | one grid per solution |
| source | notes/POLAR_PERIOD.md | notes/POLAR_PERIOD.md |

## Proposed findings row

Second program for the D = 4 periods (polar slices, double-double states; shares start fields and multiple shooting):
solutions 1, 2 agree with the flow program to 4e-16, 2e-12. Solution 3 not established: its period moves 3e13 per unit
of residual with a Newton matrix in double. Solutions 4, 5 not run. *numerical evidence*

## Proposed issue comment

A second program (polar slices) agrees with the flow program on solutions 1 and 2 to 4e-16 and 2e-12. Solution 3 is not
established and 5 is out of reach: the residual does not fix the period with a Newton matrix in double. Branch
`wip/i1326-second5`, note `notes/POLAR_PERIOD.md`.
