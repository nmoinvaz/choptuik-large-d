# Solution 7 past the stall at D = 4.69 (#1326)

## Verdict

*Numerical evidence.* The stall is caused by the damping test of `flow_period`'s Newton loop, not by the grid. With two
more acceptance rules the walk goes on to D = 4.6166 and stops at 4.6149. **D = 4.5 and 4 are not reached, and no D
below 5 is accepted.** Step 4 (Fourier coefficients at D = 4) is not done.

| D | what there is | period of solution 7 |
|---:|---|---:|
| 5 | accepted (before this task) | 19.136887221606 |
| 4.7668 | walk and G2 agree within 1.1e-8; G3 does not converge | 20.491804973326 (G2) |
| 4.69 | walk and G2 agree within 1.1e-8; G3 does not converge | 20.964761431993 (G2) |
| 4.6848 | the old failure, now solved on the walk's grid | 20.997335940778 |
| 4.6166 | last walk state, one solve | 21.431428511539 |
| 4.6149 and below | not solved | |

## The three questions

1. **Cause.** From the failed start at D = 4.6848, the full Newton step takes the residual from 1.6e-6 to 1.5e-11. The
   next correction, with the same matrix, is 1.196 times the step, so the test refuses it and every damped step after it.
   The nonlinear part of the residual falls as lambda^2, so the matrix is right. G2 and 40 pieces stop the same way.
   With every full step taken, the solve converges.
   - My forecast, that W's grid was the cause (0.7), failed.
   - The drift at D = 4.69 is 5.0e20, 13 times below D = 5's. There is no singular point there.
2. **Solutions 5 and 6** crossed D = 4.7 on G1, which is coarser, with the same program. Near 4.7 solutions 6 and 7 have
   cone exponents 1.152 and 1.154 and largest central fields 3.10 and 3.13. They differ in period, 17.99 and 20.96.
   That the shorter period is why their steps pass is not tested.
3. **The walk.** A step is now also accepted when the residual falls tenfold (`drop=10`) or ends under 1e-9
   (`full=1e-9`). The tolerance on the correction is unchanged. Below D = 4.62 a second obstacle appears: Newton
   converges only from very close, and the corrections swing between 9e-7 and 2e-5.

## Commits

Branch `wip/i1326-seven45`, from origin/main 42143b921. It merges cleanly with the main of 03:40 UTC.

- `1ceffda81` newmath: accept a flow step whose residual falls tenfold
- `5dba76881` newmath: walk solution 7 to D 4.6166 past the damping stall
- last, and to be dropped: `REPORT_seven.md`

Raw: choptuik-large-d-raw2, folder `I1326-flow7-mm5`, pushed to its main at `52dc9ebd`.

## Commands

From the worktree root. `F` is `solver/newmath/flow_seven.py`, `R` the raw folder, `Q` the program that `F build` made.
`F` ran on Python 3.14, the repository checks on a venv with mpmath and python-flint.

| command | exit | decisive line |
|---|---:|---|
| `F build <dir>` | 0 | |
| `F stall $R/in/s7_4.6848_walk_start.txt <dir> --bin=$Q` | 0 | period 20.997335940778 |
| the same with `--mutate=damp` | 1 | not solved FAIL (residual 1.9e-7) |
| `F table $R --write` | 0 | 136 solves, 4 accepted |
| `F check` | 0 | D 5: 19.13688722160636 +- 1.2e-8, step 2.657477752 rule 2.657747 |
| `F check --mutate=grid`, `side` | 1 | FAIL: not accepted by its solves |
| `F check --mutate=period`, `rule`, `drift` | 1 | FAIL |
| `F count` | 0 | D 5: 13 and 13 modes above the cone's rate |
| `F count --mutate=mode`, `cone`, `grid` | 1 | |
| `F plot --check` | 0 | flow_seven.svg matches the table |
| `F walk <dir> --bin=$Q --grid=W --tol=2e-9 --to=4.5 --gap=0.01 --step=0.005 --max-step=0.03` | 1 | stopped at D 4.6166 |
| `check_numbers.py --selftest` | 0 | 38 of 38 input mutations rejected |
| `check_numbers.py` (after the last note edit) | 0 | |
| `wrap_prose.py --since origin/main` | 0 | 0 of 488 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 5034 links checked, 0 broken |
| `check_csv_makers.py` | 0 | 1594 tracked CSVs |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

The accepting solves at D = 4.69 and 4.7668 (`F moved ... --only=G2` or `G3`, `--tol=3e-9`, plus `--full=1e-5` on the
second G3 try) ran in parallel under one `wait`, so I did not capture their exit codes. Their lines are
`s7_4.69_G2_up period 20.964761431993`, `s7_4.7668_G2_up period 20.491804973326` and `s7_..._G3_down not solved`.

The first `stall` run hit its CPU limit before the corrections bottomed out and exited 1. The limit is now 7200 s.

## Not done

- D = 4.5, D = 4, the mode count at D = 4 and the Fourier coefficients there.
- The forecasts 3.125, 3.708, 13 modes and light rings ending at 3.915 are untested.
- You asked, if G2 stalled too, for the place in s and x of the refused residual and the cone's settings there. I did
  not print them. The probe showed the refusal comes from the test itself, and I changed the test. I did not check
  solution 7's reversal either.
- G3 below D = 5: I do not know why it fails from a moved start where G2 does not.
- `walk` was not rerun into a clean folder with the final program. It ran in two parts: to D = 4.632 with `drop` only,
  then on with `full` added.

## Wrong or outdated in the notes

Nothing found. My first report said the cause of the stall was not found; section 4 of `notes/FLOW_SEVEN.md` now gives
it.

## Proposed findings row

Status: numerical evidence.

> The walk of solution 7 stalled at D 4.69 because flow_period's damping test refused a good Newton step (residual 1.6e-6
> to 1.5e-11, next correction 1.2 times the step), not because of the grid. Accepting steps on a tenfold fall or under
> 1e-9 walks to D 4.6166. No D below 5 is accepted (numerical evidence).

## Proposed issue comment

> The stall of solution 7 at D = 4.69 came from the damping test of the solver's Newton loop, not from the grid: it
> refused a full step that takes the residual from 1.6×10⁻⁶ to 1.5×10⁻¹¹. With two more acceptance rules the walk in D
> reaches 4.6166.
>
> D = 4.5 and 4 are still not reached, and no D below 5 is accepted: at 4.69 and 4.7668 one of the two fine grids
> converges (within 1.1×10⁻⁸ of the walk) and the other does not. Note: notes/FLOW_SEVEN.md section 4.
