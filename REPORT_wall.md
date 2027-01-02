# Wall of the walks up in D, solutions 2 to 5 (#1326, dh170, 2027-01-01 22:02 to 2027-01-02 05:15 UTC)

## Verdict

No bound, tolerance or precision stopped the old walks. Newton's rules did: the step cap `max` (0.3 by default), the
10-iteration cap, the walker's kill rule (first residual above 1e3) and its 1e-22 acceptance cutoff. With `max=100`,
`it=20`, the cutoff at 1e-19 and four states 0.15 to 0.3 apart, solution 2 reaches D 20. Solutions 3, 4 and 5 go far
past their old walls and stop short of 20.

| solution | old wall | reached (solved, residual under 1e-19) | what ended the walk |
|---|---:|---:|---|
| 2 | 19.03 | 20 (floor 3.4e-24) | done |
| 3 | 16.32 | 19.7613 | the start is outside Newton's basin: R0 2.5e4 at step 0.075, 1.3e4 at 0.0375 (linear in the step); `max=1e6` also fails |
| 4 | 11 | 19.725 | at 19.8 R0 is 370 and Newton stops at 0.21 with lam 1; at 19.875 R0 3.3e3. Not identified beyond that |
| 5 | 9.375 | 17.55 | the clock. Steps of 0.15 solve in 5 to 10 iterations; steps of 0.3 start at R0 1.2e3 and are killed |

Why this program cannot reach D 20 for solution 3 (one sentence): the predictor's series error grows about 7x per 0.05
in D near D 19.5 to 19.8, so the start leaves Newton's basin (no s3 start above R0 7.7e2 converged; s4 converged from
1.0e3), and neither more states, more pieces nor another `cmin` moves that. Solutions 4 and 5 are not shown to have hit
the same wall; solution 4 starts to (R0 370 to 3e3 at 19.8 to 19.95).

## Which bound, tolerance or precision stops each wall

Read from `wall_reasons_old.csv` (278 solves of the growing-mode walks) and `wall_reasons.csv` (170 solves of these
walks):

| walks | solved | floor | killed by the walker | iteration cap | newton stopped |
|---|---:|---:|---:|---:|---:|
| growing-mode task (`max` 0.3, `it` 10) | 141 | 10 | 101 | 12 | 14 |
| this task | 36 | 84 | 27 | 10 | 13 |

At the four old walls the last failing solves had R0 of 0.14 to 38 (s5 9.875: 0.14, killed with lam 0.001; s4 11.5:
0.71, iteration cap at 0.13; s3 16.3379: 2.7, cap at 6.9e-18; s2 19.0381: 3.4, cap at 1.7e-6; s2 19.0631: 38, Newton
stopped at 38), most of them one to three iterations from converging or damped by `max`. The state norm bound (1e3 in
the repo, 1e6 in prog2) is not hit: no failing log says the start cannot be evolved. Precision is not hit: the program
is double-double throughout, the state files keep the low parts, and the failing residuals sit 26 orders above the 1e-26
floor. The stop of s2 at 17.956 with bound 1e3 and the run to 19 with 1e6 is the bound of the repo crate against prog2
(not re-run here); the wall near 19.03 is not the bound.

## Is k/(D-2) or the growth over a half period one number at the walls? No

`wall_growth.csv` (k = 50 for all four; the top rate is the fastest growing rate every grid has, in midcount_rates.csv):

| wall state | half period h | k/(D-2) | top rate | exp(top rate x h) | series coefficient growth per term |
|---|---:|---:|---:|---:|---:|
| s2 18.895 | 1.182 | 2.959 | 2.4598 | 18.3 | 1.245 |
| s3 16 | 1.4117 | 3.571 | 2.782 | 50.8 | 1.239 |
| s4 11 | 2.0958 | 5.556 | 3.3414 | 1.1e3 | 1.030 |
| s5 9.375 | 2.831 | 6.780 | 3.5658 | 2.42e4 | 0.985 |

k/(D-2) differs by 2.3x and the half-period growth by three orders of magnitude. Not measured: the norm of the state's
derivative over a half period and FLOW_WHERE's largest Jacobian entry of a piece; exp(top rate x h) stands in for the
growth. The error bar of nothing here is a fit: each number is one state's value.

## Fixes in order (reason written before each run in forecast.md; raw in I1326-wall-dh170)

| fix | reason | result |
|---|---|---|
| A: `it=30 max=1.0` | a start from exp1 reached the floor with it=30; the cap of 10 cut solves one to three iterations short | s2 reaches D 20; s3 passes 16.32 |
| 4 states, 0.1 apart (probe1) | start error falls with the states | R0 at 0.2 ahead: N=2 71.5, N=3 22.6, N=4 3.7, N=5 2.7 (4th state is the knee) |
| D: `max=100` | step = max / correction norm: full Newton step only at iteration 6 | s3 start (R0 6.5): 3 iterations, 182 s, against 9 to 11 and 390 s; s4 start (R0 23): 4 iterations |
| E: FLOOR 1e-19 | a floor solve ending at 6.0e-22 was refused | no refused floor solves afterward |
| F: KILL=0, `it=20` at s3 19.8363 | R0 2.5e4 had been killed by the walker | 13 iterations at lam 0.003, fails; only one lam is tried (0.0032 = 100/3.14e4) |
| G: `max=1e6` at the same start | step cap is the stall | lam 0.5 to 0.002, residual 2.5e4 to 6.4e3, corrections grow 3e4 to 4e5, not solved: outside the basin |
| cmin -0.75, -3 | shift spread over the grid | R0 5e3 to 1.3e4 for all: no effect |
| pieces 30, 35, 40 at s3 19.7988 | shorter series per piece | 1.3e4, 4.4e3, 1.3e4 (20: 1.3e4); pieces=35 at 19.8113 and 19.7863 (walkI): R0 6.2e3 and 3.2e3, both fail |
| H: s3 in uniform 0.05 steps | spacing sets R0 | R0 7, 2.6, 7.5, 55, 378 for 19.2363 to 19.4363 (about 7x per step), 2.3e3 at 19.4613: reaches less (19.45) than walkF (19.76) |
| I: s4 `it=20` | 19.125 ended at the cap at 1.6e-11 | s4 reaches 19.725 |
| J: s5 `it=20` | 16.8 ended at the cap at 1.8e-10 | s5 reaches 17.55 |

Asked: more pieces per half period (no help, above), double-double from the start of the step (already the case), a
start from two states instead of one (`predict` with one state does not move D; N=2 gives R0 71.5, N=4 gives 3.7, so
more states, not fewer, help, up to N=4).

## Link to wip/i1326-seven45 (solution 7 stalls walking down)

Different clause. seven45's `drop` accepts a step by the fall of the residual (`n2*drop < n0`) where the ratio test
`x2 < 1 - 0.5 lam` fails. Our stalls at s3 19.8363 are the `max` cap (FLOW_WHERE shows one lam, 100/3.14e4) and then a
start outside the basin (Fix G). The drop test (prog_drop, drop = 0.9 on walkD/s4/s4_15.225) did not discriminate: the
reference solve reaches 2.44e-23 at iteration 8, and the patched run's first two iterations equal it. So this test says
nothing for or against seven45's patch. prog_drop was built without native flags and ran 8 to 10x slower per iteration.
notes/FLOW_SEVEN.md section 4 says the cause of the stall is not found; that is consistent with this.

## Checks (each exits 0 unless marked; the control must exit 1)

| command | exit | decisive line |
|---|---:|---|
| `wall_reasons.py --floor=1e-19 --check --out=wall_reasons.csv <logs>` | 0 | CSV is current |
| same with `--mutate=floor` | 1 | CSV DIFFERS |
| `wall_reasons.py --check --out=wall_reasons_old.csv <logs>` and `--mutate=floor` | 0 and 1 | CSV is current, CSV DIFFERS |
| `wall_growth.py --check` and `--mutate=rate` | 0 and 1 | CSV is current, CSV DIFFERS |
| `FLOOR=1e-19 wall_period.py --check` and `--mutate=scale` | 0 and 1 | 87 states within 3 spreads and 1e-3 (worst 0.2 spreads); scaled 1.01: 3.2e-2 off |
| `wall_probe.py --self` (s3 19.7613, last three states) and `--mutate=shift` | 0 and 1 | residual 4.66e-05 PASS; shifted 1e-3: 244 FAIL |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py write` then `check`, `solver/proof/check_la_sites.py`, `check_csv_makers.py` | 0 each | 0 of 492 files gained long lines; 0 broken links; check: pass; 1604 CSVs |

The states the walks made agree with the stored periods: 2 x half period against Delta(D) of solutions_all_D.csv differs
by at most 7.7e-4 (s2 at D 20, 0.2 spreads), 1.0e-5 (s3 to 19.7613), 9.6e-4 (s4 to 19.725) and 5.8e-4 (s5 to 17.55). The
spread is the quadratic against the linear interpolation of the stored rows; it says how far the stored rows are apart,
not how wrong a state is.

## Commits (wip/i1326-wall on origin/main 19be5be74)

```
098306252 SOFTWARE: count the files of solver/newmath
7b4318a76 newmath: add wall_reasons.csv and wall_period.csv of the wall walks
8c96cb3fd wall_period: judge a state by the last solve that wrote it
915cb8346 newmath: add wall_growth.csv and wall_reasons_old.csv
3326c155c newmath: name the CSVs and their make commands in the wall scripts
8a752a8b4 wall_probe: take the cmin and check a state against the resampling of predict
7cac453cc newmath: wall_period takes the floor from the environment
cbbe7663d newmath: let wall_walk and wall_reasons take the floor as a setting
e81d65f8d newmath: add wall_period, twice the half period of walked states against the stored Delta
e72b1496e wall_probe: keep the -- separator and check the start's D
de3d229f0 newmath: add wall_reasons, wall_growth and wall_probe for the walk's stops
fe51f70c9 newmath: add wall_walk.py, a flow-state walk with solve keys and start spacing
```

Raw output: choptuik-large-d-raw2, folder `I1326-wall-dh170/` (commit 766a22f6).

## Forecast scores (forecast.md)

Held: none of bound, tolerance or precision; k/(D-2) and growth not one number; max = 100 solves s3 in 5 to 7 iterations
(3); s2 reaches D 20. Missed: probe 1 N=4 (3.7, forecast within 30 % of N=3); cmin (no effect); pieces (1.3e4 at 30);
Fix F (fails); Fix G (fails); Fix H (19.45, forecast 19.84 or 20); the seven45 test (its premise, an unpatched stall,
was wrong); Fix J s3 (fails at the first step, as 60 % forecast). Goal D 20: s2 70 % (reached), s3 45 %, s4 15 %, s5 10
% (none reached).

## Not done

- The norm of the state's derivative over a half period, and FLOW_WHERE's largest Jacobian entry, at the four walls.
- s4 and s5 were not walked until they failed for good: s5 was stopped by the clock at 17.55; s4 at 19.725 failed at
  19.8 (R0 370, Newton stopped at 0.21) and at 19.875, 19.95 (killed by the R0 rule), with no run of `KILL=0` or
  `max=1e6` there.
- A start that does not come from a polynomial in D (a series recomputed at the target D) for s3: the only idea left for
  19.8 and up.
- The drop test on a start where the reference solve stalls.
- s2 to D 20 was made with `it=30 max=1.0` and a 3-state start (walkA), not re-run with the later settings.

## Wrong or stale in the notes

- midcount_rates.csv (read by wall_growth.py) is on wip/i1326-midcount, not on main yet; until t5 merges it,
  wall_growth.csv cannot be rebuilt from main (a copy is in I1326-wall-dh170/oldwalls).
- notes/FLOW_SEVEN.md section 4 (cause not found) is not contradicted, but nothing here ties it to the `max` cap.
- My own earlier note "the reference solve stopped at 6.9e-11" (seven45 test) read the residual before the last step; it
  reaches 2.44e-23 at iteration 8.
- wall_period.py marked a state failed if any earlier solve of the same file name failed; fixed in 8c96cb3fd (the last
  solve counts).

## Proposed findings row (at most 400 characters)

Walks stop on the step cap `max` (0.3), `it=10`, the walker's R0>1e3 kill and its 1e-22 cutoff, not on bound or
precision; `max=100 it=20` floor 1e-19 take s2 to D 20, s3 to 19.76 (start outside Newton's basin, R0 x7 per 0.05), s4
to 19.725, s5 to 17.55. Numerical evidence; s4 and s5 causes at 19.8 and 17.7 not identified.

## Proposed issue comment

Wall task, branch wip/i1326-wall, raw I1326-wall-dh170. The old walks stopped on Newton's rules (step cap max 0.3, it
10, the walker's R0 kill, a 1e-22 cutoff), not on the state-norm bound or precision. With max=100, it=20 and a cutoff of
1e-19, solution 2 reaches D 20, solution 3 reaches 19.7613, solution 4 19.725 and solution 5 17.55 (clock). Solution 3
stops because the predicted start is outside Newton's basin (R0 2.5e4 at step 0.075, linear in the step; max=1e6 fails
too).

| scenario | expected behavior |
|---|---|
| s2 with max=100 it=20 floor 1e-19 | solves to the floor; D 20 reached |
| s3 above 19.76 | R0 3e3 to 2.5e4, Newton does not converge at max 100 or 1e6; pieces, cmin and more states do not help |
| s4 19.8 and up | R0 370 to 5e3; Newton stops or the walker kills |
| s5 to 17.55 | steps of 0.15 solve in 5 to 10 iterations; 0.3 is killed |
| k/(D-2) and exp(rate x h) at the old walls | 2.96 to 6.78 and 18 to 2.4e4: not one number |

## Proposed relations rows (no id; none of R020 to R039 is confirmed, sharpened or refuted by this)

| topic | thing_a | thing_b | relation | kind | status |
|---|---|---|---|---|---|
| Growing modes | stop of the flow-state walk up in D for solutions 2 to 5 | Newton's step cap, iteration cap and start residual of the polynomial predictor | The old walls near D 19, 16.3, 11 and 9.4 are limits of the solver's rules, not of the solutions; the solutions exist beyond them. | none | numerical evidence |
| Growing modes | start residual of the predicted flow state of solution 3 | the step in D | About linear in the step and about 7 times larger per 0.05 in D between D 19.2 and 19.5; no start above 7.7e2 converged at D 19.45 to 19.81 (solution 4 converged from 1.0e3 at D 19.275). | none | numerical evidence |

## Findings-log rows added (tool and setup friction)

See ~/.claude/findings/log.csv: the walker's R0>1e3 kill and MAXSTEP waste; `max` default 0.3; a one-state predict
does not move D; a process-arriba pattern that matches its own call; a prog_drop build without native flags 10x slower;
`wall_period.failed` name reuse.
