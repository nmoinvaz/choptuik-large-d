# Report: solutions 4 and 5 toward D = 3 (#1326), branch wip/i1326-five_max

## Verdict
Stage 1 is done: solution 5 at D 3.5 is accepted, period 22.3346762037647 (+- 5.5e-13, pole strength 0.9956). The earlier spread
of 7.3e-6 and the strength 1.031 came from the inner domain: n0 = 20 and 26 are off by 7.4e-6 and 9.0e-7, and from n0 = 32 on six
solves (n0 32, 38, 40; nn 24, 30; nf 22, 24; k 50, 60; cfl 5 and 2.5; starts moved up and down) agree within 5.5e-13. It was not nf.
Stages 2 and 3 are not done: no solve of solution 4 or 5 below D 3.5 has converged. Stage 4 has one new row, the step 4 to 5 at D 3.5.
The drift is printed: about 7e7 in the period per unit 2-norm residual (1e10 per unit max-norm on one piece), and 3.5e-20 for the
actual residual, so it does not explain any of the spread. The base of the branch is origin/main; the commits of the branch wip/i1326-five_low
are in main under other hashes, so the branch is main plus three commits.

## Commits (wip/i1326-five_max, on origin/main 8c99db0a2)
| commit | title |
|---|---|
| 6404bd01a | flow_period: add drift, the period's move per unit residual |
| e7d33e938 | flow_period: accept solution 5 at D 3.5 on n0 from 32 |
| 301819f05 | period_step: add the step 4 to 5 at D 3.5 from the flow rows |

## Stage 1 (numerical evidence)
D 3.5, solution 5, flow program (multidouble 10.9.0, multishoot 16.0.0, multisolver 0.12.1), all one thread. `flow_period.py n0` reads the
13 solves (flow_period_n0.csv).

| n0 | period | off the finest |
|---|---|---|
| 20 (5 solves, nf 22 or 26) | 22.33468356911 | +7.37e-6 |
| 26 (2 solves) | 22.33467710191 | +9.0e-7 |
| 32 (3 solves, starts -0.01, 0, +0.01) | 22.33467620376442 | -3.1e-13 |
| 38 (2 solves, cfl 5 and 2.5) | 22.33467620376422 | -5.1e-13 |
| 40 (nn 30, nf 24, k 60) | 22.33467620376473 | 0 |

- nf 22 against 26 at n0 = 20 moves 4.2e-10; nn 30, k 60 move 1e-14; rtol 1e-16 against 1e-14 moves 4e-14. So nf is not the carrier here.
- Accepted rows are the six with n0 from 32, 3 grids, moved starts on both sides; top row n0 40, residual 2.65e-22, strength 0.9956, K 1.0913.
  The pole estimate is noisy for these states (0.87 to 1.15 with stride and rtol; n0 38 alone gave 0.9656), so the strength is a weak test here.
- `flow_period drift` (multisolver WeakPairs::drift) on the n0 32 state: weakest closing singular values 1.3e-9 to 5.4e-9; period per unit
  2-norm residual 6.7e7 (rest 3.8e7), per piece 2e7 to 3e9 in the 2-norm (pieces printed), 1.1e10 in the max-norm at piece 9. Drift of the
  residual 4.6e-17: -3.5e-20 in the period. The n0 20 and 26 states give 6.7e7 and 6.9e7.
- Solution 4 at D 3.5 is the same on n0 26 (G2) and n0 32 (nn 30 k 60, nn 24 k 50): 17.7829836249371439, ...71288, ...71285 (1.5e-14), so
  solution 4 is converged in n0 from 26 and the stored 17.782983624937 is reproduced to 4e-13.

## Stages 2 and 3: no solve below D 3.5 converged
Every start from the D 3.5 states ended with a first-iterate residual near 2, whatever the step and the predictor.

| solution | D | start | period start | it 0 residual |
|---|---|---|---|---|
| 4 | 3.45 | state at 3.5, period kept | 17.783 | 3.44 (step 0.000 of 5.2e3) |
| 4 | 3.45 | state at 3.5, period of the stored row | 18.1136 | 3.51 (step 0.000 of 1.0e3) |
| 4 | 3.45 | predict from D 4.5, 4, 3.5, period of the stored row | 18.1136 | 2.34 (step 0.031) |
| 4 | 3.49 | state at 3.5, period by quadratic in the stored rows | 17.848 | 2.12 (step 0.015) |
| 5 | 3.45 | predict from D 3.9, 3.7, 3.5 | 22.768 | 2.12 (step 0.001) |
| 5 | 3.475 | predict from D 3.9, 3.7, 3.5 | 22.5447 | 1.89 (step 0.017 to 0.98) |
| 4 | 3.475 | predict from D 4.5, 4, 3.5 (nn 30, k 60) | 17.939 | 1.22 (step 0.092 to 1.35) |

- The residual does not fall with the step (0.01 gives 2.1, 0.05 gives 2.3 to 3.5), and a predictor with three states does not lower it. The
  control (same grids at D 3.5) starts at 5.9e-12, so it is not the grid or the reinterpolation. The closing operator gains 7e7, so an error
  of 3e-8 in the state is a residual of 2.
- So a D step of 0.01 is already outside the Newton region below D 3.5, for both solutions. A walk there needs steps far under 0.01 (1e-3 or
  less, a hundred solves of 20 to 60 minutes) or a method other than a Newton solve from a predicted state: that is what I did not try.
  I did not reach D 3.3, 3.2 or 3.15 for solution 4 and D 3.3 for solution 5, and I have no value to compare with the stored ones.
- Solution 4 on the grid of the control (n0 32, nn 30, nf 22, k 60), predicted from D 4.5, 4 and 3.5: D 3.475 starts at residual 1.22 (the step of 3.26 raises
  it to 1.35); D 3.45 had no iterate when I stopped it (22:30 UTC). Both stopped by me, not converged.

## Stage 4
`period_step.py table` now also takes the periods of flow_period.csv for a solution that solutions_all_D.csv lacks. One new row:

| step | D | step value | rule | miss |
|---|---|---|---|---|
| 3 to 4 | 3.5 | 4.48329 | 4.46660 | -0.37 % |
| 4 to 5 | 3.5 | 4.55169 | 4.46660 | -1.87 % |

`period_step.py check` (exit 0) now expects the 4 to 5 step below D 3.6 to miss by more than 1.5 %; with `--mutate=constant` and
`--mutate=swap` it exits 1. The conjecture says one step for every solution from 3 on, within 1.5 % from D 3.5 to 5.5: that holds at D 3.6
to 5.5 (22 steps, -0.37 to +1.13 % with this row left out), and at D 3.5 it fails for 4 to 5. The ratio of steps 4-5 over 3-4 at D 3.5 is
1.015 (at D 4: 0.997), not the 0.94 to 0.96 I forecast. No graph: no new series beyond the one row.

## Commands (from the worktree root unless noted)
| command | exit | decisive line |
|---|---|---|
| `flow_period.py table /home/nathan/Source/out-five_max/acc35 --write --keep` (solver/newmath) | 0 | 5 / 3.5 row, error 5.5e-13, strength 0.9956 |
| `flow_period.py check` | 0 | PASS (solution 5 D 3.5 +- 5.5e-13) |
| `flow_period.py n0 n0study35` | 0 | n0 from 32: 6 solves within 5.5e-13; n0 below 32: 7 solves off by 9.0e-7 to 7.4e-6 PASS |
| `flow_period.py n0 n0study35 --mutate=n0` | 1 | n0 from 20: 13 solves within 7.4e-6 ... FAIL |
| `period_step.py check` | 0 | PASS |
| `period_step.py check --mutate=constant` / `--mutate=swap` | 1 / 1 | FAIL |
| `flow_ends.py plot --check` / `--mutate=drop` | 0 / 1 | all checks passed / FAILED |
| `wrap_prose.py --since origin/main` | 0 | 0 of 488 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 5031 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass (SOFTWARE.md unchanged) |
| `check_csv_makers.py` | 0 | 1593 tracked CSVs, flow_period_n0.csv named by flow_period.py n0 |
| `check_la_sites.py` (solver/proof) | 0 | 3638 sites, 3638 exempt |
| `flow_rings.py check TABLE.npz` | not run | needs the raw tables of I1326-five_low-dh370; the branch does not touch flow_rings.py |

## Forecasts (out-five_max/forecast.md)
| item | forecast | result |
|---|---|---|
| 1 | maximum of solution 4 at D 3.04 (3.02 to 3.07) | not scored: solution 4 not reached below 3.5 |
| 2 | maximum of solution 5 at D 3.01 to 3.02 | not scored |
| 3 | the 7.3e-6 spread is nf and falls 10x with nf 22 to 26; strength inside 1 +- 0.03 | refuted for the cause (n0, not nf: nf moves 4e-10); the strength 0.9956 is inside |
| 4 | solution 4 at D 3.3, 3.2, 3.15 within 3e-7 of the stored rows | not scored: no converged solve below 3.5 |
| 5 | solution 4 reaches D 3.08 | refuted: no step of 0.01 converged |
| 6 | s45/s34 0.94 to 0.96 at D 3.3 to 3.5 | refuted at D 3.5: 1.015 |
| 6, corrected | the rule misses 4 to 5 more than 3 to 4 (-1.9 % at D 3.5) | held: -1.87 % |
| 7 | time: stage 1 two hours, stage 2 one hour | stage 1 took about 6 hours (n0 study); the walk took the rest |

## relations.csv
I have no ids in front of me on this branch; proposed rows, for t5 to number:
- Solution 5 at D 3.5: period 22.3346762037647 +- 5.5e-13 (numerical evidence); the grid error of the earlier 22.3346835691 is n0 = 20, of 22.3346771019 is n0 = 26.
- The rule of PERIOD_CLOSURE.md section 5 misses the step 4 to 5 at D 3.5 by -1.87 % (sharpens the row that says it holds from solution 3 on within 1.5 % at D 3.5 to 5.5).
- The Newton region of solutions 4 and 5 below D 3.5 is under 0.01 in D (first-iterate residual about 2 for steps 0.01 to 0.05).

## Wrong or to correct in the notes
- notes/FLOW_AGAINST_RT.md says the middle domains (nf) carry the grid error toward D = 3 for solution 2. That holds for what it measured; for
  solution 5 at D 3.5 the carrier is n0.
- The D 3.5 row of solution 5 in the earlier notes ("waves", strength 1.031) is the n0 = 20 grid; it is now replaced.
- `flow_period.py table` rewrote a whole CSV from one folder; `--keep` now merges. `table --keep` also drops the old solve rows of the
  same (solution, D), so the n0 = 20 and 26 solves of 5 / 3.5 left flow_period_solves.csv (they are in flow_period_n0.csv).

## Not done
Solution 4 at D 3.3, 3.2, 3.15 and below; solution 5 at D 3.3; the maxima of solutions 4 and 5; the graph of stage 4; the run of
`flow_rings.py check` (needs raw tables). A step-size study of the Newton region (1e-3 in D) is the first thing to do next.

## Resources
Threads: the one-thread build of the drift command ran beside four solves (5 threads for part of its run), and once 6 processes ran for
about 7 s before an old walk was killed. Memory stayed under 8 GB. The flow program was built once, low-memory recipe.

## Proposed findings row (status: numerical evidence)
Solution 5 at D 3.5 is converged in the inner-domain grid n0 from 32 (six solves within 5.5e-13, period 22.3346762037647); the earlier spread of 7.3e-6 was n0 20 and 26, not nf; a D step of 0.01 below 3.5 starts Newton at residual 2 for solutions 4 and 5.

## Proposed issue comment
Solution 5 at D 3.5 is accepted (22.3346762037647 +- 5.5e-13, six solves, n0 32 to 40). The five_low spread was n0 = 20 and 26. Solutions 4 and 5 below 3.5
did not move: steps of 0.01 to 0.05 start at residual about 2 with a predictor of three states, so the Newton region is under 0.01 in D. The step 4 to 5 at
D 3.5 is missed by the rule of PERIOD_CLOSURE.md section 5 by -1.87 %.

## Raw output
raw2 repository, folder I1326-five_max-dh370, commit 9136100a.
