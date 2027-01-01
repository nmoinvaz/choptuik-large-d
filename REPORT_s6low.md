# s6low: solution 6 in RT form below D 7.4 (#1326)

Written 2027-01-01 04:58 UTC. Branch `wip/i1326-s6low`, raw folder `I1326-s6low-dh370` (raw2, 20689745).

## Verdict

The shooting solver does not carry solution 6 below D 7.4 on its own. At D 7.4 it returned 8.8740149987726 from a
converged log-grid state, 1.6e-10 from the flow program's value on its second grid. At D 7.2, from predicted starts, two
solves ended SOLVED at 9.246608112082 and 9.246605971960, 3.9e-5 and 3.7e-5 above the flow program's 9.2465691850, with
printed row errors of 1.5e-9 and 5.6e-9. The walk stops at D 7.2 on t5's instruction. No value at D 7, 6.8 to 5, no
score of the cone, w or f, and no points_rt_sixth.csv. *Numerical evidence.*

## Commits (the report is the last commit)

| hash | title |
|---|---|
| 67b26d668 | notes: add the forecast of solution 6 at D 7 to 5 |
| f289d50d1 | notes: add the D 7.4 and 8 milestone of solution 6 |
| 8bee6138e | notes: add D 7.2 of solution 6 |
| 164d1d2d9 | notes: add the second D 7.2 start of solution 6 |
| 5b7b97236 | notes: add the flow program's D 7.2 and 7.4 to solution 6 |
| c896ad6a7 | notes: correct the sign of the D 7.2 forecast miss |
| a4883f3b6 | notes: wrap the forecast sentence of solution 6 at 120 |

## Commands, exit codes, decisive lines

| command | exit | decisive line |
|---|---|---|
| rtshoot newton, D 7.4 from the log-grid state and from start B (period +1e-5), stage a then stage b | 0 | 8.8740149987726 and 8.8740149987943; stored 8.874014998613 (+1.6e-10, +1.8e-10) |
| rtshoot newton, D 8, stage a | 0 | 7.9279553716095, +1.5e-8 from stored; stage b (stopped) 7.9279553786, +2.2e-8 |
| rtshoot newton, D 7.2 start A (ln(D-2) predictor), stage a, 5:11:52 | 0 | SOLVED 9.24660811208217, last step 1.6e-12, rows error 1.5e-9, constraint 7.2e-10 |
| rtshoot newton, D 7.2 start B (1/D predictor, taper 12), stage a, 5:32:51 | 0 | SOLVED 9.24660597195987, last step 8.5e-12, rows error 5.6e-9, constraint 8.6e-11 |
| rtshoot newton, D 7.0 start A | 143 | stopped on instruction, unfinished |
| rt_control.py state start_7.4.rts / solved state | 0 / 0 | constraint 6.8e-9 / 3.1e-12 counts |
| rt_control.py state start_7.4b.rts | 1 | FAIL: refused, constraint 1.2e-06, limit 1e-06 |
| rt_control.py state start_7.4b.rts --mutate=nobar | 0 | counts (the control fires) |
| rt_control.py scaled (1.05, 7.2 state) | not finished | stopped on instruction; the mutation run `--mutate=ref` was not made |
| flow_period predict ... d=7.2 | 0 | start period 9.246569176358 |
| flow_period solve, D 7.2, G1 | 1 | NOT SOLVED, period 9.2465691734474, residual 1.7e-25, next correction 1e-16 (goal 1e-17) |
| flow_period solve, D 7.2, G2 | 1 | NOT SOLVED, period 9.2465691850094, residual 4.9e-25, next correction 2e-15 |
| flow_period solve, D 7.4, G2 from the G1 state | 1 | NOT SOLVED, period 8.8740149986104, residual 4e-28, next correction 5e-17 |
| flow_period solve from the RT state A, D 7.2, G1 | 1 | NOT SOLVED, series residual 0.18, step 0.000 |
| wrap_prose.py --since origin/main; proof_status_lint.py; check_links.py; make_doc_index.py check; check_la_sites.py; check_csv_makers.py | 0 each | after the re-wrap and `make_doc_index.py write` |

The flow program's NOT SOLVED lines come from its own rule (next correction below 1e-17 in the norm of the state). The
rule was not loosened. The period moves by less than 2e-17 in the last steps of each.

## Result

| D | program | period | minus flow G2 |
|---|---|---|---|
| 7.2 | flow G1 | 9.246569173447 | -1.2e-8 |
| 7.2 | flow G2 | 9.246569185009 | 0 |
| 7.2 | RT start A, before the solve | 9.246592 | +2.3e-5 |
| 7.2 | RT start B, before the solve | 9.246597 | +2.8e-5 |
| 7.2 | RT solve A, rows error 1.5e-9 | 9.246608112082 | +3.9e-5 |
| 7.2 | RT solve B, rows error 5.6e-9 | 9.246605971960 | +3.7e-5 |
| 7.4 | flow G2 | 8.874014998610 | 0 |
| 7.4 | stored log-grid period | 8.874014998613 | +2.6e-12 |
| 7.4 | RT solve from the log-grid state | 8.874014998773 | +1.6e-10 |

Each ± above is a difference between grids or starts, not a bound. The solver did leave its start at D 7.2 (moved 1.6e-5
and 9e-6) but moved away from the flow value. The true miss is 2.6e4 and 6.6e3 times the printed row error. The flow
program's G1 is lower than its G2 by 1.2e-8 at both D (1.16e-8 and 1.22e-8). The flow program does not start from the RT
states (series residual 0.18).

Forecasts written before the runs, and scores (`forecast.md` in the raw folder):

| forecast | result |
|---|---|
| D 7.2 Delta 9.2467 (ratio to solution 5) | 9.246608 from the solve, 9.246569 from the flow program: the forecast is 9e-5 above the solve and 1.3e-4 above the flow value |
| D 7.2 solve 1.8 to 2.5 h | 5.2 h and 5.5 h |
| D 7.2 two starts within 1e-7 | 2.1e-6 |
| D 7.4 milestone, two starts within 1e-7 | 2.1e-11 (from a converged log-grid state) |
| D 7.4 flow G2 within 3e-9 of stored | 2.6e-12 |

## What is not done

- D 7, 6.8 and the walk to D 5; the scores at D 6 and D 5 (cone, w, f); points_rt_sixth.csv (no point meets the table's
  rules: only D 7.4 has a second value, and the leave-one-out needs more points).
- The scaled-start control: stopped before its solve ended, and the `--mutate=ref` run was not made. The state control
  is done.
- D 7.0 (start A was running 20 min when stopped); the second start at D 7.0.
- The flow program's own NOT SOLVED rule is not met on either grid; only the period's settling is shown.

## Wrong or to correct in the notes

- notes/SIXTH_SOLUTION_RT.md section 2 says a D 7.6 state is missing in both raw repos. That is right for a state. The
  stored period at D 7.6 (8.532258085112) is in hp/data/points_log_s6_s11.csv.
- No other note is wrong as far as I know. I did not edit README.md, the papers or relations.csv.
- A mistaken `git checkout origin/wip/i1326-flow6 -- solver/newmath` in my worktree staged the flow branch's files. It
  was undone before any commit (`git status` empty, diff against the branch unchanged).

## Relations (not edited)

Rows this result touches, with proposed wording:

- R197 (small residual of a solve, a right period): add "In RT form at D 7.2, two solves ended SOLVED with row errors
  1.5e-9 and 5.6e-9 and were 3.9e-5 and 3.7e-5 from the flow value, and from each other by 2.1e-6. The noise 1e-19
  ladder with tolerance 3e-5 keeps the weak directions near the start." Status stays numerical evidence.
- R195 (wrong period from a converged solve): confirmed by the same two solves. No new wording.
- R200 (by t5, not in the copy I read): confirmed at a second solution, same failure as solution 5 at D 6.

New rows (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, source):

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well | findings | source |
|---|---|---|---|---|---|---|---|---|---|
| Computation | period of the RT shooting solver from a predicted start | period of the flow program | Started 2.3e-5 and 2.8e-5 off, two RT solves ended SOLVED 3.9e-5 and 3.7e-5 off, with printed row errors of 1.5e-9 and 5.6e-9. A start near a converged state stays. | law | numerical evidence | solution 6, D 7.2, noise 1e-19 | 2.6e4 and 6.6e3 times the row error | | notes/SIXTH_SOLUTION_RT.md |
| Echoing period | stored log-grid period of solution 6 at D 7.4 | period of the flow program on its second grid | They agree, 8.874014998613 and 8.874014998610. | equality | numerical evidence | solution 6, D 7.4 | 2.6e-12 | | notes/SIXTH_SOLUTION_RT.md |
| Computation | period of the flow program on its first grid | period on its second grid | The first grid is low by 1.2e-8 at D 7.2 and 7.4. | law | numerical evidence | solution 6, D 7.2 and 7.4 | 1.16e-8 and 1.22e-8 | | notes/SIXTH_SOLUTION_RT.md |
| Computation | flow program's start | RT state converted by flow_period.py start | The converted state has a series residual of 0.18 on the light cone, and Newton refuses every step. | condition | numerical evidence | solution 6, D 7.2, G1 | one run | | notes/SIXTH_SOLUTION_RT.md |

## Proposed findings row

friction: an RT solve from a predicted start ends SOLVED at noise 1e-19 with row errors 1e-9 and is 4e-5 off (solution
6, D 7.2); only a second program shows it. Numerical evidence. A check against a second program belongs in the walk
before the first point, and starts should come from converged states.

## Proposed issue comment (not posted)

Solution 6 in RT form: D 7.4 (from the log-grid state) 8.8740149987726, 1.6e-10 from the flow program's second grid. D
7.2 from predicted starts: 9.246608112 and 9.246605972 (row errors 1.5e-9 and 5.6e-9), against the flow program's
9.2465691850 on its second grid (first grid 9.2465691734), so 3.9e-5 and 3.7e-5 off. No value below D 7.2 is quoted.
Numerical evidence. notes/SIXTH_SOLUTION_RT.md, raw I1326-s6low-dh370.
