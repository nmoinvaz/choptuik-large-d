# Report: which stored periods of solutions 2, 3 and 4 rest on the solver's prior alone? (#1326)

## Verdict
No test with the prior answers it: how the printed error grows with --prior marks no wrong period (ratio 1 at the last noise stage for a
period 1.0e-4 off and for a right one; 17 to 100 at noise 1e-12 for right and wrong alike). Against the flow program, 99 of the 174 stored periods of solutions 2 and 3 were computed again and one disagrees.
Solution 3 at D 3.7 has a stored error about 3.7 times too small (flow - stored -4.79e-10 on two finer grids, stated 1.3e-10).

Raw: choptuik-large-d-raw2, I1326-priorcheck-mm5, 5fe93cc2 (the table comes out of it byte for byte).

## Commits (branch wip/i1326-priorcheck)
From origin/main 424684046, oldest first:
4d0c1d32c, ab9d80182, 95579252b, 976a430fa, c973430e8, e0581f429 (the prior test); f87f4a393, 22b0fb2ed, 9e4c4a3fa, ca5f720f4,
3910eaff9, e5174da0f, 51b51aba3, 68e68b753, 3f140cbe7, b248be66f (the flow comparison); 9cf5386f1, c10555ae5, 53d3c358d (the prior
test's records); 14c35e5a2, f12846865 (FIFTH_SOLUTION_RT.md section 16); e3574c0ff (note index); 8e40feec3 (the last second-grid point).

## Commands, exit codes, decisive lines
All from the worktree root with venv-1336dd (Python 3.14.10).

| command | exit | decisive line |
|---|---|---|
| prior_check.py control (planted) | 0 | unfixed period ratio 100, fixed 1 |
| prior_check.py control --mutate=same_prior | 1 | the control fires |
| prior_check.py plot prior_check_pilot.csv --check / --mutate=ratio | 0 / 1 | matches / DIFFERS |
| flow_against_rt.py controls / --mutate=loose | 0 / 1 | both marked / NOT MARKED |
| flow_against_rt.py compare DIR --mutate=moved | 1 | solution 2 D 3.2775 moved by 1e-6: outside |
| flow_against_rt.py plot flow_against_rt.csv --check / --mutate=point | 0 / 1 | matches / DIFFERS |
| flow_against_rt.py offset ... / --mutate=label | 0 / 1 | D 5.13125: flow - stored 4.29e-18, passes / 7.58e-15, FAILS |
| wrap_prose.py --since origin/main | 0 | 0 of 451 files gained prose lines over 120 |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 4588 links checked, 0 broken |
| make_doc_index.py write, check | 0, 0 | check: pass |
| solver/proof/check_la_sites.py | 0 | 3638 sites, 0 left |
| check_csv_makers.py | 0 | 1421 tracked CSVs |

## Not done
- The prior test was not run on the 201 points: it failed its pilot.
- Solutions 4 and 5 were not compared (another run's).
- 70 stored points toward D = 3 were not compared, for time: solution 2 below D 3.0975 (49), solution 3 below D 3.17 (21).
- Five points of solution 3 above D 10 are left out: the flow program's period moves by 1e-3 there with the series' half width.
- Nine compared points of solution 2 below D 3.3 have no stored error and are judged against the grid difference alone (2e-8 to 2e-5).

## Disagreements with the repository or with a premise
- notes/FIFTH_SOLUTION_RT.md section 16 implied that a printed error that grows with the prior is a warning. It is not. Corrected on the branch.
- Stored errors do not come back from their states: solution 5 D 6 stored 1.8e-9, reread 8.7e-9; D 6.25 stored 1.4e-10, reread 3.1e-10.
- Solution 3, D 3.7: stored error too small.
- hp/data/solutions_all_D.csv drops D_solved: up to 7.6e-15 in Delta against stored errors near 1e-18.
- The flow program's grid difference is not far above 1e-15 at D 5.2 to 6.4 (3e-17 to 1.5e-15), so the D_solved correction is needed there.
- Forecasts that missed: the walks' reach (3.05 and 3.01 forecast) and their time (about 5 h forecast).

## relations.csv
- R200 sharpened: "The stated error does not show a wrong period, and neither does its growth with --prior: ratio 1 at the last noise stage
  for a period 1.0e-4 off, 17 to 100 at noise 1e-12 for right and wrong periods."
- New row: topic Computation | thing_a: periods of solutions 2 and 3 by the shooting solver | thing_b: periods by the flow program |
  relation: they agree within the stored error plus the flow's grid difference, but for solution 3 at D 3.7 | kind none | status checked |
  valid_for solution 2 D 3.0975 to 8; solution 3 D 3.17 to 8.5 | how_well 99 of 174 points; allowance at most 1e-7 above D 3.3, up to 1e-4 below | graph solver/newmath/flow_against_rt.svg | source notes/FLOW_AGAINST_RT.md
- New row: topic Computation | thing_a: radial points of the flow program's middle domains (nf) | thing_b: its error in the period toward
  D = 3 | relation: they carry the whole difference of the two grids | kind cause | status checked | valid_for solution 2, D 3.1575 |
  how_well nf 22 is 3.0e-7 from the stored period, nf 26 1.6e-8 | source notes/FLOW_AGAINST_RT.md

## Recommended tasks
- Walk solution 2 below D 3.0975 and solution 3 below D 3.17 with nf 26 or more. Why: nf carries the flow's error there. Accept: each stored point within the
  stored error plus the grid difference, and the grid difference under 1e-8. Depends on: this branch.
- Carry D_solved in solutions_all_D.csv. Accept: the 16 rows of solution 2 that the offset explains come out inside without a correction.
- Raise the stored error of solution 3 at D 3.7 to 4.8e-10. Accept: the comparison marks the point inside.

## Proposed findings row (status: checked)
A shooting solve's printed error growing with --prior marks no wrong period (ratio 1 for a period 1e-4 off). An independent flow program agrees
with 98 of 99 stored periods of solutions 2 and 3; solution 3 at D 3.7 has a stored error 3.7 times too small.

## Proposed issue comment
The printed error of the shooting solver, and its growth with --prior, marks no wrong period. The flow program, which shares no method
with it, agrees with 98 of 99 recomputed periods of solutions 2 and 3; solution 3 at D 3.7 is 4.8e-10 off against a stated 1.3e-10.
75 points are not compared, 70 of them toward D = 3.

| criterion | verdict | number |
|---|---|---|
| the prior test tells known wrong from right periods | fails | ratio 1 for a period 1.0e-4 off and for one 4e-14 off |
| planted control | passes | ratios 100 and 1; exit 1 under its mutation |
| each period within stored error + flow grid difference | 98 of 99 | solution 2: 56 of 56, 16 of them at D_solved; solution 3: 42 of 43 |
| all 105 + 69 points compared | no | 99; 70 not reached, 5 above D 10 left out |
| a period moved by 1e-6, and solution 5's old value, are marked | passes | exit 0; exit 1 under --mutate=loose |

Note notes/FLOW_AGAINST_RT.md, table solver/newmath/flow_against_rt.csv, branch wip/i1326-priorcheck. Raw: choptuik-large-d-raw2
I1326-priorcheck-mm5 at 5fe93cc2.

Recommended tasks
- Walk solution 2 below D 3.0975 and solution 3 below D 3.17 with nf 26 or more (at D 3.1575 the flow's error is in nf alone).
- Carry D_solved in solutions_all_D.csv (up to 7.6e-15 in Delta).
- Raise the stored error of solution 3 at D 3.7 to 4.8e-10.
