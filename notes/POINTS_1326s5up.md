# Solution 5 on 48 points above D 45 (#1326)

Status: draft, numerical evidence. Rows come from `hp/points_walk.py` (ladder_reduce.py walk, kf 5, 9, 13, tail tied to
the state's own quotients) and are tabled by `hp/fourth_solution_low.py points`. They are independent checks of the
series solver's solution 5, not the table of record.

## Cost

One 48-point solve at one thread costs 7900 s for the kf 5 stage, so about 5 h per D with kf 9 and 13. A start from the
old-tail 32-point states (D 120) converges only linearly and gave no root in 10737 s.

## sixth_grid.py on solution 5 (hp/sixth_grid.py of wip/i1326-s6-all, ce90a8c29)

It holds the weak directions of one Jacobian. Solution 5 at D 46 has a slow direction of rate 1005 that they do not
contain, so no step converges. The run from the stored state is a null check.

| start | target | guess miss in Delta | result |
|---|---|---|---|
| D 46, 48 points | D 46 | 0 | solved, change 3.8e-33, 439 s |
| D 46, 48 points, `--mutate=ties` | D 46 | 0 | exit 1, not solved (Delta does not move) |
| D 46 | D 47 | 1.5e-2 | fails at once |
| D 47 and D 74 | D 46 | 1.6e-5 | fails, \|F\| 6.6e-4 then 6e6 |
| D 46 and D 47 | D 46.5 | 4.5e-5 | fails, \|F\| 2.3e-7 then 6e3 |
| D 46 and D 47 | D 46.01 | 1.8e-6 | Delta 1.90236207788, \|F\| stalls at 1e-11, fails |

## Last node

The states have last node 0.7. Solving one D again at 0.8 (`form_s.py relayout --add 0.8`) is not done yet.
