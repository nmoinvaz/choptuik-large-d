# AIM_FLOW: strength tuned near solution 2 with the frame refitted inside the run, in the flow program (D 12 and D 4, #1331)

Status: in progress. A second program for the result of notes/AIM_TUNE.md (branch wip/i1331-aim12, win2), made with
`solver/newmath/flow_cascade` (double-double, H on a light ray in the past light cone), which shares no code with it.

## Forecast

Written at 2027-01-01 10:27 UTC, before any run of this program at D 12. What exists: the flow program and its D 4
runs (notes/CASCADE_DD.md), where the end point of the frame was held, and notes/AIM_TUNE.md's numbers for D 12.

The run: D = 12, solution 2 plus 1e-3 of a growing mode, times 1 + p, with p the one tuned number. The frame is refitted
inside the run at each reversal of the field at the center.

| Question | Forecast |
| :-- | :-- |
| the run reaches solution 1 | yes, half period 1.194595 in s |
| half periods on solution 1 | at least 8 in double-double |
| growth of the difference of the two ends of the bracket | 13.32 per half period (AIM_TUNE: 13.32 to 13.36) |
| half periods near solution 2 | 1 to 2 (its fastest mode grows by 59 per half period at 1e-3) |

Not forecast yet: the D 4 run. Its forecast is written and committed before its runs.

### Stage 1: a planted wrong end point on solution 1 at D 12

Written at 2027-01-01 11:50 UTC, before the stage 1 runs (`aim_flow.py stage1`). What was seen before, in development
runs that are not results: the amplitude of the shift-like mode in the state is about 200 times the planted drift, a
refit on that amplitude damps it by about 15 per two half periods at small size, and the fast mode of the base grid's
map has two false partners (multipliers -154.9 and 12.04, on the first nodes) that the grids with n0 = 14 and 28 do not
have, so the runs use n0 = 28.

The run: solution 1 at D 12 on n0 = 28, drift 3e-4 in the cone while s < 0.6, the amplitude of the fast mode x1 bisected
between a collapse and a dispersal, with and without the refit (drift set at each half period from the amplitude of the
shift-like mode).

| Question | Forecast |
| :-- | :-- |
| with the refit, end clock of the two ends of the last bracket | at least 20 (16 half periods of 1.1946) |
| without the refit, same bisection | both ends end before s = 10 |
| the refitted run against the unplanted one (H at the center against proper time, extrema) | equal to 1e-6 |
| `mutate=gain` (refit with its sign turned) | ends before s = 10, like no refit |
| `mutate=drift` (drift in the equation, not in the series) | the invariance fails: H at the center differs from the unplanted run by more than 1e-4 |


### Stage 3: the same program at D 4

Written at 2027-01-01 13:01 UTC, before any run of this program at D 4. What exists: the D 4 orbits and modes of
notes/CASCADE_DD.md (solution 1: half period 1.7227262, modes 2.674078 and 0.613855 per unit of s; solution 2: 3.848154,
modes 2.877418, 1.761371, 1.112950, 0.338987), and the D 12 runs of this note, in which the stage 2 borders are not yet
settled. The dispersal cut (0.3 of quiet clock) and the abort on series entries above 1e3 decided some D 12 borders, so
the D 4 runs use `qmax=3 bigmax=1e30`. The D 4 results of the other program have not been read.

| Question | Forecast |
| :-- | :-- |
| multiplier of the shift-like mode on solution 1, measured from the refit's y loop | exp(0.613855 × 1.7227262) = 2.879, within 1% |
| refitted run on a planted drift against the unplanted run (extrema of H at the center against proper time) | equal to 1e-6 in proper time |
| solution 1 with x1 = 1e-24 and the refit: half periods before it leaves | at least 12.3 (held end point, notes/CASCADE_DD.md) |
| solution 2 start, strength tuned, refit from the start: a visit to solution 1 (an extremum of H at the center within 2% of solution 1's, after solution 2 is left) | no, with about 65% confidence |
| the run stays near solution 2 | at least 2 half periods of 3.848 |
