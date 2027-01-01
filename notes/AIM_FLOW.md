# AIM_FLOW: strength tuned near solution 2 with the frame refitted inside the run, in the flow program (D 12 and D 4, #1331)

Second program for the result of notes/AIM_TUNE.md (branch wip/i1331-aim12), made with `solver/newmath/flow_cascade`
(double-double, H on a light ray in the past light cone), which shares no code with the first one. Raw output:
`I1331-aim2p-dh610/` of the raw-data repository (second clone).

## Verdict

numerical evidence, negative. The collapse from solution 2 to solution 1 of notes/AIM_TUNE.md is **not reproduced** by this
program at D 12 or at D 4, and the program does not contradict it either: its refit of the frame works while the run is on
an orbit and is lost once the run leaves one.

| Stage | Result |
| :-- | :-- |
| 1. solution 1 at D 12, planted wrong end point | the refit keeps the frame: the refitted run equals the unplanted one to 3.7e-7 in proper time (n0 = 14 and 24), the run without it is 60 to 470 times further. It does not keep the dwell: the planted runs end at s = 13 to 14 with the refit and 11 to 12.5 without it, the unplanted one at 33 |
| 2. solution 2, D 12 | no visit to solution 1 (at most 1 extremum within 2% of its size) from 4 starts on 2 grids; the tuned ends leave solution 2 after 3 to 4 reversals and end at s = 9.1 to 10.8, the same at 45 and at 100 bisection rounds |
| 2. solution 2, D 4 | no visit from 4 starts on 2 grids; the ends come before 1.3 half periods of solution 2 |
| 3. D 4 | the planted-drift invariance holds (5.3e-8); the shift multiplier is 2.87807 against 2.879 forecast |
| 4. controls | `mutate=gain`, `mutate=drift`, `mutate=yext` fail 4, 5 and 1 of 7 checks (exit 1) at D 12 and at D 4 |
| false multipliers | 7 of 8 grids of D 12 solution 1 carry false growing multipliers, real or complex, on the first nodes; two of the four n0 grids carry one above the physical 13.32. `cascade_dd.py modes` keeps real ones only, so complex ones were invisible |

What this does and does not say about AIM_TUNE: the forecast (solution 1 for at least 8 half periods in double-double) is
not met. Three things keep this program from testing the claim. It holds the frame by a continuous drift fitted to an orbit
constant, so on no orbit the end point is off (y = -0.75 at the fifth reversal of the D 12 runs, 0.19 on solution 2);
notes/AIM_TUNE.md cuts the domain exactly at each zero. Its ends are decided by amplified noise, not by tuning (below). A
drift of e contaminates the state with about 6e-12 e of the fast mode, so a run on a drifted frame cannot dwell longer than
about 12 half periods on solution 1 (stage 1).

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

## What was built

Commands: `solver/newmath/aim_flow.py` (`calibrate`, `stage1`, `stage2`), on `cascade_dd.py` and `flow_cascade`.
Conventions: H = φ + (2/n) r φ_r on a light ray, X = r/R with R(u) the radius of the frame's cone, s = -ln R the clock, n = D - 2.
The frame cone drifts as dR/du = -κ/2 with κ = g1 (1 + e); the drift e (`set_drift`, key `plant=E:S` for a planted one) moves the
end point of the frame without changing the solution, which is the claim stage 1 tests.

The refit (`ygain=1`): at each reversal n of H at the center (from the second) the program reads y_n = ln(R_n / (c g_n)), the
distance of the frame's end point from the orbit's, and sets the drift to e = -μ y_n / b (deadbeat, clamped to 0.08), after the
loop y_(n+1) = μ y_n + b e_n of the linearized frame. The constants μ, b, c and the extremum of H at the center belong to
one orbit and come from `aim_flow.py calibrate` (a run kicked by 1e-5 against a reference): solution 1 and solution 2 each
have their own, and the refit takes the orbit whose extremum the last reversal matched.

| Solution | Grid | c = exp(lnc) as lnc | H at center, extremum | μ | b | μ forecast |
| :-- | :-- | --: | --: | --: | --: | --: |
| D 12, solution 1 | n0 18 | -0.6314442129 | 0.363781 | 2.31899 | -1.79362 | 2.31845 |
| D 12, solution 1 | n0 24 | -0.6314444008 | 0.363781 | 2.31764 | -1.79354 | 2.31845 |
| D 12, solution 1 | n0 28 | -0.6314445780 | 0.363780 | 2.31723 | -1.79416 | 2.31845 |
| D 12, solution 2 | n0 24 | -0.8252536612 | 0.5400 | | | |
| D 4, solution 1 | n0 18 | -0.4565801125 | 1.546289 | 2.87807 | -2.98491 | 2.879177 |
| D 4, solution 2 | n0 18 | -1.8083971521 | 2.901571 | 3.68528 | -8.04337 | 3.685744 |

μ is the multiplier of the shift-like mode of the half-period map (`cascade_dd.py modes`); the calibration agrees with it to
0.04% or better at n0 24 and at D 4, and 0.2% at n0 18 and 28 (D 12).

Two settings decided old run ends and were removed from the classification. The quiet cut (`qmax`, default 0.3 of quiet clock)
ended runs that dwell near an orbit with a small H at the center, and the series wall (`bigmax`, 1e3) ended runs at a size
that is normal on the way to a horizon. Stage 1 runs with neither (`qmax=1e9 bigmax=1e30`), stage 2 with `qmax=2` or `3` (a
dispersal is a quiet clock of that length) and no wall. AGENTS.md's classification is unchanged elsewhere.

## Stage 1: a planted wrong end point on solution 1

Command: `aim_flow.py stage1 STATE OUT --procs=N [--const=FILE] [--minvisit=M] [--mutate=...]`. The run starts on solution 1
with its fast mode at the amplitude that makes it leave after about 15 half periods; a drift of 1e-4 or 3e-4 is planted for
s < 0.6. Seven checks, each able to fail; the last column is the proper-time difference of the extrema of H at the center,
reversals 3 to 8, from the unplanted run.

| Grid | Run | End s | max abs dtau | dy (reversals 3 to 6) | extrema within 2% of solution 1 |
| :-- | :-- | --: | --: | --: | --: |
| D 12 n14 | unplanted | 32.86 | | | 26 |
| D 12 n14 | refit, 1e-4 | 14.11 | 1.31e-7 | 8.3e-7 | 10 |
| D 12 n14 | no refit, 1e-4 | 12.54 | 4.85e-5 | 6.2e-3 | 8 |
| D 12 n14 | refit, 3e-4 | 13.01 | 3.67e-7 | 2.4e-5 | 9 |
| D 12 n14 | no refit, 3e-4 | 11.04 | 2.25e-5 | 1.9e-2 | 7 |
| D 12 n24 | unplanted | 33.89 | | | 28 |
| D 12 n24 | refit, 3e-4 | 12.82 | 3.74e-7 | 1.4e-5 | 9 |
| D 12 n24 | no refit, 3e-4 | 10.31 | 1.75e-4 | 1.8e-2 | 7 |
| D 4 n18 | unplanted | 27.07 | | | 15 |
| D 4 n18 | refit, 3e-4 | 16.14 | 5.3e-8 | 3.0e-6 | 9 |
| D 4 n18 | no refit, 3e-4 | open 45 | 5.8e-6 | 5.5e-2 | 9 |

The bars: refit dtau below 1e-6, the run without refit 10 times further, drift left out (`mutate=drift`, the drift put in the
equation and not in the series) 100 times further than the refit, frame kept dy below 1e-4 with the refit and above 1e-3
without, and the detector finds the unplanted run's extrema. All seven pass on D 12 n14 and n24 and on D 4 n18 (exit 0, logs
`fin/s1_d12n14.log`, `s1_d12n24.log`, `s1_d4n18.log`).

What it shows: the solution does not change with the frame, and the refit keeps the frame at the orbit's (dy 1e-6 to 2e-5
against 6e-3 to 5e-2). What it does not show: a longer dwell. The runs with a planted drift end at s 13 to 14 (D 12) with the
refit and 11 to 12.5 without it. The extra fast mode comes from the drift's operator (about 6e-12 e in the state), not from the
frame's end point, so the refit cannot take it out. The forecast (end at least 20 with the refit, before 10 without it) is
not met, and neither is it at D 4, where the planted runs with and without the refit both show 9 extrema of solution 1 and the
refit one ends at a horizon (16.1) where the other goes open (45).

Controls (exit codes of the same command with `--mutate`, at D 12 n14 and at D 4 n18):

| Control | What it breaks | D 12 n14 | D 4 n18 |
| :-- | :-- | :-- | :-- |
| `--mutate=gain` | sign of the refit's gain | 4 FAIL, exit 1 | 5 FAIL, exit 1 |
| `--mutate=drift` | drift in the equation, not in the series | 5 FAIL, exit 1 | 5 FAIL, exit 1 |
| `--mutate=yext` | detector looks for the wrong height | 1 FAIL (detector), exit 1 | 1 FAIL (detector), exit 1 |
