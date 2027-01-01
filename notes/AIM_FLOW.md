# AIM_FLOW: strength tuned near solution 2 with the frame refitted inside the run, in the flow program (D 12 and D 4, #1331)

Second program for the result of notes/AIM_TUNE.md (branch wip/i1331-aim12), made with `solver/newmath/flow_cascade`
(double-double, H on a light ray in the past light cone), which shares no code with the first one. Raw output:
`I1331-aim2p-dh610/` of the raw-data repository (second clone), commit b08300dfe (the stage 1 folder `stage1_n14`
first came in with facf0d91; the folder `border` with 8d38e9aa).

## Verdict

numerical evidence, negative. The collapse from solution 2 to solution 1 of notes/AIM_TUNE.md is **not reproduced** by
this program at D 12 or at D 4, and the program does not contradict it either: its refit of the frame works while the
run is on an orbit and is lost once the run leaves one.

**The border of the tuning at D 12 is false; at D 4 it is a jump** (section "Borders: timer or jump",
`border_check.py`). At D 12 the two ends of every bracket read are one trajectory, equal in H(0) to 2e-16 on every row
up to the clock where the run called a dispersal is stopped by the quiet timer (`qmax` 2). The partner called a horizon
has a feature at X = 0.82 inside the cone at that same clock and goes on to a horizon 0.43 of clock later (2m/r 0.96).
What the bisection splits there is whether the feature crosses 0.25 before the timer runs out, not the fate of the run:
the last 2m/r is 0.0094 on one side and 0.96 on the other, and the dispersal side would have collapsed too. So the D 12
stage 2 result tests nothing against AIM_TUNE, in either sign. At D 4 the two ends are equal to clock 1.12 to 1.28 (f =
0.56 at the split of `d100a`), then one is quiet with 2m/r = 0.0000 for 3.0 of clock (`qmax` 3) and the other reaches
0.95 to 0.99: a jump, so the no-visit result stands at D 4 for the runs of this program.

| Stage | Result |
| :-- | :-- |
| 1. solution 1 at D 12, planted wrong end point | the refit keeps the frame: the refitted run equals the unplanted one to 3.7e-7 in proper time (n0 = 14 and 24), the run without it is 60 to 470 times further. It does not keep the dwell: the planted runs end at s = 13 to 14 with the refit and 11 to 12.5 without it, the unplanted one at 33 |
| 2. solution 2, D 12 | no visit to solution 1 (at most 1 extremum within 2% of its size) from 4 starts on 2 grids; the tuned ends leave solution 2 after 3 to 4 reversals and end at s = 9.1 to 10.8, the same at 45 and at 100 bisection rounds. The border is the quiet timer (above), so this row is not a test |
| 2. solution 2, D 4 | no visit from 4 starts on 2 grids; the ends come before 1.3 half periods of solution 2; the border is a jump |
| 3. D 4 | the planted-drift invariance holds (5.3e-8); the shift multiplier is 2.87807 against 2.879 forecast |
| 4. controls | `mutate=gain`, `mutate=drift`, `mutate=yext` fail 4, 5 and 1 of 7 checks (exit 1) at D 12 and at D 4 |
| false multipliers | all 8 grids of D 12 solution 1 carry false growing multipliers, real or complex, sitting on the first nodes; two of the five n0 grids (18, 28) carry one above the physical 13.32, and the shared pair of modulus 1.173 depends on nn. There are none at D 4 to D 10 on the grids tried (D 4.6 to 9.5 on one base grid, D 4.6 to 10 on the D 12 grid) and they appear at D 11 (3 rows) and D 12 (6 rows). `cascade_dd.py modes` keeps real ones only, so complex ones were invisible |

What this does and does not say about AIM_TUNE: the forecast (solution 1 for at least 8 half periods in double-double)
is not met. Three things keep this program from testing the claim. It holds the frame by a continuous drift fitted to an
orbit constant, so on no orbit the end point is off (y = -0.75 at the fifth reversal of the D 12 runs, 0.19 on solution
2); notes/AIM_TUNE.md cuts the domain exactly at each zero. Its D 12 tuned ends are one trajectory cut by the quiet
timer, so they do not move when the bisection is carried on or the integration step is halved (below). A drift of e
contaminates the state with about 6e-12 e of the fast mode, so a run on a drifted frame cannot dwell longer than about
12 half periods on solution 1 (stage 1).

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
Conventions: H = φ + (2/n) r φ_r on a light ray, X = r/R with R(u) the radius of the frame's cone, s = -ln R the clock,
n = D - 2. The frame cone drifts as dR/du = -κ/2 with κ = g1 (1 + e); the drift e (`set_drift`, key `plant=E:S` for a
planted one) moves the end point of the frame without changing the solution, which is the claim stage 1 tests.

The refit (`ygain=1`): at each reversal n of H at the center (from the second) the program reads y_n = ln(R_n / (c
g_n)), the distance of the frame's end point from the orbit's, and sets the drift to e = -μ y_n / b (deadbeat, clamped
to 0.08), after the loop y_(n+1) = μ y_n + b e_n of the linearized frame. The constants μ, b, c and the extremum of H at
the center belong to one orbit and come from `aim_flow.py calibrate` (a run kicked by 1e-5 against a reference):
solution 1 and solution 2 each have their own, and the refit takes the orbit whose extremum the last reversal matched.

| Solution | Grid | c = exp(lnc) as lnc | H at center, extremum | μ | b | μ forecast |
| :-- | :-- | --: | --: | --: | --: | --: |
| D 12, solution 1 | n0 18 | -0.6314442129 | 0.363781 | 2.31899 | -1.79362 | 2.31845 |
| D 12, solution 1 | n0 24 | -0.6314444008 | 0.363781 | 2.31764 | -1.79354 | 2.31845 |
| D 12, solution 1 | n0 28 | -0.6314445780 | 0.363780 | 2.31723 | -1.79416 | 2.31845 |
| D 12, solution 2 | n0 24 | -0.8252536612 | 0.5400 | | | |
| D 4, solution 1 | n0 18 | -0.4565801125 | 1.546289 | 2.87807 | -2.98491 | 2.879177 |
| D 4, solution 2 | n0 18 | -1.8083971521 | 2.901571 | 3.68528 | -8.04337 | 3.685744 |

μ is the multiplier of the shift-like mode of the half-period map (`cascade_dd.py modes`); the calibration agrees with
it to 0.04% or better at n0 24 and at D 4, and 0.2% at n0 18 and 28 (D 12).

Two settings decided old run ends and were removed from the classification. The quiet cut (`qmax`, default 0.3 of quiet
clock) ended runs that dwell near an orbit with a small H at the center, and the series wall (`bigmax`, 1e3) ended runs
at a size that is normal on the way to a horizon. Stage 1 runs with neither (`qmax=1e9 bigmax=1e30`), stage 2 with
`qmax=2` or `3` (a dispersal is a quiet clock of that length) and no wall. AGENTS.md's classification is unchanged
elsewhere.

## Stage 1: a planted wrong end point on solution 1

Command: `aim_flow.py stage1 STATE OUT --procs=N [--const=FILE] [--minvisit=M] [--mutate=...]`. The run starts on
solution 1 with its fast mode at the amplitude that makes it leave after about 15 half periods; a drift of 1e-4 or 3e-4
is planted for s < 0.6. Seven checks, each able to fail; the last column is the proper-time difference of the extrema of
H at the center, reversals 3 to 8, from the unplanted run.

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

The bars: refit dtau below 1e-6, the run without refit 10 times further, drift left out (`mutate=drift`, the drift put
in the equation and not in the series) 100 times further than the refit, frame kept dy below 1e-4 with the refit and
above 1e-3 without, and the detector finds the unplanted run's extrema. All seven pass on D 12 n14 and n24 and on D 4
n18 (exit 0, logs `fin/s1_d12n14.log`, `s1_d12n24.log`, `s1_d4n18.log`).

What it shows: the solution does not change with the frame, and the refit keeps the frame at the orbit's (dy 1e-6 to
2e-5 against 6e-3 to 5e-2). What it does not show: a longer dwell. The runs with a planted drift end at s 13 to 14 (D
12) with the refit and 11 to 12.5 without it. The extra fast mode comes from the drift's operator (about 6e-12 e in the
state), not from the frame's end point, so the refit cannot take it out. The forecast (end at least 20 with the refit,
before 10 without it) is not met, and neither is it at D 4, where the planted runs with and without the refit both show
9 extrema of solution 1 and the refit one ends at a horizon (16.1) where the other goes open (45).

Controls (exit codes of the same command with `--mutate`, at D 12 n14 and at D 4 n18):

| Control | What it breaks | D 12 n14 | D 4 n18 |
| :-- | :-- | :-- | :-- |
| `--mutate=gain` | sign of the refit's gain | 4 FAIL, exit 1 | 5 FAIL, exit 1 |
| `--mutate=drift` | drift in the equation, not in the series | 5 FAIL, exit 1 | 5 FAIL, exit 1 |
| `--mutate=yext` | detector looks for the wrong height | 1 FAIL (detector), exit 1 | 1 FAIL (detector), exit 1 |

## False growing modes of the half-period map

Command: `solver/newmath/false_spectrum.py MONO1 MONO2 ... --count=N` on the `.mono` files of `flow_cascade modes` (the
half-period map with its eigenvalues, complex ones included). A multiplier of modulus above 1.05 is kept when every
other grid has one within 1e-5 (relative) in the complex plane; its inner share is the part of the eigenvector's squared
norm in the first 8 entries, the innermost nodes of H. Exit 0 when every grid keeps exactly N (2k - 1 multipliers of the
solution and the one of the cone's end point). Controls `--mutate=shift`, `drop`, `loose` each exit 1. CSVs:
`fm/d12_s1.csv`, `d12_s2.csv`, `d4_s1.csv`, `d4_s2.csv` in the raw folder.

| Solution | Grids (n0, nn, nf, jn) | Kept (all grids) | Exit |
| :-- | :-- | :-- | :-- |
| D 12, solution 1 | 8 grids: n0 14, 18, 20 (`c1`), 24, 28; nn 30; nf 24; jn 6 | 13.316887, 2.318453 (inner share 0.0000) | 0 |
| D 12, solution 2 | 4 grids: n0 14, 24, 28; nn 36 | 59.109674, 19.561380, 7.242826, 2.202265 (0.0000) | 0 |
| D 4, solution 1 | n0 18, 40; nn 44 | 100.153466, 2.879177 (0.028 to 0.030, 0.020 to 0.022) | 0 |
| D 4, solution 2 | n0 18, 40; nn 44 | 64392.244, 878.336, 72.443, 3.6857 (0.014 to 0.021) | 0 |

The kept multipliers are the physical ones (mode 13.3169 of the flow of solution 1, 2.318 the shift of the cone's end
point). The false ones, D 12 solution 1 (modulus, inner share):

| Grid | False growing multipliers |
| :-- | :-- |
| n0 14 | pair 4.2177 ± 4.1310i (5.904, 0.9995); pair -0.5681 ± 1.0263i (1.173, 0.56) |
| n0 18 | real +264.15 (0.992), +38.50 (0.993); pair 1.173 |
| n0 24 | pair -2.736 ± 5.718i (6.339, 0.93); pair 1.173 |
| n0 28 | pair -4.747 ± 32.911i (33.25, 0.93); pair 1.173 |
| n0 20 | real -154.89 (0.975), +12.035 (0.973); pair 1.173 |
| nn 30 | pairs 4.2356 ± 4.1133i (5.904) and 1.0862 ± 0.1066i (1.0914, 0.94) |
| nf 24 | pair 5.904; pair 1.173 |
| jn 6 | pair 3.792 ± 1.475i (4.069, 0.999); pair 1.173 |

Solution 2: real +20.036 on n0 14 and nn 36, -39.94 (n0 24), -304.9 and -36.06 (n0 28); a pair 4.8473 ± 5.8957i (7.633,
share 0.17 to 0.24) on every grid with nn 24 and none at nn 36.

Readings:

1. The physical multipliers agree across grids to 1e-9 (real ones printed above) and have no weight on the first nodes.
   Every false multiplier of the first group (share above 0.9) sits on the first nodes, as the location check expects.
2. **A pair of modulus 1.173 (solution 1) and one of modulus 7.63 (solution 2) are the same on every n0, nf and jn grid
   and disappear or move with nn** (1.173 to 1.0914; 7.63 absent at nn 36). Their inner share is 0.2 to 0.6: they live
   across the grid, not on the first nodes. The rule of growth_flow.py (two grids differing in n0) keeps them. So does
   the way a count of growing modes from `cascade_dd.py modes` is made, except that this command keeps real multipliers
   only, so complex false ones did not show. The rate of the 1.173 pair is 0.134 per unit of s (ln|m| over the half
   period 1.194595), against 2.167 for the physical mode: it does not matter for a count of modes of the solution at D
   12 but it is a counted one for anything that needs the spectrum above 1.
3. A grid with a false real multiplier above the physical one (n0 18 and 28 at D 12, 264 and 33) ruins stage 1: the run
   is taken over by it. n0 14 and 24, whose false ones (5.90, 6.34) are below 13.3, give the stage 1 results above.
4. At D 4 no false growing multiplier appears on three grids for either solution. `--mutate=shift` of the second grid:
   exit 1.

### From which D on false ones appear

Solution 1 was followed from D 4 up by the continuation of `flow_cascade solve` (`walk/`), and `walk/fm.sh` made the
false-multiplier check (`false_spectrum.py`, count 2) on each state: the state's own grid, the same with n0 30, and the
same with nn 44. Two base grids: the D 4 grid (n0 18, nn 36, nf 26, k 64) for D 4.6 to 9.5, and the D 12 grid (n0 24,
nn 24, nf 18, k 50) for D 4.6, 6, 8, 9, 10, 11. Each row is an exit 0 of `false_spectrum.py` (the grids keep exactly the
two multipliers of the solution and the shift one); the last column counts the multipliers of modulus above 1.05 that
some grid has and another does not (CSVs `fm/walk_D*.csv`).

| D | Base grid | Physical (kept on all grids) | False growing multipliers |
| --: | :-- | :-- | --: |
| 4.6, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 9.5 | D 4 grid | 61.92, 49.36, 39.50, 33.07, 28.59, 25.29, 22.78, 20.81, 17.92, 16.83 (shift 2.77 to 2.37) | 0 |
| 4.6, 6, 8, 9, 10 | D 12 grid | 61.92, 33.07, 20.81, 17.92, 15.91 | 0 |
| 11 | D 12 grid | 14.44 (shift 2.335) | 3: real -2.868 (n0 24), -2.768 (nn 44), both share 0.997; -50.18 (share 0.93) on n0 30 |
| 12 | D 12 grid | 13.32 (shift 2.318) | 6: pairs of modulus 6.34 and 1.173 (n0 24), reals +71.7, +29.5 and the 1.173 pair (n0 30), pair 5.93 (nn 44) |

The D 12 grid has no false growing multiplier up to D 10 and has them at D 11 and 12, so the false ones belong to D, not
to a coarse grid. They have the inner share of 0.93 and above that the location check expects. A false multiplier larger
than the physical one (-50.18 at D 11, +71.7 at D 12) sits on n0 30. The pair of modulus 1.173 is absent at nn 44. D
10.5 to 10.9 were solved on the way (`walk/sp12/`) and not checked. D 10 from D 9 and D 10.75 from D 10.5 did not
converge in one step of the continuation (`walk/s1_D10_from_D9_failed.log`, `walk/sp12/D10.75.log`) and were reached
with steps of 0.25 and 0.1. A step down from the D 12 state to D 11.75 did not converge either (series residual 5 at the
start): the D 11 state comes from the walk up. Controls at D 11 (`false_spectrum.py` on `fm_D11sp12`): `--mutate=shift`,
`drop` and `loose` each exit 1. At D 6 `shift` and `drop` exit 1 and `loose` exits 0, since nothing there is false to
keep. So a count of growing modes of the solution from `cascade_dd.py modes` at D 11 and above must use the two-grid
rule of `false_spectrum.py` (n0 and nn both varied), on complex multipliers as well, and the n0-only rule of
growth_flow.py does not remove the pair of 1.173 at D 12.

## Stage 2: solution 2 plus a growing mode, tuned in its strength

Command: `aim_flow.py stage2 STATE MODES OUT --idx=K --eps=E [--norefit] [--family=mode] [--const=FILE]`. Start: (1 + x)
times (solution 2 plus E times its mode K, the double-double eigenvector of `cascade_dd.py modes`), the family of
notes/AIM_TUNE.md, with `--family=mode` only E (1 + x) of the mode scaled. x is bisected over [-1e-2, 1e-2] on the class
of the end (horizon against dispersal), 100 rounds, the coefficient held as a 40-digit decimal and parsed as a
double-double. The run carries the refit of both orbits (solution 1's and solution 2's constants of the calibration
above); `--norefit` holds the end point. The visit is the longest run of extrema of H at the center with alternating
sign and height within 2% of 0.36378 (solution 1). Exit 0 needs a run of 8 or more. Forecast: at least 8.

D 12, grid n0 24 (nn 24, nf 18, jn 4), the result of each start (raw `I1331-aim2p-dh610/s2g`, `s2f`):

| Start (mode K of 59.11, 19.56, 7.24, 2.20) | Refit | x at the boundary | End of the tuned runs, lo / hi (clock) | Extrema of solution 2 run | Solution 1 run | Exit |
| :-- | :-- | --: | :-- | --: | --: | --: |
| K 2 (7.24), E 1e-3, n0 24 | yes | -1.065e-7 | dispersal 9.776 / horizon 10.206 | 3 | 0 | 1 |
| K 2, E 1e-3, n0 14 (45 rounds) | yes | -1.065e-7 | dispersal 9.776 / horizon 10.206 | 3 | 0, 1 | 1 |
| K 2, E 1e-3, n0 24 (45 rounds) | yes | -1.065e-7 | dispersal 9.776 / horizon 10.206 | 3 | 0 | 1 |
| K 2, E 1e-3, n0 24, each step cut in two (60 rounds) | yes | -1.065e-7 | dispersal 9.776 / horizon 10.205 | 3 | 0 | 1 |
| K 2, E 1e-3, n0 24 | no (held) | -1.103e-7 | dispersal 9.813 / horizon 10.242 | 3 | 0 | 1 |
| K 2, E 1e-4, n0 14 (45 rounds) | yes | -6.98e-9 | dispersal 9.648 / horizon 9.099 | 4 | 0, 1 | 1 |
| K 2, E 1e-4, n0 24 (45 rounds) | yes | -4.09e-9 | dispersal 10.000 / horizon 10.756 | 4 | 0 | 1 |
| K 0 (59.11), E 1e-3, n0 24 | yes | -1.303e-5 | dispersal 9.819 / horizon 10.248 | 3 | 0 | 1 |
| K 2, E 1e-3, n0 24, `--family=mode` (only the mode's strength scaled) | yes | none: both ends horizon in [-1e-2, 1e-2] | | | | 2 |
| K 1 (19.56), E 1e-3, n0 24 | yes | none: both ends horizon in [-1e-2, 1e-2] | | | | 2 |
| E 0 (rounding), n0 14 and 24 (45 rounds) | yes | 0 (rounding) | dispersal 15.0 / horizon 17.6 and 19.0 | 8 to 12 | 0, 1 | 1 |

The best visit to solution 1 is one extremum (two starts, one side each), and the bracket ends on a dispersal and a
horizon. The mode index that starts the run changes x at the boundary and nothing else.

What the reversals of the central field do (tuned ends of K 2, E 1e-3, n0 24; `s2g/reversals_d12.csv`, command
`aim_flow.py reversals`):

| Reversal | Clock s | H at center | Interval | Orbit |
| --: | --: | --: | --: | :-- |
| 1 | 1.256 | -0.5400 | | solution 2 |
| 2 | 2.707 | +0.5399 | 1.451 | solution 2 |
| 3 | 4.154 | -0.5382 | 1.447 | solution 2 |
| 4 | 5.535 | +0.5040 | 1.381 | none |
| 5 | 7.261 | -0.4123 | 1.726 | none |
| end | 9.78 or 10.21 | | | |

Solution 2's half period is 1.4513 and solution 1's 1.1946. The run follows solution 2 for three reversals, leaves it at
the rate of its mode of multiplier 7.24 (E 1e-3 times 7.24^3.5 is about 1), and is on no orbit at the fourth and fifth
reversals. The refit's y, read at the reversals 2 to 5, is -0.194, -0.190, -0.141 and -0.747: the frame is held to 0.2
while the run is on solution 2, and lost at the fifth reversal, where there is no orbit to refit to. The H extremum
after the fifth, 0.41, is not 0.364.

Readings.

1. **The bisection does not find a critical dwell.** On the same grid (n0 24, K 2, E 1e-3) a bracket of width 5.7e-18
   (45 rounds, `a24e3r45`) and one of 2e-32 (100 rounds, `a24e3`) have ends at the same clocks, 9.775691 (dispersal) and
   10.205958 (horizon), to the digits printed, and x* agrees to 4e-10 (relative). A run tuned to a critical solution
   lives for a time that grows with the digits of x; these two ends do not, because the dispersal end is the quiet
   timer: it stops at 7.7814 + 2 (`border_check.py`), and the run it is cut from is the horizon end's. x* is reproduced
   to 1e-7 between n0 14 and 24 (-1.06542e-7, -1.06515e-7), the ends to 0.005%. Integration noise of order 1e-14 (the
   adaptive scheme's tolerance, times 59^n) would also cap the digits of x that count, at about 8 half periods. A rerun
   with each step cut in two (`--refine=2`, 60 rounds from the bracket of `a24e3`, `s2g/a24e3f2.csv`) ends at 9.775691
   (dispersal, as before to all digits) and 10.205203 (horizon, 10.205958 before): the timer end does not move, and the
   horizon end moves by 7.5e-4 with the step. The cap is not the step size.
2. **The refit does not matter at this stage.** With the end point held (`--norefit`) the run leaves solution 2 at the
   same reversal, the ends are at 9.813 and 10.242, 0.4% from the refitted runs'. The frame is not what ends these runs.
3. **Three growing modes and one tuned number.** Solution 2 has 59.11, 19.56 and 7.24. The start has 1e-3 of one of
   them, the rest at rounding, and 1 - 1e-7 of the amplitude of the tuned one; the mode of multiplier 19.56 does not
   bracket at all (the ends are both horizons), the one of 59.11 brackets at x = -1.3e-5. The run leaves solution 2
   along whichever is largest. AIM_TUNE.md tunes at a start that the refit keeps on an orbit.
4. **A run with nothing added stays near solution 2 for 8 to 12 reversals** (E 0, ends at 15 to 19 clock). So the three
   reversals above are the growth of the added mode and not a defect of the frame.

The forecast (solution 1 for at least 8 half periods) is not met and neither is the weaker one (at least 2 on solution 2
is met, a visit to solution 1 is not). The program says nothing against AIM_TUNE: it does not follow the run after it
has left solution 2, as described in the verdict.

D 4 (n0 18, nn 36, nf 26, k 64; solution 2 has multipliers 64392, 878, 72.4, 3.69 with the last the shift of the frame):

| Start | Grid | x at the boundary | End lo / hi (clock) | Extrema lo / hi | Solution 2 run | Solution 1 run | Exit |
| :-- | :-- | --: | :-- | :-- | --: | --: | --: |
| K 1 (878), E 1e-4 | n0 18 | -2.463e-3 | dispersal 4.851 / horizon 1.537 | 1 / 3 | 0 | 0 | 1 |
| K 1, E 1e-3 | n0 18 | -3.600e-3 | dispersal 4.767 / horizon 1.404 | 1 / 1 | 0 | 0 | 1 |
| K 1, E 1e-3 | n0 40 | -8.238e-3 | dispersal 4.592 / horizon 1.170 | 1 / 4 | 0 | 0 | 1 |
| K 1, E 1e-4 | n0 40 | none: both ends horizon | | | | | 2 |
| K 2 (72.4), E 1e-4 | n0 18 | none | | | | | 2 |
| E 0 | n0 18 | none | | | | | 2 |

Nothing beyond 1.3 half periods of solution 2 (3.848) at any start. At 1e-4 the same grid gives the dispersal end
4.851433 at 45 and at 100 rounds and the horizon end 1.443 and 1.537: the dispersal side does not move, the horizon side
does, so the observation of D 12 holds less cleanly. The multiplier of the mode used (878) leaves solution 2 in under
one half period if the start is not tuned in the other two modes (64392 and 72.4) to 1e-8. So two or three numbers are
tuned with one: the forecast "stays near solution 2 for at least 2 half periods" is not met; "no visit to solution 1"
is.

Controls of stage 2:

| Control | What it breaks | Result |
| :-- | :-- | :-- |
| `--norefit` | end point held | the run leaves solution 2 at the same reversal (D 12 row 3) |
| `--mutate=yext`, `gain` | detector height, sign of the refit | no visit either way, exit 1: not a discriminating control, since no run exits 0 |
| detector of a visit | finds 26 (D 12) and 15 (D 4) extrema on the unplanted run of stage 1 | exit 1 with `--mutate=yext` there |

Stage 2 has no run that exits 0, so its own pass criterion has not been seen to fire. The detector on the same height
and with the same tolerance is the one of stage 1, where it does.

## Stage 3: D 4

Setup: solution 1 (half period 1.7227262) and solution 2 (3.848154) of notes/CASCADE_DD.md on n0 18, nn 36, nf 26, k 64,
the calibration of the table above, and `qmax=3 bigmax=1e30`. Results:

| Item | Result |
| :-- | :-- |
| multiplier of the shift-like mode, solution 1 | 2.87807 from the refit's y loop (`calibrate`), 2.879177 from `cascade_dd.py modes` (0.04% apart); forecast 2.879 |
| planted drift 3e-4 with the refit, against unplanted | 5.3e-8 in proper time (1e-4: 1.9e-8); without the refit 5.8e-6, with its sign turned 2.9e-5 |
| the frame kept (y at reversals 3 to 6) | 3.0e-6 with the refit, 5.5e-2 without |
| unplanted solution 1 run | 15 extrema of solution 1 in a row, ends at horizon at s = 27.07 (15.7 half periods) |
| solution 2, tuned strength, refit | no visit to solution 1, run of solution 2 of 0 (table of stage 2) |

At D 4 the planted runs with and without the refit both show 9 visits: the frame error of the run without the refit
costs the run nothing at the scale of the end (open at 45 against a horizon at 16.1 with the refit). The earlier D 4
runs of flow_cascade that held the end point missed solution 1 (notes/CASCADE_DD.md); the unplanted D 4 run here shows
15 visits with the end point fitted from the start, so at D 4 the missing visit of those runs was left to the end point,
as found there, and stage 2 is a different question (nothing on solution 2 lasts beyond 1.3 half periods).

## Scoring of the forecasts

| Forecast | Result | Scored |
| :-- | :-- | :-- |
| D 12: the run reaches solution 1 | no visit (best one extremum) | wrong |
| D 12: at least 8 half periods on solution 1 in double-double | none | wrong |
| D 12: growth of the bracket's ends 13.32 per half period | not measurable: the ends do not follow the bracket | wrong |
| D 12: 1 to 2 half periods near solution 2 | 3 reversals (about 2.5 half periods) for K 2, E 1e-3 | wrong by one |
| Stage 1: refit end at least 20 | 13.0 and 12.8 (n0 24 and 14) | wrong |
| Stage 1: no refit ends before 10 | 11.0 and 10.3 | wrong, near |
| Stage 1: refit equals unplanted to 1e-6 | 3.7e-7 (D 12), 5.3e-8 (D 4) | right |
| Stage 1: `mutate=gain` ends before 10 | ends at 10.28 (D 12 n0 14; 9.76 at D 4); four checks fail | wrong by 3% on the end clock, the control fires |
| Stage 1: `mutate=drift` fails the invariance by more than 1e-4 | 0.111 in proper time | right |
| Stage 1: runs on n0 28 | n0 28 has its own false pair 33.25 and fails; n0 14 and 24 pass | wrong premise (the forecast said n0 14 and 28 lack false partners) |
| D 4: shift multiplier 2.879 within 1% | 2.87807 and 2.879177 | right |
| D 4: refit equals unplanted to 1e-6 | 5.3e-8 | right |
| D 4: at least 12.3 half periods on solution 1 | 15 extrema in the unplanted run (not at x1 = 1e-24) | right in size, different run |
| D 4: no visit from solution 2 (65%) | none | right |
| D 4: at least 2 half periods near solution 2 | none (1.3 at most) | wrong |

## Borders: timer or jump

The bracket that stage 2 ends on has two runs, `TAG_end_lo` (a dispersal) and `TAG_end_hi` (a horizon). A dispersal is
declared by the program when nothing above |p X| = 0.25 lies inside the cone and f is above 0.8 for `qmax` of clock; a
horizon when f falls below 0.05. notes/AIM_TUNE_D4.md ("The domain must reach past the end point") found that a run cut
where the data end is split from the horizons by the bisection with no border behind it. The same test here, on the
stored end runs only (no new run), is `border_check.py`, which reads `.rec` files (clock, H(0), min f, core) of the two
ends and says `timer` when they are one trajectory and the lower end is stopped by the quiet clock while the upper one
has a feature in the cone, and `jump` when they part on a row before the quiet clock starts and one is quiet at f above
0.99 while the other reaches a horizon.

Command, from the repository root, with the raw-data repository cloned beside it (exit 0):

```
python3 solver/newmath/border_check.py ../choptuik-large-d-raw2/I1331-aim2p-dh610/border \
    a24e3:2:timer a24e3nr:2:timer a24i0:2:timer d100a:3:jump d100b:3:jump n40b:3:jump b1e-4:3:jump --csv=border.csv
```

Its controls: `--mutate=swap` (ends exchanged) exits 1, `--mutate=qmax` (timer read with `qmax` plus 1) exits 1.

| Run | D | grid, start | lo end (clock) | quiet since | quiet length | last 2m/r at lo end | hi end (clock) | hi last 2m/r | hi core at lo end | first row apart | max \|dH\| before | reading |
| :-- | --: | :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | :-- |
| `a24e3` | 12 | K 2, E 1e-3, n0 24, refit | 9.7757 | 7.7814 | 1.994 | 0.0094 | 10.2060 | 0.9596 | 0.8187 | none | 1.1e-16 | timer |
| `a24e3nr` | 12 | K 2, E 1e-3, n0 24, end point held | 9.8133 | 7.8181 | 1.995 | 0.0094 | 10.2421 | 0.9502 | 0.8187 | none | 1.1e-16 | timer |
| `a24i0` | 12 | K 0, E 1e-3, n0 24, refit | 9.8189 | 7.8248 | 1.994 | 0.0094 | 10.2484 | 0.9540 | 0.8187 | none | 2.2e-16 | timer |
| `d100a` | 4 | K 1, E 1e-4, n0 18 | 4.8514 | 1.8536 | 2.998 | 0.0000 | 1.5374 | 0.9522 | 0.0010 | 1.2833 | 0.0e+00 | jump |
| `d100b` | 4 | K 1, E 1e-3, n0 18 | 4.7669 | 1.7691 | 2.998 | 0.0000 | 1.4044 | 0.9932 | 0.0059 | 1.2829 | 0.0e+00 | jump |
| `n40b` | 4 | K 1, E 1e-3, n0 40 | 4.5920 | 1.5956 | 2.996 | 0.0000 | 1.1699 | 0.9541 | 0.0000 | 1.1224 | 0.0e+00 | jump |
| `b1e-4` | 4 | K 1, E 1e-4, n0 18 (45 rounds) | 4.8514 | 1.8536 | 2.998 | 0.0000 | 1.4431 | 0.9933 | 0.0081 | 1.2833 | 6.3e-14 | jump |

"First row apart" is the clock of the first row where the two ends differ in clock or in H(0) by more than 1e-12
("none": they agree on every row of the lower end). The refit and the no-refit runs of K 2, E 1e-3 (`a24e3nr`) and the
run from the other start (`a24i0`) read the same as `a24e3`. The core of the horizon end at the clock where the lower
end stops is 0.8187 for the three D 12 runs: a feature at X = 0.82 is already inside the cone, and the lower end has
none on its last row, while H(0) of the two differs by 1e-16. So at D 12 every 'dispersal' of stage 2 (qmax 2) is the
timer, and the partner shows that the same trajectory collapses. At D 4 the two ends are equal on every row until 1.12
to 1.28 (863 rows for `d100a`, bit for bit in three of the four), where the integrator's step choice first differs; the
lower end is then quiet from 1.6 to 1.9 for 3.0 of clock with 2m/r = 0.0000 and the upper one is at 0.95 to 0.99 by 1.2
to 1.5. That is a jump of the class at a split of x below its stored digits (1e-19), at f = 0.56 for `d100a` at the
split (near the edge of a collapse, where the noise of the integrator, not x, may decide which side a run falls). It is
not a timer: the lower end is quiet for 3 of clock with nothing in the cone and f = 1.

What is not shown: the dispersal side at D 12 was not continued past the timer (one run with `qmax=1e9` would do it);
the reading that it would collapse rests on its equality to the horizon end to 2e-16 up to the timer. The D 4 lower ends
were not continued either.

## What is not done

1. Stage 2 at D 12 with a classifier that has no timer (a run is a dispersal only when its field has left the cone and
   stays away, or a horizon only when f falls below 0.05 over a run continued to `smax`). Its border is false now.
2. No exact cut or rescale of the frame at a reversal (the refit here is a continuous drift with a clamp of 0.08 per
   reversal, on orbit constants). While the run is on no solution only the geometry could hold the frame, and nothing
   here does. So the claim of AIM_TUNE.md (the visit to solution 1 after 3 to 6 half periods on neither solution) is
   untested in this program, not contradicted.
3. Solution 2 with a second tuned number (two of its three modes tuned).
4. D 12 with mode K 3 (the shift-like one) and with E above 1e-3; K 1 has no bracket in [-1e-2, 1e-2].
5. The D 4 runs at other E, and at n0 40 (done for 1e-3 and 1e-4 only).
6. D 10.5 to 10.9 on the D 12 grid were solved and not checked for false multipliers; D 11 is the first checked D with
   false ones (D 10 has none), so the onset lies in (10, 11].
7. Solution 2 at D 4.6 to 10: the false-multiplier walk follows solution 1 only.
