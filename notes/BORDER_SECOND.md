# Second tuned border at D = 4

## Forecast (written before any run of border_second.py, 2027-01-01)

Read before writing this: the section "The domain must reach past the end point" of notes/AIM_TUNE_D4.md and the
three numbers of the task (gap ratio 0.1786, separation 100.15, 6 or 7 half periods). No table of aim_tune_d4.

Programs: the evolution of solver/newmath/family_referee.py (h = d(r phi)/dr on outgoing cones, X = r/R), started
from stored solutions of raw I1326-flow-low-mm5 and I1326-flow-mm5. 2m/r = 1 - gbar/g (checked: solution 1's
largest over its period comes out 0.5326 against the note's 0.53283).

## Test 3, known case: solution 1 times (1+p), double precision

| quantity | forecast |
|---|---|
| the grid error of the map puts the fixed point of the discrete map 1e-7 to 1e-5 from the stored state | p* of that size, not 0 |
| half periods followed on solution 1 after bisection of p to the last bit | 6 (range 4 to 8) |
| ratio of successive u gaps between central zeros | 0.1786 within 0.5 % |
| separation of the two sides per half period | 100.15 within 2 % (range 1 to 4 %) |
| the difference of the two sides | smooth growth from 1e-16 up; a flat floor at 1e-16 to 1e-13 first is possible if the edge at the cone amplifies rounding |
| the control (a flip of the bracket: two sides of equal sign) | must show no smooth growth |

Risk: the notes say an error that is not smooth grows by 1e4 per half period near the cone. If the edge sits on
the cone, double precision may end the run below 3 half periods. Then the edge goes beyond the cone (margin) or the
code goes to double-double.

## Test 4, solution 2 + eps mode, times (1+p)

| start | forecast |
|---|---|
| eps = -1e-3 of mode 2 | a border exists; leaves solution 2 within one half period; 4 to 7 half periods on solution 1 |
| eps = -1e-5 of mode 2 | same border as -1e-3 to within the growth of mode 2 (it is the same unstable manifold); half periods on solution 2 longer by ln(100)/(rate of mode 2 x half period) |
| eps = -1e-4 of mode 3 | border exists; 3 to 6 half periods on solution 1 |
| eps = +1e-3 of mode 2 | border present only with a domain that reaches past the end point (margin > 1); if it passes the end test, 3 to 6 half periods on solution 1 |
| the two sides separate by | 100.15 per half period on solution 1 (within 3 %), the growth of solution 2's mode along solution 2 |
| gap ratio on solution 1 | 0.1786 within 1 % |
| double precision ends before 3 half periods on solution 1 | 35 % probability; then double-double in Rust |

## Cost

One half period on one grid (N = 16): a few seconds in numpy. A bisection of 55 steps over 10 half periods: 1 to 3 h
single process at N = 16. Whole task: 10 h cap; I expect tests 3 and 4 in double by hour 5 and a double-double
decision by hour 6.

## Forecast of the double-double runs (written 2027-01-01 18:01 UTC, before any of them)

- S2, eps = -1e-3 of mode 2, margin start 1.75, N = 16 on G2: bisection from a bracket of +-1e-13 around the double
  border (q = 0.9999918995539686) to the last bit of the double-double q, about 62 steps at 60 to 150 s each on this
  loaded machine: 1.5 to 2.5 h.
- The border stays inside the bracket, with p* within 1e-13 of the double one.
- The difference of the two sides shows the S2 exit (ratio near 878, then a transition ratio), then 5 or more
  successive ratios within 5% of 100.15. Test 2 passes. Gap ratios of the last zeros are 0.1786 within 1%.
- The last ten runs on the two sides end at 2m/r near 0 (disp) and near 1 (hole), with the domain not yet used up
  (Xc below 1 at the last zero).

# Results

## Verdict

The first claim holds: a collapse tuned next to solution 2 has a border, and on it the run leaves solution 2 and
follows solution 1. The other two claims are only partly supported here. It follows solution 1 for 4 half periods
that I can show, not 6 or 7, and the difference of the two sides grows by 100 per half period within 2.3 % there, not
2 %. Test 2 as written before the run fails on the solution 2 border (two ratios of the departure from solution 2,
3.19 and 128.6, are not growth factors of either solution). It passes only with a window chosen after seeing the data.

| test | known case, solution 1 | border next to solution 2, eps = -1e-3 of mode 2 |
|---|---|---|
| 1, ten nearest runs end at 2m/r 0 below and 1 above | pass (disp 0.0002 to 0.16, hole 0.989 to 1.0000; with cone-following cuts disp 0.0000 x10, hole 0.98 to 1.0000) | pass (disp 0.0000 x10, hole 1.0000 x8 and 0.9757, 0.9900) |
| 1, cone inside the domain (fit, `fitdd`) | pass with cone-following cuts; fails with the cone on the edge (by construction, see below) | pass |
| 2, smooth growth of the difference | pass (`S1_N16_G2_dd`, 12 ratios 100.10 to 101.04) | fail as defined; pass post hoc (4 ratios 97.8 to 102.3) |
| 3, known case: gap ratio 0.1786, separation 100.15 | pass (gap ratio 0.17858 over 12 zeros; separation within 0.9 %, 11 of 12 within 0.1 %) | not applicable |

The result rests on test 3 for the method and on tests 1 and 2 for the border. Only one of the four starts of the task
ran to a border (eps = -1e-3, mode 2). The others are not done.

## What was run

Program: `solver/matter/border_second.py` (family_referee's flow evolution, a fixed schedule of cuts per zero, the
bisection in double precision) and `solver/matter/border_second_dd/` (the same evolution in double-double, Rust,
multidouble 10.11.0, a bisection with the quarter points in 3 threads). Every table below comes from
`solver/matter/border_second.csv`, which `border_second.py checkdd PREFIX --case=NAME` (double-double) and
`border_second.py border ... --case=NAME` (double) write. No code of aim_tune*.py is used.

Each run ends at the zero where its central 2m/r drops (disp) or where 2m/r reaches 1 (hole). The two sides of the
bracket are the nearest pair of q = 1 + p the bisection found. The difference of the two sides at zero k is the largest
|H_hi - H_lo| over the nodes of the state at that zero. Cutting the domain at a ray is exact, since the data inside a
ray never depend on what is outside it; the schedule of cuts (Xe, core, dt per zero) is made once from a fresh run and
then held, so that q to the state at zero k is a smooth map.

A schedule that repeats Xe = 1 does not follow the cone of solution 1, which drifts inward (X_c 0.945, 0.66, 0.34, 0.096
at zeros 3 to 6). The first double-double run of the solution 2 border used one, lost resolution after about two gaps on
solution 1, and is void (`S2_em3_mode2_N16_G2_dd_old_schedule_VOID` in the CSV, kept for the record). The run that
counts uses a hybrid schedule of two fresh runs: the entries for zeros 1 to 6 from a double run at q =
0.9999918995539686 with the cone fit allowed up to rms 0.03 (`--fit_max`), then the steady entry of solution 1 with
cone-following cuts (Xe 0.4213, core 0.06881, dt 9.97e-5) repeated. The double runs on N = 16 and N = 20 of the solution
2 border before it used schedules of the first kind, so their failure of test 2 is in part this fault.

## Test 3, the known case (solution 1 times 1 + p)

| run | p* | width of the last bracket | zeros (disp, hole) | ratios of the difference | gap ratios | test 2 |
|---|---|---|---|---|---|---|
| N 16, G2, double-double, Xe = 1 schedule | 2.1215e-8 | 3.6e-28 | 15, 15 | 101.04, 100.25, 100.21, 100.14, 100.15, 100.15, 100.15, 100.15, 100.16, 100.16, 100.17, 100.10 | 0.17858 over 12 successive | pass |
| N 16, G2, double-double, cone-following cuts | -4.4067e-8 | 6.8e-20 | 7, 5 | 103.45, 100.29, 100.18, 103.24 | 0.17859, 0.17856, 0.17833 | pass |
| N 20, G3, double | -3.1269e-9 | 6e-16 | 9, 8 | 14.8, 95.7, 100.11, 100.16, 100.13, 98.2, 37.7 | 0.17858 | pass |

Expected before the run: 6 (4 to 8) half periods, gap ratio 0.1786 within 0.5 %, separation 100.15 within 2 %. The
double-double run gives 12 successive ratios within 0.9 % of 100.153 = exp(2.674077670 x 1.7227262011139108), 11 of them
within 0.1 %, and 12 gap ratios within 0.03 % of 0.17858. The run with cone-following cuts is coarser (2 of its 4 ratios
are 3 % off) because its bracket is 8 orders wider. The p* of the two double-double runs differ by 6.5e-8: the schedule
is part of the map, and p* is the fixed point of the discrete map, as forecast (1e-7 to 1e-5).

Planted control: `--kick q0,k,a` scales the state at zero k by 1 + a for q at or above q0, which makes a jump border at
q0. `S1_N16_G2_dd_planted_kick` (bracket width 4.2e-35): differences 0, 1.5e-3, 0.195. Test 2 fails as required
(`checkdd --mutate=kick`, exit 1). `border_second.py selftest` (a smooth difference passes, a floor that then jumps
fails, a kink fails) exits 0. The control of the forecast that flips the bracket was not needed once the kick existed.
A control that varies the time step with q (`--mutate=adaptive`) passed test 2, so it is not a false border; it is
not a control and is not used.

## The border next to solution 2 (eps = -1e-3 of mode 2, N 16, G2, double-double)

Start: solution 2 of I1326-flow-mm5 (G2) plus eps of its growing mode 2, times 1 + p. The modes are from the linearized
flow at N 18, extended beyond X = 1 by a tapered smooth continuation (not the true eigenmode). The last bracket has
width 1.78e-25 at p* = -8.100448786093e-6, after 77 runs. It was stopped there at the time cap, not at the floor.

| zero | difference | ratio | zero | difference | ratio |
|---|---|---|---|---|---|
| 1 | 4.67e-23 | | 6 | 1.76e-13 | 102.33 |
| 2 | 4.29e-20 | 919.03 | 7 | 1.77e-11 | 100.64 |
| 3 | 1.37e-19 | 3.19 | 8 | 1.79e-9 | 101.06 |
| 4 | 1.76e-17 | 128.63 | 9 | 0.953 | |
| 5 | 1.72e-15 | 97.81 | | | |

The difference is smooth from zero 1 on: it is not a floor that jumps. Zero 9 is where the short side ends, so its
ratio is not a growth factor. The first ratio 919 is within 4.6 % of the growth of mode 2 per half period (878.3). The
next two, 3.19 and 128.6, are not growth factors of solution 2 (64392, 878, 72) or of solution 1. The last four, 97.8,
102.3, 100.6, 101.1, are within 2.3 % of 100.153. Gap ratios of the disp side: 0.122, 0.129, 3.17, 0.162, 0.180,
0.1783, 0.1784. The last two are within 0.13 % of 0.17858 and the run has 3 successive gap ratios within 1 % of it
(0.180 is 0.9 % off).

Cone fit of the states at the zeros (`fitdd`, rms of H against the solution's cone, cone position X_c): zero 1 is
solution 2 (X_c 0.389, rms 6.6e-3). Zeros 2 and 3 fit neither (rms 0.23 and 0.08). Zeros 4 to 7 fit solution 1 (X_c
0.66, 0.34, 0.24, 0.24; rms 0.021, 0.015, 0.014, 0.014). So the run sits on solution 2 for one zero, crosses for two,
and follows solution 1 from zero 4 to zero 7, which is 4 zeros. That is short of the 6 or 7 half periods of the claim,
and the claim is not reproduced at this width. Each further half period on solution 1 needs the bracket 100 times
narrower (6.6 bits); the double-double q holds 1e-32, so 3 more are possible, at about 10 min per 2 bits on this
machine.

Test 2 as defined before the run (d_k at least 1e-24 and d_{k+1} at most 1e-3, at least 3 successive ratios and every
one within 5 % of a growth factor of the solutions) fails, because 3.19 and 128.6 lie in its window. The window
`--win_lo=1e-18` keeps the last four ratios and passes. I chose it after seeing the ratios, so it is a description and
not a test.

Test 1: the ten nearest runs end at 2m/r 0.0000 (disp) and 1.0000 or 0.976 to 0.99 (hole). The cone of solution 1 is
inside the domain at every fitted zero (X_c at most 0.66). The check `fitdd --mutate=scale` (states times 1.3) fails
as required (exit 1). `fitdd` is a proxy for the end point of notes/AIM_TUNE_D4.md and is not calibrated against it:
on the known case with the Xe = 1 schedule it fails (exit 1), because the reference cone sits at X = 1, the edge, by
construction of that schedule and the fits there have rms 2e-4. Rays do not cross, so an edge on a ray is exact. I read
that failure as a defect of the proxy, and the test 1 line in the verdict above as its result on the runs with
cone-following cuts plus the ten nearest runs.

## Score against the forecasts

| forecast | outcome |
|---|---|
| test 3: 6 half periods (4 to 8) | about 13 half periods on solution 1 in double-double (15 zeros) |
| test 3: gap ratio 0.1786 within 0.5 % | 0.17858, 12 successive |
| test 3: separation 100.15 within 2 % | within 0.9 % (double-double), 3.3 % at worst on the coarse run |
| double-double, solution 2: 5 or more ratios within 5 % of 100.15, test 2 passes | 4 ratios within 2.3 %; test 2 fails as defined |
| double-double: gap ratios 0.1786 within 1 % | 2 of 3 within 0.13 %, one 0.9 % |
| double-double: p* within 1e-13 of the double one | p* moved by 2.8e-12 (double -8.100446031e-6, double-double -8.100448786e-6), and the schedule change made the first bracket of +-1e-7 necessary |
| double-double: 1.5 to 2.5 h | 3 h 40 min (machine load 18 to 28 on 20 cores), stopped before the floor |
| test 4: 4 to 7 half periods on solution 1 | 4 |
| test 4: four starts | one |

The first double-double run used the unresolved schedule and is void. The forecast of the cost was wrong by a factor 2
to 3 from the load of the machine, and the forecast that test 2 would pass was wrong by the two ratios of the departure.

## Second grid

`S1_N20_G3_double` passes (above). For the border next to solution 2 the second grid is double only (N 20, G3; the
double-double run at N 20 takes about 17 min per evolution, too slow for the time left) and used a Xe = 1 schedule:
ratios 918.0, 3.20, 128.5, 97.4, 111.6, failing test 2. The first three agree with N 16 to 0.2 %, 0.3 % and 0.1 %
(919.0, 3.19, 128.6), so the structure of the departure is not a grid effect. The ratios after them are not resolved.
These N 20 numbers are from the raw folder (I1331-aim5-dh610/r3/s2_m2_em3_N20_diff.csv), not from the CSV of this
directory: a rerun with the current code (`--case`, r5) did not reproduce the run, since its fresh schedule is made at
another q and the search ends on a border of only 3 zeros at q = 0.9999926. A rerun with cone-following cuts at N 20
stayed long at q = 0.99999265 (`run_stays_long_not_done` in the raw folder) and is not done. That makes the claim tested
on one grid for the border, and on two for the known case.

## Not done

- eps = -1e-5 of mode 2: the run stalled at a third segment (old schedule). Not done.
- eps = -1e-4 of mode 3: stalled the same way. Not done.
- eps = +1e-3 of mode 2: the cone of the run lies past the domain (X_c above 1), the cone fit of `Reference.fit` stops
  at 1, so the schedule keeps Xe = 1 with a tiny step (dt 3e-6). Not done. It needs a fit that allows X_c above 1.
- The solution 2 border at N 20 with cone-following cuts, and in double-double on a second grid.
- The bisection of the solution 2 border below a width of 1.8e-25, which is what the 6 to 7 half periods need.

## Caveats

- The mode extension beyond X = 1 is a tapered continuation, and the G2 modes are used with G3 states on the second
  grid.
- The window of test 2 (`lo` 1e-10, and 1e-24 for double-double) was set after the first solution 1 runs; the 1e-24 was
  chosen after the solution 1 double-double run and before the corrected solution 2 run. The post hoc 1e-18 is marked.
- Error bars: the widths quoted are the last bracket of a bisection (an enclosure of the border of the discrete map on
  that grid and schedule, not of the continuum border). The ratios have no error bar beyond their scatter.
- The schedule of the solution 2 run is a hybrid of two fresh runs, and p* depends on it.
- The border of the discrete map on one grid is not a border of the flow equations. Two grids are needed for that and
  only the known case has them.
