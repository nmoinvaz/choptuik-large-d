# Collapse from solution 2 in double-double: no visit to solution 1 in the window the arithmetic allows (D 4, #1331)

[AIM_TUNE_D4.md](AIM_TUNE_D4.md) has the later result: with the end point refitted inside the run, starts next to
solution 2 go over to solution 1 at D = 4. The runs of this note hold the end point or tune it from outside.

Status: *numerical evidence* for the negative result; the flow code is `solver/newmath/flow_cascade/`, the tuning and
the readouts `solver/newmath/cascade_dd.py`, the raw output is the folder `I1331-cascade_dd-dh610/` of the raw-data
repository (second one). The float64 runs this follows up are in [CASCADE.md](CASCADE.md) (sections 3.7 to 3.9).

## What was run

`flow_cascade run` starts from a polished orbit (`polish`, with its frozen steps) plus amplitudes times mode vectors,
and advances the flow piece after piece in double-double on those steps, to s = 40. It writes the field at the center,
the least f = |∇r|² and the place of the core at every step. A run ends as a horizon (f < 0.05), as dispersal (the
core is at the edge and f > 0.8 for 0.3 in s), or as a blow-up of the series on the cone; a blow-up with f below 0.4
counts as collapse (`cascade_dd.py`, `collapse_class`). Every dispersal end is cut after 0.3 of quiet clock, so a
later return of the run to a horizon or to solution 1 was not looked at. The blow-up is the run's abort on a series
entry above 1e3 (`r2/p*`, `r6/cb_*`: entries 1.0013e3 to 1.0217e3), not a divergence of the solution. The modes are
the eigenvectors of the half-period matrix (`flow_cascade modes`). Their rates, with ln|μ|/h:

| solution | growing rates | shift-like mode | slowest decaying |
|---|---|---|---|
| 1 | 2.674078 | 0.613855 | −0.894691 |
| 2 | 2.877418, 1.761371, 1.112950 | 0.338987 | −0.714 |

The left and right vectors are biorthogonal to 1e-14 (solution 1, three modes) and 1e-11 (solution 2, four modes).

## Results

**Solution 1, control.** The orbit with x1 = ±10^-k along its fast mode and no other amplitude: the end clock grows by
3.44 per four decades (ln 10⁴/2.674 = 3.44) and reaches 21.2 (+) and 21.6 (−) at 10^-24, 12.3 half periods of 1.7227
(`r5/c.out`).

**Solution 2, tuned in its four growing amplitudes.** The amplitudes of the fast, 1.76 and 1.11 modes and of the
shift-like mode are read at the first half period where the fast one passes a small threshold (left vectors;
`cascade_dd.py tune`) and removed by Newton steps; the amplitude of the shift-like mode is contaminated by the square of
the fast one and is known to 1e-23 only. With them fixed, x1 is bisected (`r6/u1.csv`). The two sides of the bracket are
a collapse (`horizon`, f = 0.0079 at s 19.14) and a dispersal (s 20.44). Both follow the orbit of solution 2 for four
half periods of 3.8482 (extrema of H at the center ∓2.9016 at s 1.67 to 17.07), and then leave along the fast mode:

| side | after the last extremum at s 17.07 | end |
|---|---|---|
| collapse | H rises from −2.90 to −0.011 at s 19.14 (gap 2.07), core 7.6e-5 | horizon, f 0.0079 |
| dispersal | H passes 0 and reaches +2.02 at s 19.67 (gap 2.61), core grows to 1 | dispersal, s 20.44 |

No extremum of ±1.546 and no gap of 1.7227 appears, as solution 1 shows (`cascade_dd.py visit`: exit 0 on solution 1's
run, 3 on both sides; the three together, from `solver/newmath`, are
`cascade_dd.py check ../../../choptuik-large-d-raw2/I1331-cascade_dd-dh610/chk`: exit 0, and 1 with `--mutate=swap`.
The files are in folder `I1331-cascade_dd-dh610` of choptuik-large-d-raw2, commit 45307c86, cloned beside
the checkout with
`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`).

The end clocks of the bisection stop rising at 19.14 and 20.44 after round 6 (bracket 7e-28 wide), while the bracket
goes on to 1e-35. Two runs that differ by 1e-35 in x1 differ by 6e-26 in their distance from the stored orbit after one
half period (2.011325e-20 and 2.011331e-20 in `dev` of `r6/v_lo` and `r6/v_hi`): the border is resolved only to the
rounding noise of the arithmetic, which is about 1e-30 in the fast amplitude at the start (6e-26 over the growth 6.4e4
of one half period). The dwell that double-double allows is therefore about 17 to 20 in s here, not 25 to 27.6.

**Solution 2 with the 1.76 mode seeded, x1 bisected.** The 1.76 mode is set to v = 1e-8, 1e-11 and 1e-14 (the others at
0) and x1 is bisected in 14 rounds (`r7/ladder.sh`; brackets `r7/L*.csv`). Each pair of ends is run again with records
(`r7/end_*`):

| v | collapse end | dispersal end | last extrema of H at the center | `visit` |
|---|---|---|---|---|
| 1e-8 | horizon, s 8.4957 | dispersal, s 9.2005 | −2.3927 at 8.418 (gap 2.897) | exit 3 on both |
| 1e-11 | horizon, s 9.3944 | dispersal, s 10.0055 | −2.2342 at 9.393 (gap 0.226) and −2.8686 at 9.167 (gap 3.646) | exit 3 on both |
| 1e-14 | horizon, s 13.1911 | dispersal, s 13.8803 | +2.8720 at 13.0325 (gap 3.663) | exit 3 on both |

Both ends follow solution 2's orbit (extrema ±2.9016, gap 3.8482) for two to three half periods and leave with the gap
shortening to 2.9 to 3.7, never to 1.7227. The dwell rises with 1/v only between the last two rungs (+3.9 in s for three
decades, as 3·ln 10/1.76 = 3.9 asks); the step from 1e-8 to 1e-11 gives +0.8. At v = 1e-8 the dispersal end stays at s
9.200535 from round 5 to round 13 (bracket 1e-13 to 8e-20), so the last rounds add nothing; the dwell is set by v.

**Controls.** b held wrong by 1e-3: both ends of the last bracket end at s 5.17 at the same series entry (356 of 357,
value 1.0217e3), the run's abort on an entry above 1e3 (`big(u) < 1e3`). The ends are not outcomes of the flow, so
this run says nothing about the dwell with b held wrong. The horizon test with its sign turned (`mutate=sign`): both
ends stop at the first step as horizons.

## What does not hold

- A start with 1e-3 along the 1.76 mode, bisected in x1, is not a result: the bracket closes on a numerical branch. The
  ends keep the same end clocks (4.43 and 4.78 at refine 1, 4.49 and 4.84 at refine 8) from a bracket of 1e-6 down to
  1e-36, and the class of the same two starts changes with the step refinement (refine 1, 2, 4, 8: collapse and
  dispersal, swapped, both collapse, both dispersal; the lower end also disperses at 16 and 32). The cause is a retry of
  a piece with split steps, which is a jump in the map from x1 to the run. `run` takes `trace=1` to print each regrid
  and retry.
- b (the end point of the frame) is not tuned apart from x1: its amplitude is known to 1e-23, and the shift-like mode
  grows at 0.339 only, so it does not limit a dwell of 20. No quantity with two signs for "b too large" against "b too
  small" was measured.
- The decay rate of the approach to solution 1 (−0.894691) is not measured, since no approach was seen.
- The profile distance to solution 1 is not measured. A distance between the curves of (H, f, p) at the center was tried
  and dropped: solution 2's own orbit came nearer to solution 1's curve than the run's departure did, so it fails its
  control. The readout is the extrema of H.

## Against the text

- The shift-like mode of the frame has the rate 0.614 (solution 1) and 0.339 (solution 2) in the half-period matrix, not
  1.
- The polish of the orbits stops at a residual of 1.3e-26 (solution 1) and 1.5e-25 (solution 2), the floor of the
  arithmetic, not 1e-28.

Rows of relations.csv: R173 is sharpened (D 4, four amplitudes tuned, double-double, no visit in 17 to 20 of s).
