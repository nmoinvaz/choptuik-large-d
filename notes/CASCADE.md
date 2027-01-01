# Perturbed solutions 2 and 3 in the cone frame: where they go, and whether solution 1 is on the threshold

Question (#1331): a perturbed DSS solution 2 has three growing modes and solution 3 has five. Does it always end in a
horizon or in dispersal, and does solution 1 sit on the threshold between the two? If so, the higher solutions lie above
solution 1 like steps, and solution 1 is the last one. Status of every number below: *numerical evidence* from one
program (the flow of H(X) in the past light cone of the singularity, at D = 4), with the frame limits of section 4.

## Summary

**The cascade is not shown, and not refuted.** The solutions are perturbed in their two fastest growing modes, and the
outcome depends on the angle in that plane: half the circle forms a horizon and half leaves the cone. The threshold
between them is a sharp line in the angle. Tuned onto it, solution 1 dwells for six half periods with the center's
field at ±1.546 and half period 1.723 (the control), so the method can see a DSS solution on a threshold. Solution 2
on its threshold does not: the dwell near solution 2 is followed by no dwell near solution 1, and the end clock stops
growing after about ten bisection steps, where solution 1's keeps growing. The same holds for solution 3. With a
second number tuned, one sign of it gives the same result and the other gives a long-lived state that is neither
solution 1 nor 2 and that I did not identify.

| Question | Result | Status |
|---|---|---|
| Extra mode of the frame (t5: rate 1) | rate 0.339 (solution 2) and 0.614 (solution 1), the shift of the end time, equal to rt_modes.csv "gauge: shift of u"; no mode of rate 1 | numerical evidence |
| Solution 2 left alone | distance 0.1 from itself at s = 7.28 (1.89 half periods); growth rate 2.927 against 2.877 | numerical evidence |
| Circle of perturbations, solutions 2 and 3 | two arcs, each half the circle; thresholds at a = 1.5670 and near 3π/2 | numerical evidence |
| Threshold of solution 1 (control) | 6 half periods, 1.723 (stored 1.7227), extrema ±1.546 | numerical evidence |
| Threshold of solution 2 | extrema −2.901, +2.552 (half period 3.849, its own 3.848), −0.567, then the core leaves the grid; no half period within 3 % of 1.7227 | numerical evidence |
| Threshold of solution 3 | one extremum −4.163, then a drifting state to s 22 | numerical evidence |
| Solution 2 seen on the way from solution 3 | no | numerical evidence |

## 1. Method

The program evolves H(X, s) for a collapse in the past light cone of its end point, X = r/R from the center to the
cone and s = −ln R. It is not in this repository. `cascade.py` needs its folder (`CASCADE_FLOW`), this checkout
(`FLOW_REPO`) and the solved states (`FLOW_STATES`); the commands below run from the repository's root with those set.

The center's proper time τ is summed along the run, dτ/ds = G(0) R / gb(1), from the lapse α = ½√(gb G) at the
center. I derived that lapse from the metric functions of the flow and did not check it against another program.
The outcome is *horizon* when min |∇r|² = gb/G falls below 0.05, *dispersal* when the structure has left the cone (its
core is at the cone and gb/G > 0.8 for 0.3 in s), and *open* when neither happens by the last clock. A dispersal in
this frame is not proof of dispersal: the cone belongs to the end point of the unperturbed solution, and a structure
that left it can still collapse later around another end point.

Each solution is a start only. The periods come from a plain Newton solve of the half-period residual with full
steps: solution 1 has h = 1.722726201 (stored value minus 1.1×10⁻¹²), solution 2 has h = 3.848154261 (stored minus
1.2×10⁻¹¹) and solution 3 has h = 5.662486118 (stored minus 5.4×10⁻⁸, the solve stalls at residual 6×10⁻⁸). I did not
run the test of h against a move of ±0.1 %, N, rtol and pieces: a start only needs 10⁻⁶.

## 2. Modes

`cascade.py modes` builds the half-period map and takes rates ln|multiplier| / h.

| Solution | Growing rates | Extra mode | Zero rates | Checked against |
|---|---|---|---|---|
| 1 | 2.6741 | 0.6139 | 0, 0 | rt_modes.csv 2.674078, 0.613855, −0.894691 (1e-4) |
| 2 | 2.8774, 1.7614, 1.1130 | 0.3390 | 0, 0 | rt_modes.csv D 4.13125: 2.851238, 1.753282, 1.109129, 0.341568 (2 %) |
| 3 | 3.0925, 2.1906, 1.6793, 1.1275, 0.7126 | 0.2322 | | none stored |

Solution k has 2k − 1 growing modes apart from the extra one. The extra mode is the shift of the end time (rt_modes.csv,
"gauge: shift of u"). The task expected a rate of 1; none of the three maps has one. The check has a negative control:
`--mutate=h` scales h by 1.1 and exits 1. The rt_modes file is `solver/rt/data/rt_modes.csv`, and it has no D = 4 row of
solution 2, so the comparison is at D 4.13125.

## 3. Results

### 3.1 Solution 2 alone

`cascade.py undisturbed` starts from the stored values, interpolated to the frame's grid (noise 10⁻⁷). The distance to
the solution grows at 2.927 between 10⁻⁵ and 10⁻², the fastest rate of section 2 within 1.7 %. It reaches 0.1 at s =
7.28. The negative control `--mutate=rate` asks for the rate of solution 1 and exits 1. Table:
`cascade_undisturbed_s2.csv`.

### 3.2 The circle

`cascade.py circle` takes solution + 10⁻³ (cos a v1 + sin a v2) for 24 angles a, v1 and v2 the two fastest growing
modes.

| | Dispersal | Horizon |
|---|---|---|
| Solution 2 | a = 0 … 1.309 and 4.974 … 6.021, ending at s 2.7 to 3.2 | a = 1.571 … 4.712, ending at s 2.9 to 3.5, except the two next to the thresholds (s 5.88 and 4.94) |
| Solution 3 | a = 0 … 1.309 and 4.974 … 6.021, ending at s 2.8 to 3.3 | a = 1.571 … 4.712, ending at s 2.6 to 3.3 |

The thresholds lie where the component along v1 changes sign, a = π/2 and 3π/2. Bisected, the first is a = 1.566959 at
amplitude 10⁻³ and 1.570246 at 10⁻⁴ (the distance from π/2 falls with the amplitude, 3.8×10⁻³ to 5.5×10⁻⁴). The ± of
each angle is the spread over the grid (16 and 24 points in the fine region), the stretch ratio (1.5 and 1.25) and
rtol (10⁻¹⁰ and 10⁻¹¹): 3×10⁻⁸. It is not an enclosure, and the bisection interval is 10⁻¹⁵. Table:
`cascade_circle_s2.csv`, `cascade_circle_s3.csv`; graph `cascade.svg`.

### 3.3 Control, solution 1

With + and − 10⁻³ along its one growing mode, solution 1 ends in dispersal (s 3.08) and in a horizon (s 3.60). The
horizon test with its sign turned (`--mutate=sign`) gives horizon on both and exits 1.

Bisecting the amplitude along v1 (60 steps) gives x* = 1.4734547×10⁻¹⁰. The end clock grows by about 0.23 per step
(ln 2 / 2.674) up to s = 11.9, where the noise of the start stops it: 6 half periods, extrema ±1.546 spaced 1.720 in
s, half period 1.723 from three successive extrema with the end time fitted (τ* = 0.383751). The fit is
τ* = (t₀t₂ − t₁²)/(t₀ + t₂ − 2t₁) and the half period ln((τ* − t₀)/(τ* − t₁)). `cascade.py readout` exits 0 when a half
period is within 3 % of the stored 1.7227262; `--mutate=drop` drops every second extremum, the half period doubles and
it exits 1. Table: `cascade_events_s1.csv`.

The shift mode b v_shift added to the start cuts this dwell as an offset of the end time should, at about
ln(1/b)/0.614 + 1.6 in s:

| b | 0 | 10⁻⁴ | 10⁻³ | 10⁻² | 3×10⁻² |
|---|---|---|---|---|---|
| end clock | 11.9 | 12.0 | 12.2 | 9.5 | 7.6 |

### 3.4 The threshold of solution 2

Bisecting the angle (47 steps) at amplitude 10⁻³ and 10⁻⁴: the end clocks stop growing after about ten steps, at 4.86
and 6.08. The extrema of H(0) are −2.901, +2.552 (half period 3.849, the solution's own 3.848) and −0.567 at 10⁻³, and
−2.902, +2.859 and −0.873 at 10⁻⁴; the core then falls below 10⁻³ of the grid and the run is not trustworthy. The end
clock grows by 1.2 to 1.3 per decade of amplitude (ln 10 / 1.761 = 1.31), so the run leaves solution 2 along its second
mode, which is not tuned. Table: `cascade_events_s2.csv`, `cascade_dwell.csv`.

The shift mode does not change this: b = ±3×10⁻⁵ … ±2.5×10⁻³ moves the threshold angle (1.5446 … 1.5671) and leaves the
end clock at 4.56 to 4.88. That is expected, since the shift mode grows at 0.339 and only by a factor 5 in the dwell.

### 3.5 Two numbers tuned

`cascade.py border --amp --x2=X` adds X v2 to the start and bisects the amplitude along v1 (40 steps, bracket ±10⁻³).

| x2 | 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ | −10⁻⁶ | −10⁻⁵ | −10⁻⁴ | −10⁻³ |
|---|---|---|---|---|---|---|---|---|
| end clock | 4.9 | 6.1 | 7.4 | 8.7 | 11.8, 15.4 | 19.3, 18.4 | 19.0, 21.7 | 22.6, 22.9 |

For positive x2 the end clock is ln(1/x2)/1.76 plus a constant: solution 2 is left along v2 and the outcome is then
settled, with no later dwell. For negative x2 the orbit stays near solution 2 for the same clock, then goes to a state
in which u and τ stay within 10⁻⁴ of solution 2's end values (0.466 and 0.233), the core sits at X ≈ 0.6 and H(0) drifts
linearly in s with slope ±0.41. The end clock grows with the bisection steps there (x2 = −10⁻⁵: 7.0 at step 10, 19.3 at
step 40), and the run ends in a horizon or dispersal at s 19 to 23 as that state itself leaves. It is the homogeneous
collapse (section 3.7). Table: `cascade_scan.csv`.

### 3.6 Solution 3

The same two arcs (section 3.2). The threshold at amplitude 10⁻³ is a = 1.521929. Its run has one extremum of H(0),
−4.163, at s about 2, after which the core leaves and the same drifting state appears (slope +0.41, end clock 22.5 after
21 steps). Solution 2's extrema (±2.90) do not appear. No nested tuning (a threshold of the threshold) was done.

### 3.7 The drifting state is the homogeneous collapse

![Least |∇r|² on a cone, the field at the center, and the gap between two nearly equal runs, for runs started near solutions 2 and 3, on the lines of the homogeneous collapse](../solver/newmath/cascade_drift.svg)

The flat homogeneous collapse of a massless field has no free number. On outgoing cones, in this frame, it gives four
numbers at n = 2 (*by hand*, derivation in `cascade_drift.py`). All four are met by the runs of sections 3.5 and 3.6
(*numerical evidence*):

| quantity | homogeneous collapse | run near solution 2 | run near solution 3 |
|---|---|---|---|
| slope of φ at the center | 1/√(2(n + 1)) = 0.40825 | 0.4092, 0.4093 | 0.4086, 0.4087 |
| least abs(∇r)² | 1 − 1/n² = 0.75 | 0.7494, 0.7505 | 0.7494, 0.7505 |
| place of the core | 0.6189, the next grid point is 0.6245 | 0.6245 | 0.6245 |
| rate at which the two ends of a bisection part | n/(n + 1) = 0.6667 | 0.6664 | 0.6666 |

The last rate is that of a shifted end point. It is the only growing spherical mode of the homogeneous collapse (*by
hand*). So with the frame fixed to an end point, tuning one number tunes the aim: the run then stays on the homogeneous
collapse, where the center of a collapse without an echo goes. This says nothing for or against a cascade. That needs
the end point as a second tuned number, as the limits below say.

`cascade_drift.py check` exits 0, and with `--mutate=slope`, `aim` and `dimension` it exits 1.

## 4. Limits

- The cone frame belongs to the end point of the unperturbed solution. A perturbation moves the true end point, and
  the orbit leaves the frame: after the core falls below 10⁻³ the evolution is not reliable, and a late horizon or
  dispersal at s > 15 belongs to the drifting state, not to a DSS solution.
- Growth of the rate-0.339 mode (the shift) is not a tuned direction here; a three-number tuning (x1, x2, b) is the
  next step and was not run.
- I could not test the eigenvector of the shift mode on synthetic data with a known answer: solution 1 + b v_shift gave
  a horizon for both signs of b, so v_shift contains the growing mode at about 10⁻³ of its size. That command is
  removed.
- The lapse formula is not checked against another program. The threshold values and the end clocks do not depend on
  it; τ does.
- One machine, float64 only, grids N = 16 to 24 in ln X.

## 5. Reproduction

With the three variables set and `RAW` the folder `I1331-cascade-dh370` of the raw-data repository
choptuik-large-d-raw2 (its `states/` holds the plain-solve states of section 1), each command exits 0:

    python3 solver/newmath/cascade.py modes $RAW/states/dsf_2_4.npz --ref=2.851238,1.753282,1.109129,0.341568 --tol=0.02
    python3 solver/newmath/cascade.py undisturbed $RAW/states/dsf_2_4.npz
    python3 solver/newmath/cascade.py control $RAW/states/dsf_1_4.npz
    python3 solver/newmath/cascade.py circle $RAW/states/dsf_2_4.npz --csv=cascade_circle_s2.csv
    python3 solver/newmath/cascade.py border $RAW/states/dsf_1_4.npz -1e-3 1e-3 border_s1.npz --amp
    python3 solver/newmath/cascade.py readout border_s1.npz
    python3 solver/newmath/cascade.py svg --check

The border runs take 3 to 40 minutes each on one core. The raw output of every run (npz records, logs) is in the
same folder.
