# Perturbed solutions 2 and 3 in the cone frame: where they go, and whether solution 1 is on the threshold

Question (#1331): a perturbed DSS solution 2 has three growing modes and solution 3 has five. Does it always end in a
horizon or in dispersal, and does solution 1 sit on the threshold between the two? If so, the higher solutions lie above
solution 1 like steps, and solution 1 is the last one. Status of every number below: *numerical evidence* from one
program (the flow of H(X) in the past light cone of the singularity, at D = 4), with the frame limits of section 4.

## Summary

**The cascade is not shown, and not refuted.** The solutions are perturbed in their two fastest growing modes, and the
outcome depends on the angle in that plane: half the circle forms a horizon and half leaves the cone. The threshold
between them is a sharp line in the angle. Tuned onto it, solution 1 dwells for six half periods with the center's field
at ±1.546 and half period 1.723 (the control), so the method can see a DSS solution on a threshold. Solution 2 on its
threshold does not: the dwell near solution 2 is followed by no dwell near solution 1. Read in the run's own end point
(section 3.8), with the shift b of the end point and x1 tuned, no run before the homogeneous collapse has an oscillation
of half period 1.723, at any of 13 values of b, and the fit of solution 1's cycle fails on every run re-read (rms ratio
0.36 to 0.78, a fit is below 0.25). The same holds for solution 3. With a second number x2 tuned, the long-lived state
is the homogeneous collapse (section 3.7): of one sign for x2 below −1.9×10⁻⁵, of the other above −1.8×10⁻⁵, and a
central horizon above +1.4×10⁻⁵ (section 3.9). The dwell near solution 2 is at most 2.4 half periods in float64 (section
3.8), so a dwell longer than that, and the state after x1, x2 and x3 are tuned, are not reached.

| Question | Result | Status |
|---|---|---|
| Extra mode of the frame (t5: rate 1) | rate 0.339 (solution 2) and 0.614 (solution 1), the shift of the end time, equal to rt_modes.csv "gauge: shift of u"; no mode of rate 1 | numerical evidence |
| Solution 2 left alone | distance 0.1 from itself at s = 7.28 (1.89 half periods); growth rate 2.927 against 2.877 | numerical evidence |
| Circle of perturbations, solutions 2 and 3 | two arcs, each half the circle; thresholds at a = 1.5670 and near 3π/2 | numerical evidence |
| Threshold of solution 1 (control) | 6 half periods, 1.723 (stored 1.7227), extrema ±1.546 | numerical evidence |
| Threshold of solution 2 | extrema −2.901, +2.552 (half period 3.849, its own 3.848), −0.567, then the core leaves the grid; no half period within 3 % of 1.7227 | numerical evidence |
| Threshold of solution 3 | one extremum −4.163, then a drifting state to s 22 | numerical evidence |
| Solution 2 seen on the way from solution 3 | no | numerical evidence |
| Solution 1 in the own end point of the runs near solution 2 (b and x1 tuned, 13 values of b) | none fits, rms ratio 0.36 to 0.78 against 0.25; time on the homogeneous collapse up to 16.5 in s, no maximum beyond the scatter | numerical evidence |
| Second mode x2 of solution 2 | sign of the homogeneous collapse flips in x2 = −1.95×10⁻⁵ to −1.78×10⁻⁵; central horizon for x2 ≥ +1.4×10⁻⁵ | numerical evidence |

## 1. Method

The program evolves H(X, s) for a collapse in the past light cone of its end point, X = r/R from the center to the
cone and s = −ln R. It is not in this repository. `cascade.py` needs its folder (`CASCADE_FLOW`), this checkout
(`FLOW_REPO`) and the solved states (`FLOW_STATES`); the commands below run from the repository's root with those set.

The center's proper time τ is summed along the run, dτ/ds = G(0) R / gb(1), from the lapse α = ½√(gb G) at the
center. I derived that lapse from the metric functions of the flow and did not check it against another program.
The outcome is *horizon* when min |∇r|² = gb/G falls below 0.05, *dispersal* when the structure has left the cone (its
core is at the cone and gb/G > 0.8 for 0.3 in s), and *open* when neither happens by the last clock. A dispersal in
this frame is not proof of dispersal: the cone belongs to the end point of the unperturbed solution, and a structure
that left it can still collapse later around another end point. The run stops at the end of the 0.3, so a return after
a dispersal end was not looked at.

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
and 6.08 (the float64 floor of the bisection, section 3.8). The extrema of H(0) are −2.901, +2.552 (half period 3.849,
the solution's own 3.848) and −0.567 at 10⁻³, and −2.902, +2.859 and −0.873 at 10⁻⁴; the core then falls below 10⁻³ of
the grid and the run is not trustworthy. The end clock grows by 1.2 to 1.3 per decade of amplitude (ln 10 / 1.761 =
1.31), so the run leaves solution 2 along its second mode, which is not tuned. Table: `cascade_events_s2.csv`,
`cascade_dwell.csv`.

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

### 3.8 Re-reading the runs in their own end point

![Field at the center against the run's own clock; strength that tunes solution 2 against the aim; where the runs with x2 = −10⁻⁴ end](../solver/newmath/cascade_aim.svg)

**Result.** With the aim and the strength both tuned, solution 2 is followed by no visit near solution 1, at double
precision and in the range of b below (*numerical evidence*). The test of section 3.7 (the end point as a second tuned
number) is done; it does not show a cascade and does not rule one out, since the dwell near solution 2 cannot be made
longer than 2.4 half periods in float64 (the precision argument below).

**Reading.** `cascade_aim.py reread` takes the field at the center against −ln(T* − τ), with τ the center's proper time
and T* fitted to the run, not read from the frame's s. A run that passes a DSS solution oscillates there with that
solution's half period, whatever the frame's end point. The fit is the periodic field of solution 1 over one half period
(1.7227), T* and a phase free. The rms of the run minus the fit, in units of the run's own rms, must be below 0.25 over
at least two half periods. The span condition is there because a single swing fits with T* and the phase free.

**Control.** Solution 1 with a wrong aim (b = 10⁻²), strength tuned, fits with rms 0.009 over 5.9 half periods, four
half periods of 1.723 (extrema +1.55, −1.55 ×3, +1.61), and T* = 0.382654 (τ at the end 0.382650). At b = 0 and b =
3×10⁻² the fit is 0.011 over 5.5 and 0.003 over 6.0. The frame's s already shows those half periods, so the reading
confirms the control and does not add any; T* differs between b = 0 and b = 10⁻² by 1.1×10⁻³ (0.29 % of τ). Dispersal
sides fit worse (0.18 to 0.58). Table: `cascade_aim_control.csv`. `cascade_aim.py check` exits 0 (a planted field
returns T* = 0.310000 within 10⁻³, rms 0.004; solution 1 with b = 10⁻² fits; solution 2 in its fixed frame does not,
0.48 over 1.6 half periods), and with `--mutate=period` (template half period scaled by 1.3) it exits 1.

**Reading without a second bisection (horizon side near the threshold).** Runs started near solution 2 at angle
distances 0.1 to 10⁻⁹ from its threshold end at s 4.1 to 5.4 with at most three extrema of solution 2's own kind (−2.90,
+2.55 to +2.86, −0.5 to −0.9). No extremum after them lies within 3 % of half period 1.7227, and the template fit is
0.36 to 0.49 over at most 1.6 half periods (no fit). Solution 3 (angle distance 10⁻⁴ to 10⁻⁹): one extremum, −4.16, fit
0.49 to 0.72, no fit. Tables: `cascade_aim_s2.csv`, `cascade_aim_s3.csv`.

**Two numbers: strength x1 along the fastest mode and the shift b of the end point.** For each of 13 values of b from
−3×10⁻³ to 3×10⁻³, x1 is bisected on the amplitude of mode 1 to the float64 limit (bracket 1.7×10⁻¹⁶); the end point
moves by b times the shift mode (index 3 of the map). Table: `cascade_aim_plane.csv`.

| Quantity | Result | What the ± or range is |
|---|---|---|
| x1 on the threshold minus its value at b = 0 | 1.77 b², both signs of b (10⁻⁵ to 3×10⁻³) | 1.77 ± 0.03, the range of the twelve ratios is 1.75 to 1.80 |
| end of the run, s | 6.7 to 10.9; at \|b\| ≤ 10⁻³ 8.1 to 10.9 | range over b and both sides; neighbours in b scatter by ±1.3 |
| longest dwell near solution 2 | 2.4 half periods (3.85 each), b = −10⁻⁵ | one run |
| extrema after solution 2's last | none at any b | — |
| half period 1.7227 | at no b | — |

There is no maximum of the end clock at any b beyond the scatter, so the time on the homogeneous collapse does not grow
toward a particular b. The fixed-frame records end within 1 in s of leaving solution 2, so they contain no stretch with
slope 0.408. The fit of solution 1's cycle over the last 1.4 to 2.5 half periods gives 0.44 to 0.77 (no fit).

**Precision limit.** The bisection of x1 ends at 1.7×10⁻¹⁶ in x1. That leak grows as e^{2.877 s}, so it reaches 10⁻⁴ at
s about 10, where mode 2's content from the plain solve (about 10⁻¹¹, grows as e^{1.761 s}) is of the same size. To
leave solution 2 along mode 2 alone, x1 would have to be tuned to ε₂^{1.63} ≈ 10⁻¹⁸ relative to mode 2's content, beyond
float64. The dwell cannot be made longer than about 2.5 half periods here; a visit near solution 1 after a longer dwell
is not excluded.

**Second number x2 put in on purpose, b = 0 and 13 values of b.** With x2 = ±10⁻⁴ of mode 2 added to the start and x1
bisected at each b:

| x2 | outcome | Table |
|---|---|---|
| +10⁻⁴ | leaves solution 2 after 1.5 half periods at s = 5.78 for every b, ends on a central horizon (slope −6, core at X ≈ 0) | `cascade_aim_x2plus.csv` |
| −10⁻⁴ | two extrema (−2.90, +2.85), then a stretch on the homogeneous collapse from s 10.5 to 15 or more, then horizon or dispersal at s 18.6 to 30.7 | `cascade_aim_x2.csv` |

On the stretch, the slope of H(0) is 0.4087 to 0.4121 (homogeneous collapse: 0.40825), min |∇r|² is 0.742 to 0.757
(0.75) and the core is at X 0.6245 (0.6189 lies between grid points). The stretch lasts 4.0 to 16.5 in s, at least 5 in
17 of the 22 runs that have one. Of 24 runs of b from −6×10⁻³ to 10⁻³, 22 have it; at b = −6×10⁻³ the run makes a third
extremum of solution 2's kind (−2.60) and ends with slope +0.40, the other sign. The longest stretch is at b = −7×10⁻⁴
(10.5 to 27.0, horizon side, end at s 30.7); the dispersal side there ends at 23.8, so the end at a given b scatters by
up to 7, and b cannot be placed better than a factor of a few. No extremum follows solution 2's second one in any of
them, and H(0) falls monotonically through the stretch: no half period 1.7227 before the homogeneous collapse at any b.
The fit of solution 1's cycle is 0.58 to 0.78 (no fit). Table: `cascade_aim_x2_reread.csv`.

`cascade_aim.py clock --expect_hom` on the runs with x2 = −10⁻⁴ exits 1 (the run at b = −6×10⁻³ has no stretch of
slope 0.408; the stretch is found in the other 22), with `--mutate=slope` (slope 0.6 sought) it exits 1 on a run that
has one.

**Modes left at each stage (solution 2).** The rates are those of section 2. A tuned number removes one growing mode.

| Stage | Tuned | Growing modes left (rate) | What to expect | Seen |
|---|---|---|---|---|
| 0 | none | 1 (2.877), 2 (1.761), 3 (1.113), shift (0.339) | leaves along mode 1: horizon or dispersal, two arcs | sections 3.2 and 3.4 |
| 1 | x1 | 2, 3, shift | stays on the threshold of solution 2, leaves along mode 2; the state after it is the one with the fewest growing modes on the threshold | x2 < 0: the homogeneous collapse; x2 > 0: a central horizon |
| 2 | x1, x2 | 3, shift | leaves along mode 3 (1.113); a state that has one growing mode and is on the border of the homogeneous collapse and the central horizon | section 3.9 |
| 3 | x1, x2, x3 | shift | one more number, the aim, gives solution 2 itself; the shift is a gauge direction of the frame | not run: needs x1, x2, x3 each below the float64 floor |

The homogeneous collapse has no growing physical mode and one growing shift mode (section 3.7), so at stage 1 it is the
natural end of an orbit in a fixed frame. Solution 1 has one physical mode (2.674) and the shift (0.614): it sits at
codimension 2 and the homogeneous collapse at codimension 1 (the shift only). The four-number family (x1, x2, x3, b)
near solution 2 meets the codimension-2 set of solution 1's stable manifold in a 2-number family if a connection exists,
so two numbers (not four) would be tuned to pass it. Solution 3 has five physical modes and the shift: stage k leaves 5
− k physical modes and the shift.

### 3.9 The sign of the end flips at x2 = −1.8×10⁻⁵, and no run dwells longer on solution 2

Stage 2 of the table above tunes x1 and x2 together. The search `cascade_aim.py search` bisected x2 between −10⁻⁴ and
+10⁻⁴ (ten rounds of six values, x1 bisected at each, b = 0) on the class of the horizon-side run: N when it has a
stretch on the homogeneous collapse, P when not. The class is not a change of kind. Every run with x2 ≤ −2.6×10⁻⁵ (54 of
54) has two extrema (−2.90, +2.90) and a horizon-side tail slope of −0.393 to −0.401, and 38 of them have a stretch of
1.5 to 9.5 in s; the 16 with none ended at s 14.9 to 17.5, before a stretch of 1.5 could form. The search therefore
ended at the scatter of the stretch length (x2 = −3.44×10⁻⁵, class flipping from run to run below a bracket of 10⁻⁸),
not at a threshold. Table: `cascade_aim_x2search.csv`; the runs re-read: `cascade_aim_x2search_clock.csv`.

The change of kind is at smaller |x2|. A scan of twelve values of x2 between −2.5×10⁻⁵ and −1.5×10⁻⁵ gave
(`cascade_aim_x2scan.csv`, both sides of the circle):

| x2 | extrema of H(0) | tail slope of H(0) | s_end |
|---|---|---|---|
| −2.5×10⁻⁵ to −2.0×10⁻⁵ | 2: −2.90, +2.90 | −0.40 to −0.48 | 14.5 to 18.2 |
| −1.95×10⁻⁵ to −1.9×10⁻⁵ | 2 | −0.48 to −0.57 | 12.9 to 15.0 |
| −1.85×10⁻⁵ to −1.7×10⁻⁵ | 2 or 3, the two sides of x1 differ at −1.85, −1.8 and −1.7×10⁻⁵ | −0.73 to −0.47 or +0.26 to +0.40 | 12.1 to 22.0 |
| −1.65×10⁻⁵ to −1.5×10⁻⁵ | 3: −2.90, +2.90, then −3.4 to −4.1 | +0.26 to +0.40 | 15.1 to 21.1 |

So the end is the homogeneous collapse of one sign for x2 ≤ −1.95×10⁻⁵ and of the other sign (after a third swing of
H(0) to −3.4 … −5.6, larger than solution 2's 2.90) for x2 ≥ −1.78×10⁻⁵. The sign flips in (−1.95×10⁻⁵, −1.78×10⁻⁵), a
band of 1.7×10⁻⁶ in x2, inside which x1's float64 floor (1.7×10⁻¹⁶ in x1, 10⁻⁸ relative) decides the sign of each run.
The third swing grows toward the band (−3.4, −3.6, −4.1, −4.3, −4.6, −4.9, −5.6) without a plateau: there is no dwell at
a fixed value, so no third state is visited. For x2 ≥ +1.4×10⁻⁵ the end is the central horizon of section 3.8, at s 5.98
to 6.96.

**The runs do not pass solution 1.** The fit of solution 1's cycle in the run's own end point is 0.47 to 0.77 of the rms
on all 124 runs of the search (`cascade_aim_x2search_reread.csv`) and none fits. `reread` exits 1 on them, which is the
result (no run fits); the control that it can fit is section 3.8. No run has an oscillation of half period 1.7227 before
the homogeneous collapse. Only x2 = +1.4×10⁻⁵ has four extrema of size above 1 (−2.90, +2.90, −1.67, +1.39, at s 6.96 on
the way to the central horizon).

**What stage 2 gives.** The state after x1 and x2 are tuned is not seen. The dwell is not longer than at stage 1: two
extrema, then the departure (along mode 3 or still along mode 2 through the float64 floor of x1) begins at s 5 to 6. The
limit is the arithmetic of section 3.8: x2 has to be tuned to the precision that x1 is (10⁻¹⁸ relative to the content of
mode 2), which float64 does not reach, so the prediction of stage 2 (one growing mode, a state on the border of the
homogeneous collapse and the central horizon) is neither confirmed nor refuted. What the two sides of the band show is
that the border of the two signs of the homogeneous collapse is where x2 ≈ −1.8×10⁻⁵ (units of 3.8), and that the
central horizon is a separate region farther out (x2 ≥ 1.4×10⁻⁵). The region between, with x2 from −1.4×10⁻⁵ to
+1.4×10⁻⁵, is sampled at two values only.

## 4. Limits

- The cone frame belongs to the end point of the unperturbed solution. A perturbation moves the true end point, and
  the orbit leaves the frame: after the core falls below 10⁻³ the evolution is not reliable, and a late horizon or
  dispersal at s > 15 belongs to the drifting state, not to a DSS solution.
- The shift b and the strengths x1 and x2 are tuned only to the float64 floor (bracket 1.7×10⁻¹⁶ in x1). The dwell near
  solution 2 is at most 2.4 half periods, so a visit near solution 1 after a longer dwell is not excluded (section 3.8).
  The sign of the end in x2 is placed to a band of 1.7×10⁻⁶ (section 3.9). x3 and the three-number stage are not run.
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

Sections 3.8 and 3.9 run from `solver/newmath` with the same variables set. `RAW` is as above and `R3` is the folder
`r3/` of `I1331-cascade2-dh370` in the same repository. Exit codes as run on dh370-fedora:

    python3 cascade_aim.py reread $RAW/r2/border_s1_b0.npz $RAW/r2/border_s1_b1e-2.npz $RAW/r2/border_s1_b3e-2.npz --template=$RAW/states/dsf_1_4.npz --csv=cascade_aim_control.csv   # 0: the control fits
    python3 cascade_aim.py check --template=$RAW/states/dsf_1_4.npz --control=$RAW/r2/border_s1_b1e-2.npz --sol2=$RAW/r2/border_s2_e1e-4.npz   # 0
    python3 cascade_aim.py check --template=$RAW/states/dsf_1_4.npz --control=$RAW/r2/border_s1_b1e-2.npz --sol2=$RAW/r2/border_s2_e1e-4.npz --mutate=period   # 1
    python3 cascade_aim.py clock $R3/plane_b{-3e-3,-1e-3,-3e-4,-1e-4,-3e-5,-1e-5,0,1e-5,3e-5,1e-4,3e-4,1e-3,3e-3}.npz --csv=cascade_aim_plane.csv   # 0
    python3 cascade_aim.py clock $R3/x2m_b{-6e-3,-3e-3,-2e-3,-1.5e-3,-1e-3,-7e-4,-5e-4,-1e-4,0,1e-4,3e-4,1e-3}.npz --csv=cascade_aim_x2.csv   # 0
    python3 cascade_aim.py clock $R3/x2m_b{-6e-3,-3e-3,-2e-3,-1.5e-3,-1e-3,-7e-4,-5e-4,-1e-4,0,1e-4,3e-4,1e-3}.npz --csv=x.csv --expect_hom   # 1: b = -6e-3 has no stretch
    python3 cascade_aim.py clock $R3/x2m_b-7e-4.npz --expect_hom   # 0
    python3 cascade_aim.py clock $R3/x2m_b-7e-4.npz --expect_hom --mutate=slope   # 1
    python3 cascade_aim.py clock $R3/x2p_b{-1e-3,-1e-4,0,1e-4,3e-4,1e-3}.npz --csv=cascade_aim_x2plus.csv   # 0
    python3 cascade_aim.py clock $R3/x2s/x2s_r[0-9]_[0-5].npz $R3/x2s/x2s_end_[01].npz --csv=cascade_aim_x2search_clock.csv   # 0
    python3 cascade_aim.py clock $R3/x2scan/x2scan_m{2.5,2.2,2.0,1.95,1.9,1.85,1.8,1.78,1.75,1.7,1.65,1.5}e-5.npz --csv=cascade_aim_x2scan.csv   # 0
    python3 cascade_aim.py reread $R3/x2scan/x2scan_m{2.5,2.2,2.0,1.95,1.9,1.85,1.8,1.78,1.75,1.7,1.65,1.5}e-5.npz --template=$RAW/states/dsf_1_4.npz --csv=cascade_aim_x2scan_reread.csv   # 1: no run fits
    python3 cascade_aim.py reread $R3/x2s/x2s_r[0-9]_[0-5].npz $R3/x2s/x2s_end_[01].npz --template=$RAW/states/dsf_1_4.npz --csv=cascade_aim_x2search_reread.csv   # 1: no run fits
    python3 cascade_aim.py svg --check   # 0
    python3 cascade_aim.py svg --check --mutate=shift   # 1

The runs themselves: `cascade.py border $RAW/states/dsf_2_4.npz -3e-3 3e-3 plane_bB.npz --amp --b=B --idx=3 --smax=24`
with `NIT=45`, for B from −3×10⁻³ to 3×10⁻³; the runs with x2 add `--x2=X2 --smax=32`. The search of section 3.9 is
`cascade_aim.py search $RAW/states/dsf_2_4.npz x2s --lo=-1e-4 --hi=1e-4 --csv=cascade_aim_x2search.csv` with `NIT=45`
(ten rounds of six runs, about 75 minutes on six cores, exit 0); with `--mutate=slope --rounds=1` it exits 1 after its
two end runs, which is the control. Each border run takes 3 to 6 minutes on one core and 150 MB.

The border runs take 3 to 40 minutes each on one core. The raw output of every run (npz records, logs) is in the
same folder.
