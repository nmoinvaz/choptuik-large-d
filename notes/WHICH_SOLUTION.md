# Which echoing solution does a collapse end on when only its strength is tuned?

D = 12 (n = 10). There are 61 known echoing solutions at D = ∞, and solution n has 2n − 1 growing modes. By counting, a
collapse tuned in one number should end on solution 1, which has one growing mode. At D = 12 solution 1 has echo 2.38919
and one growing mode (a factor 13.3 per half echo), and solution 2 has echo 2.90256 and three growing modes with rates
1.3643, 2.0489 and 2.8109. The peak of 1 − g in each swing is 0.0545 for solution 1 and about 0.077 for solution 2.
This note records what the tuning in `solver/matter/one_strength.py` shows. Status: *numerical evidence*, and
*conditional* on the edge law of section 2 for every number below.

## Summary

- **The tuned strength is not a property of the data alone.** Rounding noise grows to about 1e-8 in p by the fourth
  swing, so float64 cannot tell strengths closer than 1e-8 apart (six variants of J, c and d spread by 1e-7). In
  double-double the tuned strength of solution 1's data moves by 6.1e-9 when the edge law's cone is traced again,
  against a bracket width of 5e-14. The bar "the same strength from two J and two d within the bracket's own width" is
  **not met**.
- **Solution 1's data as the planted case: the bar is not met.** Tuned to width 6.6e-17 the echo 2.3892 holds for 6 half
  echoes within 1 % and the peaks stay within 2 % of 0.0545 for 4 (5 with the cone traced again). The bar was at least 5
  more half echoes than untuned. Untuned (p = 0, same double-double run, same cone) the echo holds for the same 6 half
  echoes and the peaks are the same to 3 digits (.05451 .05450 .05450 .05431 .05223 .04651 .04268): **tuning added
  nothing**. The ends are set by the edge and the time left, not by the strength.
- **Solution 2's three families (s2_a, s2_b, s2_c), one strength tuned, end on neither solution 1 nor anything new.**
  All three hold echo 2.9026 for 3 half echoes (peaks 0.077 falling to 0.065), then collapse or stall. None shows an
  echo of 2.3892 or a peak of 0.0545. With a larger step cap two fade (echo 2.92 and 3.03 at the fifth swing, then peak
  0) and one collapses, so the forecast of the task (all three leave 2.9026 and end on solution 1 for two half echoes)
  is **not supported**. Numerical evidence.
- **A plain pulse that knows nothing of any solution** (float64, light-ray edge) does not show echo 2.39 or 2.90: its
  tuned ends hover with peaks 0.35 to 0.44 for about 12 swings with echoes near 0, then fade or collapse.
- **Controls.** `one_strength.py check` passes and its three mutations each exit 1. The control "a second strength
  tuned on solution 2's data stays longer on 2.9026 than one" was **not run** (section 7).

## 1. Setting

One polynomial grid x = r/s(u) ∈ [0, 1] with RK4, as in the docstring of `solver/matter/one_strength.py`. The edge s(u)
follows (1 + d) times the past light cone of the end point (a cone: u, ln r_c, u*) traced backward along a run's
history. The aimed u* is z[−1] + (z[−1] − z[−2]) q/(1 − q) with q = 0.30283. The edge is a characteristic when b ≥ w(1);
the option `--floor=1` sets b = max(law, w(1)). Without it the upper side of the scan has runs with b − w(1) down to
−1e2 and nan ends (`cone_run.py`, which the task gave, had no floor).

The Hernanz source (D = 4, double null) was read as data and not ported: new method code is not part of this task. Two
points carry over. The edge must be a characteristic (b ≥ w(1)), which the floor enforces. Its eq. (19) to (21) say a
misplaced anchor is an unstable mode growing like e^σ, which agrees with the drift of the edge below.

## 2. Step 1: why the tuned strength moves between stages

Float64, six variants at the same cone (raw `I1331-cutpick-dh370/r1`), bisected to 5e-19:

| variant | p tuned |
|---|---|
| J 60 | 2.3e-8 |
| J 80 | 2.7e-8 |
| J 100 | 4.3e-8 |
| c 0.125 | 5.6e-8 |
| d 0.025 | 7.4e-9 |
| d 0.1 | −9.1e-8 |

These spread by 1e-7, far above the bracket. **Cause (numerical evidence):** rounding noise of 1e-16 in F grows by 13.3
per half echo to 1e-8 before the fourth swing (`w2/probe.py` in the raw folder), so the float64 side flag is noise below
dp ≈ 1e-8. In float64 the stages of the earlier runs were therefore comparing noise; in double-double the cone is the
next cause (below).

Double-double (multidouble pairs, 192-bit gmpy2 grid; `run_dd`) is smooth in p (`check`: p = 1e-24 moves the first
three crossings by 5.2e-25) and agrees with float64 on the first three crossings to 8.4e-12.

A first double-double bisection used the flag "first peak outside [.052, .1]". Both ends then collapsed identically: it
converged on where peak 6 crosses .052, not on a fade/collapse boundary. That run (r2) is void. The flag now is: a peak
below .02 is a fade, a peak above .1 a collapse. For solution 1 this gives monotone sides (fade for p ≤ −1e-6, collapse
for p ≥ 1e-6, `r2/full_coarse_f64.log`).

Double-double, J 80, c .25, d .05, floor 1 (raw `r3`, `r4`):

| cone | p tuned | final width | peaks within 2 % of .0545 | echoes within 1 % of 2.3892 |
|---|---|---|---|---|
| from the float64 ray stage | −1.0102e-9 | 6.6e-17 | 4 | 6 |
| traced again from the tuned history | +5.130e-9 | 5.1e-14 | 5 | 6 |

The aimed u* moved by 7e-6. The tuned strength moved by 6.1e-9, so **the strength depends on the edge cone, and each
cone iteration gains about one peak**. The common drift of both ends (peaks .05451 .05450 .05450 .05431 .05221 .04648
.04237 for the first cone) is not from p. One end then fades and the other stops at the step cap near the aimed u*.
The remaining error in u* is large compared with the time left at swing 8. J, c and d variants in double-double were
**not run** (each takes 1 to 2 h on this loaded machine); only float64 shows their dependence.

## 3. Step 2: solution 1's data as the planted case

The bar: with p tuned, echo 2.3892 holds at least 5 half echoes longer than untuned, and one more per factor 13.3 of the
bracket. A width of 6.6e-17 against |p_c| = 1e-9 is a factor 1.5e7, which is 6.4 factors of 13.3, so about 6 more half
echoes were expected. The untuned run in double-double (`r18`, both cones) holds echo 2.3892 within 1 % for 6 half
echoes and peaks within 2 % of .0545 for 4 with either cone (tuned with the second cone: 5, because peak 5 is 1.8 %
below instead of 2.04 %), so the gain in echoes is 0 and in peaks 0 or 1. The data are solution 1 itself, so p_c is only
the 1e-9 discretization error, and an error that small times 13.3 per half echo is 5e-3 at the sixth peak: the drift
seen from peak 5 (4 %) is not the unstable mode of p. The bar is **missed**: the cone, not the width, sets the end
(section 2). The check is `one_strength.py check` (section 6).

## 4. Step 3: solution 2's three families

The ray stage (float64, light-ray edge, tol 1e-10) gave a change of side for s2_b (p 8.064e-8) and s2_c (−3.9296e-7) in
the bracket of the task. For s2_a that bracket (−2.7e-4 to −2.4e-4) has **no change of side** (both ends collapse); a
scan on the light-ray edge alternates fade and collapse between −1e-3 and −4.5e-4 (`in/cone/scan_a.txt`), and the
bracket −1e-3 to −5e-5 gave p = −4.2935e-4. Double-double fixes, each from its own cone, J 80, c .25, d .05, floor 1
(raw `r9`):

| family | p tuned | width | ends | echo of the first 3 half echoes | peaks |
|---|---|---|---|---|---|
| s2_b | −7.13e-10 | 2.6e-12 | collapse, step cap | 2.9026 2.9026 2.9043 | .0767 .0752 .0697 .0662 |
| s2_c | 3.28e-9 | 2.6e-12 | step cap, collapse | 2.9026 2.9026 2.9049 | .0766 .0749 .0697 .0648 |
| s2_a | 7.51e-6 | 4.1e-12 | step cap, collapse | 2.9026 2.9025 2.9045 | .0766 .0749 .0697 .0642 |

The tuned strength of s2_a is not the ray stage's (−4.29e-4): the reopen stage widened the bracket and found another
change of side. The three ends agree with each other to three digits in the first four peaks, so the three directions
reach the same state at the same time, and none shows echo 2.39 or peak .0545 (`data/one_strength_peaks.csv`, column
held = 0 for every row). The step-capped ends were run again with a cap of 900000 steps (raw `r20`,
`scripts/long_ends.sh`; s2_b at its hi end, s2_c and s2_a at their lo ends):

| family | ending | peaks | echoes |
|---|---|---|---|
| s2_b | fade | .0767 .0752 .0697 .0662 .0399 .0000 | 2.9026 2.9026 2.9043 2.9185 |
| s2_c | fade | .0766 .0749 .0697 .0648 .0342 .0000 | 2.9026 2.9026 2.9049 3.0283 |
| s2_a | collapse | .0766 .0749 .0697 .0642 .4137 | 2.9026 2.9025 2.9045 |

Each run holds echo 2.9026 for 3 half echoes, then the echo lengthens (2.92 and 3.03, away from 2.3892) and the peak
falls to .04 and .03 and then to 0, or the run collapses. **None ends on solution 1**: no echo near 2.3892 and no peak
near .0545 in any row. This is the result for these data on this edge law (*numerical evidence*): one tuned strength
does not move solution 2's data onto solution 1 within 5 half echoes. The same ends untuned (p = 0, `r19`) show the
same four peaks to 3 digits, so the tuning adds nothing here either. The forecast of 6 to 8 peaks on 2.9026 failed (4);
see `forecast.md` in the raw folder.

The solution 2 rows were aimed with solution 1's q (.30283), not solution 2's (exp(−2.90256/2) = .2342): `common` takes
`--q` from the command line, whose default is .30283, and `scripts/s2fix.sh` does not pass it. The u* of their cones is
therefore off by about 13 % of the last common gap, and none of these rows was run again with .2342. Read them with that
in mind.

## 5. Step 5: a plain pulse

`plain_pulse.py` writes a Gaussian shell (r0 .2, width .07, amplitude p = the strength), with no solution in it.
Float64, light-ray edge, `ray`, J 80, tol 1e-10 (raw `r10` to `r15_c0125`). The side flag needed four tries: with peak
thresholds .1, .3, .39 and .4 the bisection converged on a peak crossing the threshold (the peak of a swing grows
continuously with p), and only a collapse at 1 − g > .7 gave a boundary. At p = 0.0659578 the ends hover with peaks .35
to .44 for about 12 swings with echoes near 0 (negative for some), then one fades and the other collapses. J 60 and c
.125 show the same state; J 100 puts p_c below the bracket (p_c depends on J at 1e-6). Float64 cannot hold a bracket of
2.8e-11, so this is the state of the family, not a tuning to that width. No echo of 2.39 or 2.90 appears; whether
double-double or a finer edge would show one is **not known**.

## 6. Controls

`one_strength.py check --in=DIR --cone=FILE` runs four checks on solution 1's data (J 40) and exits 1 on a missed bar
(raw `r16`, `r17`):

| mutation | check that fires | exit |
|---|---|---|
| none | all four pass | 0 |
| `--mutate=floor` | edge is a characteristic: smallest b − w(1) −0.648 | 1 |
| `--mutate=drop` (e replaced by 1) | echo of solution 1 at p = 0 lost: no echo | 1 |
| `--mutate=noise` (p = 1e-9 for the smoothness test) | p = 1e-24 moves crossings by 7.1e-10 | 1 |

`one_strength_table.py --mutate=shift` moves the echo bar by 5 % and drops the held count of solution 1 from 5 to 1.
`plot_one_strength.py --mutate=drop` leaves a point out and `--check` exits 1.

## 7. Not done

- A second strength tuned on solution 2's data (it needs a nested bisection in double-double, about 8 rounds of 8 rounds
  of 5 minutes) and the comparison "stays longer on 2.9026 than with one".
- D = 4 (step 4) and the plain pulse in double-double.
- J, c and d variants in double-double for step 1.
- A longer reach for solution 2's runs: the edge's cone ends at u* and each run ends after 5 or 6 peaks.

## 8. Round 2: does an error in u* make the drift?

*Conjecture* to test: the edge law aims at a u* fixed before the run, an error in u* is the time-shift mode, and that
mode grows by e^(Δ/2) = 3.3 per half echo, so the drift of an untuned run at p = 0 should reach 4 % earlier by
ln 10 / ln 3.3 = 1.93 half echoes for each factor 10 in the error.

`one_strength.py drift` runs solution 1's data at p = 0 with `--aim=2`, which replaces the cone by a periodic template
of its first period (ln r_c against the time to go u* − u, closed on the echo period) and moves u* by 1e-6, 1e-5 and
1e-4 of either sign. It reports the half echo at which |peak/0.0545 − 1| first reaches 4 % (interpolated in ln of the
distance). The bar is a step of 1.93 ± 0.5 per decade. `drift --selftest` plants peaks growing by 3.3 per half echo and
passes, and with `--mutate=growth` (13.3 per half echo) fails with exit 1.

| u* moved by | float64 (`r21/drift.log`) | double-double (`r22/drift_dd.log`) |
|---|---|---|
| +1e-6 | 6.09 | 6.50 |
| +1e-5 | 5.84 | 6.50 |
| +1e-4 | 5.53 | 6.55 |
| −1e-6 | 6.36 | 8.17 |
| −1e-5 | 5.99 | 7.70 |
| −1e-4 | 5.89 | 5.89 |

The unshifted run (`r22/shift0_dd.log`) has its peaks at .05450 .05451 .05451 .05450 .05450 .05450 .05439 .05298 .04424,
so its 4 % point is near half echo 8. Over the two decades from 1e-6 to 1e-4 the 4 % point moves by 0.6 (float64, +),
0.5 (float64, −), −0.05 (double-double, +) and 2.3 (double-double, −), where 3.9 are predicted, and the steps are 1.8 at
most once and 0.5 or less otherwise. The conjecture is **not supported**. This agrees with the remark that a
characteristic edge does not change the solution inside: u* only enters through the edge, so it cannot set the drift.
The test's own limits are that the drift at p = 0 also holds the mismatch of p from the strength of the data, and that
the template is an interpolation of the first period of one cone.

Not done after this: the in-flight aim (`--aim=1`, coded and not run; its first four crossings with
d = .05 and .1 are not compared) and the four items that follow it.

## Files

- `solver/matter/one_strength.py`, `one_strength_table.py`, `plot_one_strength.py`, `plain_pulse.py`.
- `solver/matter/data/one_strength_peaks.csv` and `one_strength_peaks.svg` (peak of every half echo against its number).
- Raw: `I1331-cutpick-dh370` in the second raw-data repository (`choptuik-large-d-raw2`), with the forecasts.
