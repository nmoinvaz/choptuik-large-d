# Which echoing solution does a collapse end on when only its strength is tuned?

D = 12 (n = 10). There are 62 known echoing solutions at D = ∞, and solution n has 2n − 1 growing modes. By counting, a
collapse tuned in one number should end on solution 1, which has one growing mode. At D = 12 solution 1 has echo 2.38919
and one growing mode (a factor 13.3 per half echo), and solution 2 has echo 2.90256 and three growing modes with rates
1.3643, 2.0489 and 2.8109. The peak of 1 − g in each swing is 0.0545 for solution 1 and about 0.077 for solution 2.
This note records what the tuning in `solver/matter/one_strength.py` shows. Status: *numerical evidence*, and
*conditional* on the edge law of section 2 for every number below.

## Summary

**Verdict.** In the tests of this note, a collapse tuned in one number did not end on solution 1 when its data started
near solution 2. Its critical point shared 3 half echoes of solution 2's own echo, and then settled on the uniform
collapse of the field (the flat FRW solution of section 12), which has no growing spherical mode by the hand derivation
of section 12.9 (checked in part): the center of a collapsing run, not a critical solution. The time on it grows like
ln(1/\|p − p*\|) with slope 1.16 ± 0.07 below and 1.06 ± 0.04 above on c (closed form 1/λ = 1.10, λ = n/(n + 1)). That
is the rate of a wrong end point, so p may be tuning the aim and p* need not be the threshold of black-hole formation;
the test says nothing on solution 1 as the gate. The end point test of section 12.9 at fixed p = 0 (not tuned):
bisecting the end point alone gives a fade/collapse boundary whose critical runs stay on the uniform collapse for about
three decades of s, with leaving-size slopes .99 (fade end) and 1.33 (collapse end) over one decade of distance, so it
neither pins 1.10 nor separates it from 1. The test as t5 wrote it (one run well on the collapsing side, p* + 1e-6,
bisecting the end point from there) cannot be run: no end point gives a fade there. Solution 1's data: end point
boundary seen, not bisected. Status: *numerical evidence* and a *conjecture* on the aim, on one edge law (section 2) at
D = 12 (n = 10), double-double, J 80.

- **Solution 2's data (families a, b, c), tuned to widths 8.5e-17 (b), 4.6e-17 (c) and 5.4e-14 (a):**
  - The two ends of every pair share 4 peaks, which is 3 half echoes of solution 2's own echo: half period 1.4513 (echo
    2.9026), peaks .0767 .0749 to .0752 .0697 and .0648 to .0669. They part at the 5th peak: the fade end drops to .035
    to .042, the collapse end jumps to .40 to .41.
  - Neither end shows echo 2.3892 (solution 1) or a peak of .0545. Solution 1's own data hold both for 16 half echoes
    (section 11).
  - After the parting, the critical run does not go on to solution 1. It settles on the uniform collapse: edge speed
    b = .51317, peak of 1 − g = .0079, centre rate dF₀/d ln s = rc = .2132, the closed forms of section 12.
  - Narrowing c from 9.4e-14 to 4.6e-17 lengthened the stay on the uniform state from 2 decades of s to 5, and narrowing
    a from 1.1e-10 to 5.4e-14 from 1 decade to 5 (rc within 1.2 % of .213201). The stay is a plateau, not an echo.
- **What the test does not show.** It does not show that no tuning ends on solution 1. Solution 1's own data end on it
  (section 11), and the counting argument (one growing mode) is not contradicted. What is shown is that data started
  near solution 2 are in the basin of the uniform collapse in this program, for the critical point of these three
  directions.
- **Still open** (sections 12.4, 12.8 and 12.9): the mode count of the coupled perturbations of the uniform collapse
  (the scalar equation is checked, the coupling to the metric is not), the end point bisection of solution 1's data, a
  self-correcting aim, a finer-grid test of the stay with its own bisection, the floor ×1.05 and J 120 controls (not
  done), the exponent on b and on four decades, the line of starts between solution 1 and b (not run), and any other D.
- **Earlier sections.** Sections 2 to 6 and 8 to 10 are earlier rounds. Section 10 lists the bisections that were void
  and the statements they carried (withdrawn). Section 11 is the valid tuned run on solution 1's data.
- **Controls.** `one_strength.py check` and the selftests of `one_strength_jump.py`, `one_strength_plateau.py` and
  `one_strength_exponent.py` each exit 0, and their mutations exit 1 (section 12.6).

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

**Void** (section 10): five of the six bisections ended with both ends on the same side, so none of these p is a
critical strength, and the spread of 1e-7 is not the spread of a tuned strength. The cause below rests on `w2/probe.py`,
which measures the growth of noise and does not use a bisection.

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

Double-double, J 80, c .25, d .05, floor 1 (raw `r3`, `r4`). **Void** (section 10): in both bisections the high end ran
to u* or the step cap ("steps", side 0), and the bisection took that as the other side. The p below are not critical
strengths:

| cone | p tuned | final width | peaks within 2 % of .0545 | echoes within 1 % of 2.3892 |
|---|---|---|---|---|
| from the float64 ray stage | −1.0102e-9 | 6.6e-17 | 4 | 6 |
| traced again from the tuned history | +5.130e-9 | 5.1e-14 | 5 | 6 |

The aimed u* moved by 7e-6. The two p differ by 6.1e-9, but neither is a critical strength, so **the claims that the
strength depends on the edge cone and that each cone iteration gains about one peak are withdrawn**. The common drift of
both ends (peaks .05451 .05450 .05450 .05431 .05221 .04648 .04237 for the first cone) is not from p. One end then fades
and the other stops at the step cap near the aimed u*. The remaining error in u* is large compared with the time left at
swing 8. J, c and d variants in double-double were **not run** (each takes 1 to 2 h on this loaded machine); only
float64 shows their dependence.

## 3. Step 2: solution 1's data as the planted case

The bar: with p tuned, echo 2.3892 holds at least 5 half echoes longer than untuned, and one more per factor 13.3 of the
bracket. A width of 6.6e-17 against |p_c| = 1e-9 is a factor 1.5e7, which is 6.4 factors of 13.3, so about 6 more half
echoes were expected. The untuned run in double-double (`r18`, both cones) holds echo 2.3892 within 1 % for 6 half
echoes and peaks within 2 % of .0545 for 4 with either cone (tuned with the second cone: 5, because peak 5 is 1.8 %
below instead of 2.04 %), so the gain in echoes is 0 and in peaks 0 or 1. The data are solution 1 itself, so p_c is only
the 1e-9 discretization error, and an error that small times 13.3 per half echo is 5e-3 at the sixth peak: the drift
seen from peak 5 (4 %) is not the unstable mode of p. The tuned runs are void (section 2), so the bar is **neither met
nor missed** by them: the untuned counts above stand, the tuned counts do not. Section 11 repeats the tuning. The check
is `one_strength.py check` (section 6).

## 4. Step 3: solution 2's three families

**These runs were aimed wrongly.** The outer edge aims at the end point with the factor q per half echo. The runs below
used q = 0.30283, which is solution 1's; solution 2's is exp(−2.90256/2) = 0.2343. They have not been repeated, so this
section records what was run and decides nothing. The bisections of the ray stage and of `r9` are also void (section
10): `r5` has both ends on side −1 for s2_a, s2_b and s2_c, and in `r9` one end of each ran to the step cap.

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
falls to .04 and .03 and then to 0, or the run collapses. **None is seen to end on solution 1**: no echo near 2.3892 and
no peak near .0545 in any row. This is the result for these data on this edge law (*numerical evidence*): one tuned
strength does not move solution 2's data onto solution 1 within 5 half echoes. The same ends untuned (p = 0, `r19`) show
the same four peaks to 3 digits, so the p = 0 runs agree with the runs at the "tuned" p, which are not critical
strengths (void), and nothing here compares a tuned run with an untuned one. The forecast of 6 to 8 peaks on 2.9026
failed (4); see `forecast.md` in the raw folder.

## 5. Step 5: a plain pulse

`plain_pulse.py` writes a Gaussian shell (r0 .2, width .07, amplitude p = the strength), with no solution in it.
Float64, light-ray edge, `ray`, J 80, tol 1e-10 (raw `r10` to `r15_c0125`). The side flag needed four tries: with peak
thresholds .1, .3, .39 and .4 the bisection converged on a peak crossing the threshold (the peak of a swing grows
continuously with p), and only a collapse at 1 − g > .7 gave a boundary. Of the seven bisections, `r10` to `r12` are
void (both ends fade, section 10); `r13`, `r15`, `r15_J60` and `r15_c0.125` end with a fade and a collapse and stand,
with the side taken as the ending word, since the plain pulse has no reference peak. At p = 0.0659578 the ends hover
with peaks .35 to .44 for about 12 swings with echoes near 0 (negative for some), then one fades and the other
collapses. J 60 and c .125 show the same state; J 100 puts p_c below the bracket (p_c depends on J at 1e-6). Float64
cannot hold a bracket of 2.8e-11, so this is the state of the family, not a tuning to that width. No echo of 2.39 or
2.90 appears; whether double-double or a finer edge would show one is **not known**.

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

Controls of round 4 (`solver/matter/one_strength.py sidecheck`, run with the f64 python):

| mutation | check that fires | exit |
|---|---|---|
| none | planted bisections: no run between the limits passes, runs between the limits stop with ZeroSide; side by ending word; measured q clamp | 0 |
| `--mutate=zeroside` (a side 0 closes a bracket, as before round 4) | the planted bisection with a run between the limits no longer stops | 1 |

`one_strength_audit.py RAWFOLDER --mutate=zeroside` likewise fails.

## 7. Not done

- A second strength tuned on solution 2's data (it needs a nested bisection in double-double, about 8 rounds of 8 rounds
  of 5 minutes) and the comparison "stays longer on 2.9026 than with one".
- D = 4 (step 4) and the plain pulse in double-double.
- J, c and d variants in double-double for step 1.
- A longer reach for solution 2's runs: the edge's cone ends at u* and each run ends after 5 or 6 peaks.

## 8. Round 2: does an error in u* make the drift?

Caveat (section 12.9): the positive shifts below ran before `--ext=1` and took a jump of −.2116 in ln r_c from the
template's end; they are not re-run and their drift numbers for positive shifts are affected.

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

## 9. Round 3: what removes the drift of the peaks 5 to 7?

The table of round 1 shows the peaks 5 to 7 of the run on solution 1's data falling to .0535, .0467 and .0446. Four
settings were changed one at a time at p = +5.12987305574e-9 with all its digits, the value that r4 called tuned (it is
not a critical strength, section 10). Cone2, double-double, J 80, c .25, d .05, floor 1; the logs are in `r32`,
forecasts in `forecast.md`: (a) the reference, (b) J 120, (c) c halved, (d) d = .1, (e) `--aim=1`, (f) `--aim=1` with d
= .1. `one_strength.py run --probe=1` also prints the peak over all x, since the stored peak is the maximum of 1 − g
over x ≤ 1/m and the maximum lies near the light cone x = 1/m. On x ≤ .5/m the peak is about .017, and at x = 0 it is 0.

`one_strength_causes.py DIR...` prints the table and, for each run, how many half echoes keep the peak within 2 % of
.0545. Its self-check needs (a) to hold 5, as the stored r4 peaks do, and `--mutate=shift` (a peak list moved by one
place) fails it with exit 1.

| run | end | held | peaks 1 to 8 (x ≤ 1/m) | echoes 1 to 7 |
|---|---|---|---|---|
| a, reference | fade | 5 | .0545 .0545 .0545 .0545 .0535 .0466 .0446 .0148 | 2.3892 ×4, 2.3900, 2.4002, 2.9547 |
| b, J 120 | fade | 5 | .0545 .0545 .0545 .0545 .0536 .0466 .0440 .0107 | 2.3892 ×3, 2.3890, 2.3869, 2.3941, 3.0322 |
| c, c halved | fade | 5 | the same as (a) to four digits | the same as (a) |
| d, d = .1 | collapse | 3 | .0545 .0545 .0545 .0511 .0485 (.4139) | 2.3892, 2.3871, 2.3988, 2.0966 |
| e, `--aim=1` | fade | 2 | .0545 .0537 .0483 .0458 .0267 .0000 | 2.3892 ×4, 6.2466 |
| f, `--aim=1`, d = .1 | collapse | 2 | .0545 .0538 .0517 .0457 .0394 (.4105) | the same as (d) |

(The complete table with both radii and ten half echoes is `causes_table.md` in the raw folder, from
`one_strength_causes.py on every log of r32 to r36`.) None of the six holds the peaks within 2 % for two half echoes
longer than (a). (b) and (c) change nothing that matters: J 120 moves the peaks 5 to 7 by about 1 %, and c halved
reproduces (a) to four digits. A larger d makes the drift earlier, (d) by two half echoes, and the interior crossings of
(d) and (f) agree to nine digits, so the aim changes the measured peak and the edge, not the timing of the center. The
first aim of (e) comes from the first two crossings, and the first crossing is the start-up swing: it gave u* = .737581
against .746193, a shift of 8.6e-3. That is the weak point of (e) and (f), not a finding about aiming.

With a characteristic edge the end of a run is set by the sign of p − p*: (d) and (f) end by collapse, p above their p*,
and (a), (b), (c) and (e) by fade, p below it. A run that leaves k half echoes earlier than (a) has p* moved by about
13.3^k times the offset of (a), which is at most the bracket width 5e-14: (d) k = 2, up to 9e-12, (e) k = 3, up to
1.2e-10. That is an estimate from the growing mode, not a measurement, and it names no cause.

### Extras

These were not asked for. The peak over all x (second row of each run in the complete table) differs from the stored one
at the peaks 5 to 7: for (a) it is .0546 .0500 .0474, so the drop the table showed at the peak 5 is partly the cut at
1/m, and the peaks 6 and 7 still fall. Smaller d: d = .025 and .0125 hold 5 as well, with peaks 6 and 7 at .0465 .0425
and .0465 .0424. `--aim=1 --aimfrom=3`, which aims anew at each crossing from the third on, keeps the aim within 1e-7 of
the true u* = .746193 through the fourth crossing and 5e-6 at the sixth: at the tuned strength it holds 5 and ends by
collapse (peaks .0545 ×4, .0546, .0557, .0943), so p is now above its p*. Then the same edge at three strengths (`r34`):

| p | end | held | peaks 1 to 9 (x ≤ 1/m) |
|---|---|---|---|
| −2.5e-9 | fade | 6 | .0545 .0545 .0545 .0545 .0545 .0539 .0477 .0369 .0089 |
| 0 | fade | 7 | .0545 .0545 .0545 .0545 .0545 .0545 .0544 .0530 .0442 |
| +2.5e-9 | collapse | 6 | .0545 .0545 .0545 .0545 .0546 .0551 .0641 (.4042) |
| +5.13e-9 (the tuned strength of the unaimed edge) | collapse | 5 | .0545 .0545 .0545 .0545 .0546 .0557 .0943 (.4342) |

The critical strength of the edge aimed from the third crossing lies between 0 and 6.5e-12, so the aim moved p* by
5.1e-9 = 13.3^(−7.3), which is why the tuned strength of (a) is now past it. This is a move of p*, not a cause.

At p = 0 the aimed edge holds 7 half echoes against 5 for (a). Two bisections of it (`r35`, `r36`) ended with one end on
side 0 ("steps" or "past u*"), so their brackets 6.4256e-12 to 6.4384e-12 are **void**: they are not a critical strength
(section 10). The runs at p = 0 and at +2.5e-9 are valid runs. They give p* of the aimed edge between 0 and 2.5e-9, and
section 11 gives 3.5e-11 to 4.5e-11. The paragraph that stood here, which said that tuning gains nothing and that the
aim moved p* by 13.3^(−7.3), rested on the void bracket and is withdrawn: with p* near 3.8e-11 the aim moved it from
5.13e-9 by a factor 135 = 13.3^(1.9). The peaks and holds of (a) to (f) above are of the runs at the stated p, which is
not a critical strength.
## 10. Round 4: which stored bisections are void

The bisection took any side that differed from the first end's side as the other side. A run that ends between the
limits has side 0 ("steps" when the step cap ended it, "past u*" when the edge's cone ended it), so a bracket could
close on a run that had neither faded nor collapsed. Such a bisection has not tuned: its p is not a critical strength.

The side is now the sign of the first peak that leaves .0545 by more than 2 % (.0771 for solution 2's data), and 0 when
no peak does; side 0 never closes a bracket (`ZeroSide`), and a bracket whose ends are not −1 and +1 stops with
`BadEnds`. `one_strength.py sidecheck` plants peak lists with a side 0 run between a fade and a collapse and must
stop, and `--mutate=zeroside` brings the old rule back and exits 1. `one_strength_audit.py RAWFOLDER` applies the new
rule to the two final ends of every stored bisection (log with a `ray:` or `fix J` line and two ends; the scan logs of
`in/` are not bisections). The plain pulse has no reference peak, so its side is the ending word. The column "limits"
is the old rule's first peak outside .02 to .1. Its own check exits 1 under `--mutate=zeroside`.

| log | p | lo | hi | side lo | side hi | limits lo | limits hi | held lo | held hi | |
|---|---|---|---|---|---|---|---|---|---|---|
| r1/s1_c_2_J60c25d05.log | 2.35e-08 (width 5.2e-19) | collapse, 7 peaks | collapse, 7 peaks | -1 | -1 | +1 | +1 | 4 | 4 | **void** |
| r1/s1_c_2_J80c25d1.log | -9.051e-08 (width 5.2e-19) | collapse, 7 peaks | collapse, 7 peaks | -1 | -1 | +1 | +1 | 4 | 4 | **void** |
| r1/s1_c_2_J80c25d05.log | 2.721e-08 (width 5.2e-19) | collapse, 8 peaks | collapse, 7 peaks | -1 | -1 | +1 | +1 | 4 | 4 | **void** |
| r1/s1_c_2_J80c25d025.log | 7.361e-09 (width 5.2e-19) | fade, 8 peaks | collapse, 7 peaks | -1 | -1 | -1 | +1 | 4 | 4 | **void** |
| r1/s1_c_2_J80c125d05.log | 5.6e-08 (width 5.2e-19) | collapse, 8 peaks | collapse, 7 peaks | -1 | -1 | +1 | +1 | 4 | 4 | **void** |
| r1/s1_c_2_J100c25d05.log | 4.261e-08 (width 5.2e-19) | collapse, 8 peaks | collapse, 7 peaks | -1 | +1 | +1 | +1 | 4 | 5 | ok |
| r2/s1_c_2_base.log | 2.6e-08 (width 6.6e-17) | collapse, 7 peaks | collapse, 7 peaks | -1 | -1 | +1 | +1 | 4 | 4 | **void** |
| r3/recone.log |  | fade, 8 peaks | steps, 7 peaks | -1 | +0 | -1 | +0 |  |  | **void** |
| r3/s1_c_2_base.log | -1.01e-09 (width 6.6e-17) | fade, 8 peaks | steps, 7 peaks | -1 | -1 | -1 | +0 | 4 | 4 | **void** |
| r4/s1_c_2_cone2.log | 5.13e-09 (width 5.1e-14) | fade, 8 peaks | steps, 7 peaks | -1 | -1 | -1 | +0 | 5 | 5 | **void** |
| r5/s2_a_2_ray_try_-1e-3_-5e-5.log | -0.0004294 (width 9.7e-11) | fade, 5 peaks | collapse, 7 peaks | -1 | -1 | -1 | +1 | 2 | 2 | **void** |
| r5/s2_b_2_ray.log | 8.064e-08 (width 6.4e-11) | collapse, 6 peaks | fade, 5 peaks | -1 | -1 | +1 | -1 | 2 | 2 | **void** |
| r5/s2_c_2_ray.log | -3.93e-07 (width 6.4e-11) | fade, 5 peaks | collapse, 7 peaks | -1 | -1 | -1 | +1 | 2 | 2 | **void** |
| r9/s2_a_2_tuned.log | 7.507e-06 (width 4.1e-12) | steps, 4 peaks | collapse, 5 peaks | -1 | -1 | +0 | +1 | 1 | 1 | **void** |
| r9/s2_b_2_tuned.log | -7.13e-10 (width 2.6e-12) | collapse, 5 peaks | steps, 4 peaks | -1 | -1 | +1 | +0 | 1 | 1 | **void** |
| r9/s2_c_2_tuned.log | 3.281e-09 (width 2.6e-12) | steps, 4 peaks | collapse, 5 peaks | -1 | -1 | +0 | +1 | 1 | 1 | **void** |
| r10/plain_pulse_ray.log | 0.06596 (width 5.7e-11) | fade, 8 peaks | fade, 8 peaks | -1 | -1 | -1 | +1 |  |  | **void** |
| r11/plain_pulse_ray.log | 0.06596 (width 5.7e-11) | fade, 11 peaks | fade, 11 peaks | -1 | -1 | +1 | +1 |  |  | **void** |
| r12/plain_pulse_ray.log | 0.06596 (width 5.7e-11) | fade, 14 peaks | fade, 14 peaks | -1 | -1 | +1 | +1 |  |  | **void** |
| r13/plain_pulse_ray.log | 0.06596 (width 5.7e-11) | fade, 15 peaks | collapse, 8 peaks | -1 | +1 | +1 | +1 |  |  | ok |
| r15/plain_pulse_ray.log | 0.06596 (width 2.8e-11) | fade, 23 peaks | collapse, 17 peaks | -1 | +1 | +1 | +1 |  |  | ok |
| r15_J60/plain_pulse_ray.log | 0.06596 (width 2.8e-11) | fade, 22 peaks | collapse, 18 peaks | -1 | +1 | +1 | +1 |  |  | ok |
| r15_c0.125/plain_pulse_ray.log | 0.06596 (width 2.8e-11) | fade, 21 peaks | collapse, 18 peaks | -1 | +1 | +1 | +1 |  |  | ok |
| r42/s1_c_2_aim3.log | 3.789e-11 (width 8.2e-21) | fade, 20 peaks | collapse, 19 peaks | -1 | +1 | -1 | +1 | 16 | 16 | ok |

24 bisections with two final ends, 18 void. The last row is the bisection of section 11 and is valid; `r35` was stopped
by the clock and has no final ends, and its two ends run in full (`r36/m_lo.log`, `r36/n_hi.log`) are on sides −1 and −1
by the first leaving peak (the high end ended "past u*"), so that bracket is void by either rule.

Logs with no final pair of ends are not listed: `r5/s2_a_2_ray_try_*`, `void2`, `void_bracket` and `r14`, `r15_J100`
(all "no change of side"), `r7_void_cap150k`, `r8_void_reopen` ("fix: no change of side") and the single runs of `r20`.

**Statements that rest on a void bisection.** Withdrawn by this audit:

- Summary: "The tuned strength is not a property of the data alone ... moves by 6.1e-9 when the cone is traced again"
  (`r3` and `r4`), "**tuning added nothing**" for solution 1's data (the tuned half of the comparison is void), and "one
  strength tuned" for solution 2's three families (`r9`, `r5`). The bars of section 2 and section 3 are neither met nor
  missed.
- Section 2: the six float64 strengths and their spread of 1e-7 (`r1`, five of six void); the two double-double p and
  the claim that each cone iteration gains a peak (`r3`, `r4`).
- Section 3: the tuned counts and "the bar is missed". The untuned counts (`r18`) are runs at p = 0 and stand.
- Section 4: the p of `r5` and `r9` and the long ends of `r20`, which are single runs at the void p. The p = 0 runs of
  `r19` stand.
- Section 5: `r10` to `r12`. The later plain-pulse bisections stand.
- Section 9: the paragraph on `r35` and `r36` (void), and the word "tuned" for p = +5.13e-9.

Not affected: the runs at fixed p (sections 8 and 9 apart from the paragraph above), the noise growth of section 2, and
the table of peaks at p = 0 and ±2.5e-9 (`r34`), since none of them uses a bracket.

## 11. Round 4: solution 1's data on the edge aimed from the third crossing, tuned to width 8.2e-21

Every run here has `--aim=1 --aimfrom=3` (u* aimed anew at each crossing from the third on), J 80, c .25, d .05, floor
1, double-double, the cone of `r3`, and the side of section 10. Step 1 is three single runs (`r41`):

| p | end | held | first peak off .0545 | peaks 1 to 12 (x ≤ 1/m) |
|---|---|---|---|---|
| 2.5e-11 | fade | 8 | the 9th, .04827 (−11 %) | .0545 ×6 .05446 .05397 .04827 .03767 .00982 |
| 3.5e-11 | fade | 8 | the 9th, .05296 (−2.8 %) | .0545 ×7 .05438 .05296 .04421 .02707 .00189 |
| 4.5e-11 | collapse | 8 | the 9th, .05886 (+8 %) | .0545 ×6 .05453 .05480 .05886 .40448 |

The first leaving peak is the 9th at all three, below at 2.5e-11 and 3.5e-11 and above at 4.5e-11, so p* of the aimed
edge lies in (3.5e-11, 4.5e-11), and the 9th peak interpolates it to 3.76e-11. The growing mode predicts this: the
offset of p from p* sets the half echo at which the peaks leave, by 13.3 per half echo.

Step 3 (`r42`, `one_strength.py fix ... --limit=5e-12 --tol=1e-20`, 4-section rounds) bisected from 3.5e-11 and 4.5e-11
to width 8.2e-21 in 13 rounds (02:23 to 03:10 UTC, 2844 s with the two end runs). No run ended on side 0. The final ends
are run in full:

| end | p | side | held | peaks 14 to 20 | ending |
|---|---|---|---|---|---|
| lo | 3.7886796894208e-11 | −1 | 16 | .05450 .05449 .05432 .05215 .04300 .02170 .00054 | fade |
| hi | 3.78867969024e-11 (lo + 8.192e-21) | +1 | 16 | .05450 .05452 .05466 .05661 .30021 .40121 | collapse |

The echo stays at 2.3892 within 1 % for 17 half echoes at both ends (lo: 2.3892 for 14, then 2.3891 2.3875 2.3661). The
bracket is the side test's, not an enclosure: it is where the first peak to leave .0545 changes from below to above,
both ends run in full to their end. Against the untuned run of the same edge (`r34/j_p0.log`, 7 held) the tuned ends
hold 9 more half echoes. The bar of section 3, at least 5 more half echoes than untuned and one more for each factor
13.3 of the width, is **met**: the distance to p* fell from 2.9e-12 (3.5e-11, held 8) to at most 8.2e-21, a factor of at
least 3.5e8 = 13.3^7.6, and 8 half echoes were gained.

This is *numerical evidence* that, on solution 1's own data and an edge aimed from the third crossing, one strength
keeps the solution for 16 half echoes, and that the drift of the peaks 5 to 7 in rounds 1 to 3 came from the edge's aim
(and from the void brackets of sections 2 and 9), not from J, c or d. The runs are limited by the digits of p: one more
factor 13.3 of width is one more half echo, to the end of the double-double grid. It says nothing about solution 2's
data, which the next section treats.

## 12. Round 5: where does the critical point of solution 2's data end?

Setting as section 11 (double-double, J 80, c .25, d .05, floor 1, `--aim=1 --aimfrom=3`, cone of each family), with
`one_strength.py fix` bisecting the side of the first peak that leaves the reference (.0771 for solution 2's data). The
bisections are valid: both ends of each are on sides −1 and +1 (section 10's rule). Raw folders `r47` to `r62`.

### 12.1 How long the critical run stays on solution 1: zero half echoes

The two ends of each pair run in full (`one_strength_jump.py run NAME P --trace=K`). Peaks are the peak of 1 − g per
half echo, echoes are 2 ln of the ratio of the gaps between crossings. Solution 1's echo is 2.3892 (half period 1.1946,
peak .0545), solution 2's 2.9026 (half period 1.4513, peak about .077).

| pair | width | log | shared peaks | their echoes | the fifth peak, fade end | the fifth peak, collapse end |
|---|---|---|---|---|---|---|
| b | 8.5e-17 | `r52` | .07666 .07521 .06969 .06476 | 2.9026 2.9026 2.9049 | .03488 | .41481 |
| c, old width | 9.4e-14 | `r55` | .07658 .07486 .06969 .06593 | 2.9026 2.9026 2.9043 | .03802 | .40012 |
| c, narrowed | 4.6e-17 | `r62` | .07658 .07486 .06969 .06593 | 2.9026 2.9026 2.9043 | .03802 | .41148 |
| a, old width | 1.1e-10 | `r55` | .07659 .07486 .06969 .06686 | 2.9026 2.9026 2.9039 | .04207 | .41277 |
| a, narrowed | 5.4e-14 | `r62` | .07659 .07486 .06969 .06686 | 2.9026 2.9026 2.9039 | .04207 | .40989 |

- **Half echoes on solution 1: none, in every pair.** No peak is at .0545 and no echo at 2.3892. The runs follow
  solution 2's own echo for 3 half echoes (4 peaks), the peaks falling from .077 to .065 as the unstable modes of
  solution 2 grow.
- **Half echoes the two ends share before they part: 3** (4 peaks, half period 1.4513 each). They part at the 5th peak:
  the fade end falls to .035 to .042 and then to 0 (echo 2.92 to 3.05, then 107 to 127 as the run stops), the collapse
  end rises to .40 to .41 and ends (b, c: `collapse, 5 peaks`).
- **Narrowing did not lengthen it.** c's four shared peaks and echoes are the same at width 9.4e-14 and at 4.6e-17 (to
  all five printed digits). The shared part is fixed by the data and the edge, as the part of section 11 that held 16
  half echoes on solution 1's data was not.
- Solution 1's own data hold 16 half echoes at both ends (`r53`: the fade end 20 peaks, the collapse end 19) with the
  peaks at .0545 and the echo 2.3892. That is the same program, the same tuning and the same side rule.

### 12.2 What the critical run does instead: the uniform collapse

After the shared peaks the narrowed critical run (c, `r62`) does not fade or collapse at once. It stays near a state
whose numbers match the flat FRW collapse a = |T|^(1/(n+1)), φ = rc ln |T|, with rc = 1/√(2(n+1)) = .213201, edge speed
b = .51316815 and peak of 1 − g at the edge .0100 (`one_strength_plateau.py uniform` and `profile`; the closed forms are
derived in `one_strength_plateau.py uniform`'s docstring).
`one_strength_plateau.py table r62/s2_c_lo.npz r62/s2_c_hi.npz` (`r62/table_c.txt`; the row 1e-6 covers s from 1e-7 to
1e-6):

| s row | rc | b | peak of 1 − g | growth of the difference of the two ends, b |
|---|---|---|---|---|
| 1e-5 | .21755 | .513490 | .008001 | .9028 |
| 1e-6 | .21335 | .513179 | .007869 | .9089 |
| 1e-7 | .21320 | .513168 | .007864 | .9091 |
| 1e-8 | .21319 | .513166 | .007863 | .9092 |
| 1e-9 | .21315 | .513155 | .007855 | .9099 |
| 1e-10 | .21277 | .513058 | .007788 | .9157 |
| 1e-11 | .20976 | .512326 | .007281 | .9741 |
| 1e-12 | .18753 | .508374 | .004684 | 2.0098 |

- c: the uniform state holds rc within 1.2 % of .213201 for the five rows 1e-6 to 1e-10, five decades of s (the row
  1e-10 is at −.2 %). At the old width (`r55`) it holds for the rows 1e-6 and 1e-7 only (rc .21310, .21117), and the row
  1e-8 is already at .19744.
- a, narrowed to 5.4e-14 (`r62/table_a.txt`): rc .21519, .21326, .21317, .21291, .21084 for the rows 1e-6 to 1e-10, all
  within 1.2 %, five decades again. At the old width (`r62/table_a_old.txt`) only the row 1e-6 is (rc .21302), and the
  row 1e-7 is at .19645. The growth rate of the difference of a's two ends is .9065 to .9134 over the rows 1e-6 to
  1e-10.
- The growth rate of the difference of the two ends is .909 = n/(n+1) over the same rows. This is the rate of the single
  unstable mode of the uniform collapse, as it must be for a bracket whose ends part along one direction (*numerical
  evidence*; a mode analysis of the uniform collapse was not made here).
- The peak of 1 − g in the plateau, .00787, is below the edge value .0100 of the closed form, so the match is in rc, b
  and the growth rate, not in the whole profile at the peak. `one_strength_plateau.py profile` gives the whole-profile
  differences.
- This is not solution 1 and not solution 2, and it is not an echo: the peaks of 1 − g do not return to .0545 or .077.
  The stationary solution of SUPERCRITICAL.md section 1 (constant (∇r)²) is a different solution: (∇r)² of the uniform
  collapse varies, 1 − p²r²/T² (notes/LIT_REVIEW.md, addendum of 2026-12-31).

### 12.3 How the critical run leaves: exponent on c

The leaving size is the s, after the run's closest approach to the uniform collapse, where max |F(x) − F(0) − F_unif(x)|
passes 1 % of the uniform field step (`one_strength_exponent.py`, `--bar=.01`). `p*` of c is the midpoint of the
narrowed bracket, 1.50939880148e-9 (`r62/pstar_c.txt`; half width 2.3e-17). The ladder runs sit at 1e-15 and 3e-16 on
each side of it (`r62/jobs_c_ladder.txt`, `r62/jobs_c_ladder3.txt`).

| run | \|p − p*\| | s at leaving |
|---|---|---|
| `r55` c, collapse end | 5.783e-14 | 7.663e-08 |
| `r55` c, fade end | 3.658e-14 | 4.679e-08 |
| `r62` c, fade end, d1e-15 | 1.000e-15 | 8.953e-10 |
| `r62` c, collapse end, d1e-15 | 1.000e-15 | 8.941e-10 |
| `r62` c, fade end, d3e-16 | 3.000e-16 | 2.242e-10 |
| `r62` c, collapse end, x3e-16 | 3.000e-16 | 2.472e-10 |
| `r62` c, collapse end, narrowed | 2.395e-17 | 2.085e-11 |
| `r62` c, fade end, narrowed | 2.305e-17 | 8.572e-12 |

`one_strength_exponent.py fit r62/pstar_c.txt` on these runs (`r62/exponent_c4.txt`): the slope of ln s_leave on ln \|p
− p*\| is 1.1625 below p* (4 runs, 3.20 decades of \|p − p*\|) and 1.0587 above (4 runs, 3.38 decades). Below, ± 0.0651
is the leave-one-out half range of the slope: a spread over runs, not an enclosure. Above, ± 0.0446 is the leave-one-out
half range. The two near points of each side are bracket ends, so their distance from p* is known only to within their
own half width 2.3e-17; the ladder points at 1e-15 and 3e-16 are not. One growing mode of rate λ = .909 gives 1/λ =
1.10, forecast 1.10 ± .03. The slopes are +0.062 (below) and -0.041 (above) from it. The slope of the early two-point
version (`r62/slopes_c.txt`, `one_strength_slope.py slope`) was 1.168 and 1.054. b was not narrowed, so there is no fit
on b. a, from two points per side (`r62/leave_a.txt`, p* the midpoint of its narrowed bracket 9.5231517869e-7), has 1.04
(fade end, 3.59 decades) and 1.09 (collapse end, 2.17 decades), with no error bar: the narrowed point's distance is a
bracket half width, 2.7e-14, and is known only to a factor of 2.

### 12.4 What is not done

- **Floor ×1.05 control.** The edge's floor (`--floor=1`, b = max(law, w(1))) scaled by 1.05 moves the critical strength
  of b from −1.36e-9 to about −3.1347e-6 (float64 ray, width 4.2e-11, `r60/cone_s2_b_f105.txt`), so a control at the
  same p is invalid: the same-p ends all fade after 4 peaks with b pinned at the floor (`r56`, `r59`). The
  double-double bisection at floor ×1.05 stopped twice with `fix: no change of side` (rc 1, `r60`, 12:01 and 13:27
  UTC, also with `--limit=1e-7`). Unresolved: whether the stay on the uniform collapse survives a change of floor.
- **J 120.** Not done. The two c runs at J 120 were stopped after six minutes with empty logs (`r51_stopped_J120`),
  since a J 120 run costs 2.25 times a J 80 run and no bisection at J 120 existed.
- **b narrowed beyond 8.5e-17 and the exponent on four decades.** Not done.
- **The line of starts between solution 1 and b.** `scripts/mixbase.py` exists (selftest passes) and no run was made.
  Which starts end on solution 1 and which on the uniform collapse is therefore known for the two kinds available: the
  data of solution 1 (16 half echoes on solution 1, section 11) and the three families of solution 2 (uniform collapse).
- **A finer or coarser grid with its own bisection.** Not done (section 12.8): at the same p, J 60 fades after the four
  shared peaks.
- **The mode count of the uniform collapse.** Done in part (section 12.9): the scalar equation is checked, the coupling
  to the metric is not.
- **End point bisection of solution 1's data, and a self-correcting aim.** Not done (section 12.9).
- **D 8.** No D 8 start exists in this folder, so the forecast for D 8 (r .92582, rate .85714) was not tested.

### 12.5 Reversal look (answer: no)

Whether the critical run shows the reversal family's signature (rest at |dφ/d ln r| = 1/√2 and one sign change): the
edge slope dF/d ln x in the window s 5e-2 to 1e-4 has extremes ±.62 for b, c and a (±.53 for solution 1), all smooth
half-echo extrema; the centre rate decays monotonically to .2132 after the last echo with no further sign change
(`r61/rest_slope.txt`, `r61/rest_f0rate.txt`, scripts `rest_slope.py`, `rest_f0rate.py`). F(x) is the stored profile
and no closed-form match was made.

### 12.6 Controls

- A control for 12.1: `one_strength.py sidecheck --mutate=zeroside` exits 1 and the audit of section 10 puts the
  bisections of `r47` to `r49` on sides −1 and +1.
- For 12.2: `one_strength_plateau.py selftest` returns the planted rc and growth rate (exit 0) and `--mutate=step` reads
  the planted pair at equal step and exits 1.
- For 12.3: `one_strength_exponent.py selftest` recovers the planted exponent (exit 0), `--mutate=enter` exits 1; the
  same for `one_strength_slope.py selftest` and `--mutate=swap`.
- For 12.8: `one_strength_plateau.py profile` exits 1 when a window's difference passes its bar (2e-3), as it does in
  the windows that hold the leaving (`r62/profile_resolution.txt`).
- For the jump test: `one_strength_jump.py selftest` exits 0, `--mutate=jump` exits 1.

### 12.7 What would settle it

The bisection of solution 1's data in the end point at p = 0 (between ushift 0 and 1e-4) with its leaving size, a scan
of the (p, ushift) plane at a second p, a re-aim on the run's own center with a smoothed estimate, the run of floor
×1.05 with its own bisection (the threshold moves, so every control needs one), J 120, three or more widths per side on
b and c for the exponent, and a line of starts between solution 1's data and b.

### 12.8 Three questions on the stay

Is the stay on the uniform collapse a critical solution, or only how the center of a collapsing run looks? Three
points decide it. (1) is open, (2) and (3) are answered for c and a at J 80.

**(1) Growing modes of the uniform collapse at D = 12.** Not counted by the program (see section 12.9 for the hand
derivation). No linearization about the uniform collapse was made in this task, and no literature on the mode count of
the flat homogeneous collapse of a scalar field was read, so no mode count is quoted. What the runs show is one growth
rate: the difference of a pair's two ends grows as s^−λ with λ = .909 (section 12.2), which is n/(n + 1) = .90909.
Whether other growing modes exist and have an amplitude too small, or a rate too small, to show in 5 decades is not
known. What would show a second mode in the runs: a cap of s_leave that does not follow \|p − p*\| when the bracket is
narrowed. None is seen (the table of 12.3, c: runs at five distances over 3.2 to 3.4 decades; a: slopes 1.04 and 1.09
over 2.2 to 3.6 decades, `r62/leave_a.txt`), in two families whose data differ. That is the signature of one tuned
direction, not a count: a mode of rate λ₂ at amplitude A₂ would cap the stay at s ~ s₀ A₂^(1/λ₂), which a small A₂ or λ₂
pushes below the smallest s_leave reached here, 8.6e-12.

**(2) Does the time on it grow like ln(1/\|p − p*\|)?** Yes, on both sides, for c and for a. The time spent is
ln(s at the start of the stay / s_leave), and s_leave falls as a power of \|p − p*\|, so the time grows linearly with
ln(1/\|p − p*\|) with slope 1/λ in ln s per unit of ln(1/\|p − p*\|):

| family | side | runs | decades of \|p − p*\| | slope | error bar |
|---|---|---|---|---|---|
| c | fade end (below p*) | 4 | 3.20 | 1.1625 ± 0.0651 | leave-one-out half range (a spread over runs, not an enclosure) |
| c | collapse end (above p*) | 4 | 3.38 | 1.0587 | ± 0.0446 leave-one-out half range |
| a | fade end | 2 | 3.59 | 1.04 | none (two points, the near one is a bracket end of half width 2.7e-14) |
| a | collapse end | 2 | 2.17 | 1.09 | none (two points, the near one is a bracket end of half width 2.7e-14) |

The closed-form value is 1/λ = 1.10, forecast 1.10 ± .03. The fade end does not form a horizon, and stays on the uniform
collapse for the same decades. A homogeneous collapse that ends in a horizon does not do that, and its stay would not
depend on \|p − p*\|. So the stay is what the critical point of this tuning looks like, with the slope 1/λ measured. The
error bars are small enough to say the slope is within about .1 of 1.10, and not small enough to separate it from 1.

**What the two answers give.** (2) is yes. (1) is open, so the claim that at D = 12 there are two critical solutions
for spherical data (solution 1 and the uniform collapse) is not made. It would follow if the uniform collapse has
exactly one growing mode, which this note does not show.

**(3) Does the grid resolve those decades?** The scheme solves the constraints by quadrature (δ, w and s φ̇ are
integrals of the fields over x), so a constraint residual is not a separate quantity here. The check is against the
exact solution. The uniform collapse is an exact solution of the full equations, in closed form in the code's gauge
(`one_strength_plateau.py profile`), and the table below gives the largest difference of F(x) − F(0) and of g from it
over each window of s (`r62/profile_resolution.txt`; in the rows printed at the end of each window the largest
difference is at the edge x = 1):

| run | s from 1e-7 to 1e-6 | 1e-9 to 1e-7 | 1e-11 to 1e-9 |
|---|---|---|---|
| c, fade end (4.6e-17) | 2.5e-4 | 2.1e-5 | 1.4e-3 |
| c, collapse end | 2.5e-4 | 4.7e-5 | 3.3e-3 |
| a, fade end (5.4e-14) | 3.1e-3 | 1.2e-4 | 7.4e-3 |

The bar of the leaving size is 1 % of the field step, 1.6e-3. The window 1e-9 to 1e-7 sits 1.3 to 2.9 orders below it,
the window 1e-7 to 1e-6 is the settling after the last echo (above the bar for a), and the window 1e-11 to 1e-9 holds
the leaving. The difference is not a floor: it falls to a minimum (`min dev` of `one_strength_exponent.py`: 2.1e-7 for
c's fade end at s = 2.9e-8, 3.3e-6 for its collapse end, 1.7e-6 for a's fade end) and then grows as the one mode, so
the grid's own error on the stay is no larger than those minima: 1.3e-6, 2.0e-5 and 1.0e-5 of the field step. A
leaving set by the grid would be a floor that does not move with \|p − p*\|. It moves: s_leave falls with
\|p − p*\| over 3.2 decades and 3.7 decades of s without saturating (12.3). The bracket's width at the end, 4.6e-17, is
3e-8 of p* and the arithmetic is double-double (1e-31), and each end's side is its own ending (`--final=1`: collapse or
fade), so the bisection is not ended by the grid or by the arithmetic. The growth rate read from
the pair, .9091 to .9092 at rows 1e-7 to 1e-8, is n/(n + 1) = .90909 to 4 digits.

A finer grid at the same p does not test this: p* moves with J. The same end (c, fade end of 4.6e-17) at J 60
(`r64/s2_c_lo_J60.log`, `r64/table_J60.txt`, cut after 70000 steps at s = 2.8e-12) shares the first four peaks with J 80
(.07658 .07486 .06967 .06600 at J 60, .07658 .07486 .06969 .06593 at J 80) and then fades at once, with no stay ( rc
.0006 at s 1e-6, b = .5000). So at J 60 the same p is far from p*, and the shared part agrees to 1.1e-3 in the fourth
peak (the third echo differs: 2.9088 at J 60, 2.9043 at J 80). The same end at J 100 (`r64/s2_c_lo_J100.log`,
`r64/table_J100.txt`, cut at 140000 steps at s = 1e-8) has the four shared peaks of J 80 to four digits (.07658 .07486
.06969 .06593, echoes 2.9026 2.9025 2.9052 against 2.9026 2.9026 2.9043), a fifth peak .03991 (J 80: .03802), and then
fades with no stay (rc −.0006 at s 1e-6, b .5000). A test of the stay on a finer or coarser grid needs its own bisection
at that J from a bracket of unknown width, about 13 halvings to reach relative width 1e-6; a J 60 run to s = 3e-12 took
6 min. That bisection was not made. **Open.**

### 12.9 The uniform collapse has no growing spherical mode (by hand, checked in part)

Reading by t5 (derivation by hand, checked here in part). The flat homogeneous collapse of a massless field is
a ~ T^(1/(n+1)), with conformal time η = ∫ dT/a ~ T^(n/(n+1)). Its field and curvature perturbations obey
ψ_ηη + ψ_η/η = Δψ in n + 1 space dimensions, for every n. The self-similar solutions are
η^(−l) ₂F₁(l/2, l/2; (n+1)/2; (r/η)²), and they are smooth at the cone r = η only for l = 0, −2, −4, ...: none grows. A
shift ε of the end point along the null coordinate is seen as ε/η, which per unit of −ln (cone radius) is the rate
n/(n+1) = 10/11 = .909, the rate measured in 12.2 (slope 1/λ = 1.10). So the stay is how the center of any collapsing
run approaches its first singular point once the cone is aimed at it, and p* would tune that aim.

What was checked (`one_strength_modes.py`, mpmath at 60 digits, `r68/modes.txt`, exit 0):

- The friction term: (d − 1) a'/a = 1/η for d = n + 1 space dimensions and a ∝ η^(1/n).
- The residual of ψ_ηη + ψ_η/η − Δψ for η^(−l) ₂F₁ is at most 4.6e-41 at l = .7, 2 and −2 (d = 11). With the friction
  2/η (`--mutate=friction`) it is .35 to 2.0 and the script exits 1 (`r68/modes_mutate.txt`).
- The coefficient B = Γ(c) Γ(l − c) / Γ(l/2)² (c = d/2) of the piece (1 − z)^(c − l) that is not smooth at the cone is
  zero for l = 0, −2, −4, −6 and not zero for the integers 4 to −5 in between. For real l > 0 the zero is excluded by
  the poles of Γ(l/2) only by hand, not by the script.

What was not checked: that the coupled perturbations of metric and field reduce to this one equation (no gauge-invariant
combination was derived); that an end point shift is exactly ε/η (time translation is not a symmetry of the flat
collapse, so this holds to leading order near the center); non-spherical modes; and any count of modes with the
program's own linearization.

**The end-point test.** The edge law aims at a fixed end point u*. `one_strength_aim.py fix` bisects the shift of that
end point at a fixed strength p (`--aim=2`: the template of the cone is not re-aimed, the run ends "past u*" when u
reaches the shifted end point; side +1 collapse, −1 fade). Two fixes came first. The template of the cone (ln r_c
against the time to go) was periodic and jumped by .21 in ln r_c for a time to go above the cone's first point, which
any positive shift reaches, so `--ext=1` continues the table's end slope there. And a run whose field has gone and whose
edge runs in on a null ray never crosses the center again and was never classified (150000 steps, "steps"), so
`--flat=1e-5` ends such a run as a fade.

- **Void:** the bisection `r66/c_p1e-6.log` (p = 1e-6, before `--ext`) closed at ushift 0.0 with width 2.8e-13. That
  boundary is the template's jump, not a threshold (at p = 1e-4 the same side change sits at ±1e-9 of ushift 0). Not
  used. Section 8's positive shifts (+1e-6, +1e-5, +1e-4) ran before `--ext` and took the same jump in the template and
  in the initial size; their rows are not re-run here. The negative rows do not reach the jump.
- **t5's test as written cannot be run.** At p = 1e-6 and 1e-7, on the collapsing side, shifts from −1e-3 to +3e-2
  all collapse with 4 peaks (`r65/e_p1e-6_*`, `g_p1e-7_*`), and a shift below about −2e-3 ends "past u*" after 3 peaks
  (side 0), before any fade. The end point alone does not reach a fade from a collapse that far from p*.
- **What the end point does tune:** at p = 0 (fade side, not tuned) ushift 0 and −1e-3 and +1e-5 fade after 4 peaks and
  +1e-3 collapses (6 peaks, `r65/b_p0_*`). At ushift 0 (aim 2, cone aimed at the p*-tuned run) p* lies in
  (1.5625e-9, 3.125e-9] (`r67/c_aim2.log`, stopped at that bracket). So the boundary in the (p, ushift) plane crosses
  both axes: p* ≈ 2e-9 at ushift 0 and ushift* = 8.708e-4 at p = 0.

**The bisection.** At p = 0 (fade side, not tuned) the end point shift is bracketed by ushift 1e-5 (fade, 4 peaks) and
1e-3 (collapse, 6 peaks) and bisected in four-section steps in double-double (`r66/c_p0_ext.log`, then
`r66/c_p0_ext2.log` from its bracket, stopped at width 3.78e-9 for time). Result ushift* = 8.708061e-4 ± 1.9e-9, where
± is half the width of the last bracket (`r66/ushift_star_c2.txt`), an enclosure by the side rule and not a rigorous
one. The ends of the last bracket (`r66/c_p0_ext2.log`) share 5 peaks (.07666 .07553 .07215 .06922 .05698). The fade end
then disperses and the collapse end jumps to .41.

**Traced runs** (`scripts/r69_leave*.sh`, p = 0, ushift = ushift* ± d, twelve runs in `r65/`), with the stay read from
`one_strength_plateau.py table` (`r69/table_lo_d1e-8.txt`, `r69/table_hi_d1e-8.txt`); rc is negative because the
field's sign is the opposite of the closed form's, whose magnitude is .2132:

| run (d = distance from ushift*) | s from 1e-5 | 1e-6 | 1e-7 | 1e-8 |
|---|---|---|---|---|
| fade end, d 1e-8: rc, b, 1−g peak | −.2187, .51356, .00802 | −.2129, .51307, .00779 | −.2096, .51230, .00726 | −.1867, .50826, .00461 |
| collapse end, d 1e-8: rc, b, 1−g peak | −.2188, .51358, .00804 | −.2138, .51328, .00794 | −.2164, .51402, .00847 | −.2391, .52551, .0175 |

Both ends of d = 1e-8 stay on the uniform collapse (|rc| .2132, b .5132, peak .00787 as in 12.1) for about three decades
of s (1e-4 to 1e-7) and then leave, the fade end to dispersal and the collapse end to the horizon. At d = 1e-6 the stay
is one decade, and at d = 1e-4 the run does not settle on it at all (a shared 5th peak .057 and nothing held). So the
stay is long only near ushift*, as for p. Two differences from the p-tuned critical runs: the pair shares 5 peaks and
the parting is at .057, not the 4 peaks and .035 to .042 of 12.1, and the stay is 3 decades at a relative distance of
1e-5 (the p runs reached 5 decades at 3e-8).

**The leaving size against |ushift − ushift*|** (`one_strength_exponent.py fit --x=ushift`, departure bar 1 % of the
field step, `r69/exponent_ushift_c.txt` and `r69/exponent_ushift_c_all.txt`):

| runs | decades of d | fade end slope | collapse end slope |
|---|---|---|---|
| d = 1e-8, 3e-8, 1e-7 (3 per side) | 1.0 | 0.988 | 1.334 |
| d = 1e-8 to 1e-4 (6 per side) | 4.0 | 0.589 ± 0.090 | 0.790 ± 0.102 |

The ± is the leave-one-out half range, a spread over runs and not an enclosure. The closed form is 1.10. Over the one
decade in which the runs sit on the stay (d at most 1e-7, which is at least 50 half widths of the bracket from its
centre) both slopes are within .25 of 1.10 and the two sides differ by .35, so the test does not pin the slope to 1.10
or separate it from 1; d ≥ 1e-6 saturates (s_leave 1.9e-5 at 1e-4, 1.3e-5 at 1e-5), which lowers the four-decade
slopes. The bracket was not narrowed past 3.8e-9, so no longer stay was tried.

**What this says about t5's reading.** Supported: a run held at fixed p, with nothing tuned in p, stays on the uniform
collapse for decades of s when only the end point is bisected, its leaving size falls as a power of the distance with
slope near 1, and the fade side does not form a horizon. So the stay does not need p to be tuned: it is reached by
tuning the end point alone. Not supported as written: the test at p = 1e-6 or 1e-4 on the collapsing side (p* + 1e-6),
because the end point does not fade there in its range (above). And a tuning in one number, either p or ushift, crosses
the same boundary in the (p, ushift) plane, which this note cannot separate into "the aim" and "a strength": both
parameters change the same field through the same law. What the note shows is that a stay on the uniform collapse is a
property of the two-parameter boundary, and is not reached only by the strength.

**Solution 1's data** (`s1_c_2.txt`, cone `cone_s1_c_2_r3.json`, aim 2, `--ext=1`, `--flat=1e-5`, `r65/s1_*`): at p = 0
and ushift 0 the run fades after 10 peaks (echo 2.3892 for eight half echoes, peaks .05450 to .05298, .04424, .02725);
at p = 1e-9 and ushift 0 it collapses after 8 peaks; at p = 0 and ushift 1e-4 it collapses after 9 peaks, at 1e-2 after
8. So an end point boundary exists for solution 1's data, between ushift 0 and 1e-4 at p = 0. It was not bisected and no
leaving-size fit was made (time), so whether its critical run stays on the uniform collapse or on solution 1 is **not
shown**. Its 10 peaks at p = 0 are all solution 1's echo, as in section 11.

**Self-correcting aim.** Not done, and not judged possible in the time. Re-aiming at every step makes the law's offset
term ln(s) − target identically zero, which removes the feedback that keeps s, and re-aiming at every crossing is
`--aim=1`, used in 12.1 to 12.8. What the boundary in (p, ushift) shows is that at a fixed aim the fade and collapse
sides exist in p, so one bisection in p from solution 2's data reaches the same boundary; it does not say which of the
two is "the aim". The next step is to scan the (p, ushift) plane with the extended template at a second p (for example
1e-8), and to run `--aim=1` with a smoothed end point estimate (`--aimfrom`) from solution 2's data.

## Files

- `solver/matter/one_strength.py`, `one_strength_table.py`, `one_strength_audit.py`, `plain_pulse.py`.
- `solver/matter/one_strength_jump.py`, `one_strength_plateau.py`, `one_strength_exponent.py`, `one_strength_slope.py`
  (section 12).
- `solver/matter/data/one_strength_peaks.csv` (the peak and the length of every half echo).
- Raw: `I1331-cutpick-dh370` in the second raw-data repository (`choptuik-large-d-raw2`), with the forecasts.
