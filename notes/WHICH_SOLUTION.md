# Which echoing solution does a collapse end on when only its strength is tuned?

D = 12 (n = 10). There are 62 known echoing solutions at D = ∞, and solution n has 2n − 1 growing modes. By counting, a
collapse tuned in one number should end on solution 1, which has one growing mode. At D = 12 solution 1 has echo 2.38919
and one growing mode (a factor 13.3 per half echo), and solution 2 has echo 2.90256 and three growing modes with rates
1.3643, 2.0489 and 2.8109. The peak of 1 − g in each swing is 0.0545 for solution 1 and about 0.077 for solution 2.
This note records what the tuning in `solver/matter/one_strength.py` shows. Status: *numerical evidence*, and
*conditional* on the edge law of section 2 for every number below.

## Summary

**The method does not decide the question.** In its planted case, a collapse that starts on solution 1, tuning the
strength does not keep the echo longer than no tuning at all. The end of every run is then set by the grid's outer edge
and not by the growing mode. That solution 2's data did not end on solution 1 is therefore no evidence that they would
not, and the count of growing modes is neither supported nor contradicted. An earlier program reached solution 1's echo
for five periods from data near it (F1174).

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

`one_strength_audit.py RAWFOLDER --mutate=zeroside` likewise fails, and `one_strength_ends.py --selftest --mutate=drop`
reads one echo fewer than the planted log holds and fails.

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

24 bisections with two final ends, 18 void. The last row is the bisection of section 11 and is
valid; `r35` was stopped by the clock and has no final ends, and its two ends run in full (`r36/m_lo.log`, `r36/n_hi.log`)
are on sides −1 and −1 by the first leaving peak (the high end ended "past u*"), so that bracket is void by either rule.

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

Every run here has `--aim=1 --aimfrom=3` (u* aimed anew at each crossing from the third on), J 80, c .25, d .05, floor 1,
double-double, the cone of `r3`, and the side of section 10. Step 1 is three single runs (`r41`):

| p | end | held | first peak off .0545 | peaks 1 to 12 (x ≤ 1/m) |
|---|---|---|---|---|
| 2.5e-11 | fade | 8 | the 9th, .04827 (−11 %) | .0545 ×6 .05446 .05397 .04827 .03767 .00982 |
| 3.5e-11 | fade | 8 | the 9th, .05296 (−2.8 %) | .0545 ×7 .05438 .05296 .04421 .02707 .00189 |
| 4.5e-11 | collapse | 8 | the 9th, .05886 (+8 %) | .0545 ×6 .05453 .05480 .05886 .40448 |

The first leaving peak is the 9th at all three, below at 2.5e-11 and 3.5e-11 and above at 4.5e-11, so p* of the aimed edge
lies in (3.5e-11, 4.5e-11), and the 9th peak interpolates it to 3.76e-11. The growing mode predicts this: the offset of
p from p* sets the half echo at which the peaks leave, by 13.3 per half echo.

Step 3 (`r42`, `one_strength.py fix ... --limit=5e-12 --tol=1e-20`, 4-section rounds) bisected from 3.5e-11 and 4.5e-11
to width 8.2e-21 in 13 rounds (02:23 to 03:10 UTC, 2844 s with the two end runs). No run ended on side 0. The final ends
are run in full:

| end | p | side | held | peaks 14 to 20 | ending |
|---|---|---|---|---|---|
| lo | 3.7886796894208e-11 | −1 | 16 | .05450 .05449 .05432 .05215 .04300 .02170 .00054 | fade |
| hi | 3.78867969024e-11 (lo + 8.192e-21) | +1 | 16 | .05450 .05452 .05466 .05661 .30021 .40121 | collapse |

The echo stays at 2.3892 within 1 % for 17 half echoes at both ends (lo: 2.3892 for 14, then 2.3891 2.3875 2.3661). The
bracket is the side test's, not an enclosure: it is where the first peak to leave .0545 changes from below to above, both
ends run in full to their end. Against the untuned run of the same edge (`r34/j_p0.log`, 7 held) the tuned ends hold 9
more half echoes. The bar of section 3, at least 5 more half echoes than untuned and one more for each factor 13.3 of
the width, is **met**: the distance to p* fell from 2.9e-12 (3.5e-11, held 8) to at most 8.2e-21, a factor of at least 3.5e8
= 13.3^7.6, and 8 half echoes were gained.

This is *numerical evidence* that, on solution 1's own data and an edge aimed from the third crossing, one strength
keeps the solution for 16 half echoes, and that the drift of the peaks 5 to 7 in rounds 1 to 3 came from the edge's aim
(and from the void brackets of sections 2 and 9), not from J, c or d. The runs are limited by the digits of p: one more
factor 13.3 of width is one more half echo, to the end of the double-double grid. It says nothing about solution 2's data,
which the next section treats.

## Files

- `solver/matter/one_strength.py`, `one_strength_table.py`, `one_strength_audit.py`, `one_strength_ends.py`, `plain_pulse.py`,
  `plot_tuned_echoes.py`.
- `solver/matter/data/one_strength_peaks.csv` (the peak and the length of every half echo).
- Raw: `I1331-cutpick-dh370` in the second raw-data repository (`choptuik-large-d-raw2`), with the forecasts.
