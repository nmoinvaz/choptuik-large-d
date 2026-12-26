# Forecasts: faster points for solutions 3 to 9 at low D (#1326, #1328)

Written 2026-12-26 07:25 UTC, before the runs they are about.

## Stage 1

1. **The constraint test.** At D 9.4, M 32, the 62 weak directions fall in two groups: 36 with singular values 1.5e-16 to
   2.2e-11 (`d4(0)`, harmonics 1.5 to 15.5) and 26 from 5.4e-10 to 7.5e-5 (`m3(1)`, `s3`, `d3` near the light cone).
   Forecast: a unit change along the second group breaks the constraint by more than 1e-2, along the first by less than
   1e-4. If so, the second group is fixed by the constraint and the first is not. Fails if the second group's changes
   are below 1e-3.
2. **Solution 2's singular values.** Forecast: at D 12, M 32 its smallest is 1e3 to 1e6 times solution 3's at D 12, and it
   grows as D falls to 8. That would explain why solution 2 needed no cuts.
3. **The singularities of the series.** Forecast: the series of E in v has a pole nearer to 0 than the first singularities
   of Y, Z and c. E solves a Riccati equation in u, so its poles move with the state, and at a pole 1/b and c have simple
   zeros while Y, Z, c and alpha a stay analytic. If so, E's divergence near D 8 to 10 comes from the choice of the
   unknown, and 1/b or alpha a in its place removes it. Fails if E and Y have the same radius.
4. **The profile.** Forecast: over 90% of the time at J 600 is in the convolutions of the 2K + 1 tangents (`linear`), at 384
   bits. The time grows as J^2 K^2 G.

## Stage 1, second part (07:33 UTC, before the runs)

5. **The constraint in the weak directions** (`rtshoot newton --noise`), M 32. Forecast: from the prediction at D 9.1 whose Delta
   is 5.9e-7 off (its |F| is 9.3e-6) the solve ends within 2 Jacobians, and Delta is within 1e-6 of 4.2455826; from the prediction at
   D 8.8 (3.5e-6 off) within 1e-6 of the series value. The control (the constraint with a wrong half) must fail or miss by more than
   1e-4. Fails if a stage needs more than 4 Jacobians.
6. **The series solver in double-double.** At D 12, M 41, J 330 a Newton step takes 27.6 s with 6 words, 11.1 s with 3 words
   (`-DFL=2 -DIL=1 -DGROW=24`), the same omega in 34 digits. Forecast: double-double on two lanes takes 2 to 4 s and gives
   Delta to 1e-12.

## 2026-12-26 10:58 UTC, solution 3 below D 3.2, before D 3.17 and all lower points are solved

From the points at D 3.2 and above, polynomials of degree 4 to 8 in sqrt(D - 3), and the same without D 3.2 for the spread:

| D | forecast | +- |
|---|---|---|
| 3.17 | 14.73639 | 0.00001 |
| 3.14 | 14.83826 | 0.00002 |
| 3.1 | 14.9423 | 0.0001 |
| 3.067 | 14.9779 | 0.0005 |
| 3.05 | 14.9630 | 0.0011 |
| 3.02 | 14.807 | 0.006 |
| 3.01 | 14.658 | 0.012 |

Maximum: 14.9779 at D 3.0671. The forecast for D 3.2 was 14.6222 +- 0.0002; the point is 14.6221778783.

## 2026-12-26 11:19 UTC, again before D 3.08 and all lower points are solved, from the points at D 3.1 and above

| D | forecast | +- |
|---|---|---|
| 3.08 | 14.97151 | 0.00003 |
| 3.067 | 14.97755 | 0.0001 |
| 3.05 | 14.9620 | 0.0004 |
| 3.02 | 14.799 | 0.004 |
| 3.01 | 14.640 | 0.012 |

Maximum: 14.9776 +- 0.0001 near D 3.0675. D 3.17, 3.14 and 3.1 came out at 14.736389, 14.838257 and 14.942210: the first forecast was 0.9e-4 too high at D 3.1.

## 2026-12-26 11:32 UTC, solution 4 walked from D 9.5 to 9 and 8.5, before the runs

The states: D 9.5 (Delta 4.832407874, +5.9e-7 off the series) and D 10 (+8.6e-7), both solved to the stage 1e-19 from converted starts, and the seeds at D 11 to 14.
Steps of 0.25 in D, 48 points. A prediction multiplies the offsets of the last two states by weights of 2.5 to 6.

- Coordinator's forecast: |offset| <= 6e-7 at D 9 and smaller at D 8.5.
- Mine: the offset grows, to between 1e-6 and 6e-6 at D 9, with either sign, because the stage 1e-19 keeps what the start says there. At D 8.5 a start
  moved by 1e-5 in Delta loses less than half of that.

11:46 UTC, result: +1.8e-6 at D 9.25 against the interpolated series, +7.0e-6 at D 9. The offset grew; the walk was stopped there.

## 2026-12-26 11:46 UTC, solution 3 before D 3.05 and all lower points are solved on 192 points, from the points at D 3.067 and above

The polynomials in sqrt(D - 3) of degree 4 to 8 now fall one after the other, so the forecast is their last value moved on by about one more step.

| D | forecast | +- |
|---|---|---|
| 3.05 | 14.9618 | 0.0002 |
| 3.037 | 14.9212 | 0.0006 |
| 3.028 | 14.8690 | 0.0015 |
| 3.02 | 14.794 | 0.004 |
| 3.0145 | 14.716 | 0.007 |
| 3.01 | 14.622 | 0.015 |

Maximum: 14.97754 +- 0.00002 near D 3.0676.

## 2026-12-26 12:55 UTC, solution 4 at D 9 from the double-double converter's start (floor 3.0e-5), before the solve

Known value: 5.115261042572 (series). An earlier start with floor 4.1e-5 ended 1.2e-5 off at the stage 1e-19.
New in this solve: --cut=3e-3. In the earlier solves one singular value of 1.2e-3 to 2.1e-3 sat just above the cut of 1e-3. While it did (94 weak
directions), the strong part stalled near 1e-9. When it fell below (95), the strong part converged to 1e-28. And the stage 1e-26 is tried.

- Forecast: no solve within 1e-7. Delta ends between 1e-6 and 2e-5 off, and a start moved by 1e-5 does not come back.
- The strong part no longer stalls. If it does, the reading of the cut is wrong.

13:02 UTC, result: not solved in 9 Jacobians, Delta 5.115255512, -5.5e-6 off, inside the forecast. The strong part still stalled in Jacobians 1 to 4 with
--cut=3e-3 and 94 weak directions, so the reading of the cut was wrong: the 95th singular value itself moves by about 1e-2 when the state moves by 1e-5.

Next, from that end state: stages in steps of 10 (1e-19, 1e-20, ... 1e-24, 1e-26) with exact factors throughout. Reason: a stage ends only when its step is
below 1e13 times the next stage's noise, so from 1e-19 straight to 1e-26 the step must fall to 2e-12, and it stays near 1e-7. At D 9 the smallest singular value is
1.6e-20, 1e5 times D 10's, where the same stages failed.
- Forecast: 40% that Delta comes within 1e-7 of 5.115261042572 in 12 Jacobians. If not, it stays between 1e-6 and 1e-5 off.

## 2026-12-26 13:23 UTC, solution 4 at D 9 from a repaired start, before the solve

The run of finer stages was stopped after one Jacobian (-5.5e-6 off, unchanged): the start turned out to be wrong in one unknown only. omega_3^+ has a bump of up to 4e-4 in t
at xi 0.2 to 0.6. The two equations of omega_1 give omega_3^+ and omega_3^- from the other unknowns without solving anything, and 16 to 20 harmonics can then be kept.
Known value: 5.115261042572. The start with 10 harmonics: the first step moved Delta by +4.7e-6.

- Forecast: the first step moves Delta by less than 1e-6. The solve ends within 1e-6 of the known value (75%), within 1e-7 (45%).
- A start moved by 1e-5 comes back to within 1e-7: 35%.

## 2026-12-26 13:49 UTC, solution 4 at D 9 on 64 and 96 points

On 48 points the repaired start crept to +2.3e-7 with the constraint stuck at 3.8e-10; stopped. On 64 points, with the constraint trusted to 1e-11, the solve went
1.5e-4 off at first and came back: 5.1152610929, +5.0e-8 from the series, whose own error at D 9 is 7.3e-7 (points_series_s4low.csv). "rows" is 1.3e-6, above the
limit 3e-7. Forecasts, before the results:

- 64 points moved by 1e-5: back to within 1e-7 of 5.1152610929: 50%. Within 1e-6: 75%.
- 96 points from the repaired start: within 2e-7 of 5.1152610929: 65%.

## 2026-12-26 14:07 UTC, solution 4 at D 9: results, and a quad-double run

- 64 points moved (Delta +1.8e-6): ended 9.2e-7 off, exit 0. The forecast for 1e-7 missed, the one for 1e-6 hit.
- 96 points from my repaired start: the solve broke down in the first Jacobian (constraint 3.1e-4). Miss.
- From the start of the fixed converter on 48 points: 4e-8 to 1.9e-7 above the series value, rows 1.5e-6, exit 1.

Quad-double from that state, stages 1e-26, 1e-30, 1e-34, exact factors, at most 75 minutes. Forecast: rows fall below 1e-8 and Delta settles
within 1e-6 of 5.115261042572: 30%. The more likely end is that the stage 1e-26 does not converge, as at D 10.

## 2026-12-26 14:07 UTC, solution 3 below D 3.01

Results: D 3.0145 14.7146903429 (forecast 14.7147 +- 0.0005) and D 3.01 14.6171348829 (forecast 14.617 +- 0.002), both hit; D 3.01 was refused once and
solved after a half step at D 3.012146.

| D | forecast, polynomials in sqrt(D - 3) through 5 to 8 points | +- |
|---|---|---|
| 3.008 | 14.5571 | 0.0003 |
| 3.0065 | 14.5010 | 0.0010 |
| 3.005 | 14.4310 | 0.0030 |

## 2026-12-26 14:17 UTC, solution 4 at D 9: two last tries in double-double from the clean 64-point state

- Stage 1e-28 with exact factors, last node 0.9: the smallest singular value is 1.5e-25 and Delta moves by 0.14 per unit of its
  direction, so noise of 1e-28 leaves Delta open by 1e-28 / 1.5e-25 x 0.14 = 9e-5. Forecast: it does not settle within 1e-7 (90%). For 1e-7 the noise must be
  1e-31, below double-double.
- Last node 0.8 on 48 points: the cone series converges from the clean state (65%); the smallest singular value rises to 1e-23 to 1e-21 (60%); a kick comes back
  within 1e-7 (20%).

## 2026-12-26 14:40 UTC, solution 3 below D 3.008, in ln(D - 3)

D 3.008 gave 14.5571553252 (forecast 14.5571 +- 0.0003, hit). Leaving points out shows that ln(D - 3) fits better than the root below D 3.15.
Solution 3 at D 3.0065, polynomials in the logarithm through 5 to 9 points: 14.50140 +- 0.00005 (the root gave 14.5010 +- 0.0010).
D 3.005: 14.4328 +- 0.0003 (the root gave 14.4310 +- 0.0030).

## 2026-12-26 14:46 UTC, solution 4: the kick at D 11

Seen before this was written: the lowest singular value of the clean D 11 state on 48 points is 2.0e-22 with float64 factors, the kick moved Delta by +2.5e-6
(not by 1e-5: the 87 directions share the length), and the first step at the stage 1e-12 took 5.2e-7 of it back.
Solution 4's lone weak direction was 1.5e-25 at D 9 and 3.0e-27 at D 10, so about 5e-29 at D 11. For Delta to 1e-7 the equations would have to hold to 4e-35.
Forecast: the stage 1e-26 does not bring Delta back; it ends 5e-7 to 3e-6 above the start's 4.1915274329. If it comes back within 1e-7, my picture of the weak direction is wrong.

## 2026-12-26 14:54 UTC, solution 4: going down with the period not fixed, the kick at D 7, 6.5 and 6

The lone weak direction's singular value was 1.5e-25 at D 9 and 3.0e-27 at D 10 (1.7 decades per unit of D); solution 3's rose by 1.2 to 1.8 decades per unit from D 8.5 to 7.
Delta moves 0.14 per unit of the direction. With equations held to n and a prior p a kick keeps the part (n/(sigma p))^2 of its size; p is 1e-3 in the last calls.
What double-double leaves is Delta's error 0.14 n0/sigma with n0 about 1e-29.

| D | period, from the values at D 8 and above | sigma, 1.2 to 1.8 decades per unit | left of a kick of 1e-5 at n 1e-26 | at n 1e-28 | error left by the arithmetic |
|---|---|---|---|---|---|
| 7 | 6.9085 +- 0.0003 | 4e-23 to 6e-22, middle 1.5e-22 | 6e-7 down to 3e-9 | below 1e-10 | 3.5e-8 to 2e-9 |
| 6.5 | 7.6425 +- 0.0015 | 1.5e-22 to 5e-21, middle 8e-22 | 4e-8 or less | below 1e-10 | 1e-8 or less |
| 6 | 8.577 +- 0.006 | 6e-22 to 4e-20, middle 5e-21 | 3e-9 or less | below 1e-10 | 2e-9 or less |

Expected: at D 6 the kicks of both signs and the start off by 1e-3 come back to one Delta within 1e-7 (70%), at D 6.5 65%, at D 7 50%. The likeliest way to fail is not the
singular value but the solve: states of 48 points are off by about 1e-6 there, and the other weak directions may keep Newton from settling.
If two returns differ by more than 1e-7 at D 6, solution 4 in double-double ends there.
Starts at D 8.5, 8 and 7.5: solved to 1e-16 only, at the periods 5.447633, 5.843296 and 6.32130. They count for nothing.

## 2026-12-26 15:05 UTC, solution 3 at D 3.005, again in ln(D - 3)

D 3.0065 gave 14.5013660120 (forecast 14.50140 +- 0.00005, hit; the root's 14.5010 +- 0.0010, hit). With it the polynomials in the logarithm through 5 to 9 points give
D 3.005: 14.43242 +- 0.00010. D 3.004: 14.3768 +- 0.0006. D 3.003: 14.312 +- 0.003.

## 2026-12-26 15:39 UTC, solution 4 at D 7: how many points the period needs

Seen: on 48 points at D 7 (top quarter of the harmonics 3.6e-6 to 1.2e-5) the free solve converged at the stage 1e-15 and at 1e-19 wanted a step of 1.1e-2 along the weak directions, then blew up.
Reading: folding leaves about 1e-9 top^2 in the weak equations. That fits this step (sigma 3e-18) and solution 3 at D 7, 48 against 64 points (1.5e-8 in Delta, sigma 2.7e-17, top 5.7e-8).
For solution 4 at D 7 with sigma 1.5e-22 the period on M points is then off by 0.14 * 1e-9 top^2 / sigma.

| points | top quarter expected | Delta off by about |
|---|---|---|
| 64 | 1.4e-8 | 2e-4 |
| 96 | 2e-13 | below 1e-9 |

So on 64 points the free solve may converge, to a period up to 1e-3 from the one on 96 points. 96 points should give 6.9085 +- 0.0003. If 64 and 96 points agree to 1e-6, this reading is wrong.

## 2026-12-26 16:42 UTC, three tests of a solve with the weakest direction held (--hold, branch wip/i1326-lowd-hold), before the runs

What went wrong at D 7 to 8: with the cut at 1e-3 the one weak direction of a state still off had a singular value above it, and was solved as a strong one. With 7e-3 the strong
steps are quadratic again. My reading of 15:39 (folding) was made on runs spoiled by this, so it is open again.

--hold solves every other direction at a fixed place along the weakest one, takes that one's own row r there, and finds r's zero by the secant rule.
Then r at 1e-8 in Delta on both sides (the signs must differ), and once more from a state with random changes of 1e-7 (the noise: r's change over its slope).

1. Solution 3 at D 7, 64 points, from the two starts with Delta off by +1e-5 and -1e-5: both 5.5467405881 within 1e-9 (table 5.546740588227, kicks 5.546740588104).
   60%: the starts are off by 1.6e-4 in the state, and the other weak directions may refuse that. Control --mutate=held (the next direction's row): exit 1.
2. The noise in Delta, if r's rounding is 1e-30 to 1e-29: solution 3 at D 7 below 1e-14; solution 4 at D 7.5 1e-9 to 1e-8, at D 8 2e-9 to 2e-7, at D 8.5 5e-9 to 1e-6, at D 9 about 1e-5.
3. Solution 4 at D 8.5 from the walk's state at 5.4476268: the series' 5.447632835 within 1e-7, on 64 and on 96 points. 55%. The likeliest way to fail is noise above 1e-7.
Then D 8: 5.8432963 +- 2e-6. D 7.5: 6.32130 +- 3e-5 by the ratios of the values above; the series at 33 harmonics has 6.322857 so far, and one of the two is wrong. D 7: 6.9085 +- 0.0003.

## Solution 3 on 256 points, written 2026-12-26 19:02 UTC, before either solve has ended

D 3.0021, running since 18:42: Δ = 14.2351 ± 0.0004. The polynomials of degree 3 to 10 in ln(D - 3) through the points
above give 14.23487 to 14.23537. The same polynomials missed D 3.0026 by up to 3.6e-4 and D 3.0032 by up to 2.9e-4.

D 3.0026, the step from 192 to 256 points. From 128 to 192 points it was:

| D | step | constraint on 128 | on 192 |
|---|---|---|---|
| 3.12 | 6.4e-11 | 1.6e-6 | 3.8e-10 |
| 3.1 | 2.7e-10 | 2.9e-6 | 1.1e-9 |
| 3.08 | 4.1e-9 | 7.3e-6 | 2.5e-9 |
| 3.067 | 1.6e-8 | 1.1e-5 | 4.8e-9 |

At D 3.0026 the constraint on 192 points is 9.5e-7, so the same law gives a step below 1e-10. The second setting, with a
constraint of 2.5e-5, is 7.3e-10 off, and the error by the rows is 1.5e-9.

- If the points are converged, the step is below 3e-9 (85 %). The pass limit is 1e-7.
- The constraint on 256 points lies between 1e-10 and 3e-8 (75 %).
- A step above 1e-7 means that the points between D 3.05 and 3.005 need 256 points too before anything rests on them.

Outcome, 20:00 UTC: D 3.0021 gave 14.235033532995 (hit), D 3.0026 a step of -4.1e-10 with a constraint of 8.3e-10 (both hit). The cost forecast for one
solve, 37 to 42 minutes, missed: 58 minutes at a load of 32 to 35.

## Solution 3 at D 3.0017 on 256 points, written 2026-12-26 20:11 UTC, before the solve

- Δ = 14.1961 ± 0.0003. The polynomials of degree 2 to 10 in ln(D - 3) give 14.19586 to 14.19629.
- The constraint: 2e-8 to 2e-7 (80 %). On 256 points it was 8.3e-10 at D 3.0026 and 1.2e-8 at D 3.0021.
- Time: 40 to 60 minutes on 4 threads.
- 192 points cannot confirm it: their constraint is 9.5e-7 at D 3.0026, so it breaks the limit below.

## The second setting at D 3.0017, written 2026-12-26 20:40 UTC, while D 3.0017 is still being solved

The second settings so far weighed the constraint ten times less than the walk (tau_c 1e-8 for 1e-9). Theirs came out 26 times larger at D 3.0026 on 192
points (2.5e-5 for 9.5e-7) and 42 times larger at D 3.0021 on 256 (5.1e-7 for 1.2e-8). At D 3.0017 with 1e-8 it would be 2e-6 to 7e-6, over the limit.
So this one takes the walk's weight, 1e-9. It still has other nodes and other orders of the end series (kc 480 for 320, ks 280 for 240).

- Its constraint: 5e-8 to 6e-7 (70 %). Its Δ within 1e-10 of the walk's (85 %).
- 192 points from the state on 256: within 5e-9 (75 %), their constraint 2e-5 to 1e-4.

### Outcome at D 3.0017, first try

Refused after 1210 s, so the forecast that it solves in 40 to 60 minutes missed. The first weak step was 0.55, and the program stops a solve at 0.5 or
more. The two other extrapolated starts below D 3.003 had 0.43 (D 3.0021 on 256 points, solved) and 0.56 (on 192, refused). The walk's own half step
did not come, because its smallest step --min is 0.002 in D and the half step here is 0.0002.

## A half step, D 3.0019, then D 3.0017 again, written 2026-12-26 20:44 UTC, before the solves

At equal steps in ln(D - 3) the error of the start of order 9 falls to 0.19 of itself at a half step.

- D 3.0019: Δ = 14.21615 ± 0.00005 (80 %; the polynomials of degree 2 to 10 give 14.216107 to 14.216198). First weak step 0.05 to 0.2. Constraint 1e-8
  to 6e-8.
- D 3.0017: Δ as before. First weak step under 0.3 (75 %). Constraint 2e-8 to 2e-7.
- Time: 25 to 45 minutes each on 8 threads.
- If D 3.0019 is refused too, or D 3.0017 again, I stop there.

## The lowest D that 256 points can carry, written 2026-12-26 20:47 UTC, while D 3.0019 is being solved

The constraint on 256 points: 1.3e-10 at D 3.004, 5.2e-10 at 3.0032, 8.3e-10 at 3.0026, 1.2e-8 at 3.0021. It grows as a power of 1/(D - 3), 7.0 over the
whole range and 12.5 over the last step. From 1.2e-8 at D 3.0021:

| power | D 3.0019 | D 3.0017 | D 3.0014 | D 3.0011 | 1e-6 at D |
|---|---|---|---|---|---|
| 7.0 | 2.4e-8 | 5.3e-8 | 2.1e-7 | 1.1e-6 | 3.0011 |
| 12.5 | 4.2e-8 | 1.7e-7 | 1.9e-6 | 3.9e-5 | 3.0015 |

- Forecast: 256 points stay below 1e-6 down to a D between 3.0010 and 3.0015 (80 %). This is an extrapolation from four points.
- D 3.0019 and D 3.0017 tell the two powers apart.

### Outcome at D 3.0019

Δ = 14.216141226255 (hit), first weak step 0.088 (hit), constraint 2.0e-8 (hit; a power of 5.1 from D 3.0021), last step 9.0e-10, start off by 1.7e-5.
Time 22 minutes on 8 threads, less than the 25 to 45 I expected. Preliminary: it has no second setting and no solve on 192 points.

### Outcome at D 3.0017 on 256 points, and on 192

- 256 points: Δ = 14.196078556044 (hit), first weak step 0.034 (hit), start off by 4.5e-6, last step 7.7e-10. Constraint 1.9e-8, just below the 2e-8 to
  2e-7 I gave: a narrow miss. 25 minutes on 8 threads.
- 192 points from that state: 6.1e-8 off, where I expected less than 5e-9 (75 %): a miss, twelve times over. Their constraint 2.0e-5, at the lower edge
  of 2e-5 to 1e-4. The solve settled (last step 2.6e-11), so the 6.1e-8 is the number of points. 860 s on 4 threads.

## The lowest D that 256 points can carry, second try, written 2026-12-26 21:45 UTC, while the second setting at D 3.0017 is being solved

The first try (D 3.0010 to 3.0015) is withdrawn. It took the constraint as a power of D - 3. The constraint went 1.2e-8, 2.0e-8, 1.9e-8 at D 3.0021,
3.0019, 3.0017, so it is none. The same fit fails its control: on 192 points, from D 3.005 and up, it gives no usable answer, and they pass 1e-6 at
D 3.0026.

Instead: by what factor D - 3 shrinks while the constraint goes from 2e-8 to 1e-6.

| points | 2e-8 at D | 1e-6 at D | factor in D - 3 | 256 points with this factor, from D 3.0017 |
|---|---|---|---|---|
| 64 | 4.844 | 4.319 | 1.4 | 3.0012 |
| 96 | 3.874 | 3.439 | 2.0 | 3.0009 |
| 128 | 3.409 | 3.140 | 2.9 | 3.0006 |
| 192 | 3.0246 | 3.0026 | 9.5 | 3.0002 |

- By the constraint 256 points reach a D between 3.0001 and 3.0010 (80 %). The factor grows with the number of points, so I expect the lower part.
- By rule (5c) they stop sooner. The difference of 192 points was 9.4e-10 at D 3.0021 and 6.1e-8 at D 3.0017. One more step of 0.2 in ln(D - 3), to
  D 3.0014, takes it over 1e-7 (85 %).
