# The gain of the loop: C of a rest over D

Question: is C of [REST_LENGTH.md](REST_LENGTH.md), the left side of the relation for a rest over its right side, one
number over D, with and without the factor that the core's wave takes at the later reversals
([REST_LENGTH_REVIEW.md](REST_LENGTH_REVIEW.md) section 4)? C is one complex number per state. Its size and its angle in
turns are given here. Status: *numerical evidence*.

Code: `solver/newmath/rest_gain.py` (`table`, `check`), the factor from `rest_length_review.py factor D F`,
`solver/newmath/plot_rest_gain.py` for the picture `rest_gain.svg`, the table `rest_gain.csv`. Raw rows, logs and the
forecast written before the table: folder `I1326-loopgain-dh170` of the raw-data repository.

Commands, from the repository's root, with the raw-data clones beside it (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw3 ../choptuik-large-d-raw3`;
the states are in the clones `choptuik-large-d-raw` and `choptuik-large-d-raw2`, whose folders `rest_gain.py list`
names):

```
python3 solver/newmath/rest_gain.py table ../choptuik-large-d-raw3/I1326-loopgain-dh170/rows   # rewrites rest_gain.csv, prints the tables
python3 solver/newmath/rest_gain.py check .. ../choptuik-large-d-raw3/I1326-loopgain-dh170/rows   # prints pass
python3 solver/newmath/plot_rest_gain.py --check
```

The rows of solutions 5 and 6 read flow-solver states (section 6), which needs the built `solver/newmath/flow_period`
binary (`cargo build --release` there, or `FLOW_PERIOD_BIN=<path>`); `check` rebuilds four of those rows.

## 1. What was read

- **A, steady tail.** The center's rate along the rest, from the state, gives the tail of a steady core. C is the mean
  over ln(r/T) = 0.6 and 1.0 of the leftover field's flux over the right side, as in `rest_length.py`, for any D. At D 4
  solution 4 it gives 0.962 at −0.238 of a turn, the stored 0.958 at −0.239 (bar 2% and 0.01 of a turn).
- **S, solved field.** The mean over curves of depth 0.3, 0.4, 0.5 of the solved leftover field.
- **The factor**, as printed by `rest_length_review.py factor D F`, at the mean F over 0.1 to 0.5 of the rest (first
  reading), and inside the integral at the F of each moment ("inside"). Four other windows: 0.05 to 0.3, 0.2 to 0.5, 0.3
  to 0.6, 0.1 to 0.7. It is checked against the four D 4 values of that note within 10⁻³.
- **Which states.** Solutions 3 and 4 at D 3.5 to 5, one state per D preferred, the others are in the csv. Solutions 1
  and 2 have a state at D 4 and 5 only and a spread of the two z of 0.3 to 8, so they are not used.
- **What each ± is.** The `spread` column is max/min − 1 of the two z (A) or the three depths (S) that C is the mean of.
  It is a spread over reading choices, not an error bar and not an enclosure. The window ranges below are spreads over a
  choice too.

## 2. C without the factor

C is not one number over D. Its size for solution 4, reading A:

| D | 3.5 | 3.7 | 3.9 | 4 | 4.1 | 4.3 | 4.5 | 4.7 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| size | 0.778 | 0.855 | 0.932 | 0.962 | 1.016 | 1.108 | 1.202 | 1.295 | 1.484 |
| turns | −0.213 | −0.223 | −0.232 | −0.238 | −0.235 | −0.230 | −0.219 | −0.199 | −0.143 |

No column stays within 5% of 1 over D 3.5 to 4.5. A crosses 1 near D 4.07. The solved-field reading S for solution 4
runs from 1.09 to 2.57 and its three depths disagree by 0.07 at D 3.9, by 0.6 at D 4.3 and by 23 at D 5, so it is not
usable from D 4.3.

It is close to one exponential, ln|C| linear in D: the line through D 3.7 and 4.3 (slope 0.433) predicts the other seven
D of solution 4 within 1.7%. Solution 3 has slope 0.53 (line through 3.7 and 4.5, the others within 2.7%). So it is not
one function of D for both solutions: solution 3 over solution 4 is 0.88 at D 3.5, 0.96 at D 4, 1.00 at D 4.5 and 1.05
at D 5.

## 3. What is left with the factor

The forecast was written before any C was multiplied: 0.59 ± 0.03 in size at +0.04 ± 0.03 of a turn, at D 3.5, 3.7, 3.9,
4.1, 4.3, 4.7, after a preview at D 4, 4.5 and 5. Solution 4, reading A, window 0.1 to 0.5:

| D | 3.5 | 3.7 | 3.9 | 4 | 4.1 | 4.3 | 4.5 | 4.7 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| size | 0.569 | 0.588 | 0.597 | 0.592 | 0.600 | 0.598 | 0.586 | 0.565 | 0.537 |
| turns | +0.034 | +0.035 | +0.035 | +0.033 | +0.040 | +0.050 | +0.066 | +0.089 | +0.148 |

- **Size:** inside the bar at 6 of the 6 D. Over D 3.5 to 5 it stays within 0.063, while C rises by 0.71. The value is
  0.59, not 1.
- **Angle:** inside the bar at 5 of 6 (D 4.7 misses). It stays within 0.017 of a turn over D 3.5 to 4.3, then grows, by
  0.115 in all up to D 5. So the angle is not held; what is left is not one complex number.
- **D 5 is the weak point.** The two z disagree by 0.67 there, and the preview gave 0.584 where this gives 0.537.
- **Solution 3:** 0.50 at D 3.5 rising to 0.58 at D 4.5 and staying, with the angle −0.04 to +0.22. Constant within 0.03
  from D 3.9 on only.
- **The level is a choice of the window.** At D 4 it is 0.65, 0.59, 0.57, 0.53 and 0.56 for the five windows. The
  constancy over D does not hold equally: the range over D 3.5 to 5 is 0.052, 0.063, 0.080, 0.085 and 0.070 for the
  windows 0.05 to 0.3, 0.1 to 0.5, 0.2 to 0.5, 0.3 to 0.6 and 0.1 to 0.7 (bar 0.06 before the table: one of five).
- **Factor inside the integral:** 0.78 to 0.83 at angles +0.002 to +0.065, range 0.049. Constant in size, at another
  level.
- **Reading S** with the factor: 0.74 to 0.98 over D 3.5 to 5 for solution 4, range 0.24; no bar is met.

## 4. Rivals and controls

Size hits of the six forecast D, and the range of the size over D 3.5 to 5, reading A, solution 4:

| column | size hit | angle hit | range of size |
|---|---|---|---|
| with the factor, window 0.1 to 0.5 | 6 of 6 | 5 of 6 | 0.063 |
| no factor | 0 of 6 | 0 of 6 | 0.706 |
| factor of D 4 at every D | 2 of 6 | 6 of 6 | 0.425 |
| mass 2 (C and factor) | 3 of 6 | 0 of 6 | 0.312 |
| factor at the F of the other solution | 5 of 5 | 4 of 5 | 0.047 |

The first three rivals do worse, as required. The other solution's F does **not** do worse: the mean F of solutions 3
and 4 at one D differ by a few percent, so the comparison cannot tell them apart. `check` (exit 1 on a miss, each
`--mutate=` exits 1):

| control | result |
|---|---|
| D 4 solution 4 against the stored value | pass |
| the factor against the four values of the review | pass (1e-3) |
| planted: a leftover scaled by 0.5 e^(iπ/5) gives that scale times C | off by 5e-16; `--mutate=plant` exit 1 |
| `--mutate=line`, `--mutate=place` (the review's controls) | exit 1 |
| mass 2 moves the phase by more than 0.05 of a turn | fires |
| period × 1.05 moves the size by more than 5% | fires (+36% to +148%) |
| C times i (a quarter of a turn) leaves no D inside the angle bar | fires (5 of 6 become 0 of 6) |

## 5. Answer

- The gain is not 1 with the factor, at any D here: 0.54 to 0.60 for solution 4. "One number" holds for its size within
  0.03 over D 3.5 to 4.7, at one window, and not for its angle, and not at the other windows' levels.
- Without the factor, |C| is an exponential in D with slope 0.43 (solution 4) and 0.53 (solution 3).
- Not done: what makes the factor of 0.59 (about 1/1.7) and why the angle turns after D 4.3. The steady rate inside the
  factor is an assumption of the review, and the mean F of the windows runs from 2.6 (early) to 1.7 (late) at D 4 and
  from 2.0 to 1.5 at D 5.

## 6. Solutions 5 and 6

Forecast, written before any of these rows (raw folder, `forecast_s56.md`): with the factor, size 0.59 ± 0.03, a smaller
range over D than solution 4, the angle closer to 0 than solution 4's at each D. If the size moved away from 0.59 with
the number of the solution, 0.59 is no limit.

- **States.** Solution 5 at D 3.5 to 4.7 and solution 6 at D 3.85 to 4.7 are flow-solver states (`.txt`), not `.rts`
  states, so only reading A is possible: the solved-field reading S needs an `.rts`. `rest_gain.FlowRest` gives the same
  center path (f, L, F) as the `.rts` reader of `rest_length.py`: the clock and the field on the cone from the pieces of
  the file, the time left by the flow solver's integral, the field on the cone by integrating H along each outgoing ray.
- **Conversion test.** The four states of solutions 3 and 4 that have both are read both ways: the size of C is +2.8%
  and +2.6% off at D 4 (solution 3, two states), +0.2% at D 4.5 and +1.1% at D 4.7 (solution 4), the angle 0.0005 to
  0.0093 of a turn off. A scratch comparison, not kept, put the whole difference in the constant that fixes L, read from
  20 samples of the field on the cone: a systematic of the conversion, not an error bar or an enclosure. `check` bars it
  at 3% and 0.01 of a turn; the review's stop rule was 2%, and the first pair exceeds it. `--mutate=flowshift` (that
  constant moved by 0.1) makes the test fail: −9% to −18%, exit 1. The conversion is not tested on solutions 5 and 6
  themselves.
- **Result,** reading A, window 0.1 to 0.5, size at turns (`table_s56.txt`, `rest_gain.csv`):

| D | solution 3 | solution 4 | solution 5 | solution 6 |
|---|---|---|---|---|
| 3.5 | 0.502 at −0.039 | 0.569 at +0.034 | 0.537 at +0.017 | |
| 3.7 | 0.537 at −0.002 | 0.588 at +0.035 | 0.572 at +0.029 | |
| 3.85 | | | | 0.602 at +0.045 |
| 3.9 | 0.561 at +0.025 | 0.597 at +0.035 | 0.603 at +0.039 | 0.612 at +0.048 |
| 4 | 0.566 at +0.035 | 0.592 at +0.033 | 0.618 at +0.044 | 0.631 at +0.053 |
| 4.1 | 0.576 at +0.049 | 0.600 at +0.040 | 0.631 at +0.049 | 0.651 at +0.058 |
| 4.3 | | 0.598 at +0.050 | 0.655 at +0.061 | 0.688 at +0.068 |
| 4.5 | 0.584 at +0.101 | 0.586 at +0.066 | 0.674 at +0.077 | 0.723 at +0.081 |
| 4.7 | 0.580 at +0.137 | 0.565 at +0.089 | 0.689 at +0.102 | 0.758 at +0.101 |

- **The factor inside the integral ("inside") is the second main reading,** since it does not assume one F for the rest.
  Size at turns, reading A (`table_s56.txt`):

| D | solution 3 | solution 4 | solution 5 | solution 6 |
|---|---|---|---|---|
| 3.5 | 0.663 at −0.057 | 0.806 at +0.013 | 0.797 at −0.004 | |
| 3.7 | 0.710 at −0.024 | 0.824 at +0.009 | 0.831 at +0.002 | |
| 3.85 | | | | 0.889 at +0.011 |
| 3.9 | 0.737 at −0.002 | 0.826 at +0.006 | 0.860 at +0.007 | 0.899 at +0.013 |
| 4 | 0.741 at +0.005 | 0.815 at +0.002 | 0.871 at +0.011 | 0.916 at +0.016 |
| 4.1 | 0.756 at +0.015 | 0.823 at +0.007 | 0.883 at +0.014 | 0.933 at +0.020 |
| 4.3 | | 0.817 at +0.012 | 0.910 at +0.022 | 0.967 at +0.028 |
| 4.5 | 0.786 at +0.046 | 0.804 at +0.021 | 0.942 at +0.034 | 1.009 at +0.038 |
| 4.7 | 0.797 at +0.067 | 0.787 at +0.034 | 0.978 at +0.050 | 1.070 at +0.051 |

- **Inside: no limit 1 either.** At D 4 the four solutions give 0.741, 0.815, 0.871 and 0.916 with the angle within
  0.016 of a turn, but solution 6 reaches 1.009 at D 4.5 and 1.070 at D 4.7. The size ranges over D 3.5 to 4.7 (its own
  D) are 0.133, 0.039, 0.181 and 0.181 for solutions 3 to 6, the largest angles 0.067, 0.034, 0.050 and 0.051 of a turn.
  What is missing after the factor depends on D and on the solution, in both readings: the angle is small inside at
  every D here, the size is not constant in D for any solution but 4, and it is not the same for the four solutions at
  one D.
- **The size moves away from 0.59 with the number of the solution: 0.59 is no limit.** Size hits of 0.59 ± 0.03:
  solution 5 two of seven D, solution 6 one of five. The range over D 3.5 to 4.7 is 0.035 for solution 4 (the forecast
  file's 0.031 is that range over the D it then had), 0.151 for solution 5 and 0.156 for solution 6, with a slope of the
  size against D of −0.003, +0.126 and +0.183 per unit D (solution 3: +0.060). The forecast of a smaller spread fails.
- **Not the reading choice.** At D 4.1 the two z of solutions 5 and 6 agree within 2.1% and 1.5% (spread column), and
  the sizes there are 0.631 and 0.651 against 0.600 for solution 4. At D 4.7 the two z disagree by 33% to 39% for
  solutions 4 to 6, so the D 4.5 and 4.7 values carry that.
- **Not the factor.** The mean F over the window is within 4% of each other across solutions 3 to 6 at one D (D 4.1:
  2.019, 2.044, 2.074, 2.102). The drift is in C itself: without the factor, C at D 4.7 is 1.320, 1.295, 1.571 and 1.717
  for solutions 3 to 6 (D 4 factor: 0.946 and 1.034 for 5 and 6).
- **Angle.** Closer to 0 than solution 4 at 2 of the 7 D of solution 5 (D 3.5 and 3.7) and 0 of the 5 D of solution 6.
  The angle of every solution grows with D; its drift over D 4.1 to 4.7 is +0.088, +0.049, +0.053 and +0.043 of a turn
  for solutions 3 to 6. Solution 4 is flat at +0.034 to +0.035 up to D 3.9, solutions 5 and 6 are not flat anywhere:
  +0.017 to +0.039 over D 3.5 to 3.9 for solution 5. At D 4.7 the angles of solutions 4, 5 and 6 are +0.089, +0.102 and
  +0.101.
- **Rivals.** The factor of D 4 at every D puts solution 5 at 0.444 to 0.946 and solution 6 at 0.551 to 1.034. The
  factor inside the integral puts them at 0.797 to 0.978 and 0.889 to 1.070, also rising.
- **Status.** *Numerical evidence* for solutions 5 and 6 from one flow state per D. Not done: why C, and not the factor,
  grows with the solution number, and a second reading of solutions 5 and 6 at the same D (the solved field).

## 7. ln(size) against the half period

At one D, solutions 3 to 6 have different half periods h. The question: is ln(size) linear in h with one slope per D?
Forecast (raw folder, `forecast_s56_hslope.md`, written before any slope): the slopes of the pairs of solutions 4 and 5
and of 5 and 6 agree within 20% at one D, and the slope is near 0 at D 3.5. `rest_gain.py table` prints the slopes and
writes `rest_gain_hslope.csv` (pairs 3-4, 4-5, 5-6; columns inside, none, factor). Slope of ln(size) per unit of h,
inside column:

| D | 3-4 | 4-5 | 5-6 | 4-5 against 5-6 |
|---|---|---|---|---|
| 3.5 | +0.0872 | −0.0054 | | |
| 3.7 | +0.0724 | +0.0038 | | |
| 3.9 | +0.0598 | +0.0209 | +0.0233 | +11% |
| 4 | +0.0517 | +0.0362 | +0.0275 | −27% |
| 4.1 | +0.0481 | +0.0395 | +0.0307 | −25% |
| 4.3 | | +0.0653 | +0.0364 | −57% |
| 4.5 | +0.0149 | +0.1019 | +0.0440 | −79% |
| 4.7 | −0.0082 | +0.1487 | +0.0622 | −82% |

- **The forecast misses.** The two pairs agree within 20% at D 3.9 only (11%); of the five D of the forecast (4, 4.1,
  4.3, 4.5, 4.7) none is within 20%: −27%, −25%, −57%, −79%, −82%. The slope is near 0 at D 3.5 as forecast: −0.0054 for
  the pair 4-5.
- **So ln(size) is not linear in h at one D.** The slope of the pair 3-4 falls with D, from +0.087 at D 3.5 to −0.008 at
  D 4.7, while the slope of 4-5 rises, from −0.005 to +0.149, and that of 5-6 rises more slowly, to +0.062. Without the
  factor and with the mean factor the same pattern holds (`rest_gain_hslope.csv`: the pair 4-5 against 5-6 differs by
  −52% to −74% at D 4 to 4.7 in both). A common exponent per D would need the slopes of all three pairs to agree.
- The h of each state is in the csv (`h0`, `h1`); the size and the slope are reading A, a spread over reading choices of
  the two z is in `rest_gain.csv`, and the slopes carry the conversion's systematic of section 6 for the flow states.
