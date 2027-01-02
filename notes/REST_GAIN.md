# The gain of the loop: C of a rest over D

Question: is C of [REST_LENGTH.md](REST_LENGTH.md), the left side of the relation for a rest over its right side, one
number over D, with and without the factor that the core's wave takes at the later reversals
([REST_LENGTH_REVIEW.md](REST_LENGTH_REVIEW.md) section 4)? C is one complex number per state. Its size and its angle in
turns are given here. All results are computed.

Code: `solver/newmath/rest_gain.py` (`table`, `check`), the factor from `rest_length_review.py factor D F`,
`solver/newmath/plot_rest_gain.py` for the picture `rest_gain.svg`, the table `rest_gain.csv`. Raw rows and logs:
folder `I1326-levelfix-mm5` of the raw-data repository. The forecasts written before the tables: folder
`I1326-loopgain-dh170`.

Commands, from the repository's root, with the raw-data clones beside it (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw3 ../choptuik-large-d-raw3`;
the states are in the clones `choptuik-large-d-raw` and `choptuik-large-d-raw2`, whose folders `rest_gain.py list`
names):

```
python3 solver/newmath/rest_gain.py table ../choptuik-large-d-raw3/I1326-levelfix-mm5/rows   # rewrites rest_gain.csv, prints the tables
python3 solver/newmath/rest_gain.py check .. ../choptuik-large-d-raw3/I1326-levelfix-mm5/rows   # prints pass
python3 solver/newmath/plot_rest_gain.py --check
```

The rows of solutions 5 and 6 read flow-solver states (section 6), which needs the built `solver/newmath/flow_period`
binary (`cargo build --release` there, or `FLOW_PERIOD_BIN=<path>`); `check` rebuilds four of those rows.

Both readers of the center's clock took its level wrongly before (the `.rts` reader from a fit of ln r that missed its
nodes, the flow reader from an integral on the wrong side of the light cone); the numbers here are with both corrected.

## 1. What was read

- **A, steady tail.** The center's rate along the rest, from the state, gives the tail of a steady core. C is the mean
  over ln(r/T) = 0.6 and 1.0 of the leftover field's flux over the right side, as in `rest_length.py`, for any D. At D 4
  solution 4 it gives 0.959 at −0.239 of a turn, the stored 0.958 at −0.239 (bar 2% and 0.01 of a turn).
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
| size | 0.743 | 0.822 | 0.911 | 0.959 | 1.011 | 1.121 | 1.236 | 1.352 | 1.587 |
| turns | −0.237 | −0.240 | −0.240 | −0.239 | −0.236 | −0.227 | −0.212 | −0.189 | −0.129 |

No column stays within 5% of 1 over D 3.5 to 4.5. A crosses 1 near D 4.08. The solved-field reading S for solution 4
runs from 0.97 to 1.93 and its three depths disagree by 0.08 at D 3.9, by 0.46 at D 4.3 and by 4.3 at D 5, so it is not
usable from D 4.3.

The size is close to one exponential, ln|C| linear in D: the line through D 3.7 and 4.3 (slope 0.517) predicts the other
seven D of solution 4 within 2.0%. Solution 3 has slope 0.489 (line through 3.7 and 4.5, the others within 2.5%). The
sizes of solutions 3 and 4 are within 2.4% of each other at every D. Their angles are not as close: at D 5 they are
−0.069 and −0.129. Solutions 5 and 6 have sizes near these too (section 6).

## 3. What is left with the factor

The forecast was written before any C was multiplied: 0.59 ± 0.03 in size at +0.04 ± 0.03 of a turn, at D 3.5, 3.7, 3.9,
4.1, 4.3, 4.7, after a preview at D 4, 4.5 and 5. Solution 4, reading A, window 0.1 to 0.5:

| D | 3.5 | 3.7 | 3.9 | 4 | 4.1 | 4.3 | 4.5 | 4.7 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| size | 0.544 | 0.566 | 0.583 | 0.591 | 0.597 | 0.605 | 0.603 | 0.590 | 0.575 |
| turns | +0.010 | +0.019 | +0.027 | +0.033 | +0.038 | +0.053 | +0.073 | +0.099 | +0.163 |

- **Size:** inside the bar at 5 of the 6 D (D 3.5 misses). Over D 3.5 to 5 it stays within 0.061, while |C| rises by
  0.84. The value is 0.59, not 1.
- **Angle:** inside the bar at 4 of 6. It grows with D, by 0.153 of a turn in all from D 3.5 to 5. So the angle is not
  held; what is left is not one complex number.
- **D 5 is the weak point.** The two z disagree by 0.68 there.
- **Solution 3:** 0.56 at D 3.5 rising to 0.60 at D 4.1 and staying, with the angle +0.01 to +0.23. Constant within 0.03
  from D 3.7 on.
- **The level is a choice of the window.** At D 4 it is 0.65, 0.59, 0.57, 0.53 and 0.56 for the five windows. The
  constancy over D does not hold equally: the range over D 3.5 to 5 is 0.095, 0.061, 0.058, 0.056 and 0.049 for the
  windows 0.05 to 0.3, 0.1 to 0.5, 0.2 to 0.5, 0.3 to 0.6 and 0.1 to 0.7 (bar 0.06 before the table: three of five).
- **Factor inside the integral:** 0.76 to 0.83 at angles −0.011 to +0.077, range 0.069.
- **Reading S** with the factor: 0.63 to 0.86 over D 3.5 to 5 for solution 4, range 0.235; the size bar is met at no D,
  the angle bar at all six.

## 4. Rivals and controls

Size hits of the six forecast D, and the range of the size over D 3.5 to 5, reading A, solution 4:

| column | size hit | angle hit | range of size |
|---|---|---|---|
| with the factor, window 0.1 to 0.5 | 5 of 6 | 4 of 6 | 0.061 |
| no factor | 0 of 6 | 0 of 6 | 0.844 |
| factor of D 4 at every D | 1 of 6 | 5 of 6 | 0.508 |
| mass 2 (C and factor) | 0 of 6 | 0 of 6 | 0.278 |
| factor at the F of the other solution | 4 of 5 | 4 of 5 | 0.058 |

The first three rivals do worse in size, as required; the factor of D 4 meets the angle bar at one D more. The other
solution's F does **not** do worse: the mean F of solutions 3 and 4 at one D differ by a few percent, so the comparison
cannot tell them apart. `check` (exit 1 on a miss, each `--mutate=` exits 1):

| control | result |
|---|---|
| D 4 solution 4 against the stored value | pass |
| the factor against the four values of the review | pass (1e-3) |
| planted: a leftover scaled by 0.5 e^(iπ/5) gives that scale times C | off by 1.6e-16; `--mutate=plant` exit 1 |
| `--mutate=line`, `--mutate=place` (the review's controls) | exit 1 |
| mass 2 moves the phase by more than 0.05 of a turn | fires |
| period × 1.05 moves the size by more than 5% | fires (+34% to +148%) |
| C times i (a quarter of a turn) leaves no D inside the angle bar | fires (4 of 6 become 0 of 6) |

## 5. Answer

- The gain is not 1 with the factor, at any D here: 0.54 to 0.60 for solution 4. "One number" holds for its size within
  0.03 of 0.59 over D 3.7 to 4.7, at one window, and not for its angle, and not at the other windows' levels.
- Without the factor, |C| is close to an exponential in D with slope 0.52 (solution 4) and 0.49 (solution 3).
- Not done: what makes the factor of 0.59 (about 1/1.7) and why the angle grows with D. The steady rate inside the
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
- **Conversion test.** The four states of solutions 3 and 4 that have both are read both ways: the size of C differs by
  at most 0.2% and the angle by at most 0.0005 of a turn. `check` bars it at 3% and 0.01 of a turn. `--mutate=flowshift`
  (the constant that fixes L, read from 20 samples of the field on the cone, moved by 0.1) makes the test fail: −12% to
  −19%, exit 1. The conversion is not tested on solutions 5 and 6 themselves.
- **Result,** reading A, window 0.1 to 0.5, size at turns (`table.txt` in the raw folder, `rest_gain.csv`):

| D | solution 3 | solution 4 | solution 5 | solution 6 |
|---|---|---|---|---|
| 3.5 | 0.557 at +0.011 | 0.544 at +0.010 | 0.531 at +0.010 | |
| 3.7 | 0.576 at +0.027 | 0.566 at +0.019 | 0.560 at +0.020 | |
| 3.85 | | | | 0.575 at +0.027 |
| 3.9 | 0.590 at +0.043 | 0.583 at +0.027 | 0.583 at +0.027 | 0.582 at +0.029 |
| 4 | 0.595 at +0.052 | 0.591 at +0.033 | 0.592 at +0.030 | 0.593 at +0.031 |
| 4.1 | 0.599 at +0.062 | 0.597 at +0.038 | 0.600 at +0.033 | 0.604 at +0.034 |
| 4.3 | | 0.605 at +0.053 | 0.610 at +0.041 | 0.620 at +0.039 |
| 4.5 | 0.605 at +0.110 | 0.603 at +0.073 | 0.613 at +0.054 | 0.629 at +0.047 |
| 4.7 | 0.602 at +0.145 | 0.590 at +0.099 | 0.609 at +0.074 | 0.631 at +0.061 |

- **The factor inside the integral ("inside") is the second main reading,** since it does not assume one F for the rest.
  Size at turns, reading A (`table.txt`):

| D | solution 3 | solution 4 | solution 5 | solution 6 |
|---|---|---|---|---|
| 3.5 | 0.753 at −0.008 | 0.761 at −0.011 | 0.784 at −0.010 | |
| 3.7 | 0.771 at +0.003 | 0.787 at −0.007 | 0.809 at −0.008 | |
| 3.85 | | | | 0.842 at −0.006 |
| 3.9 | 0.780 at +0.015 | 0.804 at −0.002 | 0.826 at −0.005 | 0.847 at −0.006 |
| 4 | 0.784 at +0.021 | 0.812 at +0.002 | 0.829 at −0.003 | 0.853 at −0.004 |
| 4.1 | 0.789 at +0.026 | 0.819 at +0.006 | 0.833 at −0.001 | 0.857 at −0.003 |
| 4.3 | | 0.827 at +0.015 | 0.841 at +0.004 | 0.861 at +0.001 |
| 4.5 | 0.814 at +0.054 | 0.829 at +0.028 | 0.849 at +0.012 | 0.866 at +0.006 |
| 4.7 | 0.825 at +0.074 | 0.824 at +0.043 | 0.856 at +0.025 | 0.878 at +0.015 |

- **Inside: not 1 either.** At D 4 the four solutions give 0.784, 0.812, 0.829 and 0.853 with the angle within 0.021 of
  a turn, and no value reaches 0.88. The size ranges over D 3.5 to 4.7 (its own D) are 0.072, 0.068, 0.072 and 0.035
  for solutions 3 to 6, the largest angles 0.074, 0.043, 0.025 and 0.015.
- **At one D the four solutions are close.** With the mean factor they lie within 0.03 of each other at D 3.5 to 4.5,
  and solutions 3 and 6 are 0.03 apart at D 4.7, where solution 4 is 0.04 below solution 6. So the size does not move
  away from 0.59 with the number of the solution up to D 4.5. It does rise with D: by +0.035, +0.041, +0.065 and +0.068
  per unit D for solutions 3 to 6 (least squares, D 3.5 to 4.7, each over its own D). Whether 0.59 is a limit is not
  settled by this.
- **The forecast.** Size hits of 0.59 ± 0.03: solution 5 five of seven D, solution 6 two of five. The range over D 3.5
  to 4.7 is 0.061 for solution 4, 0.083 for solution 5 and 0.056 for solution 6 (from D 3.85 only), so the forecast of a
  smaller range fails for solution 5.
- **Not the reading choice** at D 4.1: the two z of solutions 5 and 6 agree within 2.0% and 1.5% (spread column). At D
  4.7 they disagree by 33% to 36% for solutions 4 to 6, so the D 4.5 and 4.7 values carry that.
- **Not the factor.** The mean F over the window is within 4% of each other across solutions 3 to 6 at one D (D 4.1:
  2.019, 2.044, 2.074, 2.102). Without the factor the four solutions are close too: |C| at D 4.7 is 1.369, 1.352, 1.389
  and 1.430 for solutions 3 to 6 (D 4 factor: 0.836 and 0.861 for 5 and 6).
- **Angle.** Closer to 0 than solution 4 at 5 of the 7 D of solution 5 and 4 of the 5 D of solution 6; the forecast of
  each D fails. The angle of every solution grows with D; its drift over D 4.1 to 4.7 is +0.083, +0.061, +0.041 and
  +0.027 of a turn for solutions 3 to 6.
- **Rivals.** The factor of D 4 at every D puts solution 5 at 0.438 to 0.836 and solution 6 at 0.526 to 0.861. The
  factor inside the integral puts them at 0.784 to 0.856 and 0.842 to 0.878.
- **Status.** Computed for solutions 5 and 6 from one flow state per D. Not done: why the size rises with D, and a
  second reading of solutions 5 and 6 at the same D (the solved field).

## 7. ln(size) against the half period

At one D, solutions 3 to 6 have different half periods h. The question: is ln(size) linear in h with one slope per D?
Forecast (raw folder, `forecast_s56_hslope.md`, written before any slope): the slopes of the pairs of solutions 4 and 5
and of 5 and 6 agree within 20% at one D, and the slope is near 0 at D 3.5. `rest_gain.py table` prints the slopes and
writes `rest_gain_hslope.csv` (pairs 3-4, 4-5, 5-6; columns inside, none, factor). Slope of ln(size) per unit of h,
inside column:

| D | 3-4 | 4-5 | 5-6 | 4-5 against 5-6 |
|---|---|---|---|---|
| 3.5 | +0.0043 | +0.0131 | | |
| 3.7 | +0.0100 | +0.0133 | | |
| 3.9 | +0.0163 | +0.0135 | +0.0133 | −1% |
| 4 | +0.0190 | +0.0114 | +0.0154 | +30% |
| 4.1 | +0.0206 | +0.0098 | +0.0158 | +47% |
| 4.3 | | +0.0097 | +0.0143 | +39% |
| 4.5 | +0.0111 | +0.0159 | +0.0127 | −22% |
| 4.7 | −0.0016 | +0.0266 | +0.0170 | −44% |

- **The forecast misses.** The two pairs agree within 20% at D 3.9 only (1%); of the five D of the forecast (4, 4.1,
  4.3, 4.5, 4.7) none is within 20%: +30%, +47%, +39%, −22%, −44%. At D 3.5 the slope of the pair 4-5 is +0.0131, no
  nearer 0 than at D 4 (+0.0114).
- **The slopes are small.** They run from −0.002 to +0.027 per unit of h, so ln(size) depends little on h at one D. A
  common exponent per D would need the slopes of all three pairs to agree, and they do not from D 4 on. Without the
  factor and with the mean factor they do not either (`rest_gain_hslope.csv`).
- The h of each state is in the csv (`h0`, `h1`); the size and the slope are reading A, a spread over reading choices of
  the two z is in `rest_gain.csv`, and the slopes carry the difference between the two readers of section 6 for the flow
  states.
