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
