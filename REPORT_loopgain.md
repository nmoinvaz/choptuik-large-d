# Loopgain: C of a rest over D, with and without the core's factor (#1326, dh170, 2027-01-02)

## Verdict

C is not one number over D, with the factor or without it, and what is left after the factor is not one number over the
solutions. For solution 4 it is about 0.59 in size, constant within 0.03 over D 3.5 to 4.7 at one window, but solutions
5 and 6 do not settle on it: their size rises with the number of the solution. 0.59 is no limit, and 1 is not one
(section "Solutions 5 and 6").

Solution 4, steady-tail reading, factor at the mean F over 0.1 to 0.5 of the rest (`notes/REST_GAIN.md`,
`rest_gain.csv`):

| D | 3.5 | 3.7 | 3.9 | 4 | 4.1 | 4.3 | 4.5 | 4.7 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| \|C\| | 0.778 | 0.855 | 0.932 | 0.962 | 1.016 | 1.108 | 1.202 | 1.295 | 1.484 |
| \|C\| times factor | 0.569 | 0.588 | 0.597 | 0.592 | 0.600 | 0.598 | 0.586 | 0.565 | 0.537 |
| angle with factor, turns | +0.034 | +0.035 | +0.035 | +0.033 | +0.040 | +0.050 | +0.066 | +0.089 | +0.148 |

Forecast written before C was multiplied (raw folder `forecast.md`, addendum 2): 0.59 ± 0.03 at +0.04 ± 0.03 of a turn
at D 3.5, 3.7, 3.9, 4.1, 4.3, 4.7. Size hit at 6 of 6, angle at 5 of 6 (D 4.7 misses). The preview's D 5 value was
0.584; this gives 0.537.

- **Size:** range 0.063 over D 3.5 to 5 (bar 0.06), 0.031 without D 5, while C rises by 0.71. The missing gain is about
  1/0.59 = 1.7.
- **Angle:** not held. Within 0.017 of a turn from D 3.5 to 4.3, then +0.148 at D 5.
- **Without the factor:** ln\|C\| is nearly linear in D, slope 0.433 for solution 4 (the other seven D within 1.7% of
  the line through D 3.7 and 4.3) and 0.53 for solution 3. Solution 3 over solution 4 is 0.88 at D 3.5 and 1.05 at D 5.
- **Solution 3 with the factor:** 0.50 at D 3.5, 0.58 from D 4.5. Constant within 0.03 from D 3.9 on only.

## Solutions 5 and 6 (follow-up)

Forecast (raw folder, `forecast_s56.md`, commit 61a3475, before any row): size 0.59 ± 0.03, a smaller range over D than
solution 4, the angle closer to 0 than solution 4's at each D. **All three miss.** Reading A only (flow-solver states
have no `.rts`, so no solved-field reading). Size at angle, with the factor at the mean F of 0.1 to 0.5, and with the
factor inside the integral:

| D | 3, mean | 4, mean | 5, mean | 6, mean | 3, inside | 4, inside | 5, inside | 6, inside |
|---|---|---|---|---|---|---|---|---|
| 3.5 | 0.502 | 0.569 | 0.537 | | 0.663 | 0.806 | 0.797 | |
| 3.9 | 0.561 | 0.597 | 0.603 | 0.612 | 0.737 | 0.826 | 0.860 | 0.899 |
| 4 | 0.566 | 0.592 | 0.618 | 0.631 | 0.741 | 0.815 | 0.871 | 0.916 |
| 4.1 | 0.576 | 0.600 | 0.631 | 0.651 | 0.756 | 0.823 | 0.883 | 0.933 |
| 4.3 | | 0.598 | 0.655 | 0.688 | | 0.817 | 0.910 | 0.967 |
| 4.5 | 0.584 | 0.586 | 0.674 | 0.723 | 0.786 | 0.804 | 0.942 | 1.009 |
| 4.7 | 0.580 | 0.565 | 0.689 | 0.758 | 0.797 | 0.787 | 0.978 | 1.070 |

Angle of the mean column, turns (the drift of the angle against D, solutions 3 to 6):

| D | 3.5 | 3.7 | 3.9 | 4 | 4.1 | 4.3 | 4.5 | 4.7 |
|---|---|---|---|---|---|---|---|---|
| 3 | −0.039 | −0.002 | +0.025 | +0.035 | +0.049 | | +0.101 | +0.137 |
| 4 | +0.034 | +0.035 | +0.035 | +0.033 | +0.040 | +0.050 | +0.066 | +0.089 |
| 5 | +0.017 | +0.029 | +0.039 | +0.044 | +0.049 | +0.061 | +0.077 | +0.102 |
| 6 | | | +0.048 | +0.053 | +0.058 | +0.068 | +0.081 | +0.101 |

- **Size:** hits of 0.59 ± 0.03: solution 5 two of seven D, solution 6 one of five. Range over D 3.5 to 4.7: 0.035
  (solution 4), 0.151 (5), 0.156 (6); slope of the size against D −0.003, +0.126, +0.183 per unit D. The drift is in C,
  not in the factor (the mean F of the four solutions at one D is within 4%), and not in the reading choice at D 4.1,
  where the two z of solutions 5 and 6 agree within 2.1% and 1.5%.
- **Angle:** closer to 0 than solution 4 at 2 of 7 D (solution 5: D 3.5, 3.7) and 0 of 5 (solution 6). It rises with D
  for every solution; the drift over D 4.1 to 4.7 is +0.088, +0.049, +0.053 and +0.043 of a turn for solutions 3 to 6.
- **Inside the integral** the angle stays within 0.016 of a turn at D 4 (0.741, 0.815, 0.871, 0.916 for solutions 3 to
  6), but solution 6 is 1.009 at D 4.5 and 1.070 at D 4.7: no limit 1 either. What is missing depends on D and on the
  solution.
- **ln(size) against h** (forecast `forecast_s56_hslope.md`, before any slope): the slopes of the pairs 4-5 and 5-6 at
  one D should agree within 20%. They do at D 3.9 only; at D 4 to 4.7 they differ by −27%, −25%, −57%, −79% and −82%
  (inside column). The slope at D 3.5 is near 0 (−0.005) as forecast. ln(size) is not linear in h with one slope per D;
  the pair 3-4 falls from +0.087 to −0.008 over D 3.5 to 4.7 while 4-5 rises from −0.005 to +0.149
  (`rest_gain_hslope.csv`).
- **The conversion of flow states.** `FlowRest` rebuilds the center's path from a flow state. Against the `.rts` rows of
  the same states it is +2.8% and +2.6% in size at D 4 (solution 3), +0.2% at D 4.5 and +1.1% at D 4.7 (solution 4),
  under 0.01 of a turn. The review's stop rule was 2%; the first pair exceeds it, so the bar in `check` is 3%. It is a
  systematic of the conversion, not an error bar, and is too small to move the drift (0.54 to 0.76). Not tested on
  solutions 5 and 6 themselves.

## Rivals and windows

| column | size hit (6 D) | angle hit | range of size over D 3.5 to 5 |
|---|---|---|---|
| factor, window 0.1 to 0.5 | 6 | 5 | 0.063 |
| no factor | 0 | 0 | 0.706 |
| D 4's factor at every D | 2 | 6 | 0.425 |
| mass 2 | 3 | 0 | 0.312 |
| factor at the F of the other solution | 5 of 5 | 4 of 5 | 0.047 |

The first three rivals do worse. The fourth does not: the mean F of solutions 3 and 4 at one D differ by a few percent,
so it cannot tell them apart. Other windows of the mean F (range of size over D): 0.05 to 0.3 gives 0.052, 0.2 to 0.5
gives 0.080, 0.3 to 0.6 gives 0.085, 0.1 to 0.7 gives 0.070. The level at D 4 moves from 0.53 to 0.65. The constancy bar
of 0.06 holds for one of the five windows, not for the window the forecast was made at beyond D 4.7. The factor inside
the integral at the F of each moment gives 0.78 to 0.83 (range 0.049) at another level, and the solved-field reading S
gives 0.74 to 0.98 (range 0.24).

## Controls

`python3 solver/newmath/rest_gain.py check` passes; its `--mutate=plant`, `line`, `place`, `flowshift` (the flow-state
reader's L constant moved by 0.1: −9% to −18% in size against the `.rts` rows) and
`plot_rest_gain.py --check --mutate=shift` exit 1. It reproduces the stored D 4 solution 4 value (0.962 at −0.238,
stored 0.958 at −0.239) and the review's four factors within 1e-3, recovers a planted 0.5 e^(iπ/5) within 5e-16, and the
wrong mass 2, the period times 1.05 and C times i each move the result as they must.

## What each ± is

The spread column is max/min − 1 over the two z of the steady tail (or the three depths of the solved field): a spread
over reading choices, not an error bar. The ranges over windows and over D are spreads over choices too. Nothing here is
an enclosure.

## Relations

| id | effect |
|---|---|
| R276 | sharpened (and for solutions 5 and 6 the same: size 0.69 to 1.72 without the factor, 0.50 to 0.76 with the mean factor, 0.66 to 1.07 inside): the left side over the right side has size 0.78 to 1.48 over D 3.5 to 5 (not one number); with the factor 0.54 to 0.60 at angle +0.03 to +0.15 of a turn. The row's "one number per D within 2%" is not shown by this table |
| R098 | not tested; the phase of C does not vary by more than 0.1 of a turn over D 3.5 to 5 without the factor |
| R223 | not tested |

New rows without an id: with the factor, the size rises with the number of the solution beyond D 3.9 (0.60 to 0.76 at D
4.7 over solutions 4 to 6, numerical evidence); ln(size) is not linear in h at one D; without the factor, ln\|C\| is
linear in D (slope 0.433 solution 4, 0.53 solution 3); with the factor the size is 0.59 ± 0.03 at D 3.5 to 4.7 for
solution 4 (numerical evidence, window 0.1 to 0.5).

## Problems found

- The state `I1326-split-mm5/in/3.5.rts` (solution 1) fails an assertion in `rest_wave.py` (Δ mean 0.27237705 against
  0.27237704) and gives no rows. Another state, `I1328-modes-dh170/st/d4_M96.rts`, gives none either, and has a twin
  that works.
- Solutions 1 and 2 at D 5 are junk (size about 10, spread up to 8).
- `rl.flux(..., q)` shifts the Bessel index; it does not rotate the phase. The first quarter-turn control used it and
  did not fire as a phase shift; C times i replaced it.
- The steady rate in the factor is an assumption of the review. F falls during a rest; the windows are the ways that was
  handled.
- The results were seen without the factor after the first forecast was pushed, and before the second one (addendum 2),
  which is written in the forecast file.

## Where

| what | where |
|---|---|
| code | branch `wip/i1326-loopgain`: `solver/newmath/rest_gain.py`, `plot_rest_gain.py`, `rest_gain.csv`, `rest_gain_hslope.csv`, `rest_gain.svg`, `notes/REST_GAIN.md` (sections 6 and 7) |
| factor code | `rest_length_review.py factor`, cherry-picked from the reviewer's branch |
| raw | `I1326-loopgain-dh170` in choptuik-large-d-raw3: rows, table.txt, table_s56.txt, check*.txt, forecast.md, forecast_s56.md, forecast_s56_hslope.md, hslope_s56.csv, runall.sh, runall_s56.sh |
