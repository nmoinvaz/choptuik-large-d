# Loopgain: C of a rest over D, with and without the core's factor (#1326, dh170, 2027-01-02)

## Verdict

C is not one number over D, with the factor or without it. With the factor, what is left is about 0.59 in size, constant
within 0.03 over D 3.5 to 4.7 for solution 4 at one window, but not 1 and not constant in angle.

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

`python3 solver/newmath/rest_gain.py check` passes; its `--mutate=plant`, `line`, `place` and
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
| R276 | sharpened: the left side over the right side has size 0.78 to 1.48 over D 3.5 to 5 (not one number); with the factor 0.54 to 0.60 at angle +0.03 to +0.15 of a turn. The row's "one number per D within 2%" is not shown by this table |
| R098 | not tested; the phase of C does not vary by more than 0.1 of a turn over D 3.5 to 5 without the factor |
| R223 | not tested |

New rows without an id: without the factor, ln\|C\| is linear in D (slope 0.433 solution 4, 0.53 solution 3); with the
factor the size is 0.59 ± 0.03 at D 3.5 to 4.7 for solution 4 (numerical evidence, window 0.1 to 0.5).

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
| code | branch `wip/i1326-loopgain`: `solver/newmath/rest_gain.py`, `plot_rest_gain.py`, `rest_gain.csv`, `rest_gain.svg`, `notes/REST_GAIN.md` |
| factor code | `rest_length_review.py factor`, cherry-picked from the reviewer's branch |
| raw | `I1326-loopgain-dh170` in choptuik-large-d-raw3: rows, table.txt, check*.txt, forecast.md, runall.sh |
