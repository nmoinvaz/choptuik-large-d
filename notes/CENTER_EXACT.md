# The loop of a rest with the center solved exactly (#1326)

Notation as in [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): n = D − 2, T the proper time left at the center, τ = −ln T, F
the center's rate, z = ln(r/T) with T read where the center has the same field, y = (n − 1)(1/|∇r|² − 1). v places the
center against the light cone ([REST_LENGTH.md](REST_LENGTH.md), `OFFSET`). All numbers are computed, in
[center_exact.csv](../solver/newmath/center_exact.csv). The derivations are *formal*.

**Verdict.**
1. **The center alone gives the solved field.** Its course, integrated outward without an approximation, returns y − 1
   within 4×10⁻⁶ of its size at all 14 solutions from D 3.5 to 5. No wave is missing.
2. **The approximated wave is not what fails at D 5.** In the open rest, 0.2 to 0.7 of it at z = 0.6 and 1, steady tail
   plus first-order drift and the exact wave give the same sum within 2 % (D 4 and 5, run once without a stored script).
3. **The gain as read so far is worse at D 5 than it was told: 1.18 to 1.23,** since v was wrong there (section 2).
4. **The tails' side is right.** Measured with a push whose misfit is known, it is 0.95 to 1.03 of its closed form for
   solution 4, D 3.7 to 5, and within 0.006 of a turn (section 4).
5. **The center's side carries the miss** and its rise with D. Its sum is open at both ends and is read where the wave
   is not small. Closed at the cut and read farther out, z = 1.5, with the exact wave from 0.2 to 0.55 of the rest, the
   gain is 0.83 at D 3.5, 0.90 to 0.91 at D 4, 0.93 to 0.97 at D 4.5 and 0.99 to 1.03 at D 5. So the rise does not go
   away, and the reading is good to 0.05 to 0.1 only.

![Gain and tails' side against D, and where the sum is made](../solver/newmath/center_exact.svg)

## 1. The integration

ds² = −f du dv + r² dΩ, u = −e^(−a), v = −e^(−b), with a and b the center's times τ at which a light ray leaves and
returns. With κ = 2n in R_ab = κ ∂_aφ ∂_bφ the equations are

```math
r\,r_{ab} + (n-1)\Big(r_a r_b + \frac f4\Big) = 0,\qquad \phi_{ab} + \frac n2\,\frac{r_a\phi_b + r_b\phi_a}{r} = 0,\qquad
(\ln f)_{ab} = -n\,\frac{r_{ab}}r - 2n\,\phi_a\phi_b .
```

They are integrated from r = 0 outward in b − a, with Fourier series in a + b and a power series at the center. The
equation that is not used, the one for r_bb, holds within 2×10⁻⁸. A constant F returns `phi_tail` within 4×10⁻⁵ in four
cases, and a slow drift the second function of rest_gain_held.py within 0.02 %. With n/2 wrong by 1 % both fail. My
first bars, 10⁻³ and 1 %, would have let that pass, so I narrowed them.

## 2. The place of the center

v follows from the integration, since it reaches the light cone. The rays of the flow states, another program, give the
same within 2×10⁻⁴:

| D | 3.5 | 3.7 | 4 | 4.5 | 5 |
|---|---|---|---|---|---|
| solutions | 4 | 4, 5 | 3 to 6 | 4 to 6 | 4 to 7 |
| v | 1.947 | 1.565, 1.592 | 1.130, 1.183, 1.200, 1.204 | 0.790, 0.810, 0.813 | 0.549, 0.566, 0.574, 0.576 |
| used before | | | the same | 0.760, 0.770, 0.772 | 0.526, 0.533, 0.535, 0.536 |

The cause is `State.level` in reversal_core.py, a polynomial through 9 nodes. A spline through the same nodes gives
0.5495 at D 5.

## 3. The sum closed at the cut

The far wave and the test function obey one linear equation. So the sum C from share a to b of the rest and the flux K
at fixed field, from the curve to the light cone, are tied by C(a, b) + K(b) = K(a). K is a finite part, a loop around
the cone. An independent reader found this first. Here the factor of the later reversals is put inside the integral of
the test function, which then stays a solution. On a planted core of constant F the identity holds within 4×10⁻⁴.

| solution 4, size of the gain | cut at 0.45 | 0.5 | 0.55 | 0.6 | 0.65 | 0.7 | 0.75 | 0.8 |
|---|---|---|---|---|---|---|---|---|
| D 4, open | | | 1.014 | 1.029 | 1.034 | 1.030 | 1.020 | 1.004 |
| D 4, closed | 0.845 | 0.871 | 0.888 | 0.897 | | | | |
| D 5, open | | | 1.217 | 1.232 | 1.220 | 1.179 | 1.100 | 0.985 |
| D 5, closed | 0.867 | 0.875 | 0.876 | 0.868 | | | | |

- **Does the sum level off?** At D 4 nearly: at 0.8 of the rest it gains 0.15 of its peak per share. At D 5 never: the
  gain per share falls to 0.76 of the peak at 0.74 and rises again (picture, right).
- **The term at the cut** is large: |K| at 0.55 is 0.32 to 0.42 at D 4, 0.41 to 0.49 at D 4.5 and 0.50 to 0.62 at D 5.
- **With K the cut matters little by construction.** The start stays open, since the sum begins inside the last
  reversal. From 0.03 to 0.08 of the rest it moves the gain by 0.02 at D 4, 0.01 at D 4.5 and 0.01 to 0.09 at D 5.
- **The depth:** from z = 0.5 to 1.5 the closed gain moves by 0.01 to 0.05 at D 4 and 4.5 and by 0.07 to 0.11 at D 5.
- These numbers, and K everywhere, are with the first-order wave: near the cone the solved field holds later tails too.

## 4. The two sides apart

Put a push X^P, X = r/R, on the ray of the center's reversal and keep the field closed up to it. Its misfit at the cone
follows by hand, exactly for a region at rest, without center and later reversals. The center answers with another
course, and the calculated wave changes. This change over the known misfit is the left side alone. The gain over that is
the right side, the tails over their closed form. Half period moved by 10⁻³, residual 10⁻¹³ or better.

| solution 4, push X⁵⁰ | D 3.7 | D 4 | D 4.5 | D 5 |
|---|---|---|---|---|
| as read so far: gain | 0.98 at −0.003 | 1.03 at +0.003 | 1.12 at +0.016 | 1.18 at +0.033 |
| left side alone | 0.95 at −0.002 | 1.01 at +0.004 | 1.14 at +0.015 | 1.23 at +0.039 |
| tails over their closed form | 1.03 at −0.002 | 1.02 at −0.002 | 0.98 at 0.000 | 0.96 at −0.006 |
| closed, z = 1: gain | 0.81 at +0.029 | 0.89 at +0.029 | 0.93 at +0.041 | 0.88 at +0.050 |
| left side alone | 0.79 at +0.031 | 0.88 at +0.030 | 0.95 at +0.039 | 0.90 at +0.050 |
| tails over their closed form | 1.02 at −0.003 | 1.01 at −0.002 | 0.98 at +0.001 | 0.98 at −0.001 |

- **The left side is the gain itself,** as forecast. It carries the rise with D and the phase.
- **The tails' side:** a constant factor of the left side cancels there, so the agreement of the two readings is no
  evidence. The closeness to 1 is, since nothing is fitted. In five readings X⁵⁰ gives 0.95 to 0.99 at D 5, and X²⁵ 0.90
  to 1.02. So the fall over D is not certain. Assumed: the push does not change the error factor of a reading.

## 5. Forecasts, each committed before its numbers

| Forecast | Outcome |
|---|---|
| exact wave in the old reading: 1.00 ± 0.06 at D 4 and 4.5, 1.02 ± 0.07 at D 5 | **failed.** From 0.05 of the rest on, the wave less the tails is no small wave: 1.2 at solution 3, D 4, and no meaning at D 5 |
| with the exact wave the dependence on z halves at D 4 | **failed.** The wave is not linear there. Around a closed patch there the flux misses 0 by 0.18, from 1 to 1.4 by 0.03 (solution 6, D 4, run once) |
| closed: 0.93 ± 0.07, 0.97 ± 0.05, 1.00 ± 0.06, 1.00 ± 0.12 at D 3.5, 4, 4.5, 5 | 0.83, 0.90 to 0.91, 0.93 to 0.97, 0.99 to 1.03: **failed at D 3.5 and 4** |

## 6. Open

What is left in the center's side, −17 % at D 3.5 and about −10 % at D 4, is not explained. Next: carry the sum across
the last reversal, where it now begins. The wave that leaves the center while it reverses is in no term.

`S=solver/newmath/center_exact.py; python3 $S steady; python3 $S check; python3 $S plot --check` exit 0. Planted faults
that exit 1: `steady --mutate=source`, `check --mutate=cone`, `drift`, `push` and `loop`. `solved`, `course` and `push`
read states of flow_period: raw3 I1326-centerexact-mac, and the folders that its README names.
