# The loop with the center solved exactly (#1326)

Notation as in [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): n = D − 2, σ = √2 |φ|, T the proper time left at the center,
τ = −ln T, F = dσ/dτ at the center, z = ln(r/T) with T read where the center has the same field, y = (n − 1)(1/|∇r|² − 1).
All numbers are computed.

## Forecast (2027-01-02 08:30 UTC, before the program exists)

**The method.** The center's field over the whole period is the only input. In the null coordinates u = −e^(−a), v =
−e^(−b) the field equations are integrated from the regular center outward in b − a, with Fourier series along the center.
No steady tail, no expansion in the drift.

**What must come out by construction.** A regular field is fixed by its center. So the integration, fed with the course of a
solution over a whole period, returns the solved field itself. The gain with this wave is then a *reading of the solved
field*, and it tests the rest of the relation: the free test function, the factor of the later reversals, its closed right
side and the end at 0.7. It can not test the wave any more.

**Readings,** fixed now. Curves z = 0.6 and 1, from 0.04 to 0.7 of the rest (0.05 at D 4.5 and 5), mean of the two, factor
at the momentary F, as in `gain_of`.
- *full:* y − 1 less the exact tails of the last and the next reversal (`tail_y` of rest_wave.py). This one counts.
- *raw:* y − 1 as it stands.
- *core alone:* the center's rate follows the solution from 0.1 to 0.7 of the rest and is held constant outside, so that no
  reversal is in the field.

| | now | forecast, *full* |
|---|---|---|
| D 4, solutions 3 to 6 | 1.03 to 1.04 | 1.00 ± 0.06, within 0.03 of a turn |
| D 4.5, solutions 4 to 6 | 1.02 to 1.05 | 1.00 ± 0.06, within 0.03 |
| D 5, solutions 4 to 7 | 1.11 to 1.12 | 1.02 ± 0.07, within 0.04 |

My reason for D 5: `solved` of rest_length.py found 1.78 on its innermost curve without the factor for solution 4, where
steady tail and drift term give 1.98.

**Depth.** From z = 0.3 to 1.4 the gain now runs over 0.96 to 1.18 (solution 3, D 4) and 0.93 to 2.0 (solution 4, D 5). With
the exact wave I expect half of this spread at D 4 and not zero: the flux of an exact wave does not depend on the curve, but
the factor is multiplied in at each moment, and this spoils it. At D 5 z = 1.4 stays off by more than 0.15, since that curve
starts next to the light cone.

**Core alone** agrees with *full* within 0.05 at D 4 and misses it by more at D 5. There, at F = 1.36, a point at z = 1 hears
of the center's course up to z/(F − 1) = 2.8 later in τ, which is 0.4 of the rest.

**Tests.** A constant F returns `phi_tail` within 10⁻³ and a slow drift returns Y1 within 1 %. The solved field at D 4 and 5
comes back within 10⁻³ of its size. A source of the wrong strength (n/2 by 1 %) fails all three.

## Second forecast (2027-01-02 09:04 UTC, before the closed expression is calculated)

Known by now: the integration returns the solved field, and on z = 0.6 and 1 between 0.2 and 0.7 of the rest the exact wave and the steady tail with
its drift term give the same number within 2 %. The wave is not linear there. On curves up to z = 1.8 the open sum with the exact wave was seen, 0.95 to
1.17 at D 4 and 0.9 to 4 at D 5. An independent reader found that the sum is open at both ends, and gets 0.86 to 0.93 for solution 4 with the steady tail.

**The closed expression.** Test function and far wave obey one linear equation. So the sum C from share a to b and the flux K at fixed field, from the
curve to the light cone as a finite part, are tied: C(a, b) + K(b) = K(a). The gain is K(a), whatever b and z are. What is left to choose is the start a.
The factor goes inside the integral of the test function, so that this function stays a solution. The exact wave is read where it is small.

- C(a, b) + K(b) = K(a) holds within 2 % for planted waves, and within 5 % for the exact wave from z = 1.2 to 2. A reading at z = 0.6 misses by more.
- The gain, with the start 2.5 off the last reversal's line: 0.97 ± 0.05 at D 4 (solutions 3 to 6), 0.93 ± 0.07 at D 3.5, 1.00 ± 0.06 at D 4.5 and
  1.00 ± 0.12 at D 5. Within 0.04 of a turn. The reader forecasts 0.85 to 0.95 everywhere.
- Moving the start from 2 to 3 changes it by 0.03 to 0.08, and this is then the error that no reading can remove.

## Third forecast: which side carries the line in D (2027-01-02 09:13 UTC, before any of it is calculated)

With both readers of v right, the gain as defined now is one function of D for solutions 4 to 6, from 0.885 at D 3.5 to 1.146 at D 5. To tell the two
sides apart, put a small push (r/R)^p on the light cone of a solution, as in rest_length.py `respond`. The misfit it makes is known without the
center and without the later reversals. The center answers with another course, and that changes the calculated core's wave. The ratio of the two is the
error of the *left side alone*: the closed form of the later reversals cancels in it.

- If the left side carries the line, the ratio is the gain itself: 1.0 at D 4 and 1.15 at D 5, within 0.05. If the right side carries it, the ratio is 1.
- I expect the left side. Between solutions 3 and 4 at D 4 calculated over measured stays at 1.03 to 1.06 through the whole turn (REST_GAIN_REVIEW.md
  section 6), which a wrong right side would not do.
