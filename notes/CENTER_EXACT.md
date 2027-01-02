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
