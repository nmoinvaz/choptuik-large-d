# AIM_TUNE: strength and aim tuned together, starting near solution 2 at D = 12 (#1331)

## Forecast

Written at 2027-01-01 04:35 UTC, before any run on a border between collapse and dispersal. What had been run: the stored tuned run
of solution 1 (notes/WHICH_SOLUTION.md 11), and the reference states of solutions 1 and 2 with their linearized
half-echo maps, which give the periods and the growth factors used here.

Data: solution 2's state at a zero of the central d phi/du, plus eps times one of its growing directions, times 1 + p.
p is the one tuned strength. The frame is cut to the run's own length at every zero, so no end time is chosen.

The field at the center on the border, against ln of the time left T − u:

| stage | (T − u) dφ/du at the center | length |
| :-- | :-- | :-- |
| near solution 2 | oscillates with its shape, zeros 1.451 apart in ln(T − u), largest 2m/r 0.077 | 0 to 2 half echoes |
| near solution 1 | oscillates with its shape, zeros 1.195 apart (Δ = 2.389189), largest 2m/r 0.0545 | 7 to 9 half echoes |
| leaving | black hole on one side of p, dispersal on the other | |

- The stay near solution 2 is short because its modes grow by 59, 20 and 7 per half echo and eps is 1e-2 or 1e-3:
  ln(0.1/eps)/ln(factor) is 0.6 to 2.3 half echoes. eps = 1e-3 along the slowest mode stays longest.
- The half echoes on solution 1 are set by precision. In float64 the runs carry noise of about 1e-11 of the field (the
  polynomial grid amplifies rounding by up to 1e5), and solution 1's growing mode multiplies it by 13.3 per half echo.
- The distance to solution 1 falls by about 0.48 per half echo (its slowest decaying mode, rate −0.61) and then grows
  by 13.3 per half echo (rate 2.167).
- With the end time held fixed and wrong, the border run does not show solution 1. It goes to the homogeneous collapse,
  with |(T − u) dφ/du| = 0.2132 and no zeros.
