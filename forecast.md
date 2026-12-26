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
