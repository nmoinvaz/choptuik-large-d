# The sixth echoing solution at more values of D (#1326)

Numerical evidence. Rows: [hp/data/points_1326s6.csv](../hp/data/points_1326s6.csv), 20 values of D from 45 to 519.
Commands are in the docstrings of hp/sixth_walk.py, hp/sixth_vs_series.py and hp/fourth_solution_low.py. States and
logs are in the raw-data folder I1326-1326s6.

The rows are grid solves with the high harmonics tied: 32 points in tau (hp/sixth_walk.py), and 48 points at D 63, 68,
74 and 120 (hp/sixth_grid.py, hp/ladder_8up_double.py). They are not needed as values: the center series of
wip/i1326-six solves this solution with every harmonic free from D 46 up.

## How far the grid is off

Grid minus series ([points_1326s6_series.csv](../hp/data/points_1326s6_series.csv)); D 45 is carried below the nodes.
The error column is the larger of the grid solve's own changes and this distance, a size and no bound.

- 48 points, D 63 to 120: at most 2.2e-6.
- 32 points, D 82 to 519: at most 1.1e-5 (D 82), and 4.3e-6 at D 519, where only 5 harmonics are free.
- 32 points, D 45 to 58: 3e-5 to 1.6e-3.
- D 40: -6.0e-3 from the series' direct solve. No row below D 45 is in the table.

## The ties do not fit

- ladder_reduce.py takes the tied ratios from the start state, so a solve on the solved state's "own quotients" repeats
  harmonics 9 and 11. At D 40 two chains differ by 2.8e-5 with 9 free and 3.4e-6 with 11.
- With 11 free the ratios jump at the first tied harmonic: h9/h7, h11/h9, h13/h11 are 0.442, 0.452, 0.477 at D 40.
- Freeing 11 moves Delta by up to 4.2e-4 (D 36.1) where 9 had moved it by 1e-6. It did not solve at D 68, 105 or 120.
- The series from the center and from the horizon are converged in every row's state (horizon_ks_check.py of
  wip/i1328-fourth-low), so their truncation is not the cause.
- A last node at 0.8 added at D 82 on 32 points leaves Delta as it was (2.6e-36). At D 63 on 48 points that solve
  cannot form ds/dt (gain 2e33). The rows keep 0.7.
