# The fifth echoing solution below D 45: a preliminary walk (#1326, #1328)

**Verdict.** The fifth echoing solution was walked from D 49 down to D 33.25 on 32 points, with Δ = 2.17609648 there.
*Numerical evidence*, preliminary: every row is on 32 points and is not a table value. Δ(46) on 32 points is 3.3×10⁻⁶
above the stored 48-point value, and at D 38 the unfinished 48-point solve is 6.3×10⁻⁵ below the 32-point row (section
3). The rows are a control for the solver with every harmonic free, not a result.

`hp/data/fifth_solution_low.csv` has the 24 rows, written by `hp/fourth_solution_low.py table --sol=5` from the raw-data
folder `I1326-fifth-dh170` (`runs/ks_all.jsonl` gives the center column). Its command is in that script's docstring.

| D | Δ (32 points) | center move |
|---|---|---|
| 49 | 1.859905020 | 0 |
| 45 | 1.918052334 | 0 |
| 40.5 | 1.998067800 | 0 |
| 36 | 2.099490007 | 0 |
| 33.25 | 2.176096475 | 1×10⁻⁶⁶ |

## 1. The walk

`hp/fourth_low_walk.py --sol=5` takes each guess from the degree-4 polynomial in 1/(D − 2) through the five nearest
states, and solves with `ladder_reduce.py` on 32 points, p1's harmonics above 13 held at the solution's own quotients,
the horizon series at 500 terms and the center series at 330. Steps are multiples of 1/16, 1 down to 0.25.

Each state was solved again on its own quotients first; that moved Δ by 1×10⁻¹⁰ to 1×10⁻⁹. The scatter of the 32-point
Δ about a smooth curve is 1×10⁻⁸, so the walk's floor was 5×10⁻⁷ (3×10⁻⁹ is the fourth's). A point takes 400 to 1700 s
on 2 to 4 threads.

## 2. The series checks

`horizon_ks_check.py --kc2=420` ran on all 24 states and the stored 48-point D 46. The first node is 0.15 and the last
0.7 throughout. The horizon rows move by at most 7.3×10⁻⁴⁰ from 500 to 650 terms, the center rows by at most 1×10⁻⁶⁶
from 330 to 420. The bound is 10⁻²⁴. Its control (`--first-node 0.25`) exits 1 with the center rows moving by 8. No
row needed its first node moved to 0.1.

## 3. What fails

- The walk stopped at D 34.5 once: two states 0.0625 apart gave weights of size 80, so the seeds' scatter alone was
  8×10⁻⁷. Leaving states closer than 0.5 out of the guess and a floor of 2×10⁻⁶ went on to D 33.25 with no jump.
- 48 points by `sixth_grid.py` (one Jacobian, M 48, kf 5): it reproduces the stored D 46 value to 4×10⁻³³, and its
  `--mutate ties` control exits 1. From the 32-point D 46 state resampled to 48 points it did not converge: Δ stood at
  1.9025124400 for 66 steps at |F| 8×10⁻⁷, 4.7×10⁻⁷ above the stored value. The D 38 try (32-point state resampled) was
  stopped unconverged at Δ = 2.0511903128, |F| 7×10⁻¹⁷, still moving by 7×10⁻⁸ between outer steps: 6.3×10⁻⁵ below the
  32-point row. It is not a table value and is not in the CSV.
- `ladder_reduce.py` held lifts to 48 points stalled with kf 13 and took over 5900 s at 2 threads with kf 5.
- The grid rows tie the high harmonics to the solution's own quotients, so they do not count as solved. The center
  series with every harmonic free replaces them; these rows are its control.

## 4. Not done

No row is on 48 points below D 46, there is no error column, and no D below 33.25. The last node 0.8 against 0.7 was not
tried. The forecast fit gave Δ(35) = 2.127 ± 0.005; the walk gives 2.12583.

Since 2026-12-27: the fifth is solved to D 6.25 on 181 points, with an error column in `hp/data/solutions_all_D.csv`
(F1191), so the first, second and third items no longer hold. The last node was not tried.
