# The third echoing solution below D 45 (#1326, #1328)

**Verdict.** The third echoing solution goes on below D 45, where it had never been solved, down to D 9.4, where Δ =
4.1244325. *Numerical evidence*, no bound. That point and 14 others from D 22.14 down are solves of the series around
the center ([CONVERGENT_SERIES.md](CONVERGENT_SERIES.md)), in `hp/data/points_series_low.csv`. Their last step in
harmonics and in powers is at most 1.6×10⁻⁷.

On a grid in time it is solved down to D 13.8282 with Δ = 3.0845. Those values are good to 7×10⁻⁹ down to D 24.14,
6×10⁻⁷ down to D 16.52 and about 10⁻⁵ below that.

`hp/data/third_solution_low.csv` has every point, written by `hp/third_low_csv.py` from the raw-data folder
`I1326-third-dh610`.

| D | Δ | error | solved with |
|---|---|---|---|
| 28.1407 | 2.169723207 | 6.9×10⁻⁹ | Gundlach's form, 48 points |
| 24.1407 | 2.305826124 | 6.9×10⁻⁹ | Gundlach's form, 48 points |
| 19.6407 | 2.53238896 | 1.7×10⁻⁷ | Gundlach's form, 48 points |
| 17.6407 | 2.67520296 | 5.8×10⁻⁷ | Gundlach's form, 48 points |
| 16.5157 | 2.77310348 | 3.4×10⁻⁷ | Gundlach's form, 48 points |
| 15.1407 | 2.91607 | 6.7×10⁻⁶ | the Reiterer–Trubowitz form, 64 and 96 points |
| 14.2032 | 3.03257 | 6.7×10⁻⁶ | both forms, 48 and 64 points |
| 13.8282 | 3.0845 | 1.4×10⁻⁵ | the Reiterer–Trubowitz form, 48 points only |

## 1. The solves

`hp/third_low_walk.py` walks down in Gundlach's form on 32 points, by full solves with p1's harmonics above 13 held. The
first node moves in from 0.3 to 0.2 at D 41.8 and to 0.14 at D 27.1, because the center series converges in a smaller
radius as D falls. At six D the point is solved again on 48 points: at D 28.14 and 24.14 with every harmonic free, at D
19.64 and below with those above 13 held, since freeing them all fails there.

At each D from 27.14 down, that state is also mapped to the Reiterer–Trubowitz form and solved there with `rtshoot` on
48 or 64 points. `hp/third_low_compare.py` prints the two forms side by side.

## 2. What the error is

The two forms are not independent here. The Reiterer–Trubowitz solve starts from the 32-point state and leaves out the
weakest directions, so it keeps part of that state's Δ. At D 27.14 the two agree to 4×10⁻¹², but at D 24.14 a solve on
48 points moves Gundlach's form by 3×10⁻⁹, and at D 19.64 by 1.6×10⁻⁷. So each row's error is at least the spread of all
solves at the nearest D at or below it that has a 48-point solve, or at D 14.20 for the rows below it. It is a size, not
a bound.

Below D 15.2 the Reiterer–Trubowitz values scatter by 4×10⁻⁷ to 1.1×10⁻⁵ about the smooth 32-point curve. More points do
not help: at D 15.14 its constraint is 8.8×10⁻⁶ on 64 points and 9.5×10⁻⁶ on 96. The directions left out are the likely
cause. That has not been tested.

## 3. What fails

- Freeing p1's harmonics to 21 in Gundlach's form works at D 28.14 and above, not at D 24.14.
- A step in D from the Reiterer–Trubowitz states alone (D 30 and 28.14 to 26) does not converge.
