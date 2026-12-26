# The fourth echoing solution below D 46 (#1326, #1328)

**Verdict.** The fourth echoing solution goes on below D 45, where it had never been solved. In Gundlach's form, on 48
points, Δ(40) = 1.9678606038 and Δ(30) = 2.2019596329. By the series around the center
([CONVERGENT_SERIES.md](CONVERGENT_SERIES.md)) it is solved down to D 14, where Δ = 3.42772. *Numerical evidence*, no
bound.

The series' points are `hp/data/points_series_s4low.csv` (`solver/inner_conv/series_low.py`), with 41 harmonics and 240
to 360 powers. The last step in harmonics and in powers moves Δ by 9×10⁻⁷ at D 14 and by 2×10⁻⁸ at D 20.

`hp/data/fourth_solution_low.csv` has every point, written by `hp/fourth_solution_low.py` from the raw-data folder
`I1326-fourth-macm3`. Its column `grade` marks a row on 48 points as a value and a row on 32 as a start.

## 1. The solves

The solver is `hp/ladder_reduce.py`: a few weak directions are held and solved outside a Newton solve of the rest. p1's
harmonics up to 13 are free, and those from 15 to 23 follow from fixed quotients of neighboring ratios. The center
series has 330 terms, the horizon series 500, and the first node is at x = 0.15 or 0.2.

`hp/fourth_low_walk.py` walks down in D. Each guess is the degree-4 polynomial in 1/(D − 2) through the five nearest
points, all solved the same way. It stops when a solve misses the guess by more than 3×10⁻⁹.

## 2. The grid and the cut

The walk runs on 32 points in τ. At selected D the point is solved again on 48:

| D | Δ on 48 points | 48 minus 32 points | p1's harmonic 23 over the first |
|---|---|---|---|
| 46 | 1.878499468789 | +3.0×10⁻⁸ | |
| 42.75 | 1.923650635125 | +3.6×10⁻⁸ | 7.2×10⁻⁶ |
| 40 | 1.967860603801 | −1.3×10⁻⁸ | |
| 35 | 2.067100952579 | −2.8×10⁻⁷ | 2.2×10⁻⁵ |
| 32 | 2.142579711768 | −5.4×10⁻⁸ | 3.6×10⁻⁵ |
| 30 | 2.201959631564 | +8.1×10⁻⁷ | 5.2×10⁻⁵ |

The 32-point values are good to these differences only. They serve as starting states.

Holding p1 to harmonic 33 instead of 23 moves Δ on 48 points by −7.8×10⁻¹¹ at D 42.75, +1.9×10⁻¹⁰ at D 35 and +1.3×10⁻⁹
at D 30. The D 30 row is the harmonic-33 solve, with that 1.3×10⁻⁹ as its error. Its grid error on 48 points is not
measured: on 64 points the residual stayed at 1×10⁻¹⁷ to 2×10⁻¹⁷, short of the solver's target of 10⁻³¹.

Three smaller changes, at D 39 and 42.75:

- 400 center terms instead of 330, and 700 horizon terms instead of 500, give the same Δ to 1.4×10⁻²⁵.
- A point solved on its own quotients, not those of the point above, moves by −8×10⁻¹¹ at D 39.
- A second solve on its own quotients at 48 points moves D 42.75 by 2×10⁻¹³.

## 3. The RT form

The 48-point states map to the Reiterer–Trubowitz form (`solver/rt/rt_shoot_map.py`), matching to 2×10⁻⁹. `rtshoot`'s
Newton leaves out the directions of singular values below 10⁻², which keep the seed's values: 93 to 96 of them at D 30
to 35. From mapped seeds its Δ is the Gundlach value of the seed to 9×10⁻¹² at D 30, 32 and 35, with a constraint of
5×10⁻¹¹ to 1.6×10⁻⁹. So there it checks the equations and is no second value of Δ. The D 32 solve stopped at a
residual of 9×10⁻¹⁰ and is not in the table.

A walk that predicts each seed from RT's own states at D 35, 32 and 30 does not give one either:

| step from D 30 to | residual at the start | outcome |
|---|---|---|
| 28 | 0.26 | no convergence |
| 29 | 0.78 | no convergence |
| 29.75 | 0.041 | converges at Δ = 2.2099799, 1.1×10⁻⁵ below the polynomial of the Gundlach points |

At 29.75 the top quarter of harmonics is 1.2×10⁻⁶, against 5×10⁻⁹ at D 30.

## 4. What fails

- Full solves with `form_s.py jump`, with 13, 23 or all harmonics free, do not return D 46 from a nearby guess.
- `form_s.py jump --kfreeze 13` sets p1's harmonics above 13 to zero, which moves Δ(46) by +3×10⁻⁷.
- A guess from one state does not reach the solution: at D 45.75 the held approach ends at 1.88840, against 1.88174.
- The stored states at D 45 to 47 sit 5×10⁻¹⁰ to 9×10⁻¹⁰ above the same solver on its own quotients. Mixed with the
  walk's own points they made the miss at D 42.75 −1.9×10⁻⁸: degree 3 gave −1.1×10⁻⁸ of it and the mix −8.6×10⁻⁹.
