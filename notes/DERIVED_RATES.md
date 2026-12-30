# The growth rates as functions of D, derived at infinite D

A growth rate λ of an echoing solution is a power series in e = 1/(D − 2), like the echo period of
[DERIVED_PERIOD.md](DERIVED_PERIOD.md). This note computes its coefficients one after the other from the linearized
equations at D = ∞, resums them, and compares the result with the solved points. For solution 1 the rate γ = 1/λ meets
the stored solves to 1.5×10⁻¹³ or better from D 10 up and to 3×10⁻¹⁰ at D 5, with no solve at a finite D and no fit. For
the pair of rates of solutions 2 to 7 that meets, the dimension of the meeting is found from the equations alone. Solves
of solutions 2 and 3 next to the derived meeting agree with it (section 4). It is numerical evidence: no error is
bounded rigorously, and the convergence of the series is not proved. It was written by Claude (Anthropic) under Nathan
Moinvaziri's direction and has not been checked by a mathematician.

![Squared swing of the lowest pair of solutions 2 to 7 against k/(D − 2): derived curves, stored rows, and the zeros of the
curves.](../solver/inner_conv/large_d_rates_meet.svg)

Contents

- [1. The equations, order by order](#1-the-equations-order-by-order)
- [2. The nearest singular point](#2-the-nearest-singular-point)
- [3. The function](#3-the-function)
- [4. Against the solved points](#4-against-the-solved-points)
- [5. What this does not show](#5-what-this-does-not-show)
- [6. Earlier work](#6-earlier-work)
- [7. Commands](#7-commands)

## 1. The equations, order by order

The background is the series X = X₀ + X₁e + … of [large_d_series.py](../solver/inner_conv/large_d_series.py), each order
used as soon as it is closed. A mode e^(λτ) has the fields y, z and the changes ε of E and γ_c of c, which are not
unknowns:

```math
\begin{aligned}
P &= Y y + e\,u Z z, \qquad \varepsilon_j = P_j + T_0 + \dots + T_{j-1},\\
T &= (uE) P + u\varepsilon (Q/2 - 2E) - 2(1 + \delta)\varepsilon, \qquad \gamma_c = c\,S(\varepsilon),\\
(1 + 2\delta + \omega\partial_\theta + \lambda)\, y &= c\,dW + \gamma_c W, \qquad (2 + 2\delta + \omega\partial_\theta + \lambda)\, z = c\,dB + \gamma_c B,
\end{aligned}
```

with S the integral that gives ln c from E, and dW, dB the changes of the right sides of the Y and Z equations of
DERIVED_PERIOD.md section 1. With λ = Σ λ_j eʲ and (y, z) = Σ u_j eʲ, order j reads

```math
(A_0 + \lambda_0)\, u_j + \lambda_j\, u_0 = -(\text{terms of the orders below}),
```

one operator A₀ + λ₀ for every order, bordered by u_j[idx] = 0 to fix the normalization. The bordered operator is
factored once in float64 with row scaling, and each order is refined with residuals in 500 to 700 bits (python-flint)
until the step stops shrinking. The unscaled float64 factorization diverged. The modes λ = 0 (angle shift) and λ = 1
(time shift) have λ_j = 0 for every j ≥ 1. The *front* rate is λ₀ = 2.

`large_d_rates.py check` tests the first orders:

| check | result |
|---|---|
| λ_j for the rates 0 and 1, j = 1 to 4, against the front's λ_j | 1.1×10⁻¹⁷, PASS |
| first coefficient of the front, solution 1: 3.0324522 against `dot_slope.csv`'s 3.032452 | miss 1.7×10⁻⁷, PASS |
| one order of X dropped (`--mutate=dropx`) | the rate 0 and 1 coefficients are 5.8 times the front's, exit 1 |
| the term that couples the growth to the change of the metric dropped (`--mutate=nometric`) | first coefficient −0.2457783, miss 3.3, exit 1 |

[large_d_rates.csv](../solver/inner_conv/data/large_d_rates.csv) holds the coefficients of every rate, with the second
truncation's agreement in its `agree` column. Solution 1 has 101 orders, at M 25, J 120 and M 21, J 100. Solutions 2 and
3 have 51, at M 21 (J 130), and solution 4 has 51 at M 31 (J 130). Solutions 5 to 7 are at M 25 (J 130) and M 31 (J
110), and solutions 8 and 9 at M 25 (J 100).

**Truncation gauge.** The front's coefficient λ₀ is exactly 2, so its error at order 0 measures the harmonic truncation
M of the state that was used. A run is trusted only where this error is small.

| solution | M | error of the front's λ₀ |
|---|---|---|
| 3 | 21 | 1.1×10⁻⁹ |
| 4 | 21 | 1.3×10⁻⁷ |
| 4 | 31 | 2×10⁻¹³ |
| 5 | 21 | 3.7×10⁻⁶ |
| 5 | 25 | 1.5×10⁻⁸ |
| 6 | 21 | 1.5×10⁻⁵ |
| 6 | 31 | 3.6×10⁻⁹ |
| 7 | 21 | 1.8×10⁻⁵ |
| 7 | 31 | 1.2×10⁻⁸ |
| 8 | 21 | 5×10⁻⁵ |
| 8 | 25 | 5×10⁻⁶ |
| 9 | 21 | 1×10⁻⁴ |
| 9 | 25 | 1.5×10⁻⁵ |

The states of solutions 8 and 9 exist only at M 25. The states of solutions 10 and 11 at D = ∞ do not exist, so neither
can be derived here.

## 2. The nearest singular point

The ratios λ_j/λ_(j−1) of the front tend to n_s = 1/e_s, as for the period.

| orders used | n_s = D − 2 | range | exponent | range |
|---|---|---|---|---|
| 60 | −18.2901 | −18.3096 to −18.2786 | 0.4686 | |
| 80 | −18.2912 | −18.2961 to −18.2851 | 0.4616 | 0.3875 to 0.5441 |
| period series, solution 1 | −18.2932 | −18.2943 to −18.2930 | 0.497 | 0.495 to 0.514 |

The ranges are ranges over fits, not bounds. The singular point of the rate is that of the period, D = −16.29, with the
square-root type of its exponent. The fit to 100 orders is too noisy to quote.

For solutions 5 to 9 the nearest singular point is extrapolated from the steps 9.32, 8.65 and 8.27 of solutions 1 to 4:
it is taken as −52.5, −60.2, −67.7, −75.0 and −82.1 (to ±1). For solution 7, −62 and −74 in place of −67.7 move the
meeting by 0.1 to 0.2 (section 4).

## 3. The function

The e-plane, cut along e ≤ −A and e ≥ 1 with A = −1/n_s, is mapped to the unit disc by the map of DERIVED_PERIOD.md
section 3 ([large_d_period.py](../solver/inner_conv/large_d_period.py)). A series in z of N terms is replaced by five
Padé fractions, and the value is their median. The *spread* is their range: a range over five choices, not a bound. For
solution 1, N = 60 gives γ = 1/λ.

**A pair of rates that meets.** Two rates that meet at a point have a square-root branch point there, so λ₁ and λ₂ alone
are not smooth in e. The sum and the product are. T(e) = λ₁ + λ₂ and P(e) = λ₁λ₂ are computed from the 2×2 block of the
pair, with a bordered system of two vectors. The meeting is where T² = 4P, that is where the squared swing

```math
\mathrm{sq} = -\tfrac14(\lambda_1 - \lambda_2)^2 = \tfrac14 (4P - T^2)
```

changes sign: it is the square of the imaginary part of the pair while the pair swings, and minus the half-gap squared
when both rates are real.

T and P alone have complex singularities near e = 0.0357 ± 0.0175i, where the pair collides with the front rate λ₀ = 2.
They spoil the resummation. The block is therefore taken with three rates, the pair and the front, and the pair's roots
are found from the cubic whose coefficients are the three elementary symmetric functions. Each of them is resummed
alone.

**Which number of terms.** N is chosen for each solution by the smallest spread among the five fractions of the meeting
(`large_d_rates.py terms`; a tie to four places goes to more terms). The scan is in
[large_d_rates_terms.csv](../solver/inner_conv/data/large_d_rates_terms.csv). The meeting is found as a sign change of
sq on a grid of step 1/4 in D, then by bisection.

## 4. Against the solved points

**Solution 1.** `large_d_rates.py test front --terms=60` compares γ = 1/λ with every stored solve of
[gamma_all.csv](../hp/data/gamma_all.csv). The miss is the relative difference; the spread is of the five fractions. The
stored value has its own floor, about 1.5×10⁻¹³ at D 20 to 100.

| D | points | largest miss | largest spread |
|---|---|---|---|
| 100 and up | 31 | 1.3×10⁻²⁰ | 1.2×10⁻⁶⁰ |
| 20 to 100 | 59 | 1.5×10⁻¹³ | 6.2×10⁻²⁹ |
| 10 to 20 | 10 | 1.4×10⁻¹⁶ | 2.5×10⁻¹⁷ |
| 6 to 10 | 16 | 3.4×10⁻¹² | 5.6×10⁻¹¹ |
| 5 to 6 | 4 | 2.8×10⁻¹⁰ | 4.9×10⁻⁹ |
| 4 to 5 | 4 | 1.2×10⁻⁷ | 1.1×10⁻⁶ |
| 3.5 to 4 | 3 | 7.7×10⁻⁶ | 4.3×10⁻⁵ |
| 3.3 to 3.5 | 6 | 6.2×10⁻⁵ | 2.9×10⁻⁴ |
| 3 to 3.3 | 46 | 1.5×10⁻² | 5.2×10⁻² |

The rate is useful down to D about 3.3. Below it the spread is as large as the miss. With 40 terms the largest misses
are 2.0×10⁻⁹ at D 6 to 10, 5.3×10⁻⁶ at D 4 to 5 and 1.5×10⁻² at D 3 to 3.3, and with 80 terms 2.2×10⁻¹¹, 1.1×10⁻⁶ and
5.2×10⁻². The test passes when every stored point at D ≥ 10 is within 10⁻⁹. With the coefficients of order 2 set to zero
(`--mutate=drop`) 100 stored points miss by more than that, the largest by 0.2 at D 10, and the test exits 1.

![γ of solution 1 against D: derived line, stored points, and the miss at each point.](../solver/inner_conv/large_d_rates_gamma.svg)

**The meeting of a pair.** The meeting dimension from the equations alone. The reference is a fit through solved rows on
both sides of the meeting for solutions 2 to 5 ([CHAIN_FINITE_D.md](CHAIN_FINITE_D.md)), and the drawn curve
(`dots_move.py meet`) for 6 and 7:

| solution | M | terms | derived D | five fractions | reference | derived minus reference |
|---|---|---|---|---|---|---|
| 2 | 21 | 51 | 19.2290 | 19.2290 to 19.2290 | 19.2351 fit | −0.0061 |
| 3 | 21 | 51 | 25.6973 | 25.6973 to 25.6973 | 25.7068 fit | −0.0095 |
| 4 | 31 | 51 | 32.2622 | 32.2622 to 32.2622 | 32.2759 fit | −0.0137 |
| 5 | 25 | 46 | 38.9941 | 38.9941 to 38.9941 | 39.0000 fit | −0.0059 |
| 6 | 31 | 21 | 45.8849 | 45.8116 to 45.9584 | 45.88 curve | +0.0049 |
| 7 | 31 | 21 | 53.1339 | 52.9827 to 53.9133 | 52.93 curve | +0.2039 |

For solutions 8 and 9 no meeting is derived: at M 25 the front's λ₀ is off by
5×10⁻⁶ and 1.5×10⁻⁵, and the pair's sq has a sign change at only two numbers of terms for solution 8 (69.59 at 26 terms,
with five fractions from 43.2 to 87.7) and at none for solution 9. Solution 8's drawn curve has no meeting down to D
60.66. Solution 9's is 67.39. Solutions 8 and 9 need states of more harmonics.

The fits are the less accurate side of this table. Their rows lie 2 to 4 apart in D, and their forms differ by 0.15 to
0.25 in the meeting. Two tests that do not use a fit:

- **The solved rows on both sides.** The derived sq meets the rows of
  [chain_finite_pairs.csv](../solver/newmath/chain_finite_pairs.csv) within 7×10⁻¹⁰ (solution 2), 2.4×10⁻⁷ (3) and
  1.9×10⁻⁵ (4), at each D the block whose known modes come out best. For solution 4 at D 30.54 the coarser block is off
  by 1.8×10⁻⁴, with its known modes off by 10⁻².
- **Solves next to the meeting** (`large_d_rates.py direct`,
  [large_d_rates_direct.csv](../solver/inner_conv/data/large_d_rates_direct.csv)). The derived values were printed
  before the solves ended. At D 19.232 and 25.702 the pairs still swing, so the meetings lie below, and the fits'
  19.2351 and 25.7068 are too high. A line between the two solved D of solution 2 puts its meeting at 19.2290.

| solution | D | solved pair | solved sq | derived sq |
|---|---|---|---|---|
| 2 | 19.226 | 2.384305546 and 2.369025086, real | −5.83731×10⁻⁵ | −5.83733×10⁻⁵ |
| 2 | 19.232 | 2.376607751 ± 0.007518163i | +5.65228×10⁻⁵ | +5.65225×10⁻⁵ |
| 3 | 25.702 | 2.171435 ± 0.007401i | +5.48×10⁻⁵ | +5.53×10⁻⁵ |

With `--mutate=drop` all four rows miss and the command exits 1.

At M 21 solution 6 gives meetings scattered between 31 and 54 across numbers of terms, against 45.82 to 45.92
at M 31, which is the evidence that M 21 is too coarse for it. Solution 7 at M 31 scatters from 52.7 to 53.2 with the
number of terms, and with the singular point at −62 or −74 the chosen meeting is 53.05 (26 terms) or 52.93 (21 terms).
The solution 7 row is therefore good to about ±0.2.

**Controls.** `large_d_rates.py meet --mutate=single` takes the pair as two single rates: the squared swing never
changes sign and the command exits 1. `--mutate=drop` (the coefficients of order 2 set to zero) gives a meeting at D
14.93, miss −4.30, exit 1.

**Squared swing against swing.** The guess was that the drop of the fitted swing before the meeting is this square root
and nothing else. [large_d_rates_swing.py](../solver/inner_conv/large_d_rates_swing.py) interpolates the stored rows of
`chain_finite_pairs.csv` exactly in e, once for the swing and once for sq, with the rows above the meeting. The meeting
read off the interpolant, against the fitted meeting of the table above:

| solution | polynomial in e through | swing | sq |
|---|---|---|---|
| 2 | 2 rows | 17.84 (−1.39) | 19.48 (+0.24) |
| 2 | 3 rows | 18.03 (−1.21) | 18.96 (−0.28) |
| 2 | 4 rows | 18.29 (−0.94) | 19.28 (+0.05) |
| 3 | 2 rows | 23.68 (−2.03) | 26.19 (+0.48) |
| 3 | 3 rows | 23.79 (−1.92) | 24.83 (−0.88) |
| 4 | 2 rows | 30.14 (−2.13) | 32.64 (+0.36) |
| 4 | 3 rows | 30.43 (−1.85) | 31.85 (−0.43) |

The swing's polynomial is low in D by 0.9 to 2.1 in every case. The polynomial in sq is within 0.9, and within 0.5 with
two rows. The squared swing is smoother through the meeting than the swing. The test does not show that the square root
is the only cause of the drop: the interpolants of sq are not exact either. `--check` reproduces the stored file and
exits 0, `--check --mutate=shift` exits 1.

**The common strength.** The meeting strength s* = k/(D_meet − 2) of solutions 2 to 7, and the squared swing at fixed
s = k/(D − 2), for k = 2 to 7
([large_d_rates_collapse.csv](../solver/inner_conv/data/large_d_rates_collapse.csv)):

| s | k = 2 | k = 3 | k = 4 | k = 5 | k = 6 | k = 7 | last two steps fall like k^−p, p |
|---|---|---|---|---|---|---|---|
| 0.02 | +0.8999 | +0.8713 | +0.8519 | +0.8380 | +0.8278 | +0.8199 | 1.58 |
| 0.04 | +0.5496 | +0.5537 | +0.5537 | +0.5530 | +0.5523 | +0.5517 | 1.23 |
| 0.06 | +0.3071 | +0.3267 | +0.3368 | +0.3433 | +0.3480 | +0.3516 | 1.47 |
| 0.08 | +0.1497 | +0.1721 | +0.1836 | +0.1913 | +0.1973 | +0.2023 | 1.13 |
| 0.10 | +0.0530 | +0.0760 | +0.0857 | +0.0908 | +0.0943 | +0.0969 | 1.63 |
| 0.12 | −0.0108 | +0.0154 | +0.0260 | +0.0306 | +0.0328 | +0.0332 | 9.6 |
| 0.14 | −0.0570 | −0.0267 | −0.0140 | −0.0081 | −0.0053 | −0.0050 | 13 |

| quantity | k = 2 | k = 3 | k = 4 | k = 5 | k = 6 | k = 7 |
|---|---|---|---|---|---|---|
| s* | 0.11608 | 0.12660 | 0.13218 | 0.13516 | 0.13672 | 0.13690 |
| step | | +0.01051 | +0.00558 | +0.00298 | +0.00156 | +0.00017 |
| Aitken limit of the last three | | | 0.13849 | 0.13857 | 0.13845 | 0.13692 |

At s = 0.04 the curves of the six solutions agree to 4×10⁻³, and at s = 0.02 and 0.06 to 8×10⁻² and 4×10⁻². The
neighbour differences shrink like k^−p with p between 1.1 and 1.6 at s ≤ 0.10, so there is no single curve at finite k
at those strengths but a drift that slows with k. The zero strength s* steps by +0.0105, +0.0056, +0.0030 and +0.0016, a
ratio of about 1/2 each time, and the Aitken limits of the first three triples are 0.13849, 0.13857 and 0.13845 (the
fourth, with the step +0.0002, is the meeting of solution 7, which scatters by ±0.2 in D, so by ±0.0005 in s*). Their
limit 0.1385 is numerical evidence, from the meetings of solutions 2 to 6. It is 0.4% above the 0.138 read off the drawn
curves before. `--check` exits 0, `--check --mutate=swap` exits 1.

**Forecast.** `forecast.md` of the raw folder was written before the rates were resummed. Its scoring is in section 5.

## 5. What this does not show

- That the series converges, or that any rate is analytic for every D > 3. The match with the solved points is the
  evidence.
- Anything below D 3.3 for the front of solution 1: there the five fractions disagree by more than the miss.
- A meeting of solutions 8 to 10. The states give M ≤ 25 for 8 and 9, which the gauge in section 1 shows is too coarse,
  and no state of 10 exists. The meetings of solutions 6 and 7 are checked against drawn curves, which are themselves
  fits.
- That the meeting strength has the limit 0.1385: it is an Aitken limit of three values, one meeting per solution.
- Solution 11. The forecast of D 81.8 (range 81.3 to 82.4) in `forecast.md` is a trend from the solved list and the
  strength tending to 0.1378, and was not derived. Its solved rows at D 78.3, 81 and 85 were not read.
- Independence from other programs: the rates and the background share the equations of
  [conv_v.py](../solver/inner_conv/conv_v.py) and the solutions at D = ∞ with the period series.

Scoring of the forecast: the singular point of the front within 2% of −18.29: held (−18.2912, 0.01%). The two
truncations agree to 10⁻¹² up to order 40: missed (10⁻¹⁰ at orders 10 to 30). The γ misses below 10⁻⁹ for D ≥ 20 and
below 10⁻⁷ at D 10: held (the largest miss at D ≥ 20 is 1.5×10⁻¹³, the stored floor). Below 10⁻⁵ at D 4 and 10⁻³ at D
3.5: held (1.2×10⁻⁷, 7.7×10⁻⁶). The series stops being useful near D 3.3: held. (swing)² smooth with its zero within 0.2
of the fitted meeting: smoothness held, 0.2 missed (0.24 to 0.88 for the one- and two-row fits), in the stored-row test
above. The relative differences of 10⁻³ growing to 10⁻² from the fitted meetings of solutions 2 to 5: missed (3.2×10⁻⁴,
3.7×10⁻⁴, 4.2×10⁻⁴ and 1.5×10⁻⁴, below the forecast, growing from 2 to 4 but not to 5). The curves approach one curve
with a spread falling like 1/k and a zero at 0.138 within 3%: held for the zero (0.1385), missed for the spread (p
between 1.1 and 1.6 at s ≤ 0.10, 9.6 at 0.12).

## 6. Earlier work

[DERIVED_PERIOD.md](DERIVED_PERIOD.md) derives the echo period the same way. The reference meetings of solutions 6 and 7
are the drawn curves of `solver/newmath/dots_move.py meet`, described in [DOTS_MOVE.md](DOTS_MOVE.md). The first
coefficient of the front is compared with `solver/newmath/dot_slope.csv`.

## 7. Commands

From `solver/inner_conv`, with the states at D = ∞ in the raw folder `I1326-dseries-dh610/states/` (`STATES` below,
files `nK.txt`) and the runs in
`I1326-derrates-dh610` of [choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2) (`RAW` below):

```sh
python3 large_d_rates.py check STATE                                   # PASS; --mutate=dropx: FAIL; --mutate=nometric: FAIL
python3 large_d_rates.py run STATES/n1.txt s1A.json --targets="2,0;1,0;0,0" --M=25 --J=120 --a=0.12 --K=100 --prec=700
python3 large_d_rates.py run STATES/n6.txt s6qf.json --targets="2.1017,1.0982;2,0" --M=31 --J=110 --a=0.0209854 --K=50 --prec=500
python3 large_d_rates.py table "1:front:-18.2932:101:RAW/r5/rA.json:0:RAW/r4/rB.json:0" ...   # data/large_d_rates.csv
python3 large_d_rates.py point front 80                                # section 2's first rows
python3 large_d_rates.py test front --terms=60 --write                       # section 4; --mutate=drop: FAIL
python3 large_d_rates.py terms 5 pair front --write                    # the scan of the number of terms
python3 large_d_rates.py meet 2,3,4,5 pair front --write               # --mutate=single or drop: FAIL
python3 large_d_rates.py curves 2,3,4,5,6,7 pair front
python3 large_d_rates.py direct RAW/direct --write                     # section 4; --mutate=drop: FAIL
python3 large_d_rates_swing.py --check                                 # --mutate=shift: FAIL
python3 large_d_rates_collapse.py --check                              # --mutate=swap: FAIL
python3 large_d_rates_plot.py --check                                  # the pictures; --mutate=shift: FAIL
```
