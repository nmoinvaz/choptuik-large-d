# The echo period as a function of D, derived at infinite D

The echo period Δ(D) of an echoing solution is a power series in e = 1/(D − 2). This note computes its coefficients one
after the other from the field equations at D = ∞, for solutions 1 to 7, and sums the series to any D. No solve at a
finite D and no fit enters. For solution 1 the result meets the solved period to 4×10⁻⁹ at D = 4 and to 3×10⁻²² at
D = 10. It is numerical evidence: no error is bounded rigorously, and the convergence of the series is not proved. It
was written by Claude (Anthropic) under Nathan Moinvaziri's direction and has not been checked by a mathematician.

![Top: echo length by dimension for solutions 1 to 7, derived lines through solved dots. Bottom: the difference between
the two.](../solver/inner_conv/data/large_d_period.svg)

Contents

- [1. The equations, order by order](#1-the-equations-order-by-order)
- [2. The nearest singular point](#2-the-nearest-singular-point)
- [3. The function](#3-the-function)
- [4. Against the solved points](#4-against-the-solved-points)
- [5. What this does not show](#5-what-this-does-not-show)
- [6. Earlier work](#6-earlier-work)
- [7. Commands](#7-commands)

## 1. The equations, order by order

The unknowns are the two field functions Y and Z, the metric functions E and c, and the frequency ω = 2π/Δ, in the
variables of [`conv_v.py`](../solver/inner_conv/conv_v.py): u = x²/(D − 2) and v = u/(u + a). With δ = u d/du and
e₁ = e/(1 − e) the equations are

```math
\begin{aligned}
(1 + 2\delta + \omega\partial_\theta) Y &= c\,(Z + e[(1 + 2\delta) Z + u E Z]),\\
(2 + 2\delta + \omega\partial_\theta) Z &= c\,(2(1 - v)^2 Y_v/a + E Y),\\
E + 2 e_1 (1 + \delta) E &= Q/2 + e_1 u E\,(Q/2 - E), \qquad Q = Y^2 + e\,u Z^2,\\
2 (1 - v)^2 c_v &= a\,c\,E, \qquad c(0) = 1.
\end{aligned}
```

They are polynomial in e and e₁, so every unknown is expanded as X = X₀ + X₁e + X₂e² + …. X₀ is the solution at D = ∞.
Order j then reads L X_j = −(terms of the lower orders), with one linear operator L, the derivative of the equations at
D = ∞. Its right side is known when the lower orders are. L is factored once in float64, and each order is refined with
residuals in 600-bit arithmetic (python-flint) until the step stops shrinking.

[large_d_series.csv](../solver/inner_conv/data/large_d_series.csv) holds the coefficients w_j of ω(e) = Σ w_j eʲ.

| solution | orders | harmonics, powers | w₀ | w₁ | second truncation agrees to |
|---|---|---|---|---|---|
| 1 | 0 to 60 | 45, 200 | 3.822135904958 | −24.12306260201 | 4×10⁻²⁰ at every order |
| 2 | 0 to 45 | 49, 180 | 4.199926222345 | −47.44697722209 | 4×10⁻¹⁸ at every order |
| 3 | 0 to 45 | 49, 180 | 4.535617972171 | −72.75823744323 | 7×10⁻¹⁶ at every order |
| 4 | 0 to 45 | 49, 180 | 4.838377137178 | −99.81115196585 | 1×10⁻¹¹ at every order |
| 5 | 0 to 45 | 49, 180 | 5.115715842551 | −128.43788921886 | 10⁻⁶ to order 40 |
| 6 | 0 to 45 | 49, 180 | 5.372918165891 | −158.51135162359 | 10⁻⁶ to order 30 |
| 7 | 0 to 42 | 57, 205 | 5.613736539418 | −189.93071132962 | 1×10⁻⁷ at every order |

The second truncation is 41 harmonics and 170 powers for solution 1 53 and 190 for solution 7, and 45 and 160 for the
others, each with another a.

`large_d_series.py check` puts X₀ + … + X₅e⁵ into the finite-D equations of `conv_v.py`, an older program, at e = 0.02,
0.01 and 0.005. The residual falls as e^5.69 and e^5.83 for solution 1 and as e^5.69 and e^5.78 for solution 2, where
e⁶ is expected. Without the term 2eδZ (`--mutate=kinetic`) it falls as e^1.10 and e^1.05, and the check fails.

## 2. The nearest singular point

The ratios w_j/w_(j−1) tend to n_s = 1/e_s, the nearest singular point of ω, and their 1/j term gives its exponent.

| solution | n_s = D − 2 | range over 15 fits | exponent | range |
|---|---|---|---|---|
| 1 | −18.2932 | −18.2943 to −18.2930 | 0.497 | 0.495 to 0.514 |
| 2 | −27.618 | −27.642 to −27.614 | 0.490 | 0.472 to 0.678 |
| 3 | −36.29 | −36.41 to −36.26 | 0.60 | 0.46 to 1.29 |
| 4 | −44.55 | −44.78 to −44.52 | 0.58 | 0.47 to 1.66 |
| 5 | −52.52 | −53.22 to −52.41 | 0.49 | 0.20 to 3.26 |
| 6 | −60.34 | −61.48 to −59.91 | 0.49 | −0.38 to 3.39 |
| 7 | −68.05 | −68.74 to −67.47 | 0.53 | −1.42 to 2.56 |

For solution 1 the exponent is that of a square root, so two branches of the solution meet at D = −16.293.
[SECOND_BRANCH.md](SECOND_BRANCH.md) follows both with a solver: the second branch is the other sign of the root, not
solution 2, 3 or 4. Solution 2's
is consistent with one. For solutions 3 to 7 only the position is settled. This sharpens F469, which put solution 1's
singular point between D −16.11 and −15.86 from fits to solved points and left its type open. The plain series
converges only for D − 2 > |n_s|: D > 20.3 for solution 1 and D > 46.6 for solution 4.

## 3. The function

The e-plane, cut along e ≤ −A and e ≥ 1 with A = −1/n_s, is mapped to the unit disc:

```math
t = \sqrt{\frac{e + A}{(1 - e) A}}, \qquad z = \frac{t - 1}{t + 1}, \qquad \omega = \sum_k c_k z^k.
```

e = 0 goes to z = 0, and D = 3 (e = 1) goes to z = 1. The c_k follow from the w_j by algebra. The series in z of N terms
is replaced by five fractions of polynomials (Padé approximants) of degrees N/2 over N/2 − 1 − m, m = 0 to 4. Δ is 2π
over their median. The *spread* is the relative range of ten fractions, these five and the five made from the second
truncation. It is a range over ten choices, not a bound. The five of one truncation are not enough: they miss the errors
of the last coefficients, which the sum magnifies at low D. Summed apart, the two truncations differ by more than the
derived period misses the solved one, for every solution.

N is 60 for solution 1 and 42 for solutions 2 to 4. For solutions 5, 6 and 7 it is 41, 31 and 43, the orders on which
the two truncations agree to 10⁻⁶. This rule was fixed before the comparison below.

## 4. Against the solved points

`large_d_period.py test` compares the function with every solved period of
[solutions_all_D.csv](../hp/data/solutions_all_D.csv) at which the spread is at most 1 %. The relative differences:

| D | solution 1 | solution 2 | solution 3 | solution 4 | solution 5 | solution 6 | solution 7 |
|---|---|---|---|---|---|---|---|
| 3.5 | 5×10⁻⁷ |  |  |  |  |  |  |
| 4 | 4×10⁻⁹ |  |  |  |  |  |  |
| 5 | 3×10⁻¹² | 2×10⁻⁵ |  |  |  |  |  |
| 6 | 8×10⁻¹⁵ | 1×10⁻⁷ | 9×10⁻⁴ | 4×10⁻⁴ |  |  |  |
| 7 | 6×10⁻¹⁷ | 3×10⁻⁹ | 1×10⁻⁵ | 2×10⁻⁶ | 6×10⁻⁵ |  |  |
| 8 | 5×10⁻¹⁹ | 1×10⁻¹⁰ | 1×10⁻⁶ | 2×10⁻⁶ | 6×10⁻⁶ | 7×10⁻⁴ |  |
| 10 | 3×10⁻²² | 3×10⁻¹³ | 2×10⁻⁹ | 2×10⁻⁸ | 1×10⁻⁷ | 4×10⁻⁵ | 7×10⁻⁵ |
| 12 | 7×10⁻²⁵ | 2×10⁻¹⁵ | 2×10⁻¹¹ | 2×10⁻¹⁰ | 4×10⁻⁹ | 4×10⁻⁶ |  |

Solution 3's row 8 is at D 7.9. Above D 16 the
differences are the errors of the stored values.

A row's bar is the spread, plus three times its stored error, plus the rounding of its stored Δ and D.

| solution | from D | solved points | within their bars |
|---|---|---|---|
| 1 | 3.15 | 2537 | 2537 |
| 2 | 4.33125 | 132 | 132 |
| 3 | 6 | 86 | 84 |
| 4 | 5.5 | 89 | 88 |
| 5 | 6.25 | 88 | 88 |
| 6 | 7.4 | 144 | 144 |
| 7 | 9.3 | 58 | 58 |

Three rows disagree and are open. Solution 3 at D 46 and 47 is off by 3×10⁻¹² and 5×10⁻¹², against stored errors of
10⁻¹². Solution 4 at D 20 is off by 1.1×10⁻⁶, against a stored 8×10⁻⁷. There the table holds a second value,
2.702078779315 from the series solver, which meets the function within its own error.

The controls fail: `--mutate=drop` (w₂ set to 0) and `--mutate=swap` (w₄ and w₅ exchanged) put every row outside its
bar, and `--mutate=sing` (the cut moved to a fifth of its place) puts 27 rows outside.

## 5. What this does not show

- That the series converges, or that Δ(D) is analytic for every D > 3. The field has a pole at each D = 1 − 2k tried (k
  = 10 to 20), while the period shows none to 3×10⁻¹⁵ ([SECOND_BRANCH.md](SECOND_BRANCH.md), section 4). The match with
  the solved points is the evidence.
- Anything about D ≤ 3. The cut there is an assumption of the map, and near D = 3 the fractions disagree: solution 1's
  spread passes 1 % below D 3.075.
- A closed form. The w_j are numbers. F282, F288, F462 and F1153 found no closed form for w₀.
- Independence from every other program: the two share the equations of `conv_v.py` and the solutions at D = ∞. The
  solved points come mostly from other programs in other variables.

## 6. Earlier work

[FIRST_ORDER.md](FIRST_ORDER.md) and [SECOND_ORDER.md](SECOND_ORDER.md) derive w₁ and w₂ in a truncation of 1, 3 or 5
harmonics. [FORMULA_FORMS.md](FORMULA_FORMS.md) has the earlier formulas for Δ(D), which are fits to solved points.
Ecker, Ecker and Grumiller (arXiv:2601.14358) expand the solution in 1/(D − 1), with fields in closed form at each
order, and list the convergence of that series as open.

## 7. Commands

From `solver/inner_conv`, with the states at D = ∞ and the runs of the raw folder `I1326-dseries-dh610` of
[choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2) (`RAW` below):

```sh
python3 large_d_series.py check RAW/states/n1.txt                      # PASS, 20 s; --mutate=kinetic: FAIL
python3 large_d_series.py run RAW/states/n1.txt s1C.json --M=45 --J=200 --K=60 --prec=600    # 49 minutes, 3 threads
python3 large_d_period.py table 1:-18.2932:60:RAW/runs/s1C.json:RAW/runs/s1D.json 2:-27.616:42:RAW/runs/s2C.json:RAW/runs/s2D.json 3:-36.265:42:RAW/runs/s3C.json:RAW/runs/s3D.json 4:-44.53:42:RAW/runs/s4C.json:RAW/runs/s4D.json
python3 large_d_period.py point 1                                      # section 2's first row
python3 large_d_period.py value 1 4                                    # 3.44545241506937865614621, spread 3.0e-08
python3 large_d_period.py test --write                                 # section 4; --mutate=drop, swap or sing: FAIL
python3 plot_large_d_period.py                                         # the picture; --check compares it with the stored one
```
