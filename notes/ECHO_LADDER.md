# The ladder of echoing solutions near D 46 (#1326)

**Verdict.** Eleven echoing solutions are solved from D 56 to infinity. The first is Choptuik's critical solution and is
solved from D 3 to 10⁵. The periods of solutions 2 to 11 are known at every D up to infinity, from D 12, 16 and 22 for 2
to 4, from 46 for 5 and 6 and from 56 for 7 to 11, each as one polynomial (section 1.1). Downward, the second is solved
to D 3.00009, with preliminary points to D 3.00005, the third to D 3.0017, the fourth to D 3.15, the fifth to D 6, the
sixth to D 7.4, the seventh to D 9.3, the eighth to D 11.6, the ninth to D 17.7, the tenth to D 18 and the eleventh to D
19.5 ([LOW_D_MATH.md](LOW_D_MATH.md), [THIRD_SOLUTION_LOW.md](THIRD_SOLUTION_LOW.md),
[FOURTH_SOLUTION_LOW.md](FOURTH_SOLUTION_LOW.md), [FOURTH_SOLUTION_RT.md](FOURTH_SOLUTION_RT.md),
[LOW_D.md](../solver/rt/shoot/LOW_D.md)). The fifth's 32-point solves down to D 33.25 stay preliminary
([FIFTH_SOLUTION_LOW.md](FIFTH_SOLUTION_LOW.md)). They differ in echo period Δ, in strength A at the center and in the
size of the third harmonic. Their periods cross each other between D 44 and 93. Solutions 3 to 5 have |F| near the
arithmetic's floor on 32 points, and solution 6 needs 48. Solutions 7 to 11 are solved by another method only, the
series around the center ([CONVERGENT_SERIES.md](CONVERGENT_SERIES.md) section 6), with every harmonic free. At
the lowest D of solutions 5 to 10 a grid on a logarithmic radius replaces it ([LOW_D_MATH.md](LOW_D_MATH.md)), and
solution 4 goes on down in Reiterer and Trubowitz's coordinates ([FOURTH_SOLUTION_RT.md](FOURTH_SOLUTION_RT.md)). Nobody
has shown whether the list ends. *Numerical evidence*, no bound.

![Echo period and strength of the solutions against D](../hp/data/ladder_solutions.svg)

Solution 1 is the known one, and solution 2 is in [SECOND_SOLUTION.md](SECOND_SOLUTION.md). Solutions 3 to 7 are
numbered by their strength A, the first harmonic of p1 at the center times √(D − 2). The echo period Δ is the advance of
the logarithmic time τ after which every field repeats, and h3/A the third harmonic of p1 over the first. Every number
below is in the CSV named beside it unless the text says that no file holds it. The commands are in section 12.

## 1. The solutions

Δ, A and h3/A at D 46 and 74 (`hp/data/ladder_pattern.csv`, from `ladder_solutions.csv`, `delta_all.csv` and
`second_solution_low.csv`). A blank is not solved there or not tabulated. Solution 2 at D 46 is interpolated from D 44,
45, 47, 48 and 50. At D 74 the Δ of solutions 6 to 11 is from section 1.1's polynomials; the series gives A in
another time gauge, so the A of 7 to 11 is left out.

| n | Δ, D 46 | A | h3/A | Δ, D 74 | A | h3/A |
|---|---|---|---|---|---|---|
| 1 | 1.8581 | 3.037 | 0.0880 | 1.7794 | | |
| 2 | 1.8528 | 4.278 | | | | |
| 3 | 1.8610 | 5.269 | 0.1691 | 1.6811 | 4.935 | 0.1410 |
| 4 | 1.8785 | 6.143 | 0.1944 | 1.6573 | 5.703 | 0.1614 |
| 5 | 1.9025 | 6.949 | 0.2147 | 1.6431 | 6.401 | 0.1781 |
| 6 | 1.9322 | 7.704 | 0.2314 | 1.6359 | 7.053 | 0.1922 |
| 7 | | | | 1.6337 | | |
| 8 | | | | 1.6354 | | |
| 9 | | | | 1.6400 | | |
| 10 | | | | 1.6469 | | |
| 11 | | | | 1.6558 | | |

Where each was solved (`hp/data/solutions_all_D.csv`, the rows marked best; `python3 plot_all_solutions.py`):

| n | D solved | points | grid M | grade |
|---|---|---|---|---|
| 1 | 3.00001 to 10⁵ | 2728 | 32 to 512 | solved |
| 2 | 3.00005 to ∞ | 213 | 32 to 192; series, M 33 | 200 solved, 13 preliminary |
| 3 | 3.0017 to ∞ | 158 | 32 to 64; RT, M 64 to 256; series, M 33 to 49 | 146 solved, 12 preliminary |
| 4 | 5 to ∞ | 98 | 32, 48; series, M 33 to 57; log radius, M 57 to 189 | 93 solved, 5 preliminary |
| 5 | 6.25 to ∞ | 109 | 32; series, M 33 to 65; log radius, M 81 to 189 | 89 solved, 20 preliminary, 18 of these on 32 points |
| 6 | 7.4 to ∞ | 153 | 32, 48; series, M 41 to 65; log radius, M 81 to 181 | 145 solved, 8 preliminary |
| 7 | 9.3 to ∞ | 59 | series, M 41 to 73; log radius, M 81 to 137 | solved |
| 8 | 11.6 to ∞ | 44 | series, M 41 to 73; log radius, M 81 to 169 | solved |
| 9 | 17.7 to ∞ | 35 | series, M 41 to 81; log radius, M 97 to 145 | solved |
| 10 | 18 to ∞ | 44 | series, M 41 to 89; log radius, M 113 to 153 | solved |
| 11 | 19.5 to ∞ | 46 | series, M 41 to 89; log radius, M 113 to 153 | 45 solved, 1 preliminary |

Preliminary means fewer than 48 points for solutions 5 and 6, a row 10⁻⁶ or more from its solution's polynomial, a
series solve without a second number of harmonics, and for solution 1 an RT row whose constraint is above 10⁻⁴ or a row
of the old walk near D 3.005, which RT finds off by up to 1.2×10⁻¹⁰. `solutions_by_method.csv` has the same points with
one column per method and the published values. At D = ∞ the same solutions are zeros of the selection rule (section 6).
A row's error is the last change of Δ when two more harmonics at the center are freed (`last_step` in
`ladder_pattern.csv`), an estimate and no bound. At D 46 it is 3×10⁻¹⁵ for solution 1 (its `delta_error`), 3×10⁻⁸ for 4,
1×10⁻⁶ for 5 and 7×10⁻⁶ for 6.

### 1.1 One polynomial for every D

`python3 hp/delta_nodes.py SOL D` prints the period of solution 2 (D ≥ 12), 3 (D ≥ 16), 4 (D ≥ 22), 5 or 6 (D ≥ 46), or
7 to 11 (D ≥ 56) at any D up to infinity. It is the polynomial in x = 1/(D − 2) through 20 solves of the series around
the center (12 for solutions 5 and 7 to 11) at Chebyshev points in x (`hp/data/all_D_nodes.csv`; solution 6:
[SIX_ALL_D.md](SIX_ALL_D.md), solutions 10 and 11: [TEN_ALL_D.md](TEN_ALL_D.md)). Every harmonic is free in these
solves. *Numerical evidence.*

| solution | solves not used, largest miss | grid solves that count, largest miss |
|---|---|---|
| 2 | 1.7×10⁻¹² (D 16, 50, 300) | 4.8×10⁻¹¹ at D 36 |
| 3 | 1.3×10⁻¹² (D 50, 300) | 8.4×10⁻⁷ at D 16.5 |
| 4 | 2.2×10⁻¹¹ (D 50, 63, 68, 74, 300) | 3.5×10⁻⁸ at D 45 |
| 5 | 3.5×10⁻¹¹ (D 50, 300, 732, 1626, 6454) | 1.4×10⁻⁹ at D 74 |
| 6 | 3.7×10⁻¹⁴ (D 50 to 300, six points) | 9.7×10⁻⁷ at D 65.1 |
| 7 | 9.2×10⁻¹⁰ (D 74, 300, 4395) | none |
| 8 | 6.8×10⁻¹¹ (D 60, 100, 300) | none |
| 9 | 1.3×10⁻¹⁰ (D 60, 100, 300) | none |
| 10 | 3.7×10⁻¹⁰ (D 60, 74, 100, 300) | none |
| 11 | 5.7×10⁻⁹ (D 60, 74, 100, 300) | none |

The nodes of solution 7 below D 61 have 49 harmonics and the others 41. From 41 to 49 its Δ moves by 1.8×10⁻⁸ at D 56
and 1.0×10⁻⁸ at D 60.7. From 33 to 41 it moves by up to 4.1×10⁻⁷, at D 67.3. Each of the twelve nodes left out is met by
the other eleven to 1.2×10⁻⁸ or better.

Below these ranges there are single solves of the same series (`hp/data/points_series_low.csv`,
`points_series_s3low.csv`, `points_series_s4low.csv`, `points_series_s5low.csv` and the rows of kind `low` in
`solver/inner_conv/data/nodes_*.csv`). The lowest, each with an error below 10⁻⁶, are:

| solution | D | Δ |
|---|---|---|
| 4 | 5 | 11.169551 |
| 5 | 6.25 | 9.818631 |
| 6 | 7.4 | 8.874015 |
| 7 | 9.3 | 7.260914 |
| 8 | 11.6 | 6.030010 |
| 9 | 17.7 | 4.092044 |
| 10 | 18 | 4.254072 |
| 11 | 19.5 | 4.130559 |

Solution 3 goes on with the shooting solver of RT's equations from a converted series state
([LOW_D.md](../solver/rt/shoot/LOW_D.md), `hp/data/points_rt_third.csv`). Where the two methods meet, D 9.1 to 7.6, they
agree to 2×10⁻⁹. Its period has a maximum of 14.97754 at D 3.0675 (preliminary, ± 3×10⁻⁵ over the fits), as those of
solutions 1 and 2 have maxima near D 3.

The J step of solution 5's series below D 12 falls geometrically with J, by one e-fold in J 46 (D 11, M 57, J 1590 to
1935), 63 and 60 (D 10.5), 73 (D 10); at D 9.5 (M 65, J 3100 to 3570) it is 6.9×10⁻¹⁰ per unit of J, and no second
window measures its rate (`solver/inner_conv/j_rate.py` on the walks of raw `I1326-s5low-dh610`; `--selftest
--mutate=sign` exits 1).

On the nodes, from 33 to 41 harmonics Δ moves by at most 4×10⁻¹¹ for solution 3 and 8×10⁻⁹ for solution 4, both at
the lowest D; from 41 to 49 at D 22 by 2.5×10⁻¹² (`hp/data/all_D_msteps.csv`).

**Correction.** Eight grid rows of solution 4 in `ladder_solutions.csv`, at D 54, 58, 63, 68, 82, 92, 105 and 120, were
graded solved with errors near 10⁻¹⁴. They miss the polynomial by 6.3×10⁻⁵ (D 54) down to 1.4×10⁻⁶ (D 120). Their
harmonics above the 5th to 7th were tied to ratios that are not this solution's own, and the residual does not see that.
`solutions_all_D.csv` now grades them preliminary, gives each its distance from the polynomial as its error, and marks
the polynomial's value as best there. A solve counts only when freeing more harmonics leaves Δ where it is.

The same test moved 56 rows of solutions 5 and 6 to preliminary. The 28 rows with 32 points miss by up to 1.7×10⁻⁴
(solution 5, D 212) and 1.6×10⁻³ (solution 6, D 47). The 28 rows of solution 6 with 48 points, D 62.4 to 71.8, miss by
1.0×10⁻⁶ to 2.0×10⁻⁶.

## 2. How each is found

- **Solution 1** is Choptuik's. **Solution 2** was started at D 1291 from the D = ∞ data at the second zero of the
  selection rule and walked down in D. **Solution 3** is the solution at the M = 7 rule's zero Z1
  (`hp/third_solution_csv.py`).
- **Solutions 4 to 7** have no D = ∞ start. At one D, every unknown of solution n is close to a polynomial in 1/(n + 1),
  and so are the ratios of neighboring harmonics. The polynomial through the solved n starts the next one
  (`hp/ladder_start.py index`). A solved solution, left out and predicted from its five nearest others, must come back
  within 10⁻² or the state or the number is wrong.
- **The solve.** At large D the equations hardly feel kf + 1 directions: their singular values are down to 10⁻²⁸.
  Newton's method falls onto a surface of near-solutions and moves along it by steps of noise. `hp/ladder_reduce.py`
  first solves with those directions held, then finds the few numbers along them for which the last kf + 1 equations
  hold too (a Lyapunov–Schmidt reduction). It frees the harmonics of p1 in stages, two at a time, and walks in D by the
  polynomial in 1/(D − 2) through the nearest solved states.
- **The held harmonics** follow the last free one: each is tied to the one below, by a table of quotients. Held at fixed
    values they put Δ 10⁻⁴ off at D 51.
- **Solutions 4 and 5 at large D.** The walks of solution 4 (D 140 to 1291) and solution 5 (D 92 to 200) behind
  `hp/data/ladder_high_D.csv` are reported in [REPORT_1326hi.md](REPORT_1326hi.md). Their D = ∞ estimates (solution 4:
  Δ 1.2986141345, a spread over K of 2.15×10⁻⁷) miss the bar of their left-out test, 1.73×10⁻⁹ against 10⁻⁹, so they are
  estimates, not limits. The scripts, `ladder_high_*.py`, are on branch `wip/i1326-highladder`.
- **The recipe near D 45** (no file holds these runs): first grid node at x = 0.15, center series of 260 terms, horizon
  series of 500 terms, Möbius horizon variable with parameter 0, tails tied to the solution's own quotients.

## 3. How a solution is accepted

1. **|F| at the arithmetic's floor.** The residual is in quad-double and the Jacobian in double-double. The largest |F|
   among the best rows of `ladder_solutions.csv` is 3.3×10⁻²⁸ for solution 1, 7.5×10⁻²¹ for 2 (D 48), 8.5×10⁻²⁷ for 3,
   6.0×10⁻²⁹ for 4, 6.9×10⁻³⁰ for 5, 7.6×10⁻³⁰ for 6 and 6.6×10⁻³⁷ for 7. 49 of the 65 best rows are at 10⁻³¹ or below.
   `delta_error` is |F| times the gain of Δ, a worst case that is large at large D, and not the error.
2. **The tail on its own quotients.** The held harmonics follow quotients read from the solution itself. The rows of the
   earlier stages (`ladder_solutions.csv`) and the own-tail solves (`solutions_newest.csv`) differ by up to 3×10⁻⁷ for
   solution 3 (D 63 and 68), 3.9×10⁻⁷ for 5 (D 46, both on 32 points), 7×10⁻⁵ for 4 (D 50) and 2.0×10⁻⁴ for 7 (D 74):
   `hp/data/ladder_compare.csv`. Solution 7 at D 74 has two stages, and the step of the second, −3.9×10⁻⁶, did not
   foretell the 2.0×10⁻⁴. Solution 5 at D 46 frees harmonics 11 to 19 with steps of +2.0×10⁻⁷, −1.4×10⁻⁷, −1.4×10⁻⁷,
   +2.8×10⁻⁷ and +1.0×10⁻⁶: they do not shrink.
3. **A restart from a perturbed state.** `ladder_reduce.py --shift` moves the start along every weak direction (the
   columns of V), and a solved state must come back to its own Δ (`--ref`).
4. **Two grids.** Rows at 48 or 64 points beside the 32-point ones, from `ladder_compare.csv`:

| solution | D | M 32, stage | Δ at M 32 | Δ at the finer grid | difference |
|---|---|---|---|---|---|
| 6 | 50 | 7 | 1.868303 | 1.867554 (M 64) | +7.5×10⁻⁴ |
| 6 | 59 | 7 | 1.757390 | 1.757625 (M 48) | −2.3×10⁻⁴ |
| 6 | 63 | 7 | 1.719159 | 1.719282 (M 48) | −1.2×10⁻⁴ |

At D 46, with each state's tail tied to its own quotients (raw `I1326-owntails-fleet/records.csv`):

| solution | Δ at M 32 | Δ at M 48 | difference |
|---|---|---|---|
| 3 | 1.860955037192 | 1.860955037191 | +1.0×10⁻¹² |
| 4 | 1.878499439107 | 1.878499468593 | −2.9×10⁻⁸ |
| 5 | 1.902515223462 | 1.902511965877 | +3.3×10⁻⁶ |
| 6 | 1.932185032681 | 1.931095822690 | +1.1×10⁻³ |

Each solution loses two to five more digits on 32 points than the one before it. So `solutions_newest.csv` marks the
32-point rows of 5 and 6 preliminary, and its error column has this difference for the 32-point rows from D 45 to 51.

Solution 6 is not resolved on 32 points: its Δ moves by 1.2×10⁻⁴ to 7.5×10⁻⁴ at 48 and 64. With each state's tail tied
to its own quotients it moves by −8.8×10⁻⁴ at D 50 and +2.6×10⁻⁴ at D 59, and from 48 to 64 points by 2.0×10⁻⁸ at D 50
(`hp/data/ladder_8up_grid.csv`). On 48 points it is solved from D 59 to 71.84, there with Δ = 1.650198056153
(`hp/data/ladder_8up_march.csv`). Extrapolated to D 74 it is 1.6359223 ± 7×10⁻⁸ (`ladder_8up_march74.py`; the spread
over the degree of the polynomial). Solution 5 at D 74 moves by 9.0×10⁻⁸ from 32 to 48 points. Solution 7 has no second
grid: two walks and two direct starts on 48 points at D 66 and 74 did not converge. The series shows that 32 points do
not resolve it: Δ is 1.697945 at D 66 and 1.633741 at D 74, against 1.690058 and 1.632483 on 32 points. Those rows are
graded "not resolved" and are not drawn. At 48 points Newton's method meets two roots that almost coincide, along a
direction in the highest harmonics near the horizon, for solutions 3, 5, 6 and 7 alike. A restart from a perturbed state
is not quoted: it needs the raw states.

## 4. Tests that could have failed

| test | what it asks | result |
|---|---|---|
| null | the ladder solver on the first solution gives `delta_all.csv`'s Δ | yes: 2.2×10⁻¹⁶ at D 46 and 9.8×10⁻¹⁵ at D 52, inside the rows' `delta_error` of 2.8×10⁻¹⁵ and 5.6×10⁻¹⁴ |
| smooth in D | each interior D, left out, comes back from its four nearest | solution 3 yes (6.5×10⁻⁷); 5 from D 48 up (3.5×10⁻⁷ there, 5×10⁻⁸ above), not at D 46 and 47 (1.7×10⁻⁶, 1.1×10⁻⁶); 4, 6, 7 no (6.4×10⁻⁵, 1.7×10⁻⁴, 6.9×10⁻⁵) |
| grid | M 32 against 48 and 64 | at D 46 solutions 3 and 4 pass (1.0×10⁻¹², 2.9×10⁻⁸); 5 and 6 fail (3.3×10⁻⁶, 1.1×10⁻³) |
| prediction | solution n, left out, predicted from the three or four below it | misses by 0.015 to 0.11 in A (all low) and 10⁻⁴ to 7×10⁻³ in Δ (section 7) |
| planted | the same code on cubics in 1/(n + 1) | recovers them to 4×10⁻¹² |

- **Null** is `ladder_pattern.py null` (`hp/data/ladder_null.csv`); the ladder's values moved by 10⁻⁹ (`--mutate=shift`)
  exit 1. **Smooth in D** is `smooth` (`ladder_smooth.csv`); a bump of 10⁻³ planted in solution 3 at D 54
  (`--mutate=bump`) exits 1. The misfits of solutions 4, 6 and 7 change sign from row to row, as they do when
  neighboring rows are on different truncations (stage 5 at D 50 and 54, stage 23 at D 46 and 47). **Prediction** and
  **planted** are the script's checks and `--selftest`; with the numbers 5 and 6 exchanged (`--mutate=order`) the misfit
  is 2.2 and it exits 1.
- **The two forms.** Solution 1 in Choptuik's form and in Gundlach's form agree to 4.5×10⁻¹⁶ at D 74, 2.2×10⁻¹³ at
  D 100 and 1.6×10⁻¹² at D 200 (`hp/data/solutions_by_method.csv`). Choptuik's form loses its digits past D 245.64.
- **The limit.** The second solution's amplitude and period at D = ∞, read from its finite-D solves alone, agree with
  the selection rule's second zero ([SECOND_SOLUTION.md](SECOND_SOLUTION.md) section 2).

## 5. The crossings in Δ between D 44 and 93

Where the echo periods of two solutions are equal (`python3 delta_nodes.py --cross`, from the polynomials of section 1.1
and solution 1's stored solves):

| | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 44.421 | 46.490 | 48.570 | 50.593 | 52.542 | 54.419 | 56.226 | 57.971 | 59.659 | 61.294 |
| 2 |  | 49.175 | 51.560 | 53.843 | 56.024 | 58.110 | 60.111 | 62.036 | 63.894 | 65.690 |
| 3 |  | | 54.538 | 57.031 | 59.402 | 61.662 | 63.825 | 65.903 | 67.904 | 69.838 |
| 4 |  | | | 60.043 | 62.578 | 64.991 | 67.296 | 69.508 | 71.636 | 73.692 |
| 5 |  | | | | 65.564 | 68.113 | 70.547 | 72.879 | 75.123 | 77.288 |
| 6 |  | | | | | 71.057 | 73.609 | 76.052 | 78.402 | 80.668 |
| 7 |  | | | | | | 76.510 | 79.057 | 81.505 | 83.865 |
| 8 |  | | | | | | | 81.918 | 84.459 | 86.907 |
| 9 |  | | | | | | | | 87.283 | 89.815 |
| 10 |  | | | | | | | | | 92.606 |

The grid solves of `ladder_solutions.csv` give the same D to 0.07 for solutions 1 to 6
(`python3 ladder_table.py cross`). Their rows of the fourth and sixth are the ones that section 1.1 grades preliminary,
and their few rows of the seventh do not resolve it. Along the first solution Δ at the crossings with 2 to 6 is 1.8653,
1.8559, 1.8472, 1.8394 and 1.8325. Solution 7 crosses the first below D 56, where its polynomial ends; that D is from
its solves at D 34 to 100, and 6 to 9 of them give the same five digits. At D 45 the order from the longest period down
is 6, 5, 4, 3, 1, 2, and at D 74 it is 1, 2, 3, 4, 11, 10, 5, 9, 6, 8, 7.

Only Δ agrees at a crossing: at the first, the second solution's A is 4.31 (D 44) and the first's 3.04 (D 46). No stored
branch left the first solution for another one: [LARGE_D_WALL.md](LARGE_D_WALL.md), "Were the walls other solutions?".

## 6. At D = ∞

The solutions are zeros of the selection rule in (A, ω/ω∞), with ω/ω∞ the ratio of the first solution's period to
theirs. A at D = ∞ is the strength at the zero, and A at finite D (above) tends to it for the second solution.

| n | A | ω/ω∞ | Δ at D = ∞ | source |
|---|---|---|---|---|
| 1 | 2.7192 | 1.0000 | 1.643893745125 | M = 7 zero (`plot_search_map.py`); Δ certified in a ball ([A_all.md](../proof/A_all.md)) |
| 2 | 3.6685 | 1.0988 | 1.496022781008 | M = 7 zero; Δ ± 5.2×10⁻¹⁶ in a ball, one program ([A_all_second.md](../proof/A_all_second.md) §12) |
| 3 | 4.3652 | 1.1867 | 1.385298614959 | convergent series, M 21 |
| 4 | 4.9397 | 1.2659 | 1.298614155639 | convergent series, M 21 |
| 5 | 5.4394 | 1.3384 | 1.228212343437 | convergent series, M 25 |
| 6 | 5.887 | 1.4056 | 1.16953 | convergent series, M 17, one size |
| 7 | 6.296 | 1.4686 | 1.11937 | convergent series, M 17, one size |

Rows 3 to 5 are `solver/inner_conv/data/conv_ladder.csv` (`solver/inner_conv/conv_ladder.py`), rows 6 and 7 the last
lines of `conv_walk_sol6_M17_J130.csv` and `conv_walk_sol7_M17_J130.csv` beside it. Solution 4's Δ moves by 8.7×10⁻⁶
with M and solution 5's by 1.9×10⁻⁶, and the full solves' limits they are compared with come from a task brief and no
stored file. The certified balls hold one zero each and say nothing about zeros outside them.

## 7. The pattern in the amplitudes, and the next solution

A grows with n and its increments shrink slowly. Δ at D 74 falls to solution 7 and rises again to 8
and 9. A is from `ladder_pattern.csv`, and Δ from section 1.1's polynomials:

| n | A at D 74 | change | Δ at D 74 | change | A at D 46 | change |
|---|---|---|---|---|---|---|
| 3 | 4.9346 | | 1.681137 | | 5.2686 | 0.9906 |
| 4 | 5.7027 | 0.7682 | 1.657256 | −0.023881 | 6.1428 | 0.8742 |
| 5 | 6.4011 | 0.6984 | 1.643144 | −0.014112 | 6.9488 | 0.8061 |
| 6 | 7.0526 | 0.6515 | 1.635920 | −0.007224 | 7.7035 | 0.7547 |
| 7 | 7.6629 (32 points) | 0.6103 | 1.633741 | −0.002180 | | |
| 8 | | | 1.635375 | +0.001635 | | |
| 9 | | | 1.639970 | +0.004595 | | |

The changes of A shrink by 0.91, 0.93 and 0.94 at D 74. Those of Δ grow by 0.0098, 0.0069, 0.0050, 0.0038 and 0.0030, a
smooth run that solutions 7 to 9 were not fitted to. At D 46 Δ rises with n, past the crossings. At D = ∞ the changes of
A are 0.949, 0.697, 0.575, 0.500, 0.448 and 0.409 (section 6).

**The forecast**, made before solution 8 was solved and from the 32-point rows of 6 and 7. A polynomial in 1/(n + 1)
through the last k solutions, evaluated at the next n, for k = 3, 4 and 5:

| next | quantity | k = 3 | k = 4 | k = 5 |
|---|---|---|---|---|
| 8 at D 74 | Δ | 1.63042 | 1.63047 | 1.63026 |
| 8 at D 74 | A | 8.210 | 8.226 | 8.231 |
| 8 at D 74 | h3/A | 0.2143 | 0.2143 | 0.2143 |
| 7 at D 46 | Δ | 1.9613 | 1.9638 | 1.9648 |
| 7 at D 46 | A | 8.367 | 8.394 | 8.403 |

The spread over k is a spread over fit choices, not a bound. Left out and predicted one step out, solution 7 at D 74
came back at A 7.625 (k = 3) and 7.648 (k = 4) against 7.663, and at Δ 1.632175 and 1.632948 against 1.632283 (this uses
the stage-7 row). Solution 6 at D 46, predicted from 3 to 5, came back at A 7.634 and 7.668 against 7.704. Every check
of A came out low, by 0.015 to 0.11, so an eighth solution may sit a little above 8.2 at D 74. The forecast gives a
start for a search, with A to about 1% and Δ to 10⁻⁴ to 2×10⁻³ at D 74 (4×10⁻³ to 7×10⁻³ at D 46), and it is not a
result. **Its score:** Δ of solution 8 at D 74 is 1.63539, so the forecast was 5×10⁻³ low, more than the spread over k.
The 32-point value of solution 7 it rests on is 1.5×10⁻³ low.

## 8. Growing modes

| solution | growing modes besides the gauge modes | where, and how |
|---|---|---|
| 1 | one | every D counted (README, "The echo") |
| 2 | three: at D = ∞ and D 55 a real rate and a complex pair, at D 4.13125, 8 and 12 three real rates | the low D with the RT solver, 4.13125 and 8 by a count, 12 found ([SECOND_SOLUTION.md](SECOND_SOLUTION.md) 7, [RT_FORMULATION.md](RT_FORMULATION.md) 17); D 55 and 65 by a count of det M's zeros (1.95126 and 2.23685 ± 0.76369i at D 55); at D = ∞, M = 3: 1.978 and 2.438 ± 1.175i, and the pair at M = 7: 2.2101 ± 1.1835i |
| 3 | five | at D = ∞, seven roots less the two gauge ones, in double-double on three blocks ([A_all_modes_second.md](../proof/A_all_modes_second.md)); at D 4 five real ones found, complex ones not searched ([SECOND_SOLUTION.md](SECOND_SOLUTION.md) 7) |
| 4 | seven | at D = ∞, by two programs ([A_all_modes_second.md](../proof/A_all_modes_second.md)); at D 4 exactly seven at λ 0.21 to 5.0, all real, by a count; below 0.21 not settled ([SECOND_SOLUTION.md](SECOND_SOLUTION.md) 7) |
| 5 | nine | at D = ∞, by two programs ([A_all_modes_second.md](../proof/A_all_modes_second.md)) |
| 6 | eleven | at D = ∞, by two programs ([MODES_6_7.md](MODES_6_7.md)) |
| 7 | thirteen | at D = ∞, by two programs, one of them at one size ([MODES_6_7.md](MODES_6_7.md)) |
| 8, 9, 10 | fifteen, seventeen, nineteen | at D = ∞, by two programs on the same states ([MODES_6_7.md](MODES_6_7.md)) |
| 11 | twenty-one | at D = ∞, by one program ([MODES_6_7.md](MODES_6_7.md)) |

So solution n has 2n − 1 growing modes at D = ∞ for n = 1 to 11. For every n this is a *conjecture*. Sources:
SECOND_SOLUTION.md sections 3 and 5, and [GAMMA.md](../GAMMA.md), "The count at the second zero". With three growing
modes the second solution should not be the threshold of a one-parameter family.

## 9. Two traps near D 45

No file of the repository holds the runs these numbers come from.

- **The series around the center** converges only up to the nearest singularity, and that radius shrinks as D falls and
  as A grows. For solution 6 at D 55 the first grid node, x = 0.3, sits at 0.98 of it. The error then appears suddenly,
  1.7×10⁻¹² for solution 5 at D 49 and 6×10⁻⁷ at D 48. More terms move the wall by one or two D only, and the residual
  does not show it, because it uses the same truncated series. The cure is a node at x = 0.15
  (`form_s.py regrid --x 0.15 --kc 260`): solution 5 at D 49 then gives the same Δ to 2×10⁻¹², and a step takes 5 s in
  place of 136 s. `ladder_reduce.py` says the same: 220 terms put solution 5's Δ 7×10⁻⁵ off at D 51.
- **A finer grid with the wrong horizon variable.** At M = 48 the Möbius horizon variable with parameter 8 makes a good
  state's residual 2.9 with 400 terms of the horizon series, 33 with 600 and 7×10³ with 900. With parameter 0 or 4 it is
  3×10⁻¹⁰. At M = 32 parameters 4 and 8 agree. So the finer grids use 0 or 4.

## 10. Where nothing was found, and what the literature says

[OTHER_ZEROS.md](OTHER_ZEROS.md) searched eleven areas of the leading-order problem at D = ∞ for zeros off the ladder.
None is confirmed. 85.7% of their area has winding 0, and 14.3% is not resolved, all of it at A above 6.01 or ω/ω∞ below
1.1. `hp/data/search_map.svg` draws them (`hp/plot_search_map.py`), over the 344 cells with a computed point of earlier
counts, where a point alone excludes nothing. Below solution 1 (A 0.3 to 2.9, ω/ω∞ 0.3 to 1.1) a closed count at three
harmonics finds only solution 1, with edge cells open (five besides solution 1's; `plot_search_map.py`, `BOXES`).

Gundlach (Phys. Rev. D 55, 695) says of the solution he constructed numerically: "Locally it is unique" (section 2.3),
and in the conclusions "the unique solution of the resulting eigenvalue problem". He counts free data against boundary
conditions and expects "at most a discrete set of solutions". Ecker, Ecker, Grumiller and Jechtl (arXiv:2602.10185)
write: "In practice, only a single such solution exists" (section 2), and their method "assumes such a critical solution
exists (and is unique)" (section 1). Both found one solution by a relaxation or a Newton step from a start near the
known one, and neither reports a search for another. These quotations are from
[SELECTION_PRIOR.md](SELECTION_PRIOR.md), section 6.

## 11. What is open

- **Solutions 7 to 11** are solved by the series only at finite D. No full solve on a grid confirms them: 7 needs more
  than 32 points, and 8 to 11 have not been tried from the series' fields. The solver in pieces
  (`hp/data/solutions_all_D.csv`, method pieces) reaches 7 at D 9.3 and 11 at D 19.5, and agrees with the series
  where both solve for 4 and 6 only (F1179).
- **Whether the list ends** is not known, nor whether solutions exist off the ladder (section 10), nor the modes of
  solutions 11 and up (section 8).
- **Below D 46** the third is solved to D 3.0017, the fourth to D 3.15, the fifth to D 6, the sixth to D 7.4, the
  seventh to D 9.3, the eighth to D 11.6, the ninth to D 17.7, the tenth to D 18 and the eleventh to D 19.5. So whether
  solutions 4 to 11 reach D = 3 as the first and second do is not known.

## 12. Commands

From `hp/`. RAW is a clone of the raw-data repository, `git clone https://github.com/nmoinvaz/choptuik-large-d-raw`.

```
python3 ladder_table.py write RAW/I1326-ladder -o data/ladder_solutions.csv
python3 ladder_table.py cross [--mutate=swap]          # crossings; swap exits 1
python3 ladder_pattern.py                              # data/ladder_pattern.csv; smooth, null, compare write theirs
python3 ladder_pattern.py smooth --mutate=bump         # exits 1; null --mutate=shift: 1; --selftest --mutate=order: 1
python3 plot_all_solutions.py table                    # data/solutions_all_D.csv
```
