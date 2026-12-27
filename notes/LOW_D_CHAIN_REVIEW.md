# LOW_D_CHAIN_REVIEW: an independent review of log_chain.py and its rows (#1326)

Reviews [LOW_D_MATH.md](LOW_D_MATH.md) ("Rounding at the light cone", "The radius in pieces"), 2026-12-27. Script:
[`review_log_chain.py`](../solver/inner_conv/review_log_chain.py), on the first review's `review_log_colloc.py`
(imported unchanged). Tables: `solver/inner_conv/data/review_log_chain_*.csv`. *Numerical evidence*.

**Verdict.** One of the five periods is wrong, four hold to their stated errors. **Wrong:** solution 6 at D 12 is
3.04e-8 above its limit in M, twice its stated error (section 5). **Unproven:** the D 6 error, and that a step of 1e-14
proves convergence along the weak directions (sections 4, 6). **Wording:** `error` is the larger last step, not a bound.
Points made with these settings may enter the table only under the rule of section 6 (a step in M into the row and one
beyond it).

| solution, D | period | stated | what I found | verdict |
|---|---|---|---|---|
| 4, 6.6 | 7.481069794262 | 4.7e-7 | M 89, same layout: +2.3e-8; the last two M steps have ratio 0.05 | right, 20 times slack |
| 4, 6 | 8.5701191627513 | 5.0e-8 | M 85, 101, 109 fit a ratio 0.12, tail 7e-9; no M 117 (needs 7 GB) | right if the fit holds: unproven |
| 6, 12 | 4.8391788740539 | 1.5e-8 | M 73 -3.05e-8, M 81 -3.04e-8 (3x32+64 and 3x36+72) | **wrong**: +3.04e-8, 2.0 times |
| 6, 9.4 | 6.4014674182060 | 9.5e-8 | M 105 (26-layout) +2.9e-8 after -9.5e-8; layout 26 to 28 +2.5e-8: row about 2e-8 low | right, 4 times slack |
| 7, 14.75 | 4.2830616633117 | 5.3e-9 | M 89 -4.3e-12; 3x36+72 +2e-13; gam x 1.01 +2.2e-12; series +1.5e-9 | right, 1000 times slack |

## 1. Forecast (forecast.md, written first)

Right: the quad-double radial tables are the weakest (5e-50), and D 12 is the thinnest row (the step in M is missing
there). Wrong: `k` is float64, not double-double, and the tables move the period by 1e-17, not 1e-9.

## 2. The cut (`cut`, steps 2 and 3; exit 0 on 6 and 7)

With $`A_\pm = Y \pm \sqrt{eu}\,Z`$ the equations read
$`2(1 \mp c/x)\,\delta A_\pm + w\,\partial_\theta A_\pm = \dots`$, so $`R_1 + kR_2`$ ($`k = \sqrt{eu}`$) is the slower
characteristic's equation and $`R_1 - kR_2`$ the other. At a shared point the program imposes the slow one with the
outer piece's derivatives and the fast one with the inner piece's. Not imposed: the slow one from inside and the fast
one from outside. In from inside: Y, Z, F and ln c (4K + 2G numbers); from outside: the 2K slow rows. Unknowns and rows
are both 4K(N + 1) + 2K + 2, a shared point counting once (4K unknowns, 4K rows), as in the code.

The two rows equal the imposed ones up to the jump of the derivative of Y and Z, read from each piece's own series, off
the lattice in angle, at the cuts and 1e-5 to 1e-2 of a piece from them on both sides (`review_log_chain_cut.csv`):

| state (stored) | jump dY/dx, dZ/dx | rows not imposed | in-band residual, all pieces | momentum constraint |
|---|---|---|---|---|
| 6, D 12, M 65 / 7, D 14.75, M 81 / 6, D 9.4, M 97 | 5e-13 / 7e-13 / 1e-13 | 8e-10 / 7e-13 / 3e-11 | 2e-12 / 3e-12 / 1e-13 | 8e-11 / 3e-13 / 3e-12 |
| 4, D 6.6, M 81 / D 6, M 109 (the rows) | 1.0e-8 / 4.6e-9 | 4e-8 / 3e-9 | 2e-11 / 2e-12 | 2e-9 / 9e-11 |

The jumps at solution 4 (1e-8, 5e-9) and 3 (1e-7) fail my tolerance of 1e-11 (`cut` exits 1 on them): they are in the
size of the layout steps (2.7e-9), so they show radial truncation, not a wrong rule. Solutions 6 and 7 have none. Not
imposed rows are as large as the imposed ones (out-of-band harmonics).

## 3. The tables (`tables`, step 4) at D 12, 3x32+64, as `solve` builds them

| table | in | largest error | effect on the period |
|---|---|---|---|
| radial: points, δ, d/dU, ∫, β, β′, at the cone | quad-double, from a 50-digit cache | 1e-51 to 7.7e-50 | +1.2e-15 (none) |
| angle: B, Bt, C, Ct, P, PC, FC, FS; e, e1; D - 2 | quad-double, 75 digits | 1.6e-65; 0 | below 1e-33 |
| the same, in the factors | double-double | 4e-33 (P 1.7e-32) | none: the factors only precondition |
| k at the cuts (3 matrices) | float64, then promoted | 7e-16 to 1e-15 | a constant of the system |
| gam (67 numbers) | float64 | the map | a constant of the system |
| D, u0, uend, cut | decimal strings, mpf | exact | none |

`cheb(N)` is cached by the double-double object, built first at 50 digits, and the quad-double one reuses it. Gain: a
random relative error of 1e-40 in all radial matrices gives +1.329e-8 (1.3e32 per unit); 1e-50 gives +1.2e-15, the same
as 75-digit tables. So the cache is harmless by 9 orders at solution 6, D 12. At solutions 9 to 11, not tested here, it
was not: it moved solution 11 by 5.3e-4 ([LOW_D_MATH.md](LOW_D_MATH.md), the paragraph on tables of 50 digits), and it
is mended. In double-double they would cost about 1. `k` and `gam` are the same float64 number in matrix and residual:
harmless as grids, yet they set the discrete solution: k times 1.001 moves the period by +3.6e-14, gam times 1.001 by
-4.5e-10, and the gam of another start (1.6e-5 off) by +1.2e-8 at M 65 (section 5).

## 4. The residual in 64 digits (`resid64`, step 5) and the elimination (`elim`, step 6)

My own residual (mpmath at 80 digits, own tables, F by collocation on each piece, g by its matrix, the four equations
from the docstring, mixed with the program's k) equals the program's quad-double one at the stored state:

| state | rows: first / second / cone | step from the program's f: period | from mine | rows' gain at the cone, per unit |
|---|---|---|---|---|
| 6, D 12 | 2.5e-48 / 1.6e-46 / 4e-51 | +4.2e-16 | +4.2e-16 (differ 8.7e-23) | 4.6e26 |
| 6, D 9.4 | 4.6e-48 / 2.2e-46 / 1.7e-52 | +1.4e-16 | +1.4e-16 (differ 1.7e-21) | 3.1e27 |
| 7, D 14.75 | 2.9e-48 / 2.1e-46 / 1.8e-51 | -4.9e-22 | +4.1e-19 (differ 4.1e-19) | 1.7e30 |

So a residual error of 1e-32 (double-double) in one row near the cone moves the period by 5e-6, 3e-5 and 2e-2; of 1e-64
(quad-double) by 5e-38 or less; float64 has no meaning. The step from the stored D 12 state is 4.7e-14 (k taken from the
stored state, not from the start of the solve: on my own converged state the step is 2.8e-21, period -2.7e-22).

Elimination: a wrong small system (one entry times 1 + 1e-6) gives a step 44% off that the sweeps accept (last sweep
1e-12), and a shift wrong by 1e-3 gives 1e-7 off (last sweep 1e-5): the sweeps use the same inverse, so they cannot see
it. A factor wrong by 1e-3, a shift doubled and no small system stop (exit 1). `compare` and `exact` share the tangent
code, k and tables with the solve and test the elimination against the same matrix; they cannot see the equations. Two
things that do: my residual above, and another inverse: the solve of D 12 with other random shifts (seed 1000, rank +10)
returns the same state (period 4.8391788740539, step 9e-27).

## 5. Independent values and my own solves (`values`, `diffs`; rows `review_log_chain_values.csv`)

Solution 3, D 5.4 (4x28+64): M 65 -3.1e-7, M 73 +3.6e-9, M 81 -2.1e-10 from the RT table (error 2.9e-10): they agree. A
polynomial through the RT neighbors is no test: leaving out D 5.2 to 4.7 it is off by 1e-5 to 5e-4. Series (raw states):
D 14 -5.7e-11, D 13 -5.8e-10 (M 65), D 12 +3.2e-8 (series M 65; my limit is +2.0e-9 above it), D 14.75 +1.5e-9.

D 12, M 65, 3x32+64, from the stored state unless said (row 4.8391788740539):

| change | period minus the row | change | period minus the row |
|---|---|---|---|
| none (control); 75-digit tables; shifts seed 1000 | +1.2e-15 | M 73; M 81; M 81 and 3x36+72 | -3.05e-8; -3.04e-8; -3.04e-8 |
| 3x32+52 (author's) / 3x28+60 / 3x36+72 | +1.5e-8 / +6.3e-10 / -2.1e-12 | cut 0.5; u0 0.05 | -2.1e-12; +7e-12 |
| k x 1.001 / gam x 1.001 | +3.6e-14 / -4.5e-10 | series start, uend 1.3, 1.2, 1.4 | +1.5e-10, +1.7e-10, +2.8e-10 |
| start from D 13, 14, 11 states (map 1.6e-5 off) | +1.2e-8 | 1e-40 in the radial tables | +1.3e-8 |

Steps in M at the row's layout, then the layout step at that M: D 14.75: -1.5e-9 (73 to 81), -4.3e-12 (81 to 89),
3x36+72 +2e-13; D 9.4: -9.5e-8 (89 to 97), +2.9e-8 (97 to 105); D 6.6: +4.7e-7 (73 to 81), +2.3e-8 (81 to 89); D 12:
-3.05e-8, +1.2e-10.

## 6. Error bars and the rule

Last-step ratios: D 12 -0.004, D 14.75 0.003, D 6.6 0.05, D 9.4 -0.30: four `errors` are conservative, the fifth omits
the step. Layout: D 12 60 to 64 points +6e-10, 64 to 72 -2e-12; solution 7 at M 81: 3x28+56 is 7e-8 below 3x32+64 (5e-9
above at M 73). The map is in neither step: another start moves D 12 at M 65 by 1.2e-8, gam x 1.01 D 14.75 by 2e-12.
**No: one step in M and one in the layout is not enough.** Rule, with E an estimator range from extrapolated steps, not
an enclosure: a row (M, layout) enters with E = max(E_M, E_N, E_map). E_M is the step to M + 8 if run, else 3 times the
step into the row from M - 8; a row with no step into it is refused. E_N is the step to a layout with 12% more points in
every piece and at the cone, taken at the row's M. E_map is the spread of a second solve from another start (or gam x
1.01). No row with E above 1e-6 enters; where an independent value exists (RT, series), it must agree within 3 E.

## 7. Planted faults (`faults`: every mutated command exits 1, the controls 0; 9 commands, 0 wrong codes)

`cut`: jump 1e-8 in dY/dx of piece 1 (jump 1.0e-8), D + 1e-6 (in-band 2.3e-6), Y harmonic + 1e-6 in piece 1 only
(1.7e-2), period + 1e-7 (9.5e-7). `tables`: one table in double-double. `resid64`: 1e-34 in one row. `elim`:
`--mutate=hole`.

## Wording, and not done

1. LOW_D_MATH.md, table of rows: `error` is the larger last step, yet D 12 has only a layout step and D 14.75 a layout
   step at M 73 (the row is M 81). "Known case ... 4.8391788740539 as stored" is the +3.04e-8 row. `error` is not a
   bound.
2. Not done: solutions 1 to 3 below D 5.4; D 6 at M 117 (7 GB); D 9.4 at M 105 in the 28-layout (5 GB); D 6.6 in
   another layout at M 89; a second start for solution 7; `--dir` factors in files; macOS and Windows.
