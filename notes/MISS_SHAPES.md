# Does the shape of the misses help the other calculations? (#1326)

**Verdict.** The bend helps where a rule's misses are a smooth function of the solution number at a fixed place: the
period law at finite D (entry a), the fit for Δ at D = ∞ (b) and the Cauchy exponent (f, where the rule is already
within 0.002%). It does not help for the polynomial in D (c) and the walk's grid and start (e), and it is not shown for
the step between solutions (d). Three entries cannot be tested (g). Status: *numerical evidence*. With the registered
variable k the worst miss of the law falls from 3.1% to 0.25% (solutions 6 to 11) and from 0.57% to 0.22% (15 to 50);
with the variable chosen from the rows before (1/k or k^(-1/2), see Limits) to 0.0047% and 0.0085%.

![Worst miss on left-out values, with and without the bend](../solver/newmath/miss_shapes.svg)

Code `solver/newmath/miss_shapes.py` (`list test plant shuffle verdict directions forecast blind svg second check`),
tables `solver/newmath/miss_shapes_*.csv`. `check` exits 0 and `--mutate=sign|nobend|scatter|labels` each exit 1.
`second`, a separate implementation of entry a (plain lists, linear interpolation), gives 0.039% against 0.014% (v =
1/k); it shares only the table.

## 1. Entries, in the order of the graph (item 1, 2, 3)

Misses are the worst over the left-out values, in % of the quantity. Rival: a quadratic through the same three rows
without a rule. "k" is the registered variable of the carry-on, "chosen" the variable picked from the rows before.
Values and worst miss are for the k run / the chosen run, which leaves out each entry's first target row. Planted: a
bend of the data's size is found in 1.00 of 20 seeds at every entry with the chosen variable (d with k: 0.50); planted
scatter helps in 0.00. Shuffle: the share of 200 label shuffles that help.

| entry (rule, table) | values | worst now | bend, k | bend, chosen | rival | shuffle | helps |
|---|---|---|---|---|---|---|---|
| a, solutions 6 to 11 (period law; `limit_miss_table.csv`) | 274 / 162 | 3.12 / 3.10 | 0.25 | 0.0047 | 0.34 | 0.005 | **yes** |
| a, solutions 15 to 50 (the same, the blind rows) | 27 / 27 | 0.57 / 0.57 | 0.22 | 0.0085 | 2.6 | 0.000 | **yes** |
| b, Δ at D = ∞ to 100 (ω² = 1.89506 k + b√k + c; `ladder_law_states.csv`) | 105 / 95 | 0.086 / 0.062 | 0.037 | 0.0069 | 0.028 | 0.000 | **yes** |
| c, polynomial in 1/(D − 2), lowest 30% out (`solutions_all_D.csv`) | 67 / 50 | 960 / 960 | 9194 | 1220 | 139 | 0.000 | no |
| c2 (lowest 10% out, degree 4); c3 (8 solves at Chebyshev nodes, the rest left out) | 10 / 6; 150 / 106 | 9.6 / 2.2; 0.049 / 0.025 | 21; 1.8 | 5.5; 0.045 | 85; 15 | 0.055; 0.015 | no |
| d, step at one D, t = s + a/j² (`step_fixed_D.csv`) | 9 / 6 | 0.95 / 0.76 | 0.021 | 0.015 | 0.075 | 0.145 | not shown |
| e1, e2, e3, walk's cone_max, cone_min, u0 (`points_log_*.csv`) | 15 / 9 | 11 to 21 / 9 to 18 | 6 to 14 | 3.5 to 8.3 | 50 to 72 | 0.08 to 0.09 | not shown |
| f, ε = (D − 4)/2 (`cauchy_horizon.csv`) | 44 / 31 | 0.0018 / 0.0006 | 0.0003 | 0.00012 | 0.010 | 0.005 | yes, but of no use |
| g1 γ(D) at low D (one index); g2 modes at finite D (4 solutions, unequal D); g3 rates at D = ∞ (task chainbend) | 0 | | | | | | cannot be tested |

- **a.** The period law's miss at fixed k/n falls like a power of 1/k, so three rows carry it on. With k the worst miss
  of solutions 6 to 11 goes 3.12, 3.10, 2.63, 2.21, 2.02, 1.87% → 0.25, 0.16, 0.078, 0.040, 0.025, 0.016%, and of 15,
  20, 30, 40, 50 it goes 0.57, 0.27, 0.16, 0.20, 0.13% → 0.069, 0.11, 0.22, 0.097, 0.027%: row 30 (three values) is
  worse. On the ten blind tests of EVEN_SPACING.md 7 (`miss_shapes_blind.csv`) the law's rms is 0.140%, with the bend
  0.109% (k) and 0.0016% (chosen); the worst is 0.27%, 0.22% and 0.0026%, the last as small as the stored errors (0.001
  to 0.006%). At 6 to 11 the bend's worst (0.0047%) is above the stored errors (0.0001%): not exact.
- **b.** The bend beats the rule in every row (7 of 7 with k, 6 of 6 chosen). The rival's worst miss is below the bend's
  with k but its median is larger (0.025% against 0.0035%); the median goes 0.018 → 0.0033%.
- **d, e.** The planted bend is found, but there are 6 values in 2 rows (d, chosen) and 9 in 2 rows (e), and 14% (d) and
  8 to 9% (e) of shuffles help as well: chance is not excluded.

## 2. The method (ten lines)

1. Take a table with two indices: a row k and a place s (ln x, ln(k/B), the step's number, ln(D − 3), ln D).
2. Subtract the rule in use: row k's misses m_k(s) = rule − solved, in logs, so they are relative.
3. Make each row a curve over s (cubic spline on points at least 0.01 apart in s).
4. For a left-out value at place s of row k, take the three rows just below k, all of which reach s.
5. Carry on: m_k(s) ≈ the quadratic Lagrange extrapolation of those three curves at k, in the variable v.
6. Bend forecast = rule − carried-on miss. Rival = the same extrapolation of the solved values, no rule.
7. v is k (registered), 1/k or k^(-1/2); "chosen" is the one that missed least on row k − 1, from rows below it only.
8. A help, written before: at least 3 values, worst |bend| ≤ ½ worst |rule|, median not worse, gain above stored error.
9. Controls: a planted bend must help in 80% of seeds, planted scatter and shuffled row labels in at most 5%.
10. Established = a help and all three controls. Two numbers guessed together: the misses go in one plane (4).

## 3. Limits

- **Post hoc changes**, after the first run: (i) it took the three nearest rows that reach s, which at k ≥ 15 reached
  back to solutions 5 to 7; now the three rows just below must all reach s (`--cover=nearest` keeps the old rule: a15-50
  goes 0.57 → 2.15% with k, no help, and 0.020% chosen); (ii) c2, c3 and the variable "chosen" were added after c and a
  had been seen. The registered result is the k column. The chosen variable is picked from earlier rows only, on the
  same tables.
- A distance in k hurts the registered variable: with one row left out (`--lag=1`) a6-11 goes 2.74 → 0.90% and a15-50
  and b do not help; with two (`--lag=2`) nothing helps. The chosen variable keeps a (2.43 → 0.022%, 0.57 → 0.021% at
  lag 2) but not b (0.034 → 0.031%). The forecasts for b (B = 100 from the rows B = 32, 40, 50) are at the lag-2
  distance, so their bend, 0.006 to 0.055% below the rule, is not supported.
- Entries with 2 or 3 target rows (d, e) cannot separate a bend from chance. The numbers are the worst and the median
  over left-out values, not fits or enclosures. No sentence says a method is new: the carry-on is a fit in 1/k of a miss
  at fixed place, like the fixed-x fits of LIMIT_CURVE_MISS.md. Why the misses are smooth is not derived here (task
  chainbend works on the chain).

## 4. Directions (item 4; `miss_shapes_directions.csv`)

Misses of a solve's start, in steps from the last solution: (ω, A) at D = ∞ by the climb's own guess (quadratics in
√(n + 1) for A² and ω² through the three solutions below); (ln Δ, ln cone_max) at low D by a quadratic in ln(D − 3).

| pair, solutions | n | long axis | short axis | angle | share of the long axis |
|---|---|---|---|---|---|
| (ω, A), 4 to 10 | 7 | 5.6×10⁻³ | 8.9×10⁻⁵ | 141° | 1.000 |
| (ω, A), 11 to 20 | 10 | 7.1×10⁻⁵ | 5.0×10⁻⁶ | 125° | 0.995 |
| (ω, A), 21 to 35 | 15 | 5.3×10⁻⁶ | 2.1×10⁻⁶ | 86° | 0.867 |
| (ω, A), 36 to 50 | 15 | 8.3×10⁻⁶ | 1.8×10⁻⁶ | 143° | 0.953 |
| (ω, A), 55 to 100 | 10 | 1.0×10⁻⁴ | 3.5×10⁻⁵ | 22° | 0.897 |
| (Δ, cone_max), 4 to 6; 7 to 11 | 27; 30 | 1.2×10⁻²; 1.7×10⁻³ | 2.8×10⁻³; 1.8×10⁻⁴ | 125°; 100° | 0.947; 0.989 |

The misses lie along one direction (ellipses 2.6 to 63 times longer than wide) but the direction is not one for all k:
at D = ∞ it is 125° to 143° at 4 to 20 and 36 to 50, and 86° and 22° elsewhere; at low D 125° then 100°. Carried on with
the bend, the misses fall only at 4 to 20 (long axis 5.6 → 3.5×10⁻³, 7.1 → 2.7×10⁻⁵) and rise at 21 and up and at low D.
Savings, from stored counts: the 161 solves of `ladder_law_times.csv` (solutions 14 to 65) took 4 steps (2 to 9) and
2.76 h, and from k = 21 their start is 10⁻⁴ of a step off or less: nothing to save. The 81 low-D points took 30.1 h,
21.4 h (71%) in attempts before the last solve; no table links a start's miss to its steps, so a one-direction search is
not measured.

## 5. Forecasts (item 5; `miss_shapes_forecast.csv`)

Not solved yet, beside the rule in use; the bend is the chosen variable (v = k in brackets).

| solution, D | rule | bend | plain polynomial | stored fit |
|---|---|---|---|---|
| 15, D 39.5 | 2.57226 | 2.54515 (2.54237) | 2.55095 | 2.54404 |
| 20, D 60 | 2.05910 | 2.04494 (2.03628) | 2.06729 | 2.04414 |
| 50, D 502 | 0.77751 | 0.77576 (0.77603) | 0.77856 | 0.77586 |
| 110, 150, 200 at D = ∞ | 0.390738, 0.339943, 0.298127 | 0.390715, 0.339859, 0.297962 | | |

The stored fit is c1 + c2 + c3 of `limit_miss_forecast.csv`, from the same table, so not independent; c has none.
