# One formula for the period of every echoing solution (#1326)

**Verdict.** A table of 29 numbers corrects the period law so that every solution from 4 to 50, at every D with k/(D −
2) up to 0.5 and at D = ∞, is given to 0.01% (*numerical evidence*) when the solution is left out of its own fit (worst
0.0096% on the folds that chose it, 0.022% on the others). An explicit form with no root search needs 20 numbers for
0.1% and 51 for 0.01%; none with fewer than 30 numbers does better than 0.031%. It stops at k = 3 and at x = 0.5, and
solutions 1 and 2 do not fit. The miss at k → ∞ is open: zero-limit fits are as good as fits with +0.1 to +0.2%.

![Periods against D, the formula and the solved values; its misses on left-out solutions](../solver/newmath/period_all.svg)

Code `solver/newmath/period_all.py` (`period_all.py K D` prints the period, its error estimate, "outside its range"),
tables `solver/newmath/period_all_*.csv`. `check` exits 0; `--mutate=move|labels|coef|plant` each exit 1.

## 1. The formula

With n = D − 2, x = k/n, u = 2x, v = 3/k, form A is the period law of `limit_next.py` times a correction:

```math
\Delta(k,D)=\Delta_{\rm law}(k,D)\,e^{-m},\qquad m=\sum_{j=0}^{4}\sum_{i=1}^{\lfloor 7-j/2\rfloor}a_{ij}\,u^i v^j .
```

No term has i = 0, so m = 0 at D = ∞ and the law's value there (the solved state) is kept. A needs the state of
solution k (1 to 50, 55 to 100 in steps of 5). Form B has no law: Δ = c0 k^(−1/2) exp(y), y = Σ b_ij u^i v^j, v =
(3/k)^(1/2), c0 = 2π/√1.89506; its i = 0 terms carry the D = ∞ row. Weights 1/max(error, 3×10⁻⁶), fits by `la.lstsq`.
Form B at 0.1% (20 numbers) and 0.01% (51) is in `period_all_coef.csv`.

| a_ij: i \ j | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 1 | +0.02249 | −0.12215 | −0.40961 | +0.25318 | −0.080756 |
| 2 | −0.0041294 | +0.25527 | +2.3147 | −1.0613 | +0.21486 |
| 3 | −0.28891 | +0.061895 | −4.7935 | +0.53956 | +0.38143 |
| 4 | +1.0586 | −0.44734 | +5.4603 | +1.392 | −1.2673 |
| 5 | −1.7079 | +0.60484 | −3.8847 | −1.1853 | +0.77492 |
| 6 | +1.301 | −0.30728 | +1.3756 | | |
| 7 | −0.377 | | | | |

## 2. Terms needed (items 2, 3)

1475 structures (a polynomial in u times one in v^(1/p), p = 1 or 2, its degree in u falling by `stair` per power of v)
were scored on 12 left-out folds (`period_all_scan.csv`). Worst left-out miss in %, and the numbers it takes:

| bar | A | B | B on the confirmation folds |
|---|---|---|---|
| 0.1% | 13 numbers (0.099) | 20 (0.069) | 0.090 |
| 0.01% | 29 (0.0096) | 51 (0.0099) | 0.064 |

B with fewer than 30 numbers: best 0.031% (25 numbers). The scan takes the best of 1475 on the same folds, so those
misses are optimistic; the confirmation folds (not used to choose) give A 0.022%. Worst miss of the stored forms, in %:

| left out (fit on the rest) | values | A | B 20 | B 51 |
|---|---|---|---|---|
| 40, 50 (fit on 5 to 11, 15, 20, 30) | 7 | 0.0059 | 0.052 | 0.0099 |
| 20; 6 and 7 | 8; 154 | 0.0042; 0.0075 | 0.069; 0.021 | 0.0050; 0.0040 |
| 20 to 50 (fit on 3 to 11, 15) | 21 | 0.022 | 0.091 | 0.064 |
| 3 alone; 3 to 6 (fit on 7 up) | 63; 302 | 0.116; 11.3 | 0.30; 0.72 | 0.074; 313 |

## 3. Where it stops (`period_all_range.csv`, worst miss in %)

- Below x = 0.02 (76 rows of solutions 3 to 11) A misses by 0.023, B 51 by 0.0049. Above x = 0.5 A's median miss is
  0.14% at 0.5 to 0.6 (worst 2.5) and 6% at 0.6 to 0.8. Solution 2 (92 rows, x 0.02 to 0.5): A 1.6, B 51 0.23; solution
  1: 77 and 9.7.
- Smallest k: 4 (left out alone, 0.0096%); solution 3 is fitted (0.024%) but not predicted. Above solution 50 no period
  is solved at finite D: A is extrapolated to 100 (where it has a state), B is untested.
- Error estimates (`period_all_est.csv`) are the worst left-out miss of a region, rounded up; they are neither fit
  errors nor enclosures. A: 0.011% (k 4 to 14), 0.0075% (15 to 50 inside the table's x), 0.017% (beyond it), 0.024% (k =
  3), 0.055% (k 51 to 100: the larger of the 0.022% extrapolation and half the spread of the admissible fits).

## 4. The limit of high solutions (item 4; `period_all_limit.csv`, `period_all_decide.csv`)

At fixed x only the j = 0 terms survive k → ∞: m∞ = Σ a_i0 u^i. Admissible fits have worst left-out miss ≤ 0.02% (three
times the best, 0.0071%): 36 with a free limit and 23 with the j = 0 terms removed (limit zero). Limit of the miss:

| fit family | x = 0.05 | x = 0.1 | x = 0.2 |
|---|---|---|---|
| free limit, powers of 1/k (22 fits) | +0.190 to +0.222% | +0.308 to +0.353% | +0.395 to +0.417% |
| free limit, powers of k^(−1/2) (14) | +0.093 to +0.190% | −0.059 to +0.293% | −0.074 to +0.526% |
| limit zero, powers of k^(−1/2) (23) | 0 | 0 | 0 |

No zero-limit fit in powers of 1/k is admissible, and the zero-limit fits reach 0.0076% against 0.0071%. So the data do
not decide. No single solve with k up to 100 decides: the ranges of the two families overlap everywhere. The least
overlap, 0.016% of the period, is solution 100 at D 2002 (x 0.05): nonzero limit 0.48812 (range 0.48799 to 0.48815),
zero limit 0.48819 (0.48807 to 0.48824). At k = 1000, D 20002 the ranges part by 0.007%, and that k has no state.

## 5. Data and controls

- The table has 501 rows (467 equal `solutions_all_D.csv`) and, for B, 58 D = ∞ states. The 4 rows it marks suspect miss
  by 0.44 to 1.9% under A. Leave-one-row-out (`period_all_suspects.csv`) adds one: solution 3 at D 8.2 (x 0.484),
  −0.107% under A and −0.0027% under B 51, leverage 0.87, an edge row; no other row is above 0.026%.
- Planted tables (stored formula plus noise of the rows' own errors) are recovered within 1.3 propagated sigmas by all
  three forms; a planted term of 10⁻³ outside the family fails at 1400 to 2200 sigmas.

## 6. Forecasts (item 5; `period_all_forecast.csv`, committed in c06919055 before this note)

| solution, D | law | A | B 20 | B 51 | carry-on of MISS_SHAPES.md |
|---|---|---|---|---|---|
| 15, D 39.5 | 2.57226 | 2.54532 | 2.54560 | 2.54504 | 2.54515 |
| 20, D 60 | 2.05910 | 2.04496 | 2.04507 | 2.04444 | 2.04494 |
| 50, D 502 | 0.77751 | 0.77571 | 0.77582 | 0.77578 | 0.77576 |

The forms differ by 0.02% at 15 and 50; at solution 100, D 1002 A gives 0.56978 and B 20 0.57056 (the CSV has the rest).
