# One formula for the period of every echoing solution (#1326)

**Verdict.** A table of 24 numbers corrects the period law so that every solution from 4 to 50, at every D with k/(D −
2) up to 0.5 and at D = ∞, is given to 0.01% (*numerical evidence*) when the solution is left out of its own fit:
worst 0.0085% over 18 left-out folds. An explicit form with no root search needs 20 numbers for 0.1% and 31 for 0.03%;
none with at most 45 numbers reaches 0.01% (best 0.021%). The miss at k → ∞ is open: all 81 admissible fits with a
free limit give +0.05 to +0.42% (x up to 0.2), 22 admissible fits give zero. Solution 100 at D 502 would decide.

![Periods against D, the formula and the solved values; its misses on left-out solutions](../solver/newmath/period_all.svg)

Code `solver/newmath/period_all.py` (`period_all.py K D` prints the period, its error estimate, "outside its range"),
tables `solver/newmath/period_all_*.csv`. `check` exits 0; `--mutate=move|labels|coef|plant|source` each exit 1.

## 1. The formula

With x = k/(D − 2), u = 1.7x/(x + 0.35) and v = (3/k)^(1/2), form A is the law of `limit_next.py` times a correction:

```math
\Delta(k,D)=\Delta_{\rm law}(k,D)\,e^{-m},\qquad m=\sum_{j=0}^{4}\sum_{i=1}^{\lfloor 6-j/2\rfloor}a_{ij}\,u^i v^j .
```

No term has i = 0, so m = 0 at D = ∞ and the law's value there is kept. A needs the state of solution k (1 to 50, 55
to 100 in steps of 5). Form B has no law: Δ = c0 k^(−1/2) exp(y), y = Σ b_ij u^i v^j, c0 = 2π/√1.89506, with i = 0
terms that carry the D = ∞ row. Weights 1/max(error, 3×10⁻⁶), `la.lstsq`. B: `period_all_coef.csv`.

| a_ij: i \ j | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 1 | +0.0083941 | −0.022436 | +0.11042 | −0.32629 | +0.083991 |
| 2 | −0.0067608 | +0.32516 | −1.467 | +2.138 | −0.71183 |
| 3 | −0.048961 | −0.46569 | +2.7167 | −3.5498 | +1.1639 |
| 4 | +0.135 | −0.14831 | −1.1931 | +1.9351 | −0.61386 |
| 5 | −0.083899 | +0.36948 | −0.26619 | | |
| 6 | −0.0092825 | | | | |

## 2. Terms needed 

2859 structures (u^i v^(j/p), the degree in u falling by `stair` per power of v; u = 2x or the rational map, c = 0.35
to 1) were scored on 18 left-out folds (`period_all_scan*.csv`). Numbers for the worst miss on all folds
(`period_all.py shortest`):

| bar | A, u = 2x | A, rational | B, u = 2x | B, rational |
|---|---|---|---|---|
| 0.1% | 15 | 9 | 20 | 20 |
| 0.03% | 24 | 19 | none up to 60 | 31 |
| 0.01% | 40 | 24 (0.0085) | none | none; best 0.021 (31); under 30 numbers 0.030 (29) |

The folds chose the structures, so these are optimistic; section 6 is the unused test. Stored forms, worst miss in %:

| left out (fit on the rest) | values | A | B 20 | B 31 |
|---|---|---|---|---|
| 40, 50 (fit on 5 to 11, 15, 20, 30) | 7 | 0.0071 | 0.019 | 0.0105 |
| 20; 6 and 7 | 8; 154 | 0.0052; 0.0043 | 0.030; 0.021 | 0.0066; 0.0022 |
| 20 to 50 (fit on 3 to 11, 15) | 21 | 0.0073 | 0.077 | 0.011 |
| 3 alone; 3 to 6 (fit on 7 up) | 63; 302 | 0.024; 2.3 | 0.11; 0.93 | 0.037; 0.38 |

## 3. Where it stops (`period_all_range.csv`, worst miss in %, A)

- Smallest k: 4 held at 0.0056 when left out alone; 3 at 0.024. Solution 2 (92 rows, x up to 0.5) 0.10; solution 1 (522
  rows) 2.2. Below x = 0.02: 0.0042 (76 rows of 3 to 11), 0.024 (solution 2), 0.66 (solution 1, 1987 rows).
- x above 0.5 (solutions 3 to 11): 0.10 at 0.5 to 0.6 (22 rows), 0.78 at 0.6 to 0.8, 3.5 at 0.8 to 1, 34 above 1.
- Error estimates (`period_all_est.csv`) are the worst left-out miss of a region, rounded up; they are neither fit
  errors nor enclosures. Above solution 50 nothing is solved at finite D: A is extrapolated to 100, B is untested. A:
  0.0056% (k 4 to 11), 0.0086% (12 to 50), 0.037% (51 to 100: the larger of the extrapolation folds and half the spread
  of the admissible fits), 0.0071% (k = 3, in the fit), 0.11% and 2.2% (k = 2, 1).

## 4. The limit of high solutions (`period_all_limit.csv`, `period_all_decide.csv`)

At fixed x only the j = 0 terms survive k → ∞: m∞ = Σ a_i0 u^i. Admissible fits have worst miss on all folds ≤ 0.02%
(the best is 0.0085%): 81 with a free limit and 22 with the j = 0 terms removed (limit zero). Limit of the miss:

| fit family | x = 0.05 | x = 0.1 | x = 0.2 |
|---|---|---|---|
| free limit, powers of 1/k (47 fits) | +0.190 to +0.203% | +0.306 to +0.334% | +0.396 to +0.421% |
| free limit, powers of k^(−1/2) (34) | +0.079 to +0.211% | +0.054 to +0.244% | +0.108 to +0.383% |
| limit zero, powers of k^(−1/2) (22) | 0 | 0 | 0 |

No zero-limit fit in powers of 1/k is admissible, and the best zero-limit fit is 0.0127% against 0.0085%: the data
lean to a nonzero limit and do not exclude zero. Solution 100 at D 502 (x = 0.2) separates the two families: nonzero
limit 0.73959 (range over fits 0.73935 to 0.73989), zero limit 0.73996 (0.73994 to 0.74012), 0.0077% apart: it needs
an error below 0.004%.

## 5. Data and controls

- The 4 rows the table marks suspect miss by 0.45 to 1.9% under A. Leave-one-row-out (`period_all_suspects.csv`) flags
  no row under A and two under B 31, by 0.009% (solution 15, D 53.97) and 0.006% (solution 20, D 102): no row is bad.
- The fit uses Δ = 2.7020757885 for solution 4 at D 20, an older solved value; the best one is 2.7020787793 (1.1×10⁻⁶
  higher). A refit with it would move coefficients from their second digit on (by at most 3%), no fitted period by
  more than 7×10⁻⁸ and no left-out miss by more than 10⁻⁴ of a percent (`period_all.py older`).
- Planted tables (stored formula plus the rows' own errors) are recovered within 1.3 sigmas by all three forms; a
  planted term of 10⁻³ outside the family fails at 1600 to 2600 sigmas.

## 6. Forecasts (`period_all_forecast.csv`, stored before any of these points was scored)

| solution, D | law | A | B 20 | B 31 | carry-on of MISS_SHAPES.md |
|---|---|---|---|---|---|
| 15, D 39.5 | 2.57226 | 2.54517 | 2.54494 | 2.54541 | 2.54515 |
| 20, D 60 | 2.05910 | 2.04497 | 2.04564 | 2.04533 | 2.04494 |
| 50, D 502 | 0.77751 | 0.77576 | 0.77572 | 0.77573 | 0.77576 |
| 100, D 1002 | 0.57137 | 0.56992 | 0.57010 | 0.56984 | |

The forms agree within 0.04%, the carry-on within 0.01% of A.

## 7. Solved points kept out of the fit (`period_all_unseen.csv`)

24 solved points were kept from the fit and scored afterwards with `plot_period_all.py table`, which exits 1 if a point
with an error estimate lies outside it (`--mutate=shift` moves the points of solution 50 by 0.05% and must fail).

| points | x | plain rule | formula A | its estimate |
|---|---|---|---|---|
| 50 at D 502, 664.252, 856.701 | 0.06 to 0.10 | 0.15 to 0.23% | at most 0.0018% | 0.0086% |
| 9, 10, 11 from D 17.7 to 23 | 0.52 to 0.63 | 2.2 to 3.1% | at most 0.0025% | 0.1 and 0.78% |
| 7 and 8 from D 9.7 to 14.3 | 0.65 to 0.91 | 4.2 to 7.3% | 0.012 to 0.079% | 0.78 and 3.5% |
| 4 at D 5 | 1.33 | 28% | 5.3% | none |

So the formula serves solutions 9 to 11 down to D 17.7, below its stated range, and is of no use near D 5.

## 8. Solutions 1 to 4, and even steps at low D

The formula starts at solution 4 because the law it corrects is one for high solutions. Solutions 1 and 2 were never in
the fit. At one value of x the law's miss changes smoothly down to solution 1, so no solution is a kind of its own
there.

At a fixed low D the periods go up in even steps from solution 2 on, a rule the formula's terms do not contain
(`plot_even_steps.py`; *numerical evidence*). The line goes through solutions 2 and 3:

| D | step | solution 1 off the line | solutions 4 and up, farthest |
|---|---|---|---|
| 4 | 3.629 | −15.3% | 0.4% |
| 5 | 2.623 | −2.2% | 0.04% |
| 6 | 1.848 | +0.3% | 0.7% |
| 7 | 1.351 | −0.1% | 0.4% |
| 8 | 1.039 | −0.5% | 0.1% |
| 10 | 0.685 | −0.8% | 0.7% |
| 13 | 0.428 | −0.8% | 1.4% |
| 20 | 0.195 | −0.4% | 0.8% |

Solution 1 leaves the line below about D 6. It is farthest off at D 3.6 (−17.8%) and back at −3.3% at D 3.05. The cause
is not known. The step against D is that of [STEP_FIXED_D.md](STEP_FIXED_D.md).

![Even steps at low D, and solution 1 leaving the line](../solver/newmath/even_steps.svg)
