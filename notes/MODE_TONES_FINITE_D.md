# Do the tones of the averaged background meet at finite D? (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growth rate, e = 1/(D − 2), x the energy on the light cone, k the
number of the echoing solution. The code is `solver/newmath/mode_tones_finite.py`, which imports
[MODE_TONES.md](MODE_TONES.md)'s `mode_tones.py`; its docstring gives every command and the CSV it writes. Every number
below is in one of those CSVs. All results are *numerical evidence* (float64 eigenvalues; arb for the high k).

**Verdict.** (1) The averaged pair does not meet. With c replaced by its echo mean c0 (and its harmonics as a stack) in
the l = 0 test-field equation at finite e (section 1), the first pair's sq (Im² of its rate) falls with D but stops at
0.83 (solution 2, D 18.06), 0.70 (solution 3, D 24.48) and 0.64 (solution 4, D 30.54). The solved sq crosses 0 at D
19.23, 25.70 and 32.26 and is −0.02, −0.01 and −0.01 at those last rows (x 0.375, 0.400, 0.414). No row has two real
tones. (2) The model's real front is exactly 2 at every e; the solved one falls to 1.56, 1.45 and 1.39 there. (3) The
mean is closer: the one-harmonic average is within 0.000 to 0.026 of the solved mean for solution 4, the stack within
0.005 to 0.126. (4) The O(e) slope of the solved sq is 2.4 to 2.8 times the model's, and the mean's slope has the wrong
sign for k ≥ 3 (section 4). *Conjecture*: the missing piece is the metric functions' variation, which the test-field
equation drops; the split term by term was not done. (5) The 2 × 2 block of the first pair with its conjugate twin does
not give the solved P(h) (section 5). (6) At fixed x and k up to 20 the curve model's pair has limits with sq above 0.8,
and its distance to the limit is not proportional to 1/k alone (section 6). (7) A second program gives the same averaged
pairs, and the pair stays apart without the average too (section 8).

## 1. The averaged equation at finite e

The l = 0 case of the test-field equation of `solver/inner_conv/mode_tensor.py` (its line 7; s = L = 0, so the E term
drops) on the powers of v = u/(u + a), θ = u d/du:

```math
(\lambda' + 2\theta)\chi = c\,Q, \qquad (\lambda' + 1 + 2\theta)Q = \bigl(1 + e(2\theta + 1)\bigr)\,2c\,\chi_u, \qquad L = 2 + \lambda' - i\omega
```

The echo average replaces c by its mean c0, which is the equation of MODE_TONES.md section 1 at e = 0. At e > 0 the
lower row carries R = (1 + e) + 2e θ before the product, so the lower block is 2 R C DV / a on the scaled powers. A tone
of family μ has −iμω on the diagonal, and the harmonic h of c couples families μ and μ ± h (the stack, K = 6 families).
The second order is mode_tones.py's, with the harmonics ±2d, d = 1 to 3. The λ' = 0 mode of the stack gives L = 2 at
every e (the front), which the check reads as 2.00000 at e = 0.0293 (K 6, J 40). It is the constant field, which solves
the test-field equation on every background. So the whole fall of the solved front below 2 comes from the metric's
reaction, which this equation leaves out ([FRONT_SLOPE.md](../proof/FRONT_SLOPE.md) has its first order in e).

This derives a test-field model, not the solved operator: `mode_finite.py`'s full operator also varies the metric
functions, at O(e), and the model does not. *Not proved*: that this is the whole difference.

## 2. Checks and controls

`mode_tones_finite.py check` runs 12 checks, all PASS (exit 0): (a) e = 0 gives the first tone of mode_tones_table.csv
for solutions 2 and 3 to 3×10⁻⁷, and the corrected one to 2×10⁻⁷; (b) J 60 and J 80 agree to 2×10⁻¹⁴; (c) the front is 2
at e > 0; (d) e moves sq by 0.12 (solution 2, D 35.43); (e) float64 and arb agree on the first tone of k 6, x 0.1,
J 80 to 5×10⁻¹⁰; (f) `forms` reproduces 1.9398 + 4.672/ω²; (g) `high` reproduces its stored row to 4×10⁻¹⁰;
(h) a planted twin block and a planted cubic chain are recovered to 10⁻¹⁴ and 10⁻⁹.
Each control fails at least one check (exit 1; checks failed of 12): c1 (c0 = 1) 6, half (c0/2) 5, shift (L = λ' + 1) 3,
sign (second-order sign) 2, ecoef (no e terms) 2, e0 2, twin (wrong twin sign) 1, chain (dot 1 read at 1.5) 1,
arbe (e doubled in arb) 1, omega (ω × 1.1) 1. The forecast, made before the scoring, is
`mode_tones_finite_forecast.csv`.

## 3. Solutions 2 to 5 at the D of chain_finite_rates.csv

`mode_tones_finite_table.csv` (`score`): solved, one-harmonic average ("avg"), second order ("pt2") and stack, per D.
Last row of each solution (the lowest D of the chain), sq = Im² of the first pair:

| solution | D | x | solved | avg | pt2 | stack | solved front | stack front |
|---|---|---|---|---|---|---|---|---|
| 2 | 18.06 | 0.375 | −0.0225 (real) | 0.786 | 0.800 | 0.826 | 1.562 | 2 |
| 3 | 24.48 | 0.400 | −0.0143 (real) | 0.695 | 0.672 | 0.701 | 1.446 | 2 |
| 4 | 30.54 | 0.414 | −0.0143 (real) | 0.664 | 0.598 | 0.635 | 1.395 | 2 |

At large D the model is close (solution 3, D 2055: solved 1.2826, stack 1.3085). The gap in sq grows as D falls, and
the stack's mean misses the solved one by 0.001 to 0.048 (solution 2), 0.003 to 0.079 (3), 0.005 to 0.126 (4).
Solution 5 is scored to D 104.6 only (x 0.213), where the solved sq is 0.453 and the stack 0.891.
Solution 5 below D 49.8 and solution 6 below D 71.8 are not converged in J: their rows are in the forecast CSV only.
Solution 6 has no solved rows in chain_finite_rates.csv.

## 4. Which term is missing

`mode_tones_finite_slopes.csv` (`slopes`): the difference quotient dX/de between the two largest-D rows.

| solution | front, solved | sq, solved | sq, stack | mean, solved | mean, stack | mean, avg |
|---|---|---|---|---|---|---|
| 2 | −0.86 | −57.8 | −20.5 | +1.41 | +3.57 | +1.46 |
| 3 | −4.14 | −75.5 | −29.4 | −2.10 | +3.51 | −0.55 |
| 4 | −7.15 | −93.0 | −37.9 | −5.43 | +3.69 | −2.13 |
| 5 | −10.38 | −105.5 | −44.3 | −8.65 | +3.67 | −3.56 |

The model carries 35% to 42% of the solved O(e) slope of sq, none of the front's, and a mean slope of +3.6 that the
solved mean (which falls with k) does not follow. The solved front's slope changes by −3.2 to −3.5 per solution.
`ablate` switches the e terms of the full operator one at a time (J 30, M 15), but that truncation does not converge the
lowest tones, so no split is quoted.

## 5. The twin block at finite D

The first pair's tone and its conjugate twin sit in families μ = 1 and −1 and couple through c₂ (MODE_TONES.md
section 8). With V12 V21 = P the block gives Im² = b² − P, b the average's Im L. Dot 1's own P
(`mode_tones_finite_twin.csv`, `P_Re`) is 0.021 to 0.022 (solution 2), 0.035 to 0.039 (3), 0.039 to 0.057 (4, to D 30.5)
and 0.039 to 0.045 (5, to D 104.6). At D = ∞ it falls with k: 0.0370, 0.0347, 0.0321, 0.0296 for k 6 to 9. The block
lowers sq by 0.02 to 0.06 (solution 5, D = ∞: 1.4010 to 1.3623); the full stack lowers it to 1.2269.

The chain of dots 2 and up (quadratic through dots 2 to 4 for solution 5) on the averaged dots, with and without
the block, against the solved P = h² − sq. The model's h never goes below 0.78, so it says nothing about smaller h.

| D (solution 5) | h solved | P solved | P avg alone | P with the block |
|---|---|---|---|---|
| ∞ | 1.112 | 0.0036 | +0.0059 | +0.0274 |
| 556.34 | 1.025 | 0.0121 | +0.0010 | +0.0228 |
| 256.97 | 0.931 | 0.0227 | −0.0055 | +0.0170 |
| 104.60 | 0.711 | 0.0517 | −0.0251 | +0.0010 |

The solved P rises as h falls and as k rises. The averaged pair alone is not pulled in: its P is near 0 and falls. The
block adds +0.02 to +0.03, but its P also falls with h, and dot 1's own P falls with k. Neither gives P(h).
Solution 4's chain has two dots only (a line): in the CSV, not compared.

## 6. High numbers

`mode_tones_finite_high.csv` (`high`, merged by `merge`; 24 rows with dJ8 below 10⁻⁴) takes c0 from the period law's
curve, with no stored state, at x = 0.1 to 0.4 and k = 6 to 20 (arb for k ≥ 10 at x = 0.3, 0.4 and k ≥ 12 at x = 0.1).
Float64 is not converged for k = 10 at x ≥ 0.3 (dJ8 up to 2.5×10⁻³), so those rows are arb. k = 50 and 100 were not run:
J grows as 14 to 20 k and the arb cost as J³. Rows at x = 0.2 and 0.35 stop at k = 10 and 8 and are not fitted.

From k 6 to 16, sq rises from 1.0086 to 1.0306 (x = 0.3) and from 0.7725 to 0.8055 (x = 0.4), and falls from 1.5172 to
1.4559 (x = 0.1; 1.4057 at k 20). The mean falls from 2.44 to 2.32 (x = 0.3), 2.44 to 2.35 (x = 0.4).

Fits by `la.polyfit` over k ≥ 6 (`mode_tones_finite_high_fits.csv`; rms is the fit residual, and the spread between
the two models is the only error bar of a limit, a spread over fit choices):

| x | quantity | limit in 1/k (rms) | limit in 1/k and 1/k² (rms) |
|---|---|---|---|
| 0.3 | mean | 2.263 (8.0e-3) | 2.177 (1.4e-3) |
| 0.3 | sq | 1.047 (1.2e-3) | 1.038 (8.7e-4) |
| 0.4 | mean | 2.305 (6.1e-3) | 2.240 (1.1e-3) |
| 0.4 | sq | 0.824 (1.5e-3) | 0.840 (1.4e-4) |
| 0.1 | mean | 2.116 (1.7e-2) | 1.990 (3.3e-3) |
| 0.1 | sq | 1.406 (2.2e-2) | 1.246 (8.5e-3) |

- The curve model has limits at x = 0.3 and 0.4: sq rises with k and the mean falls. Its pair at x = 0.4 stays at sq
  0.82, so it does not meet. At x = 0.1 the k range is too short: sq falls from 1.517 to 1.406 and the two fits differ
  by 0.16.
- The distance to the limit is not proportional to 1/k: adding 1/k² cuts the rms by 5 to 11 times for the mean (x = 0.3,
  0.4) and for sq at x = 0.4, and by 1.4 for sq at x = 0.3.
- At fixed x on the curve ω²/k is a constant (1.58, 0.99, 0.74 at x = 0.1, 0.3, 0.4), so 1/k and 1/ω² give the same
  fit, with the same limit and rms. They cannot be told apart here. The real solutions' ω²/k falls with k, which the
  curve does not have.
- At D = ∞ (`forms`, fit on solutions 4 to 8, read at 9 and 10): the solved growth of dot 1 prefers 1/ω² (miss 0.0005,
  0.0010; 1/k misses 0.0054, 0.0086). The one-harmonic average is flat in k (limit 2.160, slope −0.097 in 1/k), and the
  second-order term, from the harmonics ±2d, carries the k dependence: its corrected growth misses by −0.0024 and
  +0.0005 in 1/k and −0.0062 and −0.0055 in 1/ω². So the k dependence is from the echoing harmonics, not from
  the average; two points at 9 and 10 do not choose between the forms there.

## 7. Limits

- The forecast is not blind: its first CSV had a tone-selection fault found after scoring (the first pair is now
  followed by continuation from D = ∞), and the v2 stack values had been seen before the J 120 rerun.
- J 120 converges solutions 4 (to D 30.5), 5 (to D 49.8) and 6 (to D 71.8) only; below, the tone chosen jumps.
- The error bars are fit residual rms or truncation differences (dJ8, dsq_J12), never enclosures.
- The curve's c0 grows 0.1 to 0.4 per dot faster than a state's, so the rows of section 6 are a model, not the solved
  solutions.

## 8. A second program, and how many echo copies it takes

`mode_tones_finite_check.py` solves the same equation another way: values at Chebyshev points from the center to just
past the light cone instead of powers of v, one rate by inverse iteration at 256 bits instead of float64 eigenvalues.
The two share the equation and the reader of the stored state. `avg` gives the averaged pairs of section 3's three rows
to 5×10⁻⁵ in mean and sq, and L = 2 to 3×10⁻⁹ for the constant field. Its controls `e0` and `c1` fail (exit 1).

sq of the pair without the average, by the number of families kept (`mode_tones_finite_check.csv`):

| solution | D | 6 families | 8 families | 12 families | 18 families | 24 families | second program, 8 families |
|---|---|---|---|---|---|---|---|
| 2 | 18.06 | 0.8318 | 0.8312 | 0.8258 | 0.8258 | 0.8258 | 0.8312 |
| 3 | 24.48 | 0.2159 | 0.7989 | 0.7011 | 0.7004 | 0.7004 | 0.7989 |
| 4 | 30.54 | 1.1633 | 0.8477 | 0.6351 | 0.6396 | 0.6396 | 0.8477 |

Fewer than 12 families do not give the pair: with 6 or 8 sq is off by up to 0.5. From 12 to 24 it moves by 0.005 at
most. So the values of section 3 hold, and the pair stays apart on the full echoing background too.
