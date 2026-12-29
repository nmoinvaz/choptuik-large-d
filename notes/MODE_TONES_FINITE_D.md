# Do the tones of the averaged background meet at finite D? (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growth rate, e = 1/(D − 2), x the energy on the light cone, k the
number of the echoing solution. The code is `solver/newmath/mode_tones_finite.py`, which imports
[MODE_TONES.md](MODE_TONES.md)'s `mode_tones.py`; its docstring gives every command and the CSV it writes. Every number
below is in one of those CSVs. All results are *numerical evidence* (float64 eigenvalues; arb for the high k).

**Verdict.** (1) The averaged pair does not meet. With the echo mean c0 of c in the l = 0 test-field equation at finite e
(section 1), and the harmonics of c as a stack, the first pair's sq (Im² of its rate) falls with D but stops at 0.83
(solution 2, D 18.06), 0.70 (solution 3, D 24.48) and 0.64 (solution 4, D 30.54), while the solved sq crosses 0 at
D 19.23, 25.70 and 32.26 and is −0.02, −0.01 and −0.01 at those last rows (x 0.375, 0.400, 0.414). No two real tones
appear in any converged row. (2) The front is a different failure: the model's real tone is exactly 2 at every e, the
solved one falls to 1.56, 1.45 and 1.39 at those rows. (3) The mean is closer: the one-harmonic average is within
0.000 to 0.026 of the solved mean for solution 4, the stack within 0.005 to 0.126. (4) The O(e) slope of the solved sq
is 2.4 to 2.8 times the model's, the front's slope is −0.9 to −10.4 against 0, and the mean's slope has the wrong sign
for k ≥ 3 (section 4). *Conjecture*: the missing piece is the variation of the metric functions (the e terms of
`mode_finite.py` that the test-field equation drops); the one-term-at-a-time split was not done (section 4).
(5) The 2 × 2 block of the first pair with its conjugate twin does not give the solved P(h) (section 5). (6) At high k
and fixed x the first dot has a limit in 1/k, and at fixed x 1/k and 1/ω² are the same form (section 6).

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
every e (the front), which the check reads as 2.00000 at e = 0.0293 (K 6, J 40).

This is a derivation of a test-field model, not of the solved operator. The solved rates come from
`mode_finite.py`'s full spherical operator, which also varies the metric functions; those variations are O(e) and are
not in the model. *Not proved*: that they are the whole difference.

## 2. Checks and controls

`mode_tones_finite.py check` runs 10 checks, all PASS (exit 0). Each control below fails at least one (exit 1).

| control (`--mutate=`) | what it breaks | checks failed of those run |
|---|---|---|
| c1 | c0 = 1 | 5 of 8 |
| half | c0/2 | 4 of 8 |
| sign | second-order term of the wrong sign | 2 of 10 |
| ecoef | drops the e terms | 1 of 10 |
| e0 | e = 0 | 1 of 10 |
| shift | L = λ' + 1 for λ' + 2 | 2 of 10 |
| twin | wrong sign of the twin's lower coupling | 1 of 10 |
| chain | dot 1 read at 1.5 in the chain | 1 of 10 |
| arbe | e doubled in the arb route of `high` | 1 of 10 |
| omega | ω × 1.1 in `forms` | 1 of 10 |

The checks: (a) e = 0 gives the first tone of mode_tones_table.csv for solutions 2 and 3 to 3×10⁻⁷ and the corrected one
to 2×10⁻⁷; (b) J 60 and J 80 agree to 2×10⁻¹⁴; (c) the front is 2 at e > 0; (d) e moves sq by 0.12 (solution 2, D 35.43);
(e) float64 and arb agree on the first tone of k 6, x 0.1, J 80 to 5×10⁻¹⁰; (f) `forms` reproduces 1.9398 + 4.672/ω²;
(g) a planted twin block (a 7 × 7 matrix with known twin eigenpairs) and a planted cubic chain are recovered to 10⁻¹⁴
and 10⁻⁹. The forecast, which was written before the scoring, is `mode_tones_finite_forecast.csv`.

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
Solutions 5 and 6 below D 49.8 and D 71.8 are not converged in J (dsq_J12 above 10⁻³, J 120): their rows are in the
forecast CSV and in no verdict. Solution 6 has no solved rows in chain_finite_rates.csv.

## 4. Which term is missing

`mode_tones_finite_slopes.csv` (`slopes`): the difference quotient dX/de between the two largest-D rows.

| solution | front, solved | sq, solved | sq, stack | mean, solved | mean, stack | mean, avg |
|---|---|---|---|---|---|---|
| 2 | −0.86 | −57.8 | −20.5 | +1.41 | +3.57 | +1.46 |
| 3 | −4.14 | −75.5 | −29.4 | −2.10 | +3.51 | −0.55 |
| 4 | −7.15 | −93.0 | −37.9 | −5.43 | +3.69 | −2.13 |
| 5 | −10.38 | −105.5 | −44.3 | −8.65 | +3.67 | −3.56 |

The model carries 35% to 42% of the solved O(e) slope of sq, none of the front's, and a mean slope of +3.6 that the solved
mean (which falls with k) does not follow. The solved front's slope changes by −3.2 to −3.5 per solution.
The `ablate` command switches the five e terms of the full operator one at a time (J 30, M 15; log
`ablate_s3_D24.log` in the raw folder), but its truncation does not converge the lowest tones, so no split is quoted.

## 5. The twin block (t5's test at finite D)

The first pair's tone s and its conjugate twin sit in families μ = 1 and −1 and couple through c₂ (MODE_TONES.md
section 8). With V12 V21 = P the block's eigenvalues give Im² = b² − P, b the average's Im L. Dot 1's own P
(`mode_tones_finite_twin.csv`, `P_Re`) is 0.0212 to 0.0218 (solution 2, 0.0175 at D 18), 0.0346 to 0.0394 (3), 0.0387 to
0.0566 (4, up to D 30.5), 0.0387 to 0.0449 (5, D = ∞ to 104.6). At D = ∞ (`twin_dots`) it falls with k: 0.0370, 0.0347,
0.0321, 0.0296 for k 6 to 9. The block lowers sq by only 0.02 to 0.06 (solution 5, D = ∞: 1.4010 to 1.3623) while the
stack lowers it by 0.17 to 0.23 (1.2269); the rest comes from the other poles of the second order sum.

The chain of dots 2 and up (quadratic through dots 2 to 4 for solution 5, `chain_P`), run on the averaged dots with
and without the block, against the solved P = h² − sq. The solved rows at D 104.6 to ∞ are t5's. His rows at h ≤ 0.30
(low D) are not in my files and are not reproduced; the model's h never goes below 0.78, so they could not be tested.

| D (solution 5) | h solved | P solved | P avg alone | P with the block |
|---|---|---|---|---|
| ∞ | 1.112 | 0.0036 | +0.0059 | +0.0274 |
| 2174.46 | 1.089 | 0.0057 | +0.0047 | +0.0263 |
| 556.34 | 1.025 | 0.0121 | +0.0010 | +0.0228 |
| 256.97 | 0.931 | 0.0227 | −0.0055 | +0.0170 |
| 104.60 | 0.711 | 0.0517 | −0.0251 | +0.0010 |

The solved P rises as h falls and as k rises (t5: solution 6 0.053 to 0.083, solution 8 0.080 to 0.087). The averaged pair
alone is not pulled in: its P is near 0 and falls. The block adds +0.02 to +0.03 but its P falls with h too, so it has
the wrong dependence on h, and on k (dot 1's P falls with k). Neither gives P(h). Solution 4's chain has two dots only
(a line) and is in the CSV, not compared.

## 6. High numbers

HIGH

## 7. Limits

- The forecast is not blind: its first CSV had a tone-selection fault found after scoring (the first pair is now followed
  by continuation from D = ∞), and the v2 stack values of solutions 2 to 4 had been seen before the J 120 rerun.
- J 120 converges solutions 4 (to D 30.5), 5 (to D 49.8) and 6 (to D 71.8) only; below, the tone chosen by the average
  jumps (the avg and pt2 columns), and the rows are not used.
- The error bars here are fit residual rms or differences between truncations (dJ8, dsq_J12), never enclosures.
- t5's P(h) numbers come from data I do not have for the low-D rows. The curve-based c0 grows 0.1 to 0.4 per dot
  faster than a state's (MODE_TONES.md), and x = q is assumed in ρ = k/n = x/(4(1 − x)).
