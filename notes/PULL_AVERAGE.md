# Does the echo average carry the factor R between the pull and the echo? (#1326)

Status words as in [AGENTS.md](../AGENTS.md). Symbols as in [PULL_STRENGTH.md](PULL_STRENGTH.md): L is the growing rate
of the first pair of solution k, Im L its frequency offset from ω, e = 1/(D − 2), a₁ = dL/de at e = 0 and ω₁ = dω/de of
the background.

**Verdict.** No. R is the ratio of the e-slopes of ln Im L and ln ω²,

```math
R = \frac{d \ln \mathrm{Im} L / de}{d \ln \omega^2 / de} = \frac{\mathrm{Im}\, a_1}{\mathrm{Im} L_0 \cdot 2\omega_1/\omega}.
```

With the background cut to its echo mean (every series of the operator reduced to its harmonic 0, H = 0), R is 0.24 to
0.32 for k = 2 to 10, where the solved values are 0.974 to 0.936. Pairs 2 to 4 of k = 6 give 0.36 to 0.39, in rising
order where the solved order falls. R is not monotone in H: H = 2 gives 0.09 to 0.93 and H = 4 overshoots to 1.23. H =
12 is within 0.0095 of the value with every harmonic of the same block, and H = 16 and 20 are within 0.001. The closed
limit curve does not give Im L₀ either: its first tone is at 1.56 to 1.64 where the solved value is 1.07 to 1.10. All of
this is *numerical evidence*. The first-order formula of the average was not derived (section 5).

The H = 0 cut is the mean of each series, not the averaged equation of [MODE_TONES.md](MODE_TONES.md), which averages
products and the second order in the harmonics. The pencil of the cut has no root near that equation's tone (section 4),
so the negative result is about the cut and does not test that equation's R, which was not computed.

## 1. What was run

[`pull_average.py`](../solver/newmath/pull_average.py) takes the operator of
[`dot_slope.py`](../solver/newmath/dot_slope.py) at D = ∞ on a solved state and multiplies every background series (Y,
Z, E, c, uE, W, B, G) by 1 for the harmonics |h| ≤ H and by 0 above. The cut is applied in A(e, x₀ + e x₁) at each e
with the solved x₁ = dx/de, so the cut operator has its own a₁ = −ψᴴ (∂A_H/∂e) v / ψᴴ v. The root of the cut pencil is
continued from the solved one by lowering the weight t of the cut harmonics from 1 to 0 (secant predictor). The inputs
taken from the solved state are ω, ω₁ (the background's, not the cut's), the start root and x₁. Float64 throughout.

`check STATE` compares the H = all row with [pull_strength_terms.csv](../solver/newmath/pull_strength_terms.csv) at the
same block (2×10⁻⁵ relative in Im a₁) and checks that keeping every harmonic equals H = all (1×10⁻⁹ in L and a₁).
`--mutate=x1` scales x₁ by 1.01 and must make it exit 1.

## 2. R against H (*numerical evidence*)

Blocks are (J, M) = (80, 21), except k = 2 at (70, 21) and k = 10 at (96, 23). The last column is the solved R of
[pull_strength.csv](../solver/newmath/pull_strength.csv), made at (70, 29) for k = 2 and (104, 29) for k = 3 to 10. The
H = all column is the same block as the other columns, and it differs from the solved column by block, up to 0.010 (k =
9), because the (80, 21) block has not converged ω₀ at k ≥ 7 (about 10⁻⁴ relative). Compare each H with the H = all
column.

| k | H 0 | H 2 | H 4 | H 8 | H 12 | H 16 | H 20 | H all | R solved |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 0.3169 | 0.9297 | 0.9094 | 0.9730 | 0.9742 | | | 0.9742 | 0.9742 |
| 3 | 0.2954 | 0.5133 | 0.9856 | 0.9745 | 0.9548 | | | 0.9540 | 0.9540 |
| 4 | 0.2817 | 0.1198 | 1.1352 | 0.9315 | 0.9393 | | | 0.9452 | 0.9452 |
| 5 | 0.2720 | 0.0893 | 1.2341 | 0.8973 | 0.9446 | | | 0.9409 | 0.9408 |
| 6 | 0.2644 | 0.3024 | 1.2265 | 0.8901 | 0.9476 | 0.9373 | 0.9374 | 0.9381 | 0.9384 |
| 7 | 0.2566 | 0.3661 | 1.0983 | 0.8984 | 0.9454 | | | 0.9366 | 0.9371 |
| 8 | 0.2505 | 0.3903 | 0.8807 | 0.9190 | 0.9425 | | | 0.9377 | 0.9364 |
| 9 | 0.2552 | 0.4098 | 0.6526 | 0.9528 | 0.9469 | | | 0.9461 | 0.9360 |
| 10 | 0.2382 | 0.4041 | 0.3883 | 0.9640 | 0.9304 | | | 0.9374 | 0.9362 |

Table from `plot_pull_average.py`, data [pull_average_harmonics.csv](../solver/newmath/pull_average_harmonics.csv);
differences from H = all and from the solved R are printed by `pull_average.py bar`. At k = 6, H = 24 equals H = all in
every printed digit.

![R against the harmonics kept, one line per solution, k = 2 to 10](../solver/newmath/pull_average.svg)

The bar of the task is |R(average) − R(solved)| ≤ 0.01 for k = 6 to 10, with the pairs in the right order (section 10).
It is assumed, not derived, and was not changed. H = 0 misses it by 0.66 to 0.70 at k = 2 to 10. Its Im L₀ is 1.2284 at
k = 6 (solved 1.0982).

| H | R(H) − R(all), k 6 to 10 |
|---|---|
| 0 | −0.67 (k = 6) |
| 8 | −0.048 to +0.027 |
| 12 | −0.007 to +0.0095 |
| 16, 20 (k = 6 only) | −0.0008, −0.0007 |

Only H = 12 and above meets 0.01 against the same block, and H = 12 is not an average. At H = 4 the cut gives R = 1.23
at k = 6, larger than the solved 0.94, and at H = 2 it gives 0.30. A cut that overshoots and then returns has no single
reading as "the average plus a correction".

## 3. Where the change sits (*numerical evidence*)

Im a₁ at k = 6, (80, 21), split by the term of the equations that carries e (`pull_average.py terms`; the term sum
equals the harmonics' Im a₁ to 7.2×10⁻⁹ at worst, `--mutate=maskres` breaks it). Table from
[pull_average_terms.csv](../solver/newmath/pull_average_terms.csv), printed by `pull_average.py terms_table`.

| H | Im L₀ | dw | uez | pz | e2 | sum |
|---|---|---|---|---|---|---|
| 0 | 1.2284 | −30.62 | 0.97 | −0.68 | 11.16 | −19.16 |
| 2 | 1.6532 | −27.59 | −0.56 | −1.34 | −0.00 | −29.50 |
| 4 | 1.0304 | −78.00 | 0.03 | 0.64 | 2.76 | −74.57 |
| 8 | 1.1122 | −59.71 | −0.02 | −0.11 | 1.43 | −58.41 |
| 12 | 1.0955 | −63.19 | −0.04 | 0.09 | 1.88 | −61.25 |
| all | 1.0982 | −62.54 | −0.04 | 0.03 | 1.76 | −60.79 |

From H = all to H = 0 the sum changes by +41.6. `dw` = e(1 + 2u∂u)Z carries +31.9 of it (77%) and `e2` the other +9.4
(23%). `dw` is a small difference of two large parts, the explicit one and the one through the background's change:
46.2 and −108.8 at H = all, 190.9 and −221.6 at H = 0. A cut of a few percent of either part moves the sum by the whole
of its value. This is why the answer moves so much with H and why the mean alone cannot be a small correction.

## 4. What the H = 0 root is (*numerical evidence*)

The continued root at H = 0 is 0.1011 + 1.2284i (k = 6, (80, 21)), growth 0.10 against 2.10 of the first pair. The
averaged equation of MODE_TONES for k = 6 has its first tone at growth 2.1426 and Im L 1.1678
([mode_tones_table.csv](../solver/newmath/mode_tones_table.csv)). The Arnoldi search `pull_average.py roots` at (60, 17)
finds the eight roots of the H = 0 pencil nearest 2.1426 + 1.1678i: 0.6261 + 2.3607i, 0.1025 + 1.2277i,
1.1646 + 3.4927i, −0.2598 ± 0.0260i, 0.1025 − 1.2277i, 1.7063 + 4.6256i, −0.7573 + 3.1105i. None has growth above 1.71.
The control at H = all from the shift 2.1018 + 1.0982i returns the stored root 2.102433 + 1.097795i with residual
1.3×10⁻¹². The only root near the first pair's Im L is the one the continuation follows. Its R is 0.193, 0.263 and 0.264
at (60, 17), (70, 19) and (80, 21): the block has converged to 0.0011 between the last two, so the H = 0 value is not
a block effect. Table [pull_average_roots.csv](../solver/newmath/pull_average_roots.csv).

The H = 0 pencil is the mean of each series. The averaged equation of MODE_TONES averages the products in the equations
and adds the harmonics ±2d to second order, so it is another operator, and the cut pencil's roots are not its tones.
[MODE_TONES_FINITE_D.md](MODE_TONES_FINITE_D.md) section 4 (line 81) records that its model carries 35% to 42% of the
solved slope of S at finite D. At k = 6 the H = 0 cut gives 0.28 of R(all) here. The two are different quantities (a
slope of S, a ratio of slopes) and were not compared further.

## 5. The closed limit curve (*numerical evidence*)

The first tone of the closed curve alone with growth at least 1.9 above the front tone
([mode_tones_lead_6.csv](../solver/newmath/mode_tones_lead_6.csv) and the files of the other k), against the solved Im
L₀ and the tone averaged from the solved state:

| k | J | closed Im L | solved Im L₀ | averaged from the state |
|---|---|---|---|---|
| 6 | 110 | 1.5584 | 1.0982 | 1.1678 |
| 10 | 130 | 1.5895 | 1.0711 | 1.1275 |
| 20 | 260 | 1.6413 | | |
| 50 | 480 | 4.6588 (growth 3.39, probably another dot) | | |

Table [pull_average_closed.csv](../solver/newmath/pull_average_closed.csv), `pull_average.py closed`; `--mutate=dot2`
takes the second tone and moves every value by about 1. The closed curve's first dot does not approach 1 and is 0.46 (k
= 6) and 0.52 (k = 10) above the solved offset. R needs a₁, the derivative along e, which a curve of the limit alone
does not give, and the zeroth-order Im L₀ already fails. Step 3 stops there.

## 6. The continuation bar (*numerical evidence*)

The secant predictor of `cut_root` accepts a step when the root lands within TOL of its prediction and the residual is
below 10⁻⁸. Otherwise the step is halved, so TOL guards against the continuation jumping to another root of the pencil.
Its first value was 0.02 (3db18f1e2). It was loosened to 0.04 (a68bf3a62) because at H = 0 the track took about 30 steps
and the pencil's builds dominate the time. No row depends on it. At k = 6, (80, 21) the rows at TOL = 0.01 reach the
same roots:

| H | steps at 0.04 | steps at 0.01 | Im L₀ and R, 0.01 against 0.04 |
|---|---|---|---|
| 0 | 34 | 42 | equal (L₀ to 9 digits, R to 5) |
| 2 | 17 | 24 | equal |
| 4 | 6 | 7 | equal |
| 8 | 6 | 6 | equal |
| 12 | 6 | 6 | equal |

The rows at 0.01 are in the raw folder `I1326-avgpull-dh370` of choptuik-large-d-raw2 (r11). The runs at the first value
0.02 were not repeated; 0.01 is the smaller bar. Other k were not rerun at 0.01.

## 7. What is derived, checked symbolically and measured

| Claim | Status |
|---|---|
| R = Im a₁ / (Im L₀ · 2ω₁/ω), from S = (Im L)² and q = ω²/ω∞² (PULL_STRENGTH.md 1) | derived |
| The cut operator's a₁ is the e-derivative of A_H(e, x₀ + e x₁) with the solved x₁ | derived (a definition) |
| The first-order formula of the echo average | not derived (below) |
| Any symbolic check of an averaged first-order formula | none: no formula was written |
| R(H) of the table, the term split, the roots, the closed curve | numerical evidence, float64 |

Step 2 of the task (the averaged first-order formula by hand, checked with sympy) was not reached: it applied only if H
= 0 was close, and R at H = 0 is 0.26 where 0.94 is needed. The reaction term that needs the harmonics is `dw`, with the
`e2` term second. Step 3 (R from the closed curve) stopped at Im L₀ (section 5). Step 4 (finite z) depended on step 3.

## 8. What the result rules out

- The mean of each series of the background does not carry R: not at H = 0 (R 0.24 to 0.32), and not at H = 2 or 4 (R
  not monotone, 0.09 to 1.23).
- At least H = 12 harmonics carry R to 0.01 for k ≤ 10 at these blocks. The number of harmonics needed was not found
  between 8 and 12.
- The echo mean does not give the order of the pairs: R(0) of pairs 1 to 4 of k = 6 is 0.264, 0.359, 0.383, 0.389, where
  the solved R falls from 0.938 to 0.560.
- The first tone of the closed curve is not the first pair at large k: Im L is 1.56 to 1.64 against 1.07 to 1.10.

It does not rule out the averaged equation of MODE_TONES with its second-order terms as a source of R. That equation was
not solved for a₁, and its tone at k = 6 is within 0.07 of the solved Im L₀.

## 9. Not done, and wrong or missing records

- Pairs 2 to 4 of k = 5 and 7, and of k = 6 at H = 2 and 4 (section 10).
- The forecasts of rounds r2 to r6, r8 and r9 were not written before the runs. Their results are not scored against a
  forecast and none of the numbers above rests on one.
- The (80, 21) block at k ≥ 7 is not converged in ω₀. Every comparison above is to the same block.

## 10. Pairs 2 to 4

Solution 6, (80, 21), pairs 2 to 4 with the start guess at the stored root of
[pull_strength_dots.csv](../solver/newmath/pull_strength_dots.csv). Table
[pull_average_pairs.csv](../solver/newmath/pull_average_pairs.csv). Each pair is continued from H = all to H = 0.

| pair | R solved | R(all) | R(12) | R(8) | R(0) | root at H = 0 |
|---|---|---|---|---|---|---|
| 1 | 0.9384 | 0.9381 | 0.9476 | 0.8901 | 0.2644 | 0.1011 + 1.2284i |
| 2 | 0.6872 | 0.6873 | 0.6871 | 0.6870 | 0.3593 | 0.6239 + 2.3610i |
| 3 | 0.6079 | 0.6080 | 0.6085 | 0.6105 | 0.3826 | 1.1627 + 3.4928i |
| 4 | 0.5604 | 0.5605 | 0.5602 | 0.5601 | 0.3891 | 1.7047 + 4.6260i |

(Pair 1 is the k = 6 row of section 2.) The higher pairs follow the solved R to 0.003 already at H = 8, where pair 1
is 0.048 off. At H = 0 all three give 0.36 to 0.39, in the order 0.359 < 0.383 < 0.389. The solved order falls,
0.687 > 0.608 > 0.560, and the echo mean's order rises, so it misses the second part of the bar too. Pair 1's R(0) is
0.264, which continues the rise. The roots at H = 0 have growth 0.62, 1.16 and 1.70, below the solved 2.67, 3.22 and
3.78: the cut moves each root toward the imaginary axis. H = 2 and 4 were not run for the pairs. Pairs of k = 5 and 7
were not run.

## Files

| File | Command (from the root) |
|---|---|
| `pull_average_harmonics.csv` | `python3 solver/newmath/pull_average.py harmonics STATE --csv=`, then `collect CSV...` |
| `pull_average_terms.csv` | `python3 solver/newmath/pull_average.py terms STATE --csv=`, then `collect_terms CSV...` |
| `pull_average_roots.csv` | `python3 solver/newmath/pull_average.py roots STATE --csv=`, then `collect_roots CSV...` |
| `pull_average_pairs.csv` | `python3 solver/newmath/pull_average.py harmonics STATE --guess= --csv=`, then `collect_pairs CSV...` |
| `pull_average_closed.csv` | `python3 solver/newmath/pull_average.py closed` |
| `pull_average.svg` | `python3 solver/newmath/plot_pull_average.py` |

Checks, each exit 1 under its mutation: `check STATE` (`--mutate=x1`), `terms` (`--mutate=maskres`), `bar`
(`--mutate=all`), `plot_pull_average.py --check` (`--mutate=data`). `closed --mutate=dot2` is not a check: it exits 0
and writes no CSV. The states and run
logs are in the raw folder `I1326-avgpull-dh370` of choptuik-large-d-raw2.
