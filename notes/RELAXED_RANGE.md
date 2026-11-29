# RELAXED_RANGE: the cost of form S's relaxed series product at large D, and the tiling that removes its cliff

Issue #1119, from 2026-11-28. Status words as in AGENTS.md. Every number below comes from a log in the raw-data folder
`I1119-dh610/` (commit c166522bf) or `I1119-mac/`, or from a test output named beside it. The change is multidouble's
`series::mullow` on branch `perf/relaxed-range` (nmoinvaz/multidouble#209).

## 0. Verdicts

1. The issue's hypothesis (skip blocks far below the result's precision) is refuted: the exponent spread of the series
   is at most 128 bits and the fitted slope is 0 on every lane, so no block lies below the precision. *Numerical
   evidence*, section 1.
2. The cost has another cause. `mullow_pairs` formed any block pair of more than 2^13 = 8192 terms term by term
   (`la + lb - 1 > 1 << LMAX_LOG2`), while `cost()` priced it as an FFT. At D 50000, ks 27918, one such pair in each of
   the 52 squares of side 8192 takes 15938.8 s of the 16066.1 s of those squares (77% of all per-call time).
3. The fix tiles such a pair into FFT pairs of at most 4096 terms per factor and prices the tiles in `cost()`. The
   result differs from the term-by-term sums only by the expansion's rounding; the tiles add at most `T_k 2^-14` of
   the precision's unit to the error (section 4, *proved* given the per-pair bound of the module doc).

## 1. The profile

One residual of the D 50000 state (`ladder/D50000/jump/start_kc260.npz`) through hp at c21ba40d, octo-double,
`HP_HORIZON_RELAXED=1`, 18 threads at nice 19 beside other jobs (the harness reads only `--key=value` flags, so the
`--threads 4` given was ignored), with multidouble instrumented per square (`MD_SERIES_PROFILE`,
`I1119-dh610/prof.patch`). Wall times are inflated; compare shares.

| ks | residual | squares of side 8192 | their share of per-call time | direct pairs | direct time |
|---|---|---|---|---|---|
| 21000 | 376.8 s | 52 | 3% | 0 | 0 s |
| 27918 | 1941.9 s | 52 | 77% | 52 (1 per square) | 15938.8 s of 16066.1 s |

By side at ks 27918, the levels 2^4 to 2^12 cost 2% to 3% each of the 20847.8 s summed per-call time; 2^13 costs 77%.
At ks 21000 every level costs 9% to 13% each, and the 4617-term squares of the top level 3%.

At ks 27918 the top square is (8193, 8193) with n = 11535 outputs, so its operands keep 8192 terms. The spread cut
leaves blocks of up to 5920 terms, so the two largest blocks pair to 11839 > 8192 terms: 1.76e9 terms over the 52
squares, at about 6 µs per term against about 5 ns for an FFT pair of 4096 terms (Mac replay of the dumped exponents,
`I1119-dh610/replay_mac.log`: about 40 s for the square with the direct pair against about 0.1 s for a square of
4096). At ks 21000 the square has 4617-term operands, every pair is under 8192 terms and none is direct.

## 2. The cause

`plan()` decides whether a pair is within `T_MAX` digits. `mullow_pairs` also sent every pair of more than 8192 terms
(the FFT tables end at `LMAX_LOG2` = 13) to `direct()`. `cost()` priced a pair as direct only when `plan()` was `None`.
The planner therefore chose slopes and blocks for the FFT price of a pair that was then formed 300 times slower.

## 3. The change

```
pair of la x lb terms, first output o, outputs below n
├── plan() is None (too many digits)        direct, priced PROD_S per product      (unchanged)
├── la + lb - 1 <= 8192                      one convolution                        (unchanged)
└── la + lb - 1 >  8192                      tiles: i0 = 0, 4096, ..  j0 = 0, 4096, ..  with o + i0 + j0 < n
                                             each tile: pair() with the pair's frame and spread,
                                             absolute starts xa.start + i0, xb.start + j0
```

`tiles()` enumerates the tile pairs for both `cost()` and `mullow_pairs`, so the price and the dispatch agree by
construction. A tile that misses the 1/4 check is formed term by term on its own (`Stats::fallback`). `Stats::tiles`
counts the tile pairs. Controls: `MUT_DROP_TILE` leaves out the first tile; `MUT_NO_TILE` restores the old route.

## 4. The error bound

The pair's integers X_i = a_i 2^(s i + W - F) are rounded per coefficient in `load`, from the pair's frame F and
absolute index. A tile uses the same frame, spread and index, so each X_i is the integer the whole pair would use, and
the tiles' exact weights sum to the pair's. The module doc's per-pair claim is that, with the convolution exact (the
1/4 check), the terms err by 2^-prec of the pair's smallest term or less. For a tile of at most 4096 terms per
factor:

1. Weights below `q0` are not formed. `plan()` takes `q0` with the margin 14 + lg bits, lg = log2(t min(la, lb)) of the
   tile, so by that margin a tile drops at most 2^-(prec+14) of the pair's smallest term (its scaled exponents lie
   within the parent's spread). An output index meets at most T_k = ceil(min(la, lb) / 4096) tiles: the dropped part is at most
   T_k 2^-(prec+14) of the smallest term, which is at most T_k 2^-(prec+14) sum_i |a_i| |b_(k-i)| (zero if the pair
   has no term at k). T_k <= 16 for blocks up to 65536 terms.
2. Each tile's integer at k is added into the accumulator in exact chunks (double, quad) or cut into eight 53-bit
   parts with 2^-424 of its value dropped (octo). The values of the tiles at k sum in absolute value to at most
   sum_i |a_i| |b_(k-i)|, so these cuts total at most 2^-prec of that sum, whatever T_k is.
3. The accumulator's final rounding is unchanged.

So the tiled product errs from the exact sum by at most (1 + T_k 2^-14) 2^-prec sum_i |a_i| |b_(k-i)| plus the
unchanged final rounding. *Proved* (by hand) given the per-pair claim; the exactness of each tile's convolution is the
1/4 check at run time, as for any pair. A tile pair has at most 2 4096 - 1 = 8191 terms, inside the tables.

## 5. Tests

`cargo test --release --test series mullow_tiled` and `--lib tile_tests`, each with controls that fail.

| check | what it shows | control |
|---|---|---|
| `tiles_cover_each_term_once` | each term (i, j) with o + i + j < n of a pair is in exactly one tile, no tile has more than 4096 terms of a factor, none starts at or past n | the first tile left out fails the cover |
| `cost_prices_tiles_as_convolutions` | `cost()` of the 8192 x 8192 pair equals the sum of `pair_cost` over `tiles()`, under 5% of the term-by-term price; a pair too wide in digits is priced `PROD_S` per product | |
| `mullow_tiled` | five planted pairs of 8192 to 9000 terms (the D 50000 square at ks 27918, rate 0.02 bits per index, 11535 outputs; flat; mismatched rates both ways; unequal lengths cut by n) at the outputs around every multiple of 4096 and six random ones, against the octo-double sums relative to sum \|a_i\| \|b_(k-i)\|, with `direct` = 0, `fallback` = 0, tiles > 0, `max_frac` < 1/4 | `MUT_DROP_TILE`: error 1.0; `MUT_NO_TILE`: `direct` 1, tiles 0 |

Measured at the sampled outputs (bounds 1e-30, 1e-60, 1e-120):

| expansion | tiled pairs, worst of five | 4096 x 4096 (one convolution, no tile) | naive sums in the expansion, worst of five |
|---|---|---|---|
| double-double | 6.1e-33 | 3.6e-33 | 3.4e-30 |
| quad-double | 1.4e-65 | 8.6e-66 | 7.0e-63 |
| octo-double | 4.1e-128 | 3.5e-128 | 0 (the reference itself) |

The tiled and the term-by-term products are not bit-identical: most sampled lanes differ in a bit (111 of 120 to 133 of
144 per case in double-double, 118 of 120 to 141 of 144 in quad-double, all in octo-double). The naive sums in the
double- and quad-double expansions err 8 to 920 times more than the convolution (the expansion's accumulator rounds
at every term), and in octo-double the convolution's difference from the naive sum, 4.1e-128, is 1.7 times
2^-424 = 2.4e-128, the precision's rounding, as for a pair under 8192 terms. This matches the
module doc: the bits differ from the naive sums' by about the expansion's rounding.

Timing and residual checks in hp follow in section 6.

## 6. Timings and the hp residual

To follow.
