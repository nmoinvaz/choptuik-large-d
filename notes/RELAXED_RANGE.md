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
4. The tiling removes the cliff and not the growth: at D 50000 the residual is 73.5% faster at ks 27918, and from
   ks 27918 to 51000 it takes 3.419 times as long (slope 2.04). *Numerical evidence*, section 6.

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

One octo-double residual of the D 50000 state `start_kc260.npz`, `HP_HORIZON_RELAXED=1`, `--threads=4 --parts=8`, nice
19, one job at a time on dh610, which is shared with other jobs. Old: multidouble 09f1118. New: the same plus the
tiling (`src` equal to `release/5.1` at 0d9c688). Raw: `I1119-dh610/gate_d50000/` and `I1119-dh610/d6666_ks8600/`
(raw-data commit a98bccc40); `time_vs_ks.svg` there graphs the table.

| state | ks | build | residual | s per order | max RSS |
|---|---|---|---|---|---|
| D 50000 | 27918 | old | 4931.4 s | 0.1766 | 2404 MB |
| D 50000 | 27918 | new | 1305.7 s | 0.0468 | 2385 MB |
| D 50000 | 51000 | new | 4463.7 s | 0.0875 | 4135 MB |
| D 6666 | 8600 | old | 797.3 s | 0.0927 | 765 MB |
| D 6666 | 8600 | new | 772.0 s | 0.0898 | 765 MB |

**The cliff is gone, the cost is not linear in ks.** At ks 27918 the new build takes 73.5% less time than the old, with
the same memory. From ks 27918 to 51000 (1.827 times the orders) the new build takes 3.419 times as long: a log-log
slope of 2.04, from two points, one run each (*numerical evidence*). A pair of more than 8192 terms per factor is now
formed from tiles of at most 4096 terms, one tile product per pair of tiles, so the cost of the largest pairs grows with
the square of their size. At ks 27918 the tiles are 266 tile products and 7.9% of the CPU time. Step 1 lowers the
constant of the quadratic term; a slope nearer 1 needs a longer transform (section 7) or an NTT (#1120).

**The hp residual is not bit-identical past the cliff.** At ks 27918, 91 of the 577 entries of the new residual differ
in a bit from the old: the largest difference is 4.998e-124, which is 2.2e4 times 2^-424 = 2.308e-128 and 1.256e-119 of
max|F|. The module's contract (section 4) is a per-pair error of at most 2^-prec of the pair's smallest term, not the
bits of the term-by-term sums, so a difference of this size is expected where the old build formed 52 pairs term by
term. How the per-product errors accumulate through the Taylor recurrence was not measured. The D 50000 state is not a
ladder reference: a restart of a D 50000 run on this build needs the bit checks against stored references that AGENTS.md
names, which this issue does not do. Controls of the comparison: old against the D 6666 residual differs in all 577
entries, old against itself in none. At D 6666, ks 8600, no pair passes 8192 terms (0 tiles in all 267 profile rows) and
the new residual is bit-identical to the old (0 of 577); the 3.2% gap in time is between two runs of the same work.

Max RSS grows 1.73 times from ks 27918 to 51000 (1.83 times the orders), about linearly; step 3 measures where it goes.

**Release.** The change is in multidouble main (#209) and `release/5.1` (#210). `release/5.1` is released as 5.2.0; this
branch then pins `multidouble = "=5.2.0"` in `hp/Cargo.toml` and drops the `[patch]` to the series commits.

## 7. The digit width of the float FFT against its length (step 2)

Step 2 would raise `LMAX_LOG2` from 13 to 17, so that a pair of up to 65536 terms per factor is one convolution
instead of tiles. The float FFT of `pair()` rounds each inverse value to an integer, so its digit width b (16 bits
now) must keep the error under the rounding limit at the longer length L = 2^m. Items 1 and 2 of the required order
(bound, worst-case measurement) are done here; nothing is switched on. Raw: `I1119-mac/bound/` (202797d25).

### 7.1 What the check needs

`pair()` rounds a value z to the integer r and rejects the pair if |z - r| >= 1/4 (the pair is then formed term by
term). If the true error |z - c| (c the exact integer) is under 3/4, a pair that passes has r = c, because
|c - r| < 3/4 + 1/4 = 1. So a proved B < 3/4 makes the result exact whatever the data, and B < 1/4 also means the check
never rejects. Above B = 3/4 nothing is proved: a value may round to a wrong integer with |z - r| < 1/4 and pass.

### 7.2 The bound

Model: round to nearest in f64 with fma, no over- or underflow, u = 2^-53, a twiddle error of at most mu in modulus.
n is the most digit products of one weight (at most t), la + lb - 1 <= L.

```text
rho   = (1 + sqrt 5) u + mu          one radix-2 stage: the sum (u), the product (sqrt 5 u), the twiddle (mu)
eta   = (1 + rho)^m - 1              m stages, in the L2 norm of the transform
eps   = sqrt 2 eta (1 + u) + u       the unpacked spectra of x and y, relative to their largest L2 norm
kappa = 2 eps + eps^2 + 2 sqrt 2 n u (1 + eps)^2     the spectrum products and their fma chains
K     = n 2^(2b-2) (L + 1)           digits at full magnitude 2^(b-1), L + 1 >= 2 sqrt(la lb)
B     = K [ kappa + (1 + kappa) (u + eta) ]
```

Twiddles: mu = 5.66 u for the f64 `cos` and `sin` of the f64 angle -2 pi k / L, if libm is within 1 ulp (its accuracy
is not stated for every platform). Tables from the crate's double-double `sin_cos` (7.85 u^2) rounded to nearest give
mu = 0.71 u, hold on every platform, and gain up to one bit. `bound/fft_bound.py` computes B (hand derivation, as
section 4: *proved* given the model; the sweep of 7.3 is the numerical check).

### 7.3 Widths, proved and measured

`bound/model` is a scalar copy of `pair()` (load, forward FFT, unpack, products, inverse FFT) against an exact
Goldilocks NTT. Input: every digit at full magnitude 2^(b-1), the same slab in all t digits, y the reverse of x so the
output at la - 1 adds |.| of every term, la = lb = L/2, eight sign patterns. 672 runs (octo-double, spread 128 bits,
b = 16 to 10, L = 2^12 to 2^17, both twiddle tables): every worst |z - c| is under its B (`check.txt`).

Worst measured |z - c| over the patterns (libm twiddles; B in brackets; [n] values rounded to a wrong integer):

| L | b = 16 | b = 14 | b = 12 |
|---|---|---|---|
| 2^12 | 0.094 (8.3) | 0.0059 (0.59) | 0.00037 (0.046) |
| 2^13 | 0.156 (17.7) | 0.012 (1.26) | 0.00095 (0.098) |
| 2^14 | 0.375 (37.5) | 0.027 (2.66) | 0.0020 (0.21) |
| 2^15 | 0.81 (79.3) [230] | 0.063 (5.6) | 0.0040 (0.44) |
| 2^16 | 1.5 (167) [143278] | 0.125 (11.8) | 0.0093 (0.92) |
| 2^17 | 4 (352) [4481617] | 0.25 (24.9) | 0.018 (1.9) |

Widest b per length (bits; libm / double-double twiddles):

| L | proved B < 1/4 | proved B < 3/4 | measured < 1/8 | measured < 1/4 |
|---|---|---|---|---|
| 2^12 | 13 / 13 | 14 / 14 | 16 / 16 | 16 / 16 |
| 2^13 | 12 / 13 | 13 / 13 | 15 / 16 | 16 / 16 |
| 2^14 | 12 / 12 | 13 / 13 | 15 / 15 | 15 / 16 |
| 2^15 | 11 / 11 | 12 / 12 | 14 / 14 | 15 / 15 |
| 2^16 | 10 / 11 | 11 / 12 | 13 / 14 | 14 / 14 |
| 2^17 | 10 / 10 | 11 / 11 | 13 / 13 | 13 / 14 |

The control: one bit wider than the measured width fails at every length (16 bits reach 0.375 at 2^14 and misround
from 2^15).

### 7.4 What follows

1. The proof gives 14 bits only at 2^12. The shipped 16 bits at 2^13 are not proved either (B = 17.7, or 10.7 with
   double-double tables; measured 0.156 and 0.109), and the 1/4 check is what protects them.
2. B sits about 100 times above the measured worst at every length and width: the proof adds every rounding in the
   same direction. Whether the roundings can align that far is not shown, so a tighter bound is open, not excluded.
3. At D 50000 the spread cut keeps blocks under 5920 terms, so the largest pair at ks 27918 is 11839 terms (L = 2^14)
   and at ks 51000 L <= 2^15. L = 2^16 and 2^17 matter only for D 100000.
4. Narrower digits cost more digits (t = 36 at 16 bits, 40 at 14, 44 at 13, 52 at 11). `bound/cost_model.py` (the
   crate's `pair_cost`), ns per product term, spread 128, octo-double, tiles of 4096 at 16 bits 3.49:

| L | 16 bits | 14 | 13 | 12 | 11 |
|---|---|---|---|---|---|
| 2^13 | 3.49 | 4.08 | 4.53 | 5.00 | 5.63 |
| 2^14 | 1.79 | 2.09 | 2.32 | 2.56 | 2.88 |
| 2^15 | 0.92 | 1.07 | 1.19 | 1.31 | 1.48 |
| 2^16 | 0.48 | 0.55 | 0.61 | 0.68 | 0.75 |
| 2^17 | 0.25 | 0.28 | 0.31 | 0.35 | 0.39 |

   Narrower digits (14 to 11 bits) cost 1.2 to 1.6 times per pair and stay 1.2 to 9 times under the tiles at 2^14
   and above.

### 7.5 The width rule

Open. The widths are not applied, `LMAX_LOG2` stays 13, and a pair of 2^13 or fewer terms keeps its digits, so the bits
of the stored references (D <= 8000, ks <= 8600) do not change. The options put to the coordinator: (A) hold, measure
step 1 in hp first; (B) the proved widths above 2^13 (11 to 13 bits, double-double tables); (C) a measured rule above
2^13 (worst measured under 1/8, libm / double-double tables: 15 / 15 bits at 2^14, 14 / 14 at 2^15, 13 / 14 at 2^16,
13 / 13 at 2^17), a margin of 2 under the check but no proof; (D) an NTT
(#1120). This section gets the chosen rule when there is one.
