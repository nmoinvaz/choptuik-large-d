# Review of the certified solutions at D 175 and D 150 (#89, `wip/i89-points-review`)

Review of the two single-dimension certificates of [A_all.md](A_all.md) section 6, made by
`solver/inner_conv/nk_point.py`. I had not worked on that program. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

The two certificates hold up. No error was found in the bounds or in the runs.

- All 16 bounds that `nk_point.py` uses at e = 1/(D−2) > 0 hold by hand (section 2).
- A second program encloses the residual, 40 sample columns and the column of ω at D = 175 and at D = 150. Each is
  below what the certificate printed, and the closing inequality and Δ follow (section 6).
- The rerun at D = 175 gives the stored run again (section 4), and the full solver's rows lie inside both intervals
  (section 5).
- Four mutations are all caught (section 7).

What rests on less: the bound C of the second derivative and the class bounds of the columns that were not sampled
rest on the derivation of section 2 and on `nk_point.py`. The second program does not prove them a second time.

Toward lower D, the column next to the block needs about J = 100 at D = 140 and J = 116 at D = 130 (section 8,
numerical evidence).

## 1. What was checked, and what is shared

- Every bound `nk_point.py` uses at e = 1/n = 1/(D−2) > 0, rederived by hand from the equations of A_all.md section 6
  (section 2).
- `solver/inner_conv/review_points_89.py` (section 3) takes the center each certificate saved and finds the residual
  and 40 columns of I − X·DF in balls, by a recursion in the power of u. It shares no code with `nk_point.py`,
  `nk_fixed.py` or `nk_cert.py`. It shares the equations, the center and the norm. Its X is its own float64 inverse.
- It does not bound the second derivative. The closing inequality takes C from the certificate, so C rests on
  section 2 alone.

The runs under review used `nk_point.py` at 127a62bd8 (hash 653ff95e8380 in their logs). The file on main differs by
the `--cut` option. The bounds of a run without it are unchanged.

## 2. The bounds at 1/n not 0

Line numbers are those of `nk_point.py` on main. "Holds" means that I derived the bound, or a larger one, myself.

| # | bound | lines | holds |
|---|---|---|---|
| 1 | E exists and is the only fixed point near the iterate: ‖Φ′(E)‖ ≤ q on a ball of radius ‖Φ(E₀)−E₀‖/(1−q) | 79–80 | yes |
| 2 | the error of E carried into c, W, Z, P | 81 | yes |
| 3 | ‖A_e‖ ≤ 1+e, ‖B‖ ≤ 1/ρ, ‖H‖ ≤ 1; \|A_e\| ≤ Amax at odd μ | 83, 324 | yes |
| 4 | the equations of DF, with the 1/n terms Y₁, Z₁, R₁ and the column of ω | 89–91, 109–127 | yes |
| 5 | d₀, β, Op, opz | 215–216 | yes |
| 6 | R: \|X F\| on the block, the norm outside it, the error of cZ | 321–323 | yes |
| 7 | a column held by the matrices (block, next to it, up to M₂): \|X(Kh)\| on the block plus the rest | 325–326 | yes |
| 8 | the paths that leave the harmonic box, and those that come back into the block | 341 | yes |
| 9 | the paths that end above the power N₁ | 341 | yes |
| 10 | the errors of the fields in a column (errf) | 327 | yes, see below |
| 11 | the rounding of the matrix products (errV) | 327–330 | yes |
| 12 | the column of ω | 344–346 | yes |
| 13 | high powers, j ≥ J+2 | 348 | yes |
| 14 | high harmonics past M₂, j ≤ J+1 | 349–356 | yes |
| 15 | the second derivative, by Cauchy's estimate | 362–366, 167–180 | yes |
| 16 | R + (Z−1)r + Cr²/2 < 0, Z + Cr < 1, Δ = 2π/(ω ∓ r) | 379–381 | yes |

**Row 1.** For a change k of E the change of Φ is H(Z₁·B(W·Ik) + R₁k) with Z₁ = e u(1+e₁uE)Z and R₁ = e₁u(P−2E). Its
norm is at most ½‖Z₁‖‖W‖ + ‖R₁‖ because ‖Ik‖ ≤ (ρ/2)‖k‖ and ‖B‖ ≤ 1/ρ. The code's q is above that, and the ball check
on line 80 asserts that q holds at the far side of the ball.

**Rows 7 to 9 (the columns next to the block).** No separate estimate serves them. The column (j, μ) with j = J+1 is
computed by the matrices like a block column, and X′ is the identity outside the block. A path that leaves the harmonic
box |μ| ≤ L_m has shifts of total size at least L_m+1−m, and 2L_m+2−m−M if it returns to the block. A path above N₁+1
cannot come back, since Z₁ carries a factor u and only the last B lowers the power.

**Row 10.** The term for the rounding of ω counts two factors 1/ω, and a path has more. The relative error of the
float ω is at most 1.1×10⁻¹⁶, so about a hundred factors stay under the 10⁻¹³ added beside it. It holds numerically.

**Row 13.** Every term of Kh sits at a power of at least j−1 ≥ J+1, outside the block. There |A_e| ≤ 1/(2J+3)+e and
‖Id‖ ≤ ρ‖d‖/(2(J+3)).

**Row 14.** Paths that shift the harmonic by at most k−1 end at |μ| ≥ M₂+2−k, outside the block for k ≤ M₂+1−M. There
B·A_e without e is at most 1/(2x) + 1/x² with x = (M₂+2−k)ω. The part with e is at most e·min(1, (2p+1)/x) at the final
power p ≤ J+1+q, and q ≤ y^q/(exp(1)·ln y) turns the rise q into a weighted norm. Longer paths are bounded by the
weighted norms, and those that land in the block carry |X′A_e|. Each term decreases with |μ|, so μ = M₂+2 is the worst.

**Row 15.** With |h| ≤ r₂ complex, |2j+2+iμω| falls by at most the factor 1−r₂/ω. `grow` solves a majorant with
positive coefficients for the change of E, and it is a contraction. Cauchy's estimate on two circles of radius
(r₂−r)/2 then gives 4·sup/(r₂−r)².

The five classes (block, held by the matrices, high powers, high harmonics, ω) cover every column. Only μ > 0 is
computed, since X′ commutes with the reflection μ → −μ.

## 3. The second program

`solver/inner_conv/review_points_89.py check` works from the equations of A_all.md section 1.

- **Fields.** Each is a series in u whose coefficient at a power depends on lower powers only, so no fixed-point
  iteration is needed. The coefficients up to u¹⁵⁰, with harmonics up to 180, are balls at 128 bits.
- **Powers left out.** A contraction at a larger radius X₁ρ shows that E exists and lies close to its first 150
  powers. The residual past u¹⁵⁰ is bounded from norms at a second, larger radius. The program searches for both
  radii and fails if none closes.
- **Columns.** The derivative obeys the same recursion. A column keeps 70 powers past its own, and the rest is bounded
  by the operator's norm at X₁ρ.
- **X.** A float64 inverse of the block matrix that the script builds itself. Its product with a ball vector carries a
  bound for the radii and the rounding.

It checks that \|X·F\| is below the certificate's R, and that each of 40 sample columns and the column of ω lies below
the bound printed for its class (with the rounding of the printed digits). The sample holds ten columns of the block,
ten next to it, ten more that the matrices of `nk_point.py` hold and ten past them. It then recomputes the closing
inequality and Δ from those parts.

At D = 175 it also reads the bound of every column that `nk_point.py` computed, recorded by `dump`, which runs that
program unchanged. It checks that no column j ≤ J+1, μ ≤ M₂ is missing, that the printed maxima are theirs, and that
each sample column lies below its own recorded bound.

## 4. The rerun at D = 175

`nk_point.py` with the settings of the run under review, on an Apple M3, one thread, at main's file:

```sh
cd solver/inner_conv
python3 nk_point.py d175.json 175 76 31 --M2=141 --d1=28 --Jc=130 --Mc=71 --rho=41/1024 --goal=1e-27 --save=OUT.json
```

`d175.json` is the start the certificate was made from (folder `I361-box4-win2` of the raw-data repository).

It closes and exits 0 (1351 s, peak memory 5.5 GB). With carriage returns removed from the stored log, every line
after the first is the same but for the times. The first line differs in the hash of `nk_point.py` and in the paths.
The saved center is byte for byte the stored one (sha256 688252905bc8a59e…).

So the run is reproduced, with the same interval Δ(175) = 1.702296195606 ± 3.45×10⁻¹³. This repeats the certificate's
own code and arithmetic. It is no independent check of them.

## 5. The full solver's rows

`review_points_89.py delta` compares 2π/ω of each saved center with the row of `hp/data/delta_all.csv` at that D, both
in exact decimals. The rows come from `hp/`, which shares no code with `nk_point.py`.

| D | the row's Δ | row − center | the radius allows | row − printed Δ | printed ± |
|---|---|---|---|---|---|
| 175 | 1.702296195606189383303025 | 1.8×10⁻²⁷ | 1.6×10⁻¹³ | 1.9×10⁻¹³ | 3.45×10⁻¹³ |
| 150 | 1.711867026613914795203557 | 2.6×10⁻²⁷ | 3.8×10⁻¹³ | −8.5×10⁻¹⁴ | 4.63×10⁻¹³ |

Both rows lie inside the certified intervals, and both runs exit 0. With `--mutate=shift`, which moves the center's ω
by 10⁻¹⁰, each exits 1.

## 6. The second program's results

Both runs pass every check and exit 0 (D = 175 in 2956 s with 2.5 GB, D = 150 in 2906 s with 3.0 GB, one thread).

The residual is |X·F| ≤ 9.7×10⁻¹⁶ at D = 175 and 1.1×10⁻¹⁵ at D = 150. The certificates have R = 8.80×10⁻¹⁵ and
1.72×10⁻¹⁴, which also carry the errors of their arithmetic.

The sample columns, each an upper bound, are in
[review_points_89.csv](../solver/inner_conv/data/review_points_89.csv). The largest of each group, with the bound that
the certificate printed for its class:

| group | columns | D = 175, column (j, μ) | bound | D = 150, column (j, μ) | bound |
|---|---|---|---|---|---|
| block | 10 | 0.1238 (76, 1) | 0.1436 | 0.1257 (84, 1) | 0.1562 |
| next to the block | 10 | 0.8853 (77, 1) | 0.9076 | 0.9238 (85, 1) | 0.9575 |
| more held by the matrices | 10 | 0.2840 (76, 45) | 0.9076 | 0.3245 (84, 45) | 0.9575 |
| high powers | 5 | 0.6084 (78, 1) | 0.7392 | 0.6256 (86, 1) | 0.7645 |
| high harmonics | 5 | 0.0393 (77, 161) | 0.9476 | 0.0361 (85, 191) | 0.9089 |
| the column of ω | 1 | 2.1×10⁻⁷ | 0.011 | 2.3×10⁻⁷ | 0.020 |

All 82 are below their class bound, and at D = 175 each sample column with j ≤ 77 and μ ≤ 141 is below the bound that
`nk_point.py` computed for that column. The values hold the bound of the powers not computed, about 3×10⁻⁴ at D = 175
and 10⁻³ at D = 150: the column (0, 1), which is almost zero, comes out as that much.

At D = 175 all 5538 columns with j ≤ 77, μ ≤ 141 are recorded. The printed maxima of the block and next to it are
theirs, and the two other printed bounds are the recorded ones.

With Z, C and R of the certificates the closing inequality holds again: R + (Z−1)r + Cr²/2 = −8.3×10⁻¹⁵ with
Z + Cr = 0.9506 at D = 175, and −1.2×10⁻¹⁴ with 0.9715 at D = 150. At D = 175 they are the recorded ones; at D = 150
they are the printed ones rounded up. The radius then gives Δ = 1.702296195606 ± 3.45×10⁻¹³ and
1.711867026614 ± 4.66×10⁻¹³, the printed intervals but for the rounding of r at D = 150.

In the sample the high-harmonic columns are twenty times or more below their class bound, which is what sets Z at
D = 175. The column next to the block is within 0.02 to 0.04 of its bound.

## 7. Mutations

Each run stops at its first failure.

| `--mutate=` | what is broken | caught by | exit |
|---|---|---|---|
| `no_euZ2` | the term e·u·Z²/2 of P is dropped | residual outside the block 2.1×10⁻⁸, R is 8.80×10⁻¹⁵ | 1 |
| `no_Ae` | the 1/n term of A_e is dropped from the residual | residual outside the block 8.1×10⁻⁸ | 1 |
| `shift` | the center's coefficient (3, ±1) is moved by 10⁻¹⁰ | \|X·F\| = 2.0×10⁻¹⁰ | 1 |
| `drop_column` | the largest recorded column next to the block, (77, 1), is left out | the columns are not all there | 1 |

All four are at D = 175, and all are caught by the second program. `nk_point.py` cannot catch a moved center in this
way: the center it is given is only the start of its own Newton iteration.

## 8. What D = 140 and 130 would need

`review_points_89.py estimate` computes the two columns (J+1, 1) and (J+1, 3) as section 3 does, at a chosen D and
block, with the center taken from a nearby D. These are single columns at a center that is not the certificate's, not
a bound of Z: numerical evidence. The values are in
[review_points_89_estimate.csv](../solver/inner_conv/data/review_points_89_estimate.csv), with M = 31.

Column (J+1, 1):

| D | J = 76 | J = 84 | J = 100 | J = 116 |
|---|---|---|---|---|
| 175 | 0.885 | | | |
| 150 | | 0.926 | | |
| 140 | | 0.983 | 0.873 | |
| 130 | | 1.060 | 0.943 | 0.865 |

The first two rows are controls. The column computed from the other D's center is 0.8847 at D = 175 and 0.9260 at
D = 150, against 0.8853 and 0.9238 from the certificate's own center (section 6).

The certificate's bound of this class was above the column by 0.022 at D = 175 and by 0.034 at D = 150. With such a
gap:

- **D = 140:** J = 84 gives a bound of 1.01 to 1.02 and fails. J = 100 gives 0.90 to 0.91.
- **D = 130:** J = 100 gives 0.97 to 0.98, which leaves little room. J = 116 gives 0.89 to 0.90.

The other constraint is the class of high harmonics. With M₂ = 141 its bound went from 0.8447 at D = 200 to 0.9476 at D
= 175 (both at J = 76, the first from `cert200.log` of the same raw folder), and it set Z at D = 175. At D = 150 it was
0.9089 with M₂ = 171. It was not estimated here. In the sample its columns are far below the bound, so a sharper bound
there may cost less than a larger M₂.

The D = 150 run had J = 84 and M₂ = 171 and took 7146 s on the machine that made it, against 3952 s for D = 175. The
time and memory at J = 100 or 116 were not measured.

## 9. In A_all.md

- Section 6 says that the runs at D = 175 and 150 have had no independent review and no second program. That sentence
  and the status table can now point to this note, with the limits of the verdict: no second proof of C or of the
  classes beyond the sample.
- The same paragraph gives the growth of the first columns next to the block as 0.83, 0.91 and 0.96 toward lower D. The
  third is at J = 84, the first two at J = 76, so at a fixed block the growth is larger than it reads. At J = 84 the
  column (J+1, 1) goes from 0.92 at D = 150 to 0.98 at D = 140.
