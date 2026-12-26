# Review of the third solution's all-harmonics certificate at D = ∞ (#361, P10)

Reviewed: [A_all_third.md](A_all_third.md) and its code at commit 6d2c8c950: the chain from Z, Y0, |A|, K to the ball
and to Δ, `close`, the center and Y0, the window and far classes at ρ 1/56, block (101, 103, 102), κ (5, 6, 16), and
`third_361_run.py`. Not redone: the double-double block ([A_all_second_nk_review.md](A_all_second_nk_review.md)). Code:
`solver/inner_conv/third_review.py` (own code; only `program` calls `nk_second.Bounds`, to read its bounds) and
`third_review_block.py`. Status words as in [AGENTS.md](../AGENTS.md). Every number is printed by those scripts on the
files of the run (center sha256 a96773da, `nk_third.json`). The parts that need the inverse of size 21115 ran on the
machine that keeps it (§10). The findings of §1 have been answered (§11).

## 1. Verdict

**The claim stands for what the program proves: F = 0 in the κ-weighted ball of radius r_max about the center.** No
wrong bound was found in Z, Y0, |A|, K, the window, the far classes or `close`. One quoted number is short, two
statements need care. Ranked:

1. **Wrong bound, small: the error of Δ.** The record's enclosure is [1.385298617681463145339104929,
   1.385298617681463145339105955] (radius 5.128×10⁻²⁵ about …05442). The note prints the midpoint to 25 decimals
   (…391054, a rounding of 4.2×10⁻²⁶) and quotes ± 5.2×10⁻²⁵: the far end is 5.55×10⁻²⁵ away. Print
   1.38529861768146314533910544 ± 5.2×10⁻²⁵ (far end 5.15×10⁻²⁵) or quote ± 5.6×10⁻²⁵.
2. **Gap in the statement: two balls.** "Exactly one zero in the ball of radius 1.18×10⁻²²" is for F in the κ-weighted
   norm of (Y, c, ω), c an unknown. For the original problem (c the Volterra solution of Y) the radius in \|Y − Ȳ\|₁ +
   \|ω − ω̄\| is r_orig = 4.6×10⁻²⁴. `verify` stopped before computing it, and `close` lacks it.
3. **Gap in the argument: provenance.** `close` cannot know that its record belongs to its center: the sha256 in
   `nk_third.json` is that of the file named on its command line, and a missing `probe_ok` counts as true.
4. **Gap in the argument: the far lemmas' conditions** (§5) are checked by no line of `nk_second.py`. They hold, with 27
   powers and a factor 7 in harmonics to spare.
5. **Wording.** "The window scans five powers past the block" (§3): Jw is 130, 29 past 101; five is the forecast
   script's range. κ_in 5 and κ_o 6 are not powers of 2, where A_all_second.md §3 says all three are; the `--dd` path
   needs none. "Scaled ℓ¹ norm" leaves out the κ weights. The controls' records (§9) do not say what they are.

Margins: |A| K Y0 may grow by 18.97 before p(r) < 0 fails as r → 0, and Z by 0.1044.

## 2. The chain

Space ‖x‖ = ‖Y‖₁ + Σκ_p|c_p| + |ω|, κ_in 5 (block), κ_o 6 (p ≤ J_B outside it), κ_f 16 (p > J_B). A† = A_B ⊕ I, A_B an n
× n matrix, n 21115. From ‖A†F(x̄)‖ ≤ Y0, ‖I − A†DF(x̄)‖ ≤ Z < 1 and ‖A†(DF(x) − DF(x̄))‖ ≤ |A| K(r)‖x − x̄‖ on B(x̄,
r), p(r) = |A| K(r) r² − (1 − Z) r + Y0 < 0 on [r_min, r_max] gives exactly one zero of F in B(x̄, r_max), inside B(x̄,
r_min). p is convex, since K has nonnegative Taylor coefficients in r.

- **A injective.** Z < 1 makes A†DF(x̄) invertible on ℓ¹, so A† is onto, so the square A_B is onto, so invertible.
  A_all_second.md §3 says A† is injective because A_B is invertible and does not show the latter; this does.
- **K.** `chain` sums over the ordered pairs of the factors A, c, B, c, Y of G_Y (c has size 1/κ_min, Y 1, ω gives A′ or
  B′, twice A″ or B″) and the three factors of G_c (weight κ_max). It equals `Kbound` and `close`'s K, relative
  difference 0 from r = 0 to 0.01 in fractions: K(0) = 1638.1866, K_c 1.3 of it. Only κ_min 5 and κ_max 16 enter.
- **Radii.** With the record's Z, Y0, |A| and 1 + 10⁻⁹ on K, p < 0 on [1.6464×10⁻²⁴, 1.2160×10⁻²²] (bisection), which
  holds the record's [1.6788×10⁻²⁴, 1.1885×10⁻²²]. Y0 may be up to 3.216×10⁻²⁴.
- **Reality.** S x(j, μ) = conj x(j, −μ) maps F to F and fixes the center (`BlockDD` asserts it; Y(0,1) is exactly
  imaginary, so F_ω = 0) and the norm. The zero is unique in an S-invariant complex ball: Y real on the circle, ω real.
- **Original equations.** F_c = 0 in ℓ¹ is c = 1 + ¼C(Y²c), whose only solution is exp(¼∫Y²). The converse is the lemma
  of A_all_second.md §7: `chain --fres` gives r_orig 4.64×10⁻²⁴ at r_max (\|F_c\|₁ 9.107×10⁻²⁷); the zero is within
  1.7×10⁻²⁴.
- **Δ.** ω ∈ [ω̄ − r_min, ω̄ + r_min], ω having weight 1. Radius 5.128×10⁻²⁵ (record 5.18×10⁻²⁵, 1% added). Finding 1.

## 3. `close`

Z, Y0, |A| are floats in the record (exact JSON round trip) with the program's 1 + 10⁻⁹ per sum, and `close` adds 1 +
10⁻¹²: all upward. It takes the norms of Ȳ, c̄ from the integers with each modulus rounded up, tests the grid
10^(−e/40), e 80 … 1199, in fractions, and refuses a record with `dd.check_ok` or `probe_ok` false.

## 4. The center and Y0

`fresidual` forms F(x̄) in ball arithmetic (450 bits, rows as `fmpz_poly`/`acb_poly` in the harmonic), every row.

| ℓ¹ norm of | block rows | in all | rows outside the block, weighted (κ_o, κ_f) |
|---|---|---|---|
| F_Y | 2.8008×10⁻³⁴ | 1.0552×10⁻²⁵ | |
| F_c | 6.3638×10⁻⁵⁵ | 9.1068×10⁻²⁷ | |
| part of Y0 | | | 1.604374×10⁻²⁵ |

These are the note's regions. The record's Y0 is 1.6957×10⁻²⁵, so the block's rows give 9.13×10⁻²⁷ (an average v of
3.3×10⁷ on F_Y's 2.8×10⁻³⁴). That sum needs v, the column sums of \|A\|:
`third_review.py y0 fres.npz KEEP/v.npz nk_third.json` finishes it: the block rows give 9.1342×10⁻²⁷ and Y0 is
1.695716×10⁻²⁵, the record's value to seven digits (exit 0).

## 5. Settings

`settings` forms the four far classes from the center by my sums: 0.529070666, 0.456665339, 0.714737438, 0.701303635,
the record's …668, …340, …438, …636 less the program's 1 + 10⁻⁹ (exit 0). Conditions at Jw 130, Mw 1000, hw(c) 131:

| lemma | condition | value | checked by |
|---|---|---|---|
| block entries | ME = MB + hw(c) covers the inner harmonics, rows 1 … JB + 1 | 234 | by construction, line 77 |
| window grid | R ≥ Jw + 2Jc − 1, Mg ≥ Mw + 3Mc | 436 ≥ 431, 1528 ≥ 1393 | `assert` in `corr`, line 329 |
| far j | Jw ≥ JB + 2, so rows ≥ j0 − 1 are outside the block | 130 ≥ 103 | nothing |
| far μ, Y rows | Mw + 1 − 2 hw(c) > MB, and > 0 (the divisor `gm`, line 1011) | 739 > 103 | nothing |
| far μ, c column | Mw + 1 − hw(Z), Mw + 1 − hw(Y) − hw(c) > MB | 739 > 103 | nothing |
| profiles | Mw − 1 − hw(P), Mw − 1 − hw(Y²) > NB (the same for every \|μ0\| > Mw) | 737 > 102 | nothing |

A `gm` ≤ 0 would drop the class out of the maximum. Proposed before line 1011:
`assert Mw + 1 - 2 * Mc > B.MB and Mw - 1 - hw(s.PA) > B.NB and Jw >= B.JB + 2`. **No column outside the window exceeds
the far bounds**: a column with j0 > 130 reaches rows ≥ 130 > 101, one with \|μ0\| > 1000 reaches harmonics ≥ 737 > 103,
so the weights are the plain κ_o, κ_f, the lemmas of A_all_second.md §5.4 apply and the profile sums do not depend on
μ0.

## 6. Columns outside the block

`columns` forms DG e_k in ball arithmetic, and again with every operand its modulus (my path sum), and compares with the
bound `Bounds.window` or the far class gives for that column.
- Small block (20, 21, 20), its own inverse, v-weighted rows included: 17 columns past it: all below the bound, my path
  sums equal its arrays to 10⁻⁶ (exit 0).
- Real block, rows outside it (v = 0: no inverse here): 30 columns, 21 in the window ((102, ±1), (0, ±104), (102, 0), …)
  and 9 past it (j0 = 131, 140, 150; \|μ0\| = 1001 … 1003). All below, path sums equal the program's to 10⁻⁶. Past the
  window the largest ratio is 0.945 (Y (0, 1001): 0.6751 of 0.7147).
- The block rows carry v. Y (102, −1), the column of Z: tail 0.2979, block rows 0.2757 unweighted, so the run's 0.8956
  means v ≈ 2.17 on its dominant row. c (0, ±104): tail 0.4786, block rows 0.1646, so tail + 2 × block = 0.808, the
  forecast's 0.815 (weight 2 where no smaller block had v); the run's 0.710 means v ≤ 1.41 on the rows hit, at the
  block's edge in μ. The note's explanation is consistent, not proved without v: `program --v=KEEP/v.npz`, then
  `columns --which=big_v --v=KEEP/v.npz` (exit 1 above the program's bound).

## 7. The block

`third_review_block.py` (its docstring: the order of A's real coordinates, the method, the rounding bound) forms DF e₊
in ball arithmetic, weights it, takes its real form, forms A·DF by sliced exact products (A_h = X₀ + X₁ + X₂ + X_r on
the grids of its rows, u likewise by columns, β = 18 bits: the nine products are exact in any order), bounds the rest
and the two-sum errors, and norms R e₊ against `colR` and `err` of `block.npz`: |N − colR| ≤ err + E and N + E ≤ colR +
err. At (20, 21, 20), n 904, program's inverse: 59 columns (28 Y, 30 c, ω; `--both`), all inside; largest |N − colR|/err
4×10⁻⁵, my E ≤ 2.5×10⁻²⁰ against err 2×10⁻¹⁴ … 3×10⁻¹³; DF e₋ = S DF e₊ to 5×10⁻³⁷. At the real block a column of DF
takes 4 to 12 s (ω 45 s) and the products 154 s (n 21115, 120 real columns, a random A, 2 BLAS threads, peak RSS 4.3 GB
with A's mapped pages): about 15 min for 60 columns. For the Windows machine (KEEP holds A.npy, Al.npy, block.npz; about
2.5 GB):

    python third_review_block.py CENTRE.json --blk=101,103,102 --akeep=KEEP --block=KEEP/block.npz --cols=60 --out=blk.json

## 8. Planted faults (each exit 1)

| fault | command | decisive line |
|---|---|---|
| Z to 1.0001; Y0 × 30 | `chain --mutate=Z`; `--mutate=Y0` | no radius with p(r) < 0 |
| κ_o, κ_f in each other's role in K | `chain --mutate=kappa` | K differs by 0.33 |
| κ_o, κ_f swapped in the far classes | `settings --mutate=kappa` | 3 classes differ |
| Y(120, 3) moved by 10⁻²⁰ | `fresidual --mutate=coef` | outside part 1.33×10⁻²⁰ > 1.6957×10⁻²⁵ |
| Y(5, 3) moved by 10⁻²⁰ (block) | `fresidual --mutate=coefblock` | block rows 4.8×10⁻²⁰ > 9.1×10⁻²⁷ left |
| v × 10⁹ in Y0's block part | `y0` with a synthetic v | Y0 4.4×10⁻²⁵ > 1.7×10⁻²⁵ |
| a window column's bound halved | `columns --which=small --first=1 --mutate=bound` | exact/program 2.0000 |
| A's a, b swapped; A × 1.1; κ_in 4; c rows of DF dropped | `third_review_block.py --mutate=order\|A\|weight\|drop` | outside |

## 9. The text, the two controls, and what is not done

More is claimed than shown in: the headline (finding 2), the Δ line (1), "five powers" (5), and the "Independent check"
of §4 (the center against a state of another program, 1.9×10⁻¹⁵; it says nothing of the certificate).

The records of `--mutate=shift` and `--mutate=inverse` say `"mutate": null` and `"ok": false`, as `third.json` does (its
list of radii was too short): the driver patches the program and does not pass `--mutate`. Only the file names, the logs
and `run.rc` say they are controls; the note must say so where it cites them, and that they are not certificates. They
are coarse (Y0 3.6×10³ and Z 71; `chain` rejects both, exit 1, 1): they do not show that a Y0 or |A| wrong by 10 would
be seen (the margin is 19).

Of `third_361_run.py` only `close` and `verify`'s dispatch enter the certificate: the rest makes or
prints things, and any center and any A give a valid bound.

## 10. The parts that need the inverse

Run on the Windows machine of the certificate, on its kept inverse A (`A.npy`, `Al.npy`) and v (raw folder
`I361-nk3-review-win2`). `KEEP/block.npz` there is of the control `--mutate=inverse`, which ran last and wrote over the
certificate's: its bounds are those of 2.1 A. So the check of the real A uses a stated bound (`--most`), and the
comparison with the program's own bounds uses 2.1 A (`--scale=2.1`).

| check | result | exit |
|---|---|---|
| 60 block columns of I − A DF, the real A | norm plus my error at most 4.96×10⁻⁸; the program's bound over all columns is 9.67×10⁻⁷ | 0 |
| the same 60 columns with 2.1 A, against `block.npz` | all agree within its error, my error at most 2.7×10⁻⁸ | 0 |
| control: 2.1 A against the real A's bound | six of six columns have norm 1.1 | 1 |
| control: A × 1.1 in my product | six of six columns outside | 1 |
| Y0 with the certificate's v | 1.695716×10⁻²⁵, ratio 1.000000 to the record | 0 |
| 30 single columns with the certificate's v, 21 of them in the window, against the program's own bounds (`program`, then `columns --which=big_v`) | all below the bound, the closest by 5×10⁻⁵ of it | 0 |

## 11. Answers to the findings

| finding | answer |
|---|---|
| 1, the error of Δ | A_all_third.md now has 1.38529861768146314533910544 ± 5.2×10⁻²⁵. `chain` covers it (exit 0) and rejects the old text (exit 1). `close` adds the rounding of the printed number to its ± |
| 2, two balls | A_all_third.md states 4.6×10⁻²⁴ for (Y, ω) and 1.18×10⁻²² for the program's unknowns |
| 3, provenance | records name the center's sha256 and the control; `close` refuses a missing probe, a control and another center (`--mutate=probe`, `--mutate=center` exit 1) |
| 4, the far lemmas' conditions | A_all_third.md §7 lists them as an assumption that `third_review.py settings` checks |
| 5, wording | corrected in A_all_third.md and A_all_second.md, which now also shows that A is injective |
