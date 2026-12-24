# Review of A_cut_second.md and nk_cut_second.py: the M-harmonic system at D = ∞, M = 9 (#360, P2 and P3)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading of
[A_cut_second.md](A_cut_second.md) and `solver/inner_conv/nk_cut_second.py` by an agent that did not write them. Status
words as in [AGENTS.md](../AGENTS.md). Code: `solver/inner_conv/cut_second_review_check.py` (own checks and controls),
`cut_second_review_faults.py` (faulty copies). Commit 2e8b3c26f was reviewed; the program was not changed.

## Verdict

**The claim stands at M = 9.** I found no error in a formula, an inequality, a number or the program that changes it:
the M = 9 system has a solution (Y, c, ω), analytic for |u| < 5/128, within 6.7×10⁻¹⁸ of the stored center in the note's
norm and no other within 3.5×10⁻¹⁰; without c it is the only one with ‖Y − Ȳ‖ + |ω − ω̄| ≤ 1.25×10⁻¹¹. *Certified*
(computer-assisted), with the trusted code of §8 of the note: python-flint balls, and numpy's matrix product under the
rounding model of §5.1. §12 of the note (the step to Theorem A, Braaksma's theorem) was not reviewed here.

I rebuilt M = 1 to 25 from no stored center: every column of `data/nk_cut_second.csv` is byte for byte the
same, the program hash included. Points 1 to 14:

| # | point | verdict |
|---|---|---|
| 1 | §1, Lemma M, the three systems | right; A_lemmas_M.md §1's `[CÊP]` is [[CÊ]P] in the certified code: badly explained there (§1 below) |
| 2 | §2, the map F and its derivative | right: DG by central difference of the exact residual agrees to 2×10⁻¹⁹ (M = 9) |
| 3 | §3, the radii polynomial | right; the second form (Z2 r not halved) is the one that gives both contraction and mapping |
| 4 | §4, Y0 | right: own flint residual, same to 6×10⁻²¹⁰ at every coefficient, Y0 equal to 10⁻⁹ (the program's own factor) |
| 5 | §5.1 to 5.3, the columns | right; the weight κ_in on block c rows in window columns is dead (§2 below) |
| 6 | the ω column | right: its bound (1.6×10⁻⁹) is the rounding term; its tail is 9×10⁻²⁰ |
| 7 | §6, Z2 and K(r) | right: the pairs are mine; K is 600 or more times above every sampled value, so the proof is robust |
| 8 | §7, reality | right; "A† 's domain … S-invariant" is not needed and not true of the float A_B: badly explained |
| 9 | §7, uniqueness without c | right: own formula, own bisection, a planted test of the c map (ratio ≤ 0.015) |
| 10 | float64 in the bounds | each rounding is covered (§3 below); `fftconvolve` is not in any bound |
| 11 | §9 and §10 numbers | right; the commands do not probe at M ≠ 9: badly explained (§2 below) |
| 12 | §10 probe | right, and weaker than it reads: it shares A_B, the operators and the center; mine shares A_B and the center |
| 13 | §11, comparison with the first program | right, and it catches 2 of 26 faults (§4 below): it sees Δ and ω only |
| 14 | 26 faulty copies | 12 are caught by nothing and change no printed number beyond 5×10⁻⁹; 6 only by one of my checks |

Not errors: the constants are far from sharp (K by 600×, the c map by 65×), and the radius of uniqueness is set by K.

## 1. Lemma M, and which cut order is the certified model

`lemma6_usys_M.py` (`SysUM.rhs`, `rhs_gen_M`: `CE = pr(C, Eh)`, `CEP = pr(CE, P)`) and `inner_np.py` (`cE = mul(C, E)`,
`mul(cE, D)`) cut C Ê to the even harmonics |ν| ≤ M + 1 first and multiply by P second: [[CÊ]P] and [[CE]D]. The
`[CÊP]` of A_lemmas_M.md §1 (line 81) means that and nothing else.

`cut_second_review_check.py lemma` builds three series in exact Gaussian rationals at random (ω, Y_(0,μ)), each from its
own recurrence written without the program: the z-form of A_lemmas_M.md §1 (W = 2zP′, Q from [(C − 1)Q], the V′ equation
at order z^(k+1)), the ξ-form of `inner_np.py`, and the (Y, Z, c) system. They agree in every coefficient to order 9 at
M = 1, 3, 5, 9 (three random data each); the z-form series then goes through `rhs_gen_M` as an acb series (difference
below 10⁻¹⁰⁰ at 3000 bits); and F of §2, formed on the scaled (Y, c) series, vanishes in every row it can see.

| `--mutate` | what is changed | exit, M = 3 | exit, M = 9 |
|---|---|---|---|
| `swap` | [C[ÊP]] in the z-form | 1 | 1 (also M = 1) |
| `oneshot` | one cut of the triple product | 1 (not at M = 1: nothing to drop) | 1 |
| `ximix` | the same swap in the ξ-form | 1 | 1 |
| `cutlate` | [YY] cut at M + 3 | 1 (not at M = 1) | 1 |
| `vshift` | one V coefficient + 10⁻⁵⁰ before `rhs_gen_M` | 1 | 1 |
| `frho` | ρ in F's operators ≠ ρ in the scaling | 1 | 1 |

So the other orders do give other systems, and the one the note certifies is the one Theorem A integrates.

## 2. What the program does, point by point

**Columns (`cut_second_review_check.py columns`).** DG for every column by a dense convolution in 80-bit complex floats
(`np.longdouble`; the script stops on a 64-bit one), I − A_B DF formed in 80 bits with the program's A_B, and compared
with the printed bound. At M = 9, all 1282 block columns, all 1052 window columns and 138 far columns (powers up to 20
J_w):

| class | columns | own / printed bound |
|---|---|---|
| block Y, block c | 610, 671 | ≤ 0.633, ≤ 0.732 |
| window Y, window c | 501, 551 | 0.840 to 0.885, 0.699 to 0.739 |
| far Y, far c | 66, 72 | ≤ 0.828, ≤ 0.687 |

No violation. M = 5, 7, 11, 13, 25 (a sample of 30 or more window columns per class): the same ranges (window Y ≤ 0.890,
block c ≤ 0.865 at M = 13 and 0.880 at M = 25). Z is set by the window Y columns, 0.6668 at M = 9; the true column sums
there are ≤ 0.885 of it. The planted control (own c × 1.25) violates 606 columns and exits 1. DG itself: `deriv` forms
11 to 15 columns by a central difference of the exact integer residual at step 2⁻¹²⁸ (python-flint, 900 bits) and
compares every row with the own column: ≤ 2.2×10⁻¹⁹ at M = 3, 5, 7, 9, 11, 13 (the 80-bit rounding of the own column);
scaling c by 1.001 in it exits 1.

**Dead weight.** In `Bounds.columns` the block c rows of a window column get the weight κ_in·ṽ. No window column reaches
a c row at power ≤ J (the lowest is j0 + 1 > J), so the term never counts: `w_block_c` changes no number.

**The commands of §9.** `table` runs with `--probe 0` by default, so the documented rows were made without the probe;
the probe was run for M = 9 only. Probed here for M = 1 to 13 (`table --probe 3`: passes, measured over bound: block ≤
0.85, window ≤ 0.93, far ≤ 0.80); `tabs` (31 columns above) and `farj` (7) at M = 9 give the note's counts and exit 1.

**Y0 (`y0`).** Own sparse integer products and python-flint balls (900 bits) give F_Y, F_c, F_ω of the stored integers
on the grid 2⁻¹²⁸ (no stray harmonic, conjugate symmetric, rows to 3J + 1 = 181, nothing outside the grid); the largest
difference to the program's balls is 6×10⁻²¹⁰ at M = 3 to 13; Y0 equals the program's up to its 1 + 10⁻⁹. `dropend` (c's
last row lost) exits 1.

**Uniqueness without c (`original`).** c − c̄ = (I − L_Y)⁻¹(¼𝒞[c̄([YY] − [ȲȲ])] − F_c(x̄)), ‖L_Y^k‖ ≤ (ρN²/4)^k/k!:
right. Own bisection gives r_orig to 5 digits at M = 3 to 13 (M = 9: 1.2565×10⁻¹¹). Planted: Y′ = Ȳ + δ with ‖δ‖₁ up
to 1, c′ from the recurrence to 260 rows: ‖c′ − c̄‖₁ ≤ 0.015 of the bound. `noexp` and `tight` exit 1. The same script
recomputes r_min and r_max from my own K(r): 6.55×10⁻¹⁸ and 3.58×10⁻¹⁰ against the grid's 6.68×10⁻¹⁸ and 3.55×10⁻¹⁰.

**K (`kcheck`).** Block part of |A (DF(x) − DF(x̄))| at ten points on the sphere of radius r_max (ω ±, Y, c, mixed,
single coordinates): ≤ 0.0016 of Aop K r at M = 3 and at M = 9 (ω+, Y(0,1), c(1,0)). A necessary test only: it would
catch a K too small by 600×, and `tightK` (÷ 10⁵) exits 1.

## 3. Arithmetic

| where | what enters | covered by |
|---|---|---|
| center → float | ints × 2⁻¹²⁸ rounded once | 32U in err_k (4 factors, each ≤ 5U) |
| α, β, mids of balls | float division, hypot | same 32U |
| `T2 @ (be * T1)`, `T3 @ T4`, BLAS | sums of ≤ m terms | γ(m + 4) in err_k |
| `A_B` = `np.linalg.inv` | any matrix is allowed | not a bound: Z measures I − A_B DF |
| `Aw @ DFw`, `abs().sum` | n = 1282 terms | γ(n + 4); 1 + 10⁻⁹ ≥ 1.4×10⁻¹³ |
| column sums of moduli, `colsums` | 3 products, ≤ 6000 terms | 1 + 10⁻⁹ ≥ 2×10⁻¹² (M = 25) |
| `upper()` of balls | hypot, radii | 1 + 10⁻¹⁵, the radii added |
| the rounding model itself | OpenBLAS here | measured, `columns`: entries 0.024 of (32U + γ(m + 4))\|G\|, products 0.002 of γ(n + 4); `tightround` exits 1 |
| `fftconvolve` | start values (`newton`) only | no bound uses it; the center is then polished on exact integers |
| p(r) on the grid | float | the grid points are 2% above r_min and 1% below r_max (own roots, M = 9) |

At M = 9 the printed block bound is 0.594 and the own largest block column is 0.373, the window Y bound 0.667 against
0.590 (0.885 of it): the margins are 10 to 40%, the roundings 10⁻¹² to 10⁻⁹, so none of them can flip a verdict.

## 4. 26 faulty copies (`cut_second_review_faults.py`, one fault each, M = 9, 31 min)

"program": `verify --probe 3` exits 1 or the run does not close. "compare": `table` or `nk_cut_second_compare.py` exits
1. "mine": `y0`, `original` or `columns` exits 1. Z, Y0, r_max are the printed ones: 0.667, 2.18×10⁻¹⁸, 3.55×10⁻¹⁰.

| fault (function) | program | compare | mine | effect when nothing catches it |
|---|---|---|---|---|
| `w_block_c` (columns) κ_in off block c rows | no | no | no | none: the term is dead |
| `w_block_Y` (columns) ṽ off block Y rows | probe | no | columns | Z 0.594 |
| `win_edge` (columns) row J counted as tail | yes | yes | original, columns | does not close |
| `rows_short` (columns) rows to J_w + J + 1 | no | no | no | none to 10⁻¹⁶: rows past J_w + J are below 10⁻¹⁶ |
| `omega_tail` (bounds_Z) ω tail halved | probe | no | no | tail 9×10⁻²⁰, hidden by 1.6×10⁻⁹ |
| `omega_col` (exact) ω column without B′ | probe | no | columns | r_max 3.16×10⁻¹⁰ |
| `K_ww` (K) 2A′B′ counted once | no | no | original | r_max + 19% |
| `K_cw` (K) c-ω pair halved | no | no | no | none: this pair is 127, the largest is 300 |
| `K_gamma` (K) γ = 1 | no | no | no | K − 3.7×10⁻¹⁰ relative |
| `Aop_one` (radii) ‖A_B‖ left out of Z2 | no | no | original | r_max 1.1×10⁻³ |
| `INF_one` 1 + 10⁻⁹ → 1 | no | no | no | bounds − 5×10⁻⁹ relative |
| `gam_quarter` (gam) constant 4 → 1 | no | no | no | block − 2×10⁻¹², ω column − 75% of 1.6×10⁻⁹ |
| `orig_exp` (original) no exp factor | no | no | original | r_orig × 4 |
| `orig_Fc` (original) F_c(x̄) left out | no | no | original | r_orig + 2×10⁻⁸ relative |
| `y0_tail` (y0) rows of F_Y above 2J dropped | no | no | no | none to 10⁻¹⁶ |
| `y0_cw` (y0) κ_in off c rows | no | no | no | Y0 − 6×10⁻¹⁴ relative |
| `v_rows` (`__init__`) row sums for column sums | no | no | columns | Z 0.716 |
| `far_Y2` (bounds_Z) far Y: c-row term dropped | no | no | no | farj_Y − 17% (0.264 against Z 0.667) |
| `far_j_Y` (bounds_Z) far Y: A at row J_w + 2 | no | no | no | farj_Y − 0.7% |
| `cut_E` (Operands) [Y e] cut at M − 1 | probe | no | columns | Z 0.6667 |
| `cut_c_exact` (exact) [YY] cut at M | yes | yes | all | does not close, Y0 = 1.17 |
| `beta_rho` (Operands) β × 1.01 | probe | no | columns | Z 0.674 |
| `pw_C` (Operands) 𝒞 divides by p + 1 | probe | no | columns | Z 0.665 |
| `upper_rad` (upper) ball radius dropped | no | no | no | none: radii are 10⁻²⁰⁰ |
| `radii_w` (radii) r < ω/2 → 100 ω | no | no | no | none: the roots are far below ω/2 |
| `Fc_row` (exact) last row of F_c dropped | no | no | y0 | Y0 changes by less than 10⁻¹⁶ |

Caught by nothing: `w_block_c`, `rows_short`, `K_cw`, `K_gamma`, `INF_one`, `gam_quarter`, `y0_tail`, `y0_cw`, `far_Y2`,
`far_j_Y`, `upper_rad`, `radii_w`. None changes Z, Y0, r_min or r_max in a printed digit (the largest, `INF_one`, is
5×10⁻⁹ relative); `far_Y2` and `far_j_Y` are still valid bounds at M = 9, since the true far Y columns are at most 0.263
against 0.264 and 0.315, but the first would not be a valid bound in general. Caught only by one of my checks: `K_ww`,
`Aop_one`, `orig_exp`, `orig_Fc` (`original`), `Fc_row` (`y0`), `v_rows` (`columns`). Caught by the program's probe and
mine: `w_block_Y`, `omega_col`, `cut_E`, `beta_rho`, `pw_C`; by the probe only: `omega_tail`. The comparison with the
first program catches `win_edge` and `cut_c_exact` only, and the program catches those itself.

## 5. What the agreement of the two programs shows

The two programs share the equations (the same map F_M, by Lemma M), python-flint and numpy, the phase gauge Y_(0,1)
imaginary, the stored numbers the second starts from (`conv.py`'s zeros) and the task's reading of Theorem A. They
differ in the space (ρ = 41/1024 in `nk_point.py`'s default against 5/128; norms; unknowns) and in the code. Overlap of
Δ and ω at 13 values of M shows that no coding error in either shifts the zero by more than its radius (10⁻¹⁸ to 10⁻¹⁴):
a wrong cut, operator or sign moves ω by 10⁻³ or more (`early`, `late`, `wshift`). It does not show that the model is
the one of the physics, since both build it from the same equations; and it says nothing about Z, Y0, K or the radii of
uniqueness, because a wrong bound does not move the center. Of the 26 faulty copies, the comparison sees the 2 that
already stop the program. The checks of this note, not the agreement, support the bounds.

## 6. Proposed changes (none made)

```diff
--- proof/A_lemmas_M.md  §1, the V′ equation
-+ \frac{-(2+s_\mu)\,Q - (1+s_\mu)\,W + [C\hat E P]}{2z}
++ \frac{-(2+s_\mu)\,Q - (1+s_\mu)\,W + [[C\hat E]P]}{2z}
--- proof/A_cut_second.md  §9
-python3 nk_cut_second.py table --Ms 1,3,5,7,9,11,13,15,17,19,21,23,25 --dir /tmp/nk_cut_second --csv data/nk_cut_second.csv
+python3 nk_cut_second.py table --Ms 1,3,5,7,9,11,13,15,17,19,21,23,25 --dir /tmp/nk_cut_second --csv data/nk_cut_second.csv --probe 3
--- solver/inner_conv/nk_cut_second.py  Bounds.columns
-        WY[inY] = s.v[:B.nY]; Wc[inC] = s.kin * s.v[B.nY:-1]
+        WY[inY] = s.v[:B.nY]; Wc[inC] = 0.0      # a window column reaches no c row at power <= J
```

§7 of the note: replace "x̄, A† 's domain and the norm are S-invariant" by "x̄ and the norm are S-invariant", since only
F(Sx) = SF(x), Sx̄ = x̄ and the invariance of the ball are used. §5.2: add that no window column reaches a block c row.

## 7. Commands

From `solver/inner_conv`, `OPENBLAS_NUM_THREADS=1`; `D` holds the centers of `nk_cut_second.py table --dir D`:

```
python3 cut_second_review_check.py selftest --dir D                      # every check and its controls on M = 3 and 9
python3 cut_second_review_check.py lemma --M 9                           # exit 0; --mutate swap|oneshot|ximix|cutlate|vshift|frho: 1
python3 cut_second_review_check.py y0|original|columns|deriv|kcheck --centre D/centre_M9.json
python3 cut_second_review_faults.py --work W --fresh D --procs 3         # the 26 copies of §4 (31 min)
```
