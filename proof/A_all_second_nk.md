# `nk_second.py` on the second solution's centre: forecasts and the setting that closes (#361)

`nk_second.py` is the second implementation of the closing at D = ∞. It shares no code with `nk_point.py`, and its
unknowns include c. In the round-1 review of this centre it did not close at any block that fits in 31 GB: at ρ = 1/36
and block (90, 51, 50) the window classes were 19.9 (Y) and 183 (c) and the block class 1.12
(A_all_second_review.md §8). This note says which knob moves which class and why no setting closes with the code as it
is. Status words as in [AGENTS.md](../AGENTS.md): the forecasts are *numerical evidence* from float64 products of the
centre, and the runs of `nk_second.py` in sections 1 to 7 are float64 runs of the code, not certificates. The full block
and the join of section 8 are *certified* (computer-assisted, the trusted code named there).

**Result.** At ρ 1/36 the window class win_c is at least 1.13 at every block, whatever κ, J, M and Mw (§2). A smaller ρ
lowers it, and at ρ 1/48 the forecast has every class below 1 at block (100, 81, 80) (§4). But |A_B⁻¹| grows 10 times
per step of 4 in 1/ρ (7.2e10, 7.5e11, 7.5e13 at 1/36, 1/40, 1/48), so the block's float64 inverse and the two float64
rounding terms of `block_part` grow with it and the block class is 3.3, 32 and 447 at ρ 1/40, 1/44, 1/48 (§5). The
closing needs the block inverse and those products in extended precision. With them (§8) the certificate closes at
ρ 1/48 on block (100, 81, 80) with Z 0.6345, and its zero is `nk_point.py`'s. Sections 1 to 7 were written before that
run.

Code: `solver/inner_conv/second_forecast_361.py` (the forecast), `v_profile_361.py` (v from a smaller block's inverse),
`merge_v_361.py`, `rescale_centre_361.py`. Raw output: the `p13` and `p15` folders of the review's out directory.

## 1. The classes

The forecast builds `nk_second.Bounds` with the centre's products in floats and takes the block inverse's weight v
(the column sums of |A_B⁻¹|, per block row) from a profile. The classes, with κ = (κ_b, κ_o, κ_f) the weights of the
block's c columns, the far harmonics and the far powers:

| class | what it bounds | moved by |
|---|---|---|
| `leave` | mass of the block's columns that leaves the block | κ_b (falls as 1/κ_b), J_B (about 1/J_B); not ρ-free |
| `win_Y`, `win_c` | window columns (past the block, within Jw and Mw) landing in block rows, weighted by v | the v of the landing rows, ρ; c→c floor N_cc |
| `farj_*` | columns j > Jw | Jw, κ_f |
| `farm_*` | columns \|μ\| > Mw | Mw, κ_o, ρ |

Laws at ρ 1/36, J_B 90, Mw 300 (`fc_*` logs in `p13`):

- leave_c = (4.18 + 0.0179 κ_f)/κ_b, leave_Y = 0.0806 κ_o.
- farm_Y = 0.419 + 0.1611 κ_o and farm_c = 0.7793 + 5.64/κ_o. The terms that depend on Mw fall 47 times from Mw 300 to
  Mw 3000, and the constants 0.419 and 0.7793 do not. 0.7793 is N_cc, the c→c coupling, proportional to ρ‖Y²‖ and
  independent of κ, J and Mw. It is 0.7793, 0.4578, 0.2525 at ρ 1/36, 1/48, 1/72.
- The floor of win_c at v = 1 is the same c→c coupling (0.8335 at κ_b 5, ρ 1/36), plus 0.133 of c→Y by Z. It does not
  fall with M_B or J_B.

## 2. Why ρ 1/36 does not close

At ρ 1/36 a far-μ window column lands in the block's c rows with mass N_cc·v ≥ 0.78 · 1.15, plus 0.16 from the Z term,
so win_c ≥ 1.13 for every block tried (forecast x1, block (90, 81, 80), the merged v profile). Lowering κ_b to cut win_c
raises leave as 1/(κ_b J_B), and N_cc is set by ρ alone, so at ρ 1/36 nothing but a smaller ρ moves the floor.

## 3. What a smaller ρ does to v

N_cc falls with ρ, but |A_B⁻¹| grows with 1/ρ: its operator norm at block (60, 31, 30) is 7.2e10, 7.5e11 and 7.6e12 at ρ
1/36, 1/40 and 1/44, and 7.5e13 at ρ 1/48 (block (90, 31, 30)); the maximum of v at block (50, 31, 30) is 7.2e10, 7.5e11
and 7.5e13 at ρ 1/36, 1/40 and 1/48, and 1.5e18 at ρ 1/72 in an earlier run. That is a factor 10 per step of 4 in 1/ρ.
The maximum sits at j 20 to 40 and |μ| 1 to 3, where no window column lands. What enters the window classes is v at the
rows next to the block's edges, which stays between 1.2 and 3 at ρ 1/48. A profile from the inverse of a smaller block
predicts v only at those edge rows: at block (90, 31, 30) the real v at rows j ≥ 80 is up to 1.07 times the profile from
blocks (90, 11, 10), (60, 41, 40) and (20, 101, 100), at rows |μ| ≥ 29 up to 1.04 times, and at interior rows (j 56 to
59,
|μ| 16 to 21) up to 6.9 times.

## 4. The forecasts at ρ 1/48

κ = (5, 4, 16), Jw 130, Mw 1000, v from the merged profile, rows no profile has at v = `--fill`:

| block | fill | leave | win_Y | win_c | farj_Y / c | farm_Y | farm_c | exit |
|---|---|---|---|---|---|---|---|---|
| (90, 61, 60) | 3 | 0.4377 | 0.9948 | 1.172 | 0.387 / 0.266 | 0.81 | 1.55 (Mw 300) | 1 |
| (90, 81, 80) | 3 | 0.4377 | 0.9948 | 0.726 | 0.387 / 0.266 | 0.4506 | 0.543 | 0 |
| (100, 81, 80) | 2 | 0.3953 | 0.7356 | 0.6237 | 0.387 / 0.266 | 0.4506 | 0.543 | 0 |
| (100, 81, 80) | 1.5 | 0.3953 | 0.6163 | 0.6237 | 0.387 / 0.266 | 0.4506 | 0.543 | 0 |

At (90, 81, 80) win_Y has 0.5% of margin and the real v is up to 7% above the profile at its edge rows, so that block is
not a safe setting. At J_B = 100 the worst Y column is j 101 landing on row j = 100, whose v is smaller than at j = 90:
the margin is 26% at fill 2. The worst c column is j 0, μ −82, with c→c 0.53 (N_cc 0.4578 times v about 1.16).

The forecast agrees with the real `nk_second.py` where it can be compared (`p15/ver_c2.log`, `ver_s1.log`):

| quantity | forecast | real run |
|---|---|---|
| block (90, 31, 30), ρ 1/48: win_Y | 1.081e6 | 1081313.8 |
| same: win_c | 9.592e6 | 9591375.3 |
| same: farj_Y, farj_c | 0.3867, 0.2656 | 0.386707, 0.265613 |
| same: farm_Y, farm_c | 0.4506, 0.5430 | 0.450606, 0.542959 |
| block (30, 21, 20), ρ 1/48: farj, farm | as above | as above to the digits shown |

(the forecast with the block's own v; the window columns of that small block land on rows with v up to 1e13.)

## 5. The block class at ρ below 1/36: float64 is not enough

The real block class is the leaving mass (`leave` of the forecast) plus a rounding term,
`err = gam(n+1) v·|DF| + (4e-15 + gam(nin+8)) v·|Gab|` in `block_part`, with `v` the column sums of |A_B⁻¹| and
`R = I − A DF` formed in float64 (`gam(n) = nU/(1 − nU)`, U = 2⁻⁵³). It was invisible at ρ 1/36, where the block class
1.119 at block (90, 51, 50) is the leave 1.116 of κ_b 4 and 0.003 of rounding:

| ρ | block | n | \|A\|op | leave (forecast) | block class (run) | rounding |
|---|---|---|---|---|---|---|
| 1/36 | (60, 31, 30) | 3844 | 7.2e10 | 1.31 | 1.310 | under 0.01 |
| 1/40 | (60, 31, 30) | 3844 | 7.5e11 | 0.9754 | 3.303 | 2.33 |
| 1/44 | (60, 31, 30) | 3844 | 7.6e12 | 0.7765 | 32.11 | 31.3 |
| 1/48 | (90, 31, 30) | 5734 | 7.5e13 | 0.4377 | 446.97 | 446.5 |

At block (30, 21, 20) (n = 1334) the two terms of `err` are, at ρ 1/36 and 1/48: gam(n+1) v|DF| 0.048 and 46, the
assembly term (gam(nin+8) = 4.9e-13 for nin = 4402) 0.19 and 168, and the largest column sum of R itself 4.7e-4 and 0.49
(`p15/split_err.py`, `split_centre_*.log`). So at ρ 1/48 the float64 inverse is no longer an approximate inverse of the
block (R is 0.49), and each rounding term is much larger than 1 and grows with n: gam(n+1) is 4.3 times larger at n = 16
465 than at n = 3844. Both would have to be formed in extended precision, with a better inverse (a refinement step in
double-double, say). Between ρ 1/36 and 1/40 no run was made, so whether a ρ there has win_c and the rounding term both
below 1 is not known; at 1/36 win_c is 1.13 or more and at 1/40 the rounding term at n = 3844 is already 2.3.

## 6. Two sentences on why it does not close

At ρ 1/36 the window class win_c has a floor N_cc·v + (Z term) of 1.13, and N_cc is set by ρ alone, so only a smaller ρ
helps. A smaller ρ makes |A_B⁻¹| 10 times larger per step of 4 in 1/ρ, so below 1/36 the block's float64 inverse and the
two rounding terms of its bound exceed 1 (447 at 1/48), and the closing would need the block inverse and its products in
extended precision.

## 7. The setting to run once that change is made

ρ 1/48, block (100, 81, 80) (n = 16 465), κ = (5, 4, 16), Jw 130, Mw 1000: every class of the forecast is below 1 except
the block class, which is not forecast with its rounding. From `solver/inner_conv`, with `S` the nk_point centre
`centre_36_big.json`:

```
python3 rescale_centre_361.py S 1 48 centre48_pt.json
python3 second_361_run.py centre centre48_pt.json centre48_ns.json --blk=90,41,40 --steps=3
python3 second_361_run.py verify centre48_ns.json --blk=100,81,80 --kappa=5,4,16 --Jw=130 --Mw=1000
```

The centre step reaches |F| 1.2e-22 in three steps (`p15/cen_c2.log`; 11 min and 5.0 GB at ρ 1/36). The verify run's
memory is about 131 to 143 bytes times n², which gives 35.5 to 38.8 GB at n = 16 465, and its time about 70 min of one
core (n = 7554 and n = 9374 took 794 s and 1250 s of user time and 8.2 and 11.1 GB). Without the change the command ends
with exit 1 on the block class, which scales from the n = 5734 value 447 to about 1300 at n = 16 465 (an extrapolation,
not a run). The closing at ρ 1/48 certifies the centre in a smaller polydisc than `nk_point.py`'s at ρ 1/36, and
`nk_point.py` has not been run at ρ 1/48; whether the proof needs ρ 1/36 for the second solution is not decided here.

## 8. The block in double-double (`--dd`)

`nk_second.py verify --dd` makes the change section 5 asks for. The float64 path is the default and prints what it
printed before.

**How the block is bounded.**

- DF commutes with x(j, μ) → conj x(j, −μ), so in the coordinates x(j, ±μ) = a ± i b it is a real matrix of the same
  size.
- Its entries are kept in double-double. The centre's products are exact integers, α, β and ρ/p come from arb at 700
  bits, and the products that form the Y rows take five exact and three rounded float64 products (Ozaki's splitting).
- A is the float64 inverse, refined. The first step solves (I − R) A′ = A when a column of R = I − A DF is above 1/2,
  which a plain step A ← A + R A does not get past. The next steps keep A as a pair of float64 matrices, until the
  largest column of R is below 10⁻⁶.
- R is formed by the same splitting with six float64 products. The bound of what it misses has the rounding of the
  three rounded products (gam(n + 8) times their absolute values), of the two-sum errors, and the error of DF contracted
  with the column sums of |A|.
- The block class is the column norm of the computed R, plus that bound, plus the mass that leaves the block.
- Any A gives a valid bound, so A can be kept on disk (`--keep`) and read back.

The bound trusts IEEE double arithmetic, a BLAS that forms each entry as a classical sum of products (no Strassen;
Accelerate on the runs here), python-flint and multidouble. `check_dd` recomputes seven columns of R (three sampled,
that of the gauge row's Y(0, 1), one with μ = 0, that of ω, and the worst) in arb from the centre and compares the
difference with the bound. The join also trusts `nk_point.py`, `nk_fixed.py` and `nk_cert.py`. The `--dd` path has an
independent review, [A_all_second_nk_review.md](A_all_second_nk_review.md): a second DF, built in ball arithmetic from
A_all.md section 2, gives the program's norms of R on every column of the block (30, 21, 20) and on samples of (45, 21,
20) and (60, 31, 30), and on 43 columns of the full block (100, 81, 80), where the program's norm plus its bound is at
or above the second DF's in every column and its bound is at least 7.5×10⁴ times the difference.

**How each part of Z and Y0 is formed.** No part of the bound uses an FFT convolution. `nk_second.py` calls
`fftconvolve` only in its float64 operators, which find the centre and serve the `ainv` control, and in the float64
path's probe.

| part | formed by | where its rounding is counted |
|---|---|---|
| block | DF and R as above, from exact centre products (`fmpz_poly`, `acb_poly`) and arb α, β, ρ/p | the terms above, then a factor 1 + 10⁻⁹ |
| window (the path sums) | direct float64 sums of nonnegative numbers (`corr`) | each input array is taken times 1 + 10⁻⁹ |
| far j, far μ | closed forms in float64 of sums of nonnegative numbers | the same factor on each sum |
| ω column's tail, Y0 | sums of arb upper bounds | a factor 1 + 10⁻⁹ |
| column norms of A, K(r) | float64 sums of nonnegative numbers | a factor 1 + 10⁻⁹ |

A sum of n nonnegative terms comes out low by at most n·2⁻⁵³ relative. The longest sum here has fewer than 10⁶ terms,
so the factor 1 + 10⁻⁹ covers it.

At n = 1334 the ways to form the product compare as follows (`speed_1334.log`, one thread of BLAS asked, a loaded
machine):

| way | time |
|---|---|
| one float64 product | 0.06 s |
| the splitting, six float64 products (used) | 0.41 s |
| `multidouble.dd_matmul` | 33.1 s |
| `arb_mat` at 106 bits, scaled from 64 columns | 13 s |

**Small blocks**, ρ 1/48, κ (5, 4, 16), Jw 130, Mw 1000 (`block --centre centre48_ns.json --blk=J,M,N`):

| block | n | R, float64 inverse | R, A as used | rounding part | block class |
|---|---|---|---|---|---|
| (30, 21, 20) | 1334 | 1.204 | 6.1×10⁻¹⁰ | 1.1×10⁻⁷ | 1.2158 |
| (60, 31, 30) | 3844 | 0.776 | 1.1×10⁻⁹ | 7.8×10⁻⁷ | 0.6449 |
| (90, 31, 30) | 5734 | 0.703 | 1.2×10⁻⁹ | 1.2×10⁻⁶ | 0.4377 |

The two middle columns of R belong to the platform's LAPACK (Accelerate here; with OpenBLAS the review has 0.631 and
1.1×10⁻¹¹ at the first block). The bounds do not use them.

At (90, 31, 30) the class is the forecast's leave, 0.4377, where the float64 path gives 447 (§5).

**The first solution** (ρ 5/128, block (60, 51, 50), the setting of [A_all_second.md](A_all_second.md) §9) closes on
both paths with Z 0.724332, radii [1.6788×10⁻¹⁴, 1.2589×10⁻¹⁰] and Δ = 1.6438937451253575. The block class is
0.598720 on both, the `--dd` one higher by 2.5×10⁻¹². Y0 is 4.38×10⁻¹⁵ on both, against the 4.03×10⁻¹⁵ of that
section; the start file of that run is not in the repository, so this one was made again (`start_first.py` in the raw
folder).

**Controls**, `block` at (30, 21, 20), each exit 1:

| `--mutate=` | what it does | what fires |
|---|---|---|
| `dfent` | one entry of DF off by 10⁻¹⁰ relative | the arb check, difference 46 times the bound |
| `norefine` | A left as the float64 inverse | rounding part 1.204 |
| `noterm` | the low part of DF left out of R | the arb check, difference 1.4×10³ times the bound |

**The probe** (`--probe=N`) applies DF to unit columns with its own operators and compares the norm of (I − A DF) e_k
with the bound of that column's class. On the `--dd` path it forms its convolutions by direct sums. An FFT leaves about
10⁻¹⁷ on block rows that hold no term, and columns of A reach 7.5×10¹³. With `fftconvolve` two columns of the full
block read 1.0053 and 1.0041 times their bounds; with direct sums the same two read 0.9914 and 0.9979. The probe's
limit is unchanged. Block columns are left to `check_dd`.

Three controls fail it on the full block:

| `--mutate=` | what it does | columns that fail |
|---|---|---|
| `tabs` | the path sums halved | 48, up to 2.00 times the bound |
| `pbound` | the probe's column bounds lowered by 1% | 3, up to 1.008 times |
| `prow` | 10⁻¹⁵ added to one block row of DG e, where A's column is largest | 33, up to 7.95 times |

`prow` does not show that an error on any row would be seen. The tightest column has 5×10⁻⁵ to spare, so 10⁻¹⁵ passes
unseen on a row whose column of A is below about 5×10¹⁰. 523 of the 16463 block rows are above that.

**The centre needs one more step.** §7's `centre` command moves the block's unknowns only and leaves F near 10⁻¹⁶
outside the block. With |A| = 1.2×10¹⁴ that gives Y0 1.5×10⁻¹⁵, and the radii polynomial needs Y0 ≤ 1.2×10⁻¹⁹.
`second_361_run.py polish` runs Newton on the whole stored box (the block by its inverse, x −= F outside), which brings
Y0 to 2×10⁻²³.

**The full block** (100, 81, 80), n = 16464, at ρ 1/48 and κ (5, 4, 16):

| class | block | window Y | window c | far j Y | far j c | far μ Y | far μ c |
|---|---|---|---|---|---|---|---|
| bound | 0.395322 | 0.634530 | 0.609117 | 0.386707 | 0.265613 | 0.450606 | 0.542959 |

- Z = 0.634530, Y0 = 1.86×10⁻²³ and the norm of A is 7.5×10¹³. The rounding part of the block class is 2.5×10⁻⁶.
- The radii polynomial holds on [5.31×10⁻²³, 3.98×10⁻¹⁸]. A zero lies within 5.31×10⁻²³ of the centre in the full norm,
  and no other lies within 3.98×10⁻¹⁸.
- In the original problem it is unique within ‖Y − Ȳ‖ + |ω − ω̄| ≤ 3.59×10⁻¹⁹.
- Δ = 1.4960227810077374486 ± 4.7×10⁻²⁰, the certificate's enclosure.
- `check_dd`, then with three sampled columns and the worst only, passes, its largest difference over bound 7.4×10⁻⁶.

**The same run on x86** (dh610, Linux, OpenBLAS; the run above is on an arm64 Mac with Accelerate), from the centre that
`polish` gives, has the same Z, Y0, norm of A and radii in every printed digit. It took 1 h 42 min and 15.8 GB. Run
again from the kept inverse with the sampler of today (the ω column, the column of Y(0, 1) and one with μ = 0 among the
seven), `check_dd` passes, its largest difference over bound 2.1×10⁻⁵, and the probe's largest measured over bound is
0.9979. Logs: `I361-second-full-dh610` of the raw-data repository.

**The join with `nk_point.py`.** That program certifies one solution at ρ 1/36. The norm at ρ 1/48 is the weaker one,
‖Y‖ at 1/48 ≤ ‖Y‖ at 1/36, so its zero, within r_t of its centre, is within d + r_t of this centre in ‖Y‖ + |ω| at
1/48, where d is the distance of the two centres. It is this certificate's zero when d + r_t fits inside the
uniqueness ball. The inclusion the other way does not follow from the norms, and `nk_point.py` at 1/48 does not close
for the same reason the float64 path here does not (Z 2.2×10⁷ on its block (60, 31), I361-second-dh370
`s2/forecast.md`).

A zero (Y, c(Y), ω) with |Y − Ȳ| + |ω − ω̄| ≤ x lies within x + κ e^(ρ(|Ȳ|+x)²/4) (ρ (2|Ȳ|+x) x |c̄|/4 + |F_c|) of the
centre in the full norm, with κ = 16. `second_361_run.py join` evaluates this in ball arithmetic from the centre's
integers. Here the factor over x is 11.07, so the uniqueness radius in ‖Y‖ + |ω| is rmax/11.07.

`nk_point.py`'s stored run has radius 2.1×10⁻¹⁶, far wider than that. Its residual bound had two terms to remove: the
field error AG.e, which its 128-bit fields and its series cut dN 80 leave near 6×10⁻²⁸, and the defect beyond its
centre's harmonic 121. `second_361_run.py point 160` runs the same files with the fields at 160 bits, after a centre
step to harmonic 131 with dN 120.

At 160 bits it closes: one solution within 1.3×10⁻²⁰ of the new centre at ρ 1/36 (Z 0.6520), with
Δ = 1.49602278100773744865 ± 8.47×10⁻²¹, the certificate's enclosure. The stored run's 1.496022781007737 ± 5.22×10⁻¹⁶
contains it. The new centre is `centre_36_m131.json` (sha256 `59812453…214f731`), whose ω differs from the stored
one's by 3.2×10⁻²⁷.

The two programs' centres are d ≤ 2.6×10⁻²⁹ apart and r_t ≤ 1.37×10⁻²⁰. The uniqueness radius in ‖Y‖ + |ω| is at
least 3.59×10⁻¹⁹. d + r_t fits inside it 26 times: **the two certificates hold the same solution**. r_t is taken as 1.05
times the two digits `nk_point.py` prints, the comparison with rmax is in ball arithmetic, and the radius is rounded
down. The join's controls (the other centre moved by 10⁻¹⁷, r_t taken 100 times larger, Δ moved by 10⁻¹²) each exit 1,
and `nk_point.py`'s own `--mutate=shift` does not close at 160 bits.

Commands, from `solver/inner_conv`, after §7's first two. The full run's centre was made in stages (`fbox.py` and
`polish_all.py` in the raw folder). `polish` gives a centre within 2.7×10⁻³³ of it in every coefficient, with the same
ω:

```
python3 second_361_run.py polish centre48_ns.json centre48_full.json
MallocLargeCache=0 python3 second_361_run.py verify centre48_full.json --blk=100,81,80 --kappa=5,4,16 --Jw=130 --Mw=1000 --dd --probe=8 --out=full.json --keep=keep_full
python3 second_361_run.py point 160 <I361-second-dh370>/s2/centre_36_big.json inf 90 41 --Jc=130 --Mc=131 --rho=1/36 --M2=161 --dN=120 --dL=130 --centre=1 --save=centre_36_m131.json --goal=1e-33
python3 second_361_run.py point 160 centre_36_m131.json inf 90 41 --Jc=130 --Mc=131 --rho=1/36 --M2=161 --dN=120 --dL=130 > point_160.log
python3 second_361_run.py join centre48_full.json full.json centre_36_m131.json point_160.log
```

On macOS `MallocLargeCache=0` halves the peak memory: the allocator otherwise keeps the large temporaries it has freed.
