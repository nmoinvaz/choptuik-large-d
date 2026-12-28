# The third solution at D = ∞: its all-harmonics certificate (#361)

**Certified by one program, `nk_second.py --dd` through `third_361_run.py`, and reviewed
([A_all_third_review.md](A_all_third_review.md)).** The equations at D = ∞ have a third solution with every harmonic,
next to the two of [A_all.md](A_all.md) and [A_all_second.md](A_all_second.md):

> The D = ∞ equations have exactly one zero within 4.6×10⁻²⁴ of the stored center, and it lies within 1.7×10⁻²⁴ of it.
> Its echo period is Δ = 1.38529861768146314533910544 ± 5.2×10⁻²⁵.

| quantity | value | needed |
|---|---|---|
| Z, the contraction | 0.895609 | < 1 |
| Y0, the center's defect | 1.6957×10⁻²⁵ | < 3.2×10⁻²⁴ |
| \|A\|, the approximate inverse | 5.1705×10¹⁷ | |
| K, the second derivative | 1638.2 | |
| radii that work | 1.6788×10⁻²⁴ to 1.1885×10⁻²² | |

Record: `solver/inner_conv/data/nk_third.json`. Center: `center/third_56.json` of raw folder `I361-361nk3` (sha256
a96773da). Logs and the two controls' records: raw folder `I361-nk3-win2`. Sections 2 to 4 say why the programs did not
close before, what was forecast and how the center was made. Section 5 is the run. Status words as in
[AGENTS.md](../AGENTS.md).

## 1. What it says and does not say

- That ball is in the norm |Y|₁ + |ω| at ρ = 1/56, with c the solution of its own equation. The program works with c as
  a further unknown and the weights κ of `nk_second.py` on it. There the zero is unique in the ball of radius
  1.18×10⁻²².
- The zero is unique in these balls only.
- Nothing is said about its growing modes, about finite D, or about solutions elsewhere.
- The balls of the three certified solutions are far apart (Δ 1.6439, 1.4960, 1.3853), so there are at least three.

## 2. Why the programs did not close as they stood

**`nk_point.py`** forms its block in float64. At block (40, 21) and ρ 1/45 the pilot forecast has |X′| 1.06×10¹²,
|X′A| 1.68×10¹⁰ and a rounding term of 2.90, above 1 on its own (`fc_40_21.log`).

**`nk_second.py --dd`** refines the float64 inverse, but stores the first refined A as one float64 matrix. That leaves
|I − A DF| near u·|A|·|DF|, and at |A| 5×10¹⁷ it gives up: 7.9×10³ before the step and 2.6×10⁴ after it at block
(60, 31, 30) (`ver56_60_31.log`). `third_361_run.py inverse` keeps A as a pair from the first step and reaches
7.9×10³, 1.3×10³, 1.1×10⁻², 6.7×10⁻⁷ (`inv56_60_31.log`). Any A gives a valid bound, so this changes what closes and
not what a closing run proves. `nk_second.py` also imports the Unix module `resource`; the driver supplies it on
Windows.

**ρ.** The c → c coupling is a floor under the window classes, proportional to ρ‖Y²‖ (`floors_s3.log`,
`floors_s2.log`):

| ρ | 1/36 | 1/45 | 1/48 | 1/56 | 1/64 | 1/72 |
|---|---|---|---|---|---|---|
| second solution | 0.779 | | 0.458 | | | |
| third solution | | 0.955 | | 0.608 | 0.483 | 0.402 |

A smaller ρ lowers it and raises |A|, and with it the powers the block needs. At ρ 1/64 the block (100, 101, 100) fails
at power 101 (`fc64_100_101_100.log`); 1/56 is the setting used.

## 3. The forecast

`solver/inner_conv/third_361_columns.py` computes every column class of `nk_second.py`'s bound that does not need the
block's inverse, with the center's products formed by direct sums. The weights v of the block's rows come from smaller
blocks (`v_profile_361.py`, `merge_v_361.py`). `second_forecast_361.py` is not usable here: it forms Z by FFT, and the
FFT's noise times |A| 10¹⁷ read one column as 7.89 where direct sums give 0.70 (`col_check.log`, `col_direct.log`).

Block (101, 103, 102), κ = (5, 6, 16), Jw 130, Mw 1000 (`columns_101_103_102.log`):

| class | Y columns | c columns |
|---|---|---|
| leaving the block | 0.338 | 0.824 |
| window, past the block in μ | 0.723 | 0.815 |
| window, past the block in powers | 0.896 | 0.710 |
| far powers | 0.529 | 0.457 |
| far μ | 0.715 | 0.701 |

- **Z = 0.896**, at the Y column of power 102, μ = −1. The rounding part of the block class adds to the leaving classes
  only. It is 0.0089 at block (60, 31, 30), where |A| is already 5.2×10¹⁷ (`ver_third60.log`).
- |A| 5.25×10¹⁷ and K 1638, so the radii polynomial needs **Y0 below 3.2×10⁻²⁴**.
- The block (100, 81, 80) exits 1: its columns past μ read 21 (Y) and 147 (c) (`columns_100_81_80.log`).

This forecast scans five powers past the block and every μ up to Mw. The run's window goes to power 130 (Jw).

## 4. The center

`nk_point.py` at 192 bits (`third_361_run.py sharpen`), ρ 1/45, box of 151 powers and |μ| ≤ 131, four passes from
`s3.json` (sha256 aff82ac6, raw folder `I361-modes345-surface`), at block (70, 45), twice at (100, 61), and at (70, 45):

```sh
B="--Jc=150 --Mc=131 --rho=1/45 --tj=0.7 --fresh=1 --trace=1 --centre=1"
S="python third_361_run.py sharpen 192"
$S pilot.exact.json s3.json inf 70 45 $B --goal=1e-45 --its=3 --save=pilot.json
$S sharp.exact.json pilot.json inf 100 61 $B --goal=1e-36 --its=14 --save=sharp.json
$S sharp2.exact.json sharp.json inf 100 61 $B --goal=1e-36 --its=4 --save=sharp2.json
$S sharp3.exact.json sharp2.json inf 70 45 $B --goal=1e-45 --its=3 --series=1e-55 --save=sharp3.json
python third_361_run.py centre sharp3.exact.json third_56.json --rho=1/56
```

- The passes took 14, 145, 31 and 10 minutes (`sharpen_pilot.log`, `sharpen.log`, `sharpen2.log`, `sharpen3.log`).
  Δ = 1.3852986176814632.
- After the second and third passes the block's Newton step stayed near 10⁻²³. `nk_point.py` cuts its series for c at
  10⁻³⁸, which leaves about 10⁻⁴⁰ on the block's rows, and |A| multiplies that. With `--series=1e-55` the step falls
  from 3.6×10⁻²³ to 2.6×10⁻²⁷ and 6.2×10⁻²⁸.
- `centre` solves c exactly on the box at ρ 1/56: |F_c| there is 1.2×10⁻⁵⁴.

The exact residual of `third_56.json` by region, weighted ℓ¹ at ρ 1/56 (`fsplit.log`):

| | block (101, 103, 102) | rest of the box | powers beyond the box | μ beyond the box |
|---|---|---|---|---|
| F_Y | 2.8×10⁻³⁴ | 5.6×10⁻²⁸ | 5.1×10⁻³⁴ | 1.05×10⁻²⁵ |
| F_c | 6.4×10⁻⁵⁵ | 5.7×10⁻⁵⁵ | 2.0×10⁻³⁵ | 9.1×10⁻²⁷ |

Outside the block A† is the identity, so those terms enter Y0 as they stand. **The box matters:** on the first solution,
a box of 61 powers and |μ| ≤ 51 left Y0 at 6.0×10⁻¹² and the run did not close, and 71 and 91 gave 7.3×10⁻¹⁵ (§6).

**Y0.** `nk_second.py` bounds Y0 by the sum of |column of A|·|F|. `y0est.py` (raw folder) forms that sum from saved
column norms and the exact residual. With a block's own norms it reproduces the run: 8.5743×10⁻²³ at (60, 31, 30) on the
center of the second pass (`ver_third60.log`, `y0est.log`). On the final center it gives **1.7×10⁻²⁵** for block
(101, 103, 102), 19 times under the limit of §3 (`y0est3.log`; norms past block (60, 31, 30) from smaller blocks). The
block's rows give 9×10⁻²⁷ of it and the rest is the residual outside.

**A check of the center.** `third_361_check.py` compares it with a state of `ladder_newton.cpp` (branch
`wip/i1326-rule`, last in 645e0ec79), a second program that shares the equations and nothing else: M 81, J 130, series
in u/(u + a), a = 0.035483196.

```sh
python third_361_check.py n3_M81_J130.txt third_56.json
```

| | center | state | difference | limit |
|---|---|---|---|---|
| ω | 4.53561797217092723594 | 4.53561797217092723594 | 9.6×10⁻³¹ | 10⁻¹¹ |
| Δ | 1.38529861768146314 | 1.38529861768146314 | 2.9×10⁻³¹ | |
| Σ\|ΔY\|ρ^j, j ≤ 60, μ ≤ 81 (\|Y\| 19.68) | | | 1.9×10⁻¹⁵ | 10⁻⁹ |

Exit 0 (`check_final.log`).

The same check against an M 49 state fails at that state's cutoff (3.8×10⁻⁸ against 10⁻⁹, rising from 2.5×10⁻¹³ over
μ ≤ 21 to 2.4×10⁻⁸ at μ = 49, `bymu_pilot.log`).

## 5. The run

Windows, 20 cores, 95.5 GB, 6 BLAS threads, code at commit 054831d5d, python-flint 0.9.0 with FLINT 3.6.0, 2026-12-26.
In a venv from `requirements.txt` and `requirements-dd.txt`, from `solver/inner_conv`, with `CENTRE` the center named
above and `KEEP` an empty folder with 8 GB free:

```sh
export OPENBLAS_NUM_THREADS=6 OMP_NUM_THREADS=6 OPENBLAS_CORETYPE=Haswell
B="--blk=101,103,102 --kappa=5,6,16"
python third_361_run.py inverse CENTRE $B --keep=KEEP
python third_361_run.py verify CENTRE $B --keep=KEEP --probe=8 --out=third.json
python third_361_run.py verify CENTRE $B --keep=KEEP --mutate=shift
python third_361_run.py verify CENTRE $B --keep=KEEP --mutate=inverse
python third_361_run.py close third.json CENTRE --out=nk_third.json
```

| command | time | peak memory | result | exit |
|---|---|---|---|---|
| `inverse` | 3 h 4 min | 24.3 GB | \|I − A DF\| 9.67×10⁻⁷ after six steps | 0 |
| `verify --probe=8` | 2 h 47 min | 23.4 GB | Z 0.895609, Y0 1.6957×10⁻²⁵, no radius found | 1 |
| `close` on its record | seconds | | closes, radii 1.6788×10⁻²⁴ to 1.1885×10⁻²² | 0 |
| `verify --mutate=shift` | 1 h 10 min | 24.0 GB | Y0 3.6×10³ | 1 |
| `verify --mutate=inverse` | 1 h 13 min | 23.5 GB | Z 71.5 | 1 |
| `close` on the records of the two controls | seconds | | no radius | 1, 1 |
| `close --mutate=grid`, `--mutate=Y0` | seconds | | no radius | 1, 1 |
| `close --mutate=probe`, `--mutate=center` | seconds | | the record's probe is missing; it is of another center | 1, 1 |

The records of the two controls say `"mutate": null`, since the driver changes the program and not its argument. Records
made from now on name the control and the center's sha256, and `close` refuses a control's.

**Why `verify` exits 1 and the certificate still closes.** `verify` bounds Z, Y0 and \|A\|, then looks for a radius r
with \|A\| K(r) r² − (1 − Z) r + Y0 < 0 on a fixed list of radii that ended at 1.8×10⁻²⁰. With \|A\| at 5×10¹⁷ every
such radius is smaller. `close` does that last step again from the record, in exact fractions and down to 10⁻³⁰, with Z,
Y0 and \|A\| raised by a part in 10¹². `nk_second.py`'s own list now goes on to 10⁻³⁰ as well.

The numbers agree with the forecast of section 3 for |A|, for Y0 (1.6957×10⁻²⁵ against 1.7×10⁻²⁵) and for every class
past the block but one. The largest c column of the window is 0.710, at a power past the block, and the forecast had
0.815 at harmonic −104. There it had put the weight 2 on rows that no smaller block supplies. The run has its own
weights for them.

The probe measures 48 columns of the window, 16 of the far powers, 16 of
the far harmonics and the ω column in float64: each lies below its bound, the closest at 0.9979 of it. Seven columns of
I − A DF were formed again in exact arithmetic; the largest difference is 1.3×10⁻⁵ of its bound.

`OPENBLAS_CORETYPE=Haswell` is for Windows, where OpenBLAS's AVX-512 kernels can corrupt large matrices
([AGENTS.md](../AGENTS.md)). A matrix of n² doubles is 3.57 GB at n 21,115. `inverse` holds DF and A as pairs, R and X,
and solves for X in place through the dgesv of numpy's own OpenBLAS. `KEEP` takes two matrices, 7.1 GB.

## 6. Checks that can fail

Section 5 has the controls of the run itself. The driver's `verify` was also run on the first solution, whose period is
known: block (50, 41, 40) at ρ 5/128, κ = (4, 4, 16), from a center made by `conv.py`,
`nk_point.py` with `--Jc=70 --Mc=91`, `sharpen` and `centre`.

| check | what breaks it | result | exit |
|---|---|---|---|
| `verify --probe=8`, first solution | nothing | probe passes (measured/bound at most 0.9989), closes: Z 0.801, Y0 7.3×10⁻¹⁵, radius 3.8×10⁻¹⁴ to 8.9×10⁻¹¹, Δ 1.6438937451254 ± 5.9×10⁻¹⁴ | 0 |
| `verify --mutate=shift` | Y0 formed at ω + 10⁻⁶ | Y0 1.8×10⁻³, does not close | 1 |
| `verify --mutate=inverse` | A times 2.1, unrefined | Z 1.81, does not close | 1 |
| `delta` on that record, `--delta=1.6438937451253575` | nothing | 1.6×10⁻¹⁴ from it | 0 |
| `delta` on that record | the third solution's Δ | 0.26 from it | 1 |
| `inverse --mutate=norefine`, third, block (30, 21, 20) | float64 inverse kept | \|I − A DF\| 3.0×10⁻³ above 10⁻⁶ | 1 |
| `centre --mutate=c` | one c off by 2^(40 − grid) | \|F_c\| 2.1×10⁻⁴⁶ above 1.7×10⁻⁵² | 1 |
| `third_361_check.py --mutate=omega` | ω off by 10⁻⁹ | difference 10⁻⁹ above 10⁻¹¹ | 1 |
| `third_361_check.py --mutate=coef` | one coefficient off by 10⁻⁶ | difference 2.0×10⁻⁶ above 10⁻⁹ | 1 |
| `third_361_columns.py --blk=100,81,80` | block too small | Z 147 | 1 |
| `solve`, n 3,000 | nothing | no entry differs from `np.linalg.solve` in any bit | 0 |
| `solve --mutate=entry` | one entry of the matrix times 1 + 10⁻¹⁰ | 9.0×10⁶ entries differ | 1 |

**The in-place solve changes no bit** (`compare.log`). At block (56, 60, 31) of the third solution, where the solve runs
twice, A, Al and every number of `verify`'s record are the same as with `np.linalg.solve`, times and peaks aside. At
(60, 31, 30) the record equals the one made before the change. On the first solution all 52 values are the same, the
probe's included, and its two controls exit 1 again. A one-bit change of Y0 makes each comparison exit 1.

`nk_second.py`'s own `wshift` and `ainv` are not controls here. Both drop the kept inverse, and at |A| 10¹⁷ the run then
fails without any mutation (§2).

## 7. What it rests on

- `nk_second.py`, whose `--dd` path has an independent review
  ([A_all_second_nk_review.md](A_all_second_nk_review.md)), and the assumptions it lists: IEEE double arithmetic, a BLAS
  that forms each entry as a classical sum of products, python-flint and multidouble.
- `third_361_run.py`, which makes the center and A and reads Δ from the record. A is an input the bound does not trust.
  The center is checked by the bound itself (Y0).
- The conditions of the far lemmas on Jw and Mw. No line of `nk_second.py` checks them; `third_review.py settings` does,
  and they hold (A_all_third_review.md §5).
- That the equations `nk_second.py` implements are those of the problem.

Raw output, with the scratch scripts behind the logs named above: folder `I361-361nk3` of
[choptuik-large-d-raw](https://github.com/nmoinvaz/choptuik-large-d-raw).
