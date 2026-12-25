# `nk_second.py` on the second solution's centre: forecasts and the setting that closes (#361)

`nk_second.py` is the second implementation of the closing at D = ∞. It shares no code with `nk_point.py`, and its
unknowns include c. In the round-1 review of this centre it did not close at any block that fits in 31 GB: at ρ = 1/36
and block (90, 51, 50) the window classes were 19.9 (Y) and 183 (c) and the block class 1.12
(A_all_second_review.md §8). This note says which knob moves which class and why no setting closes with the code as it
is. Status words as in [AGENTS.md](../AGENTS.md): the forecasts are *numerical evidence* from float64 products of the
centre, and the runs of `nk_second.py` named below are float64 runs of the code, not certificates.

**Result.** At ρ 1/36 the window class win_c is at least 1.13 at every block, whatever κ, J, M and Mw (§2). A smaller ρ
lowers it, and at ρ 1/48 the forecast has every class below 1 at block (100, 81, 80) (§4). But |A_B⁻¹| grows 10 times
per step of 4 in 1/ρ (7.2e10, 7.5e11, 7.5e13 at 1/36, 1/40, 1/48), so the block's float64 inverse and the two float64
rounding terms of `block_part` grow with it and the block class is 3.3, 32 and 447 at ρ 1/40, 1/44, 1/48 (§5). The
closing needs the block inverse and those products in extended precision, which is a change in `nk_second.py` that I did
not make.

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
