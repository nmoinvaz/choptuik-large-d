# Review of the second echoing solution's certificate at D = ∞ (A_all_second.md §12, #361)

Review of `nk_point.py` closing the second solution at ρ = 1/36, block (90, 41), window M2 = 161, as in
[A_all_second.md](A_all_second.md) §12 and `REPORT_361s2.md` (raw folder `I361-second-dh370`). This note itself is not
reviewed. Status words as in [AGENTS.md](../AGENTS.md). Code: `solver/inner_conv/check_C_361.py`,
`compare_second_361.py`, `second_361_run.py`, `faulty_copies_361.py` and the `--mutate=` hooks of `nk_point.py` on
`wip/i361-second-review`.

## 1. Verdict

- **The closing is right as a computation.** The author's two commits on the current `nk_point.py` close with every
  printed number unchanged (point 6). The pieces the task named, `land`, `weighted`/`errV`, `high`/`wide` and R, are
  correct on paper (points 1 to 4) and I found no wrong step.
- **The checks do not test what they are said to test.** Eight of eleven faulty copies (point 9) still close, among them
  a dropped landing term, a wrong landing shift, wrong rounding weights and a C smaller by 100. The reason is that Z is
  set by the class j > 91 (0.6519), which uses neither V nor `land`, and that the block and near classes have room. The
  unit checks `landing_check.py` and `rounding_check.py` pass with 10⁴ to 10⁵ to spare, so they only catch a term that
  is off by more than that.
- **The second implementation did not close.** `nk_second.py` fails on this centre at every block that fits in 31 GB
  (point 7), with the window class at 183 and the block class at 1.12. So the claim rests on one implementation.
- **It is the second solution, apart from the first** (point 8).
- Smallest repairs: take `aw` from XA again (the `nolanding` variant: Z and Z + Cr unchanged to four digits, the landing
  term then has no weights to get wrong); add a check that `bounds` passes the column sums of |X′| to `weighted`
  (point 2); state C's origin as Cauchy's estimate (point 5).

## 2. Point 1: `land(M2)` — right

A column of the window with |μ| > M2 is odd, so |μ| ≥ M2 + 2. Its X′ column is the identity there (outside the block). A
path from it to a block row of harmonic ±m (m odd, m ≤ M) needs a total shift of at least M2 + 2 − m, for both signs of
the column's μ. Paths that leave the window and come back are included, since `moved(k)` bounds the mass of all paths
with total shift ≥ k from the weighted norm Op_σ e^(−σk), not the mass of one route. Rows at other powers and rows
beyond N1 or outside the block carry the weight 1 and the entries of A, bounded by Amax. `aw[m]` takes the largest of
wt·|a| over the rows of harmonic ±m and Amax, so each row is covered at least once. One term per odd m ≤ M covers every
landing harmonic, and a path that lands in two rows is counted twice, which is conservative.

| fault | land (e) | wide | closes |
|---|---|---|---|
| none | 4.820e-11 | 0.5971 | yes |
| `land_zero` (term dropped) | 0 | 0.5971 | yes |
| `land_sign` (M2 + 2 + m) | 1.505e-11 | 0.5971 | yes |
| `land_m` (harmonic M's rows dropped) | 4.819e-11 | 0.5971 | yes |
| `aw_nowt` (aw without X′) | 1.165e-14 | 0.5971 | yes |
| `nolanding` (aw replaced by XA) | 6.283e-05 | 0.5972 | yes |

The term is 10⁻¹¹ of a bound of 0.6. `landing_check.py` (columns at M2 − k, weighted mass into the block rows against
`land`) passes at ρ 1/32 (ratio 9.0e-5) and at ρ 1/36 with block 12 × 11 (1.8e-4) and 24 × 21 with M2 61 (1.1e-5).
Its control (bound / 10⁶) exits 1 at all three. Against my faults it exits 1 only for `land_zero`; `land_sign` (6.5e-4),
`land_m` (1.9e-4), `nolanding` and `wt_one` pass, and `aw_nowt` passes at 0.21 on the larger block. So the check shows
the term is not below the true mass, not that the term is the intended one.
**Verdict: right. Repair: use `nolanding`.** It costs 1e-4 in `wide`, and there is no weight left to get wrong.

## 3. Point 2: `Matrices.weighted` and `errV` — right

Each entry of V is a sum over at most N1 + 2 powers of float products of inner length len(o). With gam = g4(len(o) + N1
+ 2)·(2 m_it + 12), the error of the chain is at most gam times the same chain on the moduli of every operand, and
`weighted(wt)` runs that chain with `s.ab = True` (every operand replaced by its modulus), so every step adds or
multiplies nonnegative numbers. At D = ∞ the chain has at most 8 stages, and 12 are allowed. The weight is `col[:n]`
(column sums of |X′| on the block rows) in the block and 1 outside, and the row order of P matches `jr`, `mr`. The
product X′V itself is covered by `g4(n + 2)·(col[:n] @ |Vin| + col[n])`, so a float64 X′ is an exact matrix.

`rounding_check.py` (V against the same chain in 80-bit long double, four weight vectors) passes with error / bound
2.2e-4 to 4.1e-4 at ρ 1/32 (12 × 11), 1/36 (12 × 11) and 1/36 (24 × 21, M2 61); `--mutate=gam` (gam / 10⁶) exits 1 at
all three. The bound is 2500 times loose. A fault in the count would have to be 2500-fold to show.

`wt_one` (weights 1 in the block) lowers the block class from 0.4074 to 0.2471 and errors from 0.223 to 0.061, and still
closes. Nothing tests that `bounds` passes `col[:n]`; `rounding_check.py` takes its weights as given.
**Verdict: right. Repair: a check that the `wt` of `bounds` equals `col[:n]` in the block, with `wt_one` as control.**
Rounding is 0.22 of the 0.65 in the block class, and `gam_drop` (errV = 0) would still close, with Z 0.6519.

## 4. Point 3: `high` and `wide` — right

`high` uses `far.n`, `far.d0`, `far.back` and `errf`. `wide` (through `beyond`) uses `far.n`, `moved`, `land`, `errf`
and `lift`. Neither reads V, `Tc` or `errV`. A column of power j maps to rows of power ≥ j − 1, so j ≥ J + 2 never
touches a block row, and `high` correctly takes no X′ weights.

## 5. Point 4: R — right

R = 3.578×10⁻¹⁷ splits (driver, `none` line) as

| part | value |
|---|---|
| block defect, Σ col[:n]·\|F\| ·1.001 | 1.17×10⁻²⁴ |
| outside the block (weight 1) | 3.47×10⁻²⁰ |
| AG.e × \|X′\| = 5.77×10⁻²⁸ × 6.20×10¹⁰ | 3.58×10⁻¹⁷ |

So R is the remainder of the fields past the centre box, times X′. The block defect (at most 3×10⁻³⁰ per entry) and the
rounding of X′F do not matter: |X′F| ≤ |X′||F| entry by entry, `col` carries 1 + 10⁻¹⁰ and the sum carries 1.001, which
covers float summation of 4000 terms (4×10⁻¹³). F at the centre is enclosed in ball arithmetic (128 bits), and
AG.e is that enclosure's remainder. Float64 X′ as an exact matrix is valid because Z uses the same matrix.
The defect outside the block is `out`, with weight 1, since X′ is the identity there. `--mutate=shift` is in point 9.

## 6. Point 5: C — right, but the note's formula is not the code's

`check_C_361.py` recomputes C from the printed norms by A_all.md §3's majorant: C_note = 1.001×10¹². The run's C is
1.20×10¹³ (Cauchy's estimate on fields, `Point.curvature`, r2 = 1.03), 12.0 times larger, so the check "C ≥ C_note"
holds. Z + Cr = 0.65437 and R + (Z − 1)r + Cr²/2 = −3.565×10⁻¹⁷ are reproduced from the printed numbers to 1%. Closing
needs C < 1.7×10¹⁵, 140 times the run's C. Controls (`--mutate=C`, `Z`, `N`) exit 1. **Right; the note should say C is
Cauchy's estimate and that §3's formula is a lower value, not the one used.**

## 7. Point 6: the base is old — right, nothing moves

Base 71f0e2202; `wip/i361-convergent` is at 7f4888785. Its fixes to `nk_point.py`, `nk_fixed.py` and `nk_cert.py`:

| commit | change | touches this run? |
|---|---|---|
| 80f36ba02 | step the weight down until the norms can be enclosed | no: q = 0 at D = ∞, the search stops at 2.5 |
| 93c1f3b11 | `held`: the raised norms must contract too | no, same reason |
| 6efbc32e1 | box review fixes | only for e ≠ 0 |
| 7828ac791, 1b21213ef | gauge check; hash print | no |
| e9c057fd1 | `nk_cert` at 160 bits | no (`nk_point` runs at 128) |
| curvature guard r2 < 0.99 w0 | k = 1/(1 − r2/w0) | not triggered (r2 1.03, w0 4.20); at the base, r2 > w0 would give a negative k |

I put 86ddc28d2 and b39fa6a1a on 7f4888785 (180146849). One conflict, in `bounds`: kept the author's `high … + errf`,
`aw`, `land`, `beyond` and the convergent branch's `xb = enclosed(…)`. The closing command (blk 90,41, `--Jc=130
--Mc=121 --rho=1/36 --M2=161 --dN=80 --dL=130`, 4 threads) exits 0 in 50 min, 7.37 GB, with `CLOSES … within 2.1e-16 of
the centre; Delta = [1.496022781007737 +/- 5.22e-16]`. The log, with timing lines removed, is identical to
`out-361nk/s2/run36c.log`: no number moves. **Right.**

## 8. Point 7: second implementation — not closed

`nk_second.py` shares no code with `nk_point.py` (c is an unknown, the bounds are path sums on a window, the block holds
Y, c and ω, no σ-weights). Centre from `second_361_run.py centre` (exact polish, parity of c enforced). Window
(Jw, Mw) = (130, 300), κ = (4, 4, 16), one thread.

| run | block (J, M, N) | n | RAM | block | win_Y | win_c | farj_Y / c | farm_Y / c | Y0 |
|---|---|---|---|---|---|---|---|---|---|
| v1 | 90, 41, 40 | 7554 | 8.2 GB | 1.119 | 2049 | 1.9×10⁴ | 0.43 / 0.35 | 1.06 / 2.19 | 1.6×10⁻⁶ |
| v2 | 90, 51, 50 | 9374 | 11.5 GB | 1.119 | 19.9 | 183 | 0.43 / 0.35 | 1.06 / 2.19 | 1.6×10⁻⁶ |
| v3 | 90, 51, 50, new centre | 9374 | 11.5 GB | 1.119 | 19.9 | 183 | 0.43 / 0.35 | 1.06 / 2.19 | 1.8×10⁻¹⁵ |

All three print "the radii polynomial FAILS" (exit 1). The window class falls about 100-fold per 10 harmonics and
extrapolates to pass near M = 62; the block (1.119), `farm_Y` (1.06) and `farm_c` (2.19) do not move with M. A block of
(90, 61, 60) takes 16 GB; the one try was killed by the kernel at 12.5 GB because other jobs held the memory. Y0 fell
from 1.6×10⁻⁶ to 1.8×10⁻¹⁵ once the centre's c had exact odd-harmonic zeros (float noise from `fftconvolve` had set a
floor); the bounds did not change. The block bound needs a different κ or a bigger J, which I did not search. `--mutate`
controls of `nk_second` cannot discriminate here, since the unmutated run already fails. **Not confirmed; the claim has
one implementation.** `REPORT_361s2.md` says as much ("`nk_second.py` was not run"); §12 should not read as if it were.

## 9. Point 8: the second solution — right

`compare_second_361.py CENTRE second21.npz first21.npz` (`conv.py` states share no code with `nk_point.py`):

| | ω | Δ = 2π/ω | A = \|Y₀,₁\| | ω/ω∞ |
|---|---|---|---|---|
| centre | 4.199926222345 | 1.496022781008 | 3.6685112731 | 1.0988427254 |
| second (`conv.py`, 21 harmonics) | 4.199926221109 | 1.496022781448 | 3.6685112730 | 1.0988427251 |
| first (`conv.py`) | 3.822135904958 | 1.643893745125 | 2.7192053326 | 1.0000000030 |

The centre differs from the second by 4.4×10⁻¹⁰ in Δ (the truncation at 21 harmonics; ± is a method difference, not an
enclosure). The distance of the centres is 0.378 in ω and 10.94 in the l1 norm of the scaled coefficients plus ω,
against a sum of radii of 4.4×10⁻¹² (2.06×10⁻¹⁶ here; 4.425×10⁻¹² is `nk_second`'s radius for the first solution in the
original problem, which is not an `nk_point` enclosure). The balls are disjoint in ω alone, since ω has weight 1 in both
norms. Controls exit 1: `first`, `self`, `radius`. Exit 0 for the plain run.

## 10. Point 9: faulty copies

`faulty_copies_361.py` closes once at full size and re-runs `bounds` per fault on the same matrices, inverse and
weighted sums. Its `none` line has every number of the real run. Whole-run controls run `nk_point.py` itself.

| fault | change | Z | C | Z + Cr | verdict |
|---|---|---|---|---|---|
| none | | 0.6519 | 1.20e13 | 0.6544 | closes |
| `land_zero`, `land_sign`, `land_m` | land term dropped, shifted, row M dropped | 0.6519 | 1.20e13 | 0.6544 | closes |
| `aw_nowt`, `nolanding` | landing weights | 0.6519 | 1.20e13 | 0.6544 | closes |
| `wt_one` | rounding weights 1 | 0.6519 | 1.20e13 | 0.6544 | closes |
| `gam_drop` | errV = 0 | 0.6519 | 1.20e13 | 0.6544 | closes |
| `C_low` | Cauchy's C / 100 | 0.6519 | 1.20e11 | 0.6519 | closes |
| `norm` | Tc without weights | 1.670 | 1.20e13 | 2.528 | no |
| `inverse` | X′ × 2.1 | 1.956 | 2.52e13 | 5.736 | no |
| `shift` (whole run, `nk_point.py`) | ω + 10⁻⁶ after Newton | 0.6518 | ∞ | ∞ | no: R 2.89, r 16.6, exit 1 |

Eight of eleven still close: **a finding**. The two that fail are the two that move the block class (`norm`, `inverse`)
and the centre (`shift`). A repair would be a check per term that fails when the term is off by 2×.

## 11. Wrong or loose in the notes

- A_all.md §3's C is not the C of the code (point 5).
- A_all_second.md §12: `landing_check.py` is run at ρ 1/32 with a 12 × 11 block, and it cannot see an error under 10⁴
  (point 1); the V bit-identity was checked at 2 threads, the run is at 4, and V's last bits move with the thread count.
- §12's centre is a file in a scratch folder (`REPORT_361s2.md` says so), so the run is not reproducible from the
  repositories alone.
- The statement that `high` and `wide` carry no rounding of V is right (point 3), and also means rounding is not the
  limit: Z is set by the class j > 91.

## 12. Not done

- A second closing: `nk_second` at (90, 61, 60) or larger (RAM), and a κ or J search for its block class.
- A check that `bounds` passes `col[:n]` as weights, and a landing check with a tight bound.
- Rounding of the closing run at 4 threads against a longdouble run of the same V.
