# Review of section 15 of the second box certificate, e in [9/2500, 21/5000] (#361, P2)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-25. Under review: section 15 of
[A_all_box_second.md](A_all_box_second.md), `solver/inner_conv/nk_box_second.py` (sha256 a3dba206 on main; 7c2be774 made
the 49 records) and the records of raw folders I361-box-lower-macm3 and I361-box-lower2-macm3. My scripts, in
`solver/inner_conv`: `nk_box_49_check.py` (+ `.sh`), `_diff`, `_disc`, `_repeat`, `_ratios`, `_lemma1`, `_z2`; the
columns come from `nk_box_low_check.py sample` of the earlier review (it shares only the centre files). Logs,
`forecast.md`, `REPORT.md` (with the diffs to the note): raw folder I361-box49rev-sprite.

## Verdict

**The claim stands for every real D ≥ 240.1**: every real e in [0, 21/5000], so every D ≥ 2 + 5000/21 = 240.095.
I found no wrong bound and no interval that fails. I found two gaps in the argument (a condition the program does not
test; both hold at all 49 records) and six wordings, ranked at the end. The status of section 15 stays *certified*
with the trusted code of section 11. Not done: Lemmas 1 and 3 on the *complex* disc were not recomputed (nothing here
reaches complex e; I checked the real diameter of two discs), and no interval was run again (10.5 GB; the sprite has 8).

## 1. Forecast (scored)

I named the disc interpolation and Lemma 1 near its limit. Neither fails. The disc's bound is the textbook one (section
3) and is 16 times above the columns on the real diameter. Lemma 1 closes with at least 0.7% to spare in e_r on the last
interval. The assembly and the zero-width change held as expected.

## 2. The two program versions

`diff old new` has four hunks, each guarded by a value that is zero only at zero width:

| line | change | at positive width |
|---|---|---|
| 342 `load_centre` | `amin < bmax` becomes `<=` | all 7 centers have amin < bmax |
| 373 `shift_to` | new `if not wide:` branch (degree-0 centre) | `wide` = bmax − amin ≠ 0: skipped |
| 662, 672 `bounds` | `X if s.h else Y` for r and τ | `s.h` ≠ 0 (a < b in all 49): X, the old expression |

`nk_box_49_diff.py OLD NEW` replaces the two conditionals by X, removes the `if not wide:` block, reads `<=` as `<`
and compares the syntax trees: **equal** (exit 0). `--mutate=const` and `--mutate=guard` exit 1. So no line that
differs can change a record of nonzero width.

## 3. The hypotheses at the new settings (J = 66, J_c = 80, J_w = 160, L = 151, ρ′/ρ = 11/10, p = 9 or 11)

| lemma | condition | value | tested by |
|---|---|---|---|
| 1, real t | closes at levels J+1, ∞, and at ρ′; d = 1 | closes | `enclose`, `SystemExit` l. 434 |
| 1, disc | q < 1, ε₁(2J+4) < 1, closes at e_r | q ≤ 3.0×10⁻³; ε₁(2J+4) ≤ 0.591; e_r 0.00412 to 0.004325 | l. 666, 644, 434 |
| 2 (Y₀) | q = Σ\|ω̄ₖ\|/ω̄₀ < 1 for q/(1 − q); centre degree 9 or 11 cut at KDEG 7 | q ≤ the disc's 3.0×10⁻³; any cut polynomial is allowed, its defects are exact | the disc's q, larger, l. 666 |
| 3, 3a, 4 | g < 1 for columns and ω (real, disc, ρ′) | closes | `colbound` l. 443 |
| 5 | **r = rdisc/h > 1**; nodes in [−1, 1]; Λ ≥ Σ\|ℓᵢ\| | r ≥ 10.00; Λ 2.5603, mine 2.5486, maximum 2.5448 | **no** (finding 1); `lebesgue` |
| 6 | J_w ≥ J+1; `lost_solve` g < 1 | (10/11)⁹⁴ = 1.3×10⁻⁴ times C′ | l. 472; J_w ≥ J+1 no, holds |
| 7 | g < 1 with ρ̂ = ρ/(2(J+3)) | closes | `assert` l. 875 |
| 8 | ν₁ > M | 91 > 51 | by construction |
| 9 | Cauchy radius x < ω̲ − r\* | x ≤ 2.0, ω̲ ≥ 3.7252 | **no** (finding 2); l. 944 skips a `SystemExit` |
| rounding | UP = 1 + 10⁻⁹ over sums of n terms; γ_n, n = 4(J_w+3)(2(L+1)+J_w+20) | sums of at most ≈ 10⁶ terms, n u ≈ 10⁻¹⁰; γ = 3.5×10⁻¹¹ | by size |
| centre | J + 2 ≤ J_c, L ≥ M_c | 68 ≤ 80, 151 ≥ 111; not needed for soundness: defects are exact | by size |
| cover | KDEG = 7, centre hash, ρ equal | 49 of 49 | `nk_box_49_check.py` (`cover` skips KDEG) |

**The disc bound, derived.** Let g(t) = P DΦ(x̄(t), e(t)) h, h a unit vector, x̄ the cut polynomial. On |t| ≤ r it is
analytic with values in ℓ¹ (Lemma 4: q < 1 and ε₁(2J+4) < 1 keep every denominator off 0) and ‖g‖ ≤ M. Cauchy's estimate
gives ‖g_k‖ ≤ M r⁻ᵏ. The interpolant I_p at the p + 1 Chebyshev nodes keeps the terms of degree ≤ p, so g − I_p g = τ −
I_p τ with τ = Σ_{k>p} g_k tᵏ. For real |t| ≤ 1, ‖τ(t)‖ ≤ M r⁻⁽ᵖ⁺¹⁾/(1 − 1/r) and ‖I_p τ(t)‖ = ‖Σ τ(tᵢ)ℓᵢ(t)‖ ≤ Λ times
the same. So at every real e of the interval ‖g − I_p g‖ ≤ (1 + Λ) M r⁻⁽ᵖ⁺¹⁾/(1 − 1/r). The program has this:
`interp = a†(1 + Λ)τ`, τ = max(M_h, M_ω) r⁻⁽ᴾᴰ⁺¹⁾/(1 − 1/r) (l. 672, 819). In arb, from the records' `Mh`, `Mw`, `r`,
`PD`, I get τ no larger than the stored one (10⁻¹²) and `interp ≥ a†(1 + Λ)τ` in all 49. It needs r > 1: for r < 1 the
factor is negative. The part of Z: 9×10⁻⁵ to 1.0×10⁻⁴ (PD = 9, r = 25), 6.4×10⁻⁴ to 8.9×10⁻⁴ (PD = 11, r = 12.5),
1.23×10⁻² and 1.29×10⁻² (PD = 11, r = 10). What M bounds I checked only on the real diameter (`nk_box_49_disc.py`, the
two r = 10 intervals, t = ±10, e = m ± rdisc, 12 columns, rows to 140): Σ|dΦ h| ≤ 0.0192 M_h and 0.0617 M_ω;
`--mutate=shrink` (M ÷ 1000) exits 1. So M holds there by a factor of 16 and more.

## 4. The assembly from the 49 records (`nk_box_49_check.sh RAW`, python-flint, no import of the program; exit 0)

- Z is the largest of Z_near, Z_far_mu, Z_far_j, and Z_near is the worst column's five parts: Σ ≤ Z ≤ 1.000000003 Σ
  (arb). Y₀ ≥ Σ of its five parts and ≤ 1.000000003 Σ. (1 − Z)² − 2Z₂Y₀ > 0 for all 49; the record's r_min is above the
  smaller root, r_max below (1 − Z)/Z₂; p(r_min), p(r_max) < 0; Z + Z₂r_max < 1; r_max ≤ r\* = 10⁻⁶ (a constant of the
  program).
- End points: a₀ = 0, bₖ = aₖ₊₁ exactly, b₄₈ = 21/5000, each width positive, each a = a_min + k·width of its centre. The
  CSV's 49 rows equal the records.
- Largest Z 0.966707 on [81/20000, 41/10000]; r_min ≤ 3.287×10⁻¹², r_max ≥ 1.316×10⁻¹². The margin (1−Z)²/(2Z₂Y₀) is
  **1.696 on [209/50000, 21/5000]**, the least of the 17 new (25.5 at the first); 1.371 on [2753/850000, 21/6250]
  (section 14). With the sum of the parts' maxima instead of Z the last is 1.389.
- The 48 joins from the centers: cut at degree 7, evaluated at the shared e as exact rationals, plus 2·rows·cols·8·2⁻¹²⁸
  for the program's rounding of its shifted coefficients. 42 inside a centre: ≤ 2.24×10⁻²⁵. Between centers: 1/2000
  5.9×10⁻²⁴, 13/10000 2.5×10⁻¹⁶, 21/6250 5.6×10⁻²⁴, **9/2500 1.4×10⁻²⁵, 1/250 2.1×10⁻²⁵, 41/10000 2.5×10⁻²⁵** (the note:
  2.6×10⁻²⁵). Largest (distance + r_min(left))/r_max(right): 0.320.

## 5. My own numbers (`nk_box_low_check.py sample`; four e, none a node; `nk_box_49_ratios.py` exits 0)

| e | interval | ‖F‖ = ‖A F‖ | Y₀ | (67, 1): mine of bound | (67, 3), then the rest |
|---|---|---|---|---|---|
| 3.838603×10⁻³ | [19/5000, 12/3125] | 9.9×10⁻¹⁹ | 1.10×10⁻¹⁴ | 0.8006 of 0.9244 (0.866) | 0.865, ≤ 0.86 |
| 4.070259×10⁻³ | [81/20000, 41/10000] | 9.6×10⁻¹⁹ | 1.25×10⁻¹⁴ | 0.8249 of 0.9667 (0.853) | 0.853, ≤ 0.84 |
| 4.054739×10⁻³ | [81/20000, 41/10000] | 9.6×10⁻¹⁹ | 1.25×10⁻¹⁴ | 0.8232 of 0.9667 (0.852) | 0.851, ≤ 0.84 |
| 4.194235×10⁻³ | [209/50000, 21/5000] | 9.5×10⁻¹⁹ | 1.31×10⁻¹⁴ | 0.8381 of 0.9663 (0.867) | 0.867, ≤ 0.86 |

The first three e are random (seed 361049) and fell in two intervals; the fourth (seed 361050) is in the interval with
the least margin. All 80 columns are below their bounds. The block part of (67, 1) is within 0.1 to 0.7% of its bound;
my tail is 0.28 against 0.40 to 0.41. ‖F‖ is 10⁻⁴ of Y₀. `--mutate=noinv` on the last: largest ratio 7.04, exit 1. Z₂
(`nk_box_49_z2.py`, last interval, e = 4.194235×10⁻³): central differences of my columns, ±10⁻⁵ along ω and Y at (0, 1),
(1, 1), (10, 7), (66, 1), (67, 1), all 36 pairs: ‖D²Φ[k, h]‖ ≥ 3.64 at most (ω, ω), against Z₂/a† = 1763;
`--mutate=bound` exits 1. A lower bound at the centre, 2×10⁻³ of Z₂/a†.

## 6. The repeat on dh610 (`nk_box_49_repeat.py`, exit 0)

Interval 4 of 5, macm3 (7c2be774, Accelerate) against dh610 (a3dba206, OpenBLAS). The non-float keys are equal; 18 of 78
floats are equal (the tail of Z, Z_far_j, ω, the disc's r, q, d); the other 60 differ by at most 1.01 times the relative
change of a† = ‖A‖ (5.18×10⁻¹¹). r_min and r_max move by 6.2×10⁻¹¹ and 5.3×10⁻¹¹, Z by 4.9×10⁻¹⁴. That is the size
rounding gives: A is the inverse of a 3485 × 3485 block with ‖A‖ = 1.45×10⁷, so ε·κ ≥ 1.6×10⁻⁹. `--mutate=shift` (Z₂ ×
(1 + 10⁻⁶)) exits 1.

## 7. Planted faults (`nk_box_49_check.sh RAW --mutate=…`; each exits 1, the script without one exits 0)

| fault | caught by |
|---|---|
| `zraise`: Z of one record 1.01 | Z not the largest of its three; Z ≥ 1 |
| `drop`: an interval left out | gap: covered to 611/212500, next starts at 2547/850000 |
| `moved`: a centre's ω moved by 10⁻¹¹ | the join at 21/6250: 1.0×10⁻¹¹ + r_min > r_max (1.04×10⁻¹¹), alone |
| `endpoint`: one b moved by 10⁻¹² | not the 13th of 17 of its centre; the gap; the disc radius |
| `dropterm`: the tail left out of one Z | the parts of Z exceed Z |
| `kdeg` (degree 8), `disc` (5 half-widths) | KDEG 8; r below 10 |

## 8. The text of section 15 and its two quotations

The three results rows, the part-of-Z sentence, 2.6×10⁻²⁵, 3.29×10⁻¹² and 1.31×10⁻¹² match the records (`--table`).
`nk_box_second_delta.py` exits 0: 216 of 216 rows inside. The scan table agrees with `scan_J60/66/72.log`. On the last
interval Lemma 1 closes at rdisc 1/6400 (e_r 0.004346) and not at 1/6000 (0.004357); the run used 1/8000 (0.004315),
0.7% in e_r from the limit (`nk_box_49_lemma1.py`). `A_finite_D.md` (l. 42–44) and `ALL_HARMONICS_MAP.md` (l. 32) say
"closes, not reviewed" and claim no more than is shown.

## Findings, ranked (no wrong bound)

| # | kind | where | what |
|---|---|---|---|
| 1 | gap | program l. 662 | r = rdisc/h > 1 is not tested; for r < 1 τ is negative and Z too small, silently. All 49 have r ≥ 10. |
| 2 | gap | program l. 928–944 | x < ω̲ − r\* of Lemma 9 is not tested and `except SystemExit` skips a failing x. ω̲ ≥ 3.725, x ≤ 2: holds. |
| 3 | wording | note l. 681 | "Z rises with e, to 0.9663": the largest Z is 0.9667 on [81/20000, 41/10000]; it falls to 0.9568 at 41/10000. |
| 4 | wording | note l. 682 | "ends for lack of run time": margins 3.02, 2.65, 2.30, 1.98, 1.70 pass below 1 near e = 0.00426 (a fit, not a run). |
| 5 | wording | note l. 695 | "by any choice of J": J = 60, 66, 72 were run. |
| 6 | wording | note l. 624, 671–673 | 2 + 5000/21 = 240.095, printed 240.10; D labels 279.77, 245.90, 245.91 are rounded inward (no gap in e). |
| 7 | wording | note l. 711 | "differ from the 9th digit on": r_min differs at the 11th digit, Z at the 13th. |
| 8 | wording | note l. 10, `A_finite_D.md` 44, MAP 32 | "not reviewed". |

```diff
@@ nk_box_second.py bounds, after l. 662
+        if s.h and not r > 1: raise SystemExit("the disc must hold more than the interval")
@@ second, def g(x), first line
+            if not x < wl: raise SystemExit("the Cauchy radius is not below omega")
```
