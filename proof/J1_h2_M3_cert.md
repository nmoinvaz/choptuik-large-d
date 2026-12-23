# H2 at three harmonics along the spiral paths, in ball arithmetic (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_h2_path_M3.py` (python-flint
0.9.0, FLINT 3.6.0, 192 bits), table `solver/proof/data/j1_h2_path_M3.csv`, raw `I364-h2path-sprite/`. Status words as
in AGENTS.md.

## Verdict
- **H2 at M = 3 closes in balls at ln n = 82 with 4 path targets at pad 10⁻¹² (3 at 5×10⁻⁸)**, and at 89 and 100 (§3).
  *Certified* (computer-assisted) given the inputs of §5. A second program, written blind, closes H2 at ln n = 82 with
  4 targets too, with E_vol within 0.03 and Σx_Φ within 3.5 % ([J1_h2_M3_second.md](J1_h2_M3_second.md)).
- **My forecast was wrong, and I wrote it late** (forecast.md, after the first run): I expected the enclosed Σx_Φ at 3
  to 30 times the sampled ones. They are 0.86 to 1.06 times: the path lies inside the sector the sampled sups ran
  over.
- γ′ lies in lemma S's domain D (r_p = 0.110) in balls for 21 targets (largest U₀|z|/(cos θ + sin θ) 0.9993); c = 0.03
  to 0.00855 is refused (1.433). The largest component is x_Φ = 3.2×10⁹ at 0.00855, under the input 10¹⁰.

## 1. Parts 1 and 2: the state and the constants on the path
γ′(t): the ray arg z = π/2 + 0.3 from |z| = 0.002 to r₁ = t e^{−cα}, then ρ = t e^{−cθ}. Y_in = Y_N + tube:
`rev.lemma_S`, r_p = 0.110, real box ±10⁻⁹, tube ρ_box = 5781 × the centre's (J1_tube_box 3), read at points of γ′.
**A cell** is the z-box of the exact parametrization over an interval of r (ray) or θ (spiral): a rectangle, no disc,
no Taylor model in s, tested in D in balls; `b5_bounds`' cells give P, Φ/z, C, Q′ on it, the state widened by XBALL
ε₀/z₀ = 1.2×10⁻¹⁹ (XBALL = 10¹⁴, ε₀ = e^{−82}). **Count:** width 0.02 (relative in |z|; Δθ), 114 to 145 cells a path
(widths 0.04, 0.02, 0.01: E_vol 18.909, 18.895, 18.885 at 0.00855; the box ±10⁻⁷ with tube × 578000: 18.651 as ±10⁻⁹).
Largest over the paths (sampled sups in brackets):

| γ_ΦP | γ_ΦΦ | γ_ΦC | γ_CP | γ_CC | γ_Cϑ | R_Φ | R_C | T_F | G_max | ℓ_C | vt_lip |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 80.3 (80.4) | 12.0 (12.1) | 98.7 (105) | 1.43 | 3.87 | 0.515 | 64.0 (67.2) | 3.85 (3.91) | 4.47 (5.00) | 63.6 | 10⁻¹⁵ | 6850 |

The forcing is the inner residual at Y_in. **The one input from the outer problem is the start data δ** = (δ_P, δ_Φ,
δ_C, δ_ϑ) = (1, 200, 10, 20), (H8)(ii) of B8(3); it enters B5(1)(3)'s x⁰ = (I − L)⁻¹(F + δ) at Z₀ = 0.0020935 (x_Φ
5.44×10⁴).

## 2. Part 3: the recursion (an upper sum; 21 targets in the CSV, five here)
Kernel on a cell ≤ exp((max h_j − min h_i)/2), h = Re 1/z; integrand by the gain cell's sups; unknown by its cell sup;
the cell's own term by a ball solve of (I − C)X = a (row sums of D⁻¹CD < 0.5).

| t | c | E_vol ball (sampled) | Σx_Φ ball (sampled) | ratio | max x |
|---|---|---|---|---|---|
| 0.0045 | 0.010 | 12.518 (12.58) | 1.72×10⁷ (1.7×10⁷) | 0.98 | 7.1×10⁶ |
| 0.006 | 0.0612 | 14.273 (14.37) | 9.76×10⁷ (1.0×10⁸) | 0.95 | 4.0×10⁷ |
| 0.0072 | 0.1672 | 16.736 (16.88) | 1.16×10⁹ (1.3×10⁹) | 0.91 | 4.7×10⁸ |
| 0.0081 | 0.2339 | 18.488 (18.67) | 6.76×10⁹ (7.7×10⁹) | 0.88 | 2.7×10⁹ |
| 0.00855 | 0.2339 | 18.651 (18.85) | 7.95×10⁹ (9.2×10⁹) | 0.86 | 3.2×10⁹ |

**The spread below is a discretization range, not an enclosure of the exact majorant** (each number is an upper
bound). At t = 0.00855, Δh ≤ 0.04, 0.02, 0.01, 0.005 per quadrature cell give E_vol 18.895, 18.755, 18.685, 18.651:
the excess halves, the limit is about 18.62. The rows use dh = 0.005.

## 3. Part 4: the bridges (V, Λ from `rev.generator`: ‖V‖ ≤ 1.399, ‖V⁻¹‖ ≤ 1.660, μ ∈ [2.2176, 2.2370])
Fewest path targets, breadth-first over the 21; B5(1)(3) anchors Z = 0.0020 to 0.0027; real-axis sups γ_F 61.4, γ_P
98.0, γ_C 157.4, κ_P 3.21, κ_C 7.12, R_Φ 47.8, R_C 3.60, T_F 3.13 (state widened by pad).

| ln n | pad 5×10⁻⁸: targets (anchor Z) | pad 10⁻¹²: targets (anchor Z) |
|---|---|---|
| 82 | **3**: 0.0030, 0.0038, 0.0052 (0.0026) | **4**: 0.0030, 0.0036, 0.0045, 0.0058 (0.0027) |
| 89 | 2: 0.0033, 0.0048 (0.0027) | 4: 0.0030, 0.0033, 0.0040, 0.0055 (0.0026) |
| 100 | 2: 0.0030, 0.0045 (0.0024) | 2: 0.0033, 0.0048 (0.0026) |

The doubles of J1_M3 2 (targets free) gave 3, 2, 2 and 4, 3, 2. The pass (at most 6 targets at 82, pad 10⁻¹²) holds;
the last bridge's bound at z = 0.0085 is above the actual |Z¹|.

## 4. Controls (`check`: exit 0 at M = 3 and 1; other codes in `exit_codes.txt`)
- **(a)** 20 random points on each of the 5 table paths: the double blocks and forcing of `j1_h2_M3` lie below the
  cell bounds, inside their cell's box; cell/double 1.0000 to 1.0615 (entries over 1 % of the block's sup): factor 1.25.
- **(b)** M = 1, c = 0.03: ∫g = 0.34272 (record 0.34284, doubles 0.3415); x_end (122, 1.03×10⁵, 17.1) above the actual
  |Z¹| (0.364, 84.7, 3.435); E_vol 9.186 (doubles 9.384). M = 3, u\* = 0.0081: x_end (4.8×10⁵, 3.0×10⁹, 294.5) is
  above the actual |Z¹| too.
- **(c)** `--mutate=loopsign`, `fastsign`, `cell` exit 1 at M = 3 and at M = 1 (caught by (a), by (b) and the planted
  recursion, by (a)). **(d)** c = 0.03 to 0.00855 is refused, and `path` exits 1.
- **Planted truth:** the same constant gains through this sum and `j1_h2_M3.volterra` (trapezoid) give ratios 1.127,
  1.061, 1.029, 1.014 at dh 0.02 to 0.0025. **Second implementation:** `rev.eval_Z` against `jac_blocks` at 6
  midpoints overlaps to 2×10⁻¹⁷; `b5_formulas.checks` at M = 3 agrees with the model to 10⁻⁴⁶; the bridge matches
  `bridge_from` to 1.3 %.

## 5. Part 5: Lemma H2(3) (conditional)
M = 3, κ = 0.3, z₀ = 0.002, u\* = 0.00855, ln n ≥ 82, p in x̂ ± 10⁻⁹. At each target of the chain n|W_j| ≤ x_j m_j on
γ′ (CSV); on a real stage n|W_j| ≤ x′_j m_j with max_j x′_j/(nz) ≤ 10⁻¹²; on (0, s₀] by B5(1)(3).
- **Proved here (certified, given lemma S(3) and the tube over the box):** γ′ ⊂ D, U₀u\* = 0.9993; the constants of
  §1; x⁰ at Z₀ and the anchors; the sums of §2; V, Λ, norms; the chain of §3. Trusted: `lemma6_sector_M`, `b5_bounds`,
  `b5_formulas`, `j1_h2_path_M3`.
- **Input:** (H8)(ii): δ above, M = 1's values. They cover B8(3)'s certified ones from ln n = 66 on: δ_P < 10⁻⁶, δ_Φ ≤
  200, δ_C = 3.727, δ_ϑ = 7.455 (B3_scope 15).
  (H8)(i), W analytic up to the path, is **not** given by B8(3): it closes in arc mode only, on |z| ≤ n^{−0.4} (B3_scope
  15.1), and its full mode needs ln n ≥ 180 at radius 0.0035 < u\*. At M = 1, Lemma C ([B1_ustar.md](B1_ustar.md) 2)
  needs (H8)(i) at the start of the path only and continues W from there; the same step from the arc to z₀ at M = 3 is
  *open*. vt_lip is enclosed (6850), entering as 2ε₀ vt_lip XBALL = 3×10⁻¹⁸.
  The pad 10⁻¹² is the cell width B5 assumes.
- **Assumed:** F′'s continuity argument and Lemma Π (B_chain 17.3, 17.6; by hand at M = 1, used at M = 3), with the
  secant Jacobian bounded by the cells' sup over Y_in ± XBALL ε/z₀ (replaces J1_M3 3's "rest ≪ 1"); J1_lemma 3's label
  bound at 4 × 4; B5(1)(3) bounding W on the ray at |z| = z₀; ρ_box = 5781 ρ_centre; Braaksma's theorem.

## 6. Not done; reported
Not done: a second implementation of `cell_inner`'s η terms (10⁻¹⁹ here); ln n below 82; J_max of
B_chain 17.3 (b) is not read; the JSON hand-over rounds to doubles (10⁻¹⁶). Reported, not fixed: J1_M3 5 and
`j1_h2_M3.py` name the raw folders `I364-j1m3-sprite` and `I364-sprite`; `b5_formulas.py` has no `--M`.
