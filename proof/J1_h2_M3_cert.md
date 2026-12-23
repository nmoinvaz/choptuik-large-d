# H2 at three harmonics along the spiral paths, in ball arithmetic (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_h2_path_M3.py` (python-flint 0.9.0, FLINT 3.6.0,
arb at 192 bits), table `solver/proof/data/j1_h2_path_M3.csv`, raw `I364-h2path-sprite/`. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

- **H2 at M = 3 closes in ball arithmetic at ln n = 82 with 4 path targets at pad 10⁻¹², and with 3 at pad 5×10⁻⁸** (§4). *Certified*
  (computer-assisted) given the inputs of §6, by one implementation, with no independent review yet. J1_M3 2 (doubles): 4 and 3.
  It closes at 89 and 100 too (4, 3 at 10⁻¹²). H2 does not set ln n₀(3).
- **My forecast was wrong, and it was written late.** I expected the enclosed Σx_Φ to be 3 to 30 times the sampled ones (forecast.md,
  put in the file after the first run). They are 0.86 to 1.06 times: the path lies inside the sector the sampled sups ran over, and the
  cells and the quadrature add 1 to 6 %. At the five targets E_vol is 0.06 to 0.20 below the sampled (§3).
- **γ′ lies in lemma S's domain D** (r_p = 0.110) for all 12 targets in balls; the largest U₀|z|/(cos θ + sin θ) is 0.9993 (t = u\*). A
  path with c = 0.03 to 0.00855 is refused (1.434).
- The largest component is x_Φ = 3.2×10⁹ at 0.00855, below the input 10¹⁰. B5(1)(3)'s super-solution exists in balls at Z₀ = 0.0020935
  (x_Φ 5.44×10⁴, sampled 5.2×10⁴) and at the anchors Z = 0.0020 to 0.0027.

## 1. Part 1: the state on the path

γ′(t): the ray arg z = π/2 + 0.3 from |z| = 0.002 to r₁ = t e^{−cα}, then ρ = t e^{−cθ} (c as j1_h2_M3's `pick_c`, in balls). Y_in = Y_N
+ tube: `rev.lemma_S` at r_p = 0.110 over the real box ±10⁻⁹ (N = 44, ball coefficients), the tube ρ_box = 5781 × the centre's =
1.9604×10⁶ (J1_tube_box 3), read at points of γ′ only. **Cell:** the z-box of the exact parametrization over an interval of the path
parameter (r on the ray, θ on the spiral), a rectangle in (Re z, Im z); no disc, no Taylor model in s. Each is tested in D in balls
(θ ∈ [0, 3π/4], U₀ρ_max below the smaller end value of cos θ + sin θ, concave there). `BB.cell_inner` gives P, Φ/z, C, (C − 1)/z, Q′ on
the box with the state widened by XBALL ε₀/z₀ = 1.2×10⁻¹⁹ (ε₀ = e^{−82}, XBALL = 10¹⁴ an input of the bootstrap ball, 2 max x ≤ XBALL
checked). **Count:** gain cells of width 0.02 (relative in |z|; Δθ), 114 to 145 per path. At t = 0.00855, widths 0.04, 0.02, 0.01 give E_vol
18.909, 18.895, 18.885 (dh 0.04). The box ±10⁻⁷ with tube × 578000 gives 18.651 as ±10⁻⁹ does (`tube1e-7_0.00855.json`).

## 2. Part 2: the constants (`BB.cell_jac`, `cell_residual`, `cell_eps_part`, `cell_vt_lip`, as at M = 1)

Largest over the 12 paths, each an upper bound of a cell sup; the sampled sector sups of J1_M3 3 and J1_flow_M3 4 at Z = 0.00855 in brackets.

| γ_ΦP | γ_ΦΦ | γ_ΦC | γ_CP | γ_CC | γ_Cϑ | R_Φ | R_C | T_F | G_max | ℓ_C | vt_lip |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 80.30 (80.4) | 11.99 (12.1) | 98.7 (105) | 1.43 | 3.87 | 0.515 | 64.0 (67.2) | 3.85 (3.91) | 4.47 (5.00) | 63.6 | 1.1×10⁻¹⁵ | 6850 |

Start sector |z| ≤ 0.0020935, 757 cells: R_Φ 67.2, R_C 3.78, T_F 3.98 (the path values are smaller: the path misses the sector's worst corner).
The forcing is the inner residual at Y_in (no outer term). **The one input defined through the outer problem is the start data δ** =
(δ_P, δ_Φ, δ_C, δ_ϑ) = (1, 200, 10, 20) of (H8)(ii) (B8(3): δ_Φ = 181.4); it enters x⁰ = (I − L)⁻¹(F + δ) as an input.

## 3. Part 3: the recursion (upper sum in balls)

Kernel on a quadrature cell ≤ exp((max h_j − min h_i)/2), h = Re 1/z; integrand by the gain cell's sups; unknown by its cell sup; the cell's own
term solved by a ball solve of (I − C)X = a with row sums of D⁻¹CD below 0.5 (so I − C has a nonnegative inverse). b-mode: 2 max T_F/sin φ.

| t | c | max U₀ρ/(cos+sin) | E_vol ball (sampled) | Σx_Φ ball (sampled) | ratio | max x |
|---|---|---|---|---|---|---|
| 0.0045 | 0.010 | 0.7825 | 12.518 (12.58) | 1.72×10⁷ (1.7×10⁷) | 0.98 | 7.1×10⁶ |
| 0.006 | 0.0612 | 0.9491 | 14.273 (14.37) | 9.76×10⁷ (1.0×10⁸) | 0.95 | 4.0×10⁷ |
| 0.0072 | 0.1672 | 0.9359 | 16.736 (16.88) | 1.16×10⁹ (1.3×10⁹) | 0.91 | 4.7×10⁸ |
| 0.0081 | 0.2339 | 0.9467 | 18.488 (18.67) | 6.76×10⁹ (7.7×10⁹) | 0.88 | 2.7×10⁹ |
| 0.00855 | 0.2339 | 0.9993 | 18.651 (18.85) | 7.95×10⁹ (9.2×10⁹) | 0.86 | 3.2×10⁹ |

Seven more targets (0.0030 to 0.0066) are in the CSV. **The ± here is a discretization range, not an enclosure of the exact majorant:** every number is an
upper bound, but the sup-sum overestimates the integral of the kernel. Quadrature cells with Δh ≤ dh at t = 0.00855: dh 0.04, 0.02, 0.01, 0.005 give E_vol
18.895, 18.755, 18.685, 18.651 (65730 cells; the error halves with dh, limit about 18.62). The five rows use dh = 0.005. **Planted truth:** the same constant gains through
`j1_h2_M3.volterra` (trapezoid, 3000 points) give ball/trapezoid 1.127, 1.061, 1.029, 1.014 at dh 0.02 to 0.0025 (§5).

## 4. Part 4: the bridges (`bridge`: V, Λ from `rev.generator`, `rev.eigen_frame`; ‖V‖ ≤ 1.399, ‖V⁻¹‖ ≤ 1.660, μ ∈ [2.2176, 2.2370], δ ≤ 0.0194)

__BRIDGETABLE__

## 5. Controls (a) to (d), and two more

__CONTROLS__

## 6. Part 5: Lemma H2(3), restated

__LEMMA__

## 7. Not done; reported

__NOTDONE__

## 8. Reproduce

__REPRO__
