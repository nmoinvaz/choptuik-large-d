# Lemma S's tube over a box of parameters at M = 3, and the label flow with it (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Code `lemma6_tube_box.py` and `j1_labelflow_M3_rev.py` in solver/proof, raw `I364-tubebox-sprite/`;
python-flint 0.9.0, FLINT 3.6.0.

## Verdict

- **The tube is proved over the box, 10¹³ below what lemma S's own box run proves.** Forecast for R1 before the run:
  about 1.5×10¹⁵. Got R1 = 1.9598×10¹⁵ (largest corner; 2.726×10¹⁵ as Σᵢ|∂ρ/∂xᵢ|), R2 = 9.288×10¹⁶, so ρ(p) ≤ 339.11 +
  R1 b + R2 b² + 1.57×10¹⁸ b³ + 5.3×10²⁹ b⁴ over x ± b (ρ = 4F/(1 − lip₀), lemma S's norm). ρ_box = 1.9604×10⁶ at b =
  10⁻⁹ and 1.9600×10⁸ at 10⁻⁷, against 2.2×10¹⁹ and 2.2×10²¹ from the plain ball run. The contraction stays at 0.99357
  (the centre's; 0.993572 at 10⁻⁶) and F + lip ρ < ρ holds. *Certified* (computer-assisted).
- **The flow closes with the proved tube** at u\* = 0.00855, z₁ = 5.043×10⁻⁴: ‖(I + R̃)⁻¹‖ ≤ 1.112180, Σ ≤ 1.576530 at
  b = 10⁻⁹ (bars 1.2 and 1.6), 1.112328 and 1.576645 at 10⁻⁷. *Certified* given lemma S.
- **Controls pass.** The tube bounds lemma S's own ρ at 24 points per box (all 16 corners) and is within 1.2×10⁻⁴ of the
  largest; `--mutate=jet`, `half`, `series` exit 1. At M = 1, box 2×10⁻⁶: 2×10⁻¹² of B1_path_review's constants.

## 1. Where the factor 10¹³ comes from

ρ = 4F/(1 − lip₀) with F = maxⱼ wⱼ Σ_k aₖ|c_{j,k}|, c_{j,k} the coefficient of z^k of the residual numerator of Y_N, k ≥
N (p, v rows) or N − 1 (c rows). At the centre F = 0.5455 and ρ = 339.11; the factor 4/(1 − 0.99357) = 622 is the
contraction. **Order N carries it:** summed over the 13 components, orders N, N + 1, N + 2 give F 1.688, 0.031, 0.004
and the b-derivative 98 %, 2 %, 0.2 % of the three (`orders`); the v±3 row alone is 0.54. **The centre is small because
B₃ and C₃ are solved for its A and ω/ω_∞, which makes c_N vanish, not because it is the zero:** |c_N| = 4.5×10⁶⁰ against
|∂c_N/∂B₃| = |∂c_N/∂C₃| = 1.51×10⁷³, |∂c_N/∂(ω/ω_∞)| = 3.7×10⁷², |∂c_N/∂A| = 2.2×10⁷². The centre x̂ (`ZEROS[3]`) has A
and ω/ω_∞ rounded to 9 decimals and B₃, C₃ given to 12; the rounding of B₃ and C₃ is the size of what is left, ρ = 339.
**At the centre p̂ of Theorem A(3)'s certified zero ρ is 1.6×10⁻¹⁵** (N = 52). |x̂ − p̂| is 3.7×10⁻¹⁰ in A, 1.4×10⁻¹⁰ in
ω/ω_∞, 1.8×10⁻¹¹ in B₃ and 1.1×10⁻¹² in C₃. With the certificate's half-widths the zero lies within 4.7×10⁻¹⁰ of x̂, so
inside the ±10⁻⁹ box of §2 and §3 (`zero`, exit 0; `--box=3e-10` exit 1). A run at the point x̂ alone says nothing about
the zero: the box does.

**Real against wrapping at b = 10⁻⁹:** the real linear growth is 1.96×10⁶ (5780 × the centre); the
plain ball is 2.2×10¹⁹, so 99.99999999999 % is wrapping. It builds in the series recursion, not the residual products:

| series coefficient d_j(+3) | j = 5 | 10 | 20 | 30 | 40 | 43 |
|---|---|---|---|---|---|---|
| plain ball radius / b Σᵢ\|∂d_j/∂xᵢ\| | 16 | 3.8×10³ | 2.8×10⁷ | 1.4×10¹⁰ | 1.7×10¹² | 5.7×10¹² |

At the residual's first order the ratio is 0.8×10¹³ to 2.5×10¹³ in the 13 components (1.3 to 4.4 × the series'). Each
product of balls adds both radii without the cancellation of the true dependence (a factor of about 2 per order).

## 2. The bound

**Method.** The series coefficients are polynomials in x (the recursion divides by integers only), so is every residual
coefficient. Each is carried as a Taylor model in δ = x − x̂, |δᵢ| ≤ b: exact coefficients to degree K, and one
remainder radius for the rest, from sums of absolute values (series, polynomials in z, residual numerators). The
weights, exponents, N and vanishing orders are the centre's. F over the box is the largest, over the sign vectors s, of
Σ aₖ|c_{k,0} + b ∇c_k·s| (convex in δ, so a corner) plus the degree ≥ 2 terms and the remainder; with `--corners=0`,
Σ|∂ᵢ| b (ρ 2.727×10⁶ at 10⁻⁹). The Lipschitz matrix over the box (balls of the plain series, wide but entering only
through |·|) uses the centre's weights and the ball ρ_box. Then lip < 1 and F + lip ρ_box < ρ_box, which is lemma S on
the box with η_j ≤ (ρ_box/w_j)|z|^k_j.

| b | 10⁻¹² | 10⁻¹⁰ | 10⁻⁹ | 10⁻⁸ | 10⁻⁷ | 10⁻⁶ |
|---|---|---|---|---|---|---|
| ρ_box (K = 3) | 2298 | 1.963×10⁵ | 1.9601×10⁶ | 1.9598×10⁷ | 1.9600×10⁸ | 1.9624×10⁹ |
| ρ_box / 339.11 | 6.78 | 579 | 5780 | 5.78×10⁴ | 5.78×10⁵ | 5.79×10⁶ |
| contraction | 0.9935654 | 0.9935654 | 0.9935655 | 0.9935655 | 0.9935661 | 0.9935720 |

Table: `solver/proof/data/j1_tube_box_M3.csv` (`tubes --M=3 --K=3 --boxes=1e-12,1e-10,1e-9,1e-8,1e-7,1e-6 --csv=`).
K = 2 is used at 10⁻⁹ (1.96036×10⁶; remainder 229) and K = 3 at 10⁻⁷ (K = 2: 5.0×10⁸, its b³ remainder 2.3×10⁸). R2 is
the sum of the degree-2 Taylor coefficients (half the second derivatives); b²R2 is 0.09 at 10⁻⁹ and 929 at 10⁻⁷, 5×10⁻⁶
of R1 b. **Shared with lemma S:** fixed_point_M's Lipschitz code, intbound and the centre's weights. **Independent:**
the Taylor models against point runs (`check`: 10164 of 10164 coefficients inside at K = 2, 6776 of 6776 at K = 3;
`--mutate=jet` 1002 of 3388). Assumed: the identity that the residual coefficients below N vanish as polynomials in x
(the recursion; each Taylor coefficient checked to contain 0 and be below 10⁻⁶⁰).

## 3. The flow over the box (`flow --M=3 --ustar=0.00855 --z1=5.042898757493765e-4`, fine pieces beyond U = 1900)

`--tubefac` is ⌈ρ_box/339.11231⌉ of §2: 5781 at b = 10⁻⁹ and 578000 at 10⁻⁷ (the review used 10⁵ and 10⁷).

| box | tubefac | ‖R̃‖ | ‖(I + R̃)⁻¹‖ | Σ | radius of I + R̃ | author's (tube × 1) |
|---|---|---|---|---|---|---|
| ±10⁻⁹ | 5781 | 0.577932 | 1.112180 | 1.576530 | 7.9×10⁻⁷ | 1.112752 / 1.575964 |
| ±10⁻⁷ | 578000 | 0.578063 | 1.112328 | 1.576645 | 7.9×10⁻⁵ | 1.181840 / 1.629489 |

Both raw matrices overlap the author's in every entry; 673 s each. The tube is not the limit: with tube × 1 its share of
the radius is ≲ 6×10⁻¹⁷ (J1_flow_M3 6), so 3×10⁻¹³ and 3×10⁻¹¹ here; the radius is the wrapping of the product
(J1_flow_M3_review 3), about 400 × the true change of 2 per unit of x.

## 4. What is next for Theorem B(3) (no runs)

| input of Lemma J1's closing at M = 3 | status | what it would take |
|---|---|---|
| lemma S(3), r_p = 0.110, contraction 0.9936 | *certified*, one implementation; u\* at 0.9993 of the real edge | a second implementation of the contraction (the review's `check` covers the system) |
| its tube over x̂ ± b | *certified* (§2), real box ≤ 10⁻⁶, one implementation | above 10⁻⁶ not run (lemma S's plain box run has lip 1.04 at 10⁻⁵) |
| the zero, inside x̂ ± 10⁻⁹ | *certified* (Theorem A(3), given Braaksma's theorem; A_lemmas_M.md 7, §1 here) | none for the zero; Lemma P(3) on a complex polydisc (B3_scope 12.8, item 3) |
| I + R̃, Θ, Ξ, Σ at u\* = 0.00855 | *certified* given lemma S, two implementations | the slow-start term 1.3×10⁻⁴ and the start convention 1.2×10⁻⁴ (review 4) |
| ε_L, s_P, s_C on (0, z₁] | *proved* by hand (review 4), enclosed | none besides the two terms above |
| B5(1)'s sups and x, G and its ε-parts (×5.77, sampled), vt_lip, R_Φ | *numerical evidence*; balls only for Z ≤ 0.0038 | paths to real targets in D (c = 0.23) and ball sups at Z = 0.00855: days (B3_scope 12.8, item 2) |
| H2: W on the real segment, pad 10⁻¹², x ≤ 10¹⁰ | *numerical evidence* (`j1_h2_M3.py`, doubles) | Volterra recursion in ball arithmetic along γ′ ⊂ D, label bridge |
| H1: arc LC(3), J-arc record at L₀ = 20, d ≈ 5×10⁻³ | records *certified* (B3_scope 16), record used unscaled; data term not run | run J1_lemma 2's data term at M = 3 |
| (slow data) × (ε-parts) products, \|P\|, \|C⁻¹\| ≤ 1.001, secant = derivative | *assumed* | state and enclose them; the review's Jacobian over Y_N ± tube replaces the third |
| B5_inner Lemma 2's limit ε → 0 | *proved* by hand (any M), checked numerically at M = 1 only | `b5_system.py` at M = 3; the review covered the truncated system |
| Braaksma's theorem | *assumed*, named | nothing; keep it named |

With these, ρ < 1 of J1_flow_M3 6 (0.039 at ln n = 82; 0.169 with G × 5.77) give a *certified* J1(3), given Braaksma.
