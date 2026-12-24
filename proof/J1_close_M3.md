# Lemma J1 at three harmonics as one closed statement (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_close_M3.py`, records
`solver/proof/j1_close_M3_*.json`, raw `I364-j1close3-sprite/`. python-flint 0.9.0, FLINT 3.6.0, arb at 192 bits.
Status words as in [AGENTS.md](../AGENTS.md). Numbers from `close` are arb upper bounds, no ±.
## Verdict
- **Lemma J1(3) closes in balls at all 9 rows run** (u\* = 0.0045, 0.0072, 0.00855; ln n = 82, 89, 100; H2's chain at
  pad 10⁻¹², 4, 4, 2 targets). At u\* = 0.00855: ρ = 0.151, 0.039, 0.0050. **The smallest ln n at which every
  hypothesis holds is 73** (ρ = 0.915 at u\* = 0.00855; 72 for u\* ≤ 0.0072, 70 for 0.0045), **limited by H5's ε-part
  G₁ ∝ n^−0.2 with H2's pad** (§4).
- **(H8)(i) on the sector is no longer a hypothesis.** B5(1)(3) is proved from the arc alone (§1 d: Lemma C′), the
  other use of it, (M) at M = 3, by induction over the chain's stages (§1 d); both from B8(3)'s arc mode, (H8)(ii)
  from ln n = 66. Also by hand: (N), (S1); A2, A4 of B3_scope 15.4.
- *Certified* (computer-assisted) given lemma S(3) with its tube, B8(3)'s arc mode and Braaksma's theorem. Part 1 (a) to
  (f) hold for every odd M; counts written for M = 1 stood at M = 3 in two scripts (§5): none moves a verdict.
- A second reader ([J1_close_M3_review.md](J1_close_M3_review.md)) found no gap in Lemma C′, (M) or the Schwarz step,
  and their own closing gives the same ρ in every row to 4×10⁻¹⁴. Quote ln n = 82: at 73 the dominant inputs may grow
  by only 5 to 10 %.
- The slow data are not the limit: d = 1.3×10⁻⁴ at 82 (the zero start's slow components, J1_flow_M3_review 4; the
  J-arc part is 2×10⁻¹³ at L₀ = 82, 1.1×10⁻² with the L₀ = 20 record: §2). Controls: §4.
## 1. Part 1, odd M: NO = M + 1, NE = M + 2, N = 3M + 4 unknowns (P, Φ, C)
**(a) F″'s continuity argument.** Ball 𝔅 = {|W_P|, |W_C|, |W_ϑ| ≤ Xε, |W_Φ| ≤ Xε|z|}, X = XBALL = 10¹⁴. On γ′ |z| ≥
z₀, so the scaled W (P, Φ/z, C, (C−1)/z) is ≤ Xε₀/z₀ = 1.2×10⁻¹⁹, the widening of the cells. Let s\* be the sup of s
with W ∈ 𝔅 on γ′[0, s]; W(0) ∈ 𝔅 by (d). 𝔅 is convex, so f(Y\_in + W) − f(Y\_in) = J\_sec W with J\_sec the mean of Df
on the segment: each entry is in the cells' enclosure, with no second-order term and no Cauchy disc. u\_j =
|W_j|/(εm_j) obeys u ≤ b + Lu, L ≥ 0 the quadrature sum (self row sums ≤ 0.027 < ½, so (I − C)⁻¹ ≥ 0), so u ≤ x, the
recursion's solution. If s\* is before the end, some u\_j = X there, against u\_j ≤ x\_j. **The inequality to check:
x\_j < X on every quadrature cell**, and the step must be strict: x solves its recursion with equality, so the ball 2x
gives it. `j1_h2_path_M3.py` checks neither (§5). `j1_close_M3.py peak` reruns its recursion with one line added, the
peak over the cells: peak = the value at the target at all 10 targets, 2·peak ≤ 5.6×10⁷; `peak --mutate=xball` (X =
10⁶) and `factor1` (ball x): exit 1. On a real stage need < pad, strictly (`close`).
**(b) Lemma Π** needs ‖E‖ ≤ Nε in the row-sum norm: **N = 3M + 4, 7 at M = 1, 13 at M = 3**. Planted (`pi`: Ā = 0, E =
εJ, ‖X − I‖ = e^{Nεσ} − 1): equal to 12 digits at N = 13 and 7; `pi --mutate=c7` at M = 3: exit 1. Only
`j1_labelflow_M3.py` uses Π (a copy with NY); the review's flow and the H2 code do not.
**(c) J1_lemma 3's label bound, NO × NO.** Lemma L's Groenwall for ã\_W = (V z^Λ)⁻¹e^{1/(2z)}W_Φ needs V, Λ of the NO
× NO generator 𝒢 = J_F(0) with simple eigenvalues (gap 7.39), δ = μ₊ − μ₋ < 1, μ₋ + 1 > 0. At M = 3: ‖V‖ = 1.3991,
‖V⁻¹‖ = 1.6602, κ\_V = 2.323 (M = 1: 1.84), δ = 0.01937. The ε-part terms count entries: ℓ_F, ℓ_P over NO, ℓ_C, ℓ_ϑ
over NE. `j1_h2_path_M3.bridge` writes 2 and 3, drops t₀^−δ, uses dz³ for (z³ − t₀³)/3; `bridge_M` corrects them and
**the chains are the same** (`h2` against `h2 --orig`), the terms being below 10⁻¹⁵ of the label.
**(d) B5(1)(3) on the ray, from the arc alone.** B8(3)'s arc mode gives Y⁺ analytic on |z| ≤ r_n = n^−0.4, 0 ≤ arg z ≤
α (ln n ≥ 15), continued past the arc by the ODE, and (H8)(ii) on the arc: certified δ = (P, Φ, C, ϑ) = (6×10⁻⁹,
198.8, 3.73, 7.46) at ln n = 66, 185.7 at 73, 181.4 at 100 against (1, 200, 10, 20) (`start --h8`, `b8m3_h8.py
--d0=2.43e7`; ln n = 65 fails with 202.7); A2 (the factor 10⁶ for η) and A4 (δ borrowed from M = 1) are B3_scope
15.4's. **Lemma C′ (B5(1)(3), the arc the only datum).** Define Y⁺ on 𝒲 by the flow along rays from the arc, H(r, θ) =
Y(re^{iθ}). It is holomorphic: D = ∂_θH − i z f(z, H) has ∂_r D = e^{iθ}f_Y D and D = 0 on the arc, so D ≡ 0 (no
monodromy). Let τ̂ be the sup of τ for which the flow exists on 𝒲_τ = {ℓ < τ} for every real p in the box with n|W_j|
≤ 2x_j m_j (𝒲_τ is closed under B5's backward moves, Lemma 4.4). On 𝒲_τ̂ the identities of B5 4 give n|W_j| ≤ (b_j +
(Lx)_j)m_j ≤ θx_j m_j, θ = 1 − 1.2×10⁻⁵ at Z₀ and 1 − 1.1×10⁻⁶ at the chains' anchor Z = 0.0027 (strict); the
flow then reaches ℓ = τ̂ and, by compactness and
continuity in (r, θ, p), a neighbourhood: τ̂ = max ℓ. This replaces B5's step "B is relatively open, since W is
continuous by (H8)(i)", its only use. `start` (Z = 0.0020935, 0.0020, 0.0024, 0.0026, 0.0027): θ < 1; 2x_max ≤ XBALL
(x_max ≤ 6.15×10⁵; fails from δ_Φ = 1.1×10¹³); on 757 cells the field is finite over the polydisc and |C − 1|₁ + radius
≤ 0.071 < ½; sector in D; `--mutate=delta` (δ_Φ = 10¹⁴), `xball` (10⁵): exit 1.
**(M) at M = 3, the other use of (H8)(i).** The chain bridges from t_i with Y⁺(t_i) read on γ′(t_i), so Y⁺ must be one
function on R_i = {s₀ ≤ |z| ≤ t_i e^{−c_iθ}, 0 ≤ arg z ≤ α}. At M = 1 B1_ustar_M proves it (H2 there is one bridge, no
targets); here stage i needs it for stage i − 1, so induct on i. Stage i, as B1_ustar_M 3: for n large the rays exist
((S1), qualitative, n-free G); Y⁺ is continuous in n ((N)); for good n each W_jμ/m_j is holomorphic on R_i, so the
maximum principle bounds it by its boundary values: the arc (B5), γ′(t_i) (Lemma C), the real bridge from Y⁺(t_{i−1})
(stage i − 1); they are below half the ball, so the set of good n is open and closed. `region`: every cell of R_i is
in D, the field is finite over the polydisc, |C − 1|₁ + radius ≤ 0.093; boundary/half ball ≤ e^−17.7 (real, pad 10⁻¹⁰,
ln n = 73; arc e^−54, γ′ e^−50); `--mutate=ball`: exit 1. The continuity in n is essential here: (S1)'s stiff term
alone asks for ln n ≥ 108 (at M = 1 the threshold already covered it). No route test exists at M = 3.
**(e) The products.** *Secant for derivative:* Schwarz on the polydisc r = 10⁻⁶ about Y\_in (the cells' widening):
‖J(Y\_in + W) − J(Y\_in)‖ ≤ 2M\_J(r)|W|/r, M\_J(r) a block's sup, |W| ≤ pad\_hat = max(pad, x̄τ): this gives G₅ =
2(pad\_hat/r)G\_L and the C row through Ξ. Below z = 2×10⁻⁵ the quotient blocks (J_F − 𝒢)/z and ∂F/∂C have a larger
sup on this polydisc than the stored one; the missing term is 2×10⁻⁹ at ln n = 82 and 2×10⁻⁷ at 73, against G₅ =
3×10⁻⁶ and 3×10⁻⁴ (review §3). *(Slow data) × (ε-parts):* d\_prod = κ\_V z₁^−δ/μ₊ (NO ℓ_P c_P + NE ℓ_C c_C
+ NE ℓ_ϑ c_ϑ) = 1.4×10⁻²⁸.
**(f) Lemma 2's limit at M = 3** (`b5_system.py --M=3`, exit 0): |f_ε − f₀||z|²/ε = 127.702 at ε = 10⁻³⁰ and 10⁻⁴⁰,
relative difference 4.5×10⁻²⁹ (an O(1) ϑ-part: 10¹⁰). `--mutate=t5`: 6.5×10²⁸; `cvt`: 10²⁷; "caught" (exit 0 there).
## 2. Part 2, H1 at M = 3
Enumerated counts (`counts`), M = 1 → 3: ℓ¹ against sup 2 → 4; even × odd 2 → 4; odd × odd 2 → 4; even × even 3 → 5;
even set 3 → 5 (`j1_flow_M3.py` took 2 for the first). `inputs` (real z ≤ ρ₁ = (1 + n^0.3)²/n): |C|, |C⁻¹|, ‖C‖₁ − 1 ≤
4.2×10⁻¹⁴ at 82, so 1.001 holds; |P|∞ = 2.7265 (M = 1: 2.5421). J-arc at ln n = 82 (`b8m3_lc.py lip 82 --box=uniq
--outer=arc`: θ_LC = 0.0476; `b8m3_lcj.py --outer=arc --L0=82`; under 2 min): θ = 0.01456, ‖Λ⁻¹‖ = 5.69×10⁻¹⁵ (L₀ =
20: 3.4×10⁻⁴, ∝ n^−0.4). d = d\_H1 + d\_start; d\_H1 = 1.8×10⁻¹³, d\_start = ‖w_P‖s_P + ‖Ξ‖s_C = 1.3×10⁻⁴ (ε_L =
0.1005, s_P = 3.8×10⁻¹¹, s_C = 4.5×10⁻¹⁷: lemma L on (0, z\_s]).
## 3. Part 3, H5's ε-parts on (0, u\*] in balls (`seg`, 2 s; cells widened by r = 10⁻⁶; tube × 5781)
| | g_F | g_P | g_C | κ_P | κ_C | G_max | vt_lip | ℓ_F | ℓ_P, ℓ_ϑ | ℓ_C |
|---|---|---|---|---|---|---|---|---|---|---|
| ball, u\* = 0.00855, ln n = 82 | 62.72 | 98.50 | 161.67 | 3.265 | 7.446 | 57.3 | 5011 | 4.9×10⁻¹⁸ | 4.9×10⁻¹⁷ | 9.8×10⁻¹⁶ |

J1_flow_M3's sampled g, κ agree within 7 % (58.6, 101.2, 161.0; its g_P is above the enclosed one), G_max
20.8 is 2.75 × smaller (M = 1: 5.77), vt_lip
10⁵ is assumed there. ℓ = 4Gτ₀/(rad τ₁) ∝ τ₀: ln n > 82 scales by e^−0.6(ln n − 82). Rates as J1_flow_M3 4.3 with the
counts: G₁ = κ\_V NO ℓ_F z₁^−1−δ/(1+δ), G₂ = NO κ\_V ℓ_P u^1−δ/(1−δ) + 2NE‖V⁻¹‖ℓ_C κ_P e^{κ_C u}u^3−δ/(3−δ), G₃, G₄
with NE, G₅ of (e), G₆ = G\_L/n. At 82, 0.00855: G₁ 1.5×10⁻², G₅ 3×10⁻⁶, G₂ to G₄ and G₆ below 10⁻¹⁷, G\_L = 1.54. W
enters as the chain's pad (need < pad on [s₀, u\*]; x̄ε/z ≤ 2.5×10⁻¹⁶ below B5's edge). pad 5×10⁻⁸ gives G₅ = 0.08 to
0.15: only u\* = 0.0045 closes.
## 4. Part 4, the closing (`close`; arb). ρ = ‖(I+R̃)⁻¹‖(Σd + (1+d)e^G I) (J1_flow_M3 1); flows from z\_s = 5.04×10⁻⁴ with ε_L, box ±10⁻⁹, tube × 5781
| u\* | ‖R̃‖ | ‖(I+R̃)⁻¹‖ | Σ | ρ at 82 | 89 | 100 | old r_tot at 82 | Groenwall |
|---|---|---|---|---|---|---|---|---|
| 0.0045 | 0.394 | 1.174 | 1.386 | 0.055 | 0.014 | 0.0019 | 0.440 | 1.31 |
| 0.0072 | 0.617 | 1.213 | 1.608 | 0.108 | 0.028 | 0.0036 | 0.705 | 2.73 |
| 0.00855 | 0.737 | 1.237 | 1.728 | 0.151 | 0.039 | 0.0050 | 0.859 | 3.74 |

**Smaller ln n** (`scanL0`, L₀ = ln n, the L₀ = 20 J-arc record unscaled, pad 10⁻¹² to 10⁻⁸, the 15 targets 0.0030 to
0.0062; `scan`): ρ at the pad that gives the least, and its H2 chain

| ln n | 78 | 76 | 74 | 73 | 72 | 70 |
|---|---|---|---|---|---|---|
| pad, targets | 10⁻¹², 5 | 10⁻¹⁰, 4 | 10⁻¹⁰, 5 | 10⁻¹⁰, 5 | 10⁻⁹, 4 | 10⁻⁸, 4 |
| ρ, u\* = 0.0045 | 0.129 | 0.189 | 0.278 | 0.340 | 0.424 | 0.718 |
| ρ, u\* = 0.0072 | 0.255 | 0.374 | 0.551 | 0.673 | 0.847 | 1.517 (H4 fails) |
| ρ, u\* = 0.00855 | 0.357 | 0.524 | 0.774 | 0.945 | 1.195 (H4 fails) | 2.198 |

With the certified J-arc record of ln n = 73 the 73 column is ρ = 0.330, 0.651, 0.915, and its slow data fall from 10⁻²
to 6×10⁻¹² (`jarc_to_j1.py`, [J_arc_review.md](J_arc_review.md) 5).

H2 fails below a pad (10⁻¹² from 76, 10⁻¹⁰ from 72, 10⁻⁹ from 70, all ≤ 10⁻⁸ at 68); a larger pad costs G₅ =
2(pad/r)G\_L. G₁: 0.084 at 73, 0.10 at 72.
**Lemma J1(3).** p real in x̂ ± 10⁻⁹ (Theorem A(3)'s zero), u\* one of 0.0045, 0.0072, 0.00855 (nothing is run
between them), n ≥ e^73: ψ_Φ(u\*) = 0 gives Ψ = Y⁺ −
Y⁻ ≡ 0 on (1, x\*]. *Certified* (computer-assisted), resting on: lemma S(3) (r_p = 0.110, contraction 0.9936) with its
tube over the box (J1_tube_box); B8(3)'s arc mode with LC(3)'s d₀ (§1 d: (H8)(i) on the sector is not used); the J-arc
record; Braaksma's theorem; §1 (a) to (d) and (M) by hand. H2 has a blind second implementation at
ln n = 82, 89, 100 ([J1_h2_M3_second.md](J1_h2_M3_second.md)), none at 73. **Controls** (exit 1 = caught; ln n = 82,
89, 100): `close --mutate=pad` (×10⁶) 1; `eps` (ℓ_F
×100) 1; `groen` 1; `slow6` 1; `slow` (×10³) **0**, 1 with the L₀ = 20 record (d = 1.1×10⁻²). **M = 1** (`control
--M=1`, `--mutate=eps`: 1): stored records give r_tot 0.0664 (stored 0.0663); the ball flow and real cells 0.0824.
## 5. Reported, not fixed; not done
- `j1_h2_path_M3.py`: counts 2, 3 and no t₀^−δ (§1c); its docstring claims a check of max x against XBALL that does
  not exist, and its x\_max is the value at the target (§1a). `j1_flow_M3.py`: G₁, G₂ with 2 for NO = 4, Nh = 2, L_J
  with 10 for NY; ×5.77 is no bound at M = 3. J1_h2_M3_cert 5 and J1_h2_M3_second 4 take (H8)(i) from B8: §1 (d).
- Not done: u\* or ln n between the rows, or ln n below 73; (S1)'s n₁ and (N) at M = 3 are by
  hand; complex p. The J-arc is a *certified* lemma of its own ([J_arc.md](J_arc.md), n ≥ e^73), with a second reader.
## 6. Reproduce (`solver/proof/`, records in the tree)
```
python3 j1_close_M3.py close --seg=j1_close_M3_seg_0.0045.json,j1_close_M3_seg_0.0072.json,j1_close_M3_seg_0.00855.json --flows=j1_close_M3_flow_0.0045.json,j1_close_M3_flow_0.0072.json,j1_close_M3_flow_0.00855.json --eps=j1_close_M3_eps.json --inputs=j1_close_M3_inputs.json --h2=j1_close_M3_h2.json --peak=j1_close_M3_peak.json --jarc=b8m3_lcj_arc_M3_L82.json
```
Exit 0; `--mutate=pad|eps|groen|slow6`: 1. Other commands: the docstring.
