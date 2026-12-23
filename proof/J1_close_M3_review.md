# Independent review of J1_close_M3 (Lemma J1 at three harmonics, #364)

Written by Claude (Anthropic, Sonnet 5.5) for t5, under Nathan Moinvaziri's direction; not by the author of
[J1_close_M3.md](J1_close_M3.md). Code `solver/proof/j1_close_M3_rev.py` (imports nothing from `j1_close_M3.py`; sibling
scripts only as libraries). Raw `I364-j1close3-rev-sprite/`. Status words as in AGENTS.md.
## Verdict
- **Holds with corrections.** No gap in Lemma C′, in the stage induction for (M) or in the Schwarz step as arguments.
  My own closing reproduces all 9 rows and the ln n = 73 row to 4×10⁻¹⁴ (ρ = 0.945485 at u\* = 0.00855), with my own
  counts (NO = 4, NE = 5, NY = 13). **E1:** the lemma is stated for all 0 < u\* ≤ 0.00855, the closing is run at
  u\* = 0.0045, 0.0072, 0.00855 only. Findings: 1 error of statement, 3 should-fix, 6 notes (§7).
- **ln n = 73 has 5 % slack.** Every dominant input (ℓ_F, g_F, g_P, κ_V, ‖(I+R̃)⁻¹‖) may grow by 1.05 to 1.10 before ρ =
  1 (at 82: 3 to 7). My enclosures of G_max on the ten worst cells are 57.5 to 58.2 (§4): ρ(73) = 0.962 with them; above
  60.1 it fails.
## 1. Lemma C′, line by line
- **The identity.** D := ∂_θH − i z f(z, H), H_r = e^{iθ}f: D_r = e^{iθ}f_Y D for every smooth f (sympy, `holo`;
  `--mutate=noi` drops the i: exit 1). D = 0 on the arc needs Y⁺ analytic up to the arc: B8(3)'s arc mode.
- **Closure.** ℓ falls strictly along U ↦ U + s d (cos(3π/4 − κ/2) < 0) and U ↦ λU (|U| cos(β + arg U) < 0). So {ℓ < τ}
  holds every point B5's identities use from U: γ_Φ, γ_r, e_Φ, e_r. The rays that define Y⁺ are γ_r.
- **Finiteness, no circle.** τ̂ is the sup of a set that is non-empty (arc data δ < x < 2x) and bounded by max ℓ on the
  compact 𝒲. B5's minimum-point argument runs inside {ℓ < τ̂}, where W is continuous. The improvement is used once, to
  put the bound at ℓ = τ̂ at θx < 2x and continue the flow. Only a priori bounds are assumed.
- **Strictness.** Decided by the ball comparison b + Lx < x (`b5_superdata`), not by the printed θ. 1 − 1.2×10⁻⁵ is
  Z₀'s; the anchor the chains use, Z = 0.0027, has 1 − 1.1×10⁻⁶ (x_max 6.14×10⁵: "6.1×10⁵" is a typo). The continuation
  needs θx against the a priori 2x: a factor 2. `wpad` reproduces both (1.209×10⁻⁵, 1.132×10⁻⁶).
- **Domain.** Cells are balls in z, not centers. (i) The anchors' state pad is XBALL ε₀/z₀ = 1.2×10⁻¹⁹ though (C − 1)/z
  of W reaches 2xτ₀ below z₀; at XBALL τ₀ = 9.5×10⁻⁶ (ln n = 73) θ moves by 2×10⁻⁹. (ii) `region`'s cells on a θ-slice
  stop at g(t₂), R_i reaches g(t₁); with the sliver the D ratio is 0.9508 < 1. My scan of U₀ρ/(cos θ + sin θ) gives the
  stored ratios to 4 digits (`domain`; r_p = 0.105: exit 1). The model on a ball backend is finite on 7 complex cells of
  R_5 (`Gz`).
## 2. (M) by stages
```
 A = B5 arc by C′ (all n); Fp_i = F″ on γ′(t_i), start Y⁺(z₀e^{iα}) by C′; Re_1 = [s₀, t₁] from the arc at s₀
 S_i needs A, Fp_i, Re_1..Re_i; Re_i (i ≥ 2) starts from Y⁺(t_{i-1}) read on γ′(t_{i-1}) = S_{i-1}'s result
 order (ln n = 82): A < Fp_1..Fp_4 < Re_1 < S_1 < Re_2 < S_2 < Re_3 < S_3 < Re_4 < S_4 < Re_5 < Final   (`chain`, exit 0)
```
- **No circle.** Stage i uses stage i − 1 only through the value at t_{i-1}, for the same n. `chain --mutate=self` (Re_i
  starts from S_i): circle, exit 1. At 73: 5 stages, same order. Bridges' need/pad ≤ 0.162 (82), ≤ 0.871 (73).
- **Same as M = 1.** Max principle on each of the 18 scalars W_jμ/m_j (no norms); half ball by component; D by cells.
  Boundary/half ball: arc e^{−63.4}, γ′ e^{−59.6}, real e^{−22.3} (82); e^{−54.4}, e^{−50.2}, e^{−17.7} (73).
- **Not the same.** (a) At M = 1 the weighted G of (S1) was 15 to 28 against ln n₀ ≥ 65, so (S1) alone closed. Here the
  stiff term alone, (1/s₀ − 1/ρ)/2 with s₀ = 0.00258, is 83 on stage 3 and 108 on the last, above 73, and G ≥ it. So n₁
  ≥ e^{108} and steps 2 to 4 of B1_ustar_M §3 (continuity in n) carry [e^{73}, n₁]; at M = 1 they were an idea. (b)
  Several stages and bridges. (c) Counts: only |C − 1|₁ + 5 × 0.01 = 0.093 < ½ (5 = |ℰ|); non-diagonal blocks enter F″'s
  L (H2), not (M). (d) No route test at M = 3 (B1_ustar_M §6 is M = 1). (e) (N) at M = 3, continuity of d in n through
  the gauge c(1) = 1, is by hand.
## 3. The Schwarz estimate for the secant
Let r = r_c = 10⁻⁶ and ω = max(|W_P|, |W_Φ|/|z|, |W_C|, |W_C|/|z|) ≤ pad_hat < r (the pad condition x_jε/z ≤ pad covers
all four). Disc: ζ ↦ (P, Φ/z, C, Ct) + ζW, |ζ| ≤ r/ω, in the complex polydisc of radius r about the cell's enclosure of
Y_in(z) (tube included); four independent coordinates, Ct = (C − 1)/z, as `cell_inner` pads them. On it each block entry
h is analytic with |h| ≤ M_J(r), the cell sup. (h − h(0))/(2M_J) maps the disc into the unit disc and vanishes at 0, so
|h(1) − h(0)| ≤ 2M_Jω/r (matrices: apply to w\*Jv). The mean over the segment is ≤ M_Jω/r. G₅ = 2(pad_hat/r)G_L follows.
`schwarz`: Möbius maps at ω/r = 0.9 reach 0.696 of the bound; without the 2, 1.39 (exit 1).
- **S1.** For the quotient blocks (J_F − 𝒢)/z and ∂F/∂C, M_J(r) on this polydisc exceeds the stored sup below z = 2×10⁻⁵
  (cell [0, 2×10⁻⁵] has no Ct-widening/z): my points g_F 63.6 (z = 10⁻⁵), 80.6 (10⁻⁶), 2.1×10³ (10⁻⁸) against 62.72. The
  missing term 2cω z₁^{−δ}/δ, c ≈ 11, is 2×10⁻⁹ at 82, 2×10⁻⁷ at 73, against G₅ = 3×10⁻⁶, 3×10⁻⁴.
## 4. Second implementation of the closing (`close`, exit 0)
Mine: G_L, G₁, G₂ (kernels ∫e^{−(1/s−1/t)/2}ds/(2s) ≤ t, ∫s^a e^{−1/2s}ds ≤ 2t^{a+2}e^{−1/2t}), G₅, d_start, ε_L's
effect on ‖R̃‖, ‖(I+R̃)⁻¹‖, Σ; G₃, G₄, G₆, I_C, d_H1 as the program writes them (each ≤ 10⁻¹⁷ at 82). Records shared.

| row | ρ mine | ρ program | rel. diff | G_L | G₁ | G₅ | d |
|---|---|---|---|---|---|---|---|
| 0.00855, 82 (pad 10⁻¹²) | 0.150958 | 0.150958 | 3.5×10⁻¹⁴ | 1.5418 | 1.49×10⁻² | 3.1×10⁻⁶ | 1.3×10⁻⁴ |
| 0.00855, 73 (pad 10⁻¹⁰, L₀ = 20 J-arc) | 0.945485 | 0.945485 | 2.7×10⁻¹⁴ | 1.5418 | 8.4×10⁻² | 3.1×10⁻⁴ | 1.0×10⁻² |

At ln n = 89, 100: 0.039107, 0.004982; the other rows agree to 4×10⁻¹⁴. Controls (exit 1):
the counts of M = 1 (ρ off by 50 %), `slow` and `slow6` (my check compares with the program's ρ; ρ stays < 1 at `slow`,
as the note says). **Real segment** (rev's vector field and forward Jacobian, tube × 5781, r_c = 10⁻⁶; not
`jac_blocks`):

| | stored | mine | what mine is |
|---|---|---|---|
| κ_P, κ_C | 3.2648, 7.4459 | 3.2648, 7.4459 | enclosure, all cells |
| g_P | 98.5044 | 98.5032 | enclosure at ratio 1.0003; the 10 worst cells 0.9999 to 1.0000 |
| g_F | 62.7243 | 62.8045 | enclosure; linear in ratio − 1 (slope 278), limit 62.7210 |
| g_C | 161.674 (cell 0) | 161.695 | slope 880, limit 161.431; stored cells 1 to 9: 161.45 |
| G_max | 57.277 | 19.9 to 20.25 | **lower** bound: random phases and ascent on the torus, `b5_system`, 5 z (`G`) |
| G_max | 55.6 to 57.28 | 57.47 to 58.22 | enclosure of the model on a ball backend, 10 worst cells, K = 96, P split 2 × 2 (`Gball`); naive: 96.8 |

On the 10 worst cells g_F (cells 1 to 10) and g_C read 1.001 to 1.0015 of the stored: the division by the ball z; the
limits agree to 5×10⁻⁵ and 1.3×10⁻⁴. G_max: mine 0.4 to 1.6 % above the stored on the ten worst cells, so the sampled
20.25 and the stored 57.3 are inside; ρ(73) = 0.962 with 58.22.
## 5. The hypotheses list
- Complete for what the closing reads, plus: (i) u\* (E1). (ii) **Real p only.** C′, the closing and `peak` are for real
  p in x̂ ± 10⁻⁹; B8(3)'s `uniq` box is complex, so C′ extends (D ≡ 0 is pointwise in p), but B7's p-derivative of Y⁺ at
  M = 3, if used, is not written. (iii) **Third use of (H8)(i): none.** B5's openness and (M)'s analyticity are the two;
  F″'s start value is C′'s. (iv) **J-arc: data, not proof.** Γ, ‖Λ⁻¹‖ are floats of a record labeled *numerical
  evidence*; the arb check is Γw ≤ θ_w w only. At 82 d_H1 = 1.8×10⁻¹³ against ≈ 0.4 allowed (2×10¹²). At 73 the L₀ = 20
  record gives 1.0×10⁻², 3 % of ρ (ρ = 0.915 without it; Linv may grow 2.76).
## 6. Breaking it
Table: `margins`, the factor on one input at which ρ reaches 1 (u\* = 0.00855).

| input | ℓ_F, κ_V | g_F, g_P | Σ, ‖(I+R̃)⁻¹‖ | ε_L | pad | Linv | ℓ_P, ℓ_C, ℓ_ϑ | v_t,lip | ‖Ξ‖ | P_sup |
|---|---|---|---|---|---|---|---|---|---|---|
| ln n = 82 | 6.15 | 4.2, 3.0 | 7.3, 6.6 | 7.8 | 2.5×10⁴ | 2×10¹² | ≥ 1.7×10¹⁶ | 2×10²⁹ | 7×10⁶ | 2×10²⁰ |
| ln n = 73 | 1.05 | 1.10, 1.06 | 1.16, 1.06 | 1.28 | 15.7 | 2.76 | ≥ 4.6×10¹² | 1.6×10²⁴ | 4×10³ | 3×10¹¹ |

Through the program (`break`, exit 0 each): ℓ_P, ℓ_C, ℓ_ϑ × 10⁹; v_t,lip × 10⁹; Linv × 10⁹; ‖Ξ‖ × 10³; P_sup × 10⁹; K_P
× 30; g_C × 30. No control touches these (as `slow` × 10³). Controls of mine that exit 1: counts of M = 1; improvement
factor 1 (`chain --mutate=improve1`); a stage's boundary from the same stage (`self`).
## 7. Findings, ranked
- **E1 (error, statement).** §4 of the note: "0 < u\* ≤ 0.00855". Three u\* are run (ρ 0.055, 0.108, 0.151); no monotone
  or grid argument exists, and below z_s = 5×10⁻⁴ the flow has another shape. State u\* ∈ {0.0045, 0.0072, 0.00855}.
- **S1 (should fix).** §3: quotient blocks' M_J(r) below 2×10⁻⁵; add the c r/z term. No number moves.
- **S2 (should fix).** Say that ln n = 73 has 5 % slack on an L₀ = 20 J-arc record (3 % of ρ); quote 82 as the headline.
- **S3 (should fix).** (M): n₁ ≥ e^{108} by (S1)'s stiff term, so steps 2 to 4 are essential; a route test (B1_ustar_M
  §6) can compare spirals only, the real route amplifies the fast mode by e^{108}.
- **N1** `region` slivers, **N2** anchors' pad (§1). **N3** "x_max ≤ 6.1×10⁵" is 6.14×10⁵. **N4** J1_flow_M3 §2's
  sampled g_P = 101.2 exceeds the enclosed 98.50 (mine 98.50; J1_close_M3 §3 says "within 7 %"). **N5** The Verdict says
  *certified*; H2 has one implementation. **N6** G_max: two codes agree to 1.6 %.
- **Not done:** route test at M = 3; a second implementation of H2 and of B5(1)(3)'s sups; (N), (S1) by hand.
