# Independent check of the label flow at M = 3, J1_flow_M3.md section 6 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_labelflow_M3_rev.py`
(python-flint 0.9.0, FLINT 3.6.0, arb at 192 bits), raw `I364-labrev-sprite/` (commands, and my derivation written
before I read the script, in its README). Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

- **Section 6's enclosures hold; I found no wrong number.** From z₁ = 5.043×10⁻⁴ my balls and the author's overlap in
  every entry of V(I + R̃)V⁻¹ at u\* = 0.0045, 0.0072, 0.00855, and ‖(I + R̃)⁻¹‖ agrees (1.056034, 1.091286, 1.112179).
  My radius of I + R̃ is ≤ 1.3×10⁻¹⁵ (theirs up to 2×10⁻¹¹; the bar was 10⁻³). *Certified* at the point, given lemma S.
- **Σ ≤ 1.575 is true, but their own enclosure gives 1.5754.** The sup is ‖Θ(z₁)‖ = ‖H₁‖ = 1.5697 (the stored double
  kernels fall monotonically from there). On pieces of 0.25 in U theirs is 1.575443 and mine 1.5765; on pieces of 0.01
  for U > 1000 I enclose 1.570148.
- **Box (Part 3): reproduced and tighter, but the tube over the box is an unstated convention.** The box runs read lemma
  S's tube at the centre (ρ = 339). Lemma S over ±b proves ρ = 2.2×10²⁸ b; at points of the box ρ ≈ 1.5×10¹⁵ b. With the
  centre's tube × 17 times the largest sampled point value I get ‖(I + R̃)⁻¹‖ ≤ 1.112180 (±10⁻⁹) and 1.112328 (±10⁻⁷)
  against their 1.1128 and 1.18.
- **Part 4: the step on (0, z₁] is proved** (section 4), up to a slow-start term of 1.3×10⁻⁴ that `close` leaves out.
  ε_L(5.04×10⁻⁴) = 0.1005 (theirs 0.1002), ε_L(10⁻⁴) = 0.0197. The flow from 10⁻⁴ changes the label by 0.0251, the
  Groenwall bound is 0.0824.

## 1. Derivation, then comparison

Mine (P, Φ on μ = ±1, ±3, C on 0, ±2, ±4, 13 × 13): P′ = Φ/(2z); Φ′ = Φ/(2z²) + zG⁰/z with zG⁰ = ½[Ct (𝒞 + I)Φ] + ½𝒞(ℬ₀P
− D₂Q₀) + z[C₀′Q₀] − ½DΦ, Q₀ = 𝒞⁻¹(Φ + DP), ℬ₀ = [[CÊ₀]·], Ê₀ = [PP]/2; C′ = ½[CÊ₀] (B5_inner 1.3, Lemma 2). The secant
matrix is the Jacobian over Y_N ± tube (Y⁺, Y⁻ = σY⁺ and the segment between lie in it). u = e^{1/(2z)}ψ removes
ψ_Φ/(2z²) and leaves −u/(2z²) on the P and C rows. 𝒢 = [Ct(0)·] − 3/2 − s = VΛV⁻¹, N = (Vz^Λ)⁻¹, ã = N u_Φ, I + R̃ =
N(u\*)(T_ΦΦ + z₁T_ΦP)Vz₁^Λ. `check` (exit 0): my zG⁰ equals the (P, V, C) system of A_certify 4.4, the one lemma S
solves, to 3×10⁻⁴⁰ at random complex states; its Jacobian equals central differences to 4×10⁻²⁵; `--mutate=model` exits
1. **Differences from the script; none changes a number.** (1) Their Jacobian blocks are hand-derived (`jac_blocks`),
mine forward-mode over series. (2) Their state is (P, Pt = Φ_N/z, C, Ct), mine (P, Φ = V + z[Ct Q], Ct): the same
polynomial. (3) Tube: they add a polydisc estimate (r = 0.03) with crude bounds on Pt (5.8×10⁻¹⁷ at 0.00855); I put the
tube into the state and use a Cauchy bound (r = 0.05) at the real points (8×10⁻¹⁹). (4) Panels of 6 with lemma Π (needs
‖X̄⁻¹‖) against panels of ≤ 1 (10 far out) with Duhamel, ‖X − X̄‖ ≤ e^{mσ}(e^{εσ} − 1), no inverse. (5) They multiply 13
× 13 balls in the frame diag(I, N, I) with V and Λ as balls; I carry the 4 × 13 label rows in the frame of the midpoints
of V, Λ and convert at the two ends. (6) ε_L: 60 cells against one Taylor model at z = 0 (sups within 2 %).

## 2. I + R̃ at the point (z₁ = 5.043×10⁻⁴; `flow`, exit 0 each, `--compare` the author's json)

| u\* | ‖R̃‖ | ‖(I+R̃)⁻¹‖ mine, theirs | Σ theirs, mine on 0.25, mine on 0.01 | radius of I+R̃ mine, theirs | ‖H₁‖ |
|---|---|---|---|---|---|
| 0.0045 | 0.266165 | 1.056034, 1.056034 | 1.263975, 1.264607, 1.259989 | 1.8×10⁻¹⁹, 2.9×10⁻¹⁵ | 1.259658 |
| 0.0072 | 0.468916 | 1.091286, 1.091286 | 1.465973, 1.466906, 1.461224 | 1.0×10⁻¹⁶, 1.7×10⁻¹² | 1.460826 |
| 0.00855 | 0.577931 | 1.112179, 1.112179 | 1.575443, 1.576529, 1.570148 | 1.3×10⁻¹⁵, 1.9×10⁻¹¹ | 1.569706 |

Raw matrices overlap in every entry. Their sup‖Ξ‖, ‖w_P‖ are 36 to 38 % above mine (9.1×10⁶ against 6.6×10⁶ at 0.00855).
The pieces matter only for Σ: 0.25-wide ones lift my Θ by up to 0.013, 0.01-wide ones by 4×10⁻⁴.

## 3. The box at u\* = 0.00855 (±10⁻⁹ with tube × 10⁵, ±10⁻⁷ with × 10⁷)

| box (tube ×) | ‖(I+R̃)⁻¹‖ mine, theirs | Σ mine on 0.25, theirs | radius of I+R̃ mine, theirs |
|---|---|---|---|
| ±10⁻⁹ (10⁵) | 1.112180, 1.112752 | 1.576530, 1.575964 | 7.9×10⁻⁷, 2.5×10⁻⁴ |
| ±10⁻⁷ (10⁷) | 1.112328, 1.181840 | 1.576645, 1.629489 | 7.9×10⁻⁵, 2.5×10⁻² |

My radius is 300 times smaller: I form the product in the frame of the midpoints of V, Λ; they multiply the balls of V
and Λ into every panel. **Soundness** (`sens`, exit 0): the raw matrices of 16 point runs at x ± 10⁻⁹e_k and ± 10⁻⁷e_k
on the short path (u\* = 0.0072, z₁ = 4.52×10⁻³) lie inside my box balls and move by 1.9×10⁻⁹ at most for 10⁻⁹; on the
long path four points at x + 10⁻⁷e_k lie inside the 10⁻⁷ balls and move by 1.7×10⁻⁷ at most. So the true dependence on x
is about 2 per unit; my radius is 10³ times it, theirs 4×10⁵ times: "6.7×10⁵ to 9×10⁵ × box" and the widest box ±9×10⁻⁷
are wrap. **The tube.** `rho --M=3`: lemma S over ±b gives ρ = 2.24×10²⁸ b (2.2×10¹⁹ at 10⁻⁹) against 339 at the centre;
at random points x + b(±1, …) it gives 1.4 to 2.0×10¹⁵ b (5.8×10³ × 339 at 10⁻⁹, 5.8×10⁵ × at 10⁻⁷). At the centre the
dominant amplitude vanishes to that accuracy, so its ρ is small; the centre itself is 3.7×10⁻¹⁰ from Theorem A(3)'s
certified zero, which the ±10⁻⁹ box holds ([J1_tube_box.md](J1_tube_box.md) 1). With the proved tube over the box (10⁻⁷
at 10⁻⁹) every panel's perturbation is 10⁻⁴ and the flow is refused (short path, exit 1): "enclosed in ball arithmetic
over the box" holds for Y_N and its series, not for the tube. The tube is 10⁻¹⁷ at most in the flow. The proof that ρ(p)
≤ 5.8×10⁵ × 339 on the ±10⁻⁷ box, missing here, is in [J1_tube_box.md](J1_tube_box.md).

## 4. What the certificate rests on

**The start.** *Lemma.* Let 0 < s < z₁ and u a solution on [s, z₁] with u_P(s) = u_C(s) = 0, ã = N u_Φ. Then
|ã(z) − ã(s)| ≤ (e^{∫_s^z g} − 1)|ã(s)| ≤ ε_L(z)|ã(s)|, |u_P| ≤ ‖V‖z^{μ₋+1}A, |u_C| ≤ 2e^{κ_C z}κ_P z^{μ₋+3}A, A = e^{∫g}|ã(s)|.
*Proof* (by hand): B_chain 2.3 part 1 with ψ_P(z) = V∫_s^z e^{−1/(2t)}t^Λ ã dt/(2t) and ψ_C = ∫_s^z U_C K_P ψ_P, which
is what zero slow data give. Both estimates have ∫_s^z ≤ ∫_0^z, so |ã′| ≤ g(t)A(t) with A(t) = sup_{[s,t]}|ã|, and
Gronwall gives the rest. It needs no fast-type solution and no limit at 0. ∎ This is `close`'s bound for Σ below z₁, (1
+ ε_L)‖H₁‖ + ‖H₂s‖ = 1.727; the flow from 10⁻⁴ has sup‖Θ‖ = 1.6079 on [10⁻⁴, u\*]. **Missing:** (a) `close` bounds ‖(I +
R̃)⁻¹‖ by inv/(1 − ε_L) and omits the slow data at z₁ after the zero start: ‖w_P‖s_P + ‖Ξ‖s_C = 1.3×10⁻⁴ moves it by ≤
1.7×10⁻⁴, against ρ = 0.039 needing < 1; (b) the start u_P = z₁u_Φ differs from the zero start by ≤ 1.2×10⁻⁴ at
5.04×10⁻⁴ (∝ z₁ at n^{−0.4}). The change between the starts 10⁻⁴ and 5.04×10⁻⁴ is 0.0251 against 0.0824 (`p4` exit 0;
`--mutate=epsL` exit 1). **Also rests on:** lemma S at r_p = 0.110 (contraction 0.9936; u\* at 0.9993 of the real edge
0.008556); x̂ to 9 to 12 digits; ρ(p) over the box (since proved, J1_tube_box); G × 5.77, vt_lip, x ≤ 10¹⁰, the pad, the
J-arc record (J1_flow_M3 section 5).

## 5. Controls, shared, not done

M = 1, u\* = 0.00919681 (`--control`, exit 0): my raw label ball and H₁ ball overlap the record's (radius 4.6×10⁻³); ‖H₁
− I‖ = 0.058965, their centre value. Short path u\* = 0.0072 against `tube_x1.json`: unmutated exit 0; `dropP`, `stiff`,
`gen` exit 1. **Shared:** lemma S's solution and tube, FLINT/arb, `acb_mat.eig`, la's exp and log, the definitions of I
+ R̃, Θ, Ξ, the start convention, the Cauchy idea for the tube. **Independent:** vector field and Jacobian, panels,
remainder bounds, product, ε_L. **Not done:** lemma S itself, B5_inner Lemma 2's ε → 0 limit (my check covers the
truncated system), the inputs of `close`, H2 at M = 3, the zero at M = 3, a proof over the box.
