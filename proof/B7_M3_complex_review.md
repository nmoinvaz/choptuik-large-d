# B7(3) over complex p, second reader (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/b7_M3_complex_check.py`, raw
`I364-b7m3-cr-sprite/`. python-flint 0.9.0, FLINT 3.6.0, scipy 1.18.1. Status words as in [AGENTS.md](../AGENTS.md).
§§1 and 2 were committed before `b7_M3_complex.py` and B7_M3_complex.md were opened.

## Verdict
(pending: §§3 and 4)

## 1. By hand, written blind: what in the chain from lemma S's tube to `close` uses that p is real

x = p̂ + T ξ, ξ ∈ B = Π[−w_j, w_j], w = (10⁻¹⁰, 10⁻¹⁰, 4×10⁻¹⁶, 4×10⁻¹⁶), T = [[I, 0], [C, I]] with C the 2 × 2 tilt of A(3)'s
box record (|C| = 0.142, 0.245; 0.0045, 0.0206). F = J_D + Q on B. Krawczyk needs F′(B) ⊂ 𝒥 + DQ. The Cauchy estimate at a
real point ξ in direction j reads Q on the disc ξ + ζe_j, |ζ| = r_j: a **plus-shaped set** Σ_j (B + D_j), not a polydisc.

**The radius.** In p the set has Re δp_i ≤ Σ_k|T_ik|w_k + |T_ij|r_j and Im δp_i ≤ |T_ij|r_j. The record's polydisc is about the
lemma S centre x̂, not p̂ (|x̂ − p̂| = 3.7×10⁻¹⁰, 1.4×10⁻¹⁰, 1.8×10⁻¹¹, 1.1×10⁻¹² in A, ω/ω_∞, B₃, C₃). So

```math
b \ge \max_{i,j}\Big[\sum_k |T_{ik}| w_k + |T_{ij}| r_j\Big] + |\hat x_i - \hat p_i|, \qquad \text{row } A:\ w_0 + r_0 + 3.69\times10^{-10}.
```

With r_j = 9 w_j (X_ℂ = 10 × X(3), B7_M3 4) this is **1.369×10⁻⁹ for squares** |Re|, |Im| ≤ b and for discs |δ| ≤ b alike
(T is real, so a disc in ξ gives a disc in p and a square gives a square). If X_ℂ is the whole product of squares of
half-width R_j and the label side is a disc, the corner has modulus √2 R_j: **1.783×10⁻⁹**. Both lie inside 2×10⁻⁹ (factors
1.46 and 1.12). The Cauchy sum Σ_j w_j/r_j = 4/9 sets κ's weight in §4; a smaller r_j shrinks b and raises that sum.

| # | what uses p real | what replaces it at Im p ≠ 0 | size at b = 2×10⁻⁹ |
|---|---|---|---|
| 1 | tube over the box: Taylor model, "F is convex in δ, so a corner" (real sign vectors) | the modulus sup is \|c₀\| + bΣ\|∂ᵢc\| (disc) or √2 times that (square): `--corners=0`, 2.727×10⁶ against 1.960×10⁶ at 10⁻⁹ | ρ_box ≈ 339 + 2.726×10¹⁵ b√2 + 9.3×10¹⁶ (b√2)² = 7.7×10⁶, tubefac 2.3×10⁴ against 5781; the flow's tube share is ≲ 6×10⁻¹⁷ per unit: 1.4×10⁻¹² |
| 2 | P₋μ = conj P_μ, C₋ν = conj C_ν; G's eigenvalues in pairs λ, λ̄ with equal real parts; `sym=True` weights | P₋μ(p) = conj P_μ(conj p). The pairs split: Re λ_j(p) = Re λ_j(x̂) + Re(∂λ_j·δ). V, Λ, μ_lo, μ_hi taken over the polydisc, no pairing; Perron weights from the entrywise max of L_{a,b} and L_{−a,−b} | shift of Re λ ≲ Σ_j\|∂_jλ\| \|δ_j\| (§2: 8×10⁻⁹) |
| 3 | \|z^{iνω}\| = 1 on real z (in z^Λ, in D_m = 1 + imω, in the label weights) | \|z^{iνω}\| = z^{−ν Im ω}, Im ω = 3.88 Im(ω/ω_∞) ≤ 1.1×10⁻⁸: factor 1 ± 3 Im ω ln(1/z) ≤ 2.5×10⁻⁷ on [z₁, u\*]. On (0, z_s] it is unbounded as z → 0 (z^{−3 Im ω}), harmless only while δ = μ₊ − μ₋ = 0.0194 ≫ 3 Im ω: the tail's integral ∝ 1/(δ − ε) moves by ε/δ ≲ 1.5×10⁻⁶ relative | ε_L moves ≲ 1.5×10⁻⁷; at 5×10⁻⁷: 4×10⁻⁵ |
| 4 | Y⁻ = conj Y⁺; A1 (k₋ν = −conj k_ν), A2; Re, Im J_ν | Y⁻(z; p) := conj Y⁺(conj z; conj p) (Schwarz reflection; holomorphic). F extends as F_ν^ℂ = ((J_ν − J_{−ν})/2, (J_ν + J_{−ν})/2i) + the same of Q: **rows −ν of ℓ̃ and Ẽ are needed** (N_ℓ lists ν = 1, 3). Equal to rows ν at conj p: no growth when the polydisc is closed under conjugation | none, if the box is centred on a real point and closed under conj |
| 5 | real box ±10⁻⁹ in lemma C′ ("every real p"), (M), `seg`, `region`, `peak`, H2's path and bridge cells | each argument is pointwise in p. The cells must be balls over the complex box (acb with Im radius), the compactness step over the polydisc, (S1)'s n₁ uniform in p (by hand, not run) | wrap radius ∝ b: 7.9×10⁻⁷ at ±10⁻⁹ real; ≈ 1.6×10⁻⁶ to 2.3×10⁻⁶ here |
| 6 | corner of A(3)'s Krawczyk and of the degree step; A1/A2 | untouched: real p, real B. Uniqueness uses neither the degree step nor A1/A2 except through F^ℂ (row 4) | 0 |
| 7 | monotone bounds in b (R1 b + R2 b² + …, x_F's sums) | the same with b = the hull radius above; bounds only grow with b | b/1e-9 = 2 against 1.369 needed |
| 8 | J-arc record, B8(3)'s arc mode, LC(3) at real p | not run over complex p by anything I read before step 3; d_H1 = 1.8×10⁻¹³ and d_start = 1.3×10⁻⁴ move by ≲ 10⁻⁸ relative | status stays *numerical evidence* |

Uniqueness needs: lemma S's tube, the label flow with its tail, ℓ̃ (rows ±ν), and Ẽ's bound C_E/n (H2's chain, x_F(u\*)) over
the polydisc of radius b ≥ 1.369×10⁻⁹ about x̂, as holomorphic functions of p with the bounds; and lemma 6a for the
equivalence of F = 0 and the outer condition (a real-p hypothesis). Existence by Krawczyk needs the same: K(B) ⊂ int B
gives one zero in B. **The degree step is then not needed at ln n where Krawczyk holds** (§4).

## 2. My numbers: point values at complex p (`b7_M3_complex_check.py run`, `analyze`; before the author's record was opened)

**What is shared**: python-flint, `fixed_point_M.setup_M` (the series Y_N at any acb x), `j1_labelflow_M3_rev.vector_field` and
`assemble_Z` (the model of the (P, Φ, C) system), the stored real record `j1_close_M3_flow_0.00855.json`. **Not shared**: panels,
balls, tube, Cauchy estimates, the author's complex code. The flow is integrated by DOP853 (rtol 10⁻¹²) from acb values of Z(U) =
z²A at 128 bits, in the label frame (V of unit columns, a phase fixed by the centre's frame), z₁ = 5.0429×10⁻⁴, u\* = 0.00855,
no tail. Values are point values, not enclosures. **Reproduces the real record** at the centre: V(I+R̃)V⁻¹ within 1.3×10⁻¹³ of
`raw_mid` (largest entry 1.59); ‖R̃‖ 0.5779308 (record's bound over ±10⁻⁹: 0.5779321), ‖(I+R̃)⁻¹‖ 1.1121790 (1.1121805), Σ
1.5697063 (1.5765301, enclosing the box); 51 s a point.

| set | points | largest rise of ‖R̃‖ | of ‖(I+R̃)⁻¹‖ | of Σ | of μ_hi |
|---|---|---|---|---|---|
| \|δ_j\| = 2×10⁻⁹, 4 phases (0, 90, 180, 270; 45, ..; 10, 200, ..; 170, 20, ..) | 4 | +2.9×10⁻⁹ | +1.3×10⁻⁹ | +3.1×10⁻⁹ | +2.9×10⁻⁸ |
| corners of \|Re\|, \|Im\| ≤ 2×10⁻⁹ (modulus 2.83×10⁻⁹) | 2 | +1.6×10⁻⁹ | +1.3×10⁻⁹ | +3.1×10⁻⁹ | +2.9×10⁻⁸ |
| phases that maximize the first-order rise (square corners) | 2 | +3.3×10⁻⁹ | +2.3×10⁻⁹ | +3.6×10⁻⁹ | |
| \|δ_j\| = 5×10⁻⁷ (4 phases + 2 corners) | 6 | +7.3×10⁻⁷ | +3.3×10⁻⁷ | +7.8×10⁻⁷ | +7.2×10⁻⁶ |
| \|δ_j\| = 2×10⁻⁶, 1000 × larger (same phases) | 6 | +2.9×10⁻⁶ | +1.3×10⁻⁶ | +3.1×10⁻⁶ | +2.9×10⁻⁵ |
| worst-phase corners at 5×10⁻⁷ and 2×10⁻⁶ | 4 | +8.3×10⁻⁷, +3.3×10⁻⁶ | +5.8×10⁻⁷, +2.3×10⁻⁶ | +9×10⁻⁷, +3.6×10⁻⁶ | |

Σ is read at s = z₁ (Θ(z₁) = H1, as in the record). μ_lo, μ_hi are the least and the largest Re λ of G (2.2176421, 2.2370086 at
the centre): the pairs λ, λ̄ split by ≲ 3×10⁻⁸ at 2×10⁻⁹. **Derivatives** (forward difference, step 10⁻⁶ in one real parameter, per
unit of the parameter; the complex points are not used):

| p_j | ‖∂(I+R̃)‖ | ∂‖R̃‖ | ∂‖(I+R̃)⁻¹‖ | ∂Σ | ∂μ_hi |
|---|---|---|---|---|---|
| A | 0.25 | −0.093 | +0.142 | −0.095 | +2.75 |
| ω/ω_∞ | 2.96 | +0.911 | +0.376 | +0.914 | −0.021 |
| B₃ | 0.35 | −0.150 | −0.014 | −0.122 | +0.194 |
| C₃ | 0.16 | +0.050 | +0.098 | +0.047 | +0.009 |

**Is κ near 1 because p matters little, or because a parameter was not varied?** All four were varied, each in its own run, and
the six complex points at 2×10⁻⁹ agree with the first-order Taylor series of those real derivatives to 1.7×10⁻¹³ (the second order;
`analyze` requires ≤ 10⁻³ of the first-order change + 10⁻¹¹; at 5×10⁻⁷ and 2×10⁻⁶ 6×10⁻¹¹ and 5×10⁻¹⁰). So I + R̃ is holomorphic
in p and moves by Σ_j ‖∂_j‖ |δ_j| ≤ 1.05×10⁻⁸ over the square polydisc of 2×10⁻⁹ (measured: 3×10⁻⁹): **p matters little**. κ − 1 =
7.3×10⁻⁶ of the author is 400 × that, at 5×10⁻⁷ (κ − 1 = 2.5×10⁻³ against 2.6×10⁻⁶) 700 ×. The excess is not p: it is the ball
product's wrap, which grows with the box (J1_flow_M3 6: the radius of I + R̃ is 6.7×10⁵ to 9×10⁵ × box, about 400 × the true change).

**Controls** (`b7_M3_complex_check.py`): `run --mutate=conj` (ω conjugated in the vector field, 7 points) then `analyze`: exit 1
(holomorphy residual 2.1×10⁻⁷ against 10⁻¹¹; the real derivative points are unchanged, as conj ω = ω). The record controls
(bound lowered by 10⁻³, a polydisc 1000 × larger) are in §3, after the record was opened.
