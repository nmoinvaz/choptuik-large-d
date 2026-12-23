# Lemma J1 with the exact flow of the label: H5 at odd M, numbers at M = 3 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in AGENTS.md. Code
`solver/proof/j1_flow_M3.py` (double precision, sampled sups, finite-difference generator; the ball part of §4 is arb),
raw data `I364-j1flow-sprite/`. §1 is *proved* given the hypotheses it names; every number is *numerical evidence*.
Notation and H1 to H5 as in [J1_lemma.md](J1_lemma.md), M = 3 inputs from [J1_M3.md](J1_M3.md).

## Verdict

- **H5 closes at M = 3 with the exact flow, and the flow no longer limits ln n.** At u\* = 0.00855 the closing constant
  ρ is 0.029, 0.016, 0.012 at ln n = 82, 89, 100 (ε-parts as sampled) and 0.123, 0.040, 0.015 with the sampled Schwarz
  constant ×5.77, the factor by which B5(1)'s certified constant exceeds the sampled one at M = 1. Groenwall: e^G − 1 =
  2.87.
- **The amplification is the flow's own gain, Σ = 1.62, not e^G = 3.9.** Σ = sup_s ‖Θ(s)‖ is
  1.621, 1.583, 1.509 at u\* = 0.00855, 0.0081, 0.0072 (ρ at 0.0081: 0.027, 0.014, 0.011 at ln n = 82, 89, 100); it sits
  at s → 0 and falls to 1 at s = u\*.
- *Since then* [J1_close_M3.md](J1_close_M3.md) closes J1(3) in balls, from ln n = 73, with corrected counts of entries.
- **Smallest ln n at which J1(3) closes** (H5 with H2's limit from J1_M3 2): 69.5, 69.25, 68.75 at u\* = 0.00855,
  0.0081, 0.0072 (ε-parts as sampled); 73.5, 73.25, 72.75 (×5.77); 78.3 and 77.0 at 0.00855 and 0.0072 (×20); 86.3 and
  84.8 (×100). The levers' ln n₀(3) = 82.6 to 88.9 stays the larger. The closing is set by G₁ (ε-part of the fast
  diagonal, ∝ n^{−0.2}) and the slow data d ≈ 5×10⁻³ (the M = 3 J-arc record's L₀ = 20 ‖Λ⁻¹‖ used unscaled; M = 1: L₀ =
  45, d = 1.8×10⁻⁸).
- **Part 3 started:** B5(1)'s sups in ball arithmetic exist at M = 3 (§4) for Z ≤ 0.0038; Z = 0.00855 is outside lemma
  S's domain (cover 0.0056), so the real segment still needs paths. **Controls pass** (§3): at M = 1, ln n = 79.55,
  Groenwall 0.413461 is reproduced, the flow's r = 0.0616, r_tot = 0.0663.

## 1. The lemma (any odd M)

**Setting.** NO = M + 1 odd harmonics of P and Φ, NE = M + 2 even ones of C. Real z in [z₁, u\*], z₁ = n^{−0.4}, u =
e^{1/(2z)}(ψ_P, ψ_Φ, ψ_C). The inner (ε = 0) secant system is u′ = A(z) u: Φ rows (J_Pψ_P + J_Fψ_Φ + J_Cψ_C)/z, slow
rows with −u/(2z²) (`n0_inner.drhs`); T(t←s) is its transfer matrix. N(z) = (V z^Λ)⁻¹, V, Λ of the transport generator 𝒢
= J_F(0) (columns of unit 2-norm); label ã = N u_Φ; |·|∞ on every vector; κ_V = ‖V‖‖V⁻¹‖. R̃ is the label distortion of
the fast-type flow from z₁ (u_P = z₁u_Φ, u_C = 0): ã(u\*) = (I+R̃)ã(z₁). Kernels Θ(s) = N(u\*)T_ΦΦ(u\*←s)V s^Λ (NO ×
NO), Ξ(s) = N(u\*)T_ΦC(u\*←s), and Σ := sup_{z₁≤s≤u\*}‖Θ(s)‖.

**Lemma (conditional on H1 to H3 and on J1_lemma 4's rate bounds).** The outer jump solves u′ = A u + q exactly, q = (0,
q_Φ, q_C) holding the ε-parts, the secant change from W (H2) and the slaving of ϑ. Let φ_i be the rates of J1_lemma 4.3
(|N(s)q_Φ(s)| ≤ Σφ_i(s)A(s), A(s) = sup_{[z₁,s]}|ã|, G_i = ∫φ_i, G = ∫g + ΣG_i), d the slow data of J1_lemma 5, and I :=
∫_{z₁}^{u\*} ‖Θ(s)‖ Σφ_i(s) ds ≤ Σ·ΣG_i. If

```math
\rho := \|(I+\tilde R)^{-1}\|\,\big(\Sigma\, d + (1+d)\, e^{G} I\big) < 1,
```

then ψ_Φ(u\*) = 0 gives ã(z₁) = 0, and Lemma J1 follows as in J1_lemma 6.

*Proof.* (a) Duhamel: u(u\*) = T(u\*←z₁)u(z₁) + ∫T(u\*←s)q(s)ds, so ã(u\*) = (I+R̃)ã(z₁) + 𝒟 + 𝓔. 𝒟 is the label of the
flow from H1's slow data: a label forcing, so |𝒟| ≤ Σ d|ã(z₁)|. 𝓔 = ∫[Θ N q_Φ + Ξ q_C]ds. (b) J1_lemma 4.2, 4.3: |ã(s)|
≤ A(s) ≤ (1 + d) e^{G(s)}|ã(z₁)| (the slow data add D e^G there), so |𝓔| ≤ (1 + d) e^G I|ã(z₁)|. G₄, G₆ (C row) go
through Θ as in J1_lemma 4.3; through Ξ, ‖Ξ‖ ≤ 3.4×10⁸ keeps them below 10⁻²¹. (c) ã(u\*) = 0 gives ã(z₁) =
−(I+R̃)⁻¹(𝒟+𝓔), so |ã(z₁)| ≤ ρ|ã(z₁)|. ∎

**Against Groenwall.** The inner part e^{∫g} − 1 of J1_lemma 4 is now the exact I + R̃, inverted; e^G multiplies only I
≈ 10⁻². **The sup needed** is Σ, with ‖Ξ‖ and ‖w_P‖ for C and slow-state kicks. **Norm and scaling:** ρ is read in the
∞-norm of ã with V's columns of unit 2-norm (the frame of lemma L), so κ_V and ‖(I+R̃)⁻¹‖ share a norm. The `r` and
`inv` readings of `n0_levers.py` are two ways B7 uses the same R̃; they do not enter here, since only the invertibility
of I + R̃ and this constant are used.

## 2. Computation and inputs at M = 3

One backward integration of w(s) = N(u\*)T_Φ·(u\*←s), w(u\*) = [0, N(u\*), 0], dw/dz = −wA (variable 1/z,
Dormand–Prince) gives Θ, Ξ, w_P at every s and I + R̃ at every start z_s: column i is w(z_s)[z_s x; x; 0], x =
V_{:,i}z_s^{λ_i}. A(z) is `n0_inner.g0rows` by a five-point stencil (h = 2×10⁻³) at Y_in of `n0_inner.py`; the secant of
lemma L is taken equal to this derivative (*assumed*). R̃(z_s) oscillates in ln z_s, so there is no extrapolation: the
smallest start 2×10⁻⁵ is used, and ε_L = e^{∫₀^{z_s}g} − 1 = 3.2×10⁻³ (lemma L's Groenwall on (0, z_s], sampled sups)
multiplies ‖R̃‖, ‖(I+R̃)⁻¹‖, Σ. ‖R̃‖ at the starts 10⁻⁴ … 2×10⁻⁵ is 0.6158 … 0.6235 (`n0_inner.py`'s r is the first).

Sups gF, gP, gC, κ_P, κ_C = 58.6, 101.2, 161.0, 3.26, 7.41; κ_V = 2.323; δ = 0.0194. ε-parts ℓ_j
= 4Gτ/(rad_jτ₁), τ = n^{−0.6}: G is the sampled sup of |g| (`b5_formulas.g_scaled`) over |t′| = 0.01 and B5's polydisc
around Y_in on the sector Z = 0.0092 (24 points, a random and local search): 20.8 at M = 3, 6.12 at M =
1 against the certified 35.27 (5.77×). L_J = 20G/10⁻⁴. H2: pad 10⁻¹² (J1_M3 2) on (0.0027, u\*], x ≤ 10¹⁰ *assumed*
below. H1: record `b8m3_lcj_arc_M3_L20.json` (θ = 0.0134), θ_w = 0.0268, |P|∞ = 2 max|F_m|, vt_lip = 10⁵ *assumed*.

| u\* | ‖R̃‖ | ‖(I+R̃)⁻¹‖ | Σ | ρ at ln n = 82 | 89 | 100 | Groenwall at 82 |
|---|---|---|---|---|---|---|---|
| 0.00855 | 0.629 | 1.121 | 1.621 | 0.029 (0.123) | 0.016 (0.040) | 0.012 (0.015) | 2.87 |
| 0.0081 | 0.591 | 1.115 | 1.583 | 0.027 (0.111) | 0.014 (0.036) | 0.011 (0.014) | 2.60 |
| 0.0072 | 0.516 | 1.102 | 1.509 | 0.022 (0.091) | 0.012 (0.030) | 0.009 (0.012) | 2.13 |

Brackets: ×5.77. At u\* = 0.00855 (ln n = 82, 89, 100): G₁ = 2.7×10⁻³ (1.6×10⁻²), 7.0×10⁻⁴, 8.5×10⁻⁵; G₅ = 5.3×10⁻⁵,
1.2×10⁻⁵, 1.1×10⁻⁵; d = 5.6, 5.9, 6.4×10⁻³; I = 4.5×10⁻³ (2.6×10⁻²), 1.2×10⁻³, 1.5×10⁻⁴; old form r_tot = ‖R̃‖ + Σd + (1
+ d)e^G I = 0.655, 0.643, 0.640. At 82: G₂ ≤ 10⁻¹⁷, G₃ ≤ 2×10⁻³¹, G₄ ≤ 6×10⁻³⁰, G₆ ≤ 3×10⁻³⁶. G₅ at pad 10⁻⁹ would be
0.011 (0.064); 5×10⁻⁸ never closes.

## 3. Controls

Exit codes: `check --M=1 --ustar=0.0081` (the adjoint's I+R̃ against `n0_inner`: 2×10⁻⁸; M = 3: 5×10⁻⁸): 0;
`--mutate=gensign` (Φ←P sign): 1. `planted --M=1` (label forcing 10⁻³s^{−1.5}: predicted shift 0.26258, forward
integration 0.26258, relative 1.9×10⁻⁷; q = 0 reproduces (I+R̃)e₀ to 4×10⁻⁹): 0; `--mutate=kernelsign`: 1.
`control --M=1` (Groenwall 0.413461 = J1_lemma 6, G₁, G₅, G₂ equal to `j1_close.py`'s; r_tot = 0.0663 between 0.0616 and
0.4135; perturbations zero give ‖R̃‖ exactly): 0. `close --mutate=bigpert` (rates ×10³): 1 at M = 1 and at M = 3. No ±
here: ε_L bounds sampled sups; the spread over starts is an estimator range.

## 4. Part 3: what a certificate needs, and the part started

| constant | M = 1 code | at M = 3 |
|---|---|---|
| lemma S(M) on D, r_p | `lemma6_sector.py` | `lemma6_sector_M.py`: r_p = 0.110 (0.9982), cover Z ≤ 0.0056 |
| B5(1) sups γ, R_Φ, R_C, T_F, ℓ, G_max, vt_lip | `b5_bounds.py` | cells M-generic; **`j1_flow_M3.py b5sups`** (here) |
| B5(1) super-solution x, Perron weights | `b5_bounds.run` | not run (its input is the sups above, Z ≤ 0.0027) |
| V, Λ, ‖V‖, ‖V⁻¹‖, ∫g, γ, κ; H1 (J-arc); H2 | `b5_label.py`, `b5_labelflow.py`; `b8m3_lcj.py`; `j1_h2.py` | **enclosed at the point and on a box (§6)**: V, V⁻¹, Λ (simple), δ, μ, ‖V‖, ‖V⁻¹‖, ε_L, the sups on (0, u\*]; J-arc at L₀ = 20; H2 in `j1_h2_M3.py` (double, paths) |
| I + R̃, ‖(I+R̃)⁻¹‖, Θ, Ξ | Groenwall only; `b5_labelflow.py` for H1 | double above; **enclosed in §6** (`j1_labelflow_M3.py`, five u\*, point and box) |

`b5sups` takes lemma S's η from `lemma_S_M` (real box ±10⁻⁶) and `b5_bounds`' cells. **Control at M = 1** (Z = 0.0092,
rp = 0.141): R_Φ 110.61942887306213, R_C, T_F, G_max 35.2749, vt_lip, ℓ_F equal the stored record bit for bit. **M =
3**, rp = 0.1 (contraction 0.812, D to Z = 0.0038), sampled values of `j1_h2_M3.py` in brackets:

| Z | R_Φ | R_C | T_F | γ_FP | γ_FF | γ_FC | G_max |
|---|---|---|---|---|---|---|---|
| 0.0027 | 78.6 (54.3) | 3.82 (3.78) | 4.10 (4.04) | 80.5 (80.1) | 11.9 (11.9) | 96.1 (92.5) | 60.7 |
| 0.00855, rp 0.110, outside D | 1.1×10⁵ (67.2) | 4.08 (3.91) | 7.10 (5.00) | 82.1 (80.4) | 12.2 (12.1) | 164 (105) | 111 |

The last row is not a bound (the sector leaves D; lemma S contracts at 0.998). At Z = 0.0038 R_Φ = 93.5. The ball R_Φ is
1.45 × the sampled one at Z = 0.0027 (M = 1: 2.5×, B3_scope 13).

## 5. Not done, and proposed changes to other notes

- Not enclosed: A(z), the sups, G (×5.77 is M = 1's ratio, not a bound at M = 3), secant = derivative, (slow data) ×
  (ε-parts) products, x ≤ 10¹⁰, vt_lip. H2 at pad 10⁻¹² is J1_M3 2's table, not rerun at 0.0081 and 0.0072. No second
  implementation.
- Proposed: J1_M3 4 and B3_scope's r = 0.616 is the start-10⁻⁴ value; the limit is about 0.623.

## 6. The flow in ball arithmetic: five u\*, the point and a box (#364)

Code `solver/proof/j1_labelflow_M3.py` (python-flint 0.9.0, FLINT 3.6.0), raw `I364-labelflow-sprite/`. *Certified*
means enclosed in ball arithmetic given lemma S at M = 3 (r_p = 0.110, contraction 0.9936), up to the last paragraph. ρ
stays *numerical evidence*. Every number is an upper bound from a ball; none is an estimator range.

**Reviewed independently** ([J1_flow_M3_review.md](J1_flow_M3_review.md)): a second implementation gives the same balls
at the point at three u\*, and proves the start on (0, z₁]. Three corrections, in the text below: Σ's digits, the box,
and a slow-start term of 1.3×10⁻⁴ that ‖(I+R̃)⁻¹‖ ≤ 1.236 leaves out (it moves it by at most 1.7×10⁻⁴).

**Verdict.**
- **The flow closes at every u\* from 0.0045 to 0.00855**, from z₁ = 5.043×10⁻⁴: at 0.00855 ‖(I+R̃)⁻¹‖ ≤ 1.112, Σ ≤
  1.5755. No panel fails (312 panels, order ≤ 72).
- **The tube is not the limit.** It is all of the radius of I + R̃ at the point (u\* = 0.0072, z₁ = 4.5×10⁻³: 1.9×10⁻²⁰
  with the tube × 0, 3.5×10⁻¹² × 1, 3.5×10⁻⁶ × 10⁶), and at most 5.8×10⁻¹⁷ in a panel's generator (η ≲ c|z|¹²).
- **The parameter box is.** The radius of I + R̃ is 6.7×10⁵ to 9×10⁵ × box (four real parameters, ±box). At u\* =
  0.00855 ‖(I+R̃)⁻¹‖ ≤ 1.18, 1.42, 1.98, 3.70, 16.9, 131 at ±10⁻⁷, 3×10⁻⁷, 5×10⁻⁷, 7×10⁻⁷, 9×10⁻⁷, 10⁻⁶: ρ (ln n = 82)
  is 0.042, 0.055, 0.083, 0.17, 0.85 and 6.9. The widest box that closes is ±9×10⁻⁷; ±10⁻⁹ covers its digits. **These
  box runs read lemma S's tube at the box's centre**, which does not hold across a box. The tube that does is proved in
  [J1_tube_box.md](J1_tube_box.md): 5781 times the centre's at ±10⁻⁹, 578000 times at ±10⁻⁷. With it the review's code
  closes both boxes (1.112180 and 1.112328), and the ±10⁻⁹ box holds Theorem A(3)'s certified zero. The growth with the
  box is the wrapping of the balls of V and Λ: the review's product, in the frame of their midpoints, gives 1.1123 at
  ±10⁻⁷, and the label moves by about 2 per unit.
- **A first version blew up at u\* ≥ 0.0072** (sup Θ up to 18, I + R̃ singular) by the wrapping of the ball product of
  the raw 13 × 13 transports, not the tube; the product is now formed in the label variables diag(I, N(z), I). The M = 1
  record's H1 ball wraps the same way (4.6×10⁻³ wide, ours 2×10⁻⁴).

| u\* | panels | ‖R̃‖ | ‖(I+R̃)⁻¹‖ | Σ | sup ‖Ξ‖ | radius of I+R̃ | tube in B |
|---|---|---|---|---|---|---|---|
| 0.0045 | 294 | 0.2662 | 1.0560 | 1.2640 | 7.3×10⁶ | 8.6×10⁻¹⁵ | 2.8×10⁻²⁰ |
| 0.0060 | 303 | 0.3754 | 1.0726 | 1.3726 | 7.9×10⁶ | 4.2×10⁻¹³ | 8.5×10⁻¹⁹ |
| 0.0072 | 308 | 0.4689 | 1.0913 | 1.4660 | 8.5×10⁶ | 4.8×10⁻¹² | 7.5×10⁻¹⁸ |
| 0.0081 | 310 | 0.5412 | 1.1055 | 1.5381 | 8.9×10⁶ | 2.6×10⁻¹¹ | 3.1×10⁻¹⁷ |
| 0.00855 | 312 | 0.5779 | 1.1122 | 1.5754 | 9.1×10⁶ | 5.2×10⁻¹¹ | 5.8×10⁻¹⁷ |

The flow from z₁ (start u_P = z₁u_Φ). Σ = sup ‖Θ‖ over [z₁, u\*] on pieces of width ≤ 0.25 in U = 1/z, each enclosed
whole, so the panels' variation is in it (+0.006 over the stored grid's 1.5697). On (0, z₁] lemma L's Groenwall bound,
with V, V⁻¹, Λ in arb (the eigenvalues of G are simple, gap ≥ 7.39; ‖V‖ = 1.399, ‖V⁻¹‖ = 1.660): ε_L = 0.1002 (0.0040 at
2×10⁻⁵, 1.26 × the sampled 3.2×10⁻³), s_P = 3.8×10⁻¹¹, s_C = 4.5×10⁻¹⁷. With ε_L, at 0.00855: ‖R̃‖ ≤ 0.736, ‖(I+R̃)⁻¹‖ ≤
1.236, Σ ≤ 1.727 (s < z₁ is proved in the review, section 4, for a zero slow start).

**Part 2.** ρ of §1 with these enclosures and the enclosed sups on (0, u\*] (`j1_labelflow_M3.py close`); other inputs
as in §2. ρ at ln n = 82, 89, 100 (×5.77 in brackets), and the smallest ln n with ρ < 1:

| u\* | ρ at 82 | 89 | 100 | smallest ln n |
|---|---|---|---|---|
| 0.0045 | 0.015 (0.064) | 0.007 (0.020) | 0.006 (0.007) | 68.25 (72.0) |
| 0.0060 | 0.021 (0.092) | 0.011 (0.029) | 0.008 (0.011) | 68.75 (72.75) |
| 0.0072 | 0.028 (0.123) | 0.014 (0.039) | 0.011 (0.014) | 69.25 (73.5) |
| 0.0081 | 0.035 (0.152) | 0.018 (0.048) | 0.013 (0.017) | 69.75 (74.0) |
| 0.00855 | 0.039 (0.169) | 0.019 (0.053) | 0.014 (0.019) | 70.0 (74.5) |

At 0.00855 ρ is 1.3× §2's (ε_L at 5×10⁻⁴ is 0.10). Still sampled or assumed: G and its ×5.77, vt_lip, x ≤ 10¹⁰, the pad,
the J-arc record, P(0).

**Part 3.** Split u = (σ, φ), σ = (u_P, u_C), φ = u_Φ; S is the transfer matrix of σ′ = A_σσσ alone (stiff term, K_C and
K_P: P data feed the C row inside S). For the slow data σ₀ = (u_P − z₁u_Φ, u_C) at z₁, w = u − (Sσ₀, 0) solves w′ = Aw +
(0, A_φσSσ₀) from the fast data, so 𝒟 = ∫ Θ(t) N(t) A_φσ(t) S(t←z₁) σ₀ dt, with Θ from the full T_ΦΦ (feedback through σ
is in it; the Φ block alone would count it twice). So |𝒟| ≤ Σd with d = ∫ |N A_φσ S σ₀| dt: right, if d is that integral
of the slow-only evolution (J1_lemma 5's c_C carries K_P). (δ_P is measured from z₁u_Φ; z₁ ≈ 6×10⁻¹⁵ ≪ c_P.)

**Controls.** `--mutate=dropP`, `sign`, `pathout`, `sigma` exit 1, none 0 (u\* = 0.0072, z₁ = 4.5×10⁻³). M = 1, u\* =
0.00919681: ε_L, s_P, s_C within 5×10⁻⁴ of the record, raw label balls overlap, ‖H1−I‖ of the centres 0.058965 for both.
The stored double I + R̃ is within 1.7×10⁻¹⁰ of our centres, our point radius 5×10⁻¹¹ (the double adjoint is good to
10⁻⁸); inside every box ≥ 10⁻¹².

**Not enclosed.** B5(1)'s sups and x, the Part 2 inputs (lemma S's tube over a box and the zero's place in it are now:
[J1_tube_box.md](J1_tube_box.md)); `b5_flow.perturbation_factor` has 7 written in (here a copy with NY); panel widths
are rounded up (z₁ shifts by 10⁻⁵⁶).
