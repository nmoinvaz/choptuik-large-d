# Lemma J1 with the exact flow of the label: H5 at odd M, numbers at M = 3 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_flow_M3.py` (double precision, sampled
sups, finite-difference generator; the ball part of §5 is arb), raw data `I364-j1flow-sprite/` of the raw-data repository. §1 is
*proved* given the hypotheses it names; every number is *numerical evidence*. Notation and H1 to H5 as in [J1_lemma.md](J1_lemma.md),
M = 3 inputs from [J1_M3.md](J1_M3.md). Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

- **H5 closes at M = 3 with the exact flow, and the flow no longer limits ln n.** At u\* = 0.00855 the closing constant ρ is 0.029,
  0.016, 0.012 at ln n = 82, 89, 100 (ε-parts as sampled) and 0.122, 0.039, 0.015 with the sampled Schwarz constant ×5.77, the
  factor by which B5(1)'s certified constant exceeds the sampled one at M = 1. Groenwall's value there is e^G − 1 = 2.87.
- **The amplification is the flow's own gain, Σ = 1.62, not e^G = 3.9.** Σ = sup over s of ‖N(u\*) T_ΦΦ(u\*←s) V s^Λ‖ is 1.621, 1.583, 1.509
  at u\* = 0.00855, 0.0081, 0.0072; it sits at s → 0 and falls to 1 at s = u\*. The C-kick and slow-state kernels are large (3×10⁸, 2×10⁸)
  but meet terms of 10⁻³⁰ (§3).
- **Smallest ln n at which J1(3) closes** (step 0.25, H5 with H2's own limit from J1_M3 2): 69.5, 69.25, 68.75 at u\* = 0.00855, 0.0081, 0.0072
  (ε-parts as sampled); 73.5, 73.25, 72.75 (×5.77); 78.3 and 77.0 at 0.00855 and 0.0072 (×20); 86.3 and 84.8 (×100). The levers' ln n₀(3) = 82.6
  to 88.9 stays the larger, so J1 does not set it. Below about 70, G₁ + G₅ and e^G end the closing.
- **What sets it:** G₁ (the ε-part of the fast diagonal, ∝ n^{−0.2}) and the slow data d ≈ 5×10⁻³, which is the M = 3 J-arc record's L₀ = 20 ‖Λ⁻¹‖ used
  unscaled (M = 1: L₀ = 45, d = 1.8×10⁻⁸).
- **Part 3 started:** B5(1)'s sups in ball arithmetic exist at M = 3 (§5) for Z ≤ 0.0038. Z = 0.00855 is outside lemma S's domain at M = 3 (cover 0.0056):
  the real segment still needs paths.
- **Controls pass** (§4). At M = 1, u\* = 0.00919681, ln n = 79.55: Groenwall 0.413461 reproduced, the flow's own r = 0.0616, this closing's r_tot = 0.0663.

## 1. The lemma (any odd M)

**Setting.** NO = M + 1 odd harmonics of P and Φ, NE = M + 2 even ones of C. Real z in [z₁, u\*], z₁ = n^{−0.4}, u = e^{1/(2z)}(ψ_P, ψ_Φ, ψ_C). The inner
(ε = 0) secant system is u′ = A(z) u: Φ rows (J_Pψ_P + J_Fψ_Φ + J_Cψ_C)/z, slow rows with −u/(2z²) (`n0_inner.drhs`). T(t←s) is its transfer matrix,
N(z) = (V z^Λ)⁻¹ with V, Λ of the transport generator 𝒢 = J_F(0) (columns of unit 2-norm), label ã = N u_Φ. Norm: |·|∞ on every vector, the induced
norm on matrices; κ_V = ‖V‖‖V⁻¹‖. Kernels, and R̃ (the label distortion of the fast-type flow from z₁: u_P = z₁u_Φ, u_C = 0, ã(u\*) = (I+R̃)ã(z₁)):

```math
\Theta(s) = N(u^*)\,T_{\Phi\Phi}(u^*{\leftarrow}s)\,V s^{\Lambda},\qquad \Xi(s) = N(u^*)\,T_{\Phi C}(u^*{\leftarrow}s),\qquad
\Sigma := \sup_{z_1\le s\le u^*}\|\Theta(s)\| .
```

**Lemma (conditional on H1 to H3 and on J1_lemma 4's rate bounds).** The outer jump solves u′ = A u + q exactly, q = (0, q_Φ, q_C) holding the ε-parts, the
secant change from W (H2) and the slaving of ϑ. Let φ_i be the rates of J1_lemma 4.3 (|N(s)q_Φ(s)| ≤ Σφ_i(s)A(s), A(s) = sup_{[z₁,s]}|ã|, G_i = ∫φ_i,
G = ∫g + ΣG_i), d the slow data of J1_lemma 5, and I := ∫_{z₁}^{u\*} ‖Θ(s)‖ Σφ_i(s) ds ≤ Σ·ΣG_i. If

```math
\rho := \|(I+\tilde R)^{-1}\|\,\big(\Sigma\, d + e^{G} I\big) < 1,
```

then ψ_Φ(u\*) = 0 gives ã(z₁) = 0, and Lemma J1 follows as in J1_lemma 6.

*Proof.* (a) Duhamel: u(u\*) = T(u\*←z₁)u(z₁) + ∫T(u\*←s)q(s)ds, so ã(u\*) = (I+R̃)ã(z₁) + 𝒟 + 𝓔. 𝒟 is the label of the flow from the slow data of H1 (minus the
fast-type slow part): the slow term of ã′ is a label forcing, so |𝒟| ≤ Σ d|ã(z₁)|. 𝓔 = ∫[Θ N q_Φ + Ξ q_C]ds. (b) J1_lemma 4.2, 4.3: |ã(s)| ≤ A(s) ≤ e^{G(s)}|ã(z₁)|,
so |𝓔| ≤ e^G I|ã(z₁)|. The C-row rates G₄, G₆ are taken through Θ as in J1_lemma 4.3; through Ξ they are multiplied by ‖Ξ‖ ≤ 3.4×10⁸ and stay below 10⁻²¹. (c) ã(u\*) = 0 gives
ã(z₁) = −(I+R̃)⁻¹(𝒟+𝓔), so |ã(z₁)| ≤ ρ|ã(z₁)|. ∎

**Against Groenwall.** J1_lemma 4 bounds |ã(u\*) − ã(z₁)| by (e^G − 1)|ã(z₁)|, the inner part e^{∫g} − 1 included. Here the inner part is the exact I + R̃, inverted,
and e^G multiplies only the perturbation I ≈ 10⁻². **The sup needed** is Σ, the label-to-label kernel of the inner flow over [z₁, u\*], with ‖Ξ‖ and ‖w_P‖ for C and slow-state kicks.
**Norm and scaling:** ρ is read in the ∞-norm of ã with V's columns of unit 2-norm (the frame of lemma L), so κ_V and ‖(I+R̃)⁻¹‖ share a norm. The `r` and `inv` readings of
`n0_levers.py` are two ways B7 uses the same R̃ (‖R‖ = r, or 1/(1−‖R‖) = ‖(I+R)⁻¹‖); they do not enter here, since only the invertibility of I + R̃ and this constant are used.

## 2. Computation

One backward integration of w(s) = N(u\*)T_Φ·(u\*←s), w(u\*) = [0, N(u\*), 0], dw/dz = −wA (variable 1/z, Dormand–Prince, rtol 10⁻⁸) gives Θ, Ξ, w_P at every s and
I + R̃ at every start z_s: column i is w(z_s)[z_s x; x; 0], x = V_{:,i}z_s^{λ_i}. A(z) is `n0_inner.g0rows` by a five-point stencil (h = 2×10⁻³) at Y_in of `n0_inner.py`
(stored rows; the real axis backward from u\* above z = 0.006, the series below). The secant of lemma L equals this derivative up to e^{−1/(2z)} (*assumed*). R̃(z_s) oscillates in
ln z_s, so there is no extrapolation: the smallest start 2×10⁻⁵ is used and ε_L = e^{∫₀^{z_s}g} − 1 = 3.2×10⁻³ (lemma L's Groenwall on (0, z_s], sampled sups) multiplies
‖R̃‖, ‖(I+R̃)⁻¹‖, Σ. ‖R̃‖ at the starts 10⁻⁴ … 2×10⁻⁵ is 0.6158 … 0.6235: `n0_inner.py`'s r (start 10⁻⁴) is 1.2% low. Below 2×10⁻⁵ Σ is its linear extrapolation (flat to 10⁻³).

## 3. M = 3, every term

Sups gF, gP, gC, κ_P, κ_C = 58.6, 101.2, 161.0, 3.26, 7.41; ∫g = 1.344 at 0.00855; κ_V = 2.323; δ = 0.0194. ε-parts ℓ_j = 4Gτ/(rad_jτ₁), τ = n^{−0.6}: G is the sampled sup of |g|
(`b5_formulas.g_scaled`) over |t′| = 0.01 and B5's polydisc around Y_in on the sector Z = 0.0092 (24 points, 300 random phase vectors and a local search each): 20.8 at M = 3, 6.12 at M = 1
against the certified 35.27 (5.77×). L_J = 20G/10⁻⁴. H2: pad 10⁻¹² (J1_M3 2, ln n ≥ 70) on (0.0027, u\*], x ≤ 10¹⁰ *assumed* below (J1_M3 sees ≤ 4×10⁹). H1: record
`b8m3_lcj_arc_M3_L20.json` (θ = 0.0134), θ_w = 0.0268, |P|∞ = 2 max|F_m|, vt_lip = 10⁵ *assumed* (ball value at Z = 0.00855: 1.1×10⁴).

| u\* | ‖R̃‖ | ‖(I+R̃)⁻¹‖ | Σ | ρ at ln n = 82 | 89 | 100 | Groenwall at 82 |
|---|---|---|---|---|---|---|---|
| 0.00855 | 0.629 | 1.121 | 1.621 | 0.029 (0.122) | 0.016 (0.039) | 0.012 (0.015) | 2.87 |
| 0.0081 | 0.591 | 1.115 | 1.583 | 0.027 (0.111) | 0.014 (0.036) | 0.011 (0.014) | 2.65 |
| 0.0072 | 0.516 | 1.102 | 1.509 | 0.022 (0.091) | 0.012 (0.029) | 0.009 (0.012) | 2.17 |

Brackets: ×5.77. At u\* = 0.00855 (ln n = 82, 89, 100): G₁ = 2.7×10⁻³ (1.6×10⁻²), 7.0×10⁻⁴ (4.1×10⁻³), 8.5×10⁻⁵ (4.9×10⁻⁴); G₅ = 5.3×10⁻⁵, 1.2×10⁻⁵, 1.1×10⁻⁵; d = 5.6, 5.9, 6.4×10⁻³;
I = 4.5×10⁻³ (2.6×10⁻²), 1.2×10⁻³, 1.5×10⁻⁴; old form r_tot = ‖R̃‖ + Σd + e^G I = 0.655 (0.738), 0.643, 0.640. G₂ ≤ 10⁻¹⁷, G₃ ≤ 2×10⁻³¹, G₄ ≤ 6×10⁻³⁰, G₆ ≤ 3×10⁻³⁶ at 82. At 0.0081 and 0.0072 G₁ is the same
(it does not see u\*), G₅ within 5%, d = 5.3, 4.7×10⁻³ at 82. G₁ is most of I; G₅ with pad 10⁻⁹ would be 0.011 (0.064); pad 5×10⁻⁸ never closes. Raw: `close_M3_u*_cal*.json`, `scan_M3_cal*.json`.

## 4. Controls

Exit codes (logs in the raw folder). `check --M=1 --ustar=0.0081` (the adjoint's I+R̃ against `n0_inner.label_distortion`: 2×10⁻⁸): 0; `--mutate=gensign` (Φ←P coupling sign): 1. `planted --M=1` (label forcing
10⁻³s^{−1.5}: predicted shift 0.26258, forward integration 0.26258, relative 1.9×10⁻⁷; q = 0 reproduces (I+R̃)e₀ to 4×10⁻⁹): 0; `--mutate=kernelsign`: 1. `control --M=1` (Groenwall 0.413461 = J1_lemma 6, G₁, G₅, G₂
equal to `j1_close.py`'s; r_tot = 0.0663 between 0.0616 and 0.4135; perturbations zero give ‖R̃‖ exactly): 0. `close --mutate=bigpert` (rates ×10³): 1 at M = 1 and at M = 3.
At M = 3 the start-10⁻⁴ ‖R̃‖ is 0.615829, `n0_inner.py`'s value. Shared by forward and backward runs: the generator A(z) (`g0rows`); independent: the integrations and `n0_inner`'s differences.
No ± here: ε_L is a Groenwall bound of sampled sups, the spread of ‖R̃‖ over starts an estimator range, G a sampled lower estimate.

## 5. Part 3: what a certificate needs, and the part started

| constant | M = 1 code | at M = 3 |
|---|---|---|
| lemma S(M) on D, r_p | `lemma6_sector.py` | `lemma6_sector_M.py`: r_p = 0.110 (0.9982), cover Z ≤ 0.0056 |
| B5(1) sups γ, R_Φ, R_C, T_F, ℓ, G_max, vt_lip | `b5_bounds.py` | cells M-generic; **`j1_flow_M3.py b5sups`** (this note) |
| B5(1) super-solution x, Perron weights | `b5_bounds.run` | not run (the sups above at Z ≤ 0.0027 are its input) |
| V, Λ, ‖V‖, ‖V⁻¹‖, δ of 𝒢 | `b5_label.py` (2 × 2) | none (4 × 4 enclosure) |
| ∫g, γ_F γ_P γ_C κ_P κ_C over 60 cells | `b5_labelflow.py` | none; sampled here |
| I + R̃, ‖(I+R̃)⁻¹‖, Θ, Ξ | Groenwall only | **this note, double**; an enclosure is a validated ODE (`validated_int.py`) on 13 components |
| H1 J-arc; H2 on the gap | `b8m3_lcj.py`; `j1_h2.py` | M-generic, L₀ = 20 only; `j1_h2_M3.py`, double, paths |

`b5sups` takes lemma S's η from `lemma_S_M` (real box ±10⁻⁶) and `b5_bounds`' cells. **Control at M = 1** (Z = 0.0092, rp = 0.141): R_Φ 110.61942887306213, R_C 3.4462244510650635,
T_F 4.264433782547712, G_max 35.2749, vt_lip 3733.54, ℓ_F 3.9308×10⁻¹⁶ equal the stored record bit for bit. **M = 3**, rp = 0.1 (contraction 0.812, D to Z = 0.0038), sampled values of `j1_h2_M3.py` in brackets:

| Z | R_Φ | R_C | T_F | γ_FP | γ_FF | γ_FC | G_max |
|---|---|---|---|---|---|---|---|
| 0.0027 | 78.6 (54.3) | 3.82 (3.78) | 4.10 (4.04) | 80.5 (80.1) | 11.9 (11.9) | 96.1 (92.5) | 60.7 |
| 0.0038 | 93.5 | 3.86 | 4.32 | | | | 63.6 |
| 0.00855, rp 0.110, outside D | 1.1×10⁵ (67.2) | 4.08 (3.91) | 7.10 (5.00) | 82.1 (80.4) | 12.2 (12.1) | 164 (105) | 111 |

The last row is not a bound: the sector leaves D and η comes from a lemma S that contracts at 0.998. At Z = 0.005 (rp 0.110, in D) R_Φ is 557: loose η, not the formulas. At Z = 0.0027 the ball R_Φ is
1.45 × the sampled one (M = 1: 2.5×, B3_scope 13). Nothing here proves H2 or H5.

## 6. Not done, and proposed changes to other notes

- Not enclosed: A(z), the sups, G (×5.77 is M = 1's ratio, not a bound at M = 3), secant = derivative, (slow data) × (ε-parts) products, x ≤ 10¹⁰, vt_lip. H2 at pad 10⁻¹² is J1_M3 2's table, not rerun at
  0.0081 and 0.0072. No second implementation of the lemma.
- J1_lemma 7: H5's cost at M = 3 is, by this numerics, ln n ≈ 69 to 74, below the levers' 82 to 89. J1_M3 4 and B3_scope: r = 0.616 is the start-10⁻⁴ value; the limit is about 0.623 (1.2% higher).
