# Review of J1_lemma.md sections 3 and 4 at M = 1 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_review_M1.py` (double precision,
*numerical evidence*, not a certificate). Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

- **§4, the secant equation and the Groenwall closing: holds, with one gap in a form (G5).** I derived the equation first from
  B_chain 2.3 and 17.1, B5_inner 1.3 and 2 and `b5_formulas.py`; it is §4's: lemma L's blocks J, K, plus E_Φ = Δ_ε(Y⁺) −
  Δ_ε(Y⁻), E_C = −ε(inner) + ½(1−ε)([ψ_Cϑ⁺] + [C⁻ψ_ϑ]) and the ϑ row, no residual (both Y^± are exact). With G5 corrected
  r_tot = 0.413461 (was 0.413457).
- **§3(b), the gap bound for W on (s₀, u\*]: holds.** My own Groenwall sum gives x_Φ(u\*) = 9.83×10⁷ against 9.85×10⁷ (0.2%
  below: point sups against cell sups). Three families of forcing terms are left out of D, each below 10⁻¹³ of R_Φε/z.
- §3(a) (B5(1) at Z = 0.0089 on [z₁, s₀]) is a stored B5 record: not reviewed. G1 holds with a slack of 7×10⁴.
- Nothing is wrong: r_tot = 0.4135 stands to five digits.

## 1. Derivation, then comparison (§4)

On [z₁, u\*] ψ = Y⁺ − Y⁻ of the two exact solutions solves ψ' = (∫₀¹Df_ε(Y⁻ + sψ)ds)ψ. Split f_ε = f₀ + (f_ε − f₀). The f₀ part is
lemma L's secant equation with J, K taken on the outer segment, which differs from the inner one by W = Y_out − Y_in: a
Lipschitz term (G5). The rest is Δ_ε (G1, G2), the ϑ row (G3, G4) and the (1−ε) of the C row (G6). The label is lemma L's
ã, so r_tot = e^G − 1 + d e^G. §4 has each, and its G1 to G6 are these. E_C's [ψ_Cϑ⁺] has no term of its own: rate
½|W_ϑ| = 19ε = 8×10⁻³⁴, nothing.

## 2. Numbers from my code (ln n = 79.55, u\* = 0.00919681)

| quantity | mine | J1_lemma / records | what it is |
|---|---|---|---|
| eigenvalues of G = J_F(0) | 1.73126 ± 2.49185 i | 1.7313 ± 2.4918 i | point value |
| sups gF, gP, gC, κ_P, κ_C | 21.26, 16.16, 41.96, 2.539, 6.441 | 21.34, 16.22, 42.62, 2.544, 6.463 | mine: max over 80 points; record: cell enclosures |
| ∫g on (0, u\*] | 0.3415 | 0.3428 | sampled, below the enclosure |
| G1, true value (mpmath) | 4.6×10⁻⁸ | 3.2×10⁻³ (Cauchy) | scale ε/z₁² = 1.2×10⁻⁷ |
| G5, record's κ_V L_J x τ u\* | | 2.2×10⁻⁸ | |
| G5 with ΔJ ≲ L_J\|W\|/z kept (§3) | 2.4×10⁻⁶ | | κ_V L_J x τ |
| G5, true Lipschitz × the W bound | 4×10⁻¹⁹ | | |
| r_tot, record G / G5 corrected | 0.4134573 / 0.4134607 | 0.41346 | |

Shared with the code under review: `b5_system.Model` and the formal series. Not shared: the sups, ℓ, j1_close, j1_h2.

## 3. The gap in G5

J_F depends on the state only through C, by (C−1)/z (the P and Φ directions: 0, measured). Its Lipschitz constant in C is
about 1.42/z (1.42×10³ at z = 10⁻³, 1.42×10⁹ at 10⁻⁹). So ΔJ_F ≲ L|W|/z and the term of ã' is ΔJ_F/z ≲ L|W|/z². Its integral
from z₁ is L x ε/z₁ = L x τ. J1_lemma §3 writes κ_V L_J x τ u\*, which is ∫ L|W|/z dt: 109 times too small. The corrected G5 is
2.4×10⁻⁶ at 79.55 and moves r_tot by 3.4×10⁻⁶. It matters at M = 3: G5 ∝ x τ (0.015 at ln n = 65 at M = 1), and for the
pad of H2 (J1_M3 §2) it is κ_V L_J pad ln(u\*/s₀). L_J = 7.1×10⁶ is loose against the true 1.4×10⁴ at z ≥ 10⁻⁴.

## 4. Section 3(b)

My derivation: W' = A W + (R_Φε/z, R_Cε, T_F) + Δ_ε(Y_out) − Δ_ε(Y_in) + N(W), W_ϑ slaved to 2T_Fε. In the label
ã_W = (V z^Λ)⁻¹e^{1/(2z)}W_Φ the forcing e^{1/(2t)}t^{−μ−1} falls in t, so the bound is its value at s₀ times the length.
Growth e^{1/(2s₀) − 1/(2u\*)} = 84.7. The data and forcing formulas of `j1_h2.py` agree with mine, and its pad closes by 3×10¹².
**Left out:** the ε-part forcing from the data, ℓ_P|W_P|/z, ℓ_C|W_C|/z, ℓ_ϑ|W_ϑ|/z, each below 10⁻¹³ of R_Φε/z at 79.55
(ℓ_P x_P = 1.3×10⁻¹², R_Φ = 110). Add them to D for the letter.

## 5. Controls and reproduce

`j1_review_M1.py` exits 0 (`python3 j1_review_M1.py`, 2 s). `--mutate=jf` (G set to 0, the label generator dropped) and
`--mutate=eps` (Δ_ε × 10⁶): exit 1, 1. It reproduces G's eigenvalues, ‖V‖‖V⁻¹‖ = 1.840 and the sups of
`b5_labelflow_path_u0.00919681.json` to 0.5%. Proposed edits to J1_lemma: in REPORT.md.
