# Review of J1_lemma.md sections 3 and 4 at M = 1 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_review_M1.py` (double precision,
*numerical evidence*, not a certificate). Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

- **§4, the secant equation and the Groenwall closing: holds, with one gap in a form.** I derived the equation first from
  B_chain 2.3, 17.1, B5_inner 1.3 and 2, and `b5_formulas.py`, and it is the same as §4's: lemma L's blocks J, K, plus
  E_Φ = Δ_ε(Y⁺) − Δ_ε(Y⁻), E_C = −ε(inner) + ½(1−ε)([ψ_Cϑ⁺] + [C⁻ψ_ϑ]) and the ϑ row, with no residual (both Y^± are
  exact). The gap is G5 (below). The corrected r_tot is 0.413461, not 0.413457.
- **§3(b), the gap bound for W on (s₀, u\*]: holds, with a gap in the letter of no size.** My own Groenwall sum gives
  x_Φ(u\*) = 9.83×10⁷ against 9.85×10⁷. Three families of terms are left out (see 3(b)).
- **§3(a)** (B5(1) at Z = 0.0089 on [z₁, s₀]) is a stored B5 record: not reviewed here.
- G1 holds with a slack of 7×10⁴ (true 4.6×10⁻⁸, bound 3.2×10⁻³).
- Nothing is wrong: r_tot = 0.41346 stands to five digits.

## 1. What I derived, then compared (§4)

On [z₁, u\*] the jump ψ = Y⁺ − Y⁻ of the two exact solutions solves ψ' = (∫₀¹Df_ε(Y⁻ + sψ)ds)ψ. Split f_ε = f₀ + (f_ε −
f₀). The f₀ part is lemma L's secant equation, with J, K taken at the outer segment instead of the inner one. The
difference is a Lipschitz term in W = Y_out − Y_in (the cost G5). The rest is Δ_ε (G1, G2), the ϑ row (G3, G4), and the
(1−ε) of the C row (G6). The label coordinate is lemma L's ã, so r_tot = e^G − 1 + d e^G. §4 has all of these and
J1_lemma's G1 to G6 match them one to one.

## 2. Numbers from my own code (ln n = 79.55, u\* = 0.00919681)

| quantity | mine | J1_lemma / records | what the ± is |
|---|---|---|---|
| eigenvalues of G = J_F(0) | 1.73126 ± 2.49185 i | 1.7313 ± 2.4918 i | point value |
| sups gF, gP, gC, kP, kC | 21.26, 16.16, 41.96, 2.539, 6.441 | 21.34, 16.22, 42.62, 2.544, 6.463 | mine: max over 80 points; theirs: enclosures over cells |
| ∫g on (0, u\*] | 0.3415 | 0.3428 | sampled, ≤ enclosure, as it must be |
| G1 (true value, mpmath, ε = e⁻⁷⁹·⁵⁵) | 4.6×10⁻⁸ | 3.2×10⁻³ (Cauchy bound) | ε/z₁² = 1.2×10⁻⁷ is the scale |
| G5, record's formula κ_V L_J x τ u\* | 2.2×10⁻⁸ | 2.2×10⁻⁸ | |
| G5, ΔJ ∝ \|W\|/z kept (the form below) | 2.4×10⁻⁶ | | |
| G5, true Lipschitz × true W bound | 4×10⁻¹⁹ | | |
| r_tot, record G | 0.4134573 | 0.41346 | |
| r_tot, G5 corrected | 0.4134607 | | |

Shared with the code under review: `b5_system.Model` and the formal series (`b5_numeric.Inner`), not the sups, ℓ or j1_close.

## 3. The gap in G5

J_F depends on the state only through C, by (C−1)/z (P and Φ directions: 0, measured). Its Lipschitz constant in C is about 1.42/z (measured: 1.42×10³
at z = 10⁻³, 1.42×10⁹ at 10⁻⁹). Hence ΔJ_F ≲ L|W|/z and the term of ã' is ΔJ_F/z ≲ L|W|/z². Its integral from z₁ is
L x ε/z₁ = L x τ. §3 and `j1_close.py` write κ_V L_J x τ u\*, which bounds ∫ L|W|/z dt instead. The right form is κ_V L_J x
τ with no u\*: it is 109 times larger, 2.4×10⁻⁶ at 79.55. That moves r_tot by 3.4×10⁻⁶. It matters below: G5 ∝ x τ,
reaching 0.015 at ln n = 65 and 7×10⁻⁵ at 73.89, and x grows at M = 3. L_J = 7.1×10⁶ is itself very loose (true 1.4×10⁴
over [10⁻⁴, u\*] in the weights of W, ×1/z at small z).

## 4. Section 3(b)

My derivation: W' = A W + (R_Φε/z, R_Cε, T_F) + Δ_ε(Y_out) − Δ_ε(Y_in) + N(W), with W_ϑ slaved to 2T_F ε. In the label
ã_W = (V z^Λ)⁻¹e^{1/(2z)}W_Φ the forcing is largest at s₀ (e^{1/(2t)}t^{−μ−1} falls in t), so the bound is the value
at s₀ times the length. Growth e^{1/(2s₀) − 1/(2u\*)} = 84.7 (actual |Z¹_Φ|/u\* at 0.0092 is 84.7, `I364-sprite/lcj/inner`).
My x_Φ(u\*) = 9.827×10⁷ (record 9.847×10⁷: mine uses point sups, theirs cell sups with the pad). Compared with the code:
- The data and forcing formulas agree, and `pad` is a bootstrap ball that closes by 3×10¹².
- **Omitted, as written:** the ε-part forcing from the data, ℓ_P|W_P|/z, ℓ_C|W_C|/z and ℓ_ϑ|W_ϑ|/z. Each is below
  10⁻¹³ of R_Φ ε/z at 79.55 (ℓ_P x_P = 1.3×10⁻¹², R_Φ = 110), so it moves nothing. Add them to D for the letter.
- E_C's [ψ_Cϑ⁺] has no G-term in §4: rate ½|W_ϑ| = 19ε = 8×10⁻³⁴, nothing.
- The Lipschitz term for W on the gap is §4's G5 over again: the same form, the same fix.

## 5. Controls

`j1_review_M1.py` exits 0. `--mutate=jf` (G set to 0, the label generator dropped) and `--mutate=eps` (Δ_ε × 10⁶): exit 1, 1.
The code reproduces G's eigenvalues, ‖V‖‖V⁻¹‖ = 1.840 and the sups of `b5_labelflow_path_u0.00919681.json` to 0.5%.

## 6. Proposed edits (not made)

- J1_lemma §3: write ΔJ ≲ L_J|W|/z and G5 = κ_V L_J x_max τ (no u\*): 2.4×10⁻⁶ at 79.55. Update `j1_close.py` (G5) and the
  table of §6 (r_tot 0.413461).
- J1_lemma §4.3: G1 is a Cauchy bound, 7×10⁴ above the value (4.6×10⁻⁸).
