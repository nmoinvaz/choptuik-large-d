# Lemmas G and D of the weighted norm, redone line by line (#89)

Status words as in [AGENTS.md](../AGENTS.md). Numbers are *numerical evidence* (float64,
[far_weighted_quad.py](../solver/inner_conv/far_weighted_quad.py),
[data/far_weighted_quad.csv](../solver/inner_conv/data/far_weighted_quad.csv), `conv.py` states at ρ 0.04, J 90, M 13);
no certificate was run. Notation of [A_far_weighted.md](A_far_weighted.md).

## Verdict

**Lemma G is *proved* (section 1): the quadratic term holds in ‖·‖_\* as stated, K entering only on a product of two
perturbations. Lemma D is not right as written, since the largest column of Φ^abs in H is not an operator norm on H; it
is *proved* in a changed form (section 2), and Lemma E needs its d to be an operator norm, which is 0.552 on the
computed section (ℓ¹: 0.768) and is not bounded on the whole operator. The price of H is smaller than F1121 says, and
the test needs ‖X′F‖ of the centre below 6.0e-14 in ‖·‖_w at Z 0.7 (section 4); nothing of it was run on a whole
bound.** An independent review, [A_far_weighted_lemmas_review.md](A_far_weighted_lemmas_review.md), found no wrong step
in Lemma G, D1 or D2; its corrections of the numbers are made below.

- *The share of ω.* The norm ‖Y‖_w + \|ω\| gives \|v_ω\| ≤ S/K, not S. K Z̃₂ at S 0.01 is then 3.0e4 (J₀ 90) and 2.7e4
  (J₀ 45), where \|v_ω\| ≤ S would give 5.7e4 and 4.6e4 (sum norm 4.8e3). With R\* ≪ S, which is the case at the radius
  a certificate reaches, 7.5e3 and 6.7e3 (sum norm 1.2e3): 6.5 and 5.8 times, not 12.
- *No weight of 19 brings it under 2.0 times the sum norm.* The number the test uses is a†K Z̃₂ with a† = \|X′\|_w: 3.6
  (J₀ 90), 2.35 (J₀ 45) and at best 2.0 (Jp 20, Jm 90) times the sum norm's 2.0e11. K is 90 (J₀ 90) and 45 (J₀ 45), not
  2J₀; the products in the fields are odd × odd, even × even or even × odd, which gives K/√2 (63.4, 31.9) and 1.4 times
  off.
- *The residual is smaller in H.* ‖F(x̄)‖_w/‖F(x̄)‖₁ is 0.20 (J₀ 90) and 0.29 (J₀ 45) for the residual left by the cut
  in harmonics, 0.33 and 0.53 for a cut in powers at 20. With that the product Y₀ a† K Z̃₂ is 0.7 to 1.2 times the sum
  norm's (J₀ 90 and 45). (b), the block in the sum norm, gains nothing (section 3).
- *K sharp is not proved.* The proved constant is 2^s‖w⁻¹‖₂ (209 at J₀ 90); the sharp one is 89.96, reached at
  \|n\|₁ = 583 (45.17 at 291 for J₀ 45), and is 83.9, 88.4, 89.7, 89.9 for n ≤ 200, 300, 450, 600.

## 0. What every line uses

- **P1 product** (Lemma A): ‖fg‖_* ≤ ‖f‖_*‖g‖_*, and ‖1‖_* = K. The constant 1 is never a perturbation: exp(a) − 1 =
  Σ_{k≥1} a^k/k! has ‖·‖_* ≤ e^{‖a‖_*} − 1, and 1·v = v costs ‖v‖_*.
- **P2 centre multiplier** (Lemma B): ‖fg‖_w ≤ M_s(f; j)‖g‖_w for g on p ≥ j. A field is a *centre* when it is a finite
  array or a true field at x̄, and a *perturbation* when it depends on v; a true field is the array plus a perturbation
  of size K‖error‖_w. Apply P2 to the centre factor and P1 only to two perturbations.
- **P3 truncation:** (fg)_{≤N} = (f g_{≤N})_{≤N}, so ‖(fg)_N‖ ≤ M_s(f; 0)‖g_N‖, with f whole or cut at N (either is
  valid).
- **P4 diagonal operators:** A, 𝒟 and the symbols of ω have their ℓ¹ norms in any weight; B has 1/(r(1 − q)), since w
  falls under a shift down.
- **P5 u and ∫:** r → r sg₀ (the weight rises by at most (1 + 1/J₀)^s, at p = 0 only; the 1/p of ∫ is at most 1).
- **P6 radius:** ‖f‖_{w,t} (the coefficients times t^p) and M_s(f; j) at radius t ≤ 1 are at most the values at 1
  (maximum modulus in x), and by Minkowski ‖½∫F‖_{w,t} ≤ (r sg₀ t/2) ∫₀¹ ‖F‖_{w,σt} dσ.
- **P7 ω:** the unknown (Y, ω) has the norm ‖Y‖_w + \|ω\| = (‖Y‖_* + K\|ω\|)/K, the one the block of A_far_weighted.md
  section 8 uses (ω weighted 1). So \|v_ω\| ≤ S/K when ‖v_Y‖_* ≤ S. ω enters by diagonal symbols (a factor 1/(1 − x_ω),
  x_ω = \|v_ω\|/ω̲) and on the vectors cY, cZ, whose ‖·‖_w is at most M_s(c; 0)M_s(Y; 0) (apply the multiplier to the
  vector 1).

## 1. Lemma G (quadratic term): *proved*

| line (A_all_box_second.md) | property | change in H |
|---|---|---|
| L1 (1 − L)⁻¹, Lg = ½∫(E′g): ‖Lⁿ‖ ≤ aⁿ/n! | P6, P2, P1 | a = (r̃/2)(M_s(Ē; 0) + K‖E′ − Ē‖_w); e^a replaces e^{ρ(‖Ē‖ + ε_E)/2} |
| L1 ε_c = e^a((r̃/2)M_s(c̄)ε_E + ‖δ_c‖) | P2 (c̄ on a perturbation) | ‖c̄‖ → M_s(c̄ cut at N+1; 0) |
| L1 ε_Z = βM_s(Ȳ)ε_c + γ‖δ_Z‖ | P2, P4 | β, γ unchanged |
| L1 ε_P = (e r̃/2) ε_Z (2M_s(Z̄) + Kε_Z) | P2, P1 | K on ε_Z² only |
| L1 ε_E ≥ d[ε_P + ε₁r̃(ε_E M_s(P̄ − Ē) + Kε_E(ε_P + ε_E) + M_s(Ē)(ε_P + ε_E))] + κ‖δ_E‖ | P2, P1, P5 | K on ε_E(ε_P + ε_E) only |
| L1 iteration G^k(Ē), causality | P3 | none: ‖E − Ē‖_{w,N} ≤ ε_E for every N |
| L3 dP, dE, dc, dZ, dΦ and g < 1 | P2 (j = 0), P4, P5 | the near bound of Lemma C (`bound_C`, jh 0), ρ → r̃ |
| L3 direction ω (Lemma F) | P7 | β M(c)‖Y‖_w/ω̲ and α M(c)‖Z‖_w/ω̲ |
| L3a Π(fᵢ + Δᵢ) − Πfᵢ ≤ Π(‖fᵢ‖ + ‖Δᵢ‖) − Π‖fᵢ‖ | P1, P2 | ‖fᵢ‖ → M_s(fᵢ; j), ‖Δᵢ‖ → K‖Δᵢ‖_w |
| L9 c(x̄ + v) = c̄ e^a, a = ½∫ΔE | P5, P1 | c̄ costs M_s(c̄; 0); ‖e^a − 1‖_* ≤ e^{‖a‖_*} − 1 |
| L9 ΔP = ȲΔY + ΔY²/2 + (e/2)u(2Z̄ΔZ + ΔZ²) | P2, P1, P5 | y₀S + S²/2 + e r̃(Z₀ΔZ + ΔZ²/2) |
| L9 ΔE (the three terms of E(P − E)) | P2, P1 | (P₀ + E₀) and E₀ centre, ΔE(ΔP + ΔE) perturbation |
| L9 ΔZ = B[c̄((e^a − 1)Ȳ + e^a v)] + (B_ω − B_ω̄)(c̄Ȳ) | P2, P4, P7 | c̄ e^a v = c̄(v + (e^a − 1)v); vector term c₀y₀(S/ω̲), factors 1/(1 − S/(Kω̲)) |
| L9 g(S) = α₀[c₀(e^x(Z₀ + ΔZ) − Z₀ + Z₀S/ω̲)/(1 − x_ω) + c₀Z₀] | P2, P4, P7 | x = r̃ΔE/2 |
| L9 Cauchy: Z₂\* = a†·2(g(S) − g(0) − g′(0)S)/(S − R\*)² | analytic majorant | in ‖·‖_\*, so Z₂ in ‖·‖_w is K Z₂\*; R = K r |

*Proof.* Each row is the ℓ¹ line with the property named; the ℓ¹ proof uses only an algebra norm (P1, P2 for ‖fg‖ ≤
‖f‖‖g‖), bounded A, B, 𝒟, u, ∫ (P4, P5) and nonnegative majorants of the series in v (the relations of section 9 hold
coefficient by coefficient; the smallest nonnegative solution is unique as b₁r̃(P₀ + 2E₀ + ...) < 1). For L1, P6 gives
‖Lg‖_{w,t} ≤ a t ∫₀¹‖g‖_{w,σt}dσ, so ‖Lⁿg‖_{w,t} ≤ (aⁿ/n!)tⁿ‖g‖_{w,1}. For L9 the Taylor coefficients of the increments
are k-linear maps with norms majorized by the coefficients of the system, so no polarization constant enters, and k(k −
1)R\*^{k−2}(S − R\*)² ≤ 2S^k. No line divides by c: the divisions are Neumann series of operators of norm below 1 (1/(1
− L), 1/(1 − g), 1/(1 − x_ω)). Reality (Y(p, μ) → conj Y(p, −μ)) is an isometry of H since w depends on \|μ\|, and the
gauge row is unchanged. ∎

Two choices set the constants: (i) \|v_ω\| ≤ S/K by P7 (`z2_forecast` takes it as `Kw`), since S in its place puts the
second-order ω terms (S/ω̲)² a factor K too high (K Z̃₂ 5.7e4 against 3.0e4 at J₀ 90, 4.6e4 against 2.7e4 at J₀ 45);
(ii) K Z̃₂ there is at S = 0.01 with R\* = S/2, which costs a factor 4 (ℓ¹ pays it too). *Controls* (`check`, exit 0):
each line at an adversarial pair or a point at (0, 0) where it is tight, and at the stored centre cut to 3 powers and 3
harmonics and a random one: `--mutate=K` (K left out of a product), `one` (|1|_\* = 1), `sg` (no (1 + 1/J₀)^s), `lemma9`
(S = r instead of K r) each exit 1.

## 2. Lemma D (harmonic cuts): changed form *proved*; Lemma E's d

*What fails.* Section 4 of A_far_weighted.md bounds a far-harmonic column by ‖Φ^abs‖_w "since the norm is a lattice
norm". Φ^abs does dominate dΦ entry by entry in every row, but the ‖·‖_w of a column is not the operator norm on H:
convolution by 1/n on n taps has column norm n^{-1/2} (0.316 at n = 10) and operator norm 1 (0.990), and on the computed
section of the far operator the largest column in H is 0.412 where the operator norm is 0.552 (`dsec`). In ℓ¹ the column
sum is the operator norm.

- **D1 (block rows, strip).** Put ĥ = e^{−σμ}h. Multiplication by f becomes multiplication by f_σ(m) = f(m)e^{−σm_μ} =
  f(x, θ − iσ), the weight w (in |μ|) is untouched, and A, B, 𝒟 are diagonal. So Lemma C with j = 0 and the
  strip-shifted centre (`bound_C`, jh 0, σ) gives ‖dΦh‖_{w,σ} ≤ Op_σ‖h‖_{w,σ}. For h on μ > ν₁ the norm is at most
  e^{−σ(ν₁+1)}‖h‖_w, and a row with |μ| ≤ M has ‖g‖_w ≤ e^{σM}‖g‖_{w,σ}. Hence ‖P_B dΦ h‖_w ≤ Op_σ e^{−σ(ν₁+1−M)}‖h‖_w
  for every σ with Op_σ finite, and √2 times that for h on both signs (the ℓ¹ sum of two parts against the ℓ² norm).
  *Proved.* Leaving the strip shift out of M_s is wrong: with Op₀ at σ 3 the bound is 1e-9 against a measured 1.8e-3
  (`--mutate=strip`).
- **D2 (the other rows of the columns p ≤ J+1, \|ν\| > ν₁).** Φ^abs(p′; p, s) is the recursion with centre arrays in
  absolute value and the symbols bounded at \|μ\| ≥ max(0, ν₁+1−\|s\|), s the shift from the input. It dominates
  \|dΦ_{(p,ν+s),(p′,ν)}\| for every ν > ν₁ (induction on the power; `check`: worst excess 3e-15, 0.11 with the majorant
  halved), so the matrix is dominated by a convolution in the harmonic. The weighted Schur test then gives ‖·‖_w ≤
  √(CR), C and R the column and row sums of Φ^abs(p′; p, s)(1 + (\|p−p′\| + \|s\|)/(J₀+ν₁))^s (the input has \|n\|₁ ≥
  ν₁). The row sums need every input power p′ ≤ J+1, which the ℓ¹ program runs already. *Proved.* At D 100 (M 13 centre,
  J₀ 90 and 45): √(CR) = 0.216 and 0.218 for ν₁ 91, 0.72 and 0.74 for ν₁ 27 (ℓ¹ column sum 0.212 and 0.69). These sums
  stop at output power 100. With `--N=130` the four are 0.2168, 0.2187, 0.7228 and 0.7409, up to 0.4% higher, and the
  first two are then the certified values of [A_far_weighted_cert.md](A_far_weighted_cert.md). The sup norm of the
  centre is lost (T(\|f\|) = ‖f‖₁): harmless at p ≤ J+1.
- **D3 (tails), D4 (centre cut).** Harmonics above L and powers above J_w: Lemma 3 of section 1 with the dropped terms
  as sources, ‖·‖ at radius ρ′ as in Lemma 6; the slaved fields' errors: Lemma 3a with K‖Δ‖_w. *Proved.*
- **E′ (the rest to the rest), *proved* as a reduction.** Lemma E's d is an operator norm on H of T_FF = (1 − P)dΦ on
  the columns outside the block, whose input regions are the computed neighbors N, the far harmonics Q (D2) and the high
  powers (Lemma C). Images of different regions need not be orthogonal, so d ≤ √(Στ_j²) is all that holds in general;
  the matrix of region norms is better. On the computed section (D 100, 2128 columns, J₀ 90 and J₀ 45): d = 0.552 and
  0.550, N alone 0.518, high powers 0.551 (Lemma C measured), against √(Στ²) = 0.756 and the ℓ¹ largest column 0.768.
  The section holds harmonics to 27 at p ≤ 91 and to 13 above. On the whole operator the rule gives, with D2 above ν₁
  and Lemma C's 0.611 for every high power, d ≤ √(0.518² + 0.72² + 0.611²) = 1.08 for ν₁ 27, which is of no use, and
  0.83 for ν₁ 91. Then b c < (1−a)(1−d) is a condition on b: b = 173 at M 13 (A_far_weighted.md section 8) fails it, so
  the block needs more harmonics (Lm near 72 by the cut model there).

## 3. The price (D 100, r 0.04, J 90, s 2; `data/far_weighted_quad.csv`)

Z̃₂ is at S → 0 (R\* ≪ S); a† = ‖X′‖_w of the block (1275 unknowns, cond about 8e8); net = a† K Z̃₂, its ratio is to the
sum norm's 2.03e11; K is the sup over n ≤ 3J₀ + 40; over all n it is 89.96 (J₀ 90) and 45.17 (J₀ 45), which raises K Z̃₂
by 1.6 and 1.0%. The block's a† is in ℓ² on the real coordinates of μ > 0 with ω weighted 1, and K Z̃₂ in ‖Y‖_w + \|ω\|:
in one norm the product is up to 1.22 times larger.

| choice | K, n ≤ 3J₀ + 40 | K Z̃₂ (S 0.01) | K Z̃₂ (S → 0) | far D 100 / D 60 | a† | net (ratio) |
|---|---|---|---|---|---|---|
| sum norm ℓ¹ | 1 | 4.8e3 | 1.16e3 | 0.919 / 1.300 | 1.75e8 | 2.03e11 (1) |
| H, J₀ 90 (A_far_weighted.md) | 88.6 | 3.04e4 | 7.54e3 | 0.611 / 0.886 | 9.75e7 | 7.35e11 (3.6) |
| H, J₀ 45 | 44.7 | 2.73e4 | 6.73e3 | 0.618 / 0.896 | 7.08e7 | 4.76e11 (2.35) |
| H, J₀ 45, s 3 | 28.5 | 3.56e4 | 8.72e3 | 0.634 / 0.917 | 4.98e7 | 4.35e11 (2.14) |
| H, Jp 30, Jm 90 | 51.6 | 3.17e4 | 7.81e3 | 0.612 / 0.886 | 5.41e7 | 4.22e11 (2.08) |
| H, Jp 20, Jm 90 (best) | 42.4 | 4.29e4 | 1.05e4 | 0.612 / 0.886 | 3.88e7 | 4.08e11 (2.01) |
| H, Jp 20, Jm 90, K/√2 (parity) | 30.0 | 3.0e4 | 7.4e3 | 0.612 / 0.886 | 3.88e7 | 2.9e11 (1.42) |

Other rows (J₀ 20: 3.8; (1 + p/45)^s e^{0.02\|μ\|}: 6.4; σ 0.05 and 0.1; J₀ 180; anisotropic) are in the CSV, none below
2.0. With Y₀ in H 0.2 to 0.5 of Y₀ in ℓ¹ the product with Y₀ is 0.7 to 1.2 times the sum norm's (J₀ 90 and 45; the ratio
is not computed for the other weights). *Why no weight wins:* K ≈ J₀ and Z̃₂ rises as K falls, since the centre's
commutator ε_s(f; 0) grows with 1/J₀ (the fields have mean p 1 to 2 and \|μ\| 2, but T(Z) 44 and 7.4 for Y), and a†
falls only as the weight tilts toward the near-null directions of the block. *(b) the block in ℓ¹_w, only the far space
in H* (`z2_mixed`, a pair (ℓ¹_w, H) per field: products ℓ¹_w × ℓ¹_w and ℓ¹_w × H cost 1, H × H costs K, a centre costs
‖f‖_{1,w} on the first and M_s on the second): the block channel alone is 2.27e3 (1.9 times the sum norm, since
‖f‖_{1,w} ≥ ‖f‖₁). With the far part ρ = 0.1 of the block part, and 36 = √1274 for a block row of an H vector, 3.95e3
(J₀ 90), 7.4e3 (J₀ 45), against 7.5e3 and 6.7e3 pure H, and a† in ℓ¹ is 1.8 to 2.5 times that in H (ℓ¹_w is not
smaller): no gain. At conversion 1 (a block in ℓ² with products costing K_B) 1.9e3, but then B × B costs K_B ≈ 0.66K.

## 4. The test, and how accurate the centre must be

K Y₀ + (Z − 1)R + Z̃₂R²/2 < 0 with R = K r has a root iff Y₀ < (1 − Z)²/(2 a† K Z̃₂). Here Y₀ ≥ ‖X′F‖_w, the defect
after the approximate inverse (Lemma 2 of A_all.md), not ‖F‖, and a† K Z̃₂ is taken at S → 0. In Lemma E's mixed norm
the right side has a further factor 1/G(λ)², left out below ([A_far_d100.md](A_far_d100.md)). With the rows above
(the column with K/√2 rests on the parity argument, which is not proved; with the proved K of 209 the J₀ 90 column is
2.3 times smaller, 2.6e-14 at Z 0.7):

| Z | J₀ 90 | J₀ 45 | Jp 20, Jm 90 | with K/√2 | sum norm (in ‖·‖₁) |
|---|---|---|---|---|---|
| 0.6 | 1.1e-13 | 1.7e-13 | 2.0e-13 | 2.8e-13 | 3.9e-13 |
| 0.7 | 6.1e-14 | 9.5e-14 | 1.1e-13 | 1.6e-13 | 2.2e-13 |
| 0.8 | 2.7e-14 | 4.2e-14 | 4.9e-14 | 6.9e-14 | 9.9e-14 |

So ‖X′F‖_w of the centre must be about 1e-13 (Z 0.7): the order of the Y₀ 8e-13 (ℓ¹) of A_all_box_second.md at D ≥ 279,
not of a float64 centre (A_far_inverse.md reaches R 1.5e-3 at D 60 with one). It takes a dyadic centre with exact
defects (A_all_box_second.md section 6), more harmonics than the M 33 centre (err 1.9e-2) and Lm near 72. Z is not
formed: Lemma E's b is not bounded at M 13. *Not done:* the tails of D2's sums at D 100, which are float64 over 100
powers and shifts (needs the ℓ¹ program's recursion; the interval version is done for ν₁ 91 and 147 in
[A_far_weighted_cert.md](A_far_weighted_cert.md), D2 0.217 and 0.097 at J₀ 90), the far-harmonic block Q's τ_Q (small by
the symbol, not computed).
