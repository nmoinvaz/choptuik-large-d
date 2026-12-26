# Review of Lemmas G and D of the weighted norm (#89, P12)

Under review: [A_far_weighted_lemmas.md](A_far_weighted_lemmas.md) and [A_far_weighted.md](A_far_weighted.md) at
8266d3e7e, with `far_weighted.py` and `far_weighted_quad.py`. My program is
[far_weighted_review.py](../solver/inner_conv/far_weighted_review.py): it imports nothing from those two files, writes
the equations of A_all_box_second.md section 1 again, and reads only the state of `conv.py` (the first solution, D 100,
M 13, J 90, made on this machine, Δ 1.7450264854). Status words as in [AGENTS.md](../AGENTS.md); every number is
*numerical evidence* (float64) unless it says *proved*.

## Verdict

**The run at D = 100 may use Lemma G as written, with K = 89.96 (J₀ 90) and 45.17 (J₀ 45). It may use the changed form
of Lemma D (D1, D2) as a reduction, but not the numbers that section 2 draws from it for Lemma E.** I found no wrong
line in the table of section 1 and no wrong step in D1 or D2. I found one wrong step in the last paragraph of section 2
and four gaps.

| # | rank | where | what | correct line | number moves |
|---|---|---|---|---|---|
| 1 | wrong step | lemmas 2, E′ | "d ≤ 0.91, or 0.95 with Lemma C's 0.611" does not follow from d ≤ √(Στⱼ²) | with N 0.518, Q 0.7213, C 0.611: d ≤ 1.078 (ν₁ 27); 0.830 (ν₁ 91) | d larger; ν₁ 27 gives d > 1 |
| 2 | gap | lemmas verdict, 2 | 0.552 is the norm of a finite section (2128 columns), quoted as "d"; Lemma E needs the whole operator | say "on the section"; the proved d is the rule's value in 1 | none by itself |
| 3 | gap | A_far_weighted 7, lemmas P7 | the norm of (Y, ω) in P7 is ‖Y‖_w + \|ω\|; the block (`block_report`) is ℓ² on real coordinates of μ > 0 (‖Y‖_w/√2) with ω weighted 1 | take a† and Z in the P7 norm, or Z̃₂ in the block's | a†K Z̃₂ up to ×1.22 |
| 4 | gap | lemmas 2 D2, D3 | *proved* is the reduction. The sums 0.216, 0.72 are float64 over N 100 powers, \|s\| ≤ 100, centre harmonics 40; the tails are asserted. Section 4 says the sums are "not done" while section 2 and the CSV report them | state which part is computed | none |
| 5 | gap | lemmas verdict, 4 | "below 1.6e-13 at Z 0.7" is the K/√2 column: it rests on the unproved sharp K and on the parity argument | J₀ 90: 6.0e-14 (sharp K 89.96); 2.6e-14 (proved K 209) | threshold 2.6 to 6 times lower |
| 6 | wording | lemmas 3, A_far_weighted 1 | the table's K is the sup over n ≤ 3J₀ + 40 (88.55, 44.72). The sup over all n is 89.96 at \|n\|₁ = 583 (J₀ 90) and 45.17 at 291 (J₀ 45), not "n ≈ 4J₀" | use 89.96 and 45.17 | K Z̃₂ +1.6%, +1.0% |
| 7 | wording | lemmas 1, L9 | "c̄ costs M_s(c̄; 0)" is the true field at x̄ in the majorant: array plus K·(error of Lemma 1) | add the term | none in float64 |

**Findings 1, 2, 4, 5 and 6 are corrected in the note since, and 3 is stated there** (not by the reviewer).

## P1 to P7 (each proved again, then tried)

- **P1.** |(fg)(n)|w(n) ≤ [w(n)²Σₘ w(m)⁻²w(n−m)⁻²]^{1/2}(Σₘ|fw|²(m)|gw|²(n−m))^{1/2}; sum the squares over n. K² is the
  sup over n of the bracket, over p ≥ 0 and μ ∈ ℤ, with m and n − m both in the index set: the K of the note. *Proved.*
  The sharp K by my sum (p ≤ 900, \|μ\| ≤ 900, μₘ to 2500): 89.958 at (348, 235) and 45.166 at (173, 118); the sup falls
  to 86.4 past \|n\|₁ 1200, toward √2‖w⁻¹‖₂ ≈ 73.9. The note's 89.8934 is my value with its square cut (the CSV row,
  reproduced). Pairs: random ratios 0.97 (J₀ 90), 0.89 (J₀ 45); alternating maximum 8.37, 7.83 and 2.80 (J₀ 3), against
  K of each section's reach 29.3, 22.9 and 3.47. No violation. K is not tight on a small section; at J₀ 3 the pair
  reaches 81% of it.
- **P2.** Unweighted, multiplication by f on the Hardy space has norm ≤ T(f). W C_f W⁻¹ − C_f has entries
  \|f(m)\|\|w(n)/w(n′) − 1\| ≤ \|f(m)\|((1 + \|m\|₁/(J₀+j))^s − 1), because \|n′\|₁ ≥ j and Bernoulli for the fall.
  Young gives ε_s. *Proved for every g on p ≥ j*, not for sections. A single mode (m) makes it tight: section norm
  7.1111 against M_s 7.1418 (J₀ 3), the gap being T's grid margin; with ε left out the check fails (`--mutate=eps`).
- **P3.** Truncation in the power: (fgh)_{≤N} = (f g_{≤N} h_{≤N})_{≤N} for any number of factors, since every factor has
  p ≥ 0. A truncation in μ does not commute; the note does not use one. *Proved*, checked at three factors.
- **P4, P5.** Diagonal operators keep their sup norm. B lowers the power and w(p) ≤ w(p+1), so \|B\|_w ≤ 1/r also at p =
  0 (checked, J₀ 90 and 3). u raises the weight by ≤ (1 + 1/(J₀+p+\|μ\|))^s, which is (1 + 1/J₀)^s only at (p, μ) = (0,
  0) (attained: 1.022346). The 1/p of ∫ is ≤ 1. *Proved.*
- **P6.** T and ε at radius t ≤ 1 are at most their values at 1 (maximum modulus in x). *Proved.*
- **P7.** \|v_ω\| ≤ S/K when ‖v_Y‖_* ≤ S holds for the norm ‖Y‖_w + \|ω\|. The block does not use that norm (finding 3).

## Lemma G: *proved*, line by line

I derived the majorant in |·|_* from the table and then read the code. Rule: a centre acts on a vector as a multiplier
(M_s); two perturbations multiply in |·|_*, which is submultiplicative; K appears only as |1|_* = K and in the w-lines
of L1, L3a.

- L1 (the ε system): ΔE(P̄ − Ē) is centre × perturbation, ΔE(ΔP − ΔE) is two perturbations (K), Ē(ΔP − ΔE) is centre ×
  perturbation. Expanding E′(P′ − E′) − Ē(P̄ − Ē) gives exactly the three terms of the table. ε_c, ε_Z, ε_P likewise. In
  (1 − L)⁻¹ the factor is a = (r̃/2)(M_s(Ē; 0) + Kε_E); P6 and Minkowski give ‖Lⁿ‖ ≤ aⁿ/n!. No centre is a perturbation
  and no pair lost K.
- L3, L3a: every field acts on a vector of norm ‖h‖_w = 1, so a centre costs M_s and a difference Δᵢ costs K‖Δᵢ‖_w.
  Right.
- L9: c(x̄ + v) = c(x̄)eᵃ; ‖eᵃ − 1‖_* ≤ e^{‖a‖_*} − 1; c̄eᵃv = c̄(v + (eᵃ − 1)v). The ω terms: (A_ω − A_ω̄)X has the
  factor x_ω/(1 − x_ω) on ‖X‖_* = K‖X‖_w, and x_ω = S/(Kω̲): the K cancels in c₀Z₀S/ω̲, as the code has it. Cauchy with
  g′(0)S removed is valid: k(k−1)x^{k−2}(S − x)² ≤ 2S^k.
- *Checked on exact small problems* (`lemma9`; stored centre cut to 3 powers and 3 harmonics; the top singular direction
  of the linearization, 60 random directions, both signs of v_ω): increment / majorant 0.071 (J₀ 90), 0.197 (J₀ 15,
  centre ×0.25), second order (even part) 0.031 (J₀ 15) and 0.090 (J₀ 3, where pairs reach 0.995 of K 3.47). **The check
  is loose:** with the majorant divided by 8 it fails (exit 1), but with K left out of ΔY² (`K2`) or the first-order ω
  term dropped (`om`) it still passes (exit 0). It cannot see a lost K on a pair; that claim rests on the derivation
  above.

## Lemma D: changed form *proved* as a reduction

My own proof first. Let Eσ be the multiplication by e^{−σμ}. It commutes with A, B, 𝒟, ∫, u and turns multiplication by
f into multiplication by f(m)e^{−σm_μ}, so Lemma C with j = 0 on the shifted arrays bounds Eσ dΦ Eσ⁻¹; on h supported on
μ > ν₁ the factor is e^{−σ(ν₁+1)}, on block rows e^{σM}: D1, and √2 for both signs of h. Matches the note. For the other
rows: entry (p, ν+s; p′, ν) of dΦ is dominated by Φ^abs(p; p′, s), for every ν > ν₁, because every symbol is met at the
current shift s' of the array it multiplies, \|μ\| ≥ ν − \|s'\| > ν₁ − \|s'\|. W T W⁻¹ is dominated by Φ^abs(p; p′, s)(1
+ (\|p−p′\| + \|s\|)/(J₀+ν₁))^s, and the Schur test gives √(CR) on the whole of ℓ², if C, R are the sums over all p, p′,
s. **Both signs of the input need no √2:** the abs arrays are symmetric (SȲ = Ȳ), so Φ^abs(p; p′, s) = Φ^abs(p; p′, −s)
and the rows of the two signs are disjoint ranges of s (checked: asymmetry 4e-15). The note's √(CR) is right.

- **Whole operator or a section?** The Schur test is on the whole infinite matrix, *if* C and R are sums over all
  outputs p and all s. The numbers are sums to p < 100, \|s\| ≤ 100 with centre harmonics to 40. What lies outside is
  D3, not computed in H (finding 4).
- **Is 0.552 what Lemma E needs? No.** It is the norm of 2128 computed columns. Lemma E needs T_FF on every column
  outside the block. The proved route is d ≤ √(N² + Q² + C²) with N 0.518 (computed neighbors), Q (D2), C 0.611 (Lemma
  C, all high powers, all harmonics): 1.078 at ν₁ 27, 0.830 at ν₁ 91 (Q 0.216). In ℓ¹ the same d is the largest column,
  0.919 (Lemma 7), so for d the weight gains only at ν₁ ≈ 91. A matrix of region norms would do better; it is not
  computed.
- **Proved:** D1, the D2 reduction, the √2 and the Schur step, the E′ reduction d ≤ √Στ². **Computed only:** every
  number: Op_σ, Φ^abs sums, N, 0.552, 0.611, and the infinite tails.

## Section 4

K Y₀ + (Z − 1)R + a†Z̃₂R²/2 < 0 has a root iff (1 − Z)² > 2a†K Z̃₂ Y₀; at the smaller root Z + a†Z̃₂R < 1 iff the same.
Thresholds (1 − Z)²/(2a†KZ̃₂) at Z 0.7 from my `price` (a† from the CSV, K Z̃₂ by my own majorant):

| K | J₀ 90 | J₀ 45 |
|---|---|---|
| 88.55 / 44.72 (the table) | 6.13e-14 | 9.45e-14 |
| 89.96 / 45.17 (the sup) | 6.03e-14 | 9.36e-14 |
| 209.0 / 105.1 (proved) | 2.61e-14 | 4.06e-14 |

## Numbers by my own program (`far_weighted_review.py`)

| row of far_weighted_quad.csv | CSV | mine | command |
|---|---|---|---|
| K_sharp_nmax600, J₀ 90 | 89.8934 | 89.8934 (89.9581 without the cut in μₘ) | `rows` |
| price K_Z2tilde_rad0.01 / rad0, J₀ 90 | 30448.5 / 7537.39 | 30448.5 / 7537.4 | `price --state=S` |
| price far_bound, J₀ 90 | 0.611365 | 0.611365 | `far --state=S` |
| phiabs C, R, √CR, ν₁ 27, J₀ 90 | 0.719574, 0.723079, 0.721325 | 0.719574, 0.723079, 0.721325 | `rows --state=S` |
| the same, J₀ 45; and ν₁ 91, J₀ 90 (√CR) | 0.739315; 0.216008 | 0.739315; 0.216008 | `rows --state=S` |

Shared with the author: the equations (mine equal `low_symbol.phi` to 1e-15), the majorant of L9 as the table gives it,
the state's solution. Not shared: the code. `sect` (552 columns, p′ ≤ 91, ν 29 to 33, both signs, rows to p 100):
singular value 0.3940 (J₀ 90), 0.3932 (J₀ 45), against √(CR) 0.7213, 0.7393 (bound / measured 1.83, 1.88); the largest
column is 0.3116, 21% below the singular value, so a column norm is no bound. D1 (strip, J₀ 90, cut centre): measured
1.79e-3 (the note's 1.8e-3), all bounds above it; without the strip shift the bound is 1.2e-9 at σ 3 and fails.

## Planted faults (`far_weighted_review.py check --state=S --mutate=NAME`)

No mutation: exit 0. Each of these exits 1: `K` (K = 1 in the product test), `eps` (no commutator term in M_s), `sg` (no
weight gain of u), `schur` (kernel halved), `col` (a column norm in place of √(CR)), `sym` (kernel not symmetric in the
shift), `eq` (equations without e), `strip` (no strip shift in Op_σ); `lemma9 --mutate=eighth9` exits 1. `K2` and `om`
exit 0 (above).

## Forecast, scored

I expected the error in the Schur step of D2 (the step is right; its numbers are a section) and in the K constants
(finding 6, small). I missed findings 1 and 3.

## Proposed diffs

```diff
-adding D2's ν > 27 gives d ≤ √(0.552² + 0.72²) = 0.91, or 0.95 with Lemma C's 0.611 for the high powers.
+adding D2's ν > 27, with Lemma C's 0.611 for every high power: d ≤ √(0.518² + 0.72² + 0.611²) = 1.08 (ν₁ 27), 0.83 (ν₁ 91).
-the centre's defect below 1.6e-13 in ‖·‖_w at Z 0.7 (section 4)
+the centre's defect below 6.0e-14 (J₀ 90, K 89.96) at Z 0.7; 2.6e-14 with the proved K = 209; 1.6e-13 only with the parity K/√2
-*Not done:* Φ^abs and the Schur sums at D 100 (needs the ℓ¹ program's recursion)
+*Not done:* Φ^abs with t-polynomial arrays and rounding, the tails of D2, the far-harmonic block Q's τ_Q
```
