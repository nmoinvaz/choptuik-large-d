# Review of the closing test and the defect bound at D 100 (#89)

Status words as in [AGENTS.md](../AGENTS.md). Reviewed:
[far_weighted_block_join.py](../solver/inner_conv/far_weighted_block_join.py),
[far_weighted_defect.py](../solver/inner_conv/far_weighted_defect.py), section 1 of [A_far_d100.md](A_far_d100.md),
section 7 of [A_far_weighted_block.md](A_far_weighted_block.md). Own code:
[review_block_join.py](../solver/inner_conv/review_block_join.py), no import of the two files (far_weighted_block.py
gives the section dΦ, far_weighted_cert.py the fields). The test was derived before the code was opened. Numbers:
*numerical evidence*.

## Verdict

**Yes, under the conditions of section 1: if `join` prints CLOSES for true upper bounds of a, b, c, d, a†, bQ, D2, dH,
K Z̃₂, |X′PF| and ‖(1 − P)F‖_w, all for the one X′ of the block program, then F has exactly one zero in
|x − x₀|_* ≤ 2R/(1 − Z), and it is real.** The form of the test is right in every factor: G², one G per factor of the
quadratic term, a† and not λ, R with both parts, λ chosen with R, K Z̃₂ on a ball that holds the ball of Lemma 2. My
first draft of G was wrong and the author's is right (section 2). One wrong line of code (finding 1, no effect). My F,
X′PF and ‖(1 − P)F‖_w agree with the author's at both centers; the author's `bound` was not run to its end here.

## 1. The test, derived first (derivation.md of the session, before the code)

Space H × ω, ‖Y‖_w the weighted ℓ² of all coefficients (both signs of μ). Block B = {p ≤ J, |μ| ≤ M} and ω;
|x|_* = max(|x_B|, λ‖x_F‖_w), |x_B|² = ‖Y_B‖_w² + ω² (complex ℓ², ω weight 1, the pin row weight 1). The programs compute
exactly these norms for a, b, c, d, a†.

| quantity | definition (mine) | author's |
|---|---|---|
| Z | max(a + b/λ, λc + d), exact for T ≥ 0 at \|x_B\| = 1, ‖x_F‖ = 1/λ | same |
| R | max(\|X′PF\|, λ‖(1 − P)F‖_w), the second over every row outside B, the whole tail | same |
| C | max(a†, λ)‖Φ″(h, k)‖_w, ‖Φ″‖_w ≤ K Z̃₂ N_Q(h) N_Q(k), N_Q = ‖Y‖_w + \|ω\| ≤ G\|·\|_* | a† K Z̃₂ G² |
| closes | R + (Z − 1)r + Cr²/2 ≤ 0 and Z + Cr < 1: 2RC < (1 − Z)², r = 2R/(1 − Z) | same |

The pin row of F″ is zero, so the quadratic part reaches ω only through X′ (a† holds its ω row). The rest part costs
λ‖(1 − P)Φ″‖ ≤ λ‖Φ″‖ and max(a†, λ) = a†, since a† = 8.90×10⁷ (my SVD) and λ ≤ 20 (the program asserts it). X′ is
block diagonal, so R needs both parts. The pin and ω have weight 1 in a, b (ω row of X′), c (ω column), a† and R.


## 2. G, *proved*, and 3. the radius

N_Q = √(‖Y_B‖² + ‖Y_F‖²) + \|ω\|: Y_B and Y_F are disjoint coefficients of one ℓ² norm (my draft added them: wrong).
With y = ‖Y_B‖, \|ω\| = √(1 − y²), ‖Y_F‖ = t = 1/λ: f = √(y² + t²) + √(1 − y²), f′ = y(1/√(y² + t²) − 1/√(1 − y²)). For
t ≥ 1 f falls, max f(0) = 1 + t; for t < 1 the maximum is at y² = (1 − t²)/2, f = √(2(1 + t²)). So G² = (1 + 1/λ)² (λ ≤
1), 2(1 + 1/λ²) above, attained: G² is exact, one G per argument. `check` agrees with a brute-force maximum to 10⁻⁸ at
seven λ. The ball |v|_* ≤ r has N_Q ≤ G r, so ‖v_Y‖_* ≤ K G r and K\|v_ω\| ≤ K G r: inside the majorant's set for every
S > K G r, and `join` passes K G r. The bound 2(g(S) − g(0) − g′(0)S)/(S − K G r)² is Σ g_k k(k − 1)R^(k−2) with k(k −
1)t^(k−2)(1 − t)² ≤ 2 (max 2.0 for k ≤ 1000, in `check`): it bounds Φ″ on the whole ball, not only at x₀ (the S → 0
value 6900.7). At s ≈ 10⁻¹⁴ the factor is 1 + 10⁻⁹. That the majorant bounds the k-linear forms is Lemma G, not
re-derived.

## 4. `bound` (A_far_weighted_block.md section 7)

(a) Rows. With N = J + 1: a_p = rE_{p−1}/2p, so c_p needs E_{≤p−1}; W_p = (cY)_p; Z_{p−1} needs W_p; P_p needs Y²_p and
Z²_{p−1}; E_p needs P_p and E_{≤p−1}; Y_{J+1} = 0. Y, c, W, E, P are right to row J + 1 and Z to row J. **Z_{J+1} and
(cZ)_{J+1} are wrong (W_{J+2} cut) and unused**: F_p = A_e(cZ)_p − Y_p reads Z_{≤p}. With N = J (mutation `power`) Z_J
and row J of F are wrong. My marching to power 91 and to 200 gives rows 0..90 of F equal bit for bit, and the
enclosure's arrays equal mine to 3×10⁻²⁰ (E; c 5×10⁻²³, Z 3×10⁻²¹, P 3×10⁻²³; harmonics to 130). (b) A product's row k
reads rows ≤ k, a shift up pushes row N out and nothing reads it, and the enclosure is the fixed point of the truncated
map, whose rows ≤ J are the true ones (Z_N is the only wrong row and feeds no other computed row); its contraction
constants are at most those of the full map. *Proved* by this dependency argument, tested in (a). (c) |X′PF| ≤ (1 +
a)/(1 − a″)|X″PF|: X′ = (1 − E′)A⁻¹, A⁻¹ = (1 − E″)⁻¹X″, |E′| ≤ a, |E″| ≤ a″ < 1. *Proved*; 600 random pairs, largest
ratio of the two sides 0.88; `--mutate=cwrong` ((1 − a)/(1 + a″)) exits 1. (d) fl(I − X″A) is within γ_{n+1}(|X″||A| +
I) of exact and the program takes 4γ_{n+8}: valid; so for the matvec and the row errors dF. The section error (Lemma R,
reviewed elsewhere) uses the iteration at 2 where the join computes 1.986: valid, 0.7 % room, not asserted (finding 3).
**κ, the weight of the remainder of cZ, is computed from `fc.Wt` as `load_fields` left it (X 1.02, SG 0.2), but the
remainder is in the norm X 1.0, SG 0.02 of `rows_in_balls`: κ 0.846 for 3.964 (finding 1).** `review_block_join.py kap`
exits 1. (e) The block program's X′ is inv(`W.Mx`) of its own section and a = |W(1 − X′Mx)W⁻¹| + a†E_bb ≥ |1 − X′A|: (c)
needs only that bound and the same order of unknowns, which `Whole.block` fixes. `join` asserts a ≤ a1 = 0.02.

## 5. F and X′PF by my own route

F = A_e(cZ) − Y by exact integer marching row by row (`defect`: 192 bits, harmonics to 200 or 220, no iteration); the
block Mx from far_weighted_block.section, my own assembly and a weighted LU solve (`xf`). F solves the equations: ‖F‖_w
5.5×10⁻¹⁶ over 30 rows, 3.3×10⁻⁴ with the e₁ term dropped (`noinner`). Planted step (`newton`, J 12, M 9, d 2.7×10⁻¹¹):
X′(F(x₀ + d) − F(x₀)) = −d to 6.9×10⁻¹¹; `plain`, `sign`, `omega` give 2.9, 2.0, 0.18 (exit 1).

| center, J₀ 90 | ‖F‖_w | \|X′PF\| mine | author | ‖(1 − P)F‖_w mine | author |
|---|---|---|---|---|---|
| c90_73r (refined) | 6.4768×10⁻¹⁶ | 1.7900×10⁻¹⁶ (Y 1.437, ω 1.068) | 1.8×10⁻¹⁶ | 3.4292×10⁻¹⁶ | 3.4×10⁻¹⁶ |
| c90_73 | 1.5471×10⁻¹⁵ | 4.6354×10⁻¹³ (Y 3.448, ω 3.099) | 4.6×10⁻¹³ | 3.4294×10⁻¹⁶ | 3.4×10⁻¹⁶ |

Rows above power 90 add 5×10⁻²¹. J₀ 45 agrees too (1.85×10⁻¹⁶, 4.80×10⁻¹³). The refined file has Re Y₀,₁ ≠ 0: its pin
residual 3.6×10⁻²⁵ is set to 0 by `bound`; X′ answers a unit pin residual with 0.91 (finding 3). **`bound` was not run
to its end**: it started at the refined center and the sprite restarted; its first stage alone took 25 min under load.
It had printed the remainder of cZ, 4.64×10⁻³³. Effect of finding 1 from that: the term is a†·α·κ·rem (a† 8.9×10⁷, α
0.2703): 9.4×10⁻²⁶ as coded, 4.4×10⁻²⁵ with κ 3.964, against |X″PF| 1.79×10⁻¹⁶. R moves by 2×10⁻⁹ of itself and the
margins of section 6 do not change in the digits shown (computed from that line, not a rerun; earlier center not run).

## 6. The closing test, own code (`closing`, `search`)

Margin = (1 − Z)²/(2R a† K Z̃₂ G²), λ over 40001 points of [10⁻³, 10³], a† 8.90×10⁷, K Z̃₂ 6901. Worst map, in (y_B, ω,
y_F): a, b, c, d aligned, X′F″ = a† K Z̃₂ ℓ(v)² n, ℓ = ω + cos ψ y_B + sin ψ y_F ≤ N_Q, n at angle φ, over 61² (φ, ψ);
it has a fixed point iff a quadratic in the block part has a root, and loses it at a finite factor on both defects.

| forecast row (section 7) | Z | λ | G² | my margin | author's | worst map |
|---|---|---|---|---|---|---|
| M2 160, a 0.02, D2 0.0752, dH 0.60157 | 0.8142 | 0.750 | 5.44 | 20.25 | 20.24 | 132.6 |
| M2 167, same | 0.7717 | 0.772 | 5.27 | 30.68 | 30.68 | 197.7 |

With the float64 D2 and dH of A_far_d100.md the two M2 rows give 16.09 and 25.23 (author's 16.08, 25.23). On 300 random
sets (199 close) the margin is never above the worst map (largest ratio 0.79; a hill climb over the constants finds
0.789). Author's `test` against mine on 400 sets: never above by more than 3×10⁻⁴; its λ grid [0.05, 20] loses 3 sets (λ
0.03). No set where the test closes and a map of the family has no fixed point. The table of A_far_d100.md reproduces.

## 7. Planted faults (exit 1 unless said)

Mine (`check --mutate=`): `nogdag` (a† missing) 3 FAIL, `norest` 2, `lamafter` (λ from Z alone) 1, `g1` (1 + 1/λ²) 10,
`goneside` ((1 + 1/λ)² for all λ) 6, `cwrong` 1, `noinner` 1. Copies of the author's `join` (its `check`): a† missing 7
FAIL, R without the outside part 1, λ from Z alone 1, G for G² 1, G² missing 1. **Not seen, exit 0:** the ball radius s
= r or s = 0 in `test` (the effect at s ≈ 10⁻¹⁴ is 10⁻⁹ and `check` tests only `quadratic`).

## 8. Findings, ranked

| # | rank | finding |
|---|---|---|
| 1 | **wrong** | `bound`: κ uses `fc.Wt` left by `load_fields`, not the remainder's norm. No effect (section 5). Fix: `Xs, SGs = fc.Wt.X, fc.Wt.SG` after `rows_in_balls`; `Xs ** -p * np.exp(-SGs * m)` in `kap` |
| 2 | gap (controls) | no control sees the ball wired into K Z̃₂ (two plants pass); add defects near 10⁻⁶ against a ball-dependent worst map |
| 3 | gap | the file's pin residual is dropped (harmless, 3×10⁻²⁵); exact_block fixes the iteration factor at 2, the join computes 1.986 (assert it) |
| 4 | gap | `cert()` finds K, M_s, dH by file name, not sha256; `N1 = rows // (Lm + 1) − 1` is right for odd Lm only (conservative); `join` needs a ≤ 0.02 and a†E_bb is about 0.02 |
| 5 | gap (controls) | `far_weighted_defect.py check` fails its own omega test at c90_73r: the planted step is added to the truncated center's own defect (ω part of X′PF(x₀) 4.50×10⁻¹⁴, exactly the excess; c90_73: 7.3×10⁻¹⁵, passes). Not second order, not the machine. Fix (tested in a copy: base exit 0, `--mutate=omega` exit 1): `b.norms(out[1][0] - out[0][0], 90.0)` |
| 6 | wording | A_far_d100.md verdict and table still carry "factor 1.22 on a†" and 3.08×10⁻¹⁴; the correction says no √2. Lemma 2 of A_all.md: "real when X′ commutes with the reflection" is not needed (uniqueness gives it). The issue's R and allowed are √2 above the note's |
