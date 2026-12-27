# A weighted mean-square norm for the all-harmonics certificate below D 150 (#89)

Status words as in [AGENTS.md](../AGENTS.md). Numbers are *numerical evidence* (float64,
[far_weighted.py](../solver/inner_conv/far_weighted.py),
[data/far_weighted.csv](../solver/inner_conv/data/far_weighted.csv), states of `conv.py` at ρ 0.04, J 90, M 13 unless
said). Nothing here is a certificate. The old sum norm is called ℓ¹, the new space H.

## Verdict

**The weighted norm closes the far operator down to about D 59 at J 90 and D 54 at J 120, and lets the near system
contract further. It does not by itself reach D 50 or lower, and the whole bound at D 100 was not run to its end here
(it has been, in float64: [A_far_d100.md](A_far_d100.md)).** One norm for the whole space (block included) is used, with
weight (1 + (p + |μ|)/J₀)^s, s 2 to 3 and J₀ of the order of J. The weight with J₀ = 1 fails: its quadratic constants do
not exist (section 7).

| quantity (D 100 unless said) | ℓ¹ (present) | H (s 2, J₀ 90) |
|---|---|---|
| far operator, bound of Lemma C / Lemma 7 | 0.919 | 0.611 (measured norm 0.551; ℓ¹ column 0.768) |
| lowest D, bound below 0.9 / below 0.75, J 90 | 103 / 141 | 59 / 75 |
| the same at J 120 | 89 / 116 | 54 / 68 |
| near system: largest strip weight σ at D 60, r 0.04 / 0.046 | 0.13 / 0 | 0.32 / 0.20 |
| Lm for the cut terms (model, \|X′A\| 5.2e6, stored 9.2 at Lm 91) | 103 | 72 |
| K Z̃₂ of the quadratic term (radius 0.01) | 4.9e3 | 3.0e4 (K 87, J₀ 90); 2.8e4 at J₀ 45 |

- *Far operator.* Lemma C holds at every point tried: bound above measured, ratio 1.10 to 1.12 at r 0.04 and 1.29 to
  1.32 at r 0.055 (D 200, 100, 60, 40; CSV rows `far`; measured 0.367, 0.551, 0.804, 1.132). The floor is α sup\|c\|²/r
  with α = e + 1/(2J+3); sup\|c\| is 1.207 where \|c\|₁ is 1.50. At D 50 the bound is 1.03 and at D 40 it is 1.24, and
  the measured norm at D 40 is 1.13: below about D 55 the far operator needs an inverse (A_far_inverse.md, whose
  varying-multiplier lemma is open), in either norm.
- *Near system and ρ.* The near bound (Lemma C for inputs at every power) stays finite to a larger strip weight and to a
  larger r (H: ρ 0.052 at D 100, 0.049 at D 60; ℓ¹: 0.043 to 0.046, as the 0.047 of A_far_inverse.md). A larger ρ lifts
  the smallest singular value of the block (47 times from 0.040 to 0.045 at D 60).
- *Price.* K Y₀ replaces Y₀ (Lemma G). At D 100 K Z̃₂ is about 6 times larger, \|X′\| 1.8 to 2.5 times smaller and the
  measured residual ‖F‖ 0.2 to 0.5 of its ℓ¹ size, so the test would be 0.7 to 1.2 times as hard as in ℓ¹ if ‖X′F‖,
  which it needs, scaled the same way (not measured; [A_far_d100.md](A_far_d100.md))
  ([A_far_weighted_lemmas.md](A_far_weighted_lemmas.md) 3, 4).
- *Not done.* The block and next terms were measured at M 13 only (section 8), the wide terms and the centre's err not
  at all; the interval version of any of this. Memory and time of a certificate at D 100 in H, forecast from fc100.log
  and the cut model: Lm about 72 where 103 is needed in ℓ¹, J 90, centre M ≥ 45 (the M 33 centre has err 1.9e-2): 1.3 to
  2 GB and 30 to 45 minutes for the float64 forecast (27 min and 1.27 GB at J 84, M 33 in ℓ¹), and the 4.8 GB of the D
  150 certificate as a floor for the interval one. A forecast, not a run.

## 0. The space

Scaled coefficients F[p, μ] of u^p e^{iμθ} times r^p, p ≥ 0, μ ∈ ℤ, \|m\|₁ = p + \|μ\|. For s > 1 and J₀ ≥ 1: w = (1 +
(p + \|μ\|)/J₀)^s, \|F\|_w² = Σ \|F[p, μ]\|² w². T(f) is the sup of \|f(x, θ)\| over \|x\| = 1, all θ (x = u/r). For j ≥
0

```math
\varepsilon_s(f;j)=\sum_m|f(m)|\Big(\big(1+\tfrac{|m|_1}{J_0+j}\big)^s-1\Big),\qquad M_s(f;j)=T(f)+\varepsilon_s(f;j).
```

## 1. Lemma A (embedding, product), *proved*

(1) \|F\|₁ ≤ \|w⁻¹\|₂ \|F\|_w. (2) \|fg\|_w ≤ K \|f\|_w \|g\|_w, K² = sup_n w(n)² Σ_m w(m)⁻² w(n−m)⁻² ≤ 2^{2s}
\|w⁻¹\|₂². *Proof.* (1) Cauchy–Schwarz. (2) \|(fg)(n)\| w(n) ≤ [w(n)² Σ_m w(m)⁻² w(n−m)⁻²]^{1/2} (Σ_m \|fw\|²(m)
\|gw\|²(n−m))^{1/2}; sum the squares over n. With a = 1 + \|m\|₁/J₀, b = 1 + \|n−m\|₁/J₀: 1 + \|n\|₁/J₀ < a + b, and
(1/a + 1/b)^{2s} ≤ 2^{2s−1} (a^{−2s} + b^{−2s}). ∎ This is the algebra property of H^s(𝕋^d), s > d/2 (d = 2). I did not
find a free source with the whole proof (a search gave terse sketches), so the proof is written out above. K computed (a
sup over n ≤ 600, not a proof) / proved: 1.75 / 4.6 (s 2, J₀ 1), 89.9 / 209 (s 2, J₀ 90); K ≈ J₀ at large J₀, and K/√2
on the parity classes of the fields. Without weight there is no K: the largest ratio found grows 6.0, 7.7, 9.1 with the
section (P 6, 10, 14), against 1.49 in H.

## 2. Lemma B (multiplier), *proved*

If g is supported on p ≥ j then \|fg\|_w ≤ M_s(f; j) \|g\|_w. *Proof.* Without weight, multiplication by f is the one on
L²(𝕋²) restricted to the Hardy subspace (f has only p ≥ 0): norm at most T(f), support kept. With n = n′ + m: w(n)/w(n′)
≤ (1 + a)^s above (a = \|m\|₁/(J₀+j)), and below 1 − w(n)/w(n′) ≤ min(1, sa) ≤ (1+a)^s − 1 (Bernoulli). So W C_f W⁻¹ −
C_f has a kernel bounded by a function of n − n′ in ℓ¹ with sum ε_s; Young. ∎ T(f) ≤ (grid maximum) + (π/N_g) Σ(p +
\|μ\|)\|f(m)\| (Lipschitz). Diagonal multipliers keep their norm. On p ≥ j the shift u and ½∫₀ᵘ gain at most (1 +
1/(J₀+j))^s; B has \|B\|_w ≤ 1/r; \|A\|_w ≤ e + 1/(2j+1); \|𝒟\| ≤ 1.

## 3. Lemma C (high powers; replaces Lemma 7), *proved*

Let m_X = M_s(X; J+1) for X = Y, c, Z, E, P − 2E; sg = (1 + 1/(J₀+J+1))^s; rh = r sg/(2(J+3)); α = e + 1/(2J+3); k = 1 +
e₁ r sg m_E; g = e₁ r sg m_{P−2E}; den = 1 − g − k e sg m_Z m_Y m_c rh > 0. For h supported on p ≥ J+2, \|dΦ h\|_w ≤ Op
\|h\|_w with

```math
x_E=\frac{k(m_Y+e\,sg\,m_Zm_c)}{den},\quad x_c=rh\,m_cx_E,\quad x_Z=\frac{m_Yx_c+m_c}{r},\quad Op=\alpha(m_Zx_c+m_cx_Z).
```

*Proof.* The supports are h, dP, dE ≥ J+2, dc ≥ J+3, dZ ≥ J+1, so Lemma B applies with j = J+1. Norms in dP = Yh + e uZ
dZ, dE = 𝒟[(1+e₁uE)dP + e₁u(P−2E)dE], dc = c·½∫dE, dZ = B(dc Y + c h), dΦ = A(dc Z + c dZ) and elimination give the
line; the causal iteration agrees with the solution below each power, so the bound passes to the limit. ∎ The two
diagonal factors are α (A) and 1/r (B). For inputs at every power take j = 0 and α = sup over p ≥ 0 of \|A\| (0.27): the
*near bound*. Replacing m_X by the ℓ¹ norms and sg by 1 gives Lemma 7 in ℓ¹ (it reproduces the stored high-power bounds
within 1.2 %).

## 4. Lemma D (harmonic cuts), *proved* in a changed form

On inputs and outputs weighted by e^{−σμ} the multiplication by f is the one by f(x, θ − iσ): the same ε_s on the
coefficients f(m)e^{−σ m_μ}. So the cuts \|X′A\| Op_σ e^{−σk} of A_far_inverse.md hold with Op_σ built on the strip. The
rows of Lemma 8 are redone in [A_far_weighted_lemmas.md](A_far_weighted_lemmas.md) 2: a strip cut for the rows of the
block (D1), and for the others the entrywise majorant Φ^abs with a weighted Schur test (D2). The largest column of Φ^abs
in H is not an operator norm on H.

## 5. Lemma E (block and rest), *proved*

T = 1 − A†DF = [[a, b], [c, d]]: a = \|T_BB\|, c = \|T_FB\| (the far part of a block column, in H: finite, since a
column is in H), b = \|T_BF\| = (Σ_n (colsum_n/w_n)²)^{1/2} (finite: colsum_n decays like e^{−σ\|ν\|} and w⁻¹ ∈ ℓ²), d
on the rest, the operator norm of (1 − P)dΦ on the columns outside the block (0.552 on the computed section at D 100,
J₀ 90). Norm max(\|x_B\|, λ\|x_F\|_w): \|T\| ≤ max(a + b/λ, λc + d); sum norm: max(a + λc, b/λ + d). A λ that puts
this bound below 1 exists, for **either** mixed norm, iff a, d < 1 and b c < (1−a)(1−d) (checked on 2000 random
matrices). Neither is better. Block in ℓ¹ or ℓ² makes no difference to this; with J₀ of order J the weights on the block
are 1 to 5, so one norm for all is simplest.
The quadratic term (Lemma G) is in ‖Y‖_w + \|ω\|, which costs a factor G(λ)² here ([A_far_d100.md](A_far_d100.md)).

## 6. Lemma F (ω), *proved*

∂_ω puts −iμ/(2p+k+iμω) in front of dZ and dΦ: diagonal, norm ≤ 1/ω̲ in every weight. The weight never sees μ. The cost
is the H norm of cY and cZ (centre arrays).

## 7. Lemma G (quadratic term), *proved*

\|f\|_* = K\|f\|_w is submultiplicative. In Lemmas 1, 3, 3a, 9 of A_all_box_second.md a centre field costs M_s(f; 0) and
a product of two v-dependent quantities costs K; u and ∫ carry (1 + 1/J₀)^s. Then Z₂ = K·Z̃₂(M_s) and the test reads K
Y₀ + (Z − 1)R + Z̃₂R²/2 < 0, R = K r. Proof, line by line, in
[A_far_weighted_lemmas.md](A_far_weighted_lemmas.md) 1; the norm of (Y, ω) is \|Y\|_w + \|ω\|, so \|v_ω\| ≤ S/K. At
J₀ ≤ 10 the constants M_s(c; 0) are 1.7 to 136 and the majorant has no root (Z₂ not finite): **the weight (1 + p +
|μ|)^s as written fails the quadratic term, while its far operator is fine (0.63).** Best K Z̃₂ at J₀ 45 to 90, s 2 to
3: 2.6e4 to 3.0e4 (ℓ¹: 4.9e3).

## 8. Choice and numbers

*Choice:* H for everything, J₀ ≈ J (45 to 90), s = 2, λ free, no far inverse. The unweighted ℓ² is not an algebra
(section 1). A far inverse inside H adds nothing while Op < 0.9 (D ≳ 59); below it needs A_far_inverse.md's open lemma,
for D ≲ 55 in either norm.

*Block and next columns, D 100, M 13, J 90, 1275 unknowns* (`block`, `blockrep`; rows `block` and `next` of the CSV;
float64, σ_min 6.8e-9, so cond about 8e8):

| | ℓ² | ℓ¹ | H J₀ 90 | J₀ 45 | J₀ 20 | J₀ 10 | J₀ 1 (s 2) |
|---|---|---|---|---|---|---|---|
| \|X′\| (inverse of the block) | 1.47e8 | 1.75e8 | 9.7e7 | 7.1e7 | 4.0e7 | 2.1e7 | 6.0e6 |
| K Z̃₂ (radius 0.01) | | 4.9e3 | 3.0e4 | 2.8e4 | 8.2e4 | no root | no root |

- *(d), block to rest.* The far part of the block columns has norm 0.252 in ℓ¹ and 0.090 (J₀ 90) to 0.099 (J₀ 1) in H: a
  weight that starts at p = 0 does not inflate what leaks out of the block. So T_FB is finite and small for every weight
  tried (and b c < (1−a)(1−d) is then a condition on b alone).
- *(d), rest to block.* \|A_B P dΦ e_ν\|₁ for the columns at p = J+1 is 1.0 to 1.2 for ν ≤ 13, **101 at ν = 15**, then
  5.9, 0.53, 0.040, 0.0043 (ν = 17 to 23): the true decay is e^{−1.2 per harmonic}, four times the strip weight the
  bounds can use (σ ≤ 0.33). At M 13 b is 173, so Lemma E fails there: the block needs more harmonics (the ℓ¹ run at M
  33 has the next columns at 9.5, of which the cut is 9.2), in any norm.
- *Weights help the block*: \|X′\|_H is 1.5 to 25 times smaller than in ℓ². The net price in the quadratic test is
  \|X′\| K Z̃₂: 8.5e11 (ℓ¹) against 2.0e12 (J₀ 45) to 2.9e12 (J₀ 90), a factor 2.3 to 3.4 on Y₀, which is itself
  smaller in H ([A_far_weighted_lemmas.md](A_far_weighted_lemmas.md) 3 and 4, with more weights).
- *(e) ω.* The ω column has ℓ¹ norm 3.52 and H norm 1.56 (J₀ 90), 1.93 (J₀ 10), 11.6 (J₀ 1): the diagonal factor is the
  same, and only the arrays it multiplies feel the weight.
- *D 150, as a test.* The ℓ¹ form of Lemma C at D 150, J 90 is 0.73, below the certified largest column 0.9575 (J 84); H
  gives 0.48 (CSV, rows `lowest`). The same recursion reproduces the stored high-power bounds of nk_forecast.py at D 200
  (J 76) and D 100 (M 33, J 84) within 1.2 % (`check`).
- *Cut terms.* Model cut(Lm) = \|X′A\| min_σ Op_σ e^{−σ(2Lm+2−2M)}, scaled so that ℓ¹ gives its stored 9.2 at Lm 91 (M
  33, \|X′A\| 5.17e6): under 0.1 at Lm 103 in ℓ¹ and 72 in H (rows `lm`). The model is not the program's formula:
  *numerical evidence* for the ratio, not for the values.

Reproduce: the commands are in the docstring of `far_weighted.py`; states from I89-low-dh370, matrices in the folder
I89-weighted-sprite of the raw clone. `check` exits 0; each of `--mutate=weight|diag|commutator|sup|coupling|e` exits 1.
