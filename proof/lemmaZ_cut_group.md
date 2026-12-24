# The cut tails in B2's multinomial identity, for every order (#361)

Answers [lemmaZ_review.md](lemmaZ_review.md) 5 for [P6_route3.md](../notes/P6_route3.md) 10.19.1. Script
`solver/proof/route3_cut_group.py`. Reviewed independently, with a second program:
[lemmaZ_cut_group_review.md](lemmaZ_cut_group_review.md). Its corrections are in the text below.

## Statement

ν odd ≥ 203, ω = 2π/1.64389375, κ₀ = 0.9ω²/4 = 3.28696, c = 1.81 (c² = 3.2761 < κ₀), ξ = c/√κ₀ = 0.998346, γ = 2/(νω+1),
K = κ₀e^γ, ũ = 1.02, r_k = |a¹_k|, t_l = Π_{k<l}r_k, L0(m) = ⌈cm⌉. The tail of order m (odd, ≥ 101) is f_m(l) = s_m(l) =
ũ(Km²)^l/l! for l < L0(m), and cut_m(l) = U_m t_l e^{γl}/(Cq^{m/2}w_m) for l ≥ L0(m) (the factor e^{γl} only enlarges
it). **Input G** (level gate, 10.19.3): U_m t_{L0(m)} ≤ 10^{−9.65}T_m(L0(m)) for every odd m ≥ 101; Crude's levels below
353, Lemma U above; from 353 on, f of 10.19.3 rises by a factor of at least 2.7 a step (*proved* in the review, section
4), so the check up to 6001 below is not needed.

**Theorem** (*proved* by hand, with arb for Lemma E and the checks of G; given G). Orders m₁..m_n (n ≥ 2, odd, ≥ 101,
Σm_i ≤ ν) and L < L0(ν) give (f_{m₁}⋆…⋆f_{m_n})(L) ≤ ũⁿ(Kν²)^L/L!. Range: every odd ν ≥ 203 (n ≥ 2 needs ν ≥ 202).

## Proof

Write y_j = m_j/ν, L0_j = L0(m_j), ε_j(l) = cut_{m_j}(l)·l!/(ũ(Kν²)^l), the cut tail against the slot of order ν.

**1. The cut tail.** ε_j(l+1)/ε_j(l) = (l+1)r_l/(κ₀ν²) ≤ (l+1)²/(κ₀ν²), since r_l ≤ l+1 for l ≥ 8 (a cubic with positive
coefficients after l = 8 + j). G gives ε_j(L0_j) ≤ 10^{−9.65}y_j^{2L0_j} (the slot of order m over the slot of order ν
at L0_j). So **(L1)** ε_j(l) ≤ 10^{−9.65}y_j^{2L0_j}(l!/L0_j!)²(κ₀ν²)^{L0_j−l}. (The slot of order m would give 1, and
is false: m = 101, l = 251.)

**2. Subsets.** f_i ≤ s_i + c_i with c_i = cut_i·1[l ≥ L0_i], so the convolution is Σ_S (⋆_{i∈S}c_i)⋆(⋆_{i∉S}s_i). S = ∅
gives the slot times ρ^L, ρ = Σy_i² ≤ 1−δ, δ = 202(ν−101)/ν² (the vertex (ν−101)²+101² of the convex Σm²; n ≥ 3 is
smaller). For S ≠ ∅ let k = |S|, Λ = ΣL0_j ≤ L, m_S = Σ_S m_j, y_S = m_S/ν. The rest convolves to ũ^{n−k}(Kμ²)^R/R!, μ²
= Σ_{∉S}m² ≤ (ν−m_S)² (R = 0 if S is everything). Relative to the group slot, r_S = Σ L!/(Πl_j!R!)·Πε_j(l_j)·(μ/ν)^{2R},
l_j ≥ L0_j, Σl_j + R = L.

**3. Merging the cut tails** (each cut tail is compared with the slot of order ν, never with its own sum). By (L1), the
summand is at most (L!/R!)(κ₀ν²)^{Λ−l}Π[ε⁰_j/L0_j!]·Π(l_j!/L0_j!), l = Σl_j, ε⁰_j = 10^{−9.65}y_j^{2L0_j}. (i)
Λ!Πy_j^{2L0_j}/ΠL0_j! is one term of (Σy_j²)^Λ ≤ y_S^{2Λ}. (ii) With l_j = L0_j + v_j, Σv_j = u = l−Λ: Π(l_j!/L0_j!) =
Πv_j!·Πbinom(L0_j+v_j, v_j) ≤ u!·Πbinom, and Σ_vΠbinom(L0_j+v_j, v_j) = binom(Λ+k+u−1, u) (the coefficient of z^u in
(1−z)^{−(Λ+k)}). Hence **(L2)** r_S ≤
10^{−9.65k}Σ_{l=Λ}^{L}Φ_k(l)·y_S^{2Λ}·binom(L,l)(l!/Λ!)²(κ₀ν²)^{Λ−l}(1−y_S)^{2(L−l)}, Φ_k(l) = Π_{i<k}(l+i)/(Λ+i). For k
= 1 this is the single cut tail against the rest's slots, (1−y)² being the rest's own slots, which must stay.

**4. Stirling and the exponent.** Put q = √κ₀ν (L < cν < q), x = l/q, X = L/q, λ = Λ/q ≥ ξy. Stirling's bounds for L!,
l! (above, Robbins) and (L−l)!, Λ! (below) give ln(summand) ≤ q·E + ln(q/Λ) + 0.001, the terms in q ln q cancel, and E =
X ln X + x ln x − (X−x)ln(X−x) − 2λ ln λ − 2x + 2λ + 2λ ln y + 2(X−x)ln(1−y). E has its maximum over λ ≤ x at λ = min(x,
y). **Lemma E:** for 0 < y ≤ 1, ξy ≤ x ≤ X ≤ ξ, E ≤ T(y) = −ξy[ln(1/y)+(1−y)/2]. Proof. At y = 1 (S is every tail and
Σm_i = ν) X = x and E = 2(g(x) − g(λ)) ≤ 0 = T(1), g(t) = t ln t − t falling on (0, 1). Let y < 1. E is concave in X
(E_XX = 1/X − 1/(X−x)) with maximizer X* = x/(y(2−y)), and the maximum over X ≥ x is V = x ln(x²/(y(2−y))) − 2x + 2y (x
≥ y) or x ln(y/(2−y)) (x < y). If X* ≤ ξ: for x ≥ y, V falls in x up to √(y(2−y)) ≥ ξy(2−y) ≥ x, so V ≤ y ln(y/(2−y));
for x < y, V ≤ ξy ln(y/(2−y)); both are ≤ T because ln(2−y) ≥ (1−y)(1+y)/2. If X* > ξ the maximum is at X = ξ and x > x₁
= ξy(2−y). For y < 0.5008, E_x = ln[x(ξ−x)/(1−y)²] < 0, so E ≤ E(x₁) = V(x₁). For y > 0.999 (x < y) the peak of E in x
is at ξy²/(y²+(1−y)²) ≤ x₁ (equivalent to 2(1−y)³ ≥ 0), so E ≤ V(x₁). For y < 10⁻⁸, V(x₁) − T(y) = y[2 + ξ(1−y)/2 −
ξ(1−y)ln(1/y) + ξ(2−y)(ln(2−y) − 2 + 2 ln ξ)] ≤ −18y. For 10⁻⁸ ≤ y ≤ 0.999 branch and bound in arb on (y, x) (V and E at
the cap, 7.2×10⁴ boxes, `--lemmaE`). Dropping the factor (1−y)² (X* = ξ) makes E ≤ T false already at y = 10⁻⁶ and E > 0
from y = 0.51. ∎ So every summand of (L2) is at most exp(−c·m_S[ln(ν/m_S) + (ν−m_S)/(2ν)])·q/Λ·e^{0.001}, using qξ = cν;
there are at most cT+1 terms (T = ν−m_S), Φ_k ≤ ((cν+k)/Λ)^{k−1}.

**5. Summation.** The weights w_S = 1/(n·binom(n,|S|)) add to 1 and Φ(L) = 1−(1−δ)^L ≤ 1−ρ^L is increasing, so it
suffices that r_S ≤ w_SΦ(Λ_S) for every S, i.e. **(F)**: 22.21k + c·m_S[ln(1/y)+(1−y)/2] exceeds ln(cT+1) + ln(q/Λ) +
(k−1)ln((cν+k)/Λ) + ln n + ln binom(n,k) + ln(1/Φ(Λ)) + 0.001, with n ≤ k+⌊T/101⌋, Λ ≥ cm_S ≥ 183k. Since q/Λ, (cν+k)/Λ
≤ 1.01/y and Φ(Λ) ≥ 0.63·min(1, 183y), the terms in ln(1/y) total ≤ (k+2)ln(1/y) + 0.5 + 0.01k.
- y ≤ 1/2: the saving c·m_S ln(1/y) = cν·g(y), g = y ln(1/y), is ≥ 0.98·cν·g after the (k+2)ln(1/y) costs. g rises up to
  1/e, so on y ≤ 1/e it is ≥ 179k·x, x = ln(ν/(101k)) ≥ 1; on [1/e, 1/2] it is ≥ 0.6ν. The other costs are ≤ 2ln ν + 2 +
  k(1+x) in the first case (margin ≥ (177k−2)x − k − 2ln k − 6), and ≤ 0.009ν + 2ln ν + 2 in the second (k ≤ ν/202).
- y > 1/2: the saving is ≥ 22.21k + 0.45T. If T < 101 then n = k ≥ 2 (S = all tails), the costs are ≤ 8 + 1.7k. If T ≥
  101, ln binom(n,k) ≤ r′ + k (r′ = n−k ≤ T/101), the costs are ≤ ln(1.81T+1) + 0.02T + 2.71k + 1.9, and 0.43T −
  ln(1.81T+1) ≥ 38 there.
The margin is ≥ 33 by hand (k ≥ 2, T < 101) and 45.4 in arb, at every ν. Hence Σ_{S≠∅}r_S ≤ Φ(L) ≤ 1−ρ^L. ∎

## Checks (`--all t99.pkl crude351.pkl`, exit 0; logs in folder `I361-cutgroup-sprite` of the raw-data repository)
| check | result |
|---|---|
| gate G, odd m in [101, 6001], arb | min log₁₀ = 9.65026 at m = 101 (the bar 9.65; the proof closes for G ≥ 0.0324) |
| r_k ≤ k+1, κ₀ > c² | cubic coefficients 135.7, 110.7, 19.4, 1; t_{j+1}/t_j ≤ j+1 to j = 1500 |
| cut tail vs slot of order ν / of order m | ln cut/slot_ν ≤ −644 (ν = 553) … −2107; slot_m exceeded from l = 251 (m = 101) to 1362 (m = 501) |
| Lemma 1 (L1) | max ln(ε/bound) = −6×10⁻⁴ (m = 101), ≤ −1.7 for m ≥ 103 |
| Lemma E, arb | 7.2×10⁴ boxes on y ∈ [10⁻⁸, 0.999] |
| (F), arb | every (k, m_S) at ν = 203, 553, 737, 1437; lattices to 10³⁰⁰ + 1: min margin 45.4 at k = 2, S = both tails |
| direct group, n = 2, every composition (7832, 18090, 95790 pairs at ν = 553, 737, 1437), L ≥ 150 | group ≤ bound (to 10⁻¹¹); max ln(group/slot) = −53.8, −40.9, −21.2; cut part of the bound / (1−ρ^L): ln ≤ −329, −346, −367 |
| direct group, n = 3 and 4, coarse grids (53, 133, 470; 41, 144, 325 configurations) | max ln(group/slot) = −113, −124, −74; −211, −175, −235; cut part / gap: ln ≤ −542 … −966 |
| cut part subset by subset against (L2), n = 2 every composition (ν = 553, 737, 1437), n = 3 (553, 737), n = 4 (553) | true r_S ≤ D_S: max ln(r_S/D_S) = −0.0006 at S = {101}, L = 183 (tight); ln(r_S/(1−ρ^L)) ≤ −447 … −654 |
| Lemma 3, 2×10⁵ random integer sets | ln summand − (qE + ln(q/Λ) + 0.001) ≤ −0.0035; E − T ≤ −0.0006 |
`--mutate=slot` (cut tail claimed below the slot of order m) fails `slots` (the false step: first l = 251 at m = 101).
`--mutate=rest` ((1−y)² dropped) fails `lemmaE` (E ≤ T already false at y = 10⁻⁶) and `direct` (the cut part of the
bound then exceeds the gap, ln = +118 at ν = 553). `--mutate=gate` (10^{−9.65} → 10⁹) fails `closed`: the margin 45.4 is
2 × 22.2 from the gate and 0.96 without it, at S = both tails with T = 1 (−40.5 mutated); with the true Σy_j² (split
101, ν−102) it is 400 to 411, and elsewhere the margin is hundreds of nats. `--mutate=tight` (a gate of 10^{−9.70},
which the data do not give) fails `gate` and `direct_cut` (+0.1145 = 0.05 ln 10 at m = 101, L = 183: the bound (L2) is
tight where the gate is).

## Notes on the sketch and the review
- ε_j falls with l (the ratio is ≤ 1), it does not grow; the e^γ of the sketch's ratio cancels because the cut profile
  carries e^{γl}.
- Several cut tails need no induction: (L1) and Vandermonde's identity merge them into one tail of order m_S (step 3),
  whose cost is Φ_k, a polynomial. The review's profile divides the cut tail by ũ (`prof`); here it does not, 2% larger.
- The gap of step 2 (δ ≈ 202/ν) is not what limits the proof: against a small cut set it is hundreds of nats too large.
  The smallest margin is at S = all tails (T = 1), k = 2: 45.4, of which the gate gives 2 × 22.2 and the rest 0.96. The
  proof does not need 9.65: it closes for every gate G ≥ 0.0324 (*numerical evidence*,
  [route3_interval_review.md](route3_interval_review.md) 4), and at such a small G the thin case is k = 14, T = 1 (ν =
  1415).

## What it gives for 10.19 and 10.20
- B2′/D′ = 1.6×10⁻²⁴ is unchanged: the lemma is the inequality that 10.19.1 and 10.20 item 5 use, and changes no number.
- Lemma Z is closed for every odd ν ≥ 553 and every l < 1.81ν again, with the group bound no longer an assumption. What
  is left: the model of 10.10.4, 10.10.2's sups, L1 to L5 of 10.17.2 (exact orders at l ≥ 2910), H1 / Lemma U (U_m
  beyond 351 and G beyond m = 6001), Crude's levels, and the envelope past l = 2890. The lemma shares with the review
  the tables and U_m.
- Proposed wording for 10.19.1 (replacing "a cut tail … is below the slot C q^(m/2) w_m ũ(κ₀e^γm²)^l/l!"): "A cut tail
  U_mt_l is not below the slot of its own order (m = 101, l = 251 is the first failure); it lies below the slot of order
  ν. B2 needs the group bound of proof/lemmaZ_cut_group.md: n ≥ 2 tails of orders m_i ≥ 101, Σm_i ≤ ν, each its slot
  below L0(m_i) and U_mt_le^{γl} beyond, convolve at L < L0(ν) to at most ũⁿ(κ₀e^γν²)^L/L! times ΠCq^{m_i/2}w_{m_i}.
  *Proved* for every odd ν ≥ 203, given G."
