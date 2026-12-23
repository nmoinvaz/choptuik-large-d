# Independent review of Lemma Z for every order (#361)

Reviewed: [P6_route3.md](../notes/P6_route3.md) 10.20 (with 10.16, 10.19), `route3_super.py --tk_*`. Code of this
review: `solver/proof/route3_lemmaz_rev.py`, no import from `route3_super.py`. Part 1 was derived first.

## Verdict

**10.20's items 1 to 6 hold and every number reproduces. One step it inherits from 10.19.1 is false as written; the
result it serves survives every test I could run.**
- B2′/D′ with the weights of item 5, on l = ⌈1.81ν⌉ − 1: 1.59×10⁻²⁴ (ν = 553), 1.53×10⁻²⁴ (1437, 1501), 1.52×10⁻²⁴
  (3001), 1.50×10⁻²⁴ (10⁵ + 1): flat, below the note's 3.866×10⁻²⁴. The old B2/D′ grows like ν².
- B1/D′ at ν = 1437: my closed bound 0.29057 (note 0.2906), direct 0.2089. No sampled (ν, l) in the band exceeds it.
  The join is exact: 1.81 × 1435 = 2597.35, so ν ≤ 1435 has l < 2598.
- **False step (section 5):** a cut tail U_m t_l is not below the slot of order m; smallest example m = 101, l = 251.
  The note needs it for n ≥ 2 tails; the group statement it serves holds numerically (ν = 553, 1437), and is proved
  since: [lemmaZ_cut_group.md](lemmaZ_cut_group.md).
- Status words as the note's. My values are midpoints, not enclosures: they confirm values, not re-certify.

## 1. B2′ (Part 1)

A term with n ≥ 2 tails (orders m_i ≥ 101, M = Σm_i = ν − s, exact factors of order s) was bounded by Πw ≤ Wⁿ, which
keeps 1/w_ν = (ν/99)². Instead: the largest tail is ≥ M/n, so its w ≤ n²w_M; n places for it; the others sum to ≤ W
each. So Σ_comp Πw ≤ n³W^(n−1)w_M with w_M = w_ν(ν/M)². The exact part is ρ^(−s)agg_s, and Σ_s agg_s f(s) ≤ max_s f ·
Σ_s agg_s, so the maximum over s is needed, not a sum. Item 5 is right. Checks:
- **Counts** (`--weights`, M < 3201, compositions summed exactly): worst Σ/(n³W^(n−1)w_M) = 0.333, 0.173, 0.108,
  0.075, 0.055 for n = 2..6. No tail below 101: exact orders are ≤ 99, the template starts at 101. ρ^(−s)(ν/M)² ≤
  1.0000 for odd ν ≤ 6000, M ≥ 202 (the note: ≤ 4).
- **Direct run** (`--direct`, no aggregation): X_m = θT_m for m ≥ 101, n-tail parts by a θ-polynomial. At l = 0,
  β_ν(0) = ⅛ΣX_aX_bX_c (odd a + b + c = ν); the written-out composition sum equals the run to 10⁻¹⁵⁵ (ν = 303).
  Direct/weighted at l = 0, n = 2: 0.035, 0.044, 0.047, 0.048, 0.048 at ν = 303, 405, 505, 705, 1001; n = 3: 0.043.
- **Not growing.** What stays is the S-slot term (1 + νω)c_{j′}x^{j′}/ν = O(1). At N0 = 21 B2′/D′ = 0.012 flat for ν =
  1001 … 10⁶ + 1, where the old B2/D′ = 80.9 at ν = 3001 exceeds 1.

## 2. Second implementation (Part 2)

Rebuilt: the majorant tables of the orders ≤ N0 (N0 = 99 to l = 2910; 21 and 41 to 6000) from 10.10.1 and 10.15.1,
with G = exp(ΣE_iz^i/(2i)) − 1 and Sa = Sb/(2 − exp); N0 = 99 and 21 equal the author's pickles byte for byte. Read:
Crude's levels. Refined/direct is 1 at l = 0 and 1.39 to 1.88 above (the note: 1.000 to 1.9).

| ν | l | B1 direct | B1 refined | note | B2 old | B2′ |
|---|---|---|---|---|---|---|
| 1437 | 2600 | 0.2089 | 0.2897 | 0.2906 (bound) | 5.0×10⁻²² | 1.53×10⁻²⁴ |
| 1501 | 2716 | 0.19986 | 0.27708 | 0.19986, 0.27708 | 5.45×10⁻²² | 1.53×10⁻²⁴ |
| 3001 (N0 = 21) | 5431 | 0.09899 | 0.13710 | 0.098987, 0.13710 | 80.9 | 0.0121 |
| 10⁵ + 1 | 181001 |  | 0.004072 | 0.004073 (bound) | 2.37×10⁻¹⁸ | 1.50×10⁻²⁴ |

## 3. The envelope (Part 3)

By hand, all hold. With q = ω²/4: r_m² − (m + ½)² = 2q − q/x + q(¼ + q)/x² > 0 (x = m + 1) and r_m ≤ m + 1 from m = 7;
r increases from m = 1 (r₀ = 4.26 > r₁ = 3.36), so log t is convex there and t_at_{m−a} ≤ t_Nt_{m−N} on N ≤ a ≤ m − N.
Convolution, m ≥ 2N + 1: a < N has m − a ≥ N + 2, so g is in its envelope, t_{m−a}/t_m ≤ (m − a + ½)^(−a) ≤ ζ_a; m − a
< N is symmetric, the ranges are disjoint; N ≤ a ≤ m − N has ≤ m − 2N + 1 terms, (a+1)(m−a+1) ≤ (m+2)²/4. Recursion:
the same split gives û(1 − d(Λ₁ + P̂κ_C)) ≥ d(ŝ + P̂Λ(u)), base: the table on [N, I0 + 1]. Out of sample (`--env`): E
… bH from [500, 1002] by my code, gate on (1002, 5980); H and Sb take the table maximum, as the note's code. Worst: N0
= 21: kSL 0.304, bS 0.306, kH 0.291; N0 = 41: 0.157, 0.159, 0.078; N0 = 99: 0.327, 0.330, 0.110; planted 1.0000.

## 4. Monotone in ν (Part 4)

On 1.81(ν − 2) ≤ l < 1.81ν each factor of B1 is nonincreasing: S_w (ν³ρ^(−ν/2) falls from ν = 23); (l+1)/ν² ≤
(cν+1)/ν²; 1/Δ_l ≤ 1/Δ_lo, Δ_lo = D0 + (c − (2c − ½)/ν)² rising; (l)_{j′}(κ₀ν²)^(−j′) ≤ (c/(κ₀ν))^{j′}; c(l′) ≤ ½ +
νω/(4(cν − 2c − j′ + 1)) falls as 2c + j′ − 1 > 0; s̄x^{j′}R_{j′} ∝ ν^(1−j′), R₀ unused (an S-slot tail needs j′ ≥ 1).
The tail j′ > 1200 has ratio 0.2494 and 10⁵⁹³ of room. B2′: prefactor 4(cν+1)e^(2c/ω)/(ũΔ_lo CWν²) falls; its terms
x^{j′}[…a + …S₀] have a ∝ c_{j′} = ½ + νω/(4(j′+1)) and S₀ ∝ (1+νω)c_{j′}R_{j′}, so ν^(1−j′) and ν^(2−j′) (j′ ≥ 1):
constant at j′ = 1 with the prefactor, each a polynomial in 1/ν, b ≥ 0. My closed bound is nonincreasing on 1289 odd ν
in [1437, 10⁶ + 1]; at fixed l (500 to 2597) direct B1/D′ and B2′/D′ fall in ν. l < 2598 is 10.19, ν ≥ 1437 is 10.20.

## 5. The cut tail (10.19.1)

"A cut tail U_m t_l is below the slot Cq^(m/2)w_mũ(κ₀e^γm²)^l/l! for L0(m) ≤ l < L0(ν)." Against the slot of order ν it
holds (`--cut_slots`, ν = 1437, m = 101: log₁₀ cut/slot −432 at l = 183 to −2113 at 2600), which serves B1. Against the
slot of order m, which the multinomial identity (Σm_i² ≤ ν², no 2^l) needs, it fails: −9.7 at L0 = 183, +52 at 366,
+3883 at 2600; first l 251 (m = 101) to 1063 (m = 351). The order-ν slot for a cut tail brings 2^L back (ln = +694 at L
= 1001). What is needed is the group statement, and for pairs it holds numerically: `--cut_groups`, pairs on a grid (ν =
553: 31 orders, 1437: 69) and triples on a coarse one, every L < L0(ν): max ln(group/slot) = −0.39, −0.14 (pairs),
−0.98, −0.97 (triples) for L ≥ 1. The run with the cut (`--direct_cut`) agrees: direct/B2 ≤ 3.5×10⁻⁴ (ν = 205), 2.4×10⁻³
(303), 1.7×10⁻³ (409) at l = 0 and ≤ 10⁻¹⁶ past l = 50. For every odd ν ≥ 203 and every n the group statement is proved
in [lemmaZ_cut_group.md](lemmaZ_cut_group.md), after this review.

## Not checked, shared, wording

- **Not checked:** H1, Lemma U (Crude's levels are read); the model and the aggregation of 10.16.1 (shared, with ω,
  (μ, q, ρ, ũ, c) and the note's reference values); arb enclosures; the run with the cut at l near 1.81ν for ν ≥ 1437.
- **Wording.** 10.20.2, N0 = 21: "constants from below 1003 only", but H and Sb take the table maximum over the whole
  range (`tk_envelope`, `T.put("H", K["H"], L - 1, ...)`). `exact_fast` reads Crude's levels at 53 bits (10⁻¹⁶ above,
  sound): my table differs by 3×10⁻¹⁶ unless `--crude53`. Item 5's "≤ 4" is ≤ 1.0000; W = 49.003.

Reproduce, `solver/proof`: `route3_lemmaz_rev.py --rebuild 99 2910 crude351.pkl t99.pkl --crude53` (and 21, 41 at
6000), then `--all t99.pkl t21.pkl t41.pkl exf99_2910.pkl exf21_6000.pkl crude351.pkl` (exit 0);
`--mutate=order|weight|lapse`: exit 1.
