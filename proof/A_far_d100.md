# Does the all-harmonics certificate close at D 100 in the weighted norm H? A float64 forecast (#89)

Status word for every number: *numerical evidence* (float64, no interval arithmetic, no certificate). Code:
[far_weighted_whole.py](../solver/inner_conv/far_weighted_whole.py); data:
[far_weighted_whole.csv](../solver/inner_conv/data/far_weighted_whole.csv) and
[far_weighted_whole_scan.csv](../solver/inner_conv/data/far_weighted_whole_scan.csv); raw output in the raw-data
repository, folder `I89-d100-dh170`. Notation of [A_far_weighted.md](A_far_weighted.md) and
[A_far_weighted_lemmas.md](A_far_weighted_lemmas.md).

**The certificate at D 100 exists since:** section 8 of [A_far_weighted_block.md](A_far_weighted_block.md) has it, at
the refined centre and with a larger block. This note is the float64 forecast that led to it.

## Correction (27 December 2026)

The first version of this note compared the centre's defect ‖F‖ = 2.1×10⁻¹⁵ with the allowance and found a margin of
14.8. Two things were wrong.

- **The quantity.** Lemma 2 of [A_all.md](A_all.md) needs ‖X′F‖, the defect after the approximate inverse X′ of the
  block, not ‖F‖.
- **The norm.** Lemma E bounds the linear part in |x|_* = max(|x_B|, λ‖x_F‖_w), with x_B the block's part and x_F the
  rest. The norms a, b, c, d and a† of the block program are those of |x_B|² = ‖Y_B‖_w² + ω². The quadratic constant
  K Z̃₂ is for ‖Y‖_w + |ω|, which is larger: at most G |x|_*, where G is the maximum over 0 ≤ y ≤ 1 of
  √(y² + 1/λ²) + √(1 − y²). So G² = (1 + 1/λ)² for λ ≤ 1 and 2(1 + 1/λ²) for λ ≥ 1, and each of the two factors of the
  quadratic term costs one G.

The test is therefore R < (1 − Z)²/(2 a† K Z̃₂ G²) with R = max(|X′PF|, λ‖(1 − P)F‖_w), P the projection on the block
and Z = max(a + b/λ, λc + d). No √2 is needed on a, b and a†: G holds it. With the numbers of the table below at M2 127
and the best λ (`far_weighted_defect.py allowed`):

| centre, J₀ | ‖F‖ | \|X′PF\| | ‖(1 − P)F‖ | Z, λ | R allowed | allowed / R |
|---|---|---|---|---|---|---|
| c90_73, 90 | 1.5×10⁻¹⁵ | 4.6×10⁻¹³ | 3.4×10⁻¹⁶ | 0.806, 1.16 | 7.9×10⁻¹⁵ | 0.017 |
| c90_73, 45 | 1.8×10⁻¹⁵ | 4.8×10⁻¹³ | 8.6×10⁻¹⁶ | 0.812, 1.15 | 1.1×10⁻¹⁴ | 0.024 |
| refined, 90 | 6.5×10⁻¹⁶ | 1.8×10⁻¹⁶ | 3.4×10⁻¹⁶ | 0.774, 0.70 | 6.4×10⁻¹⁵ | 26 |
| refined, 45 | 1.0×10⁻¹⁵ | 1.9×10⁻¹⁶ | 8.6×10⁻¹⁶ | 0.780, 0.71 | 9.3×10⁻¹⁵ | 15 |

The first three columns are measured by
[far_weighted_defect.py](../solver/inner_conv/far_weighted_defect.py) with F in 200 bits and a float64 X′
([far_weighted_defect.csv](../solver/inner_conv/data/far_weighted_defect.csv)), *numerical evidence*.

- **The test does not close at the stored centre c90_73:** R is 59 times too large (J₀ 45: 42 times). The rows of F
  at powers 30 and above add only 1.7×10⁻¹⁷ to ‖X′PF‖.
- One Newton step with F in 200 bits (`far_weighted_defect.py refine`) gives the refined centre c90_73r, still a
  float64 file. There the test would close, *if* a, b, c, d and a† are what they are at c90_73. They must be computed
  again: the step is 4.6×10⁻¹³ long, and a† K Z̃₂ is about 6×10¹¹.
- The numbers of a, a†, b, c, d and Z below stay. Every margin over ‖F‖ is withdrawn, and "allowed" below leaves out the
  factor G².
- The certificates of A_all.md bound X′F in one norm and are not affected.

`far_weighted_defect.py check` plants a step d of the centre and must find X′(F(x₀ + d) − F(x₀)) = −d (relative error
5×10⁻¹¹), and tests G on random vectors. It fails with `--mutate=plain` (F in place of X′F), `sign`, `omega` and `norm`
(1 + 1/λ² in place of G²).

## Verdict

**The contraction closes at D 100, in H with J₀ 90, with a block of 33 harmonics, columns computed to harmonic M2 = 127,
rows to 141, powers to 102, on a centre of 73 harmonics and 90 powers (ρ 0.04, s 2).** Lemma E gives Z = 0.774 (λ 0.70).
The quadratic test in this section's form allows ‖X′F‖ up to 3.75×10⁻¹⁴, which the stored centre does not meet. J₀ 45
has Z 0.780 and allows 5.45×10⁻¹⁴. The correction gives the test in the right norm, which allows less. The run took 58
min on one thread beside a load of about 20, with a peak of 4.6 GB.

**One number decides: bQ**, the cut of the far harmonics (ν > M2) in the block rows (Lemma D1), times a† ≈ 10⁸. It falls
by e^−0.32 per harmonic of distance k = M2 + 1 − M, which is the decay of the centre at the strip width σ 0.32 where the
bound stays finite (float64, fields cut at 90 harmonics). All other numbers (a, b_N, c, d_N, D2, dH) are fixed by the
centre and ρ and do not change with M2. The contraction closes from M2 109 (J₀ 90) and 115 (J₀ 45) with the measured
float64 numbers; bQ stops dominating b_N at M2 ≈ 112 and 120. The certified strip is narrower (σ ≤ 0.19), and its
constants need M2 160 to 168 and rows to 225 (section 5 of [A_far_weighted_block.md](A_far_weighted_block.md); the
forecast of its section 7 is at M2 160 and 167).

The sum norm (ℓ¹) does not close until k ≈ 150 (M2 ≈ 182 at M 33) and then with Z 0.985 (0.96 for k ≥ 165): a† is
1.6×10⁸ and the strip is narrower (the bound is infinite from σ 0.22). The weighted norm is better by 74 harmonics.

## The table (D 100, ρ 0.04, J 90, s 2, block M 33, N1 102, centre M 73)

d_N and D2 are norms **on the section** (finite sets of columns and rows), not on H. d = √(d_N² + D2² + dH²).

| | J₀ 90, M2 109 | J₀ 90, M2 127 | J₀ 45, M2 109 | J₀ 45, M2 127 |
|---|---|---|---|---|
| a (block to block) | 2.73e-7 | 2.68e-7 | 1.99e-7 | 1.95e-7 |
| a† (inverse of the block, l2) | 8.90e7 | 8.90e7 | 6.52e7 | 6.52e7 |
| b_N (columns ν ≤ M2, operator norm) | 0.5447 | 0.5447 | 0.5422 | 0.5422 |
| bQ (D1, ν > M2) | 1.360 | 0.00429 | 14.97 | 0.0969 |
| b = √(b_N² + bQ²) | 1.465 | 0.5447 | 14.98 | 0.5508 |
| c (block rows to rows outside, incl. ω) | 0.0707 | 0.0707 | 0.0711 | 0.0711 |
| d_N (on the section, ν ≤ M2) | 0.3524 | 0.3524 | 0.3517 | 0.3517 |
| D2 (on the section, ν₁ 109) | 0.1619 | 0.1619 | 0.1630 | 0.1630 |
| dH (Lemma C, powers ≥ 92) | 0.6114 | 0.6114 | 0.6185 | 0.6185 |
| d | 0.7241 | 0.7241 | 0.7300 | 0.7300 |
| b·c < (1−a)(1−d) | 0.104 < 0.276 | 0.0385 < 0.276 | 1.065 < 0.270 | 0.0391 < 0.270 |
| closes; Z (max norm), λ | yes; 0.8466, 1.73 | yes; 0.7739, 0.70 | no; 1.46, – | yes; 0.7802, 0.71 |
| ‖X′F‖ allowed, K 89.96 / 45.17 | 1.73e-14 | 3.75e-14 | – | 5.45e-14 |
| same with 1.22 on a† | 1.42e-14 | 3.08e-14 | – | 4.47e-14 |
| ‖X′F‖ at c90_73 | 4.6e-13 | 4.6e-13 | 4.8e-13 | 4.8e-13 |

- D2 at M2 127 is the value at ν₁ = 109, an upper bound since D2 falls with ν₁. Z (sum norm combination) agrees with Z
  (max) to 4×10⁻⁵ in every column.
- The largest b_N column is 0.49, at power 91 (the first power above the block), harmonic ±1. The largest contribution
  to b is bQ below M2 ≈ 112 (J₀ 90) and b_N above.
- The test is Lemma E (b·c < (1−a)(1−d)) with K = 89.96 and 45.17, the suprema over all n from the review
  ([A_far_weighted_lemmas_review.md](A_far_weighted_lemmas_review.md)). The allowed ‖X′F‖ is (1−Z)²/(2 a† K Z̃₂);
  with K 88.55 and 44.72 it would be 1.6% higher. The factor 1.22 is the review's bound on the cost of a† being an l2
  norm on the real coordinates of μ > 0 while Z̃₂ uses |Y|_w + |ω|. The earlier √3 is dropped: nothing here shows it
  applies.
- Measured bQ at M2 115 and 121 (`far_weighted_whole.py scan` on the M2 127 constants; M2 109 and 127 agree with the
  runs to four digits): J₀ 90: 0.199 and 0.0292; J₀ 45: 2.79 and 0.520. At J₀ 45, M2 115 closes (Z 0.944) but allows
  only 2.9×10⁻¹⁵ (with 1.22).
- The decay e^−0.32 per harmonic was read from the cut on the M 73 centre at k 70 to 85 (M2 103 to 118). Over M2 109
  to 127 the measured bQ falls 317-fold, which is e^−0.320 per harmonic (J₀ 45: e^−0.28, σ 0.28).
- Between M2 109 and 127, b_N, c, d_N and dH are equal to 14 digits; a changes by 2%. Between M2 57 and 109 d_N is
  equal to 12.

## What each norm leaves out (norms on the section are lower bounds of the true ones)

- a, a†, b_N, c, d_N: float64 matrices, no enclosure. A proof needs ball entries and a certified σ_min of the block. c
  and d_N cover rows to harmonic 123 (141 at M2 127) and powers to 102 only; the proof adds the tail rows.
- b_N: the block rows in full, columns ν ≤ M2. The columns ν > M2 are bQ, which a proof must bound with the tail of
  the centre past harmonic 73 (about 10⁻¹³), since σ 0.32 is near its decay rate.
- bQ: needs the centre analytic in a strip of width ≥ σ, with fields cut at 90 harmonics (more harmonics hold rounding
  noise that e^{σ|μ|} amplifies: Op_σ went infinite at σ 0.26 with 123 harmonics, 0.34 with 90).
- D2: the finite section of the symbol (140 harmonics, 100 powers); the proof adds the omitted powers and harmonics.
- dH: Lemma C from the multiplier norms of the finite fields; the proof adds the centre's tails beyond J and L.
- d_N covers input columns ν ≤ M2 at powers ≤ 91, both signs; D2 the inputs ν > M2 at powers ≤ 91 into rows outside
  the block; dH the inputs at powers ≥ 92 into all rows. Images of the regions need not be orthogonal, so d is the
  root sum of squares, a valid upper bound; the 3×3 matrix of region norms was not needed, since the contraction closes
  with it.

## Sensitivity (block alone at M2 35, D1 and Lemma C at each M2; D2 left at its ρ 0.04 value)

- ρ 0.035: a† 1.77e9, first M2 that closes 103, allowed ‖X′F‖ (1.22) 1.3e-16, ‖F‖ 2.70e-15.
- ρ 0.040: a† 8.90e7, M2 109, allowed 1.4e-14, ‖F‖ 2.08e-15.
- ρ 0.045: a† 9.80e6, M2 133, allowed 2.1e-13, ‖F‖ 1.74e-13.
- ρ 0.050: a† 1.75e6, M2 199, allowed 1.7e-13, ‖F‖ 1.14e-10.

At J₀ 45, ρ 0.05 never closes up to M2 259. a† falls fast with ρ, but the strip narrows: the best σ of D1 at M2 109 is
0.36, 0.32, 0.22 and 0.12 at ρ 0.035 to 0.05 (J₀ 90), so M2 grows. The centre (M 73) is not converged at the larger ρ:
‖F‖ is 1.7×10⁻¹³ at 0.045 and 1.1×10⁻¹⁰ at 0.05. At ρ 0.035 a† leaves the least room. ‖X′F‖ was measured at ρ 0.04
only. The block alone was
used, so b_N, c, d_N and dH are those of M2 35 (they do not depend on M2, see above); D2 is the ρ 0.04 value.

Not run: J 120 (needs a larger centre), D 125, the comb weight Jp 20 / Jm 90, block sizes M 45, 57 and 73 (a†, b_N, c,
d_N do not depend on M: a† was 8.9×10⁷ at M 13, 33 and 45; but a larger block moves k = M2 + 1 − M down, so M2 must
grow by the same number), the K bound (the rigorous constants that depend on the centre only are in
[A_far_weighted_cert.md](A_far_weighted_cert.md)).

## Lowest D: forecast only, no new run

The entry that grows fastest as D falls is dH, the far operator of Lemma C. From the table of
[A_far_weighted.md](A_far_weighted.md) it is 0.611 at D 100, 0.75 at D 75, 0.9 at D 59, 1.03 at D 50 and 1.24 at D 40;
below about D 55 the far operator needs an inverse in either norm. `far_weighted_whole.py lowd` holds a, a†, b, c, d_N
and D2 at the M2 127 run and moves dH (linear in D between the note's points),
[far_weighted_whole_lowd.csv](../solver/inner_conv/data/far_weighted_whole_lowd.csv):

- D 100, 80, 75, 70, 65, 59: dH 0.611, 0.72, 0.75, 0.80, 0.85, 0.90.
- Z (J₀ 90): 0.774, 0.863, 0.888, 0.930, 0.974, 1.018.
- Allowed ‖X′F‖ with 1.22 (J₀ 90): 3.1e-14, 1.1e-14, 7.6e-15, 2.9e-15, 4.1e-16, 0.

The allowance falls as (1−Z)², and Z reaches 1 near D 60. How low D can go depends on the ‖X′F‖ of a centre at each D,
which is not known. a† at lower D is unknown (at D 100 it falls ×0.11 from ρ 0.040 to 0.045, table above), so ρ would
have to be re-chosen, and each lower D needs a new centre.

## Controls

`far_weighted_whole.py check` exits 0 on the base and 1 with each of `--mutate=drop` (the far harmonics left out of
b), `colnorm` (the largest column in place of the operator norm), `noweight` (weight 1) and `noharm` (a harmonic of
the centre removed). The M 13 control of [A_far_weighted_lemmas.md](A_far_weighted_lemmas.md): c 0.0902, d_N 0.518 and
dH 0.611 reproduce; a† is 8.90e7 against the note's 9.7e7, and b_N is 41.3 in H (the note's 173 is an ℓ¹ column, not
reproduced).
