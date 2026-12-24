# Review of the second certificate for every real e in [0, 1/2000] (#361, #89)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-24. Under review: [A_all_box_second.md](A_all_box_second.md)
and `solver/inner_conv/nk_box_second.py` at 83eee7bdd, with the records of I361-box-second-macm3 (raw-data commit
843bd052c). Points 1 to 7 and 9 were worked out before `nk_box.py`, `nk_point.py` and section 7 of
[A_all.md](A_all.md) were read; point 8 after.

## Verdict

**I found no wrong bound and no wrong statement.** Every quantity I could recompute with code that shares nothing with
the program agrees with it (point 7), and each of those checks fails when broken. Not recomputed: the block inverse and
the columns that depend on it at J = 60 (n = 3173), the FLINT and arb parts, and the BLAS of the machines. Eight places
in the note are right but badly explained, and three small changes to the program alter no number (last section).
Section 13's first two points on the first program are closed since 83eee7bdd (point 8).

| point | verdict |
|---|---|
| 1 the system | right; the smoothness paragraph of section 3 needs one sentence |
| 2 the Newton–Kantorovich inequalities | right; both radii recomputed for the four intervals |
| 3 interpolation in e | right but badly explained |
| 4 what the block leaves out | right; Lemmas 7 and 8 re-derived and equal |
| 5 the defect Y₀ | right but badly explained; Y₀ is a bound 10² to 10³ times what it bounds |
| 6 the arithmetic | right but badly explained (the count n) |
| 7 own check | `nk_box_second_check.py`, 8 commands, each with a mutation that fails |
| 8 section 13 | points 3, 4, 6 fair; 1, 2 fair then, closed now; 5 holds for this program too |
| 9 faulty copies | 25 copies; at J = 12 four print the lines of the program (reasons below) |

## 1. The system: right

The equations of section 1 are those of section 1 of A_all.md. From 2Tc = c·uE one gets c(2TY + uEY) = 2T(cY) and
c((2T+1)Z + uEZ) = (2T+1)(cZ), the divergence form there. Multiplying the E equation by 1 − e gives
(1 − e + e(2T+2))E = (1 − e)P + e·uE(P − E), which is δ_E of Lemma 1. I wrote the recursion again from section 1 of
A_all.md (c, then Z(p−1), P, E, Φ, power by power, on scaled coefficients), without the note's operators. The centre
of the record satisfies it: rows p ≤ 100, |μ| ≤ 132, at e = 0, 1/4000, 1/2000, ‖Y − Φ(Y)‖ = 2.3×10⁻¹⁵, 3.3×10⁻¹⁵,
3.3×10⁻¹⁵ (float64 noise; 2.5×10⁻¹⁶ of it on rows 71 to 100), time shift 0 exactly; with e dropped from my system it is 1.1×10⁻² at e = 1/4000 (exit 1).

*Analytic where used.* A and B have poles only for ω on the imaginary axis. The ball of Lemma 9 has |δω| ≤ 1 against
ω ≥ 3.8, and the majorant of E closes at radius 1, so F is analytic on a ball far larger than r* = 10⁻⁶. The factor
1/(1 + e₁(2p+2)) matters only for real e ≥ 0 outside the block (|·| ≤ 1) and for p ≤ J + 1 on the disc (point 3).

*Phase.* Y(0,1) + Y(0,−1) = 0 fixes θ → θ + θ₀: the row's derivative along the generator iμY is 2|Y(0,1)|, and |Y(0,1)|
= 2.72 at both ends, so the row is transversal. *Real.* S commutes with A, B, 𝒟, ∫ and the products for real e (checked
term by term, for the one formal solution), S is an isometry, S x̄ = x̄ is asserted, and uniqueness in the complex ball
gives Sx = x. Right.

*Wording.* Section 3 says every bound "is continuous in σ". This needs one sentence: the weight e^{σ|μ|} is
submultiplicative and commutes with A, B, 𝒟, ∫; a far column's weighted bound is the sum of Φ^abs(p, s)e^{σ|s|} over
finitely many s for p ≤ J_w, and the powers above J_w are covered by the room between ρ and ρ′.

## 2. The inequalities: right

The form is Y₀ + (Z − 1)r + Z₂r²/2 < 0 and Z + Z₂r < 1 on r ≤ r*. The first bounds ‖T(v)‖ for T(v) = v − A†F(x̄ + v)
(Y₀ + Zr + Z₂r²/2 ≤ r), the second the Lipschitz constant of T. Then r_min = 2Y₀/(1 − Z + √((1−Z)² − 2Z₂Y₀)) (1 + 10⁻⁶)
and r_max = min(r*, 0.999(1 − Z)/Z₂). The quadratic's larger root is about twice r_max; the contraction condition is
what limits uniqueness. I recomputed both radii from the records' Y₀, Z, Z₂ and tested the polynomial and Z + Z₂r in
arb (200 bits) at both radii:

| interval | Y₀ | Z | Z₂ | r_min here | r_min note | r_max here | r_max note |
|---|---|---|---|---|---|---|---|
| [0, 1/8000] | 8.043×10⁻¹³ | 0.71205 | 1.8398×10⁹ | 2.8186×10⁻¹² | 2.82×10⁻¹² | 1.5635×10⁻¹⁰ | 1.56×10⁻¹⁰ |
| [1/8000, 1/4000] | 8.061×10⁻¹³ | 0.72461 | 2.0151×10⁹ | 2.9592×10⁻¹² | 2.96×10⁻¹² | 1.3653×10⁻¹⁰ | 1.36×10⁻¹⁰ |
| [1/4000, 3/8000] | 8.074×10⁻¹³ | 0.73729 | 2.2174×10⁹ | 3.1144×10⁻¹² | 3.12×10⁻¹² | 1.1836×10⁻¹⁰ | 1.18×10⁻¹⁰ |
| [3/8000, 1/2000] | 8.083×10⁻¹³ | 0.75009 | 2.4546×10⁹ | 3.2874×10⁻¹² | 3.29×10⁻¹² | 1.0171×10⁻¹⁰ | 1.01×10⁻¹⁰ |

The note's table, 3.29×10⁻¹² and 1.01×10⁻¹⁰ are the largest r_min and the smallest r_max, rounded to the safe side. Z₂ is
valid for ‖v‖ ≤ r* = 10⁻⁶, which holds r_max. Lemma 9's Cauchy step is right: its terms satisfy
k(k−1)r*^{k−2}(s − r*)² ≤ 2s^k for every k ≥ 2 and r* (equality at k = 2 and r* = 0), and each term is a k-linear map with a norm
bound, so no polarization constant enters. The note should say that (edit 3). Z₂/a† = 757 against a measured
‖D²Φ(h, h)‖ of at most 3.53 (point 7): the radii have a factor of 10² of room.

## 3. Interpolation in e: right but badly explained

For g analytic with ‖g‖ ≤ M on |t| ≤ r > 1 and I_p g its interpolant at p + 1 nodes: g = Σgₖtᵏ, ‖gₖ‖ ≤ Mr⁻ᵏ, I_p keeps
the degrees up to p, so g − I_p g = τ − I_pτ with ‖τ‖ ≤ Mr^{−(p+1)}/(1 − 1/r) on |t| ≤ 1, and ‖g − I_p g‖ ≤ (1 + Λ)‖τ‖.
That is Lemma 5. Constant by constant, at J = 60 on [3/8000, 1/2000]:

| constant | here | program |
|---|---|---|
| p + 1 = nodes | 8 | `PD + 1` |
| r = 2×10⁻³/h | 32 | 32 |
| r⁻⁸/(1 − 1/r) | 9.39×10⁻¹³ | in `tau` |
| Λ, 8 Chebyshev nodes | 2.2870 (grid of 4×10⁵) | 2.2926 (grid of 2×10⁴, Markov correction 1/(1 − 49×10⁻⁴/2)) |
| M | 114.9 (columns), 70.3 (ω) | `Mh`, `Mw` |
| τ | 1.08×10⁻¹⁰ | 1.08×10⁻¹⁰ |
| a†(1 + Λ)τ | 3.24×10⁶ × 3.29 × 1.08×10⁻¹⁰ = 1.15×10⁻³ | `interp` 1.15×10⁻³ |

The Markov step is right: L = Σ|ℓᵢ| equals a polynomial of degree 7 with fixed signs on each piece, bounded by Λ, so
|L′| ≤ 49Λ. Measured at J = 12: the interpolant of 13 columns at 21 values of t is within 3.7×10⁻¹² (the noise of my
differences) of the columns, against (1 + Λ)τ = 2.7×10⁻¹⁰; with one node the error is 3.3×10⁻³ (exit 1).

*Analytic on the disc.* What is interpolated is P DΦ h on the rows p ≤ J, a finite recursion; each row is rational in e
and ω̄(t). The poles of 𝒟 at e = −1/(2p+1) matter for p ≤ J + 1 = 61 only, so the nearest is −8.1×10⁻³, and the disc
|e − m| ≤ 2×10⁻³ stays right of −1.6×10⁻³; Lemma 4's test ε₁(2J+4) < 1 reads 0.30 on the worst interval. The factor
1 + e(2p+1) does not grow into the bound: α = (1/√(1+ω₀²) + ε)/(1 − q) holds for every p, since (2p+1)/|2p+1+iμω| ≤ 1.
On circles of complex t at J = 12 the column norms reach 4.4 (ω: 5.4) against M = 86.9 (67.9), and a circle through
the pole at e = −1/23 gives 9×10¹² (exit 1). *Powers above J_w* are not interpolated. For p ≤ J_w the absolute
recursion bounds every t at once; above, Σ_{p>J_w}|f_p|ρᵖ ≤ (ρ/ρ′)^{J_w+1}‖f‖_{ρ′}, and a unit h at power q has ρ′-norm
(ρ′/ρ)^q, giving (5/6)^{J_w+1−q}C′ with C′ = 149 (Lemma 3 at ρ′ = 3/64, Lemma 1 closes there). At q = 61 this is 0.10
of the 0.405 tail. The note should say that M bounds the whole column, not only its block rows (edit 1).

## 4. What the block leaves out: right

Derived before reading the program. *Far powers* q ≥ J + 2: dE, dP start at power q, so ∫ costs ρ/(2(q+1)) ≤ ρ/(2(J+3));
dZ starts at q − 1, so A acts on powers ≥ J + 1 with |(1 + e(2p+1))/(2p+1+iμω)| ≤ 1/(2J+3) + e; P DΦ h = 0 since the
lowest row reached is q − 1 > J. *Far harmonics* |ν| > ν₁, p ≤ J + 1: the recursion sees ν only through |μ| = |ν + s|
in 1/(2p+1+iμω) and 1/(2p+2+iμω), and |ν + s| ≥ ν₁ + 1 − |s|; a block row needs |s| ≥ |ν| − M. *ω column*: ∂_ωB and
∂_ωA are −iμ/(2p+k+iμω) times the term, so factor 1/ω. *Paths that leave and return*: DΦ is the derivative of the whole
recursion, so they are inside every computed column (to harmonic L, the rest in `lost`). Both lemmas equal mine; the
program's `far_j`, `far_mu` and `colbound_w` are those formulas. The columns cover everything: (q ≤ J + 1, |ν| ≤ ν₁)
computed, (q ≤ J + 1, |ν| > ν₁) Lemma 8, q ≥ J + 2 Lemma 7, ν < 0 by S.

Measured, with my code: the four columns of the full-size record that A does not reach (powers 62 and 72, harmonic 103)
have my norms equal to the program's measured ones to 1.7×10⁻¹¹, against bounds 0.511 and 0.0227 (the powers
reach 79% of their bound). The ω column at J = 60: measured 4×10⁻¹², bound 9×10⁻⁴. Slaved fields (Lemma 1), my fields
of the centre's Y against its stored c, E, Z at e = 1/2000, ρ-norm: c 7.8×10⁻¹⁷ against 2.0×10⁻¹⁵ enclosed, E
1.4×10⁻¹⁴ against 2.4×10⁻¹⁴, Z 2.5×10⁻¹⁴ (half of it my float noise) against 1.9×10⁻¹². The enclosure of E is within a factor 1.7.

## 5. The defect Y₀: right but badly explained

*Exact*: the centre's coefficients (integers on 2⁻¹²⁸), their t-shift and cut to degree 7 (rounded once, to integers),
every product (fmpz_poly), the arrays δ_c, δ_Z, δ_E, δ_Y and P̄ with their scales (den·2^{2S}·ρ-denominators). *Rounded*:
their conversion to float (`l1`, ×(1 + 10⁻¹²)), the division of δ_c by 2pρ, f = A₀δ_Y in complex128, A_i (float
matrices, used as the exact numbers they are), the products A_i f (γ_{n+20}), and every sum and scalar formula (×(1+10⁻⁹)).
I recomputed δ_c, δ_Z, δ_E in exact Python integers at the ends, from the centre file only:

PENDING-DEFECTS

α₀η_∞ is 7.85×10⁻¹³ of Y₀ = 8.08×10⁻¹³. It is α₀ ≥ ‖A‖ times η_∞ = (‖c̄‖ + ε_c)ε_Z + ε_c‖Z̄‖ on all powers: the bound of
the part of F(x̄) that the stored slaved fields c̄, Z̄ hide, not a defect of the centre. ε_Z = β‖Y‖ε_c + γ‖δ_Z‖ takes
γ = 1/(2ρ) = 12.8, the value at power 0, though δ_Z sits at powers ≥ 71, where 1/(ρ(2p+2)) = 0.18. Measured: ‖Z − Z̄‖ ≤
2.5×10⁻¹⁴ against 1.9×10⁻¹² enclosed (1.2×10⁻¹⁴ of it on rows 71 to 100, the cut at J_c; the rest is my float noise on
entries of size 10), and my residual ‖F(x̄)‖ is 3×10⁻¹⁵ (point 1). So Y₀ is 10² to 10³ times what it bounds. The sentence of
section 12, "Y₀ is almost all α₀η_∞, the cut of the center at power J_c", is right; a γ per power would cut Y₀, and r_min
with it, by a factor of about 25, and nothing needs it (edit 2).

## 6. The arithmetic: right but badly explained

Float64 results used in a bound, and what covers them: norms of integer arrays (×(1 + 10⁻¹²)); Σ over coefficients for
sup in t (`sup_field`: Σ|a_k|, no midpoint); the scalar formulas of Lemmas 1, 3, 3a, 6, 7, 9 (×(1 + 10⁻⁹), about 20 flops);
`diff` of two column bounds (+4×10⁻¹⁵ of the larger); the Lebesgue constant (Markov); A_i and a† (column sums of Σ|A_i|,
×UP); the block products (γ_{2n+20}|A||D|, 2n + 20 covers the complex constant √2γ_{n+2}); the interpolation of the
nodes (γ_{2P_D+20}Σ|W||Φ|); the recursions at nodes and the absolute one (γ_g with g = 4(J_w+3)(2·132 + J_w + 20)). Then
Z, Y₀, Z₂ go to arb as exact floats. I found no max, min or abs over a midpoint: e is bounded by the interval's upper end,
ω by w₀ − Σ|w_k| (a lower bound), α by that bound, field norms by Σ|a_k|. `arb(...).mid()` appears only in printing.

*The count n.* "n counts the rounding operations along the longest path" is right for a reason the note does not give:
the recursion for dΦ is linear in its states (dE, dc, dZ, dP) and its coefficients (c, E, Z, Y) are inputs, so each
term of the result passes through one chain, and the factor is (1 + δ)^k with k at most the chain's operations, 4(J_w + 3)
steps of at most 2L + J_w + 20 flops. A recursion that multiplied two computed states would need the tree's size instead.
It should say so (edit 4). The effect is small: the rounding part of Z is 1.1×10⁻⁵ of 0.75.

*Test.* 40 × 40 complex matrices, entries over 6 decades, sums of four products, against mpmath at 700 bits: the largest
error is 0.10 of γ_{2n+20}|M||N| (entries of one size: 0.01). With one entry wrong by 10⁻¹² where the bound is 7×10⁻¹³ the
ratio is 1.47 (exit 1). The bound assumes a conventional product (no Strassen, no 3M); the note says so.

## 7. My check: `solver/inner_conv/nk_box_second_check.py`

It reads the centre file and the program's records, and nothing else from it. It rebuilds the system of section 1 (point
1), Φ, its derivative by a fourth-order difference, the block with the time-shift row, its inverse at four Chebyshev
nodes (A is the polynomial through them), and the norms of columns of 1 − A DF. Sizes: J = 12, M = 11, ν₁ = 91, L = 131,
J_w = 100 (record `small2`), and J = 60 for the columns A does not reach.

PENDING-CHECKS

## 8. Section 13

Read at 83eee7bdd. Points 1 and 2 were fair at bcf7dbd99 and are closed by 83eee7bdd.
1. *q of E on the ball*: `nk_point.py:43–44` now compute the constant on the whole ball (q1) and assert q1(1 + 10⁻⁹) ≤ q;
   `nk_box.py margin` repeats it at every node. I rederived q1 from Φ′ = H(Z₁B(W·I k) + R₁k): ‖W′‖ ≤ ‖W‖g, ‖Z′ − Z‖ ≤
   ‖W‖(g − 1)/ρ, P′ − P = (e/2)u(Z′² − Z²), ‖P′ − 2E′‖ ≤ ‖P − 2E‖ + ΔP + 2ε. The terms equal the code's. Closed.
2. *`assert` under -O*: `nk_point.py:28` refuses `-O`, and `nk_box.py` imports it. Closed.
3. *float64 X′(e)*: fair. `nk_box.py` adds 20K·2.3×10⁻¹⁶ΣX_k(2 + Op) to τ_V and τ_F, which covers K terms of rounding.
4. *τ not derived*: fair; an admission, not a finding. I did not derive τ either.
5. *Chain of float products*: fair, and the same holds here: `nk_point.py:219` bounds the chain by g4·(2m+6), this program's
   γ_n by a path length. Neither note proves it (point 6 gives the argument for this one). The list "Shared" in section 13
   should have it.
6. *Verdict in float64*: fair. Here `Z` and Y₀ are floats too, but the polynomial test is in arb on those exact floats.

## 9. Faulty copies: `nk_box_second_faults.py`

PENDING-FAULTS

## Edits

PENDING-EDITS
