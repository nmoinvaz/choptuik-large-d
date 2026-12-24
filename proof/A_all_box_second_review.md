# Review of the second certificate for every real e in [0, 1/2000] (#361, #89)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-24. Under review:
[A_all_box_second.md](A_all_box_second.md) and `solver/inner_conv/nk_box_second.py` at 83eee7bdd, with the records of
I361-box-second-macm3 (raw-data commit 843bd052c). Point 8 was written after reading `nk_box.py` and `nk_point.py`.

## Verdict

**I found no wrong bound and no wrong statement.** Every quantity I could recompute with code that shares nothing with
the program agrees with it (point 7), and each of those checks fails when broken. Not recomputed: the block inverse and
the columns that depend on it at J = 60 (n = 3173), the FLINT and arb parts, and the BLAS of the machines. Six places in
the note are right but badly explained, and three small changes to the program alter no number (last section).

| point | verdict |
|---|---|
| 1, 2 the system; the Newton–Kantorovich inequalities | right; both radii recomputed for the four intervals |
| 3 interpolation in e | right but badly explained |
| 4 what the block leaves out | right; Lemmas 7 and 8 re-derived and equal |
| 5 the defect Y₀ | right but badly explained; Y₀ is a bound 10² to 10³ times what it bounds |
| 6 the arithmetic | right but badly explained (the count n) |
| 7 own check | `nk_box_second_check.py`, 9 commands, each with a mutation that fails |
| 8 section 13 | points 3, 4, 6 fair; 1 and 2 fair then, closed now; 5 holds for this program too |
| 9 faulty copies | 25 copies; at J = 12 four print the lines of the program (reasons below) |

## 1. The system: right

The equations are those of section 1 of A_all.md. From 2Tc = c·uE one gets c(2TY + uEY) = 2T(cY) and c((2T+1)Z + uEZ) =
(2T+1)(cZ), the divergence form there. Multiplying the E equation by 1 − e gives (1 − e + e(2T+2))E = (1 − e)P + e·uE(P
− E), the δ_E of Lemma 1. I wrote the recursion again from A_all.md (c, Z(p−1), P, E, Φ, power by power, on scaled
coefficients). The centre of the record satisfies it: rows p ≤ 100, |μ| ≤ 132, at e = 0, 1/4000, 1/2000, ‖Y − Φ(Y)‖ =
2.3, 3.3, 3.3×10⁻¹⁵ (float64 noise; 2.5×10⁻¹⁶ of it on rows 71 to 100), the time shift exactly 0.

*Analytic where used.* A and B have poles only for ω on the imaginary axis; the majorant of Lemma 9 closes at radius 1
against ω ≥ 3.8, so F is analytic on a ball far larger than r* = 10⁻⁶. 1/(1 + e₁(2p+2)) is bounded by 1 at real e ≥ 0.
*Phase.* Y(0,1) + Y(0,−1) = 0 fixes θ → θ + θ₀: the row's derivative along the generator iμY is 2|Y(0,1)| = 5.44 at both
ends. *Real.* S commutes with A, B, 𝒟, ∫ and the products for real e, S is an isometry, S x̄ = x̄ is asserted, and
uniqueness in the complex ball gives Sx = x. The smoothness paragraph of section 3 wants one sentence (edit 5).

## 2. The inequalities: right

The form is Y₀ + (Z − 1)r + Z₂r²/2 < 0 and Z + Z₂r < 1 on r ≤ r*: the first bounds ‖T(v)‖ for T(v) = v − A†F(x̄ + v),
the second its Lipschitz constant. Then r_min = 2Y₀/(1 − Z + √((1−Z)² − 2Z₂Y₀))·(1 + 10⁻⁶) and r_max = min(r*, 0.999(1 −
Z)/Z₂); the quadratic's larger root is twice r_max, and the contraction condition limits uniqueness. Recomputed from the
records' Y₀, Z, Z₂, with the polynomial and Z + Z₂r tested in arb at both radii:

| interval | Y₀ | Z | Z₂ | r_min here / note | r_max here / note |
|---|---|---|---|---|---|
| [0, 1/8000] | 8.043×10⁻¹³ | 0.71205 | 1.8398×10⁹ | 2.8186×10⁻¹² / 2.82×10⁻¹² | 1.5635×10⁻¹⁰ / 1.56×10⁻¹⁰ |
| [1/8000, 1/4000] | 8.061×10⁻¹³ | 0.72461 | 2.0151×10⁹ | 2.9592×10⁻¹² / 2.96×10⁻¹² | 1.3653×10⁻¹⁰ / 1.36×10⁻¹⁰ |
| [1/4000, 3/8000] | 8.074×10⁻¹³ | 0.73729 | 2.2174×10⁹ | 3.1144×10⁻¹² / 3.12×10⁻¹² | 1.1836×10⁻¹⁰ / 1.18×10⁻¹⁰ |
| [3/8000, 1/2000] | 8.083×10⁻¹³ | 0.75009 | 2.4546×10⁹ | 3.2874×10⁻¹² / 3.29×10⁻¹² | 1.0171×10⁻¹⁰ / 1.01×10⁻¹⁰ |

3.29×10⁻¹² and 1.01×10⁻¹⁰ are the largest r_min and the smallest r_max, rounded to the safe side; Z₂ holds for ‖v‖ ≤ r*
= 10⁻⁶ ≥ r_max. Lemma 9's Cauchy step is right: k(k−1)r*^{k−2}(s − r*)² ≤ 2s^k for every k ≥ 2 and r* (equality at k =
2, r* = 0), and each term is a k-linear map with a norm bound, so no polarization constant enters (edit 3). Z₂/a† = 757
against a measured ‖D²Φ(h, h)‖ of at most 3.53 (point 7): the radii have a factor of 10² to spare.

## 3. Interpolation in e: right but badly explained

For g analytic with ‖g‖ ≤ M on |t| ≤ r > 1 and I_p g its interpolant at p + 1 nodes: g = Σgₖtᵏ, ‖gₖ‖ ≤ Mr⁻ᵏ, I_p keeps
the degrees up to p, so g − I_p g = τ − I_pτ with ‖τ‖ ≤ Mr^{−(p+1)}/(1 − 1/r) on |t| ≤ 1, and ‖g − I_p g‖ ≤ (1 + Λ)‖τ‖.
That is Lemma 5. Constant by constant, J = 60, [3/8000, 1/2000]: 8 nodes, r = 2×10⁻³/h = 32, r⁻⁸/(1 − 1/r) = 9.39×10⁻¹³,
M = 114.9 (columns) and 70.3 (ω), τ = 1.08×10⁻¹⁰, as printed. Λ is 2.2870 on a grid of 4×10⁵ points and 2.2926 in the
program (grid of 2×10⁴, divided by 1 − 49×10⁻⁴/2: L = Σ|ℓᵢ| is a degree-7 polynomial with fixed signs on each piece,
bounded by Λ, so |L′| ≤ 49Λ). a†(1 + Λ)τ = 3.24×10⁶ × 3.29 × 1.08×10⁻¹⁰ = 1.15×10⁻³, the printed `interp`. At J = 12 the
interpolant is within 3.7×10⁻¹² (my noise) of 13 columns at 21 values of t, against 2.7×10⁻¹⁰; with one node 3.3×10⁻³.

*Analytic on the disc.* What is interpolated is P DΦ h on rows p ≤ J, a finite recursion, rational in e and ω̄(t). The
poles of 𝒟 at e = −1/(2p+1) matter for p ≤ J + 1 only, the nearest at −8.1×10⁻³, and the disc |e − m| ≤ 2×10⁻³ stays
right of −2×10⁻³; Lemma 4's test ε₁(2J+4) < 1 reads 0.30 on the worst interval. The factor 1 + e(2p+1) does not grow
into a bound: α = (1/√(1+ω₀²) + ε)/(1 − q) holds for every p, since (2p+1)/|2p+1+iμω| ≤ 1. On circles in complex t at J
= 12 the column norms reach 4.4 (ω: 5.4) against M = 86.9 (67.9); a circle through the pole at e = −1/23 gives 9×10¹²
(exit 1). *Powers above J_w* are not interpolated: for p ≤ J_w the absolute recursion bounds every t at once; above,
Σ_{p>J_w}|f_p|ρᵖ ≤ (ρ/ρ′)^{J_w+1}‖f‖_{ρ′}, a unit h at power q has ρ′-norm (ρ′/ρ)^q, and the bound is (5/6)^{J_w+1−q}C′
with C′ = 149 (Lemma 3 at ρ′ = 3/64). At q = 61 that is 0.10 of the 0.405 tail. Edit 1 says that M bounds the whole
column.

## 4. What the block leaves out: right

Derived before reading the program. *Far powers* q ≥ J + 2: dE and dP start at power q, so ∫ costs ρ/(2(q+1)) ≤
ρ/(2(J+3)); dZ starts at q − 1, so A acts on powers ≥ J + 1, where |(1 + e(2p+1))/(2p+1+iμω)| ≤ 1/(2J+3) + e; P DΦ h = 0
since the lowest row reached is q − 1 > J. *Far harmonics* |ν| > ν₁, p ≤ J + 1: the recursion sees ν only through |μ| =
|ν + s| in 1/(2p+1+iμω) and 1/(2p+2+iμω), and |ν + s| ≥ ν₁ + 1 − |s|; a block row needs |s| ≥ |ν| − M. *ω column*: ∂_ωB
and ∂_ωA are −iμ/(2p+k+iμω) times the term, a factor 1/ω. *Paths that leave and return* are inside every computed
column, which is the derivative of the whole recursion (to harmonic L; the rest is `lost`). The program's formulas are
these. Every column is covered: (q ≤ J + 1,
|ν| ≤ ν₁) computed, (q ≤ J + 1, |ν| > ν₁) Lemma 8, q ≥ J + 2 Lemma 7, ν < 0 by S.

Measured with my code: the four columns of the J = 60 record that A does not reach (powers 62 and 72, harmonics 5 to
103) have norms equal to the program's to 1.7×10⁻¹¹, against bounds 0.511 and 0.0227 (the powers reach 79% of theirs);
the ω column 4×10⁻¹² against 9×10⁻⁴. Slaved fields (Lemma 1): my fields of the centre's Y against its stored c, E, Z at
e = 1/2000, ρ-norm: c 7.8×10⁻¹⁷ (enclosed 2.0×10⁻¹⁵), E 1.4×10⁻¹⁴ (2.4×10⁻¹⁴), Z 2.5×10⁻¹⁴, half of it my float noise
(1.9×10⁻¹²).

## 5. The defect Y₀: right but badly explained

*Exact*: the centre (integers on 2⁻¹²⁸), its t-shift cut to degree 7 and rounded once to integers, every product
(fmpz_poly), and so the arrays δ_c, δ_Z, δ_E, δ_Y, P̄ with their integer scales. *Rounded*: their conversion to float
(`l1`, ×(1 + 10⁻¹²)), the division by 2pρ, f = A₀δ_Y in complex128, the products A_i f (γ_{n+20}; A_i are float matrices
used as the exact numbers they are), and every sum and scalar formula (×(1 + 10⁻⁹)). I recomputed the δ's in exact
Python integers at three ends, from the centre file only:

| e (interval, t) | δ_c here / program | δ_Z here / program | δ_E here / program | ‖A δ_Y‖ here / program |
|---|---|---|---|---|
| 0 (0, −1) | 1.631×10⁻¹⁷ / 1.63×10⁻¹⁷ | 1.075×10⁻¹³ / 1.08×10⁻¹³ | 9.625×10⁻¹⁵ / 9.69×10⁻¹⁵ | 1.987×10⁻¹⁶ / 2.00×10⁻¹⁶ |
| 1/4000 (1, +1) | 1.546×10⁻¹⁷ / 1.59×10⁻¹⁷ | 1.029×10⁻¹³ / 1.05×10⁻¹³ | 9.578×10⁻¹⁵ / 9.67×10⁻¹⁵ | 1.949×10⁻¹⁶ / 1.98×10⁻¹⁶ |
| 1/2000 (3, +1) | 1.466×10⁻¹⁷ / 1.51×10⁻¹⁷ | 9.844×10⁻¹⁴ / 1.01×10⁻¹³ | 9.519×10⁻¹⁵ / 9.61×10⁻¹⁵ | 1.910×10⁻¹⁶ / 1.94×10⁻¹⁶ |

"Program" is the printed bound of the interval (a sum of coefficient norms in t, valid for every t; for ‖Aδ_Y‖ main + ω
+ tail of `Y0_parts`); mine is the value at one end, 0 to 3% below. All of δ_Z sits at powers ≥ 71. With e dropped from
P̄, δ_E = 4.2×10⁻².

α₀η_∞ is 7.85×10⁻¹³ of Y₀ = 8.08×10⁻¹³: α₀ ≥ ‖A‖ times η_∞ = (‖c̄‖ + ε_c)ε_Z + ε_c‖Z̄‖ on all powers, the bound of what
the stored slaved fields hide, not a defect of the centre. ε_Z = β‖Y‖ε_c + γ‖δ_Z‖ takes γ = 1/(2ρ) = 12.8, the value at
power 0, where δ_Z sits at powers ≥ 71 and 1/(ρ(2p+2)) ≤ 0.18. Measured ‖Z − Z̄‖ ≤ 2.5×10⁻¹⁴ (1.2×10⁻¹⁴ of it on rows 71
to 100, the cut at J_c) against 1.9×10⁻¹² enclosed, and ‖F(x̄)‖ ≈ 3×10⁻¹⁵ (point 1), so Y₀ is 10² to 10³ times what it
bounds. The note's "the cut of the center at power J_c" is right (edit 2).

## 6. The arithmetic: right but badly explained

Float64 results used in a bound, and what covers each: norms of integer arrays (×(1 + 10⁻¹²)); sup in t as Σ|a_k| of the
t coefficients; the scalar formulas of Lemmas 1, 3, 3a, 6, 7, 9 (×(1 + 10⁻⁹), about 20 flops); `diff` of two column
bounds (+4×10⁻¹⁵ of the larger); a† (column sums of Σ|A_i|); the block products (γ_{2n+20}|A||D|); the interpolation of
the nodes (γ_{2P_D+20}Σ|W||Φ|); the recursions at the nodes and the absolute one (γ_g, g = 4(J_w+3)(2·132 + J_w + 20)).
Z, Y₀, Z₂ go to arb as exact floats. I found no max, min or abs over a ball's midpoint: e is bounded by the interval's
upper end, ω by w₀ − Σ|w_k|, norms by Σ|a_k|.

*The count n.* "n counts the rounding operations along the longest path" is right for a reason the note does not give:
the recursion for dΦ is linear in its states (dE, dc, dZ, dP) and its coefficients (c, E, Z, Y) are inputs, so each term
of a result follows one chain and its factor is (1 + δ)^k, k at most the chain's operations, 4(J_w + 3) steps of at most
2L + J_w + 20 (edit 4). The rounding part of Z is 1.1×10⁻⁵ of 0.75. *Test.* 40 × 40 complex matrices, entries over six
decades, sums of four products, against mpmath at 700 bits: the largest error is 0.10 of γ_{2n+20}|M||N| (entries of one
size 0.01); one entry wrong by 10⁻¹² where its bound is 7×10⁻¹³ gives 1.47 (exit 1). The bound assumes a conventional
product, as the note says.

## 7. My check: `solver/inner_conv/nk_box_second_check.py`

It reads the centre file and the program's records and shares no code with the program: the system, Φ, its derivative
(fourth-order differences), the block with the time-shift row, its inverse at four Chebyshev nodes of t (A is the
polynomial through them), the norms of columns of 1 − A DF. `nk_box_second_dump.py` (it imports the program) only saves
its per-column bounds.

| command (C the centre file) | compares | result | mutation, exit |
|---|---|---|---|
| `residual --P 100 --Jlow 70` | the centre in my system, e = 0, 1/4000, 1/2000 | rows ≤ 70: 2.1, 3.1, 3.1×10⁻¹⁵; rows 71 to 100: 2.6, 2.5, 2.5×10⁻¹⁶ | `drope` 1 |
| `columns` (J = 12, 16 probe columns) | my ‖(1 − A DF)h‖ with my A, against the probe | equal to 1.5×10⁻⁹; worst (13, 1) 1.896×10⁵ of 1.912×10⁵ | `freezec`, `noinv`, `scalew` 1 |
| `columns` (J = 24, M = 21, 16 columns) | the same | equal to 3.2×10⁻⁵; worst (25, 1) 1.632×10⁵ of 1.71×10⁵ | |
| `columns --afree` (J = 60 record) | the 4 columns that A does not reach | equal to 1.7×10⁻¹¹ | `freezec` 1 |
| `percolumn` (J = 24 dump) | 63 columns at t = −1, 0, 1 against the per-column bounds | 189 values, none above, largest 0.755 | `halve` 1 |
| `fields` | stored c, E, Z against the fields of the same Y | point 4 | `drope` 1 |
| `defects --interval K --t ±1` | the δ's in Python integers | point 5 | `drope` 1 |
| `second` | ‖D²Φ(h, h)‖ in 33 directions at e = a, mid, b | 3.53 against Z₂/a† = 757 | `d2x` 1 |
| `interp`, `disc` | Lemma 5 (τ, Λ, the error), the column norms on circles in t | point 3 | `deg0`, `pole` 1; records of `leb1`, `disc_r2`, `disc_exp` 1 |
| `matprod --n 40` | a float64 product against mpmath | point 6 | `--wrong 1e-12` 1 |

All unmutated commands exit 0. The program's own controls (e0centre, drope, ainv, gap, noinverse) break its inputs, not
its bounds, so they cannot show a fault of point 9.

## 8. Section 13

Read at 83eee7bdd. Points 1 and 2 were fair at bcf7dbd99 and are closed.
1. *q of E on the ball*: `nk_point.py:43–44` compute the constant on the whole ball (q1) and assert q1(1 + 10⁻⁹) ≤ q,
   and `nk_box.py margin` repeats it at every node. I rederived q1 from Φ′ = H(Z₁B(W·I k) + R₁k): ‖W′‖ ≤ ‖W‖g, ‖Z′ − Z‖
   ≤ ‖W‖(g − 1)/ρ, P′ − P = (e/2)u(Z′² − Z²), ‖P′ − 2E′‖ ≤ ‖P − 2E‖ + ΔP + 2ε. The terms equal the code's. Closed.
2. *`assert` under -O*: `nk_point.py:28` refuses `-O`, and `nk_box.py` imports it. Closed.
3. *float64 X′(e)*: fair. `nk_box.py` adds 20K·2.3×10⁻¹⁶ΣX_k(2 + Op) to τ_V and τ_F, which covers K terms of rounding.
4. *τ not derived*: fair; an admission, not a finding.
5. *Chain of float products*: fair, and the same holds here: `nk_point.py:219` bounds the chain by g4·(2m+6), this
   program's γ_n by a path length, and neither note proves it. The list "Shared" of section 13 should have it (edit 6).
6. *Verdict in float64*: fair. Here Z and Y₀ are floats too, but the polynomial test is in arb on those floats.

## 9. Faulty copies: `nk_box_second_faults.py`

`run DIR --centre=C` writes 25 copies, each a text replacement that applies once (`list` names them), and runs the
program and each on interval 3 at J = 12, M = 11. Nothing closes there (every exit is 1), so the printed lines are
compared.

| copies | what is broken | lines that change |
|---|---|---|
| `dp_sign`, `ch_sign`, `er_sign`, `drop_Edc`, `drop_cdZ`, `dbz_out`, `toep_two`, `adag_rows`, `D_off` | a sign in dP, c·h or e·u·Z·dZ; the path E·dc, c·dZ, ∂_ωB or the shift 2 dropped; ‖A‖ as row sums; 1/(1+e₁(2p+1)) | the inverse, `near Z`, Z and 5 to 8 more |
| `wlo_mid`, `b_mid` | ω's lower bound, e's upper bound taken at the middle of the interval | `disc`, `column bound`, `near Z`, Y₀, Z |
| `disc_r2`, `disc_exp`, `leb1` | the radius off by 2 in τ; one power of r too many; Λ = 1 | `disc`, `interp`, `node`; not Z |
| `lost_out`, `round_out`, `dlow_out` | harmonics above L, rounding, field error not counted | `node`, `rounding`, `column bound`; not Z |
| `z2_half`, `y0_all_out`, `far_j_half`, `omega_bound0` | Z₂ halved; α₀η_∞ out; bound at powers ≥ J + 2 halved; Mw zero | `Z2` and Z; `Y0` and Z; `far powers`; `disc` |
| `toep_edge`, `far_rows_half`, `far_rows_exp`, `omega_out` | the outermost harmonic; the bound above J_w halved or decaying one power faster; ω bound zero | **none** |

`toep_edge` is harmless: the outermost harmonic of the centre has mass 7×10⁻²⁶ (Y), 2×10⁻²⁴ (E), 5×10⁻²⁴ (Z).
`far_rows_*` are invisible at J = 12 because (5/6)^{88}·149 = 10⁻⁵ of a tail of 1.46; at `--Jw=30` both change
`largest tail`, `near Z` and Z, and at J = 60, J_w = 100 the term is 0.10 of 0.405. `omega_out`: the ω column is never
the largest, so no printed line shows its bound; with `--probe=4` the copy's probe finds it above its bound (1 of 4).
The stored records have a probe at interval 0 only, so a fault in that bound (a column of 4×10⁻¹², bound 9×10⁻⁴) is not
visible for intervals 1 to 3; edit A prints it. A fault that changes a part and not Z (rows 3 and 4) passes the verdict
and needs a reader of the parts; `interp` recomputes τ and Λ and exits 1 on the records of `leb1`, `disc_r2` and
`disc_exp`.

## Edits

Note (`proof/A_all_box_second.md`), one sentence each, no number changed:
1. Section 7, after Lemma 5: "M bounds the whole column ‖dΦh‖, not only its block rows. At J = 60 on [3/8000, 1/2000]: r
   = 32, r⁻⁸/(1 − 1/r) = 9.4×10⁻¹³, M = 115 (ω: 70), τ = 1.08×10⁻¹⁰, a†(1 + Λ)τ = 1.15×10⁻³."
2. Section 12, after "Y₀ is almost all α₀η_∞, the cut of the center at power J_c": "δ_Z sits entirely at powers ≥ 71,
   and ε_Z takes γ = 1/(2ρ), the value at power 0, where 1/(ρ(2p+2)) ≤ 0.18; the measured ‖Z − Z̄‖ is 2.5×10⁻¹⁴ against
   1.9×10⁻¹² enclosed."
3. Section 9, end of the proof of Lemma 9: "Each increment is a sum of k-linear maps with norm bounds g_k, so no
   polarization constant enters, and k(k−1)r_*^{k−2}(s − r_*)² ≤ 2s^k for k ≥ 2 (equality at k = 2, r_* = 0)."
4. Section 11, after "...covers their rounding": "The recursion for dΦ is linear in its states (dE, dc, dZ, dP) and the
   fields are inputs, so each term of a result follows one chain of operations, and n counts the longest chain: 4(J_w +
   3) steps of at most 2L + J_w + 20."
5. Section 3, smoothness: "The weight e^{σ|μ|} is submultiplicative and commutes with A, B, 𝒟 and ∫. A far column's
   weighted bound is Σ_s Φ^abs(p, s)e^{σ|s|}, finite for p ≤ J_w; above J_w the second radius leaves room for σ below
   ln(ρ′/ρ) over the largest shift."
6. Section 13, after the list: "Points 1 and 2 are closed since 83eee7bdd (`nk_point.py:43–44`, `:28`). Point 5 holds
   for this program: n of section 11 is a path length (edit 4)."

Program (`nk_box_second.py`), no number changed; each tested on a copy:
- A. `near()` prints `omega column`, `block columns` and `beside the block` maxima after `near columns`.
- B. `cover()` recomputes the radius test in arb from Z, Y₀, Z₂, r_min, r_max. It reads `closes` now: a record with Z₂ ×
  10³ and `closes: true` passes `cover` and fails with this edit.
- C. `probe()`: `assert Mo >= MC`. With `--L 61` the slice `r[d:d+MC+1]` has d < 0 and 3 of 4 probe columns come out
  "above their bound" for no reason: safe, but meaningless.
