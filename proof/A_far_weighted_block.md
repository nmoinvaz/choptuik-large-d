# The block's constants of the weighted norm in balls: code, a small case, a forecast for D 100 (#89, P12)

Status words as in [AGENTS.md](../AGENTS.md). Code: [far_weighted_block.py](../solver/inner_conv/far_weighted_block.py),
[far_weighted_block_forecast.py](../solver/inner_conv/far_weighted_block_forecast.py); tables:
[data/far_weighted_block.csv](../solver/inner_conv/data/far_weighted_block.csv),
[data/far_weighted_block_forecast.csv](../solver/inner_conv/data/far_weighted_block_forecast.csv). Notation of
[A_far_weighted.md](A_far_weighted.md), [A_far_d100.md](A_far_d100.md) and
[A_far_weighted_cert.md](A_far_weighted_cert.md). Sections 1 to 6 and the code are reviewed in
[A_far_weighted_block_review.md](A_far_weighted_block_review.md); section 7 and the code it adds
(`far_weighted_block_join.py`, `far_weighted_defect.py bound`) in
[A_far_weighted_join_review.md](A_far_weighted_join_review.md). Section 8 has the run at D 100, which closes.

## Verdict

**On the small case (centre c70_57, J 12 to 30, M 5 to 13, J₀ 45) a, a†, b_N, c, d_N, bQ, the rows outside the box and
Y₀ are *certified* given the lemmas of section 2 (Lemma R is reviewed): each lies above the float64 value of
far_weighted_whole.py on the same section, within 2.3×10⁻⁶ of it for a†, b_N, c, d_N (a: see section 4).** The forecast
for the full case is *numerical evidence* from the enclosure of c90_73 and from the three runs: **it would close, with Z
0.79 to 0.84 and a margin of 8 to 12 on the defect, but not with the box of the float64 run.** The strip σ ≤ 0.19, the
most that the enclosure of far_weighted_cert.py holds, replaces σ 0.32, so the columns must go to M2 160 (not 127), the
rows to harmonic 210 (not 141) and the powers to J + 50 (not J + 12). Nothing of this was run at full size. (Run since: section 8 closes, F1171.)

## 1. The plan

Coordinates: complex harmonics μ ∈ ℤ (odd), both signs, as far_weighted_whole.py; matrices are complex-linear. The real
fields are the subspace R of h(p, −μ) = conj h(p, μ), where ‖h‖_H is √2 times the Euclidean norm of the real coordinates
(μ > 0), the same factor on both sides of an operator. With S the reflection, a = (h + Sh)/2 and b = (h − Sh)/2i have
‖a‖² + ‖b‖² = ‖h‖², so ‖T on R‖ ≤ ‖T‖_ℂ ≤ √2 ‖T on R‖. **The complex norm is an upper bound for the real one with
factor 1.** The 1.22 of far_weighted_whole.py is another thing (the norm ‖Y‖_w + ‖ω‖ of Z̃₂ against the ℓ² sum of the
block); I did not re-derive it and carry the review's value. The weight is w = (1 + (p + μ)/J₀)², ω weighted 1.

With V̂ the float section (nk_point.Matrices on the enclosure's arrays), X′ the float inverse of the block matrix M̂ (A′
= X′, exact numbers), T = V̂ + Δ the exact operator on the section, ‖Δ‖ ≤ E (section 2), the inequalities are:

| constant | inequality verified | how the float part is bounded |
|---|---|---|
| a† | ‖X′_w‖ ≤ op_upper(X′_w) + 6u‖X′_w‖_F | Gram test below |
| a | ‖1 − X′(M̂ + Δ)‖ ≤ ‖W(1 − X′M̂)W⁻¹‖ + a† E_bb | product exact in balls (160 bits), Schur test on the moduli |
| b_N | ‖X′(V̂_N + Δ)‖ ≤ ‖W_B X′V̂_N W_c⁻¹‖ + a† E_N | product exact in balls (weights cancel), Gram test |
| c, d_N | ‖V̂_w‖ + E_c, ‖V̂_w‖ + E_d (rows outside the block, in the box) | Gram test |
| bQ | a† √2 Op_σ e^{−σ(M2 + 1 − M)} (Lemma D1) | Lemma C near at the strip, balls (far_weighted_cert.py) |
| rows outside | c, d: √2 Op_σ e^{−σ(Lm + 1 − ν)}; powers: x^{−(N1−J)} Op_x | section 3 |
| Y₀ | ‖A_e(cZ) − Y‖_w on the box in balls + A κ remainder of cZ | exact fixed point arrays |

**Gram test (op_upper).** For a float matrix M (entries exact) form H = MᴴM or MMᴴ, the smaller one, in float64 with
rounding at most 2γ_{k+4}‖M‖_F². Then the smallest t of a ladder (1 + δ, δ = 10⁻⁹ … 1) for which tI − H is positive
definite. Positive definiteness is proved by the float Cholesky of the real embedding, as Rump's shift (BIT 46, 2006):
if the Cholesky of fl(A − cI) runs to completion with c = 1.01 γ_{n+1} tr A/(1 − nγ_{n+1}) + 2u‖A‖_F, then R̂ᵀR̂ = fl(A
− cI) + dA,
|dA| ≤ γ_{n+1}|R̂ᵀ||R̂| (Higham, Accuracy and Stability, Thm 10.3, *(unverified)*: I did not read it), so ‖dA‖₂ ≤
γ_{n+1}‖R̂‖_F² ≤ c and A ≻ 0. The loss is the ladder step plus 10⁻⁸: 1.5×10⁻⁹ on a random matrix, 1.9×10⁻⁹ on the
planted one. Why not A′ and σ_min: a† enters as ‖A′‖, so I bound ‖X′‖ itself; ‖M⁻¹‖ ≤ a†(1 + a) follows if wanted.

## 2. The errors of the float section (E), and why the ℓ¹ bounds carry to H

Lemma R (*proved*, reviewed in the review's section 1). Let K be the abs-path kernel of dΦ: the sum over the paths of
the series in the fields of the products of the moduli of the coefficients. The entries of Δ are bounded by γ K
(rounding: the same chain depth as nk_point.py), by the paths that leave the box (strip), and by what the fields'
remainders move. With w(n)/w(n′) ≤ (1 + |n − n′|₁/J₀)² for each factor, 1 + (a + b)/J₀ ≤ (1 + a/J₀)(1 + b/J₀), the
weighted kernel W K W⁻¹ has column sums **and row sums** at most Op1, the series of nk_point.Norms with the field norms
n_k = Σ|f(m)|(1 + |m|₁/J₀)² e^{σ|μ|} x^p, g₁ = (1 + 1/J₀)² on the integral, x on the powers. (A multiplication by f has
the same weighted row and column sums; the diagonals and shifts are single entries; sums of products of ℓ¹ and ℓ^∞ norms
follow.) By Schur, ‖W K W⁻¹‖₂ ≤ √(col · row) ≤ Op1. Terms (code: `errors`):

- *round* = γ Amax Op1, γ = g4(len o + N1 + 2)(2 m_it + 12) as nk_point.Matrices.gamma. *iter*: the last step of the
  iteration of d times √cols · wmax · 1.5 (tol 10⁻¹⁵). *field* = Op1(n + δ) − Op1(n), δ_k = κ_k × (the remainder of the
  enclosure in its norm Om) + 2u n_k (telescoping of the monotone series).
- *leave*: a path through harmonic Lm + 1 has total variation at least (Lm + 1 − ν) + (Lm + 1 − μ), costs
  e^{−σ·variation} times the strip kernel, so by Schur ‖Δ_leave‖ ≤ Op1_σ e^{−σ(Lm+1−M2)} on all rows, Op1_σ
  e^{−σ(2Lm+2−M2−M)} on the block rows (the factor that meets a†); powers never leave (the net shift of a path is ≥ −1).

The check controls each term against a probe (section 4). The observed errors are 10⁴ to 10⁶ below the bounds (the chain
depth factor 4(k+4)(2m+12) is a worst case): rigorous, not tight; they cost a† E = 0.02 in a and 0.03 in b_N at full
size.

## 3. The rows outside the box

Harmonics: for h on |ν| ≤ ν₀ and rows μ > Lm, ‖g‖_w ≤ e^{−σ(Lm+1)}‖g‖_{w,−σ} and ‖h‖_{w,−σ} ≤ e^{σν₀}‖h‖_w, so ‖P_{μ>Lm}
dΦ h‖_w ≤ Op_σ e^{−σ(Lm+1−ν₀)}‖h‖_w with Op_σ of Lemma C (jh 0, the strip), and √2 for both signs: ν₀ = M for c, M2 for
d_N. *Proved* (D1 with the roles of rows and columns exchanged). Powers: the same with the weight x^p, i.e. the fields
at radius x r: ‖P_{p>N1} dΦ h‖ ≤ x^{−(N1−J)} Op_x for h on p ≤ J + 1. *Proved*. The enclosure of far_weighted_cert.py
has X 1.02, so x^{−(N1−J)} is 0.8 at N1 = J + 12: useless. The contraction constant of its fixed point at ε 0 depends on
(X, SG) (c70: 0.715 at (1.02, 0.2), 0.545 at (1.2, 0), 0.96 at (1.3, 0); c90: 0.715, 0.61 at (1.2, 0.02)); a second
enclosure at (1.2, 0.02) of c70 closed (`fields --X=1.2 --SG=0.02`, 12 min) and gives x 1.19, Op_x 89.8 (J₀ 45), so
**x^{−(N1−J)}Op_x is 0.49 at N1 − J = 30, 0.015 at 50, 8×10⁻⁵ at 80.** Numerical evidence that this is far from the
truth: the section's c and d_N change by 10⁻⁷ and 10⁻¹⁰ (relative) from N1 = J + 12 to J + 76 (c70, J 24).

## 4. The small case (c70_57, D 100, r 0.04, s 2, J₀ 45, Lm 161; ratio = certified/float64)

`far_weighted_block.py bounds` on three sizes; floats are far_weighted_whole.Whole on the same matrices; ε 10⁻⁶ means
10⁻⁶ relative.

| J, M, M2, N1 | a† | b_N | c | d_N | bQ (σ 0.19) |
|---|---|---|---|---|---|
| 12, 5, 11, 62 | 1.0000000 | 1.0000000 | 1.0000001 | 1.0000001 | 0.9999998 |
| 24, 9, 21, 76 | 1.0000000 | 1.0000000 | 1.0000005 | 1.0000007 | 0.9999998 |
| 30, 13, 27, 82 | 1.0000000 | 1.0000000 | 1.0000011 | 1.0000023 | 0.9999998 |

Values at (24, 9, 21): a† 6.4559×10⁷, b_N 1.3185×10⁷ (the first power above the block leaks: Lemma E fails here, as
expected), c 0.13504, d_N 0.58067, n = 250. At (30, 13, 27): a† 6.4773×10⁷, b_N 3.84×10⁶, c 0.1182, d_N 0.4691.

- **a** is 8.3×10⁻⁸ (float) and 2.2×10⁻² (certified): the float value is the residual of the float product, itself
  rounding; the exact residual of the same X′ is 1.9×10⁻⁷ (ball), and a† E_bb = 2.2×10⁻² is the rest. Only a ≪ 1
  matters; it is not within 5 %.
- **bQ** is below float64 by 2×10⁻⁷: the float fields carry round-off that e^{0.19|μ|} amplifies, as in
  [A_far_weighted_cert.md](A_far_weighted_cert.md) section 6. The comparison is made on the 4096 grid;
  far_weighted_whole.py's 512 grid is 5 to 8 % above.
- **Y₀** (J₀ 45): certified 3.09×10⁻¹², array part 1.44×10⁻¹², float 1.439×10⁻¹²: the remainder of the c70 enclosure (G:
  3.7×10⁻¹²) dominates; for c90 it is 2.27×10⁻¹⁵ against 1.55×10⁻¹⁵ (array).
- Rows outside the box at Lm 161: harmonics 10⁻¹¹ to 10⁻⁹, powers 0.011 to 0.015 (x 1.19).
- Cost: section 14, 54, 100 s (4 threads), the norms 0.3 to 4 s, the fields' grids 92 s; peak 0.85 to 0.93 GB.

*Controls* (`check --center=C --fields=F`, exit 0, 2 min): planted norm (Hadamard, 128), exact product, planted
residual, the enclosed arrays against far_weighted.Fields (2×10⁻¹⁵ to 4×10⁻¹⁵), certified ≥ float within 5 % for four
constants, a random perturbation of every field (1.1×10⁻⁹ against the bound 3.8×10⁻⁵), a complex64 against a complex128
chain (2.0×10⁻⁷ against γ at u 2⁻²⁴, 0.11), the iteration stopped early (6×10⁻⁶ against 29), the box 131 to 31 (1.1×10⁻⁷
against 30), the strip tail (6×10⁻⁷ against 0.57), bQ, Y₀. Each
`--mutate=gram|a|weight|field|iter|box|tail|round|sqrt2|strip|y0` exits 1 with the FAIL of its own check (`weight` and
`gram` also fail the checks that use a†).

## 5. Forecast for the full case (no run); J 90, J₀ 90, M 33, c90_73, a† 8.90×10⁷, K Z̃₂ 6901 (certified, S → 0), factor 1.22

Op1 at σ 0.05, 0.1, 0.15, 0.19 is 113, 168, 306, 757; Lemma C near Op is 32.9, 34.8, 39.1, 45.7 (c90, J₀ 90). The terms
below are formulas on these (CSV): **bQ** needs M2 ≥ 160 (0.158; 83 at M2 127), **leave_out and the rows beyond Lm**
need Lm − M2 ≈ 50 (0.047 and 0.004 at M2 160, Lm 210; 32 and 3.7 at the float64 box 127, 141); a† × leave_blk is 3×10⁻³
at Lm 160 and negligible above. Lemma E with the float64 constants of A_far_d100.md (a 2.68×10⁻⁷, b_N 0.5447, c 0.0707,
d_N 0.3524, D2 0.1619, dH 0.6114) plus these losses (powers of c, d_N not included):

| M2, Lm, N1 | b_N | bQ | c | d | Z | allowed ‖X′F‖ |
|---|---|---|---|---|---|---|
| 127, 141, 102 (float64 box) | 4.52 | 83 | 32.6 | 32.9 | no | 0 |
| 150, 200, 140 | 0.577 | 1.05 | 0.118 | 0.748 | 0.909 | 5.5×10⁻¹⁵ |
| 160, 210, 140 | 0.578 | 0.158 | 0.118 | 0.748 | 0.836 | 1.8×10⁻¹⁴ |
| 168, 225, 140 | 0.580 | 0.035 | 0.083 | 0.730 | 0.794 | 2.8×10⁻¹⁴ |

**The contraction would close at M2 160 to 168, Lm 210 to 225, N1 J + 50 (Z 0.84 to 0.79).** The test needs ‖X′F‖, not
the Y₀ = ‖F‖ of this note. At c90_73 it is 4.6×10⁻¹³ and too large; the first section of [A_far_d100.md](A_far_d100.md)
has the correction and a refined centre. What spoils the float64 box is the strip: σ ≤ 0.19 against 0.32, through bQ (a†
× e^{−σk}), then the rows. A repair at the source is an enclosure that holds σ above 0.19 (its Om norm fails above SG
0.2: q 0.715 at SG 0.2, 1.76 at 0.3). The cost on the machine of the runs (20 threads, 62 GB scale 1 to 4×): section ≈
76 min (4 threads; cols 7361 × N1 140 × (rows per power 210)² at 1.0×10⁻⁷ s), a (exact product, n 3095) 16 min, b_N 57
min, d_N and c ≥ 7 min (float Cholesky of 29440; flops give 20 min); peak ≈ 20 GB (V 3.3 GiB, dense d_N 6.5 GiB, its
Gram's embedding 6.5 GiB), not 3 GB. Not formed: D2 and dH at these boxes (cert has them), the enclosure of c90 at X 1.2
(q 0.61 says it closes), K Z̃₂ at J₀ 90 is the certified 6901.

Since then: the run is section 8 (F1171), and D2, dH and K Z̃₂ at c90_73r are certified in
[far_weighted_cert.csv](../solver/inner_conv/data/far_weighted_cert.csv) (section 7).

## 6. Not done, and what to check

*Certified* only on the small case and only given Lemma R, the strip lemmas, Higham's theorem *(unverified)* and
LAPACK's Cholesky (blocked, assumed to obey it); the float sums carry a 10⁻⁹ margin as in the cert note. Not done: the
full run (done: section 8), D2/dH/Z̃₂ for the new boxes (done: section 7, far_weighted_cert.csv), a second implementation of the
full case (still open: A_all.md, "no second program for the block's bounds"). Raw output: folder I89-farblock-sprite
(JSON of the three cases, logs, the two enclosures) of the second raw-data repository.

## 7. The closing test at the refined centre, written before the block's run

The block's constants are being computed at the refined centre c90_73r with M 33, M2 167, Lm 225, N1 140, J₀ 90. This
section was written before that run ended; section 8 has its result.

**The test** (`far_weighted_block_join.py join`) is Lemma 2 of [A_all.md](A_all.md) in the norm
|x|_* = max(|x_B|, λ‖x_F‖_w) of the first section of [A_far_d100.md](A_far_d100.md): R < (1 − Z)²/(2 a† K Z̃₂ G²), with
the repairs F1 and F2 of the review. K Z̃₂ is taken at the ball's own radius, and the zero lies within 2R/(1 − Z).

**Its check** plants maps in three variables (the block's part, ω, the rest) with the largest linear and quadratic parts
the constants allow, and finds by iteration the factor on the defect at which the fixed point is lost. The test's margin
must never be above it. Where only the norm factor counts, the margin is 400.3 and the true factor 401.0. The controls
`norm` (1 + 1/λ² in place of G²), `noD2`, `nodH`, `nobQ`, `norest`, `smallball` and `ball` (K Z̃₂ on the ball of radius
2R/(1 − Z), without G) fail.

**The defect** (`far_weighted_defect.py bound`) is bounded in balls. The fields are enclosed modulo the powers above J +
1, which the rows p ≤ J of F never read, so nothing is lost at high powers. With X″ the float inverse of the block A,
|X′PF| ≤ (1 + a)/(1 − a″) |X″PF| for every X′ with |1 − X′A| ≤ a, where a″ bounds |1 − X″A| with the section's errors
of section 3 and the review's factor 2 on the iteration. Its check `check_bound` compares the remainder with what more
harmonics add, the rows with another iteration, the section's error with a larger section, and the weight of the
remainder in the rows with single entries; five controls fail.

The bounds, for every X′ with |1 − X′A| ≤ 0.02
([far_weighted_defect_ball.csv](../solver/inner_conv/data/far_weighted_defect_ball.csv); *certified*,
reviewed in [A_far_weighted_join_review.md](A_far_weighted_join_review.md)):

| centre | \|X′PF\| ≤ | ‖(1 − P)F‖_w ≤ |
|---|---|---|
| refined, c90_73r | 1.868×10⁻¹⁶ | 3.430×10⁻¹⁶ |
| stored, c90_73 | 4.838×10⁻¹³ | not computed |

**Forecast.** The centre's own constants are certified and equal those of c90_73 to every printed digit (K, M_s, dH in
[far_weighted_cert.csv](../solver/inner_conv/data/far_weighted_cert.csv); D2 beyond harmonic 169 is 0.0752). With the
certified-size terms of section 5 for the block, a 0.02, |X′PF| 1.9×10⁻¹⁶ and ‖(1 − P)F‖ 3.4×10⁻¹⁶:

| M2 | Z | λ | G² | allowed / R |
|---|---|---|---|---|
| 160 | 0.814 | 0.75 | 5.4 | 20 |
| 167 | 0.772 | 0.77 | 5.3 | 30 |

*Numerical evidence* for b_N, c and d_N, which are float64 values at this centre's predecessor. If the run gives them
within 5 %, the test closes.

## 8. The run at D 100: the test closes

`far_weighted_block.py bounds` at the refined centre c90_73r with M 33, M2 167, Lm 225, N1 140, J₀ 90 ran 4 h 43 min on
dh610 (peak 41.9 GiB) and exits 0. With its constants `far_weighted_block_join.py join` prints CLOSES
([far_weighted_join.csv](../solver/inner_conv/data/far_weighted_join.csv)):

| | forecast (section 7) | bound |
|---|---|---|
| a | 0.02 | 0.0365 |
| Z, λ | 0.772, 0.77 | 0.7635, 0.80 |
| R | | 2.744×10⁻¹⁶ |
| allowed / R | 30 | 32.79 |
| radius 2R/(1 − Z) in \|·\|_* | | 2.32×10⁻¹⁵ |

**So the equations at D = 100 have exactly one zero within 2.32×10⁻¹⁵ of the centre in |·|_*, it is real, and its period
is Δ(100) = 1.7450264844328232 ± 1.2×10⁻¹⁵.** Status: *certified* by one program, given Lemma R, the strip lemmas,
Higham's theorem *(unverified)*, LAPACK's Cholesky and python-flint. The block's bounds, the constants of the centre and
the closing test are each reviewed ([block](A_far_weighted_block_review.md), [constants](A_far_weighted_cert_review.md),
[test and defect](A_far_weighted_join_review.md)), and so is the run ([run](A_far_d100_run_review.md)): another program
joins its constants to the same result and finds its float64 block norms again. No second program bounds them. The
direct solve's Δ, 1.74502648443282311 (delta_all.csv), lies 5.2×10⁻¹⁷ from the centre's.

- a is larger than the 0.02 that the defect's bound was stored for. The join multiplies |X′PF| by (1 + a)/1.02, which
  gives 1.899×10⁻¹⁶.
- The review asked for an assertion that the iteration's factor in the defect's bound is large enough: 1.986 times the
  block program's term is needed and 2 is taken. The first version compared 2.98 with 2, counting the factor 1.5 twice,
  and stopped this run's join. It now compares 1.986 with 2, and fires when the factor is made larger than 2.
- **Light cone.** The zero's light cone lies inside the disc: |x − x₀|_* ≤ 2.32×10⁻¹⁵ gives ‖ΔY‖₁ + |Δω| ≤ 1.373×10⁻¹³
  by Cauchy–Schwarz (Σ w⁻² ≤ 1364.92 over all coefficients, 550.07 over the block). The four rows of
  [A_finite_D_review.md](A_finite_D_review.md) section 3 then give ‖Δc‖₁ ≤ 2.02×10⁻¹³ and e‖c‖₁² ≤ 0.022935 < ρ = 0.04,
  and |Y(0, 1)| ≥ 2.743. *Certified* in balls from the centre's norms, which are float64 sums with their error added
  ([A_far_d100_run_review.md](A_far_d100_run_review.md) section 5). So the
  zero is a spacetime, smooth at the centre and across its past light cone: the theorem of
  [A_all_spacetime.md](A_all_spacetime.md) section 5 applies. Its (H) is the zero, and its (H₂) follows from Lemma H of
  the [review](A_all_spacetime_review.md), which needs the contraction constant of E's equation below 1 (0.369 here).
- One dimension: nothing is certified between D = 100 and 150, or between 150 and 175.
