# Review of the block's constants in balls (#89, P12)

Status words as in [AGENTS.md](../AGENTS.md). Reviewed: [A_far_weighted_block.md](A_far_weighted_block.md) and
[far_weighted_block.py](../solver/inner_conv/far_weighted_block.py) at 77d5b5b0d. My code:
[far_weighted_block_review.py](../solver/inner_conv/far_weighted_block_review.py) (no use of `nk_point.Matrices`).
Centre c70_57, J₀ 45, small case J 12, M 5, M2 11.

**Remark added on 27 December 2026.** The margins of this review compare ‖F‖ with an allowance for ‖X′F‖ and leave out
the factor 1 + 1/λ² of the mixed norm, as the notes under review did. They are withdrawn; the bounds of a, a†, b, c, d
and the repairs F1 to F4 stand. The correction is in [A_far_d100.md](A_far_d100.md).

## Verdict
**Lemma R is *proved* (section 1). On the small case a†, a, b_N, c, d_N, the rows outside the box, bQ and Y₀ are
*certified* as the note says, given Lemma R, the strip lemmas and LAPACK's Cholesky obeying the bound proved in
section 4, with two repairs: F1 (the omega column's rows beyond the box are in no term) and F2 (`iter` uses 1.5, 2.98
is needed). Neither moves a printed digit at D 100. Trusted code beyond the note's: python-flint, `dpotrf`. Bq and Y₀
I read and did not recompute (no finding). The factor 1.22 is not derived and is 1.40 on the J 12 block: the D 100
forecast still closes at M2 160 to 168, with margins 4.5 to 8.5, not 7.9 to 12.5.** Every cert value is at or above
my lower bound; my upper bounds are at or above the author's float values, which equal my lower bounds to 1e-15
(section 7).

## Findings
| # | where | what | size | digit |
|---|---|---|---|---|
| F1 | `tail_rows` | omega column's rows beyond Lm and N1 are in no term (Lemma C bounds h inputs only) | harmonics ≤ 1e-9; powers 216 x^-(N1+1): 3.7e-3 (N1 62), 3e-4 (76), 5e-9 (140), c 0.135 | no |
| F2 | `errors` | `iter` factor 1.5; needed Amax(n_G r/2 + n_c n_W/2) = 2.98 (unweighted ℓ¹, c70 and c90) | iter 9e-14 to 3e-13, round 3e-10 | no |
| F3 | `CONV` | 1.22 not derived; sum norm over ℓ² on the J 12 X′ is 1.40 (≤ √2 proved) | margin 7.9 → 4.5 at M2 160 | claim |
| F4 | `check` | controls loose: round 5e5, iter 5e6, box 3e8; a leave exponent doubled or a Cholesky shift 750 too small passes | section 9 | no |
| F5 | notes | real and complex norms are equal, not within √2; `wround` 6u should be 12u (MARG covers it); peak memory 35 to 40 GB, not 20 (array count) | none | no |
| F6 | note 1 | Higham Thm 10.3: the only free copy found is an unreadable scan; I prove what is used (section 4) | none | no |

## 1. Lemma R: *proved*
w(n) = (1 + (p + |μ|)/J₀)^s e^{σ|μ|} x^p; ‖·‖₁, ‖·‖_∞ the column and row sums of W K W⁻¹. Multiplication by f:
w(n)/w(n′) ≤ (1 + |n − n′|₁/J₀)^s e^{σ|μ − μ′|} x^{p − p′} (|n|₁ ≤ |n′|₁ + |n − n′|₁, 1 + (a + b)/J₀ ≤ (1 + a/J₀)(1 +
b/J₀), ||μ| − |μ′|| ≤ |μ − μ′|), so both sums are n_f. B: one entry per row and column, w(p)/w(p + 1) ≤ 1, |b| ≤ 1/(r
x). The integral: w(p + 1)/w(p) ≤ (1 + 1/J₀)^s (p = 0, μ = 0), times r x/2. H ≤ 1, A ≤ Amax. Both norms are
submultiplicative, |K₁K₂| ≤ |K₁||K₂| and W(K₁K₂)W⁻¹ = (WK₁W⁻¹)(WK₂W⁻¹); the d-step has q < 1 in both, so the Neumann
series converges in both; Schur gives ‖·‖₂ ≤ √(col·row) ≤ Op1. Omega has weight 1 on its input: ‖[K | k_ω]‖ ≤
hypot(‖K‖, ‖k_ω‖₁), as `e_bb` uses; the pin row is exact. Leave: a path through |H| > Lm has Σ|m_i| ≥ (Lm + 1 − |ν|)
+ (Lm + 1 − |μ|). Powers: B lowers by 1 and the next factor (Z₁, R₁ carry u; c ends) restores it, so every
intermediate power is at most the output's + 1: no path leaves through the powers. Brute force (`check`): dense abs
kernels (cut real fields, box p ≤ 26, |μ| ≤ 34; planted sparse fields at J₀ 1, 3) at (σ, x) = (0, 1), (0.19, 1), (0,
1.19): column 10.7, row 11.1 against Op1 104.9; 12.5 and 10.1 against 5573; omega column 7.5 against 24.7. No
violation; each factor reaches its bound to 2e-16. `--mutate=shift`, `noweight` fail. On c70 the d-step has q = 1.05
at σ 0.19 (0.78 at 0.15): `errors` uses σ ≤ 0.15.

## 2. What is not in V̂ + (round, iter, field, leave, omega)
Covered: products of two remainders (Op1(n + δ) − Op1(n) telescopes; `fx_mul` adds f.e·g.e); rows N1 + 1 (power
tail); even harmonics; returning paths (both legs counted); columns q ≥ J + 2 (zero block rows); float r, e (u in b,
I, a, H). The six exponents k of `errors`, read back from its output, equal the least variation over all (ν, μ) pairs
or are one below, at Lm 81, 161, 225. **F1** is in no term. **F2**: d_∞ − d_m has ℓ¹ norm ≤ rem and the output moves
by A(G I + c B W I) times it.

## 3. The rounding constant
A stage (Toeplitz product, sum over d) costs ≤ √2(2n_o + N1 + 2)u of the moduli; the code allows 4(n_o + N1 + 6)u:
0.71. A path with t ≤ m_it passes has 2t + 2 stages and per pass ≤ 22u of scalar roundings (I, b, H, sums, a) against
about 800u spare: (2 m_it + 12) is right with a factor 1.4 to 1.7, also for omega. Observed (exact against float, J
12, Lm 81): 1.07e-15 weighted; bound 1.74e-10.

## 4. The Gram test
fl(MᴴM) differs from MᴴM by ≤ √2γ_{2k+2}|Mᴴ||M|; the code allows 8(k + 8)u‖M‖_F², 2.8 times more. *Proof of the
inequality used* (Cholesky of a symmetric float matrix that completes with positive pivots, any order of the sums, no
definiteness): r_ii r_ij = a_ij − Σ_{k<i} r_ki r_kj takes i − 1 products and sums and one division or root, so a_ij −
Σ_{k≤i} r_ki r_kj = Δ_ij, |Δ_ij| ≤ γ_{i+1} Σ_{k≤i}|r_ki||r_kj|, i + 1 ≤ n + 1. Hence R̂ᵀR̂ = B + ΔA, ‖ΔA‖₂ ≤
γ_{n+1}‖R̂‖_F² ≤ γ_{n+1}(tr B + n‖ΔA‖₂); with B = A − cI + F₁, λ_min(A) ≥ c − ‖ΔA‖ − ‖F₁‖ > 0 for the code's c. A
blocked `dpotrf` forms each entry as a_ij minus partial sums of the same terms: same count. `verified_pd` is sound.
Loss: c/t ≈ n(n + 1)u, so the first ladder step that can pass, and the loss on the norm, are: n 158 (a† at J 12)
1e-9, 1.5e-9; n 6190 (a†, b_N, c at D 100) 1e-8, 6e-9; n 24724 (d_N) 1e-7, 5e-8; n 30914 (all columns and omega)
1e-6, 5e-7. The Gram's error adds 2.6e-11 per unit of stable rank at k 28800 (1.0, 1.0, 6.9, 20.4 for a†, b_N, c, d_N
at J 12). A failed Cholesky moves the ladder up one step; failing at 1.0 gives inf and the run fails loudly. Tests
(`ball_norm`: Cholesky in balls, no float Cholesky): 200 random and structured matrices (8 to 16 decades, repeated
top value, rank deficient, Hilbert, entries over 18 decades): op_upper/upper bound in [1.0000000015, 1 + 1.5e-9]; an
exact planted matrix of order 1024: 1.0000000016. Q diag(1, …, 1, −1e-18) Qᵀ, order 1500, is indefinite and LAPACK
completes on 2 of 8; `verified_pd` says False on all eight, and with c = 0 True on those 2. The shift is also read
back (c ≥ γ_{n+1} tr/(1 − nγ_{n+1})).

## 5. Complex and real
T commutes with S (reflect μ, conjugate) and ℂ-space = R ⊕ iR orthogonally, so ‖T_ℂ‖ = ‖T|R‖: measured
0.9999999999999993 on the weighted X′ of J 12. The omega column is S-symmetric to 1e-18. X′ is not a map of R (S X′ S
− X′ is 6e-15) and need not be: the zero in an S-invariant ball of the complexified space is unique, so S-fixed. The
scale of ω against Y matters (Y at 1/√2: a† × 1.28).

## 6. The factor 1.22
Not derived. N₂ = (‖Y‖² + ω²)^½, N_s = ‖Y‖ + |ω| (Lemma G): N₂ ≤ N_s ≤ √2 N₂. In N_s: a_s ≤ √2 a, b_s ≤ √2 b, c_s ≤
c, and a† in Z₂ is sup_y(‖X_YY y‖ + |x_ωY y|) ≤ √2‖[X_YY; x_ωY]‖, which is 1.402 a† on J 12 (`sum_norm`). For D 100
compute it from the run's X′. Recomputed forecast (a 0.02, the note's b, c, d, K Z̃₂ 6901, a† 8.9e7, Y₀ 2.27e-15),
rows M2 160 and 168:

| | 1.22 on a† (note) | √2 on a† and b | 1.40 on a† and b |
|---|---|---|---|
| M2 160, Lm 210 | Z 0.835, margin 8.0 | Z 0.867, margin 4.5 | Z 0.866, margin 4.6 |
| M2 168, Lm 225 | Z 0.792, margin 12.7 | Z 0.817, margin 8.5 | Z 0.816, margin 8.7 |

(M2 150: margin 2.5, then 0.36 and 0.40: it fails.)

## 7. A second program (`Ball`, `second`)
The linearization re-derived and checked against central differences of the nonlinear Φ (4e-10, unit column and ω).
The section by one forward sweep over the power (Z₁, R₁ have p ≥ 1: d is triangular, no iteration), all columns at
once, acb_mat products with Toeplitz matrices of the enclosure's arrays, 160 bits, 650 s at Lm 81, N1 40. Entries
differ from nk_point's float section by 9.7e-16 (max 4.09), ball radius 6e-47. Norms: Rayleigh quotient below,
bisection on ball Cholesky above. Shared with the author: enclosure arrays, `fx_mul`, the model, his X′, the weights;
not shared: nk_point, the iteration, the Gram test, the error terms.

| | my lower | my upper | float | hat | cert |
|---|---|---|---|---|---|
| a† | 104511.195690 | 104511.195716 | 104511.195690 | 104511.195847 | 104511.195847 |
| a | 1.5332e-11 | 1.5332e-11 | 1.4534e-11 | 4.67e-11 | 6.68e-3 |
| b_N | 112018.632067 | 112018.632095 | 112018.632067 | 112018.632235 | 112018.648596 |
| c | 0.21201468069 | 0.21201468074 | 0.21201468069 | 0.21201468101 | 0.21863345 |
| d_N | 0.76272779906 | 0.76272779944 | 0.76272779906 | 0.76272780021 | 0.77895587 |

## 8. Assembly (c90_73, J 90, M 33, M2 160 to 168, Lm 210 to 225, N1 140, J₀ 90)
Z ≤ min_λ max(a + b/λ, λc + d) if a, d < 1 and bc < (1 − a)(1 − d), with a = a_hat + a†e_bb; b = hypot(b_N, bQ), b_N
= bN_hat + a†e_N, bQ = a†√2 Op_σ e^{−σ(M2+1−M)}; c = √((c_hat + e_c)² + c_harm² + c_pow² + c_ω²); d = √(τ_N² + D2² +
dH²), τ_N² = (d_hat + e_d)² + d_harm² + d_pow². Then Y₀ < (1 − Z)²/(2 a† f K Z̃₂), f of section 6, K Z̃₂ = 6901.

| number | file | status |
|---|---|---|
| enclosure c90 at X 1.02, SG 0.2; and at X 1.2, SG 0.02 | f90.pkl; f90x12.pkl | first exists; second **missing** |
| a_hat, a†, bN_hat, c_hat, dN_hat, e_bb, e_N, e_c, e_d; bQ, c_harm, d_harm, c_pow, d_pow | blk_full.json (`bounds`) | **not run**; c_ω **missing** (F1) |
| D2 at ν₁ = M2; dH; K Z̃₂; K 89.96 | far_weighted_cert.csv | D2 certified at 91, 147 only (0.097): ν₁ ≥ 160 needs a monotonicity line; rest certified |
| Y₀ (2.27e-15) | JSON `y0` | code exists, not run for c90 |
| f; the inequality in balls | assembly script | **missing** (`far_weighted_block_forecast.py` only forecasts) |

## 9. Reruns, controls, planted errors
Author's `check` (c70, f70.pkl): base exit 0; `--mutate=gram a weight field iter box tail round sqrt2 strip y0` exit
1 each, with the FAIL line of its own check (`weight`, `gram` also fail the a† lines; `strip`, `sqrt2` fail bQ). Mine
(`check`, exit 0): `shift noweight fdformula leave gramlow gramshift dropW` exit 1 each. Planted in copies: leave_out
exponent doubled: the author's `check` exit 0, mine exit 1 (exponents 302, 118, 142 against 152, 60, 72); the
Cholesky shift with γ₁ for γ_{n+1}: the author's exit 0; the random matrices do not see it (typical backward error
4e-14, shift 7.7e-14), the formula line does (7.7e-14 against 2.0e-11).
