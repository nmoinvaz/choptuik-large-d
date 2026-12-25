# A_cut_second: a second program for the solutions with M harmonics at D = ∞ (#360)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).

`solver/inner_conv/nk_cut_second.py` proves that the M-harmonic system at D = ∞ has a solution whose series at the
center converges, one M at a time. It closes at every odd M from 1 to 25, M = 9 among them (§9), and its enclosures
meet the first program's (§11). Reviewed in [A_cut_second_review.md](A_cut_second_review.md), §12 and §13 excepted: the
results of §9 are *certified*. The word *closes* below was written before the review.

Sections 2 to 8 were written before the program; the wording of §5.2 was made to match it afterwards. The program and
its verdict at M = 9 were written without reading `nk_point.py`, `nk_fixed.py`, `nk_cert.py`, `trunc_*.py` or their
data; it starts from `nk_second.py` ([A_all_second.md](A_all_second.md)). The last paragraph of §1 and §§9 to 13 were
written after that verdict.

## 1. The two systems are one

Write [·] for the cut of a product to the harmonics of its result: D, P, Q, Y, Z have odd |μ| ≤ M, and C, E, c have
even |ν| ≤ M + 1. Products nest, and each one is cut before the next.

**The model of Theorem A** ([A_lemmas_M.md](A_lemmas_M.md) §1) is, in ξ, with s = iμω on harmonic μ,

```math
\xi^2 D' + s\,\xi D = [C S], \qquad \xi^2 S' + s\,\xi S = [C\,\xi D'] + [[C E] D] - [C D], \qquad \xi C' = [C E], \qquad E = \tfrac12 [D D].
```

In the note's z = ξ² variables, D = ξP, S = zQ, V = Q − (1+s)P, W = V + [(C−1)Q] and Ê = ½[PP]. The
last term of the V equation is [[CÊ]P], the order of the code (`lemma6_usys_M.SysUM`, `SysXiM`,
`fixed_point_M.py`, `inner_np.py`). The order [C[ÊP]] and a single cut of the triple product give other systems
(`--mutate=swap`, `--mutate=oneshot` below).

**The system certified here** is, with u = ξ², T = u d/du and Y, Z, c functions of (u, θ),

```math
(2T+1+\omega\partial_\theta) Y = [c Z], \qquad u(2T+2+\omega\partial_\theta) Z = 2T[c Y], \qquad 2Tc = \big[c\; \tfrac12 u [Y Y]\big].
```

This is [A_all.md](A_all.md) §1 at e = 0 with every product cut. At M = ∞ it has c = exp(¼∫Y²). With finite M that
exponential is not the solution: c is the solution of c = 1 + ¼∫₀^u [c[YY]] du.

**Lemma M** (*proved*). D = ξY, S = uZ, C = c turns the second system into the first, and every solution of the first
that is analytic at the center with C(0) = 1 and S = O(ξ²) arises so.

*Proof.* The first equation: ξ²D' = ξ²(1+2T)Y, so it reads ξ²(2T+1+s)Y = u[cZ]. The third: ξC' = 2Tc and E = ½u[YY].
The second is where the cuts matter. Its last two terms need ξC' = [CE], which is the third equation itself, with the
same cut. So

```math
[C\,\xi D'] + [[C E] D] - [C D] = [C\,\xi D'] + [(\xi C') D] - [C D] = (\xi\partial_\xi - 1)[C D],
```

because a cut is linear and commutes with d/dξ. With [CD] = ξ[cY] the right side is 2ξT[cY]. The left side is
ξ²S' + sξS = ξu(2T+2+s)Z. ∎

No product rule is used across a cut. The identity needs only that the factor [CE] of the second equation is the right
side of the third.

**Exact check** (`nk_cut_second_model.py`). It forms the series of P, V, C from the z equations above, and the series of
Y, Z, c from the second system, as two separate recurrences in exact Gaussian rationals at random rational
(ω, A, B_ν, C_ν). P = Y, Q = Z and C = c hold exactly to u¹² at M = 1, 3, 5, 9, at three points each. At the first point
of each M the first series also satisfies `lemma6_usys_M.rhs_gen_M`, the right-hand side Theorem A(M) integrates, in
ball arithmetic. From `solver/inner_conv`:

```
python3 nk_cut_second_model.py                                    # exit 0
python3 nk_cut_second_model.py --mutate=early --product=cY        # exit 1; also --mutate=late, --product=cZ|YY|cE
python3 nk_cut_second_model.py --mutate=swap                      # exit 1; also --mutate=oneshot
```

All eight early and late cuts exit 1. A late cut of [YY] changes nothing at M = 1, where [YY] has no harmonic above
M + 1, and fails at M = 3, 5 and 9.

**The first program's system.** [A_all_truncation.md](A_all_truncation.md) §2 defines F_M by E = ½[YY], c = 1 + ½∫[cE],
W = [cY], Z = BW, Φ = [cZ] and Y = AΦ, with the same phase row. That is the second system above, term by term, so Lemma
M applies to it, and the two programs and Theorem A speak of one model. That section says it does not show that these
cuts are those of A_lemmas_M.md §1; Lemma M does. A review added to `wip/i361-convergent` after this work began
(`A_all_truncation_review.md` point 1, commit e7b03a507) shows the same for `conv.py`'s system by another route. This
compares the definitions, not the code of `nk_point.py`; §11 compares the results.

## 2. Unknowns and the map

Fix ρ > 0. The unknowns are the scaled coefficients Y[j, μ] = Y_(j,μ) ρ^j (j ≥ 0, odd |μ| ≤ M), c[p, ν] = c_(p,ν) ρ^p
(p ≥ 0, even |ν| ≤ M + 1) and ω. Both are ℓ¹ sequences in the power. There are finitely many harmonics, so the only
infinite direction is the power. In scaled coefficients a product is the plain 2D convolution followed by the cut, and
‖[fg]‖ ≤ ‖f‖‖g‖, since a cut only drops terms. With d = 2j + 1 + iμω:

| operator | on scaled coefficients | norm at real ω |
|---|---|---|
| A | coefficient (j, μ) × 1/d | ≤ 1 |
| B | row j from row j+1, × 2(j+1)/(2j+2+iμω)/ρ | ≤ 1/ρ |
| 𝒞 | row p from row p−1, × ρ/p; row 0 is 0 | ≤ ρ |

```math
F_Y = Y - A[c\,B[cY]], \qquad F_c = c - 1 - \tfrac14\,\mathcal C[c[YY]], \qquad F_\omega = Y_{0,1} + Y_{0,-1}.
```

A zero with ω > 0 is a solution of section 1's system, analytic for |u| < ρ: A, B and 𝒞 are the three equations
coefficient by coefficient, and F_ω removes the shift of θ. Its data are D_(0,μ) = Y_(0,μ), so A = −Im Y_(0,1),
B_ν = −Im Y_(0,ν) and C_ν = Re Y_(0,ν).

The derivative of F = x − G at x = (Y, c, ω), applied to a unit vector e, with Z = B[cY]:

| column | Y rows of DG e | c rows of DG e |
|---|---|---|
| e a Y mode | A[c B[c e]] | ½𝒞[c[Y e]] |
| e a c mode | A[e Z] + A[c B[e Y]] | ¼𝒞[e [YY]] |
| ω | A′[cZ] + A[c B′[cY]] | 0 |

Here A′ multiplies by −iμ/d² and B′ by −2(j+1)iμ/(2j+2+iμω)²/ρ. The row F_ω has the entries 1 at Y_(0,±1). The c row
of a Y column is ½𝒞[c[Ye]] and not ½𝒞[[cY]e]: the two differ once there are cuts.

## 3. Method

The radii polynomial (Day, Lessard and Mischaikow, SIAM J. Numer. Anal. 45 (2007) *(not re-verified here)*) with a
Newton–Kantorovich step, as in A_all_second.md §3. The norm is ‖x‖ = ‖Y‖₁ + Σ κ_p |c_p|_1 + |ω|, with κ_p = κ_in for
p ≤ J and κ_far for p > J, both powers of 2. The *block* is every harmonic at powers ≤ J, and ω. A† = A_B ⊕ I, with A_B
a float approximate inverse of the block of DF(x̄) in the weighted coordinates. The centre x̄ is supported in the block.

**Theorem.** Let ‖A†F(x̄)‖ ≤ Y0, ‖I − A†DF(x̄)‖ ≤ Z < 1, and ‖A†(DF(x) − DF(x̄))‖ ≤ Z2(r)‖x − x̄‖ on the ball of radius
r about x̄. If p(r) = Z2(r)r² − (1 − Z)r + Y0 < 0, then F has exactly one zero in that ball.

*Proof.* Z < 1 makes A†DF(x̄), and so A_B, invertible, so A† is injective and zeros of F are fixed points of
T(x) = x − A†F(x). On the ball ‖T(x) − x̄‖ ≤ Y0 + Zr + Z2r² < r and ‖DT‖ ≤ Z + Z2r < 1. ∎

p(r) < 0 at r_max gives uniqueness in the ball of radius r_max; p(r) < 0 at r_min puts the zero within r_min.

## 4. Y0

x̄ is a set of integers on the grid 2^−128, with Y_(j,−μ) = conj Y_(j,μ), c_(p,−ν) = conj c_(p,ν) and Y_(0,1)
imaginary, so F_ω(x̄) = 0 exactly. It has finitely many coefficients, so F(x̄) has finitely many nonzero rows (powers
≤ 3J + 1), and all are formed in ball arithmetic. Y0 = Σ_r w_r |F(x̄)_r|, with w_r = ṽ_r d_r on block rows and d_r
outside, where ṽ are the column sums of |A_B| (weighted) and d_r = 1 for Y, κ_p for c. ∎

## 5. Z

Z is the largest weighted column sum of I − A†DF(x̄), over three sets of columns. N(f) is the ℓ¹ norm of a part of the
centre.

### 5.1 Block columns (powers ≤ J, every harmonic)

The block rows are (I − A_B DF_BB)e_k and the other rows are those of DG e_k. The sum is bounded by
colR_k + err_k + tail_k:

- colR_k is the column sum of |I − A^w DF^w| in float (A^w, DF^w are the weighted block matrices).
- err_k = γ(n + 4) (ṽᵀ|DF^w|)_k + (32U + γ(m + 4)) (ṽᵀG_abs)_k, with U = 2⁻⁵³, γ(n) = 4nU/(1 − 4nU), n the size of
  the block, m the number of intermediate indices of the longest matrix product, and G_abs the block assembled with
  every operand replaced by its modulus. The first term covers the rounding of the product A^w DF^w. The second covers
  the entries of DF^w: each operand is a float of an exact ball (c̄, Ȳ, Z̄, [ȲȲ] rounded once; α = 1/d and β computed
  from ω̄ rounded once), a term carries at most four such factors, under 32U together, and an entry is a sum of at most
  m terms. The factor 4 in γ covers complex arithmetic (Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd
  ed., §3.6 *(not re-verified here)*).
- tail_k bounds the rows outside the block, by the path sums of section 5.2 with the weight of the block rows set to 0.

For the ω column, tail is Σ|A′[c̄Z̄] + A[c̄B′[c̄Ȳ]]| over rows outside the block, formed in balls from x̄.

### 5.2 Columns at powers J < j0 ≤ J_w

(I − A†DF)e_k = A_B(DG e_k)_B ⊕ (DG e_k)_T. Each entry of DG e_k is a sum over paths of products of coefficients of the
centre and of |α|, |β| or ρ/p at rows fixed by the path. So the weighted column sum is at most the same sum with every
factor replaced by its modulus, the block rows weighted by ṽ d and the others by d, and divided by the column's own
weight (1 for Y, κ_far for c). The sums are vector–matrix products of the matrices of moduli, on index sets that hold
only the harmonics of each result, so each product is cut as in the map. Rows run to power J_w + 2J + 1. No such column
reaches a block row of c, so the weight κ_in plays no part here. The arithmetic is float, with a factor 1 + 10⁻⁹ for
rounding: each entry is a sum of fewer than 10⁵ nonnegative terms.

There is no tail in harmonics: the columns run over every harmonic of the model.

### 5.3 Columns at powers j0 > J_w ≥ J + 2

Every row reached is at a power ≥ j0 − 1 > J, outside the block. |α| ≤ 1/(2j+1), |β| ≤ 1/ρ, and 𝒞 divides by
p ≥ j0 + 1. Submultiplicativity gives:

- Y column ≤ N(c̄)²/(ρ(2J_w+1)) + ½ρκ_far N(c̄)N(Ȳ)/(J_w+2),
- c column ≤ [N(Z̄)/(2J_w+3) + N(c̄)N(Ȳ)/(ρ(2J_w+1)) + ¼ρκ_far N([ȲȲ])/(J_w+2)]/κ_far. ∎

## 6. Z2

On the ball of radius r let γ = 1/(1 − r/ω̄). A complex ω there has |2j+1+iμω| ≥ |2j+1+iμω̄|/γ, because
|2j+1+iμω̄| ≥ |μ|ω̄. So |A| ≤ a, |A′| ≤ a1, |A″| ≤ a2 and |B|, |B′|, |B″| ≤ b, b1, b2 with

a = γ, a1 = γ²/ω̄, a2 = 2γ³/ω̄², b = γ/ρ, b1 = γ²/(ρω̄), b2 = 2γ³/(ρω̄²).

Let Y_m = N(Ȳ) + r and c_m = N(c̄) + r/κ_min. A direction of unit norm is split into its parts in Y, κc and ω, whose
norms add to 1. So the second derivative is bounded by the largest of its bounds over pairs of parts. For G_Y, plus
κ_max times ¼ρ for G_c = 1 + ¼𝒞[c[YY]]:

| pair | from G_Y = A[cB[cY]] | from G_c |
|---|---|---|
| Y, Y | 0 | κ_max ρ c_m/2 |
| Y, c | 2ab c_m/κ_min | κ_max ρ Y_m/(2κ_min) |
| c, c | 2ab Y_m/κ_min² | 0 |
| Y, ω | (a1 b + a b1) c_m² | 0 |
| c, ω | 2(a1 b + a b1) c_m Y_m/κ_min | 0 |
| ω, ω | (a2 b + 2 a1 b1 + a b2) c_m² Y_m | 0 |

With K the largest row sum (G_Y + G_c), ‖A†(DF(x) − DF(x̄))‖ ≤ max(ṽ_max, 1) K ‖x − x̄‖, which is Z2(r). ∎

## 7. Reality, uniqueness without c, and Δ

**Reality.** S(Y, c, ω) = (Y*, c*, ω*), with (Y*)_(j,μ) = conj Y_(j,−μ) and the same for c, commutes with the cuts, A, B
and 𝒞, so F(Sx) = SF(x). x̄ and the norm are S-invariant, and so is the ball. The one zero x* in the ball is then fixed
by S (A† need not be invariant, and is not): Y is real on the circle and ω is real.

**The problem without c.** For given (Y, ω), c is fixed by F_c = 0: the map L_Y f = ¼𝒞[f[YY]] raises the power, so
‖L_Y^k‖ ≤ (ρ‖Y‖²/4)^k/k! and ‖(I − L_Y)⁻¹‖ ≤ exp(ρ‖Y‖²/4). From c − c̄ = (I − L_Y)⁻¹(¼𝒞[c̄([YY] − [ȲȲ])] − F_c(x̄)),
a solution with ‖Y − Ȳ‖ + |ω − ω̄| = x has ‖(x − x̄)‖ ≤ r_max when

x + κ_max e^{ρ(N(Ȳ)+x)²/4} [(ρ/4) x (2N(Ȳ)+x) N(c̄) + ‖F_c(x̄)‖₁] ≤ r_max.

The largest such x is r_orig. The solution is the only one with ‖Y − Ȳ‖ + |ω − ω̄| ≤ r_orig.

**Δ** = 2π/ω is enclosed from ω ∈ [ω̄ − r_min, ω̄ + r_min] in ball arithmetic. The data lie within r_min of the centre's
Y_(0,μ).

## 8. Trust

python-flint `arb`, `acb`, `acb_poly` (the centre's products, F(x̄), the tables); numpy float64 for the matrix product
and inverse, under the rounding model of section 5.1, which is assumed of the BLAS; sums of nonnegative floats with the
factor 1 + 10⁻⁹. The start values come from `conv.py` and carry no weight: the bounds are checked at whatever x̄ they
lead to. No `np.longdouble` is used.

## 9. Results

From `solver/inner_conv`, with one thread (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`):

```
python3 nk_cut_second.py table --Ms 1,3,5,7,9,11,13,15,17,19,21,23,25 --dir /tmp/nk_cut_second --csv data/nk_cut_second.csv
python3 nk_cut_second.py verify --centre /tmp/nk_cut_second/centre_M9.json --probe 3
```

The `table` command runs without the probe. The review ran it with `--probe 3` at every M from 1 to 13, and it passes.

Block powers J = 60, J_w = 110, ρ = 5/128, κ_in = 4, κ_far = 16, centre on the grid 2^−128. Each row of
[nk_cut_second.csv](../solver/inner_conv/data/nk_cut_second.csv) says: the M-harmonic system has one zero within r_min
(`radius_zero`) of the centre and no other within r_max (`radius_unique`); r_orig is `radius_unique_without_c`. The
radii of Δ and ω/ω∞ are enclosures, with ω∞ = 2π/1.64389375.

| M | Z | r_min | Δ | ω/ω∞ |
|---|---|---|---|---|
| 1 | 0.465 | 8.0×10⁻²⁶ | 2.115709672411595693990880 ± 3.1×10⁻²⁵ | 0.7769940136097239573150406 ± 4.7×10⁻²⁶ |
| 3 | 0.631 | 5.4×10⁻²⁰ | 1.6186379879339362308 ± 3.1×10⁻²⁰ | 1.0156030948577332960 ± 3.2×10⁻²⁰ |
| 5 | 0.654 | 4.8×10⁻¹⁹ | 1.645163152613229204 ± 2.3×10⁻¹⁹ | 0.999228403206567783 ± 5.4×10⁻¹⁹ |
| 7 | 0.664 | 2.0×10⁻¹⁸ | 1.64385172789109847 ± 3.1×10⁻¹⁸ | 1.00002556319903343 ± 3.1×10⁻¹⁸ |
| 9 | 0.667 | 6.7×10⁻¹⁸ | 1.64389466342629385 ± 4.8×10⁻¹⁸ | 0.99999944435229691 ± 3.5×10⁻¹⁸ |

M = 11 to 25 close too, with Z ≤ 0.669; r_min grows from 2.4×10⁻¹⁷ to 1.1×10⁻¹⁴, set by the rows of F(x̄) past the
block. At M = 9 the zero is the only one within r_max = 3.5×10⁻¹⁰, and without c within r_orig = 1.25×10⁻¹¹; A =
2.719204124438 at the centre. The run of all thirteen took 167 s and 4.0 GB at its peak (python-flint 0.9.0, FLINT
3.6.0, arm64 macOS).

## 10. Controls

All at M = 9, on the centre of §9. Each exits 1.

| `--mutate` | what is broken | outcome |
|---|---|---|
| `wshift` | ω of the centre + 10⁻⁶ | does not close: Y0 = 1.8×10⁻³ |
| `ainv` | A_B × 2.1 | does not close: Z = 1.69 |
| `drop` | the harmonics ±10 of c left out of [cZ] in F | does not close: Y0 = 3.9 |
| `early` | [YY] cut at M − 1 in F | does not close: Y0 = 1.2 |
| `late` | [cY] cut at M + 2 in F | does not close: Y0 = 2.0 |
| `tabs` | window and tail sums halved | still closes; the probe finds 31 columns above their bound |
| `farj` | far-power bounds halved | still closes; the probe finds 7 |

```
python3 nk_cut_second.py verify --centre /tmp/nk_cut_second/centre_M9.json --mutate wshift          # also ainv, drop, early, late
python3 nk_cut_second.py verify --centre /tmp/nk_cut_second/centre_M9.json --probe 3 --mutate tabs  # also farj
```

**The probe.** A halved bound need not stop the certificate, so `--probe N` tests the column bounds themselves. It
applies I − A†DF to unit vectors, with DG formed by direct 2D convolution rather than the program's matrices, and
requires each column's norm to be at most the bound used for it; the ω column is a central difference of the exact
residual. It shares A_B, the operators A, B, 𝒞 and the centre with the program. Unmutated it passes, with measured over
bound at most 0.66 in the block, 0.89 in the window and 0.80 at far powers.

## 11. Comparison with the first program

```
python3 nk_cut_second_compare.py                 # exit 0: 30 of 30 comparisons meet
python3 nk_cut_second_compare.py --mutate shift  # exit 1: 0 of 30 meet
```

Δ and ω/ω∞ meet `data/trunc_cut.csv` at every odd M from 1 to 25, and ω/ω∞ meets the certified intervals of
`data/theorem_A_frequencies.csv` at M = 1, 3, 5, 7. At M = 9 the two midpoints of Δ differ by 1.9×10⁻¹⁸, inside the sum
of the radii, 4.7×10⁻¹⁸. The programs share the model's equations, the start values from `conv.py`, python-flint and
numpy. The comparison sees Δ and ω only: a wrong bound on Z or a radius would not show in it. The second shares no code
with `nk_point.py`.

## 12. What this gives for Theorem A(9)

Theorem A(M) ([A_lemmas_M.md](A_lemmas_M.md) §6) says that y⁺ ≡ y⁻ holds at exactly one point of a box of the data, and
that the Jacobian of the multipliers is nonsingular there. At M = 9 this note gives part of that:

| statement at M = 9 | status | hypotheses or what is missing |
|---|---|---|
| The model has a real solution (Y, c, ω), analytic for \|u\| < 5/128, within r_min of x̄; ω and Δ are enclosed | closes (§9) | the trust of §8 |
| No other solution has ‖Y − Ȳ‖ + \|ω − ω̄\| ≤ r_orig | closes | same |
| The derivative of the series map is invertible at the solution | closes (Z < 1) | this is not the Jacobian of the multipliers |
| At its (F, ω), y⁺ ≡ y⁻, so S_ν = 0 for ν = 1, 3, …, 9 | follows, *conditional* on Braaksma's theorem | [A_stokes_link.md](A_stokes_link.md) Theorem 1 |
| Exactly one zero of the multipliers in a box of (A, ω, B_ν, C_ν) | not obtained | see below |
| The Jacobian of (Re S_ν, Im S_ν) is nonsingular at the zero | not obtained | Theorem A(M)'s route, lemmas 6a and 6b |

**H1.** It is Braaksma's theorem in the form of [A_stokes_link.md](A_stokes_link.md) §1.4, a cited theorem that is
assumed, here as in Theorem A(M). Nothing more is needed at M = 9: §1.3 and §1.4 there check its hypotheses for every
finite M, and [A_stokes_link_review.md](A_stokes_link_review.md) §1 reads them against the paper. Theorem 1 there uses
H1 and a positive radius of convergence. The series of x* is the formal solution of that note, by Lemma M, with F_μ =
Y_(0,μ)/2 and the same gauge.

**A box.** Uniqueness here is in a ball of the norm, at ρ = 5/128. Theorem 2 there gives every zero of the multipliers a
convergent series, but not the radius 5/128 and not a bound on its norm. So a box statement needs one more step: a proof
that every zero in the box has its series in the ball, or Theorem A(M)'s route. The box would be in all ten real data:
A, ω, and B_ν, C_ν for ν = 3, …, 9.

So this is not Theorem A(9). It gives existence of a zero at M = 9, *conditional* on Braaksma's theorem, once a review
accepts the program.

**M = 3, 5, 7.** [A_stokes_link.md](A_stokes_link.md) Corollary 4(b) identifies a solution whose series converges with
Theorem A(M)'s zero if its data lie in the certified box. Only ω was compared here (§11), so no identification is
claimed.

## 13. Not done

- No independent review of the program or of this note.
- No box in the data, and no Jacobian of the multipliers (§12).
- M above 25 was not run; the first program goes further.
- The code of `nk_point.py` was not read against §1.
