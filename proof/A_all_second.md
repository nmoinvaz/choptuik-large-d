# A_all_second: a second, blind closing of the echoing solution at D = ∞ with every harmonic (#361)

This note was written before the code's verdict and is the method of `solver/inner_conv/nk_second.py`. It uses
nothing of `nk_cert.py` or `nk_pilot.py` except the equations of the task, which were not read from them. Its status
words are those of AGENTS.md. What the code does is called *closes* here, not *certified*.

## 1. What is closed

Unknowns are ω > 0 and Y(u, θ) = Σ_{j≥0, μ odd} Y_(j,μ) u^j e^{iμθ}. With T = u d/du the equations at 1/n = 0 are

```math
(2T + 1 + ω∂_θ) Y = c Z, \qquad u(2T + 2 + ω∂_θ) Z = 2T(cY), \qquad c = \exp\left(\tfrac14 \int_0^u Y^2\, du\right),
```

with the time shift removed by Y_(0,1) + Y_(0,−1) = 0. The claim the code closes:

> There are an explicit centre (Ȳ, ω̄) and radii r_min < r_orig, so that the problem has exactly one solution (Y, ω)
> with ‖Y − Ȳ‖ + |ω − ω̄| ≤ r_orig, this solution lies within r_min of the centre, Y has real values on the circle and
> ω is real. Its Δ = 2π/ω is enclosed.

Here ‖f‖ = Σ|f_(j,μ)| ρ^j with ρ = 5/128, over every power j ≥ 0 and every odd harmonic μ, with no truncation. The
numbers are in §9. What is not proved by the code is listed in §10.

## 2. Formulation

The unknown is x = (Y, c, ω) in the scaled coefficients Y[j, μ] = Y_(j,μ) ρ^j, c[p, ν] = c_(p,ν) ρ^p (ν even). Then
ℓ¹ is an algebra whose product is the plain 2D convolution, ‖fg‖ ≤ ‖f‖‖g‖. The operators, with d = 2j + 1 + iμω:

| operator | on scaled coefficients | norm |
|---|---|---|
| A | multiply (j, μ) by 1/(2j + 1 + iμω) | ≤ 1/(2j+1) and ≤ 1/(\|μ\|ω̄) |
| B | row j′ → row j′−1, factor 2j′/(2j′ + iμω)/ρ | ≤ 1/ρ, and ≤ 1/(ρ\|μ\|ω̄) |
| C | row p−1 → row p, factor ρ/p | ≤ ρ/p |

The system is c a polynomial unknown instead of the exponential (it is the unique solution of c = 1 + ¼C(Y²c), a
Volterra equation, §8):

```math
F_Y = Y - A(c\,B(c\,Y)), \qquad F_c = c - 1 - \tfrac14\, C(Y^2 c), \qquad F_ω = Y_{0,1} + Y_{0,-1}.
```

Write F = x − G(x) with DF = I − DG. The ω appears only inside A and B. Derivatives of A, B in ω are −iμA² and
−2j′iμ/(2j′+iμω)²/ρ.

The columns of DG at a unit vector e are, with P = c̄Ȳ and Z = B(P):

| column | Y rows | c rows |
|---|---|---|
| e a Y mode | A(c̄ B(c̄ e)) | ½C(P e) |
| e a c mode | A(e Z) + A(c̄ B(e Ȳ)) | ¼C(Ȳ² e) |
| ω | A′(c̄B(c̄Ȳ)) + A(c̄ B′(c̄Ȳ)) (finite) | 0 |

The ω row of DF is the phase condition, whose column in Y is (Y_(0,1) + Y_(0,−1)).

## 3. Method

Radii polynomial with a Newton–Kantorovich step (Day–Lessard–Mischaikow, SIAM J. Numer. Anal. 45 (2007); the
Newton–Kantorovich theorem as in Hungria–Lessard–James, Math. Comp. 85 (2016)) *(references not re-verified here, see
notes/REF_CHECK.md)*.

The space is X = ℓ¹ for Y, c and ω with the weighted norm ‖x‖ = ‖Y‖ + Σ κ_p |c_p| + |ω|, where κ is constant in each of
three zones of c rows and columns: the block (κ_in = 4), the rows p ≤ J_B outside the harmonic block (κ_out = 4), and
the rows p > J_B (κ_far = 16). All three are powers of 2 here. The third solution uses 5, 6 and 16
([A_all_third.md](A_all_third.md)): `--dd` does not need powers of 2.

A† = A_B ⊕ I, where A_B is a float matrix (an approximate inverse of the block DF_BB in the weighted coordinates) on the
block (Y: j ≤ J_B = 60, |μ| ≤ M_B = 51; c: p ≤ 60, |ν| ≤ N_B = 50; and ω; n = 6284 unknowns) and I is the identity on
the tail.

**Theorem (radii polynomial).** Let ‖A†F(x̄)‖ ≤ Y0, ‖I − A†DF(x̄)‖ ≤ Z < 1 and ‖A†(DF(x) − DF(x̄))‖ ≤ Z2‖x − x̄‖ for
all x in B(x̄, r_max). If p(r) = Z2 r² − (1 − Z) r + Y0 < 0 for r = r_min and r = r_max (p is convex, so on the whole
interval), then F has exactly one zero in B(x̄, r_max), and it lies in B(x̄, r_min).

Proof: Z < 1 makes A†DF(x̄) invertible, so A† is onto. Then the square matrix A_B is onto, so it is invertible and A† is
injective, and the zeros of F are the fixed points of T(x) = x − A†F(x). T maps B(x̄, r) into itself with Lipschitz
constant Z + Z2 r < 1 when p(r) < 0, since ‖T(x) − x̄‖ ≤ Y0 + Z r + Z2 r² and ‖DT‖ ≤ Z + Z2 r. The contraction principle
finishes. ∎

The three constants are proved in §4 to §7, for the weighted norm above, in the following order: Y0 (exact
residual), Z (columns), Z2 (second derivative).

## 4. The centre and Y0

The centre is a set of integers on the grid 2^−128, each of Y (odd μ), c (even ν) and ω, with the symmetry
Y_(j,−μ) = conj Y_(j,μ) (so Y_(0,1) is purely imaginary and Y_(0,1) + Y_(0,−1) = 0 exactly). The support is j ≤ 70,
|μ| ≤ 91 for both. It comes from start values refined in float, then four exact Newton steps on the block rows
(`polish`: the exact residual rounded to a float, multiplied with A_B, subtracted as integers).

Because the support is finite, F(x̄) has finite support (J = 210 rows, 547 harmonics) and is computed with no tail, in
ball arithmetic at 700 bits. The products use Kronecker substitution on `fmpz_poly` and `acb_poly`, with exact integers;
the only balls are in α, β and the factor ρ/p. So:

**Lemma Y0.** Y0 = Σ_r w_r |F(x̄)_r| over all rows, where w_r = ṽ_r d_r on block rows, d_r on tail rows, ṽ the column
sums of |A^w|. The sum runs over the finitely many rows with F(x̄)_r ≠ 0, with `acb` upper bounds of each |·| (`upper`:
the hypot of the midpoints, times 1 + 10⁻¹⁵, plus both radii) and a final factor 1 + 10⁻⁹ for the float sum.

Proof. ‖A†F‖ = ‖A_B F_B‖ + ‖F_T‖, with the weights, and ‖A_B f‖ ≤ Σ ṽ_r |f_r|. ∎

## 5. Z: the columns

I − A†DF(x̄) is bounded by its largest weighted column sum. Let k be a column and e_k its unit vector.

* k in the block: the block rows are (I − A_B DF_BB)e_k; the tail rows are (DG e_k)_T. (§5.1)
* k outside the block: (I − A†DF)e_k = A†DG e_k = A_B (DG e_k)_B ⊕ (DG e_k)_T, because A† e_k = e_k. (§5.2)

In both cases the sum is taken in the weighted norm, and divided by the weight of the column's own unit vector (1 for Y;
κ of its zone for c).

### 5.1 Block columns

**Lemma Z-block.** For a block column k, the weighted sum is ≤ colR_k + err_k + tail_k, with
* colR_k = Σ_i |(I − A^w DF^w)_{ik}| (float, the matrix product),
* err_k = γ_{n+1} (ṽᵀ|DF^w|)_k + (4·10⁻¹⁵ + γ_{n_in+8}) (ṽᵀ|G^w_abs|)_k, where G_abs is DF assembled with every
  operand replaced by its absolute value (so it is ≥ the entrywise absolute value of each DG entry),
* tail_k, the sum over tail rows of weighted |(DG e_k)_r| (§5.3, with the block rows given weight 0).

The proof is that of the rounding model: a float dot product of n terms has relative error ≤ γ_n = nU/(1 − nU) of the
sum of absolute values (U = 2⁻⁵³); the factor ṽᵀ is the column sum of |A^w|, so it bounds the effect of every error on
DF in the block on I − A^w DF^w. The entries of DF^w are not exact: each is a float sum of n_in = len(`ej`) products,
whose operands are floats of exact numbers (the center's c̄, Ȳ rounded to float: relative error ≤ U each; α, β evaluated
in float: a few U; ω̄ rounded to float: ≤ U on each α, β because |μω|/|d| ≤ 1; the product tables P, Z, P2, Y2, Gw taken
as the exact balls' midpoints rounded once to float, relative U). 4·10⁻¹⁵ ≈ 36U covers the operand roundings; γ_{n_in+8}
the sums and the scaling by κ (exact for powers of 2). The product table, not an FFT, is used because an FFT has an
absolute error, which is not relative to each entry (this was a gap in an earlier draft, closed in the code:
`exact_products`).

The block's DG entries are complete: the intermediate rows of A(cB(c·)) for a target row j ≤ J_B run over 1 ≤ j′ ≤ J_B +
1 and harmonics |m| ≤ M_B + M_c (c̄ has support M_c = 91), a finite list (`ej`, `em`). Paths that leave the block and
come back are in these sums (they run through intermediate rows and harmonics that are not block indices), and paths
that leave and do not come back are in the tail rows of §5.3.

### 5.2 Columns outside the block, in the window

The window is j0 ≤ J_w = 120 and |μ0| ≤ M_w = 600, outside the block.

**Lemma Z-window.** The weighted column sum of DG e_k over all rows, with weight ṽ_r d_r on block rows and d_r on tail
rows, is bounded by the "path sums": the same expressions as in §2, with every operand replaced by its absolute value
and all products carried out exactly in the sense of nonnegative sums.

Proof. Each entry of DG e_k is a finite sum of products of one coefficient of c̄ (or Ȳ, P, Z, Ȳ²), factors α, β at rows
and harmonics that are fixed by the path, and the unit e_k. The triangle inequality bounds its modulus by the same sum
of moduli.
|α(j, μ)| = 1/hypot(2j+1, μω̄) and |β| = 2j′/hypot(2j′, μω̄)/ρ are exact functions of the path indices (no estimate
of a decay is used; the 1/(|μ|ω̄) gain of A is built into the numbers). The sums are carried out as 2D correlations
(`corr`) over the nonzero entries of the nonnegative kernels (c̄, Ȳ, P, Z, Ȳ²), on grids that include every row and
harmonic the support can reach (R = J_w + 2J_c + 4 rows, M_g = M_w + 4M_c + 4 harmonics), in floats, with factor 1 +
10⁻⁹ for the rounding of sums of nonnegative terms (at most some 10⁵ terms, each with relative error ≤ 10⁻¹⁵). ∎

### 5.3 Tail rows of a block column

The same path sums, with the weight of the block rows set to 0 (`window(True)`), bound the tail rows of a block column.
This is the weighted sum of |(DG e_k)_T|.

The ω column has no unit vector; its tail rows are bounded by Σ|Gw| over the tail, with Gw the exact (ball) ω-derivative
of GY (support finite).

### 5.4 Columns beyond the window

Both cases use ‖fg‖ ≤ ‖f‖‖g‖ and the exact support of c̄, Ȳ. N_c, N_Y, N_Z, N_P, N_{Y²} denote the ℓ¹ norms of the
centre's c̄, Ȳ, Z, P, Ȳ² (upper bounds from `upper`).

**Lemma Z-far-j** (j0 > J_w ≥ J_B + 2, any μ0). The rows touched by a column at j0 are at rows ≥ j0 − 1 > J_B, outside
the block, with the weight of the zone κ_far. Since |α| ≤ 1/(2j+1), |β| ≤ 1/ρ, and C divides by p ≥ j0 + 1:

* Y column ≤ N_c²/(ρ(2J_w+1)) + ½ρκ_far N_P/(J_w + 2),
* c column ≤ [N_Z/(2J_w+3) + N_Y N_c/(ρ(2J_w+1)) + ¼ρκ_far N_{Y²}/(J_w+2)]/κ_far.

Proof. A(c̄B(c̄e)): the rows after B are ≥ j0 − 1 ≥ J_w, so |α| ≤ 1/(2J_w+1); the factor |β| ≤ 1/ρ; ‖c̄‖² for the two
multiplications. ½C(P e): rows p ≥ j0 + 1 ≥ J_w + 2, each term has the factor ρ/p ≤ ρ/(J_w+2), weight κ_far. For a c
column: A(eZ) at rows ≥ j0, |α| ≤ 1/(2j0+1) ≤ 1/(2J_w+3); the second term as the Y column's with one c̄ replaced by Ȳ;
¼C(Ȳ²e) as above. ∎

**Lemma Z-far-μ** (|μ0| > M_w, j0 ≤ J_w). A multiplication by c̄ moves a harmonic by at most M_c, so every harmonic
reached by A is ≥ |μ0| − (shifts), and A gives 1/(|μ|ω̄) there. Here it is crucial that the number of c̄ factors that
can move the harmonic back toward 0 is bounded (two for a Y column, one c̄ and one Ȳ for a c column), so |μ| ≥ M_w + 1 −
(their supports):

* Y column: Y rows ≤ N_c²/(ρω̄(M_w + 1 − 2M_c)); c rows ≤ the Y → c profile.
* c column: Y rows ≤ [N_Z/(ω̄(M_w + 1 − hw(Z))) + N_Y N_c/(ρω̄(M_w + 1 − hw(Ȳ) − M_c))]/κ_out; c rows ≤ the c → c
  profile.

The profiles are the constants Σ_{p,ν} ½ρκ_p/p |P_{p−1,ν}| and Σ_{p,ν} ¼ρκ_p/p |Ȳ²_{p−1,ν}|, which do not depend on μ0
once every row reached is outside the block (|μ0| − hw(P) > N_B), because no α or β is involved; they are read from the
window arrays at the columns μ0 = ±(M_w − 1), ±M_w (all rows reached are outside the block there too, M_w − 182 > 51).
The c column is divided by κ_out, not the true weight κ_far when j0 > J_B, which is larger: that only overestimates. For
all of the rows reached, 419 > M_B, so the weights are 1 or κ and the block's ṽ is not involved. ∎

Z is the largest of the seven numbers (block, window Y, window c, far-j Y and c, far-μ Y and c).

## 6. Z2

**Lemma Z2.** On B(x̄, r), with γ = 1/(1 − r/ω̄) (a ball in complex ω has |d| ≥ |d̄|(1 − r/ω̄) since |μ| ≤ |d̄|/ω̄),
the operators obey |A| ≤ γ, |∂_ωA| ≤ γ²/ω̄, |∂²_ωA| ≤ 2γ³/ω̄², and B the same with an extra 1/ρ (a = γ, a1 = γ²/ω̄,
a2 = 2γ³/ω̄², b = γ/ρ, b1 = γ²/(ρω̄), b2 = 2γ³/(ρω̄²)). With Y_m = ‖Ȳ‖ + r, c_m = ‖c̄‖ + r/κ_min and κ = κ_min:

K_Y = 4ab·c_m/κ + 2ab·Y_m/κ² + 2(a1b + ab1)c_m² + 4(a1b + ab1)c_m Y_m/κ + (a2b + 2a1b1 + ab2)c_m² Y_m,
K_c = κ_max·¼ρ(2c_m + 4Y_m/κ),

and ‖A†(DF(x) − DF(x̄))‖ ≤ ‖A†‖(K_Y + K_c)‖x − x̄‖ ≤ Z2‖x − x̄‖ with Z2 = max(ṽ_max, 1)·(K_Y + K_c)(1 + 10⁻⁹).

Proof. DF = I − DG, and G_Y = A(cB(cY)) is trilinear in (c, c, Y) and depends on ω through A and B, so for two unit
directions h, h′ the second derivative is a sum of terms of three kinds. (1) Two of the directions fill two of the three
slots: 4 terms (δc, δY) and 2 terms (δc, δc′) give 4ab c_m/κ and 2ab Y_m/κ², as each of the slots not filled by a
direction holds c_m or Y_m. (2) ω in one direction, another in a slot: (a1b + ab1) times the products of norms, counted
2, 4 times; (3) ω twice: (a2b + 2a1b1 + ab2)c_m²Y_m. G_c = 1 + ¼C(Y²c) gives ¼ρ(2c_m h h′ + 4Y_m h_Y h′_c) at weight
κ_max. G_ω is linear. Finally ‖A†z‖ ≤ max(ṽ_max, 1)‖z‖ as in §4. ∎

## 7. The solution, its reality, Δ

**Corollary (existence and uniqueness for F).** Z < 1 and p(r) < 0 for r in a window [r_min, r_max] gives, by §3,
exactly one zero of F in B(x̄, r_max), within r_min of x̄.

**Reality.** Let S(Y, c, ω) = (Y*, c*, ω*) with (Y*)_(j,μ) = conj Y_(j,−μ), the same for c. S is an antilinear algebra
automorphism of the scaled algebra (conjugation composed with μ → −μ), and A_{ω*}∘S = S∘A_ω, B alike, C real, so F(Sx) =
S F(x), including F_ω. The centre is S-invariant by construction, the norm is S-invariant, so the ball is. The zero x*
is unique in the ball and Sx* is a zero there: Sx* = x*. That is Y_(j,−μ) = conj Y_(j,μ) (Y real-valued on the circle),
c real, and ω = ω*, real.

**Lemma (the original problem).** A solution (Y, ω) of the original problem (c = the Volterra solution) within r' of the
centre gives a zero of F in the ball of radius r_max if r' is as in the next statement. Let x = ‖Y − Ȳ‖ + |ω − ω̄|.
Subtracting the equation of c̄ from that of c = 1 + L_Y c with L_Y f = ¼C(Y²f):

(I − L_Y)(c − c̄) = ¼C((Y² − Ȳ²)c̄) − F_c(x̄).

L_Y raises the row index, and L_Y^k f has the factor ∏ρ/p_i with p_i ≥ i, so ‖L_Y^k‖ ≤ (ρ‖Y‖²/4)^k/k! and
‖(I − L_Y)^{-1}‖ ≤ exp(ρ‖Y‖²/4). With ‖Y² − Ȳ²‖ ≤ x(2‖Ȳ‖ + x), the weighted ‖x‖_X is at most

x + κ_max e^{ρ(‖Ȳ‖+x)²/4} [ (ρ/4) x (2‖Ȳ‖ + x)‖c̄‖ ] + κ_max e^{ρ(‖Ȳ‖+x)²/4} ‖F_c(x̄)‖,

and r_orig is the largest x for which this is ≤ r_max. (`original_radius`, by bisection on this monotone function.) The
zero x* of the Corollary has Y*, ω* with ‖Y* − Ȳ‖ + |ω* − ω̄| ≤ r_min ≤ r_orig, and c* the Volterra solution of Y* (c*
is unique given Y*: the same bound), so (Y*, ω*) is a solution of the original problem, and no other lies within r_orig.

**Δ.** Δ = 2π/ω ∈ 2π/[ω̄ − r_min, ω̄ + r_min], evaluated in `arb` at 200 bits from the exact rational ω̄ = wi·2⁻¹²⁸.

## 8. Rounding, trust and what the code does not check

The code's trust base: python-flint `arb`/`acb` and `fmpz_poly` (python-flint 0.9.0, FLINT 3.6.0, recorded in the
output), numpy float64 (the matrix product and inverse, to which the statements of §5.1 apply, with the stated model of
rounding: n terms, γ_n), `scipy.signal.fftconvolve` (used for the probe and the polish only, never for a quoted number).
The constants 4·10⁻¹⁵ and 1 + 10⁻⁹ are an engineering margin on a documented model, not a proof of the BLAS's rounding:
numpy's matmul is not guaranteed to be a plain dot product. The first is ≥ 36U of operand rounding, the second ≥ 10⁶ γ_n
for n ≲ 10⁵, and `INF` is applied to each nonnegative sum. The probe (§9) checks the products against an independent
evaluation.

## 9. Controls and results

Command: `python3 solver/inner_conv/nk_second.py centre --start start_first.csv --out centre_361.json` builds the
centre, and `... verify --centre centre_361.json --probe 8` checks it. `--mutate=` names: `cexp` (¼ → ½ in c's
exponent), `wshift` (ω̄ + 10⁻⁶), `ainv` (A_B at an ω off by 10⁻³), `tail` (far-j Y bound replaced by 5), `tabs` (all
tables of the window halved: the probe must fire), `tailw` (the ω column's tail bound halved: the probe's finite
difference must fire). The probe applies the derivative of the equations, evaluated with `Float` and `fftconvolve` on
grids that include the whole support (it shares the equations with the bounds, not their path sums), to random unit
columns, inside the block, beside it, far in μ, far in j, and compares the measured weighted column sum with the table's
number.

`start_first.csv` is not stored in this repository, and the start file of the run below was not kept. A file of the same
form is in the raw-data repository, folder `I361-second-nk-mm5/`, with `start_first.py`. Its docstring says how it is
made: `conv.py zero first 60 0.04 3,9,15,21,27,33,41 --out=STATE.npz` writes a state, and `start_first.py` turns that
state into the csv. [A_all_second_nk.md](A_all_second_nk.md) 8 used that file, which gives Y0 4.38×10⁻¹⁵ where the run
below has 4.03×10⁻¹⁵.

Results (run of 2026-12-24, `out-361nk/final.log`, python-flint 0.9.0, FLINT 3.6.0, 183 s):

| quantity | value |
|---|---|
| Z, block columns | 0.5987 |
| Z, window Y / window c | 0.6570 / 0.7243 |
| Z, far j, Y / c | 0.2755 / 0.1564 |
| Z, far μ, Y / c | 0.6770 / 0.6382 |
| Z (largest) | 0.7243 |
| Y0 | 4.031×10⁻¹⁵ |
| ‖A†‖ | 3.119×10⁶ |
| window of r where p < 0 | [1.496×10⁻¹⁴, 1.259×10⁻¹⁰] |
| r_orig (original problem) | 4.425×10⁻¹² |
| ω̄ | 3.82213590495805 (grid 2⁻¹²⁸), ± 1.50×10⁻¹⁴ |
| Δ = 2π/ω | [1.64389374512536 ± 8.93×10⁻¹⁵], midpoint 1.6438937451253575 |

The ± on ω is a rigorous enclosure (r_min), not a spread over fit choices. The probe's measured-to-bound ratios: block
0.001–0.961 (19 columns), window 0.642–0.998 (48), far j 0.119–0.776 (16), far μ 0.045–0.946 (16), ω column 1.000.
Controls (each exits 1): `cexp` Y0 = 1.2×10³; `wshift` Y0 = 1.8×10⁻³; `ainv` Z = 680; `tail` Z = 5; `tabs` the probe
lists 14 columns above the halved tables; `tailw` the probe's ω column check fires.

## 10. Not proved here

* That the equations are those of the problem (they are the task's; the exact residual and Δ agree with the expected
  1.6438937451253575…).
* The BLAS rounding model (§8).
* That the probe samples are enough: it is a test, not a proof (the bounds are, by §5).
* Nothing is claimed for ρ other than 5/128 or other blocks; the radii window and Z are those of the one run.
* The second solution (Δ = 1.4960…) is not closed by `nk_cert.py` at ρ = 5/128, and §12 closes it with `nk_point.py` at
  another ρ. `conv.py zero second 46 0.0361 5,7,…,21` (run here,
  `out-361nk/ref_nk/ second_start.log`) gives Δ = 1.49602278 and A = 3.66851127. Its printed radius estimate (a
  numerical estimate of the start, not a bound) falls with M: 0.0460, 0.0448, 0.0438, 0.0430 at M = 15, 17, 19, 21,
  against 0.0693 at M = 21 for the first solution. So ρ = 5/128 is likely too large for it, and a closing needs a
  smaller ρ with a retuned block, κ and windows.

## 11. Comparison with `nk_cert.py`

Done after the verdict of §9, with the file read from `origin/wip/i361-nk-review` (blob 093e3dad). Line numbers are
those of that file.

**What the two share.** The equations of the task and the map F(Y, ω) = (Y − A(cB(cY)), Y₀,₁ + Y₀,₋₁) with c =
exp(¼∫Y²); the scaled ℓ¹ algebra (ρ^j weights); a Newton–Kantorovich theorem with an approximate inverse that is a float
matrix on a block and the identity outside; python-flint balls for the centre and the fields (python-flint 0.9.0, FLINT
3.6.0 in both runs); numpy float64 for the matrices of the near columns; the reflection argument for reality. The start
values come from `conv.py` in both (my centre was polished from its start file).

**What differs.** nk_cert.py eliminates c: x = (Y, ω), so there is no separate step from a polynomial c to the original
problem (my §7 has one). It carries each field as a polynomial plus a norm bound `e` of the part left out (lines 31–68),
and my centre is exact integers on a grid with no remainder. Its fields come from a Taylor polynomial of exp(q/2⁵) and
five squarings (lines 74–86); mine from an exact Kronecker product. It uses ρ = 37/1024 here and a smaller block
(J, M) = (80, 45) with the centre at that size; mine ρ = 5/128, block 60 × 51, centre 71 × 91. Its rounding bound is
the standard 4(k+4)2⁻⁵³|A||B| (line 133, `g4`); mine adds fixed margins (§8).

**Its result**, run here on 2026-12-24 (`nk_cert.py first21.npz 80 45 --M2=105 --d1=16 --rho=37/1024`, exit 0, 492 s,
`out-361nk/ref_nk/row1.log`): Z = 0.3800, R = 7.94×10⁻¹², C2 = 6.55×10⁷, r = 2.56×10⁻¹¹, and
Δ = [1.6438937451 ± 3.64×10⁻¹¹]. The ± is the enclosure of the one zero in its ball (r), like my r_min. The enclosures
overlap: its interval holds mine, [1.64389374512536 ± 8.93×10⁻¹⁵], whose midpoint differs from its printed centre by
2.5×10⁻¹¹ at most. Its printed digits stop at the ± so the midpoint is not given beyond 10 digits.

**Bounds of nk_cert.py I checked and found no fault in.**

* Product remainder (line 55): e·‖t‖ + e′·‖s‖ with norms that include the remainders. Correct and slightly generous.
* `integral` (line 70) and `apply_B` (line 90): ‖∫‖ ≤ ρ and ‖B‖ ≤ 1/ρ. Correct. B drops row 0, as 2T does.
* Taylor remainder of the exponential (line 84): n²⁰/20!·eⁿ with n the norm of q/2⁵ including its remainder. Correct.
* The second derivative (lines 174–175): g′, g″, h′, h″ and the weights 1/KAPPA are the derivatives of the majorant of
  the section 3 text, and max(g″h, g′h′, gh″)(t+s)² bounds the quadratic form. Correct. The factor ρ(‖Y‖t + t²/2) in g
  is twice the ρ(2‖Y‖t + t²)/4 that is needed, so it is safe.
* Weight of X′ on the second derivative (line 160, `XA`): a row-wise weight times |A|, which is the ℓ¹ norm of X′A.
* Far-harmonic constant (line 166): (t+1)/(t²+a²) ≤ 1/(2a) + 1/a². I checked it at a = 0.5, 1, 2, 4.

**What I think is not proved, or only asserted, in the file.** None of these is a bound I can show wrong.

1. Lines 148–163 (`spread`, `cut`, `back`): the combination of tail profiles for the far columns has a prose
   justification in the section 3 text of its notes ("a middle harmonic above L_m that returns"), not a formula by
   formula one. The constants in `back` (line 162, the products with `XA`, `nc*nW/rf`, `nG`) follow the prose but I did
   not derive each term. This is the part I would review first.
2. Line 163, `err`: the fields' float64 error enters through ‖X′‖ and `3*op*(ew/w0 + 1e-14)`. The 1e-14 is a margin.
3. Lines 129 and 130: factors 1 + 10⁻¹⁰ and 1.001 on float sums stand for the rounding of sums of up to n ≈ 8·10³ terms
   (n·2⁻⁵³ ≈ 10⁻¹²). True, but not written out.
4. Line 133, `g4`: the rounding of complex products is taken as 4(k+4)u, without the complex-arithmetic
   constant stated. It is an engineering margin of the same kind as mine.
5. Reality: line 6 says "since F and the ball are symmetric" with no word on why X′ need not be symmetric for it
   (it is not needed: the zero is unique in the ball). The code does symmetrize X (line 109).
6. The centre file (line 127, `--save`) writes doubles, so a run from `center*.json` starts from a double centre; the
   runs with `--goal=1e-14` are consistent with that. It does not change a bound.

**Costs.** Its 4-thread run peaked at 11.5 GB resident (`/usr/bin/time -v`), above the 9 GB limit of this task. It was
run once and not repeated.

## 12. The second echoing solution

`nk_point.py` closes the second solution at D = ∞, every harmonic, at ρ = 1/36. The claim is that of §1 with this
centre, this ρ and these radii.

| quantity | value |
|---|---|
| ρ, block (J, M), window M2 | 1/36, 90, 41, 161 |
| centre box (J_c, M_c), cuts (dN, dL) | 130, 121, 80, 130 |
| \|F\| at the centre | 3.0×10⁻³⁰ |
| \|Y\|, \|c\| | 19.856, 1.6998 |
| \|X′\|, \|X′A\| | 6.20×10¹⁰, 1.25×10⁹ |
| R | 3.58×10⁻¹⁷ |
| Z: block 0.4074, next to the block 0.6501, j > 91 0.6519, \|μ\| > 161 0.5971, w 0.27 | 0.6519 |
| C (bound of \|X′F″\|) | 1.20×10¹³ |
| r | 2.06×10⁻¹⁶ |
| R + (Z − 1)r + Cr²/2 | −3.55×10⁻¹⁷ |
| Z + Cr | 0.6544 |
| Δ = 2π/ω | [1.496022781007737 ± 5.22×10⁻¹⁶] |

The ± is the radius r of the ball that holds the one zero, as in §9. The first solution's Δ is
[1.64389374512536 ± 8.93×10⁻¹⁵] (§9), so the two enclosures are disjoint. The run is `out-361nk/s2/run36c.log` (43 min,
7.3 GB resident, exit 0), python-flint 0.9.0, FLINT 3.6.0, float64 with OpenBLAS at 4 threads, code `b39fa6a1a`.
`346e01466` makes the same V bit for bit (hash checked at 2 threads; the BLAS thread count changes V's last bits).

**Why ρ = 1/36.** The block of F′ has a pair of near-null singular values that fall roughly like ρ²³ as ρ falls, so a
small ρ makes ‖X′‖ large (6.2×10¹⁰ here). A larger ρ makes the tail bounds much worse: the float estimate of the
high-harmonic column at M2 = 141 is 0.80 at 1/36, 1.4 at 1/32, 2.3 at 1/30 and 5.0 at 1/28 (`s2/forecast_norms.py`).
At 1/36 the two requirements fit.

**What changed from the first `nk_point.py` runs.** The first run at 1/36 (`run36b_90_41_141.log`) did not close: Z was
33.04 and R 2.8×10⁻¹². Four terms of `bounds` were too coarse at ‖X′‖ ~ 10¹⁰.

1. The rounding of the float matrix V was charged as one sum over len(jr) ≈ 2×10⁴ terms. A column of V is a sum, over at
   most N1 + 2 powers, of float matrix products of inner length len(o). The error of that chain is at most
   γ_len(o) + γ_(N1+2) times the same chain on moduli, so `g4(len(o) + N1 + 2)` replaces `g4(len(jr))`, about 55 times
   smaller. The operation count is 2·m_it + 12, up from 2·m_it + 6.
2. The rounding was multiplied by the largest weight of X′A and by the operator norm. It is now weighted by column:
   `Matrices.weighted(wt)` runs the same chain on the moduli of every operand and returns the column sums of wt times
   the result, which is entrywise at least |V| as every step multiplies or adds nonnegative numbers. At M2 61, dN 80 the
   term `err` is 0.171 (`s2/tnew.log`).
3. `high` and `wide` carried a rounding term for V. They bound the columns past the block by norms of the fields and
   never use V, so they keep only the float-norm terms (`errf`).
4. The wide column used the largest weight XA for every harmonic it can land in. A column past M2 reaches harmonic m of
   the block rows with a shift of at least M2 + 2 − m, and the block rows of harmonic m weigh aw[m]. `land(M2)` is
   Σ aw[m]·moved(M2 + 2 − m).

R carried AG.e·‖X′‖, the rounding of the fields past the box. AG.e is 4.5×10⁻²³ at (dN, dL) = (30, 44), 8.5×10⁻²⁵ at
(40, 130) and 5.8×10⁻²⁸ at (80, 130) (`s2/ag_probe.py`), so (80, 130) gives R 3.58×10⁻¹⁷.

The matrices are built in chunks of 12 powers. The peak is 7.3 GB; the first build at this size was killed at 12 GB.

**Checks that can fail.** CENTRE is `out-361nk/s2/centre_32.json`; both scripts are run from `solver/inner_conv`.

| check | command | result | exit |
|---|---|---|---|
| V against the same chain in 80-bit longdouble, error / bound | `rounding_check.py CENTRE 1/32 12 11 31` | PASS, 3.8×10⁻⁴ | 0 |
| the same with the bound divided by 10⁶ | `… --mutate=gam` | FAIL, 3.8×10² | 1 |
| the columns at the window's edge, mass into the block rows / `land` | `landing_check.py CENTRE 1/32 12 11 31` | PASS, 9.0×10⁻⁵ | 0 |
| the same with the bound divided by 10⁶ | `… --mutate=land` | FAIL, 90 | 1 |

Two runs of the whole certificate with a mutation, on the closing configuration, from an archive of `346e01466`
(`out-361nk/s2/ctl_shift.log`, `ctl_inverse.log`; 45 and 43 min, 7.4 and 7.3 GB):

| mutation | decisive line | exit |
|---|---|---|
| `--mutate=shift`: ω moved by 10⁻⁶ before the defect | R 2.89, \|X′F″\| ≤ ∞, DOES NOT CLOSE | 1 |
| `--mutate=inverse`: X′ times 2.1 | Z 1.9556 (block column), Z + Cr 5.7358, DOES NOT CLOSE | 1 |

The unmutated run closes with R 3.58×10⁻¹⁷ and Z 0.6519.

**Not proved here.** The rounding model of §8 holds in this section too: the bound of point 1 treats each product as a
sum of len(o) + N1 + 2 terms in any order, which is the standard model and not a property of numpy's matmul. The landing
check is a test of `land` on a small case (ρ 1/32, M2 31, block 12 × 11), not on the closing configuration. That the
equations are those of the problem is the task's, as in §10.
