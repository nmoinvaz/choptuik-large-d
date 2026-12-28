# Tools to certify solution 1 over a box of D, 100 to 175: the float products and the FFT (#89)

Status words: *proved* (by hand), *certified* (computer-assisted), *numerical evidence*, *assumption*. Nothing here
certifies a claim about D 100 to 175. It states what each program bounds. Code (new files, none of the solver files
that carry recorded hashes is edited):
[far_box_bn.py](../solver/inner_conv/far_box_bn.py) (section 1),
[far_box_fft.py](../solver/inner_conv/far_box_fft.py) and
[far_box_rate.py](../solver/inner_conv/far_box_rate.py) (section 2). Out of scope until sections 3 and 4 are written.

## 1. b_N by a float product with its rounding (`far_box_bn.py`)
The docstring of `product_bound` is the statement; this is its proof.

**Lemma 1** (*proved*). Let X and V be complex matrices, X of k columns, and G = X V. Form the complex product from
four real products by any conventional real matrix product (any order of the sums, FMA allowed):
Gr = fl(fl(Xr Vr) − fl(Xi Vi)), Gi = fl(fl(Xr Vi) + fl(Xi Vr)). Then entrywise
|fl(G) − G| ≤ √2 γ_{k+1} |X||V|, γ_n = n u/(1 − n u).

*Proof.* A real product of inner dimension k has |fl(AB) − AB| ≤ γ_k |A||B| (Higham, *Accuracy and Stability of
Numerical Algorithms*, 2nd ed., §3.5 *(unverified: cited from memory)*). The real part is the difference of two such
products and one subtraction, which adds u: its error is at most γ_{k+1}(|Xr||Vr| + |Xi||Vi|). Likewise the imaginary
part with (|Xr||Vi| + |Xi||Vr|). The vector (|xr||vr| + |xi||vi|, |xr||vi| + |xi||vr|) has Euclidean length at most
|x||v| by Cauchy–Schwarz summed over the inner index, so the modulus of the error is at most √2 γ_{k+1} |X||V|. ∎

**Using it with floats.** |X||V| is itself a float product of moduli (hypot, relative error 4u each). The program
multiplies the float product by (1 + 4u)²/(1 − γ_k), which bounds the exact |X||V|, and adds 4(k + 1)·2⁻¹⁰⁷⁴ per entry
for underflow (2⁻¹⁴⁹ for float32). The hypot of a subnormal entry is rounded to the grid 2⁻¹⁰⁷⁴ and not to 4u relative,
so each entry of the product of moduli gains 0.505·2⁻¹⁰⁷⁴ (Σ_j |X_ij| + Σ_j |V_jl|) (with 2⁻¹⁴⁹ in float32); the bound's
own sums, formed in float, are multiplied by 1 + γ_{k+2}, and the same factor multiplies the radii terms of the ball
branch. Both are checked against a worst-case rounding product (`mm=`), mutations `nohypot` and `nomargin`. It raises
`OverflowError` if an entry is not finite or max|X| max|V| k ≥ 2¹⁰⁰⁰. If X and V are balls of radii rX and rV the bound
gains rX(|V| + rV) + |X|rV. Checks (`far_box_bn.py check`): random, cancelling-pair and planted complex64 products;
balls; the small case. Mutations `nobound`, `modulus`, `single`, `noradius`, `nohypot` and `nomargin` each exit 1; the
base exits 0. BLAS of the tests: numpy 2.5.4 with scipy-openblas 0.3.34.106.0.

What it adds to b_N: [far_box_bn_estimate.csv](../solver/inner_conv/data/far_box_bn_estimate.csv), four cases
(*numerical evidence*, measured). The row "D100 extrapolated" is an **extrapolation** from the four cases (their largest
ratio of
|X||V| to a†), not a run at D 100.

## 2. Products in the section by a 2-D FFT (`far_box_fft.py`)

### 2.0 Measured first: is the dense product slow? (`far_box_rate.py`, step 2a)
One thread each, three repetitions, in GFlop/s (best / mean / worst; dgemm 3000³, the section's `Matrices.mul` on
n = 24 powers, 216 × 217 harmonics, 948 columns, complex products counted as 8 flops; machine load average 15).

| threads | dgemm | section mul | one real product per power (regrouped) | mul / dgemm (mean) |
|---|---|---|---|---|
| 1 | 30.5 / 31.6 / 33.8 | 24.3 / 25.9 / 28.7 | 21.2 / 23.9 / 26.5 | 0.82 |
| 2 | 50.0 / 60.2 / 65.3 | 39.3 / 43.3 / 49.6 | 35.9 / 40.0 / 44.6 | 0.72 |
| 4 | 95.7 / 96.0 / 96.5 | 62.3 / 64.5 / 65.8 | 55.4 / 61.8 / 65.8 | 0.67 |

The section's product reaches 0.67 to 0.82 of dgemm and regrouping it into one real product per power is not faster.
Since dgemm itself is at most 1.5 times faster (one thread), regrouping cannot gain a factor 2; the FFT is the lever of
size (*numerical evidence*).

### 2.1 The product by the FFT
`Matrices.mul` computes out[d, a] = Σ_{l ≤ d, b} f[l][a − b] x[d − l, b] for the rows a and columns b of given
parities. This is a linear convolution over (power, harmonic). On a grid of P powers and Q harmonics it is
ifft2(F · fft2(x)), F = fft2(f), without wrap-around into the kept rows when
P ≥ n + n_F − 1 (n powers of x, n_F of f) and Q > max|b| + h + max|a| (h the half-width of f's harmonics): an index of
the product lies in [−max|b| − h, max|b| + h] and an alias lands Q below or above it. P and Q are rounded up to 2ᵃ3ᵇ5ᶜ
(D 100: P = 288, Q = 600). `--mutate=nopad` takes P = n: the check fails.

The kernel's transform F is computed once, in balls (python-flint, 120 bits), and rounded once to the working
precision. Its error is d = max_i |F̃_i − F_i| (rounding plus radius), measured and used, not assumed.

### 2.2 Lemma F: the rounding of one FFT product (normwise)
Let N = P Q, x a padded input, ‖·‖ the Euclidean norm, X = fft2(x) exactly (‖X‖ = √N ‖x‖).

**Lemma F2 (the transform of `dft_axis`).** The program computes the forward and the inverse transform itself, in plain
numpy steps over whole axes, so that no statement about numpy's or any library's FFT is used. The reader needs only the
lines of `dft_axis` (about 15) and the IEEE arithmetic model below. Higham's Theorem 24.2 (*Accuracy and Stability of
Numerical Algorithms*, 2nd ed., ch. 24) is for the radix-2 algorithm; it was not read (both online sources returned HTTP
403), and it is not used: the bound is derived here for the radix-r matrix stages and for complex products formed from
real ones.

*Model.* Every float operation is correctly rounded: fl(a ∘ b) = (a ∘ b)(1 + δ) + η with |δ| ≤ u = 2⁻⁵³, and η = 0
except for a product, |η| ≤ 2⁻¹⁰⁷⁵ (gradual underflow; a sum is exact when it is subnormal). A dot product of n float
terms has error at most γₙ Σ|term| (γₙ = nu/(1 − nu)) in any order of summation and with or without fused multiply-add
(Higham Lemma 3.1, *unverified*, cited from memory; this is the BLAS assumption of section 1, scipy-openblas
0.3.34.106.0 under numpy 2.5.4). Each complex number is a pair of floats.

*The algorithm.* For N = r₁ r₂ ⋯ r_s, write n = m n₁ + n₂ (m = N/r₁, 0 ≤ n₁ < r₁) and k = k₁ + r₁ k₂. Then X_k = Σ_{n₂}
W_m^{n₂ k₂} [ W_N^{n₂ k₁} Σ_{n₁} W_{r₁}^{n₁ k₁} x_{m n₁ + n₂} ], W_n = exp(∓2πi/n): a stage is S = T (F_{r₁} ⊗ I_m): the
r₁-point DFT along n₁, then the diagonal T of twiddles W_N^{n₂ k₁}, then the same construction on each of the r₁ arrays
of length m, and a permutation (a copy). `dft_axis` does the r₁-point DFT of all columns of the array at once as **one
real matrix product** of [[Re F, −Im F], [Im F, Re F]] (2r × 2r) with the array stored as real and imaginary parts, and
T as four real products and two sums per entry. The matrices and twiddles are computed in balls at 120 bits
(python-flint) and rounded once: each part of a stored entry is within u(1 + 2⁻⁶²) of the true one (entry modulus ≤ √2
u(1 + 2⁻⁶²)); a twiddle table is rounded from its own exp(2πik/n), never by multiplying another one. The inverse
transform is the same code with the other sign, unscaled; its 1/N is folded into the kernel's transform before that one
rounding (so N need not be a power of two, and the unscaled inverse needs no exact scaling).

*Claim (a).* One stage with radix r changes the array's Euclidean norm by the exact factor √r (F_r Fᴴ_r = r I, T
unitary, permutations unitary). The computed stage ŷ = fl(T̂ fl(F̂ x)) has ‖ŷ − S x‖ ≤ η_r ‖S x‖ = η_r √r‖x‖ with η_r =
ε_F + τ(1 + ε_F), ε_F = √2 √r (u + γ₂ᵣ(1 + √2u)), τ = √2 (u + γ₂(1 + √2u)); the last stage (m = 1) has no T: η = ε_F.

*Proof.* The columns of the product are independent groups of r complex entries, so a bound relative to each group's
norm holds for the whole array. (1) F̂ = F + ΔF with |ΔF_ij| ≤ √2u, so ‖ΔF‖_F ≤ √2 u r and ‖ΔF x‖ ≤ √2 u r‖x‖ = √2 u√r ·
√r‖x‖. (2) A part of (F̂x)_i is a dot product of 2r float terms: error ≤ γ₂ᵣ(Σ_j |Re F̂_ij||Re x_j| + |Im F̂_ij||Im
x_j|) ≤ γ₂ᵣ Σ_j |F̂_ij||x_j| (Cauchy–Schwarz on each pair), so the entry's error has modulus ≤ √2 γ₂ᵣ(1 + √2u) Σ_j|x_j|
≤ √2 γ₂ᵣ(1 + √2u)√r‖x‖ (Σ_j|x_j| ≤ √r‖x‖ over the group's r entries), and the group's r entries together ≤ √2 γ₂ᵣ(1 +
√2u) r‖x‖. (1) and (2) give ĝ = F x + e with ‖e‖ ≤ ε_F √r‖x‖. (3) A part of fl(T̂ ĝ) is fl(fl(ac) − fl(bd)) or fl(fl(ad)
+ fl(bc)): error ≤ γ₂(|ac| + |bd|) ≤ γ₂|ĝ_j||ŵ| (Cauchy–Schwarz), the entry's modulus ≤ √2 γ₂(1 + √2u)|ĝ_j|; and |ŵ − w|
≤ √2u. Hence ‖ŷ − T ĝ‖ ≤ τ‖ĝ‖ ≤ τ(1 + ε_F)√r‖x‖, and ‖ŷ − S x‖ ≤ ‖ŷ − T ĝ‖ + ‖T e‖ ≤ [τ(1 + ε_F) + ε_F]√r‖x‖. ∎
(Underflow: item (e) below.)

*Claim (b), one axis.* With the stages' normalized exact operators S_t/√r_t isometries, ‖x̂_{t+1} − U_t x̂_t‖ ≤ η_t
‖x̂_t‖ gives ‖x̂_s − U_s⋯U₁x‖ ≤ (Π_t(1 + η_t) − 1)‖x‖. So the computed transform of one axis has relative error at most
ε₁ = Π_t(1 + η_{r_t}) − 1 against the exact one (relative to its Euclidean norm; `own_eps_dim`).

*Claim (c), both axes.* The transform along the second axis is applied to the computed first one and is an isometry up
to a scale, so ε = ε_P + ε_Q + ε_P ε_Q (`own_eps`).

*(d) Plans.* `plan_axis` takes, for each axis, the cheapest size n ∈ [n₀, 1.1n₀] and radices (at most three, each ≤ 40)
with ε₁ ≤ cap = 3×10⁻¹⁴; the cost model is n Σ(80 + r_t) (a model of the time, 80 products per entry for a pass over the
array; not measured). D 100: P = 288 = 8·6·6 (ε_P 1.87×10⁻¹⁴), Q = 594 (the plan found), ε = 4.55×10⁻¹⁴, 2.8 times the
1.62×10⁻¹⁴ of the formula used for numpy's transform (f). Observed errors are 300 times smaller (3.4×10⁻¹⁶ against an
exact DFT, below): the bound is a worst case over inputs.

*(e) Underflow and overflow.* In the model each product adds at most 2⁻¹⁰⁷⁵ in absolute value and sums add none, so each
entry of a stage has an absolute error from underflow of at most (2r + 2)·2⁻¹⁰⁷⁵ ≤ 2×10⁻³²². Over the ≤ 8.4×10⁶ entries
of one group the 2-norm is at most 6×10⁻³¹⁹ per stage; later stages scale it by at most √r each (√N per axis ≤ 25, two
axes); at most 12 stages and the pointwise product make a transform pair's absolute error below 10⁻³¹⁴ (the kernel's 1/N
and Φ scale it by at most 10³). The recursion of 2.3 multiplies an absolute error by at most 10³ (Φ and the contraction
1/(1 − q₂)); the program adds `UNF` = 10⁻³⁰⁰ to every column's bound e_P, a margin of 10⁹. Overflow: every intermediate
array has Euclidean norm at most √N(1 + ε)Φ_max‖x‖ (N ≤ 10⁶, Φ ≤ 10³), and the program stops when a logged input norm
exceeds 10¹⁰⁰.

*(f) Numpy's transform stays as an option* (`--fft=numpy`): its bound is the formula the earlier version used (Higham's
radix-2 formula *unverified* and an assumption that pocketfft obeys it). It is not used for a certificate. The check
compares the two: on a 288 × 600 array they agree to 4.8×10⁻¹⁶, within the sum 6.2×10⁻¹⁴ of the two bounds.

**Lemma F** (*proved* from Lemma F2 and the model; a complex product formed from four real products and two sums has |ẑ
− x y| ≤ κ|x||y|, κ = √2 γ₂(1 + √2u), the same computation as claim (a)(3)). Let F̃ be the stored kernel transform, Φ =
max|F̃_i| (rounded up), d = max|F̃_i − F_i|, and ŷ the computed ifft2(fl(F̃ ⊙ fft2(x))). Then ‖ŷ − y‖ ≤ c_f ‖x‖, with
c_f = [ (ε(1 + κ)(1 + ε) + κ(1 + ε) + ε) Φ + d ] (1 + 2u), y = ifft2(F ⊙ X) the exact product on the same grid.

*Proof.* Put x̂ = fl(fft2 x), z = fl(F̃ ⊙ x̂). Then y − ŷ splits into four parts (ifft2 has the factor N⁻¹ᐟ² on norms):
(1) the inverse transform's own error ≤ ε‖z‖/√N ≤ ε(1 + κ)Φ(1 + ε)‖x‖, since ‖z‖ ≤ (1 + κ)Φ‖x̂‖ and
‖x̂‖ ≤ (1 + ε)√N‖x‖; (2) the products' error κΦ‖x̂‖/√N ≤ κ(1 + ε)Φ‖x‖; (3) the forward transform of x: Φ ε ‖x‖;
(4) the kernel's: d‖X‖/√N = d‖x‖. The scaling by 1/N adds the factor 1 + u twice. ∎

The input norm is the measured norm of the float array fed to the product (each column's, rounded up by 10⁻⁹), so no
a priori bound of the chain's arrays is needed.

### 2.3 What the chain adds up to (`FFTMats.rounding`)
The sweep of `Matrices` computes, for a piece of columns, d₀ = H·S_Y, then m_it times k = I(d), dZ = S_Z + B(W∗k), d ←
H(S_Y + Z1∗dZ + R1∗d), and at the end P = a·(G∗k + c∗dZ). H, I, B and a are elementwise multipliers of maxima h, ι, β
and α; ∗ is the FFT product with Lemma F's c_f and Φ per field. With e the bound of the ℓ² error of a column, and every
elementwise stage rounded at g = 16u (an array entry, one product, one sum):

e_k = ι e_d + g‖k‖, e_dZ = g β‖c‖ + β(Φ_W e_k + c_W‖k‖) + g β Φ_W‖k‖,
e_d ← h(Φ_Z1 e_dZ + c_Z1‖dZ‖ + Φ_R1 e_d + c_R1‖d‖) + g h(‖Y1‖ + Φ_Z1‖dZ‖ + Φ_R1‖d‖),
e_P = α(Φ_G e_k + c_G‖k‖ + Φ_c e_dZ + c_c‖dZ‖) + 2 g α(Φ_G‖k‖ + Φ_c‖dZ‖),

where the norms ‖k‖, ‖dZ‖, ‖d‖ are the logged ones, one per product, the maximum over the columns of the piece. This is
the recursion of the sweep itself: each line is the triangle inequality applied to one line of `sweep`, with the
operator norm of a convolution by f at most Φ (the circulant's) and the multipliers' maxima. It bounds the difference
between the float chain and the exact chain with the **same** m_it; the iteration's stop is bounded separately, as
before.

**The weighted norm.** The rows of the block weigh at most w_row = w(J, M) (5.39 at J 90, M 29; the all-rows maximum
24.6 is not needed: b_N and a read block rows). A column i of the section, both signs, weighs 1/w_i. So the weighted
Frobenius norm of the rounding is at most w_row (Σ_pieces e_P² Σ_i 2/w_i²)^½ (the factor 2 for the two signs; omega's
column included), which bounds the operator norm used by `block_constants` for a, b_N, and a† times it is added as
there.

### 2.4 Size at D 100 and tests
At D 100 (J 90, M 29, M2 158, Lm 216, N1 140; fields f90r.pkl; a† = 8.9002×10⁷). Two transforms and two kinds of number,
kept apart.

| transform | size of the estimate | adds to a and b_N | label |
|---|---|---|---|
| numpy's (Assumption T: its error is Higham's radix-2 bound) | a priori from the fields' norms (est_D100_fft.json) | 0.0118 | **extrapolated** (*numerical evidence*) |
| numpy's | from the logged norms of the piece | 0.0081 | **from logged norms** |
| own (Lemma F2, no assumption on a library; ε = 4.55×10⁻¹⁴, P 288, Q 594) | a priori (est_D100_own.json) | 0.0312 | **extrapolated** |
| own | from the logged norms of the piece (piece_own.json, 11 columns, one thread) | 0.0206 | **from logged norms** |

The target is 0.05 for all rounding together; both own numbers meet it. Per column the own piece's largest e_col is
1.39×10⁻¹². The same estimate with the kernel transformed in float64 instead adds 2.7 (8.6 with all rows' weights): the
kernel must be transformed in balls. Sensitivity to the twiddle error μ was run only on an earlier, cruder version of
the estimator: μ = 0.5u, 2u, 8u, 32u add 0.027, 0.030, 0.044, 0.100 there; the final estimators were run at μ = 2u only.

Checks (`far_box_fft.py check`, small case J 8, M 5, M2 11, Lm 40, N1 20, J0 45): weighted difference of the FFT section
to the matmul section 2.8×10⁻¹⁵ against bound 1.7×10⁻¹¹ (complex64: 1.3×10⁻⁶ against 9.1×10⁻³); the stored complex64
kernel transforms are at 1.912×10⁻⁶ from numpy's double ones and d = 1.914×10⁻⁶. The bound is 6×10³ times the observed
difference: it is a worst case over inputs, and the checks cannot see an understatement of a constant factor below that.
The own transform is also compared with an exact DFT at four sizes up to 288 × 600, relative 2-norm errors 2.2×10⁻¹⁶ to
3.4×10⁻¹⁶ against own_eps 4.55×10⁻¹⁴ at the large one. Mutations (exit codes from step2b/mut_rc.txt): `nobound` 1,
`nopad` 1, `nokernel` 1, `twist` 1 (one twiddle off by 10⁻¹², caught by the comparison with the exact DFT); base 0.
Higham's Theorem 24.2 and Lemma 3.1, on which Lemma F2's stage constants rest, are *unverified* (the publisher's page
returned HTTP 403).

Speed (one thread, `far_box_fft.py chunk`, D 100 sizes: n = 141, 216 × 217 harmonics, 96 columns, kernel W): numpy's FFT
1.33 s against matmul 18.0 s for one product (−92.6% of the time), results differ by 2.8×10⁻¹⁴ (*numerical evidence*,
one machine under load). The own transform (mixed-radix matmul stages, P 288, Q 594, no padding to a power of 2, 1/N
folded into the kernel's transform) takes 4.40 s against 14.35 s for the dense product on the same chunk (−69.3%; 8.17 s
on its first call, which builds the twiddle matrices), and agrees with numpy's transform to 2.9×10⁻¹⁴. The piece of 11
columns took 862 s (forecast 1050 s, range 700 to 1500). The case J 24, M 9, M2 21, Lm 60, N1 60 is not faster (+2.0%
time, `compare_J24.json`, one run, numpy transform): there the transform of the kernel (3.9 s) and the transform itself
match the little matmul work. The speedup is a property of the large sizes.

## 3. What is computed once for the whole box (`far_box_once.py`, step 3)
Box: e = 1/(D − 2) ∈ [e_lo, e_hi] = [1/173, 1/98], with e₁ = e/(1 − e) and ω(e) the centre's frequency (3.6006 at D 100,
3.6910 at D 175, `far_box_once.csv`). A quantity computed once must bound the node's value at every e of the box. The
principle: evaluate at the **covering value** (e_hi, ω_lo, the box's supremum of each field's norm or entrywise
majorant) of a map that is monotone in these arguments.

**Hypotheses H.** (H1) ω(e) ≥ ω_lo = 3.60 on the box. (H2) The fields of the centre (Y, c, Z, E, PE, each the centre's
Taylor data in the power and harmonic variables) have, for every e in the box, multiplier norms M_s(·; j) at most the
supremum values m_sup and, for D2, entries at most an entrywise majorant F_sup. Both come from the box lemma of section
4 (the fields as matrix polynomials in e at the Chebyshev nodes, with the factor 1/cos(πd/2N) and an analytic tail);
they are not proved here. Without H the lemmas below say only that the corner value is the right one to compute.

**Lemma 3.1 (the tails of Lemma C).** `lemma_C` (far_weighted_cert.py) returns Op = α(m_Z x_c + m_c x_Z) with k = 1 +
e₁ρ̂m_E, g = e₁ρ̂ m_PE, den = 1 − g − k e σ m_Z m_Y m_c ρ̃, x_E = k(m_Y + eσ m_Z m_c)/den, x_c = ρ̃ m_c x_E, x_Z = (m_Y
x_c + m_c)/r, and α = (1 + e t)/√(t² + ω²) (t = 2j + 1; r, ρ̂, ρ̃, σ do not depend on e or ω). Then Op is nondecreasing
in e, e₁, m_Y, m_c, m_Z, m_E, m_PE and nonincreasing in ω, on the set where den > 0, and den is decreasing in the same
arguments. *Proof.* Every quantity is a sum, product or quotient of nonnegative nondecreasing terms (k, g, e σ m_Z m_Y
m_c ρ̃) with den the denominator of a nonnegative increasing function; α increases in e and decreases in ω. ∎ (*proved*;
the program tests it, below.) So `lemma_C` at (e_hi, e₁(e_hi), ω_lo, m_sup) bounds Op at every e in the box, **once**
(it takes milliseconds either way: the saving is in not running it per node, and in the single table of Op_σ that the
closing test reads).

**Lemma 3.2 (D2).** `d2_column` computes Φ^abs for a unit input from the symbol tables A_{p,s} = (1 + e(2p + 1))/√((2p +
1)² + (ω m_s)²) and B_{p,s} = (2(p + 1)/r)/√((2p + 2)² + (ω m_s)²), m_s = max(0, ν₁ + 1 − |s|), the fields' absolute
values and e, e₁, by a least fixed point of a map whose every coefficient is nonnegative. A is nondecreasing in e and
nonincreasing in ω, B nonincreasing in ω. The map is monotone in the entries of the absolute fields, in e, e₁, A, B, so
its least fixed point is monotone in them. Hence D2 at (e_hi, ω_lo, F_sup) is entrywise at least D2 at any (fields ≤
F_sup, e, ω) of the box. ∎ (*proved*; fixed-point integers with outward rounding make the program's output an upper
bound of the true value at the corner, which is what is used.) D2 costs 2937 s: once, instead of per node.

**What does not become one computation.**
| item | one computation for the box? | why |
|---|---|---|
| tails (Lemma C's Op) | yes, at the corner, H2 | Lemma 3.1 |
| D2 | yes, at the corner with F_sup, H2 | Lemma 3.2; F_sup needs the fields at every node first |
| the ×1.2 enclosure (fields at X = 1.2, SG 0.02, 1629 s) | no: per node | an enclosure of the centre's analytic fields at one e; there is no monotone map from e to it. Nodes only (13 for the acceptance box, 41 for D 100–175) |
| the ×1.02 enclosure and centre constants (assumed 1629 s + 600 s) | per node | same |

The F_sup of D2 is the entrywise supremum over the box, needing the Chebyshev bound entrywise for a vector-valued
polynomial: the factor of section 4 is for matrix norms, not entrywise suprema. For a vector (a column of matrices) the
same 1/cos(πd/2N) holds entrywise (apply the scalar lemma to each entry's real and imaginary combination); the tail ε is
the same. An entrywise Chebyshev bound is looser than a norm one by the number of entries only through the nodes'
maxima, not through the lemma. This is not implemented in step 3.

**Stored values.** The float64 values of D2 and Op_σ at D 100, 115, 130, 150, 175 (perstate of the second raw clone,
I89-boxplan-sprite) fall with D (D2 at ν₁ = 91: 0.216, 0.197, 0.182, 0.167, 0.153; at ν₁ = 161: 0.0819, 0.0744, 0.0687,
0.0630, 0.0578; K Z̃₂: 7554, 6631, 5983, 5372, 4846), so the corner value is the D 100 end, as Lemmas 3.1 and 3.2 say
(*numerical evidence*; the ratio of the D 100 value to the D 175 value of the 14 stored quantities is between 1.073 and
1.418).

**Checks** (`far_box_once.py check`, exit 0): (1) Op at (e_hi, ω_lo, norm maxima) is at least Op at the 2 × 2 × 32
corners of the box and 400 random points; (2) D2's column at (e_hi, ω_lo, larger fields) is entrywise at least its
output at ten other (fields, e, ω) combinations, and monotone along (e, ω) and in the fields; (3) the stored table is
nonincreasing in D. Mutations (exit codes in step3/rc.txt): `e` 1, `omega` 1, `norm` 1, `fields` 1, `tables` 1, `d2flip`
1; base 0.

## 4. The box test in balls, in the weighted norm (`far_box_close.py`, step 4)

**Setting.** For e in the box, x*(e) is the solution (F(x*(e); e) = 0), x₀(e) is the Chebyshev interpolant of the nodes'
refined centres cut after K_c terms, and X′(e) is the interpolant of the nodes' approximate inverse cut after K terms.
Norm: |x|_* = max(|x_B|, λ‖x_F‖_w), where x_B holds the block's weighted unknowns and ω (|x_B|² = ‖Y_B‖_w² + ω²) and x_F
the other coordinates, in the weights w of A_far_weighted_block.md.

**4.1 The closing test.** Lemma 2 of A_all.md needs R ≥ |X′F(x₀)|_*, Z ≥ |1 − X′F′(x)|_* and C ≥ |X′F″(x)(h,
k)|_*/(|h|_*|k|_*) on |x − x₀|_* ≤ r. The constants of Lemma E, a, b_N, b_Q, c, d_N, a†, D2, d_H and K Z̃₂, are those of
A_far_weighted_block.md sections 5 to 7, taken for the box (4.2). They give

    Z(λ) = max(a + b/λ, λc + d),   b = hypot(b_N, b_Q),   d = sqrt(d_N² + D2² + d_H²),
    C(λ) = max(a†, λ) · K Z̃₂ · G(λ)²,   G² = (1 + 1/λ)² for λ ≤ 1 and 2(1 + 1/λ²) for λ > 1.

G² is the square of max over y in [0, 1] of √(y² + 1/λ²) + √(1 − y²), the largest |h|_*-to-(l₂ plus ω) ratio of the
second-order terms (the program compares the closed form with a brute-force maximum). The test closes when Z < 1 and 2CR
< (1 − Z)², and then the solution lies within r = 2R/(1 − Z) of x₀ (*proved*, Lemma 2). The test is evaluated in arb at
200 bits with every input rounded up, over a grid of λ, the best λ being refined on a finer grid; any λ's result is a
valid test. With the D 100 constants (data/far_weighted_join.csv) it gives margin 32.785 (the certificate's 32.798), Z
0.76351 (0.76345), λ 0.8008 (0.8000): the small difference is the join's grid of λ.

**Planted majorant.** The scalar map B′ = tR_B + aB + bF + a†Ks²/2, F′ = tR_F + cB + dF + Ks²/2 with s the largest sum
of the l₂ norm and ω over the sphere of the radius is a worst case of the constants, and it has a fixed point (iterating
from 0) up to a defect factor t*. The test's margin m must be at most t* (the test closes at defect factor t iff t < m).
The program checks m ≤ t* on seven planted constant sets, including ones in which only the b-term, only the c-term or
only D2 decides. Mutations of the test (G² as 1 + 1/λ²; b_Q left out; D2 and d_H left out; c left out) each exit 1.

**4.2 What is computed for the box.** (i) a, b_N, c, d_N, a†: the nodes' values and the entries' Chebyshev
coefficient norms, with the box lemma of 4.3. (ii) b_Q, D2, d_H, K Z̃₂: the corner of section 3 (the nodes' maxima in
the acceptance run; the corner values are the D 100 end and larger). (iii) The loss terms of far_box_plan.box_run (a +=
a†·4.06·10⁻¹⁰, b_N += a†·3.93·10⁻¹⁰, d_N += 0.0102520) are carried over unchanged.

**4.3 Lemma B (nodes to the box).** Let P(s) = Σ A_k T_k(s) be a polynomial of degree < N whose values at the N
Chebyshev nodes have norm at most M (a norm that is a maximum of Hilbert norms, applied to each part). Then sup |P| ≤
M/cos(πd/2N) for degree d < N (Ehlich–Zeller 1964, *unverified*, with the node rounding of far_box_plan's `ez_factor`
added). For an analytic f bounded by B on the ellipse of ρ, f is P plus a tail of norm at most ε = 2Bρ^{−d}/(ρ − 1) (cut
at d), so sup |f| ≤ (M + ε)/cos(πd/2N) + ε (far_box_plan.box_from_nodes). The program checks it on the extremal
polynomial T_d, on 1/(1.6 − s), and on random complex matrix polynomials (mutation `nofactor` exit 1).

**4.3b Lemma S (a sum of norms before the maximum).** Let P_1, …, P_m be matrix polynomials of degree at most d < N in
s, and p_j ≥ 0 fixed numbers. Then

    sup_s Σ_j p_j |P_j(s)|₂  ≤  max_i Σ_j p_j |P_j(s_i)|₂ / cos(πd/2N),

and the same holds with the Euclidean combination (Σ_j (p_j |P_j|₂)²)^{1/2} in place of the sum. *Proof.* p|P|₂ = max
over unit vectors x, y of Re y*Px, so Σ_j p_j |P_j(s)|₂ is the maximum over unit vectors (x_j, y_j), j = 1…m, of Re Σ_j
p_j y_j*P_j(s)x_j. For one fixed choice of the vectors this is the real part of a scalar polynomial of degree at most d,
and Lemma B (Ehlich–Zeller) bounds its values on [−1, 1] by its node maximum over cos(πd/2N), which is at most the node
maximum of the sum. Taking the maximum over the vectors gives the claim. The Euclidean combination is the maximum over
fixed unit weights u_j ≥ 0 of Σ_j u_j p_j |P_j|₂, which is a maximum of sums of this kind. ∎ For analytic f_j bounded by
B_j on the ellipse of ρ, the tails are ε_j = 2B_jρ^{−d}/(ρ − 1) as in 4.3, and with ε = Σ_j p_j ε_j

    sup_s Σ_j p_j |f_j(s)|  ≤  (max_i Σ_j p_j |f_j(s_i)| + ε) / cos(πd/2N) + ε.

*Conditions.* The weights p_j are the same numbers at every node, and so are λ and the weights of the norm. Z₁ = a +
hypot(b_N, b_Q)/λ and Z₂ = λc + (d_N² + D2² + d_H²)^{1/2} are of this form at a fixed λ, with b_Q, D2 and d_H taken as
their own suprema where they are constants of the box. A factor that depends on e (a†·K Z̃₂ in C, the terms of R) is not
of this form: it takes its own maximum, or goes inside one of the norms. The use of sums for products of two e-dependent
norms would need polynomials of degree 2d and is not made. The program far_box_sum.py check plants two families, one
rising and one falling in s (true sup 2.0000; sum first 2.1872 at N 49 and 2.2252 at N 45; the sum of the separate
maxima 3.0616 and 3.1147), random matrix polynomials of the degrees 8, 13 and 20 and the extremal polynomials T_d
(*numerical evidence* of the bound, the proof is above). Mutations: `nofactor` (the factor 1/cos dropped) exits 1 and
`max_of_sums` (the sum of the separate maxima, which is valid but loose, compared as if it were the sum's bound) exits
1.

**4.4 Lemma R (the defect over the box).** Put g(e) = X′(e)F(x₀(e); e). Since F(x*(e); e) = 0, g = X′(F(x₀) − F(x*))
and, along the segment from x* to x₀, X′F′(x) = 1 − (1 − X′F′(x)), whose second term is at most Z + C|x − x₀|_* in
|·|_*. So, with τ(e) = |x₀(e) − x*(e)|_*,

    at a node e_i:  |g(e_i)|_* ≤ R₀ + (1 + Z + Cτ_i)τ_i,   R₀ = max((1 + a)R_NODE, λR_REST),

R₀ being the size |X′F(x_i)|_* of the node's refined centre (the certified R of the node, in the two parts) and τ_i =
|x₀(e_i) − x_i|_* ≤ Σ_{k ≥ K_c}^{N−1} max(n_{B,k}, λ n_{F,k}), where n_k are the norms of the Chebyshev
coefficient vectors of the nodes' centres (the terms the cut drops). The box value then follows from Lemma B with the
ellipse bound

    **H_g**: |g| ≤ B_g(ρ) = (1 + Z + Cτ) · Σ_{k ≥ K_c} n_k (ρ^k + ρ^{−k})/2 on the ellipse ρ, with the coefficient norms n_k continued past N − 1 by their last ratio.

H_g is a hypothesis, *not proved*: the centre's analyticity on an ellipse and the geometric decay of its coefficients
beyond the nodes' (in the acceptance run, those above float64's noise floor are measured and the rest are the geometric
continuation, labeled *extrapolated*). The factor (1 + Z) is not optional: without it the program's planted problem (X′
= (1 + Z_p)A⁻¹) is violated at its nodes (mutation `nofz` exit 1).

**Planted problem.** F(x; s) = A(s)(x − x*(s)) with x*(s) a polynomial of degree 12, nodes carrying errors, X′ = (1 +
Z_p)A⁻¹. The program checks that the box's R is at least the true sup over s of |X′F(x₀(s); s)|_* (2.84·10⁻¹⁴ against
the bound 7.50·10⁻¹⁴, ratio 2.64) and that the node bound is at least the largest node value.

**4.5 The light cone.** The test gives |x*(e) − x₀(e)|_* ≤ r_box = 2R_box/(1 − Z). Then ‖ΔY‖₁ + |Δω| ≤ (Σ w⁻²)^{1/2}(1 +
λ⁻²)^{1/2} r_box (Cauchy–Schwarz; D 100: Σ w⁻² ≤ 1364.92 over all coefficients, 550.07 for the block; 1.373·10⁻¹³ from r
= 2.32·10⁻¹⁵), and the rows of A_finite_D_review.md section 3 turn that into ‖Δc‖₁ and e‖c‖₁² < 0.04 over the box, with
|Y(0, 1)| ≥ 2.743, after which the theorem of A_all_spacetime.md section 5 applies. **This is not run in step 4**: no
program covers the box's sup of e‖c‖₁² and the cone's rows yet (see what is not done).

**4.6 What step 4's acceptance run is.** `far_box_close.py box` reruns far_box_plan's box procedure (13 nodes, float64,
half-width of 2.5 in D at D 150) with the whole centre vector (block and the other rows) in the weighted norm, so the
numbers in 4.7 are *numerical evidence*, not a certificate. It assumes at D 150 the D 100 certified node defects R_NODE
and R_REST (an assumption).

### 4.7 The acceptance run (float64, D 147.5 to 152.5)

Command (from solver/inner_conv, out-i89box/step4/box.sh):

```
far_box_close.py box --ea=1/150.5 --eb=1/145.5 --N=13 --Ks=4,5,6,7 --J=75 --M=17 --Jc=75 --Mc=21 --M2q=130 --cap=0.19 --d2=0.094 --controls=1 --start=m33_150.npz
```

One process, 24 min, exit 0. The 13 nodes took 21 to 38 s each (336 s together). The centre's Chebyshev coefficients of
the block part fall below the noise floor of x (1.2×10⁻¹³) from k = 4 on (the F part's norms: 1.1×10⁻⁴, 4.5×10⁻⁷,
4.3×10⁻¹⁰, 2.7×10⁻¹³); the later ones are the geometric continuation at ratio 7.4×10⁻⁴ (*extrapolated*). R_NODE =
1.9×10⁻¹⁶ and R_REST = 3.43×10⁻¹⁶ are the D 100 certified values, assumed at D 150 (*assumption*).

| K | a | b_N | b_Q | c | d_N | d_H | Z | λ | R | margin (closes if > 1) |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.3079 | 0.4601 | 1.419 | 0.0691 | 0.4002 | 0.5265 | 0.8560 | 2.72 | 3.58×10⁻¹² | 0.012, no |
| 5 | 0.01115 | 0.4605 | 1.498 | 0.0691 | 0.4002 | 0.5265 | 0.8045 | 1.98 | 3.23×10⁻¹⁵ | 21.3 |
| 6 | 0.00880 | 0.4611 | 1.612 | 0.0691 | 0.4002 | 0.5265 | 0.8122 | 2.09 | 1.02×10⁻¹⁵ | 58.9 |
| 7 | 0.00963 | 0.4620 | 1.772 | 0.0691 | 0.4002 | 0.5265 | 0.8234 | 2.25 | 1.24×10⁻¹⁵ | 40.0 |

K Z̃₂ = 5522.5 and D2 = 0.094 (the corner value of section 3 by assumption). K 5, 6 and 7 close. K 4's inverse is too
coarse (a = 0.31). The margin falls from K 6 to K 7 because a† and b_Q grow with K (the loss of the cut inverse's high
terms).

**Controls.** In the same process, `inverse0` (K = 1, the inverse a constant): a = 6.3×10⁴, no K, Z ≥ 1; `center` (K_c =
1, the centre a constant): R = 2.8×10⁶ to 3.7×10⁶, margin 10⁻²⁰, no K closes. As separate runs of the command:
`--mutate=inverse0` exit 1, `--mutate=center` exit 1 (both by "closes for K = []", a failed test, not an exception),
`--mutate=nofactor` exit 1 (the planted checks of the box lemma fail before the nodes are solved). The planted checks
(`far_box_close.py check`, exit 0) with the mutations `norm`, `nob`, `nod`, `noc`, `nofactor`, `nofz` each exit 1
(step4/mut_rc.txt).

**Not done in step 4**
- The light cone of 4.5: no program computes the box's sup of e‖c‖₁² and the ‖Δc‖₁ rows.
- R_NODE and R_REST at D 150 are the D 100 values, not computed; at a real run the nodes' refined centres give them.
- H_g (the ellipse bound with the continued coefficients) is a hypothesis; the held-out points of far_box_plan (held=())
  are not run here.
- The corner values b_Q, D2, d_H, K Z̃₂ are the nodes' maxima in float64, not the corner of section 3 in balls.
- The inputs of the closing arithmetic are float64 numbers, so the margin is *numerical evidence*; the arithmetic of the
  test itself is in balls.

## 5. The box test for e in [1/173, 1/98] (step 5, part B)

Status words as in AGENTS.md. Nothing in this section certifies a claim about D 100 to 175: it states what the 41-node
run must establish, what each piece is, and what the programs do today. The independent review is
[A_far_box_review.md](A_far_box_review.md); its numbers below are cited as the review's.

### 5.1 The statement

Let Φ(e) be the box test of section 4 with N = 41 nodes on the box [e_lo, e_hi] = [1/173, 1/98], x̄(e) the Chebyshev
interpolant of the nodes' centres (K_c terms), X′(e) that of the approximate inverses (K terms), and suppose (H_g) the
bound B of 5.2 and (H_f) the field constants of 5.4 hold. If every node's constants are certified in balls, and the test
of 4.1 closes with the box constants, then for every e in the box the solution x*(e) of the finite-D equations lies in
|x − x̄(e)|_* ≤ r = 2R/(1 − Z) (*conditional* on H_g and H_f; the closing test itself is *proved*, Lemma 2 of A_all.md).
With the joins of 5.6 this names the certified D 100 solution at e = 1/98 and the solution of the theorem for D ≥ 175 at
e = 1/173 when their inequalities hold.

### 5.2 The bound B on the ellipse (review's change 2; H_g)

**Ellipse.** In the variable s ∈ [−1, 1] of the box, e = e_c + h s, e_c = 0.00799, h = 0.002212 (half-width). The
Bernstein ellipse of sum of half axes ϱ is E_ϱ = {e_c + h(ϱ e^{iθ} + ϱ⁻¹e^{−iθ})/2}. Its smallest real part is e_c − h(ϱ
+ ϱ⁻¹)/2, which is positive iff ϱ + ϱ⁻¹ < 2e_c/h = 7.22, i.e. ϱ < 7.1 (`far_box_close.py check`, `check_ellipse`: ϱ = 7
gives 9×10⁻⁵ and the control ϱ = 7.3 gives −2.3×10⁻⁴). The only denominators of the fields are 1 + (2p + 1)e′ and 1 + (m
− 1)e′ of H, whose poles are at e′ = −1/(2p + 1), p ≤ 140 (−1/281 and nearer to 0), and 1 − e′; they stay away from zero
on E_ϱ for ϱ below 7.1 (smallest distance to a pole at ϱ = 7: 0.00365, `check_ellipse`) and, if Re e′ > 0 is dropped, up
to ϱ ≈ 10.2 (the review's number, N1 140). The runs below use ϱ = 7 (box [1/173, 1/98]) or, for a narrow box, min(10,
0.97 ϱ_max).

**Norm argument.** Every quantity that goes from the nodes to every e is, for each pair of unit vectors (u, v) of the
norm's dual, a scalar analytic function f(e) = u*A(e)v, or a matrix function bounded in the norm by B on E_ϱ. The
Chebyshev coefficients of a function analytic and bounded by B on E_ϱ satisfy ‖f_k‖ ≤ 2Bϱ^{−k}, by the Cauchy integral
on the ellipse and the triangle inequality for the norm of the integral (Bernstein; *proved*, standard). This uses no
property of the norm beyond the triangle inequality, so it holds for the max of two Hilbert norms, the max-row-sum norm
and the operator norms alike. The norm of an analytic matrix function is subharmonic, which would give the maximum of
the norm on the boundary, but the argument does not need it: B is a bound on the whole ellipse boundary and the closed
region is not used. The tail after degree d is ε = 2Bϱ^{−d}/(ϱ − 1) and sup‖f‖ ≤ (M + ε)/(cos(πd/2N) − dN2⁻³⁰) + ε
(far_box_plan.box_from_nodes; the review's Claim, *proved* there).

**What B is today.** B is **not derived**. The review's proposal is B = ‖1‖ + (Σ‖X′_k‖t_k) sup‖M̂‖ on E_ϱ with ‖M̂(e′)‖
from the kernel bounds at complex e′ (as `nk_box.ellipse` does in ℓ¹; not written in the weighted norm). The program
today takes B = B_g × the node maximum on E_ϱ, **B_g = 10⁹**, named **hypothesis H_g** (`--Bg=1e9 --rhog=ϱ`), for each
of a, b_N, c, d_N, the defect g, b_Q, d_H and K Z̃₂. Its costs are in
[far_box_factor.py](../solver/inner_conv/far_box_factor.py) (the sup over the node maximum, at the best d):

| N | ϱ | B_g | d | factor |
|---|---|---|---|---|
| 41 | 7 | 10⁶ | 9 | 1.080 |
| 41 | 7 | 10⁹ | 13 | 1.146 |
| 41 | 7 | 10¹² | 16 | 1.245 |
| 41 | 10 | 10⁹ | 11 | 1.101 |
| 25 | 10 | 10⁹ | 10 | 1.286 |
| 13 | 10 | 10⁹ | 9 | 2.852 |

(a factor over every quantity's node maximum; `far_box_factor.py`, exit 0, `--mutate=noB` exit 1; the table is
`partB/factor_table.txt` of the raw folder). With 13 nodes the factor 2.85 multiplies c, d_N and d_H and the box test
does not close at D 150 (5.6): the hypothesis is affordable only at N 41.

**The centre on its own ellipse (ϱ = 3).** The box's centre is refined node by node and interpolated (option b), so its
constants need only a smaller ellipse. At ϱ = 3 the factor is 1.152 for B_g = 10⁴ and
N = 41 (`far_box_factor.py`: N 41, ϱ 3: 1.027 at B_g 1, 1.073 at 10², 1.152 at 10⁴, 1.274 at 10⁶; N 25: 1.416 and N 21:
1.610 at 10⁴; the same exit 0 and `--mutate=noB` exit 1). The hypothesis for the centre is a B_g of 10⁴ on this
smaller ellipse, not 10⁹ on ϱ 7, and N 41 is what keeps it cheap: N 25 costs 1.42 for the same B_g.

**Why B_g is not derived here: the growth of the fields in e′ (`far_box_ell.py`, step 5).** The only tool in the
repository that bounds the fields at e′ ≠ e₀ from a node's enclosure is a contraction in the algebra norm Om
(`far_box_ell.grow`; planted checks and mutations `nodh`, `nok`, `noy`, `node`, `noq`, each exit 1). At e₀ = 1/98 it
closes only on a disc of radius 6.7×10⁻⁵ in real e′ (with the centre's variation, X 1.02, SG 0.2; down to 1.8×10⁻⁵ if
|Y| varies by 20 per unit e) and 1.5×10⁻⁴ for the 1.2 enclosure; the node half-gap is 8.5×10⁻⁵ and the ellipse of 7
needs a disc of 3×10⁻³ to 7×10⁻³ around the nearest node, 30 to 100 times larger. So H_g cannot be turned into a theorem
from one enclosure per node in Om; the routes are (i) a bound of the fields on the ellipse by kernel bounds, as the
review says, in the weighted norm (not written); (ii) about 150 to 220 nodes, or 100+ enclosures at complex e′ (not
affordable: 10.6 min each for the enclosure alone). **This is the conflict with the plan's "H_g goes away with 2": it
does not**; what stays is exactly H_g (and, for 5.4, H_f).

**The planted bump** (review: the interpolant's B undershoots). `check_bump`: a Lorentzian between two nodes (poles at
s₀ ± 0.01i, N 13): true sup 1.0000, node maximum 0.0069, the coefficient-based bound 0.0224 (below the sup: the flaw),
and the bound from B on a measured ellipse (ϱ 1.005, B 1.336) 1054 ≥ the sup. `--mutate=interpB` (the coefficient bound
used) exits 1.

### 5.3 The constants at the interpolated centre (change 1)

a, a†, b_N, b_Q, c, d_N, D2, d_H, K Z̃₂, the defect and the light-cone numbers are evaluated at x̄(e_i), the interpolant
of the nodes' own solves cut at K_c terms, at each node e_i (`make_bars`, `bar_vectors`; the run's own solve is the
source of the interpolation only). The distance |x̄(e_i) − x_i|_* is at most the norms of the dropped terms (checked:
3.98×10⁻¹³ against 6.60×10⁻¹³ at D 150, 7 terms). R includes the tail of the centre outside the block (`λ‖(1 − P)F‖_w`,
the F part of R_REST). Planted checks: the constant at the series' value equals the constant at chebval of the cut
polynomial (3.5×10⁻¹⁷); it differs from the constant at the node's own solve by 1.75×10⁻⁵ (so the control is not
vacuous).

### 5.4 The field constants between nodes (change 4; H_f)

b_Q, D2, d_H, K Z̃₂ and the light cone's e|c|₁² are bounds from the fields' norms. They are carried to every e by the
same sup step as a, b_N (with B_g), so their majorant over the box is H_g again, not a majorant in balls over
subintervals of e. Section 3's corner values (Lemmas 3.1 and 3.2; monotone in e and ω, *proved*) bound Op_σ and D2 at
every e of the box by the value at the corner (e_hi, ω_lo, F_sup) only if the fields' norms m_sup and F_sup bound the
fields at every e. That is **hypothesis H_f**: m_sup and F_sup are the node maxima times the factor of 5.2. A majorant
in balls over subintervals of e needs the fields at e′ in an interval (again the growth of 5.2: Om discs of 6.7×10⁻⁵ to
1.5×10⁻⁴, so about 25 to 60 enclosures over the box at 10.6 min each for the first enclosure) and is not built.

### 5.5 R_NODE and R_REST for the box (change 5)

`far_box_close.py box --defects=FILE.json` reads {"node": [R_NODE_i], "rest": [R_REST_i]}, the 200-bit
`far_weighted_defect.py bound` values of the 41 nodes at x̄(e_i), takes the maximum, and prints it with its source.
Without `--defects` the D 100 values 1.9×10⁻¹⁶ and 3.43×10⁻¹⁶ are used and labeled "not measured for this box" in the
output. They have not been measured for any box: the 200-bit defect run on the interpolated centres does not exist yet.

### 5.6 The joins (change 6; `far_box_join.py`)

Two certificates at one e name the same solution when one ball lies in the other. With κ(S→T) the norm of the identity
from the source norm to the target norm:

- the rule (A_far_box_ends.md section 2, Proposition J): the new proof's zero x_n lies in {|x − x̄_n|_n ≤ r_new}, the
  old proof is unique in the ball {|x − x̄_o|_o ≤ r′} of its uniqueness radius r′ (A_far_box_ends.md section 1), and the
  two are the same zero when dist_o(x̄_n, x̄_o) + κ(new→old) r_new ≤ r′.

The first version of this section asked for one ball inside the other, (a) old ⊂ new or (b) new ⊂ old with the old
proof's own radius. It failed at 1/98 (the old radius 2.3195×10⁻¹⁵ allows r_new ≤ 1.449×10⁻¹⁵ by (b), and (a) needs
ρ_old ≥ ρ_new). The uniqueness radius r′ is 7.6074×10⁻¹⁴ at 1/98 (κ 1.6008) and 4.1431×10⁻¹² at 1/173 (κ to ℓ¹ 59.154),
so **the target for a node's r_new is 4×10⁻¹⁴, not 2×10⁻¹⁵** (it may reach 4.75×10⁻¹⁴ and 6.95×10⁻¹⁴ on the test
centres). The centre at 1/98 must lie within about 7×10⁻¹⁴ of c90_73r in the star norm: c90_73 is 4.6×10⁻¹³ off, so
every node's centre is refined by c90_73r's method. The program is far_box_ends.py (not changed here).

κ between two star norms |x|_* = max(|x_B|, λ‖x_F‖_w) with blocks B_s, B_t: κ(s→t) = max(√s_B, λ_t √s_F), s_B = 1 if B_t
⊆ B_s and 1 + λ_s⁻² otherwise, s_F = λ_s⁻² if B_s ⊆ B_t and 1 + λ_s⁻² otherwise (an exact sup; planted extremal vectors
reach 1.0000 of it). To ℓ¹: κ = (S_B² + 1)^{1/2} + S_F/λ with S² the sums Σ w⁻² of the review's section 3.

`far_box_join.py numbers` (exit 0):

| end | what | value |
|---|---|---|
| 1/98 | old ball (D 100): block J 90 M 33, λ 0.799969, radius | 2.3195×10⁻¹⁵ |
| 1/98 | new block J 90 M 29, λ 0.8: κ old→new, new→old | 1.2807, 1.6008 |
| 1/98 | rule (Proposition J), r′ = 7.6074×10⁻¹⁴ | dist + 1.6008 r_new ≤ r′ (far_box_ends.py) |
| 1/98 | κ new→ℓ¹ (cone's r_t = κ r) | 59.154 (S_B² 510.39, S_tot² 1364.91) |
| 1/173 | nk_box5's ℓ¹ ball | ρ = 41/1024 = 0.040039, radius 6.03×10⁻¹³ |
| 1/173 | far_weighted_cert's ball | ρ = 1/25 = 0.04 |

**The ρ gap at 1/173.** The ℓ¹ ball of the theorem for D ≥ 175 is at ρ_old = 41/1024, and far_weighted_cert.py fixes the
new ball at ρ_new = 1/25 < ρ_old (line 374: `s.r = arb(1)/25`). A unit vector of the star ball at harmonic p ≈ 6×10⁴ has
ℓ¹(ρ_old) norm 6×10¹⁹, so neither ball is in the other, in either direction (also not by harmonics). The program refuses
the join at 1/173 until the box's fields are at ρ ≥ 41/1024 (`far_box_join.py check --mutate=norho` exit 1). The fields
at the larger ρ cannot be made here: far_weighted_cert.py is read-only and its hash is recorded in certificates. **This
is a blocker for the join at 1/173, not for the closing test.**


### 5.7 Change 7 (the review's smaller changes)

Ball branch margin (1 + γ_{k+2}) and the hypot underflow term: section 1, checks `nomargin`, `nohypot` exit 1.

### 5.8 d_N is the block's M, not an error (`partB/dN/dN_vs_M90b.log`, `partE/mem_shapes.py`)

d_N is the norm of the part of the section outside the block, so it falls when the block takes more harmonics. At J 90,
D 100, float64, section with M2 49 (`dN_vs_M90b.py`, 1365 s, 2301 columns):

| block M | n = (J + 1)(M + 1) | d_N (float) | change |
|---|---|---|---|
| 29 | 2730 | 0.38057 (M2 41 and 158) | |
| 33 | 3094 | 0.35240 | −7.4% |
| 37 | 3458 | 0.32563 | −7.6% |
| 41 | 3822 | 0.30040 | −7.7% |

c and a_dag do not change with M (0.0706996 and 8.9002e7). The M 45 value (0.27195) is not used: the section holds M2 −
M = 4 harmonics beyond the block there and the value is not converged in M2 (M 41 with a gap of 8 is about 2×10⁻⁴ low).
A certified d_N is the float value plus 0.0102521 (node8, M 29; the carried loss term), so d_N 0.3908 at M 29 becomes
about 0.3627 at M 33. The block's M is a lever for the D 100 end, where d_N is largest.

**Cost of a larger M.** The section (3648 s of node8's 5203 s) is built from the M2 columns, not from the block, so it
does not change with M. The stages that scale with the block are the certified a (10.6 GiB, 195 s at n 2730, as n² and
n³) and the d_N matrix, which is the complement of the block and *shrinks* with M: its shape is (rows outside the block)
× (columns outside the block), (27726, 11806) at M 29, (27362, 11442) at M 33 (`mem_shapes.py`, a model scaled to
node8's 36.0 GiB). So the peak stage does not grow as n²; the model gives 36 GiB at M 29, about 35 at M 33 and 32 at M
41, and the stage that grows (certified a) is 13.5 GiB at M 33 and 20.7 at M 41. A node costs about 2% more at M 33 (one
node in 49), 4 to 6% at M 41. Nothing is claimed beyond the model until `stage_mem.sh` has measured the peak at the real
shapes.

**The five D (`partE/dn/dN_D*.json`, float64, J 90, section M2 41, each D at its own e and omega).**

| D | a_dag | b_N | c | d_N, M 29 | d_N, M 33 |
|---|---|---|---|---|---|
| 100 | 8.900e7 | 0.54473 | 0.07070 | 0.38057 | 0.35223 |
| 115 | 4.506e7 | 0.47514 | 0.06574 | 0.34632 | 0.32026 |
| 130 | 2.742e7 | 0.42691 | 0.06183 | 0.32030 | 0.29600 |
| 150 | 1.685e7 | 0.38148 | 0.05775 | 0.29401 | 0.27150 |
| 175 | 1.091e7 | 0.34225 | 0.05387 | 0.26990 | 0.24904 |

Every constant falls as D grows, so the maxima over the box are the D 100 values, and a split at D 120 leaves the D 100
end unchanged. With ρ 3 the factor f of the node maximum depends on N alone (N 41: 1.152, 45: 1.126, 49: 1.107), so
halves of 21 to 29 nodes do not close at D 100 to 120 (N 29, M 41: margin 0.01); a split needs a larger ρ per half, for
which B_g is not derived. The M 33 value at M2 41 is 1.6×10⁻⁴ below the M2 49 value (0.35240), which the table of the
box uses.

### 5.9 The lean d_N (`far_box_lean.py`, `partE/lean/peak.log`)

`fb.op_upper` bounds the 2-norm of the tall matrix of d_N by the Gram matrix H = MᴴM and a Cholesky test of t·I − H, and
holds six or more (2m)² float64 matrices at once. `far_box_lean.op_upper_lean` makes the same float operations in the
same order: M goes as soon as H exists, H is symmetrized into the real embedding in strips, and the ladder keeps one
working matrix that is rebuilt from the embedding after every failed Cholesky and factored in place. The result is the
same number, to the bit, whenever the two ladders agree on a rung (`check`: four shapes, two ladders each, equal and ≥
the true 2-norm; `--mutate=norestore|nogram|noc` each exit 1).

| shape 27362 × 11442 (M 33), 14 threads | bound | time | peak |
|---|---|---|---|
| `fb.op_upper` + `fb.wround` | 0.3850517123870396 | 369 s | 26.30 GiB |
| `op_upper_lean` | 0.3850517123870396 | 362 s | **11.43 GiB** |

The bound is the same to the last bit and the time the same within 2%. With the lean routine the d_N stage no longer
sets the node's peak (36.03 GiB at M 29 with the old one, measured in node 8).

### 5.10 A node as a self-contained job, and the merge (`far_box_job.py`, `far_box_efix.py`)

A node is one spec and one command:

```
far_box_job.py run --spec=SPEC.json --out=NODE.json --tmp=DIR
```

The spec holds the node's id, its e as an exact fraction, the node's centre file (made by c90_73r's method), ρ (1/25:
the block's code is written for it and the job refuses another), J, M, M2, Lm, N1, J0, the lean flag and the enclosure
size. The job makes the two enclosures (e = 1/98: `far_weighted_cert.py fields`; another e, which must be a float64:
`far_box_pilot.py enclose`, normalized to a real ω), runs `far_box_node.py run` at that e and writes one file: the
node's constants, its times and memory, the spec, the command, the sha256 of the centre and of every source file loaded
from `solver/`, and the versions of python-flint, FLINT, numpy, scipy and python, the machine and the host. A node made
on one machine is checked on another by running its spec there and comparing the constants.

`far_weighted_block.py` writes e = 1/98 and e1 = 1/97 as literals in four places (`Fields`, `Young`, `near_op`,
`y0_cert`). `far_box_efix.py` reads that file, replaces each literal by a function of e, asserts the number of
replacements (4 and 1), and registers the result as the module `far_weighted_block`; the file on disk is unchanged. The
enclosure code of `far_weighted_cert.py` has 97/99 as the bound of H at e = 1/98 (`lipschitz`, `solve_fields`): that is
valid at 1/98 only, and the pilot's enclosure, which uses `h_sup(e1)`, is the one for another e.

`far_box_job.py merge --plan=PLAN.json --nodes=...` reads the plan (the ids, each e, the sha256 of each centre file, and
the fixed ρ, J, M, M2, Lm, N1, J0) and refuses a missing node, a doubled node, a node not in the plan, a node at another
e, on another centre file, with another fixed parameter or from other source files, a node whose python-flint or FLINT
differs from the first node's (`--allow_versions=1` accepts the mix), and a constant that is not finite. It prints the
table of the nodes and the largest of each of a, a_dag, b_N, c, d_N. `check` runs these refusals on planted node files,
and each of six `--mutate=` switches (nodup, nomissing, noe, nocentre, nofixed, nocode) turns one refusal off and must
make it exit 1.

Small case (J 8, M 5, M2 11, Lm 40, N1 20, J0 45; `partE/job/`): the job's certified constants with the efix module and
the lean d_N equal those of the plain `far_box_node.py run` bit for bit (cert, hat, tails, bQ, defect); the node at e =
float(1/98) through the pilot enclosure (N 100, L 80) gives constants within 8×10⁻⁴ of the 1/98 node's, as it should
with another enclosure size. The merge of the two real files prints the table; with one file it stops with "node(s)
['small_e'] missing" and with a repeat with "given twice" (exit 1 each).

What is not done: a node at another e needs its own centre file, which is the centre task. The efix has been run at 1/98
and at one float64 near it, not at a node of the box.

### 5.11 The time of one node and what the threads buy (`partE/stages/`, `partE/split.py`)

One D 100 node (J 90, M 37, M2 158, L_m 216, N1 140, J0 90, lean d_N), run alone on dh610 (20 cores) at 14 and at 20
threads, with the old routine at M 29 and 8 threads (`step5/node8.json`) beside them. Seconds per stage:

| stage | 8 threads (M 29, old d_N) | 14 threads | 20 threads |
|---|---|---|---|
| enclosure (two processes) | 635 | 629 | 585 |
| section FFT | 3648 | 3898 | 4498 |
| certified a | 195 | 252 | 250 |
| d_N | 557 | 392 | 308 |
| the rest | 168 | 161 | 126 |
| total | 5203 | 5332 | 5766 |
| peak memory (GiB) | 36.0 | 20.95 | 20.95 |

More threads do not shorten the node: the section FFT, three quarters of the time, is slower at 20 threads (+15.4%) than
at 14, and the total at 20 is +8.2% against 14. The 14-thread run had this agent's tests beside it (three or four
processes at nice 10 for 70 min) and the other job of the machine, so its section time is an upper reading. The peak is
set by d_N (20.95 GiB; 8.63 GiB in the section, 14.77 in the certified a). The certified constants of the two runs are
not bit-equal (a: 0.05239170798706377 and 0.05239183332096745, 2.4×10⁻⁶ relative; a† 2×10⁻¹², b_N 2×10⁻¹³, c and d_N
10⁻¹⁶): the float products add in the order of the threads. Both are valid bounds; a rerun is bit-equal at the same
thread count (the small node at 2 threads, twice). A node therefore takes about 1.5 h at any thread count from 8 up when
it runs alone: 5332 s at 14 threads, 5766 s at 20, and about 5550 s at 16 (the middle of the two; 16 threads was not
run).

Two nodes side by side (test C, `partF/C/n0b.log`, `n40c.log`, 8 threads each, fields reused, so the enclosure is left
out) took 7466 s and 7149 s, with other jobs of the machine beside them (load 8 to 30: refine workers, a defect bound).
With the enclosure of about 610 s added, that is 7910 s for each of two nodes, or 3960 s of wall time per node. Against
one node alone at 16 threads (5550 s) that is -28.7% of the time per node: 41 nodes take about 45 h two at a time and
about 63 h one at a time (`partF/fullrun_estimate.txt`). The two runs were not alone, so a clean pair is faster still,
by an amount not measured. The 32.8 h quoted to t5 at 16:50 was wrong: it took the 20-thread time alone (5766 s) for
each of two nodes at 8 threads, with no slowdown from sharing. The memory is 21 GiB per node, 26.9 GiB for both together
at their largest, so a third node (63 GiB) does not fit in 62 GiB, and two do.

### 5.12 The box record (`far_box_record.py`)

The box proof writes one record, and the joins read it instead of numbers typed by a caller.
`far_box_job.py merge --plan --nodes --close=CLOSE.json --poly=POLY.json --record=REC.json` writes it after the merge of
the nodes and a closing run (`far_box_close.py box`). It holds:

| field | content |
|---|---|
| `poly_sha256` | sha256 of the box's centre file |
| `e_box` | the box as exact fractions |
| `rho`, `rho_l1` | 1/25, the block's, and 41/1024, the polynomial's ℓ¹ radius: two numbers, since the block's star norm and the join's ℓ¹ norm have different ρ |
| `J`, `M`, `J0`, `lam` | the block |
| `Z`, `C`, `R`, `r` | the closing test's constants, each moved up one double (`r` is the radius of the ball the box proof is unique in) |
| `constants`, `plan_sha256`, `node_centers` | the largest certified constants of the nodes, the plan's hash, the hash of each node's centre |

`make` refuses a plan with no box or another ρ, a closing that does not close, and a closing that used a constant below
the merged nodes' largest. `verify` rechecks in 200-bit balls from the stored numbers: Z < 1, (1 − Z)² > 2 C R and r ≥
2 R / (1 − Z). `load` refuses a centre file whose sha256 is not the record's. `check` plants a record and its
refusals; each of `--mutate=nohash|noconst|norad` exits 1.

`far_box_ends.py ends` takes ρ, J, M, J₀, λ and r_new from the record (the spec names only the record), refuses a
declared value, or `--rnew`, that differs, an end outside the record's e-box, and a new centre file that is neither the
record's nor one of its nodes' centres. `far_box_cone.py run` takes the box, J, M, λ, J₀ and r_new from the record, has
no default for them, refuses a polynomial file with another hash, and checks the selection equation's defect at the 2 K
+ 1 Chebyshev extrema of the box (K the polynomial's number of terms) instead of at three points. The old proofs are
anchored in the code of `far_box_ends.py`: for D 100 the sha256 of the centre, Z, a† and λ, and the sha256 of the rows
of `data/far_weighted_cert.csv` that `kz2_of` reads by the centre's name; for box 5 the sha256 of `data/nk_box5.json`
and its Z, C, R and r.


### 5.13 The centres of the nodes (`far_box_centre.py`, `far_box_refine.py`)

`far_box_centre.py nodes` lists the 41 Chebyshev nodes of the box as the doubles of `far_box_plan.cheb_nodes_in` (k = 0
at the top, e just below 1/98) and the exact fraction of each double. `chain` runs `conv.py`'s Newton at each node's e,
each from the secant of the two before; `plan` writes the merge's plan from the files that exist, and asserts that each
file's e is the node's double.

A centre from the chain is a Newton solution at M = 73, J = 90, and its defect in the weighted norm is about 3×10⁻¹³,
not the 2.7×10⁻¹⁶ the closing needs (R_NODE). `far_box_refine.py` is `far_weighted_defect.py`'s refinement at the e of
the file. Two things in the old code write e = 1/98: `far_weighted_cert.Center` (replaced here by a class that reads the
file's e as an exact fraction) and four literals in `far_weighted_block.py` (replaced by `far_box_efix.install(e)`;
5.10). With the block inverse made at 1/98 and the centre at another e, the step contracts by |1 − X′A(e)| only, which
is why the first refinements gained little. The xcache of the block inverse stores its e and the program refuses a cache
made at another e.

| centre | step 0 \|X′PF\| | step 1 \|X′PF\| | gain |
|---|---|---|---|
| r40 (e = node 40's) | 2.8604×10⁻¹³ | 2.3172×10⁻¹⁶ | 1234× |
| r20 (e = node 20's) | 2.5626×10⁻¹³ | 2.2251×10⁻¹⁶ | 1152× |

(`partF/own/own40.log`, `partF/own20/own20.log`; \|X′PF\| is the refinement's own measure, which equals the defect
program's block bound within 2% at r40, 5.15.) Each refined centre is a new file with a new hash: the step-0 centre is
never overwritten. The node at e of 1/98 (node 0) needs no refinement: its R_NODE is 2.72×10⁻¹⁶ (5.15).

### 5.14 The three functions that write e = 1/98 (`far_box_literals.py`)

`far_weighted_cert.bounds_main`, `far_weighted_cert.check_main` and `far_weighted_block_join.quadratic` write 1/98 and
1/97 in their bodies, and nothing in the box code patches them. `far_box_literals.py site DIR` writes a
`sitecustomize.py` that, in every python process that starts with `PYTHONPATH=DIR` and `LITERALS_GUARD=1`, replaces the
three by functions that log the call and raise. A process that arms the guard writes a line to `LOG.armed`; `report`
fails when it finds a call or no armed process, so a guard that failed to import (it did, once: the first run was
invalid) cannot pass. The guard does not see a file run as `__main__` (`far_weighted_cert.py check`).

Run of the node, refine, defect and closing programs under the guard (`partF/lit/`, `partF/lit170/`):

| case | e | result |
|---|---|---|
| dry case, node, refine, defect, close_files | 1/98.3 to 1/109.7 | armed in 9 processes, 0 calls, exit 0 |
| dry case at the small end | 1/172.0 | armed in 8 processes, 0 calls, exit 0; node 616 s wall, 290 s compute |

The node's dry case at 1/172 took 616 s, over the 10 minutes asked for. `check` (7 checks, exit 0) and
`check --mutate=noguard` (4 fail, exit 1).

### 5.15 The defect bound of a centre as its own program (`far_box_defect.py`)

R_NODE and R_REST of the closing are bounds of the defect of the node's centre in the weighted norm: block = \|X′PF\|_*,
rest = ‖(1 − P)F‖_w. `far_box_defect.py node DIR` runs them on a folder that holds one centre file (`rN.npz`), makes its
own enclosures and writes `defect.json` with the peak memory; `merge` collects the nodes' files for the closing, and the
merge (`far_box_job.py`) and `far_box_close_files.py` refuse a missing, foreign or tampered file and a record that
closed on the D 100 constants. Bars: with dH × 1.05 and the other constant at its forecast, R_NODE ≤ 3.4×10⁻¹⁶ (R_REST
3.43×10⁻¹⁶) and R_REST ≤ 4.5×10⁻¹⁶ (R_NODE 2.7×10⁻¹⁶) keep the margin (1 − Z)²/(2CR) at 1.5.

| centre | block | rest | time, peak | margin at dH × 1, × 1.05 (test C's certified constants of n0 and n40) |
|---|---|---|---|---|
| r0 (older program) | 2.7198×10⁻¹⁶ | 3.4286×10⁻¹⁶ | | 3.596, 1.885 (this R, the largest of the three) |
| old r40 (step 0) | 2.9267×10⁻¹³ | 1.8256×10⁻¹⁶ | | 0.0033, 0.0018 (R_REST of r0) |
| new r40 (5.13) | 2.3710×10⁻¹⁶ | 1.8256×10⁻¹⁶ | 2508 s, 3.83 GiB (dh370: 2302 s, same numbers) | at most r0's R: 3.596, 1.885 |
| r20 | 2.2918×10⁻¹⁶ | 2.5178×10⁻¹⁶ | 4140 s under load, 3.84 GiB | at most r0's R: 3.596, 1.885 |

(`partF/defect/`, `partF/C/margins_C.txt`: the margins are those of closing at R_NODE 2.7198×10⁻¹⁶ and R_REST
3.4286×10⁻¹⁶, the largest of the three nodes' bounds, with the constants that test C certified at n0 and n40 (a
0.052341, a† 8.8927×10⁷, b_N 0.59585, c 0.070694, d_N 0.33585); with a† × 3 on n0 the margin is 1.199 and 0.628, so the
closing sees the constant. With the old r40's block bound the margin falls to 0.0018, 10³ times smaller.) Each value is
a bound from the program, not an error bar of a fit.

The defect bounds of the nodes are made on more than one machine (dh610 and dh370), and `far_box_defect.py merge` does
not look at the code or the machine of a file. `far_box_defect_join.py merge --commit=SHA --hosts=HOSTS.json` is the
merge of the real run. It refuses a file whose `code` (the sha256 of `far_box_defect.py`, `far_weighted_defect.py` and
`far_box_efix.py` as the run read them) is not the sha256 of the blob of that file at the commit (read with `git show`),
a file from a host that is not in HOSTS.json (one `far_box_defect_join.py host` record per machine, made in the venv it
runs: python, numpy, scipy, python-flint, FLINT, multidouble), and hosts whose versions differ. `far_box_close_files.py`
refuses a DEFECTS.json without the commit, code and hosts that this merge writes (`--plain=1` accepts one for a
control). A hash in a file is the file's own word: the check catches a mix-up of code or venvs between machines, not a
file written by hand. The `check` of each has a `--mutate=` run that turns its refusal off and exits 1 (join: nocode,
nohost, noversion; close_files: nogate). The old d0.json (r0) was made by an earlier `far_box_defect.py` (sha256
9c507bd3…), so the join refuses it: node 0 is run again with the code of commit 0ec70eefc.
