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
Numerical Algorithms*, 2nd ed., §3.5 *(unverified: cited from memory)*). The real part is the difference of two such products and one
subtraction, which adds u: its error is at most γ_{k+1}(|Xr||Vr| + |Xi||Vi|). Likewise the imaginary part with
(|Xr||Vi| + |Xi||Vr|). The vector (|xr||vr| + |xi||vi|, |xr||vi| + |xi||vr|) has Euclidean length at most
|x||v| by Cauchy–Schwarz summed over the inner index, so the modulus of the error is at most √2 γ_{k+1} |X||V|. ∎

**Using it with floats.** |X||V| is itself a float product of moduli (hypot, relative error 4u each). The program
multiplies the float product by (1 + 4u)²/(1 − γ_k), which bounds the exact |X||V|, and adds 4(k + 1)·2⁻¹⁰⁷⁴ per entry
for underflow (2⁻¹⁴⁹ for float32). It raises `OverflowError` if an entry is not finite or max|X| max|V| k ≥ 2¹⁰⁰⁰. If
X and V are balls of radii rX and rV the bound gains rX(|V| + rV) + |X|rV. Checks (`far_box_bn.py check`): random,
cancelling-pair and planted complex64 products; balls; the small case. Mutations `nobound`, `modulus`, `single` and
`noradius` each exit 1; the base exits 0. BLAS of the tests: numpy 2.5.4 with scipy-openblas 0.3.34.106.0.

What it adds to b_N: [far_box_bn_estimate.csv](../solver/inner_conv/data/far_box_bn_estimate.csv), four cases (*numerical
evidence*, measured). The row "D100 extrapolated" is an **extrapolation** from the four cases (their largest ratio of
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
Since dgemm itself is at most 1.5 times faster (one thread), regrouping cannot gain a factor 2; the FFT is the lever of size
(*numerical evidence*).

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

**Lemma F2 (the transform of `dft_axis`).** The program computes the forward and the inverse transform itself, in plain numpy
steps over whole axes, so that no statement about numpy's or any library's FFT is used. The reader needs only the lines of
`dft_axis` (about 15) and the IEEE arithmetic model below. Higham's Theorem 24.2 (*Accuracy and Stability of Numerical Algorithms*,
2nd ed., ch. 24) is for the radix-2 algorithm; it was not read (both online sources returned HTTP 403), and it is not used:
the bound is derived here for the radix-r matrix stages and for complex products formed from real ones.

*Model.* Every float operation is correctly rounded: fl(a ∘ b) = (a ∘ b)(1 + δ) + η with |δ| ≤ u = 2⁻⁵³, and η = 0 except
for a product, |η| ≤ 2⁻¹⁰⁷⁵ (gradual underflow; a sum is exact when it is subnormal). A dot product of n float terms has
error at most γₙ Σ|term| (γₙ = nu/(1 − nu)) in any order of summation and with or without fused multiply-add
(Higham Lemma 3.1, *unverified*, cited from memory; this is the BLAS assumption of section 1, scipy-openblas 0.3.34.106.0 under numpy 2.5.4).
Each complex number is a pair of floats.

*The algorithm.* For N = r₁ r₂ ⋯ r_s, write n = m n₁ + n₂ (m = N/r₁, 0 ≤ n₁ < r₁) and k = k₁ + r₁ k₂. Then
X_k = Σ_{n₂} W_m^{n₂ k₂} [ W_N^{n₂ k₁} Σ_{n₁} W_{r₁}^{n₁ k₁} x_{m n₁ + n₂} ], W_n = exp(∓2πi/n):
a stage is S = T (F_{r₁} ⊗ I_m): the r₁-point DFT along n₁, then the diagonal T of twiddles W_N^{n₂ k₁}, then the same
construction on each of the r₁ arrays of length m, and a permutation (a copy). `dft_axis` does the r₁-point DFT of all columns
of the array at once as **one real matrix product** of [[Re F, −Im F], [Im F, Re F]] (2r × 2r) with the array stored as real and
imaginary parts, and T as four real products and two sums per entry. The matrices and twiddles are computed in balls at 120 bits
(python-flint) and rounded once: each part of a stored entry is within u(1 + 2⁻⁶²) of the true one (entry modulus ≤ √2 u(1 + 2⁻⁶²)); a twiddle
table is rounded from its own exp(2πik/n), never by multiplying another one. The inverse transform is the same code with the
other sign, unscaled; its 1/N is folded into the kernel's transform before that one rounding (so N need not be a power of two,
and the unscaled inverse needs no exact scaling).

*Claim (a).* One stage with radix r changes the array's Euclidean norm by the exact factor √r (F_r Fᴴ_r = r I, T unitary,
permutations unitary). The computed stage ŷ = fl(T̂ fl(F̂ x)) has ‖ŷ − S x‖ ≤ η_r ‖S x‖ = η_r √r‖x‖ with
η_r = ε_F + τ(1 + ε_F), ε_F = √2 √r (u + γ₂ᵣ(1 + √2u)), τ = √2 (u + γ₂(1 + √2u)); the last stage (m = 1) has no T: η = ε_F.

*Proof.* The columns of the product are independent groups of r complex entries, so a bound relative to each group's norm holds for
the whole array. (1) F̂ = F + ΔF with |ΔF_ij| ≤ √2u, so ‖ΔF‖_F ≤ √2 u r and ‖ΔF x‖ ≤ √2 u r‖x‖ = √2 u√r · √r‖x‖.
(2) A part of (F̂x)_i is a dot product of 2r float terms: error ≤ γ₂ᵣ(Σ_j |Re F̂_ij||Re x_j| + |Im F̂_ij||Im x_j|) ≤ γ₂ᵣ Σ_j |F̂_ij||x_j|
(Cauchy–Schwarz on each pair), so the entry's error has modulus ≤ √2 γ₂ᵣ(1 + √2u) Σ_j|x_j| ≤ √2 γ₂ᵣ(1 + √2u)√r‖x‖
(Σ_j|x_j| ≤ √r‖x‖ over the group's r entries), and the group's r entries together ≤ √2 γ₂ᵣ(1 + √2u) r‖x‖. (1) and (2) give
ĝ = F x + e with ‖e‖ ≤ ε_F √r‖x‖. (3) A part of fl(T̂ ĝ) is fl(fl(ac) − fl(bd)) or fl(fl(ad) + fl(bc)): error ≤ γ₂(|ac| + |bd|) ≤ γ₂|ĝ_j||ŵ|
(Cauchy–Schwarz), the entry's modulus ≤ √2 γ₂(1 + √2u)|ĝ_j|; and |ŵ − w| ≤ √2u. Hence ‖ŷ − T ĝ‖ ≤ τ‖ĝ‖ ≤ τ(1 + ε_F)√r‖x‖, and
‖ŷ − S x‖ ≤ ‖ŷ − T ĝ‖ + ‖T e‖ ≤ [τ(1 + ε_F) + ε_F]√r‖x‖. ∎ (Underflow: item (e) below.)

*Claim (b), one axis.* With the stages' normalized exact operators S_t/√r_t isometries, ‖x̂_{t+1} − U_t x̂_t‖ ≤ η_t ‖x̂_t‖ gives
‖x̂_s − U_s⋯U₁x‖ ≤ (Π_t(1 + η_t) − 1)‖x‖. So the computed transform of one axis has relative error at most
ε₁ = Π_t(1 + η_{r_t}) − 1 against the exact one (relative to its Euclidean norm; `own_eps_dim`).

*Claim (c), both axes.* The transform along the second axis is applied to the computed first one and is an isometry up to a scale, so
ε = ε_P + ε_Q + ε_P ε_Q (`own_eps`).

*(d) Plans.* `plan_axis` takes, for each axis, the cheapest size n ∈ [n₀, 1.1n₀] and radices (at most three, each ≤ 40) with
ε₁ ≤ cap = 3×10⁻¹⁴; the cost model is n Σ(80 + r_t) (a model of the time, 80 products per entry for a pass over the array; not measured). D 100: P = 288 = 8·6·6
(ε_P 1.87×10⁻¹⁴), Q = 594 (the plan found), ε = 4.55×10⁻¹⁴, 2.8 times the 1.62×10⁻¹⁴ of the formula used for numpy's transform (f).
Observed errors are 300 times smaller (3.4×10⁻¹⁶ against an exact DFT, below): the bound is a worst case over inputs.

*(e) Underflow and overflow.* In the model each product adds at most 2⁻¹⁰⁷⁵ in absolute value and sums add none, so each entry of a stage
has an absolute error from underflow of at most (2r + 2)·2⁻¹⁰⁷⁵ ≤ 2×10⁻³²². Over the ≤ 8.4×10⁶ entries of one group the 2-norm is at most
6×10⁻³¹⁹ per stage; later stages scale it by at most √r each (√N per axis ≤ 25, two axes); at most 12 stages and the pointwise product make a transform
pair's absolute error below 10⁻³¹⁴ (the kernel's 1/N and Φ scale it by at most 10³). The recursion of 2.3 multiplies an absolute error by at most 10³
(Φ and the contraction 1/(1 − q₂)); the program adds `UNF` = 10⁻³⁰⁰ to every column's bound e_P, a margin of 10⁹. Overflow: every intermediate array has Euclidean norm at most
√N(1 + ε)Φ_max‖x‖ (N ≤ 10⁶, Φ ≤ 10³), and the program stops when a logged input norm exceeds 10¹⁰⁰.

*(f) Numpy's transform stays as an option* (`--fft=numpy`): its bound is the formula the earlier version used (Higham's radix-2 formula
*unverified* and an assumption that pocketfft obeys it). It is not used for a certificate. The check compares the two: on a 288 × 600 array
they agree to 4.8×10⁻¹⁶, within the sum 6.2×10⁻¹⁴ of the two bounds.

**Lemma F** (*proved* from Lemma F2 and the model; a complex product formed from four real products and two sums has |ẑ − x y| ≤ κ|x||y|, κ = √2 γ₂(1 + √2u), the same computation as claim (a)(3)). Let F̃ be the
stored kernel transform, Φ = max|F̃_i| (rounded up), d = max|F̃_i − F_i|, and ŷ the computed ifft2(fl(F̃ ⊙ fft2(x))). Then
‖ŷ − y‖ ≤ c_f ‖x‖, with
c_f = [ (ε(1 + κ)(1 + ε) + κ(1 + ε) + ε) Φ + d ] (1 + 2u),
y = ifft2(F ⊙ X) the exact product on the same grid.

*Proof.* Put x̂ = fl(fft2 x), z = fl(F̃ ⊙ x̂). Then y − ŷ splits into four parts (ifft2 has the factor N⁻¹ᐟ² on norms):
(1) the inverse transform's own error ≤ ε‖z‖/√N ≤ ε(1 + κ)Φ(1 + ε)‖x‖, since ‖z‖ ≤ (1 + κ)Φ‖x̂‖ and
‖x̂‖ ≤ (1 + ε)√N‖x‖; (2) the products' error κΦ‖x̂‖/√N ≤ κ(1 + ε)Φ‖x‖; (3) the forward transform of x: Φ ε ‖x‖;
(4) the kernel's: d‖X‖/√N = d‖x‖. The scaling by 1/N adds the factor 1 + u twice. ∎

The input norm is the measured norm of the float array fed to the product (each column's, rounded up by 10⁻⁹), so no
a priori bound of the chain's arrays is needed.

### 2.3 What the chain adds up to (`FFTMats.rounding`)
The sweep of `Matrices` computes, for a piece of columns, d₀ = H·S_Y, then m_it times k = I(d), dZ = S_Z + B(W∗k),
d ← H(S_Y + Z1∗dZ + R1∗d), and at the end P = a·(G∗k + c∗dZ). H, I, B and a are elementwise multipliers of maxima h, ι,
β and α; ∗ is the FFT product with Lemma F's c_f and Φ per field. With e the bound of the ℓ² error of a column, and every
elementwise stage rounded at g = 16u (an array entry, one product, one sum):

e_k = ι e_d + g‖k‖, e_dZ = g β‖c‖ + β(Φ_W e_k + c_W‖k‖) + g β Φ_W‖k‖,
e_d ← h(Φ_Z1 e_dZ + c_Z1‖dZ‖ + Φ_R1 e_d + c_R1‖d‖) + g h(‖Y1‖ + Φ_Z1‖dZ‖ + Φ_R1‖d‖),
e_P = α(Φ_G e_k + c_G‖k‖ + Φ_c e_dZ + c_c‖dZ‖) + 2 g α(Φ_G‖k‖ + Φ_c‖dZ‖),

where the norms ‖k‖, ‖dZ‖, ‖d‖ are the logged ones, one per product, the maximum over the columns of the piece. This is the
recursion of the sweep itself: each line is the triangle inequality applied to one line of `sweep`, with the operator norm
of a convolution by f at most Φ (the circulant's) and the multipliers' maxima. It bounds the difference between the float
chain and the exact chain with the **same** m_it; the iteration's stop is bounded separately, as before.

**The weighted norm.** The rows of the block weigh at most w_row = w(J, M) (5.39 at J 90, M 29; the all-rows maximum 24.6
is not needed: b_N and a read block rows). A column i of the section, both signs, weighs 1/w_i. So the weighted Frobenius
norm of the rounding is at most w_row (Σ_pieces e_P² Σ_i 2/w_i²)^½ (the factor 2 for the two signs; omega's column
included), which bounds the operator norm used by `block_constants` for a, b_N, and a† times it is added as there.

### 2.4 Size at D 100 and tests
At D 100 (J 90, M 29, M2 158, Lm 216, N1 140; fields f90r.pkl; a† = 8.9002×10⁷), a priori from the fields' norms
(`far_box_fft.py estimate`, est_D100_fft.json): per-column e_P 8.0×10⁻¹³, weighted 1.33×10⁻¹⁰, **adds 0.0118 to a and b_N**
(*numerical evidence*, an a priori estimate; target 0.05). The same estimate with the kernel transformed in float64
instead (error ε√N‖f‖ per entry) adds 2.7 (8.6 with all rows' weights): the kernel must be transformed in balls. Sensitivity to
the twiddle error μ was run only on an earlier, cruder version of the estimator (ℓ¹ norms for Φ): μ = 0.5u, 2u, 8u, 32u
add 0.027, 0.030, 0.044, 0.100 there; the final estimator was run at μ = 2u only (0.0118). A run uses the logged norms
(`piece`, below).

Checks (`far_box_fft.py check`, small case J 8, M 5, M2 11, Lm 40, N1 20, J0 45): weighted difference of the FFT section
to the matmul section 2.8×10⁻¹⁵ against bound 1.7×10⁻¹¹ (complex64: 1.3×10⁻⁶ against 9.1×10⁻³); the stored complex64
kernel transforms are at 1.912×10⁻⁶ from numpy's double ones and d = 1.914×10⁻⁶. The bound is 6×10³ times the observed
difference: it is a worst case over inputs, and the checks cannot see an understatement of a constant factor below that.
Mutations (exit codes from `check_rc.txt`): `nobound` 1, `nopad` 1, `nokernel` 1 (kernel's d set to 0: the kernel check
fires); base 0.

Speed (one thread, `far_box_fft.py chunk`, D 100 sizes: n = 141, 216 × 217 harmonics, 96 columns, kernel W): FFT 1.33 s
against matmul 18.0 s for one product (−92.6% of the time), results differ by 2.8×10⁻¹⁴ (*numerical evidence*, one
machine under load). The case J 24, M 9, M2 21, Lm 60, N1 60 is not faster (+2.0% time, `compare_J24.json`, one run): there the transform of
the kernel (3.9 s) and the transform itself match the little matmul work. The speedup is a property of the large sizes.

## 3. What is computed once for the whole box (`far_box_once.py`, step 3)
Box: e = 1/(D − 2) ∈ [e_lo, e_hi] = [1/173, 1/98], with e₁ = e/(1 − e) and ω(e) the centre's frequency (3.6006 at D 100, 3.6910 at D 175,
`far_box_once.csv`). A quantity computed once must bound the node's value at every e of the box. The principle: evaluate at the
**covering value** (e_hi, ω_lo, the box's supremum of each field's norm or entrywise majorant) of a map that is monotone in these arguments.

**Hypotheses H.** (H1) ω(e) ≥ ω_lo = 3.60 on the box. (H2) The fields of the centre (Y, c, Z, E, PE, each the centre's Taylor
data in the power and harmonic variables) have, for every e in the box, multiplier norms M_s(·; j) at most the supremum values m_sup and, for D2, entries
at most an entrywise majorant F_sup. Both come from the box lemma of section 4 (the fields as matrix polynomials in e at the Chebyshev
nodes, with the factor 1/cos(πd/2N) and an analytic tail); they are not proved here. Without H the lemmas below say only that
the corner value is the right one to compute.

**Lemma 3.1 (the tails of Lemma C).** `lemma_C` (far_weighted_cert.py) returns Op = α(m_Z x_c + m_c x_Z) with
k = 1 + e₁ρ̂m_E, g = e₁ρ̂ m_PE, den = 1 − g − k e σ m_Z m_Y m_c ρ̃, x_E = k(m_Y + eσ m_Z m_c)/den, x_c = ρ̃ m_c x_E, x_Z = (m_Y x_c + m_c)/r, and
α = (1 + e t)/√(t² + ω²) (t = 2j + 1; r, ρ̂, ρ̃, σ do not depend on e or ω). Then Op is nondecreasing in e, e₁, m_Y, m_c, m_Z, m_E, m_PE and
nonincreasing in ω, on the set where den > 0, and den is decreasing in the same arguments.
*Proof.* Every quantity is a sum, product or quotient of nonnegative nondecreasing terms (k, g, e σ m_Z m_Y m_c ρ̃) with den the
denominator of a nonnegative increasing function; α increases in e and decreases in ω. ∎ (*proved*; the program tests it, below.)
So `lemma_C` at (e_hi, e₁(e_hi), ω_lo, m_sup) bounds Op at every e in the box, **once** (it takes milliseconds either way: the saving is in not
running it per node, and in the single table of Op_σ that the closing test reads).

**Lemma 3.2 (D2).** `d2_column` computes Φ^abs for a unit input from the symbol tables A_{p,s} = (1 + e(2p + 1))/√((2p + 1)² + (ω m_s)²) and
B_{p,s} = (2(p + 1)/r)/√((2p + 2)² + (ω m_s)²), m_s = max(0, ν₁ + 1 − |s|), the fields' absolute values and e, e₁, by a least fixed point of a map whose every coefficient is
nonnegative. A is nondecreasing in e and nonincreasing in ω, B nonincreasing in ω. The map is monotone in the entries of the absolute fields, in e, e₁, A, B,
so its least fixed point is monotone in them. Hence D2 at (e_hi, ω_lo, F_sup) is entrywise at least D2 at any (fields ≤ F_sup, e, ω) of the box. ∎ (*proved*; fixed-point integers
with outward rounding make the program's output an upper bound of the true value at the corner, which is what is used.) D2 costs 2937 s: once, instead of
per node.

**What does not become one computation.**
| item | one computation for the box? | why |
|---|---|---|
| tails (Lemma C's Op) | yes, at the corner, H2 | Lemma 3.1 |
| D2 | yes, at the corner with F_sup, H2 | Lemma 3.2; F_sup needs the fields at every node first |
| the ×1.2 enclosure (fields at X = 1.2, SG 0.02, 1629 s) | no: per node | an enclosure of the centre's analytic fields at one e; there is no monotone map from e to it. Nodes only (13 for the acceptance box, 41 for D 100–175) |
| the ×1.02 enclosure and centre constants (assumed 1629 s + 600 s) | per node | same |

The F_sup of D2 is the entrywise supremum over the box, needing the Chebyshev bound entrywise for a vector-valued polynomial: the factor of section 4 is for matrix norms, not
entrywise suprema. For a vector (a column of matrices) the same 1/cos(πd/2N) holds entrywise (apply the scalar lemma to each entry's
real and imaginary combination); the tail ε is the same. An entrywise Chebyshev bound is looser than a norm one by the number of entries
only through the nodes' maxima, not through the lemma. This is not implemented in step 3.

**Stored values.** The float64 values of D2 and Op_σ at D 100, 115, 130, 150, 175 (perstate of the second raw clone, I89-boxplan-sprite) fall with D
(D2 at ν₁ = 91: 0.216, 0.197, 0.182, 0.167, 0.153; at ν₁ = 161: 0.0819, 0.0744, 0.0687, 0.0630, 0.0578; K Z̃₂: 7554, 6631, 5983, 5372, 4846), so the corner value is the D 100 end,
as Lemmas 3.1 and 3.2 say (*numerical evidence*; the ratio of the D 100 value to the D 175 value of the 14 stored quantities is between 1.073 and 1.418).

**Checks** (`far_box_once.py check`, exit 0): (1) Op at (e_hi, ω_lo, norm maxima) is at least Op at the 2 × 2 × 32 corners of the box and
400 random points; (2) D2's column at (e_hi, ω_lo, larger fields) is entrywise at least its output at ten other (fields, e, ω) combinations, and monotone along (e, ω) and
in the fields; (3) the stored table is nonincreasing in D. Mutations (exit codes in step3/rc.txt): `e` 1, `omega` 1, `norm` 1, `fields` 1, `tables` 1, `d2flip` 1; base 0.
