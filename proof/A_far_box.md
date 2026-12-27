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

**Assumption T (transform error).** The computed fft2 or ifft2 of any vector y satisfies ‖ŷ − ŷ_exact‖ ≤ ε ‖ŷ_exact‖
with ε = θ_P + θ_Q + θ_P θ_Q, θ_n = L η/(1 − L η), L = ⌈log₂ n⌉, η = μ + γ₄(√2 + μ), and the twiddle factors have error
μ = 2u. This is Higham's Theorem 24.2 for the radix-2 Cooley–Tukey algorithm *(unverified: the statement is from memory;
both online sources returned HTTP 403)*, applied once per axis. numpy's pocketfft is mixed-radix and is assumed to obey it
*(assumption)*. Support, not proof: the check compares numpy's transform of 32 × 36 and 288 × 600 arrays with an exact
DFT in balls: relative errors 2.4×10⁻¹⁶ and 3.2×10⁻¹⁶ against ε = 9.4×10⁻¹⁵ and 1.6×10⁻¹⁴ (*numerical evidence*).
Writing our own radix-2 transform would make Theorem 24.2 literal. It is not written; a Python or numpy radix-2 transform
would be several times slower than pocketfft (not measured).

**Lemma F** (*conditional* on T; the rest *proved*, using that a complex float product has z = x y (1 + δ), |δ| ≤ κ = √2 γ₂ *(Higham §3.6, unverified: cited from memory)*). Let F̃ be the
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
