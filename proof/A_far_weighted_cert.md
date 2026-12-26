# Certified bounds of the weighted norm at D 100 (#89, problem P12)

Status words as in [AGENTS.md](../AGENTS.md). Code: [far_weighted_cert.py](../solver/inner_conv/far_weighted_cert.py),
table: [data/far_weighted_cert.csv](../solver/inner_conv/data/far_weighted_cert.csv); raw output: folder
I89-farcert-sprite of the raw-data repository. Notation of [A_far_weighted.md](A_far_weighted.md) and
[A_far_weighted_lemmas.md](A_far_weighted_lemmas.md). *Certified* below means: every step from the center's bits to the
printed decimal is in ball arithmetic (python-flint arb), in integer arithmetic with a bounded remainder, or in a proof
written here, given what section 5 trusts. An independent review,
[A_far_weighted_cert_review.md](A_far_weighted_cert_review.md), recomputed every constant with its own code and found no
wrong bound in section 4. Lm in this note is the CSV's nu1, ν₁.

## Verdict

**For both centers (J 70, M 57 and J 90, M 73) and J₀ ∈ {J, 45}, the constants that depend on the center only are
*certified* at D 100 for strips σ ≤ 0.19** (section 4; the CSV has one row per constant, the float64 value beside it).
Where float64 has a value, the certified one agrees to 7 digits at σ ≤ 0.1 (T, M_s, Lemma C), to 1e-4 (D2, J 70) and 0.4
% (D2, J 90: float64 cuts the output powers at 100) and to the ratio of the two K (K Z̃₂ is 1.0 to 1.6 % above float64,
which takes the sharp K at n ≤ 3J₀+40, 88.55, where K is 89.96). K is *proved*: it equals the computed sup, 89.96 (J₀
90), 70.05 (J₀ 70), 45.17 (J₀ 45). The far bound of Lemma C is 0.670 (J 70) and 0.602 (J 90); D2's √(CR) is 0.162 /
0.069 (J 70) and 0.217 / 0.097 (J 90) at ν₁ 91 / 147; K Z̃₂ is 6.1e3 to 6.9e3 (S → 0) and 2.5e4 to 2.8e4 (S 0.01).

- *Strips stop at σ 0.19.* The fixed point that encloses the fields closes only up to weight σ 0.2 (q 0.715), while the
  arrays of the enclosure show the fields converging to about 0.4 (`explain --strip=1`: outer-harmonic mass 1e-8 at σ
  0.3, 3e-3 at 0.4, 1 at 0.5; *numerical evidence*). So the best σ of D1 is the largest one scanned, 0.19, at every Lm
  and M_b (Lm 73, M_b 33: 0.030 at J 70, 0.027 at J 90); float64's scan to 0.5 is not certified.
- *`all` exits 1.* 69 and 66 rows at σ ≥ 0.15 are below float64 by at most 3.3e-8 (σ 0.15) and 1.4e-6 (0.19). The cause
  is float64's round-off in its own fields, amplified by e^{σ|μ|} (`explain`, section 6); no certified row is below
  float64 at σ ≤ 0.1.
- *Controls.* `check` passes its 8 checks. Each of the eight `--mutate=` names (tail, twos, lip, sqrt2, hash, diag, eps,
  outside) exits 1 with one FAIL line, that of the check it breaks (Fedora 45, 9 s each).

## 1. What is bounded, and for which center

Center: the float64 coefficients of `c70_57_70_100.npz` (M 57, J 70) and `c90_73_90_100.npz` (M 73, J 90), taken as
exact dyadic numbers, ρ the stored float, rescaled to r = 1/25 (exact), e = 1/98, ω the stored float. The fields are
those of the whole series, every harmonic (float64 keeps |μ| ≤ the state's L). Weight w = (1 + (p + |μ|)/J₀)², s = 2, J₀
∈ {J, 45}; strips σ ∈ {0, 0.05, 0.1, 0.15, 0.19}. The norms: K, with ‖fg‖_w ≤ K‖f‖_w‖g‖_w; M_s(f; j), the norm of
multiplication by f on ‖·‖_w for vectors on p ≥ j; Op, the operator norm on ‖·‖_{w,σ} of dΦ on inputs on p ≥ J+2 (far)
or on every power (near); D1 = √2 Op_σ e^{−σ(Lm+1−M_b)} for the rows of the block (M_b its harmonics, both signs of the
input); D2, √(CR), the operator norm of the other rows on the columns p' ≤ J+1, |ν| > ν₁; K Z̃₂ in ‖·‖_* = K‖·‖_w, the
unknown normed ‖Y‖_w + |ω|. Not bounded here: a†, the block's other columns, Lemma E (the block program's coordinates
are ℓ²).

## 2. The product constant K (step 2), *certified*

K² = sup_n T(n), T(n) = a(n)⁴ S(n), a(n) = 1 + |n|₁/J₀, S(n) = Σ_m G(|m|₁) G(|n−m|₁), G(t) = (J₀/(J₀+t))⁴, m = (p, μ)
with 0 ≤ p ≤ P, μ ∈ ℤ (Lemma A of the note: Cauchy–Schwarz gives K ≤ sup T^{1/2}). T depends on n = (P, ν) through P and
|ν|; take ν ≥ 0, ℓ = P + ν. A parity class (π_a, π_b) restricts μ ≡ π_a and ν − μ ≡ π_b (mod 2), so ν ≡ π_a + π_b: the
pairs (1,1), (0,0), (0,1) of the fields (K/√2).

**K1 (exact form).** S = M + L(π_a) + L(π_b), M = Σ_{0≤μ≤ν, μ≡π_a} Σ_{p≤P} G(p+μ) G(ℓ−p−μ), L(π) = Σ_{d≥1, d≡π} Σ_{p≤P}
G(p+d) G(ℓ−p+d). *Proof.* For 0 ≤ μ ≤ ν: |m|₁ = p+μ,
|n−m|₁ = ℓ−p−μ. For μ = −d < 0: |m|₁ = p+d, |n−m|₁ = ℓ−p+d. For μ = ν+d: |m|₁ = p+ν+d, |n−m|₁ = P−p+d; p → P−p gives L with d ≡ π_b. ∎

**K2 (evaluation for ℓ ≤ ℓ₀ = 28 J₀).** M and L are sums of non-negative terms. L(π) is a sum over p ≤ P of suffix sums
Σ_{x≥x₀, x≡q (2)} G(x)G(x+δ), δ = ℓ−2p, x₀ = p+d_min, and M is a difference of cumulative sums. They are formed in
float64 for all (P, ν) with P+ν ≤ ℓ₀ (a few seconds per class), each with relative margin 1e-9: a cumulative sum of n ≤
5·10⁴ non-negative doubles has relative error ≤ n 2⁻⁵³ < 6·10⁻¹², and the one subtraction (in M) gets an absolute term
16 (ℓ+10) 2⁻⁵³ (ℓ+1) ΣP_w. The diagonal sums stop at x = 4·10⁴; what lies beyond is added as the ball J₀⁸ ζ(8,
J₀+x_c+1−ℓ₀) (G(x+δ) ≤ G(x−ℓ₀)). `check` (exit 0) compares every class with a brute-force double sum (|μ| ≤ 30000):
smallest ratio 1.0000000000.

**K3 (tail, ℓ > ℓ₀).** Let la ≤ ℓ ≤ lb and h = ℓ/2. Split m into R₁ = {|m|₁ ≤ h}, R₂ = {|n−m|₁ ≤ h} and the rest. In R₁,
|n−m|₁ ≥ ℓ−s with s = |m|₁, so a(n)/a(n−m) ≤ (J₀+ℓ)/(J₀+ℓ−s) ≤ 1 + s/(J₀+la−s) for s ≤ la/2 and ≤ 1 + s/(J₀+s) otherwise
(ℓ ≥ 2s). At most c(s) = 2s+1 points of R₁ have |m|₁ = s (s+1 with a parity class: μ = ±k, k ≡ π). So R₁ ≤ Σ_{s≤la/2}
c(s)G(s)(1+s/(J₀+la−s))⁴ + Σ_{la/2<s≤lb/2} c(s)G(s)(1+s/(J₀+s))⁴ (the last sum is 16 Σ_{s>la/2} c G for lb = ∞); R₂ is
the same (m → n−m). In the rest, a(n) ≤ a(m)+a(n−m), and (x+y)⁴ ≤ 8(x⁴+y⁴) gives ≤ 8 Σ(a(m)⁻⁴ + a(n−m)⁻⁴) ≤ 16
Σ_{s>la/2} c(s)G(s). Sums over s are finite sums in arb; Σ_{s>S} (s+c) J₀⁴/(J₀+s)⁴ = J₀⁴[ζ(3, J₀+S+1) + (c−J₀) ζ(4,
J₀+S+1)] (arb's Hurwitz ζ). T(n) ≤ 2R₁ + mid. The intervals are [la, 1.05 la] from la = ℓ₀+1 up to 2·10⁵, then [la, ∞).
∎

| J₀ | computed sup K (ℓ ≤ ℓ₀) | tail bound (ℓ > ℓ₀) | proved K | parity sup | proved parity K | ℓ₀ |
|---|---|---|---|---|---|---|
| 45 | 45.166 at (P, ν) = (173, 118) | 45.085 | 45.166 | 31.948 | 32.142 (0.6 %) | 1260 |
| 70 | 70.050 at (P, ν) = (270, 183) | 69.930 | 70.050 | 49.539 | 49.709 (0.3 %) | 1960 |
| 90 | 89.958 at (P, ν) = (348, 235) | 89.805 | 89.958 | 63.615 | 63.761 (0.2 %) | 2520 |

The float64 sup of far_weighted.py (n ≤ 600) is 89.9 at J₀ 90. The proved K equals the computed sup (the tail bound, 0.2
% below it, is smaller) for all classes together; for a parity class the first tail interval sets it, 0.2 to 0.6 % above
the sup (the target was 5 %). K/√2 holds for a product of two factors of one parity each. The unknown Y has odd μ only,
so c, E and P are even and Z is odd, and every product in Lemma G is of that kind (review, section 6). A factor that
mixes the parities needs K of all classes.

## 3. The fields (steps 3 and 4)

With |F|_Ω = Σ|F[p,μ]| X^p e^{SG|μ|} (X 1.02, SG 0.2; submultiplicative, so
|FG|_Ω ≤ |F|_Ω|G|_Ω; the operators u, I, B, H have norms τ = rX, τ/2, 1/τ, 97/99) the equations of A_all_box_second.md
section 1 read E = G(E) = H(P + e₁ u E (P−E)), P = (Y² + e u Z²)/2, Z = B(cY), c = exp(IE). The power series solution is
causal, hence unique. For an array Ē (256-bit fixed point on p ≤ N, |μ| ≤ L; every product keeps the exact integer
product, so the rounding and what falls outside the box are bounded in the remainder) let d = |G(Ē) − Ē|_Ω. On the ball
of radius ε around Ē, from c(E) = c(Ē) e^{I(E−Ē)}: L_z = (|c̄Y|/2) e^{3aε}, L_p = e τ Z_b L_z (Z_b = |Z̄| +
|c̄Y|(e^{aε}−1)/τ, a = τ/2) and q = (97/99)[L_p (1 + e₁τ(|Ē|+ε)) + e₁τ(|P̄−2Ē| + L_pε + 2ε)]; if q < 1 and ε ≥ d/(1−q),
G maps the ball into itself (Banach), so the field lies within ε of Ē. A product f g of two fields costs the cross terms
e_f|g| + e_g|f| + e_f e_g in the remainder; the Picard series of exp stops at a tail below 1e-45. J 70: box 151 × 130, d
2.3e-14, q 0.715, ε 8.2e-14; J 90: box 200 × 160, d 1.7e-17, ε 6.1e-17 (8 iterations: 7 and 13 minutes). Against the
float64 fields |Δ|₁ ≤ 1.7e-12 (`all`; float64's own round-off).

T of a field: the maximum on a 4096 × 4096 grid of the torus (float64 matrix products; error ≤ 1e-10 Σ|F_σ|, since a dot
product of n terms has error ≤ (n+6) 2⁻⁵³ Σ|a||b| and the twiddle factors ≤ 1e-15) plus (π/N_g) Σ(p+|μ|)|F_σ| (section 2
of A_far_weighted.md; 0.56 % of T for Z, less for the others). M_s(f; j) = T + ε_s + κ e + 3e-16 Σ|F| (the float
rounding of the array), κ = sup V e^{σ|μ|}/Ω over (p, μ), V = (1 + |m|₁/(J₀+j))², in balls (σ stays below SG: 0.19).
Lemma C, D1 (with √2) and Z̃₂ are formulas in arb: for Z̃₂ (Lemma 9's majorant) the least fixed point is below any d
with F(d) ≤ d (checked in balls), g(0) and g′(0) are in closed form, K Z̃₂ at S → 0 is K·2q(10⁻⁶), q(S) =
(g(S)−g(0)−g′(0)S)/S² (it grows with S), and K·8q(S) at S = 0.01. K in them is the proved bound of section 2 (a
definition of ‖·‖_*: any upper bound serves; float64 uses the sharp K at n ≤ 3J₀+40).

**D2.** Φ^abs of A_far_weighted_lemmas.md section 2 is formed for every input power p' ≤ J+1 with the fields as
majorants (|f̃| and the remainder as an arbitrary non-negative array of that norm: the recursion has non-negative
coefficients, so it is monotone), in the same fixed-point arithmetic on the box p ≤ J+60, |s| ≤ 70, at weight (1.02,
0.1) (the contraction constant of the affine map for dE is 0.617). The row and column sums use
ρ = (1 + (|p−p'| + |s|)/(J₀+ν₁))², with its ratio to the norm's weight bounded in balls (κ′). What lies outside the box
is in the remainder.

## 4. Table

Entries: certified bound [float64 value of far_weighted.py / far_weighted_quad.py on the same grid]. D1 for the block
M_b 33 (the CSV has M_b 13 and Lm 123 as well); in parentheses the best σ scanned.

| quantity | J 70 (M 57) J₀ 70 | J 70 (M 57) J₀ 45 | J 90 (M 73) J₀ 90 | J 90 (M 73) J₀ 45 |
|---|---|---|---|---|
| K (all classes) | 70.05 [69.09] | 45.17 [44.72] | 89.96 [88.55] | 45.17 [44.72] |
| K (parity class, K/√2) | 49.71 | 32.14 | 63.76 | 32.14 |
| M_s(Z; j=J+1), σ 0 | 49.2 [49.2] | 50.24 [50.24] | 48.13 [48.13] | 49.37 [49.37] |
| Lemma C far Op | 0.6701 [0.6701] | 0.6768 [0.6768] | 0.6016 [0.6016] | 0.6086 [0.6086] |
| near Op, σ 0 | 34.91 [34.91] | 42.25 [42.25] | 32.45 [32.45] | 42.25 [42.25] |
| near Op, σ 0.19 | 50.88 [50.88] | 68.14 [68.14] | 45.66 [45.66] | 68.14 [68.14] |
| D1 cut, M_b 33, Lm 109: best (σ) | 3.186e-05 (0.19) | 4.268e-05 (0.19) | 2.86e-05 (0.19) | 4.268e-05 (0.19) |
| D1 cut, M_b 33, Lm 73: best (σ) | 0.02978 (0.19) | 0.03988 (0.19) | 0.02672 (0.19) | 0.03988 (0.19) |
| D1 cut, M_b 33, Lm 57: best (σ) | 0.6225 (0.19) | 0.8338 (0.19) | 0.5587 (0.19) | 0.8338 (0.19) |
| D1 cut, M_b 33, Lm 45: best (σ) | 6.086 (0.19) | 8.152 (0.19) | 5.462 (0.19) | 8.152 (0.19) |
| D2 √(CR), ν₁ 91 | 0.1621 [0.1621] | 0.163 [0.163] | 0.2168 [0.216] | 0.2187 [0.2178] |
| D2 √(CR), ν₁ 147 | 0.06863 [0.06863] | 0.06883 [0.06883] | 0.09691 [0.09655] | 0.09736 [0.09699] |
| K Z̃₂, S → 0 | 6279 [6194] | 6105 [6046] | 6901 [6794] | 6105 [6046] |
| K Z̃₂, S 0.01 | 2.537e+04 [2.503e+04] | 2.474e+04 [2.45e+04] | 2.786e+04 [2.743e+04] | 2.474e+04 [2.45e+04] |

## 5. What is trusted

- The lemmas of the two notes (*proved* by hand, reviewed in
  [A_far_weighted_lemmas_review.md](A_far_weighted_lemmas_review.md)); the code implements the formulas as written. α at
  p = j uses odd harmonics for the near bound.
- python-flint 0.9.0 / FLINT 3.6.0, numpy's matrix products and `np.exp` (error bounds above); float64 sums of
  non-negative terms with relative margin 1e-9 (n ≤ 4·10⁶: error < 5e-10), the weights X^p e^{SG|μ|} likewise.
- The center as exact dyadic numbers rescaled by (r/ρ)^p in balls (r = 1/25, ρ the stored float), e = 1/98 exactly (the
  stored e is the float of it), ω the stored float. The unpacking of the state vector is rewritten here (conv.py's
  layout: odd μ > 0 as (re, im) pairs per power, then ω); the arrays rebuilt from the file are compared with the fields'
  input by `verify` (exit 0); the sha256 of the files and of the code are in every JSON.

## 6. What is not covered

- Not done: the weight (Jp 20, Jm 90); σ > 0.19 (q 0.715 at SG 0.2; float64 scans to 0.5); the block, Lemma E, Y₀.
- `check` does not see an error in the remainders of products, of shifts and of D2's κ′ terms: two planted ones pass it.
  `boxref` and `d2box` of [far_weighted_cert_review.py](../solver/inner_conv/far_weighted_cert_review.py) reject both.
- Discrepancies: certified Lemma C, M_s and T equal float64's on the same grid to 1e-8, except at σ ≥ 0.15, where
  float64 is above by up to 1.4e-6: its fields carry round-off (|Δ|₁ e^{σ|μ|} = 8e-6 for Z at σ 0.19, `explain`). `all`
  exits 1 on those rows: its threshold (certified below float64 by more than 1e-9) was not loosened.
