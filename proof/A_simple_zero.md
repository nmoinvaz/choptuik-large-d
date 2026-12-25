# A_simple_zero: the jump's fast part at u₁ has a nonsingular Jacobian at every M that closes (#360, P3 and P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict

Let M be odd, and suppose one of the programs of [A_all_truncation.md](A_all_truncation.md) or
[A_cut_second.md](A_cut_second.md) closes at M, with zero x* = (Y, ω) and data a*. *Conditional* on Braaksma's theorem
(H1 of [A_stokes_link.md](A_stokes_link.md) section 1.4) for the M-harmonic system and for its doubled system (section
2), and on the program's system being the model of [A_lemmas_M.md](A_lemmas_M.md) section 1 (*proved*: A_all_truncation
section 2, reviewed in [A_all_truncation_review.md](A_all_truncation_review.md), point 1; Lemma M of
[A_cut_second.md](A_cut_second.md), reviewed in [A_cut_second_review.md](A_cut_second_review.md), section 1). The note
proves a statement about S(a) := f(u₁; a), the fast part of the jump at one point (section 1), not about the
multipliers, the coefficients of the first exponential: that the multipliers vanish at a zero of S needs Levinson's
theorem (A_stokes_link_review, finding 2).

| claim | status |
|---|---|
| S(a*) = 0, and the real (M + 1) × (M + 1) Jacobian DS(a*) is nonsingular (sections 1 to 5) | *proved*, given H1 and the closing inequality at that M |
| DS(a*) is singular exactly when the program's DF(x*) has a kernel (section 6) | *proved*, given H1 |
| a* is an isolated zero of S, modulo the phase (section 7) | *proved*, given H1 and the closing inequality |
| a radius on which it is the only zero | not proved |

The proposed proof holds with one change at step 4: it needs neither a radius of y* larger than ρ nor a finite norm at
ρ. The kernel vector is taken at a radius ρ′ a little below ρ, where the program's operator is still injective.

**Which M.** The review of this note ([A_simple_zero_review.md](A_simple_zero_review.md), finding 9) lists the cases:

| M | program | status | covered |
|---|---|---|---|
| 1, 3, 5, 7 | Theorem A(M) boxes ([A_lemmas_M.md](A_lemmas_M.md) §4.2) | *certified* | without H1 |
| odd ≥ 261 | Theorem T (A_all_truncation) | *certified*, reviewed ([A_all_truncation_review.md](A_all_truncation_review.md)) | yes, given H1 |
| odd 135 to 259 | Theorem T′ (A_all_truncation2) | *certified*, reviewed ([A_all_truncation2_review.md](A_all_truncation2_review.md)) | yes, given H1 |
| 1 to 39, 45, 61, 101, 199, 259 | first program, §9.2 runs, one run each, `data/trunc_cut.csv` | *closes*; M = 1 to 13 run again by the review ([A_all_truncation_review2.md](A_all_truncation_review2.md)), the other rows not rerun; `--chain` at M = 3, 5, 7 (§9.3) reviewed ([A_all_truncation_chain_review.md](A_all_truncation_chain_review.md)) | at those M, given H1 |
| odd 1 to 25 | second program (A_cut_second), *closes* | reviewed: every column of `data/nk_cut_second.csv` rebuilt ([A_cut_second_review.md](A_cut_second_review.md); its §12 not reviewed) | at those M, given H1 |
| odd 41, 43, 47 to 59, 63 to 99, 103 to 133 | none | | **no** (44 values; the review counted 45 before the run at M = 39 was added) |

## 1. The data and S: two counts of M + 1 (*proved*)

F = A sin θ + Σ_(ν=3,5,…,M) (B_ν sin νθ + C_ν cos νθ), so F_(−μ) = conj F_μ. The odd harmonics 1 to M give M + 1 real
numbers, and ω is one more. A shift θ → θ + τ sends F_μ → e^(iμτ)F_μ and commutes with the system. The phase condition
C_1 = 0 removes it; it is transverse since A ≠ 0 at these zeros. So

```math
a = (A, \omega, B_3, C_3, \dots, B_M, C_M) \in \mathbb R^{M+1},
```

and Y_(0,±1) = ∓iA, Y_(0,±ν) = C_ν ∓ iB_ν are affine in a.

Z⁺(u; a) and Z⁻ are the lateral sums of the formal series Ẑ(a) of A_stokes_link §1.1, and Δ = Z⁺ − Z⁻. For real a, Z⁻
is the reflection σ of Z⁺ (μ → −μ with conjugation), so σΔ = −Δ on u > 0. In the basis of A_stokes_link §1.3, Δ = (x,
f): x = the P and C components, f = V + (coupling)·C, harmonics odd |μ| ≤ M. Then f_(−μ) = −conj f_μ, which is M + 1
real numbers. Put

```math
S(a) := f(u_1; a)\quad\text{at one small fixed } u_1 > 0.
```

**Which reading of S.** D1 (Δ ≡ 0) gives S = 0. The results below hold for every S(a) = 𝔐(a)f(u1; a) with 𝔐(a)
invertible and continuous at a*, because S(a*) = 0 gives DS(a*) = 𝔐(a*)Df(a*). That covers the jumps at a point (Theorem
A's J_D, where 𝔐 is known to be invertible: M ≤ 7, lemma 6a) and coefficients against a basis of fast solutions
holomorphic in a (Lemma B4.P step 8). D2 is a property, not a function. D3 has the same zeros (A_stokes_link §3.2). Its
limit c(a) is not shown here to be differentiable in a: that needs the limit to be uniform in a. For the linearized jump
g below, D3's coefficient exists and solution ↦ coefficient is a bijection (Levinson, A_stokes_link §1.2), so a′ ↦
(coefficient of g) is injective. Section 8 reads that map from late coefficients, through a large-order relation that is
not proved here.

## 2. The derivative of the sums (*proved*, given H1)

Fix a direction a′ and put Ŵ = D_(a′)Ẑ, taken coefficient by coefficient (each Z_j is rational in a). Then (Ẑ, Ŵ) is
a formal solution of the doubled system

```math
u^2 Z' = H(u, Z; \omega), \qquad u^2 W' = H_Z(u, Z; \omega)\,W + H_\omega(u, Z; \omega)\,\omega' .
```

It is polynomial. Its leading matrix at u = 0 has zero rows for P, C and their variations, since the P and C rows of H
are O(u) for every Z. In the V rows, the coefficient of V is ½I + [(C − 1)·] + ½[(C − 1)[(C − 1)·]], which is ½I at
C(0) = 1. Its derivative along Ŵ carries δC(0) = 0, as C(0) = 1 for every a. So δV in the doubled V rows has the
block ½I, and V does not enter them. The coupling B = ∂_Z(H_Z W) has non-zero rows only in the V rows (the P and C rows
of H are O(u) for every Z), and its entries there multiply slow columns only. So B maps into the fast block and vanishes
on it, the leading matrix is block triangular with a ½I block over a zero block, and A₀(A₀ − ½) = 0 gives that it is
diagonalizable with eigenvalues 0 and ½. H1 applies with the
same sectors and the one singular direction arg u = 0 (*checked* numerically at random data by
`simple_zero_check.py`). It gives sums
(Z^±, W^±) with Ŵ as Gevrey-1 expansion of W^±, and Z^± are the sums of Ẑ as before.

S needs W^± = ∂_(a′)Z^±. [B3_borel.md](B3_borel.md) §7.2, Lemma B4.P (*proved*, given H1): Z^±(u; a) is holomorphic in
a near a*, and on the ray arg u = ±3π/4, |u| ≤ r, |Z^± − Ẑ_N| ≤ C_N|u|^N uniformly on a ball of a (step 4 of its
proof). By Cauchy's
estimate on that ball, ∂_(a′)Z^± − Ŵ_N = O(|u|^N) on the ray. So e = ∂_(a′)Z^± − W^± solves u²e′ = H_Z(u, Z^±)e there
and is O(|u|^N) for every N.

**Lemma U** (*proved*). On a ray u = te^(iθ), π/2 < |θ| < π, let e = (x, f) solve u²e′ = (A₀ + uR)e with every block of
R bounded by K, A₀ = diag(0, ½I). If |e| = O(t^N) with N > 2K, then e = 0.

*Proof.* Along the ray dx/dt = (Re)_x / t and df/dt = e^(−iθ)f/(2t²) + (Re)_f / t. The slow part is the integral from 0
of the first. In f(t) = ∫₀ᵗ exp(e^(−iθ)(1/s − 1/t)/2)(Re)_f ds/s the kernel has modulus at most 1, as cos θ < 0, and
the term at 0 vanishes. So n(t) = |x| + |f| ≤ 2K∫₀ᵗ n(s)ds/s. If n ≤ Ct^N, then n ≤ (2K/N)Ct^N, and so C = 0. ∎

So ∂_(a′)Z^± = W^± on the ray, hence on the whole sector by the equation. S is real-analytic near a*, and

```math
\partial_{a'}\Delta(u; a^*) = g := W^+ - W^- .
```

## 3. A kernel direction of DS makes g vanish (*proved*, given H1)

The closing program gives a solution y* analytic in |u| < ρ with data a*
([A_all_truncation.md](A_all_truncation.md) Lemma 0, [A_cut_second.md](A_cut_second.md) Lemma M). By A_stokes_link
Theorem 1, Z⁺ = Z⁻ = y* at a*. So S(a*) = 0, and in g the terms H_ω ω′ cancel:

```math
u^2 g' = H_Z(u, y^*)\,g = (A_0 + uR(u))\,g, \qquad \lVert R\rVert \le K \text{ near } 0 .
```

g is O(u^N) on (0, u1] for every N, because W⁺ and W⁻ have the same expansion Ŵ. Since Δ = 0 at a*, the derivative of
the change of basis drops out: DS(a*)a′ is the fast part of g(u1). Suppose it is 0 and g ≢ 0. Lemma C (A_stokes_link
§3.2, the linear lemma) applies to g, and its proof shows |x| ≤ 16Ku|f| on (0, u1], u1 ≤ 1/(16K). So f(u1) = 0 forces
g(u1) = 0, hence g ≡ 0. Contradiction: **DS(a*)a′ = 0 implies W⁺ = W⁻.**

u1 is chosen at a*, below 1/(16K), ρ and the radius of the sectors. K is of order Mω (A_stokes_link §3.2), so u1
shrinks with M. That is allowed: M is fixed.

## 4. Then the linearized series converges and lies in a kernel (*proved*, given H1)

W⁺ = W⁻ and Z⁺ = Z⁻. The proof of A_stokes_link Theorem 2 (glue the two sums, remove the monodromy by Watson's lemma,
then the singularity) uses only H1 for the two sums, so it applies to the doubled system: Ŵ converges near 0. Its sum h
solves u²h′ = H_Z(u, y*)h + H_ω(u, y*)ω′, whose coefficients are analytic in |u| < ρ with the one singular point u = 0.
So h, analytic near 0, is analytic in |u| < ρ.

The derivative of the program's map is injective at ρ: each program closes with ‖I − A†DF(x*)‖ \lt 1 (its Z plus the
second-derivative term, A_all.md Lemma 2; A_cut_second §3), A† its approximate inverse acting on the scaled
coefficients Y_(j,μ)ρ^j.

**Lemma R** (*proved*). Let DF_ρ′ be the derivative at x* in the coefficients scaled by ρ′, with A† of the scaled space
(below). Then ‖I −
A†DF_ρ′(x*)‖ \lt 1 for every ρ′ ≤ ρ close to ρ, so DF_ρ′(x*) is injective.

*Proof.* The coefficients of x* scaled by ρ′ tend in ℓ¹ to those scaled by ρ as ρ′ → ρ from below (dominated
convergence). A† is a finite block plus a diagonal tail. On the ρ′-scaled space the tail is the same matrix and the
finite block is conjugated by diag((ρ′/ρ)^j), which tends to the identity. DF_ρ′ is composed of the divisions by 2j + 1
+ iμω (no ρ), the shift B (a factor 1/ρ′), the integral (a factor ρ′), the cuts, and products with those coefficients;
‖fg‖ ≤ ‖f‖‖g‖. In the first program c_M is a series in Y² that converges uniformly (A_all_truncation Lemma E). So DF_ρ′
→ DF_ρ in operator norm, and ‖I − A†DF_ρ′(x*)‖ \lt 1 for ρ′ close to ρ, in the program's own norm. ∎

The inequality is the one at the zero: Z + Cr < 1 of Theorem T and of the second program (κ < 1); in Theorem T′ it is
Z_M + C_M r_M < 1, which is 0.9045 + 2.3×10⁻⁵ at M = 135 (A_all_truncation2_review.md, point 1). For the second program
k also has the component δc (section 5).

So h need not have a finite norm at ρ: as a function analytic in |u| < ρ it has one at every ρ′ \lt ρ.

## 5. Conclusion (*proved*, given H1 and the closing inequality)

Let k = (δY, ω′), δY the Y-series of h (for the second program, (δY, δc, ω′)). For every a the formal series Y(a) with
ω(a) satisfies F(Y(a), ω(a)) = 0 coefficient by coefficient, the phase row included, since a lies in the slice C_1 = 0
(Lemma 0; Lemma M). Differentiating in a along a′ gives DF(x*)k = 0 coefficient by coefficient, where k lies in the
slice because its phase row is part of DF. k has finite norm at
ρ′, so by Lemma R k = 0. Then ω′ = 0 and δY_0 = 0, which is a′ = 0.

So DS(a*)a′ = 0 implies a′ = 0. S maps a neighbourhood in ℝ^(M+1) to ℝ^(M+1): **DS(a*) is nonsingular.** ∎

## 6. The converse (*proved*, given H1)

Let x* be any zero of the program's system with a convergent series, certificate or not, and k ≠ 0 of finite norm at
some ρ′ with DF(x*)k = 0. F and DF(x*) commute with the reflection, so k can be taken real. Its rows give δY_(j+1) from
the lower orders, ω′ and δY_0, so a′ = (δY_0, ω′) is not 0, and the phase row puts a′ in the slice. The series k is
D_(a′)Ŷ and converges; so Ŵ converges, W⁺ = W⁻ is its sum (A_stokes_link Theorem 1 for the doubled system), g = 0 and
DS(a*)a′ = 0. With sections 3 to 5: **DS(a*) is singular exactly when DF(x*) has a kernel.**

## 7. Isolation (*proved*, given H1 and the closing inequality)

S is real-analytic near a*, S(a*) = 0 and DS(a*) is injective, so |S(a)| ≥ (σ/2)|a − a*| near a*, σ the smallest
singular value. Every a near a* with y⁺ ≡ y⁻ has S(a) = 0. So a* is the only such point of some neighbourhood in the
slice; near a* every solution can be shifted into the slice (A ≠ 0). D2 and D3 have the same zeros as D1.

**No size.** A radius needs a number below σ and a bound on D²S over a ball. The argument gets injectivity by
contradiction and gives neither: κ \lt 1 bounds the inverse of the series equations, and no explicit bound links them to
the jump, whose constants in H1 are not explicit. Theorem A(M ≤ 7) gets its box by computing the jump.

**Not claimed.** One zero per M, not all zeros of S. Nothing uniform in M, and nothing at M = ∞, where H1 has no
counterpart. A_all_truncation §11 (b) lists simplicity of these zeros as not following for M > 7; it follows here,
given H1.

## 8. Checks (*numerical evidence*; `simple_zero_check.py`, M = 1 and 3)

The script is [simple_zero_check.py](../solver/inner_conv/simple_zero_check.py), its numbers are in
`solver/inner_conv/data/simple_zero.csv`. The data here are (A, ω/ω∞, B₃, C₃), at the zero to 600 bits, series to j =
200. The linearized recurrence is written in the model's variables P, Q, C and compared with the tangent columns of
`conv_mp.py`. L is the (M + 1) × (M + 1) matrix of leading late coefficients of the linearized series.

| criterion | M = 1 | M = 3 |
|---|---|---|
| leading matrix of section 2 at random data, max of A₀(A₀ − ½) | 1.1×10⁻⁷¹ | 3.4×10⁻⁷¹ |
| recurrence against `conv_mp.py`'s columns, relative | 8.1×10⁻¹⁷⁸ | 6.1×10⁻¹⁷⁹ |
| L, smallest singular value (rows and columns scaled to 1) | 0.62 | 0.72 |
| L, two fit windows, relative | 6.0×10⁻¹⁸ | 6.9×10⁻¹⁰ |
| L from the other harmonics against the eigenvector's ratios | 6.3×10⁻¹⁹ | 9.9×10⁻¹⁰ |
| L against a central difference of the value series, step 10⁻²⁰ | 7.8×10⁻³⁸ | 2.2×10⁻³⁴ |
| planted: the θ-shift column over L | 5.7×10⁻¹⁰¹ | 9.2×10⁻⁶¹ |
| jump at ξ = 0.2: Newton step it implies at the zero | 8.7×10⁻¹¹ | 1.7×10⁻¹¹ |
| jump at ξ = 0.2: ‖J⁻¹δJ‖, δJ between steps h and 2h | 3.0×10⁻⁵ | 5.1×10⁻⁴ |

L is nonsingular at both. That L stands for DS rests on the large-order relation between late coefficients and the first
exponential, which is used here and not proved, and is not used in sections 1 to 7. The lateral jump J, in double
precision and with no late coefficient, is nonsingular at both beyond its difference error.

**Against the certified box (M = 3).** At ξ = 0.3 the difference quotient of J agrees with the box's Jacobian in the
same variables to 2.2×10⁻⁶ of each column; the box's own radius is 3.6×10⁻⁶. That does not check the determinant: the
jump lies inside the box's own radius. The certified matrix is ill-conditioned there (smallest scaled singular value
3.0×10⁻⁷), and ‖J_box⁻¹(J − J_box)‖ is 8.7, inside the box's radius, so no raw-norm Neumann bound exists even for the
certified enclosure (Krawczyk preconditions). Its nonsingularity rests on the box's Krawczyk test. No change of
variables from L to J is computed here (it needs the fast solutions at ξ), so L and J are not compared by ratios or by
sign.

**Controls,** each exit 1: `--mutate=leading` (C(0) varies) fails the first row; `sign` (one sign in the linearized
recurrence) the second, sixth and seventh; `moved` (A × 1.001) the fit windows, harmonics, planted column, Newton step
and box comparison; `column` (two box columns exchanged) the box comparison; `deep` (J at ξ = 0.13, below the noise)
both jump rows.

The review's own check (`simple_zero_review_check.py`, finding 2) runs the leading-matrix test at M = 1, 3, 5, 7, 9, 11,
15 and 21: 1.1×10⁻⁷¹ to 3.0×10⁻⁶⁹ against a limit of 10⁻³⁰. The matrix does not depend on V(0) or dV(0), so the test
checks only the constraint C(0) = 1, dC(0) = 0.

**Two cautions.** `lateral_np.jump` with its default r1 = 0.3 turns to the real axis at |ξ| = 0.3. At the M = 3 zero it
returns J₁ of order 10³ instead of 0, so the script turns at 0.2, as `certify_M.py` does. And the first criterion on J,
a scaled singular value above 0.01, fired at M = 3; the certified matrix fails it too, so it measured conditioning. It
was replaced by ‖J⁻¹δJ‖ \lt 0.1, chosen after the numbers were seen. The script keeps that criterion. It does not test
the claim by itself: the step ratio ‖J(4h) − J(2h)‖/‖J(2h) − J(h)‖ is 0.41 at M = 1 and 0.81 at M = 3, where truncation
error would give 4, so the differences are the integrator's noise, and a noise error bounds nothing. The check is
*numerical evidence* that J is nonsingular to that noise. A Neumann argument needs ‖J⁻¹E‖ \lt 1 with E a bound on J's
error; the review's criterion, ‖J⁻¹E‖ \lt 1/2 with E the larger of the two differences, gives 4.7×10⁻⁵ (M = 1) and 0.096
(M = 3) (A_simple_zero_review.md, finding 6; not in the script, which has no control that fails on it). The jump rows of
the table do not reproduce digit for digit on a rerun (the Newton step at M = 1: 2.3×10⁻¹⁰ against 8.7×10⁻¹¹): quote
them to their order only.
