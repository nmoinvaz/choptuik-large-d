# A_all_modes_energy: the energy estimate behind hypothesis (HF) (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Reviewed in
[A_all_modes_energy_review.md](A_all_modes_energy_review.md), whose repairs are made here. Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_energy_check.py`, table `data/mode_energy.csv`. Notation of
[A_all_modes_smooth.md](A_all_modes_smooth.md) (smooth) and [A_all_modes_box.md](A_all_modes_box.md): n = D − 2, e =
1/n, u = e x², X = 1.6, T = π/ω, m = 1.5376 ≥ sup|c|.

**Verdict.** (HF) holds for C^∞ modes at every real D ≥ 10026/13 = 771.23… (Theorem E, section 7). The method is that of
Merle, Raphaël, Rodnianski and Szeftel and of Buckmaster, Cao-Labora and Gómez-Serrano (L25 of notes/LIT_REVIEW.md):
damp the high derivatives in self-similar variables, keep a compact remainder. What differs here is that the profile
depends on τ, so M is a one-period map and the estimate is made for the evolution family. No claim of novelty; their
proofs were not reread, only their abstracts (L25).
- **Proved (by hand, with the sympy checks):** the system is symmetric hyperbolic in (Π, Ψ) with no singular term
  (section 1); the commutator calculus is exact (Lemma 1); the level-k energy rate is β_k = (n+1)/2 − (k+1) + (k+½) m_x
  + C_nl, with the good flux sign at X (section 3); max|c_x| ≤ 0.1647 for every D ≥ 10026/13 (section 6); the
  Lasota–Yorke step (section 5).
- **Four places where a shorter argument fails.** (1) The scaling term gives −(k+1), not −k: the equation has the
  damping +Π. (2) The speed's derivative costs (k+½) m_x in the Π, Ψ form: k+1 from the commutators, −½ back from the
  integration by parts. (3) The integral operator H is bounded on every level, the operator I is not bounded on level 0
  (section 4): the lower-order terms need a pointwise lemma, which holds once k > (n−1)/2. (4) The norm must hold every
  level up to k, not only k and 0 (section 5).
- **Not given as a number:** k1(D) in closed form. The recipe is in section 6; `data/mode_energy.csv` has k1 = 623 at D
  = 1113.11 and 1060 at D = 2002 (the sharp 1004 of smooth is not reached; any k works). C_nl ≤ 0.653 is *certified* on
  the whole range (section 10 of the review), and that it does not depend on k is *proved*. The table's smaller values
  use the nodes' norms, certified at 190 nodes and not between them (*numerical evidence*).
- **From the review** (its section 9): the density of polynomials in the space, C^k ⊂ F_k, the inverse of 1 − HR₁ on
  every level, and the inputs of Theorem A of smooth. They hold down to D = 10026/13.
- **Not covered** (section 7): D = ∞, non-spherical modes, completeness of the modes.

## 1. The system (step 1)
Put Π = Y and Ψ = e x Z. The equations of smooth section 1 become, for real n (*checked symbolically*, `forms`):

  Π_τ + xΠ_x + Π = x⁻ⁿ(xⁿ cΨ)_x,  Ψ_τ + xΨ_x + Ψ = (cΠ)_x.

With d = d/dx on Π and d* = −(d/dx + n/x) on Ψ this is Π_τ = −(x∂x+1)Π − d*(cΨ), Ψ_τ = −(x∂x+1)Ψ + d(cΠ). It is the wave
equation in N = n + 1 space dimensions (Π a scalar, Ψ the radial component of ∇φ), and the terms c/(2ex) of smooth
section 1 are the divergence. The pair (Π, Ψ) on [0, X] is R = Π − Ψ on [−X, X]: Π is the even part, Ψ minus the odd
part. Π is even and Ψ odd, so Π is a function of x² and Ψ is x times one. The inner product is ∫ ⋅ xⁿ dx on [0, X]; Π
(type S) and Ψ (type V) are in L² of it. ∫(dA)B xⁿ = [AB xⁿ]_X + ∫A (d*B) xⁿ for every real n > 0.

The perturbed constraints (A_all.md 1, A_all_modes_box.md 1, with δP = Π hΠ + Ψ hΨ, since e u Z² = Ψ²): the perturbation
of c is hc = c·I(hE), I f = e∫₀ˣ y f dy, and hE solves (1 + e₁(2T+2)) hE = (1+e₁uE)(Π hΠ + Ψ hΨ) + R₁ hE, R₁ = e₁u(P −
2E). Then hE = (1 − H R₁)⁻¹ H S₁, S₁ = (1+e₁uE)(Π hΠ + Ψ hΨ), and H divides u^j by (1 + e₁(2j+2)): **H f = (n−1)∫₀¹ tⁿ
f(tx) dt**. The perturbed system has −d*(c hΨ + hc Ψ_b) and d(c hΠ + hc Π_b) in place of −d*(cΨ) and d(cΠ). hc carries
no derivative of the perturbation: (hc)_x = c_x I hE + c e x hE.

## 2. The calculus (Lemma 1, *proved*)
P_k is the alternating product of k factors d, d* ending (first applied) with d on type S and d* on type V. A multiplier
is a(x) = A(x²) (even) or x A(x²) (odd), A analytic on [0, X²]. For every real n, directly from the definitions: d(ag) =
a dg + a′g (a even), d*(ag) = a d*g − a′g (a even), d(ag) = −a d*g + (a′ − n a/x) g, d*(ag) = −a dg − (a′ + n a/x) g (a
odd). The new multipliers a′, a′ − n a/x, a′ + n a/x are again even or odd analytic: **no singular term appears, and no
Hardy inequality is needed.** By induction on k:

  P_k(a f) = Σ_{i≤k} a_{k,i} P_i f, a_{k,i} analytic multipliers, a_{k,k} = a, a_{k,k−1} = (−1)^{k−1} k a′ (type S;
  (−1)^k k a′ on V).

The recursion is a_{k,k−1} = −a_{k−1,k−2} + (±)a′, and the sign pattern gives the formula. `closure` checks it with n
symbolic for k ≤ 4, both types, an odd multiplier, and the absence of a pole at x = 0 (--mutate=odd, a multiplier with
an x term: exit 1). Also exactly: P_k(x∂x f) = x∂x P_k f + k P_k f, since [d, x∂x] = d and [d*, x∂x] = d* (`forms`).

## 3. The level-k estimate (step 3, *proved*)
Let Π_k = P_kΠ, Ψ_k = P_kΨ. Lemma 1 applied to −d*(cΨ) and d(cΠ), and `closure`, give for k even (Π_k type S; swap d, d*
for k odd; δ is the operator that maps the type of Ψ_k to that of Π_k, δ† its adjoint):

  (∂_τ + x∂x + k + 1)Π_k = −c δΨ_k + (−1)^k (k+1) c_x Ψ_k + N_k^Π + L_k^Π,
  (∂_τ + x∂x + k + 1)Ψ_k = +c δ†Π_k + (−1)^k (k+1) c_x Π_k + N_k^Ψ + L_k^Ψ.

N_k are the terms of hE and hc at level k (section 4). L_k are Σ_{i≤k−1} (analytic multiplier) × P_iΠ, P_iΨ, with bounds
that depend on k, n and the derivatives of c, Π_b, Ψ_b, which are analytic for |u| < ρ = 41/1024, X² e ≤ 3.33×10⁻³.
Multiply by (Π_k, Ψ_k) xⁿ and integrate over [0, X]. The principal pair gives (`forms`) ±[c Π_kΨ_k xⁿ]_X ∓ ∫c_x Π_kΨ_k
xⁿ, the transport gives −½X^{n+1}(Π_k² + Ψ_k²) + ((n+1)/2)|Λ_k|², and the coupling terms give 2(−1)^k(k+1)∫c_xΠ_kΨ_k.
So, with
|Λ_k|² = ‖Π_k‖² + ‖Ψ_k‖² and m_x = sup|c_x|:

  ½ d/dτ |Λ_k|² ≤ [(n+1)/2 − (k+1) + (k+½) m_x] |Λ_k|² + B_k + (N and L terms),
  B_k = −½X^{n+1}(Π_k² + Ψ_k²)(X) + (−1)^k Xⁿ c Π_kΨ_k (X) ≤ 0 because X ≥ |c(X, τ)|.

The flux has the good sign because the matrix [[X, ∓c], [∓c, X]] has eigenvalues X ± c > 0; both speeds X ± c are
outward. The coefficient 2k+1 on ∫c_xΠ_kΨ_k is the 1D one: the packets of `rate` come within 0.2 of the bound at k = 1
(the review's within 0.12 to 0.18 at k = 1 and 0.30 to 0.38 at k = 2).

`rate` (exact rational arithmetic, n = 5; n = 6 by hand gives the same pattern; planted c = 1.1 + 0.1x² − 0.025x⁴ < X =
1.5, max|c_x| = 0.1089, k ≤ 8): the top-order rate of polynomial wave packets of degree up to 72 is at most β_k, 2.0397
against 2.0544 at k = 0, 1.1035 against 1.1633 at k = 1. Exit 1 for `--mutate=dim` (n + 1 in d*), `sign` (the scaling
term), `smallX` (X = 1.1 < max c) and `smallk`.

## 4. The constraints (step 4)
**H is bounded on every level with a constant that falls with k.** d and d* are homogeneous under dilation, so exactly
P_k(Hf) = (n−1)∫tⁿ⁺ᵏ (P_kf)(tx) dt, and with ‖f(t·)‖ = t^{−(n+1)/2}‖f‖ at most (Minkowski), ‖P_k H f‖ ≤ (n−1)/((n+1)/2 +
k) ‖P_kf‖ ≤ 2(n−1)/(n+1) ‖P_kf‖ < 1 for k ≥ (n+1)/2. R₁ is a multiplier with sup|R₁| ≤ 6.7×10⁻⁴
([review](A_all_modes_energy_review.md) section 10), so the top order of (1 − HR₁)⁻¹ is at most 1/(1 − q_k·6.7×10⁻⁴).

**The derivative in the Y equation falls on hc once** and gives c e x hE; nothing of order 1 is left. Since d(I f) =
e x f, level l ≥ 1 of I hE is level l − 1 of e x hE. So the top-order terms of N_k are c e x Ψ_b P_khE and
(−1)^k c e x Π_b P_khE, bounded with a₁ = sup|c e x Ψ_b| and a₂ = sup|c e x Π_b|, the terms with c_xΨ_b, d*Ψ_b and the
like are of level k − 1, and ‖P_khE‖ ≤ q_k (b₁‖Π_k‖ + b₂‖Ψ_k‖)/(1 − q_k sup|R₁|), q_k =
(n−1)/((n+1)/2+k), b₁ = sup|Y₁|, b₂ = sup|Ψ₁|. So the contribution to the rate is at most C_nl = q_k |a||b|/(1 − q_k
sup|R₁|), finite and independent of k (*proved*; its value 0.20 at D = 2002 and 0.37 at D = 1113.11 is from the nodes'
norms, *numerical evidence*).

**I needs a high level.** It is not bounded on level 0 of L²(xⁿdx): I f = e∫₀ˣ y f dy diverges for f ~ x^{−a}, a ≥ 2,
and such f are in L²(xⁿ) when n > 3. On the levels l ≥ 1 it gains one: P_l(I f) = P_{l−1}(e x f). The lower-order terms
L_k hold I hE itself, so they need the pointwise **Lemma P** (*proved*): if P_iW ∈ L² for i ≤ j then for l < j,
|P_lW(y)| ≤ C y^{−(n+1)/2+(j−l)}‖W‖_(j) (up to a logarithm at one exponent). *Proof.* For type V, g(x) = −x⁻ⁿ∫₀ˣ yⁿ(d*g)
dy gives |g| ≤ x^{−(n−1)/2}‖d*g‖/√(n+1); for type S, f(x) = f(X) − ∫ₓ^X df, with f(X) from the trace on [X/2, X]. Each
step up one level gains one power of x. ∎ With it the integral converges once j = k − 1 > (n−3)/2, which holds at k1. So
k must exceed (n−1)/2 for hc, and this is not an extra condition. Then every level l ≤ k − 1 of the right side is
bounded by ‖W‖_(k−1), and level k by ‖W‖_(k).

## 5. The essential radius (step 5)
**The space.** F_k = the pairs with P_iΠ, P_iΨ ∈ L²(xⁿdx) for i ≤ k, ‖W‖_(k)² = Σ_{i≤k}|Λ_iW|². (Only levels k and 0 do
not control the lower-order terms; all levels do.) The inclusion F_k → F_{k−1} is compact: on [δ, X] by Rellich, and
near 0 by ‖g/x‖ ≤ n^{−1/2}‖d*g‖ for type V (from ‖d*g‖² = ‖g′‖² + n‖g/x‖² + nX^{n−1}g(X)²) and the same Hardy inequality
for f − f(X) of type S, which makes ∫₀^δ small uniformly. The analytic space E of smooth restricts into F_k,
continuously (Cauchy), injectively and densely (review, O1).

**The estimate.** For W ∈ E the solution U(t, s)W of smooth section 1 is analytic (Theorem A of smooth) and the identity
of section 3 applies. Take k ≥ k1, so that Lemma P holds with j = k − 1. The levels i ≤ k − 1 cannot be closed one by
one, since the non-local terms of a low level need Lemma P's high ones. Summed over i ≤ k − 1 they give d/dτ ‖W‖²_(k−1)
≤ 2C‖W‖²_(k−1), uniformly in τ, so Gronwall gives ‖U(t, s)W‖_(k−1) ≤ C′‖W‖_(k−1). Level k obeys d/dτ |W|_k² ≤ 2β_k
|W|_k² + 2K″ |W|_k ‖W‖_(k−1). Gronwall once more gives, for M = −U(T, 0),

  ‖MW‖_(k) ≤ a ‖W‖_(k) + K ‖W‖_(k−1), a = e^{Tβ_k}, K finite.

(The top-level term of ‖MW‖_(k) is |MW|_k ≤ e^{Tβ_k}|W|_k + K′‖W‖_(k−1); the lower levels of MW go into K.) The estimate
extends by density to F_k, so M_F is bounded and commutes with j. **Measure of noncompactness.** Cover a bounded set B ⊂
F_k by finitely many sets of F_k-diameter at most χ(B) + δ, split each into pieces of F_{k−1}-diameter at most ε
(compact inclusion), and apply the estimate: χ(M B) ≤ aχ(B), so χ(M^p B) ≤ a^p χ(B). Nussbaum's formula (Duke Math. J.
37 (1970) 473–478) is r_ess(M_F) = lim γ(M_F^p)^{1/p} for the measure γ by balls. Since γ ≤ χ ≤ 2γ, the limit is at most
a. Outside the disc of radius r_ess the spectrum is isolated eigenvalues of finite algebraic multiplicity, which is what
Lemma B of smooth needs. This is Hennion's form of the Lasota–Yorke theorem (Proc. AMS 118 (1993) 627–634) with j = 1.
(Neither text was available; the statements are read in papers that quote them.) a < e^{−0.1T} iff β_k < −0.1, that is
**k > ((n−1)/2 + C0 + 0.1)/(1 − m_x), C0 = ½ m_x + C_nl** (no k in C0).

## 6. The number (step 6, *certified*)
c = exp(g), g = ½∫₀ᵘ E, g(0) = 0, and E = 2g_u. A_finite_D.md 6 gives |c| ≤ m on |u| < ρ for every real θ and all D in
the boxes of data/cone_range.csv, so Re g ≤ ln m = A on the disc. Then h = g/(2A − g) maps it into the unit disc with
h(0) = 0, and Schwarz–Pick with g′ = 2A h′/(1+h)² give, for |u| ≤ s < ρ,

  sup|E| ≤ 4Aρ³ / ((ρ² − s²)(ρ − s)²), and m_x = sup_{x ≤ X}|c_x| ≤ e X m sup|E| (c_x = e x c E, s = e X²).

`number` evaluates this with python-flint (200 bits, upper ends) at m = 1.5376, which is at least m_upper of boxes 1 and
2 (1.53756712116 and 1.53589678953). It uses no float64 state, and the bound on E agrees with the nodes' norm of E
(55.6).

| D | n | max\|c_x\| ≤ | sup\|E\| ≤ | 1 − m_x ≥ | C_nl (nodes) | k1 (C0, nodes) |
|---|---|---|---|---|---|---|
| 771.23 (= 10026/13) | 769.23 | 0.16465 | 51.48 | 0.8353 | 0.53 | 461 |
| 1113.11 (= 10018/9) | 1111.11 | 0.10750 | 48.55 | 0.8925 | 0.37 | 623 |
| 2002 | 2000 | 0.05648 | 45.91 | 0.9435 | 0.20 | 1060 |
| 10⁴ | 9998 | 0.01071 | 43.54 | 0.9893 | 0.04 | 5053 |

For D ≥ 2002: m_x ≤ 0.05648 (box 1). For D ≥ 10026/13, the end of box 2: m_x ≤ 0.1647, since the bound grows with e. So
1 − m_x ≥ 0.8353 on the whole range, k1(D) ≤ ((n−1)/2 + C0 + 0.1)/0.8353 + 1, and k1 > (n+3)/2 as section 4 needs.
`number --mutate=bigm` (m = 60): exit 1.

## 7. Conclusion (step 7) and what is open
**Theorem E** (*proved*, with Theorem A of smooth, the certified inputs named below, and Nussbaum's formula). For every
real D ≥ 10026/13 and every integer k ≥ k1(D), M_F is bounded on F_k, r_ess(M_F) ≤ e^{Tβ_k} < e^{−0.1T}, and r_ess(M_E)
= 0. By Lemma B of smooth, every eigenvector of M_F with |μ| > e^{−0.1T} lies in E, and so do the chains; by the chain
of smooth section 2 and Theorem 2 of A_all_modes_disc.md it is one of the three modes of A_all_modes_box.md. A C^∞ mode
e^{λτ}v (v on [−X, X] with the parity) lies in every F_k, since for f = g(x²) all P_if are smooth in x²; it is an
eigenvector of M_F because the smooth solution is unique in F_k by the same estimate, applied to its difference with the
analytic solutions that approach it. So (HF) holds for C^∞ modes, and there is exactly one growing physical mode among
them for every D ≥ 772.

**What it rests on.** Section 10 of [the review](A_all_modes_energy_review.md) checks the range down to D = 10026/13
with a second program. Section 9 of [the review](A_all_modes_energy_review.md) proves the four items that this note
first left open. They were read once more, line by line, before this note was merged; no further review.
- (O1) The even polynomials are dense in F_k for n ≥ 3 (cut the Hankel transform, then Taylor polynomials).
- (O2) C^k with the parity lies in F_k (Peano expansion at 0). So the theorem holds for C^k modes with k ≥ k1(D) too,
  once they solve the equation in F_k.
- (O3) 1 − HR₁ is invertible on every F_j: block triangular, the diagonal blocks at most 2 sup|R₁| ≤ 0.41.
- (O4) Theorem A of smooth and Theorem 2 of disc hold for D ≥ 10026/13. Their inputs are *certified* there: the solution
  for D ≥ 200 (A_all.md 7), sup|c| ≤ 1.5376 and q ≤ 0.06 (boxes 1 and 2 of `data/cone_range.csv`, section 10 of the
  review), and the count of A_all_modes_box.md.

**Limits.** The commutator coefficients are checked symbolically for k ≤ 4 only; Lemma 1 proves them for all k by hand.
k1(D) in the table uses the nodes' norms (*numerical evidence*), but the theorem needs only that C_nl is finite and does
not grow with k, which is *proved*. Not covered: D = ∞, non-spherical modes, completeness of the modes.
The three modes are simple for M_E and M_F ([A_all_modes_multiplicity.md](A_all_modes_multiplicity.md)).

## 8. Commands and controls
From `solver/inner_conv` (70 s, exit 0; 67 checks):

    mode_energy_check.py all --csv=data/mode_energy.csv

Parts: `forms`, `closure [--kmax=4]`, `rate [--n=5]`, `number [--csv=data/mode_energy.csv]`. Exit 1, each:
`forms --mutate=dim`, `forms --mutate=sign`, `closure --mutate=odd`, `rate --mutate=dim`, `rate --mutate=sign`,
`rate --mutate=smallX`, `rate --mutate=smallk`, `number --mutate=bigm`. Exact Fractions and python-flint; no
np.longdouble.
