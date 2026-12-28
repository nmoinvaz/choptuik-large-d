# Independent review: tools for the proof on D 100 to 175 (#89)

Reviewed: commit 91ef148c3, [A_far_box_plan.md](A_far_box_plan.md), `far_box_bn.py`, `far_weighted_block*.py`,
`nk_box.py`, Lemma 2 of [A_all.md](A_all.md). Code of this review:
[far_box_review_claim.py](../solver/inner_conv/far_box_review_claim.py) (items 1 and 2) and
[far_box_review_bn.py](../solver/inner_conv/far_box_review_bn.py) (item 3). Neither shares code with what it checks
(`far_box_review_bn.py compare` alone imports `far_box_bn`).

## Verdict
| # | Item | Verdict |
|---|---|---|
| 1 | The closing test of plan sections 4 and 5 | **Right after a change**: the inequality is right, seven terms are missing (below) |
| 2 | From nodes to every e | **Right after a change**: the Claim is *proved* here; its use needs a bound B on the ellipse, not the interpolant's |
| 3 | The float product for b_N | **Right** for the real run (exact inputs); two small changes to the ball branch and the notes |

## 1. The closing test, derived

Lemma 2 of A_all.md at each real e of the box [1/173, 1/98], with one X′(e), one λ and one r for all e. Norm
|x|_* = max(|x_B|, λ‖x_F‖_w), |x_B|² = ‖Y_B‖_w² + ω². It needs, for every e:

- R(e) = |X′(e) P F(x̄(e); e)|_* and λ‖(1 − P)F(x̄(e); e)‖_w, with x̄(e) the **interpolated centre polynomial** at that
  e, held in 200 bits, F in balls. Its sup is R.
- Z(e) = max(a + b/λ, λc + d) at x̄(e) with X′(e), b = (b_N² + b_Q²)^½, d = (d_N² + D2² + dH²)^½ (partitions of the
  columns: ‖[A B C]‖² ≤ Σ‖·‖²).
- C ≥ a†(e) K Z̃₂(e) G², a† = ‖X′(e)‖ in W_B norm, K Z̃₂ for ‖Y‖_w + |ω| on the ball of radius G r around x̄(e).
- G: ‖Y‖_w + |ω| ≤ G|x|_*, G² = (1 + 1/λ)² (λ ≤ 1), 2(1 + 1/λ²) (λ > 1). *Checked*: brute force over y in [0, 1]
  gives the same to 10⁻⁹ at 60 values of λ (`--mutate=noG` exits 1). It needs ‖·‖_w to be the Hilbert norm (block and
  rest orthogonal), and a† ≥ λ so that the far rows of F″ are covered.
- R < (1 − Z)²/(2C), r = 2R/(1 − Z): equivalent to both inequalities of Lemma 2 (2000 random cases and 0.1 % above).

The branch of zeros is continuous in e (implicit function theorem; F′ is invertible), so every D of the box has a zero
and the zeros form one curve. Real: X′(e) is a real-linear combination of reflection-symmetric matrices.

**What sections 4 and 5 of the plan leave out or misplace** (`box_run` of far_box_plan.py is read as the code):

1. **Centre.** `box_run` builds a, a†, b_N, c, d_N from the centre solved at each node (`BoxData(nf[i][0])`) and adds
   the centre's truncation to R only. Z must be taken at x̄(e_i), the K-term polynomial. Add C·|x̄ − x_s|_* to Z, or
   rebuild the section from x̄(e_i) (what the plan lists as "not done").
2. **R.** `vec_of` has only the block's unknowns and ω. The tail of the centre outside the block (harmonics to 73,
   powers to 90) and ‖(1 − P)F‖_w at x̄(e) are not in `x_tail`; R_NODE and R_REST are the refined D 100 values
   (1.9×10⁻¹⁶, 3.43×10⁻¹⁶). At the 41 sample nodes F must be evaluated in balls at the polynomial, with the polynomial's
   coefficients kept in ≥ 200 bits (a float64 centre gives X′F 4.6×10⁻¹³, 7.7 times the allowance 6.0×10⁻¹⁴ at K 6).
3. **B.** `ell_bound` takes B from the Chebyshev coefficients of the N-node interpolant. Item 2.
4. **Sup between nodes of the field-side constants.** bQ is max over nodes of a†·√2·Op_σ e^{−σk}, times the factor of
   a† alone; Op_σ, D2, dH, K Z̃₂ and the tails are node maxima or D 100 values ("once per box"). Between nodes they
   need a bound: the majorant of the centre polynomial (Σ_k of the coefficient moduli in place of x̄, which is
   rigorous and loose by the size of the Y_k, k ≥ 1), or `grow` as in nk_box.py, in the weighted norm. Not written.
5. **The enclosure.** The fields at x̄(e_i) need their own enclosure (X 1.02, SG 0.2 and X 1.2, SG 0.02) and the
   section's loss E; the plan reuses the D 100 enclosure and losses (a†·4.06×10⁻¹⁰ ...). "x 1.2 once per box" is valid
   only with item 4.
6. **Joins and the rest of the theorem.** None is in the plan. At e = 1/173 the zero must be the zero of the nk_box.py
   box [0, 1/173] (ℓ¹ norm, ρ 0.04, its own centre): |x̄_new − x̄_old|₁ + (Σw⁻²)^½ r_new·(conversion) ≤ r_old, with
   (Σw⁻²)^½ = 37.0 over all coefficients (A_far_weighted_block.md section 8). At e = 1/98 the same against c90_73r and
   its radius 2.32×10⁻¹⁵. Also for every e: e‖c‖₁² < ρ, |Y(0, 1)| ≥ 2.743 and the light cone (section 8 there).
7. **K Z̃₂ and ω.** The plan uses K sharp, S → 0; the join takes it at S > K G r, with the least ω and largest e of the
   box.

Right as written: the form of Z, G², b and d as quadrature sums, a† with factor 1/cos(π(K − 1)/2N) and no tail
(X′ is a polynomial of degree K − 1), the use of one λ for the box, and N = ⌈π(K − 1)/(2 arccos(1/1.1))⌉.

## 2. From nodes to every e

**Claim** (*proved* here, the plan marked it unverified). Let t(x) = Re(e^{iθ} u*P(cos x)v), a real even trigonometric
polynomial of degree d ≤ N − 1, M = max|t| = t(x₀). The van der Corput–Schaake inequality (Szegő; Compositio Math. 2,
1935, 321–361, *not read: the abstract and an arXiv statement of it only*) gives (t′)² + d²t² ≤ d²M². With t = M cos φ,
|φ′| ≤ d, so t(x₀ + y) ≥ M cos(dy) for |y| ≤ π/d. The nodes and their reflections are 2N equally spaced points, so one
lies within π/(2N) of x₀ and has t ≥ M cos(πd/(2N)) > 0. Hence max|P| ≤ max_i|P(s_i)|₂/cos(πd/(2N)).
For f analytic in the ellipse of sum of half axes ϱ with ‖f‖ ≤ B: ‖f_k‖ ≤ 2Bϱ^{−k} (Banach values), so the tail after
degree d is ε = 2Bϱ^{−d}/(ϱ − 1) and sup‖f‖ ≤ (max_i‖f(s_i)‖ + ε)/cos + ε.

*Checked* (`far_box_review_claim.py run`, exit 0): linear programmes for the worst real polynomial at the zeros of T_N:
sup/node max 1.09153 against the factor 1.09589 at d 11, N 41 (0.996 of it), 1.34286 against 1.38788 at d 20; 240 random
complex 4 × 3 matrix polynomials, largest 0.9497 of the bound; the planted Q diag(e^{0.7i}T_d(s/x_m), …)W* has true
maximum T_d(1/x_m) = 1.090170 (d 11) and node maximum 1; an analytic matrix function with a pole: the bound is above its
maximum at every (ϱ, d). Controls, each exit 1: `nofactor` (15 checks fail), `halfdegree`
(14), `noeps` (1), `interpB` (2), `noG` (1).

**Which quantities are what.**

| quantity | in e | rigorous sup |
|---|---|---|
| x̄(e), X′(e) | polynomials (degree K − 1) | exact, Claim with d = K − 1, no ε |
| a†(e) = ‖X′(e)‖ | norm of a polynomial | node max / cos(π(K − 1)/2N): 1.095 at K 12, N 41 |
| 1 − X′M̂, X′V_N, X′F | analytic, not polynomial | node max + ε with B on the ellipse |
| c, d_N (no X′) | analytic | the same, B of the order of the fields' norms |
| bQ, D2, dH, K Z̃₂, tails | bounds from field norms | not the Claim: majorant or `grow` (item 1.4) |

The poles of H are at e = −1/(2j + 2), j ≤ N1. nk_box.py refuses an ellipse with 1 + low(2N1 + 1) ≤ 0.05. For this box
(h 2.212×10⁻³, e_c 0.00799) that allows ϱ ≤ 10.19 at N1 140 and 11.02 at N1 110. With B = 10⁹ on it, ε < 10⁻³ needs
d = 12 (factor 1.116 at N 41), not degree 2 (1.03) for a and b_N (illustration, B unmeasured). Degree 2 stays only
for c and d_N if their B is shown to be of the order of their norms.

**Change needed.** (A rebuilt X′ gives a = 0 at every node and says nothing between; `box_run` uses X′_K(e_i), right.)
`ell_bound` takes B = Σ‖c_k‖(ϱ^k + ϱ^{−k})/2 from the coefficients of the N-node interpolant. That is the maximum of the
interpolant, not of f. Planted: f = exp(−((s − s*)/w)²), s* halfway between two nodes: true maximum 1, node maximum
2.8×10⁻¹⁶ (N 13, w 0.02); the bound with B from the interpolant is 9.4×10⁻¹⁶, with B from the ellipse 2.5×10⁴ (N 41, w
0.005: 2.0×10⁻²⁵ against 6.6×10⁴²). Smooth data (X′ coefficients fall 0.14 per degree) will not behave so, but section
5's closing K is *numerical evidence*. The run needs B from a bound on the ellipse: ‖1‖ + (Σ‖X′_k‖t_k)·sup‖M̂‖, t_k =
(ϱ^k + ϱ^{−k})/2 (rigorous, loose by the growth of X′, 40 at ϱ 10), with ‖M̂(e)‖ from the kernel bounds (Lemma R) at
complex e, as `nk_box.ellipse` does in ℓ¹. Not in weighted norm yet.

## 3. The float product for b_N

*Derivation.* G = X V with Gr = fl(fl(XrVr) − fl(XiVi)), Gi = fl(fl(XrVi) + fl(XiVr)), each real product a dot of k
terms in any order, FMA or not (Higham, section 3.1; *not read*). |err Gr| ≤ γ_k(|Xr||Vr| + |Xi||Vi|) + u(1 + γ_k)(same)
≤ γ_{k+1}Sr. Sr, Si ≤ |X||V| entrywise (Cauchy–Schwarz), so |err| ≤ √2 γ_{k+1}|X||V| entrywise. The moduli in floats:
hypot (taken 4u; glibc is below 1 ulp, other libms are not checked), the product of nonnegative matrices has relative
error γ_k, so fl(S)(1 + 4u)²/(1 − γ_k) ≥ |X||V| up to 32u², far inside the 1.01 factors. Underflow: each rounding in the
subnormal range costs ≤ 2^{−1075}, at most 2k + 2 per entry and part, carried by ≤ 1.01: `4(k + 1)·2^{−1074}` covers it,
and the moduli's own underflow adds c·kη ≪ that. Overflow: the guard max|X| max|V| k < 2¹⁰⁰⁰ bounds every partial sum.
Balls: members differ by rX(|V_m| + rV) + |X_m|rV; code `rX @ (B + rV) + A @ rV` agrees. This **matches
`product_bound`** term by term.

*Second program* (`far_box_review_bn.py`, no shared code): software p-bit floating point on Fractions (round to nearest
even, exponent floor for subnormals, sums sequential, reversed, permuted, pairwise and in blocks of 4 with FMA chains,
FMA or not, random per product), exact value in Fractions, moduli at 60 digits. `run` (exit 0): 1170 entries at p 8, 11,
24 with scales 10^[−12, 12], cancelling pairs and subnormals: error/bound ≤ 0.093; p 53 with emin −1074 and products
near 10⁻³²⁰: 0.073 (24 entries); balls of radius 10⁻³: 0 above (ratio 0.355); planted 1 + (k − 1) terms of 1.2u,
sequential: error/bound 0.43 (p 8, k 20), 0.41 (p 11, k 300), 0.57 (p 24, k 3000), so the bound is within 2.5x of the
worst case; cancelling pairs (|XV| 1, |X||V| 1.9×10⁶): bound holds. `blas`: numpy 2.5.4 (scipy-openblas 0.3.34) float64
and float32 against exact arb: 206 entries, largest 0.0019. `compare`: **`far_box_bn.product_bound` is above every
actual error** in 468 soft-float entries (0.052 of it at most) and the planted case, and in 16 subnormal entries at p
53. Controls, exit 1: γ of k/4 terms (`quarter`, fails the three planted cases), the modulus of the product in place of
the product of moduli (`nomodulus`, some entries and the cancelling case), `noradius`; for far_box_bn.py
`--mutate=modulus`, `nobound` and `single` fail `compare` (exit 1). `far_box_bn.py check` exits 0.

Changes (none changes a number of the plan): (a) the ball branch adds float products with no margin (1 + γ_{k+2}); (b)
hypot's underflow adds (η/2) max|V| k c, below 4(k + 1)η only if max|V| < 10¹³: say so or add it; (c) record the BLAS
(conventional, no Strassen; threads' partial sums are within γ_k) and thread count. The added bound at D 100 is an
extrapolation (8.5×10⁻⁵ on b_N 0.5447, from the worst ratio |X||V|/a† = 1.93 of the J 12 case; 5×10⁻⁵ at J 60):
*numerical evidence* until the run prints it.

## 4. What the 41-node run must print (log alone supports the theorem)

1. Header: commits and sha256 of every program, python-flint and FLINT versions, numpy and BLAS name, version, threads,
   `date -u` at start and end of each step, the box [1/173, 1/98] as exact fractions, K, N, J, J₀, M, M2, Lm, N1, λ.
2. Centre: K solve nodes, the coefficient precision of x̄ (≥ 200 bits) and its hash; at each sample node the defect
   |X′PF| and λ‖(1 − P)F‖_w of **x̄(e_i)**, and the centre's tail outside the block.
3. Per node i (e_i exact, D_i): enclosure radius and contraction of the fields at x̄(e_i), the section's loss E terms,
   a, a†, b_N (float matrix norm, product bound, added value, ratio |X||V|/a†, BLAS), bQ, c, d_N, D2, dH, tails, K Z̃₂.
4. The sup step: factor 1/(cos(πd/2N) − dN2⁻³⁰) per quantity, d, ϱ, **B from the ellipse bound and where it came from**,
   ε; a† sup; the sup of each field-side constant with its justification (majorant or `grow`).
5. At least two held-out e between nodes, full section at J ≤ 24 or the real size, each below the sup.
6. The closing numbers: a, b, c, d, Z, λ, R, G², K Z̃₂ at its radius, r = 2R/(1 − Z), R + (Z − 1)r + Cr²/2 and Z + Cr,
   margin.
7. Joins at 1/98 and 1/173 with the norm conversion, e‖c‖₁² < ρ, |Y(0, 1)|, Δ(D) at both ends.
8. Every control with its exit code (`nofactor`, `inverse0`, `center`, `interpB`, `noG`, `quarter`).

Wrong in the notes: far_box_bn.py and far_box_fft.py cite `proof/A_far_box.md`, which does not exist; the plan's "degree
2 (1.03)" for b_N needs a B not yet proved.

## Second round: what has to be checked

Written 2026-12-28 01:35 UTC from section 1 to 4 above and Lemma 2, before reading the changed code. Notation: nodes
s_i, i < N, e_i = e_c + h s_i exact rationals; x̄(e) = Σ_{m<K} x̄_m T_m(s) the centre polynomial with coefficients held
exactly (≥ 200 bits); T(e) the exact F′(x̄(e); e) on the section (V̂ + Δ); U_i an upper bound of a quantity at node i
with every rounding upward (op_upper plus E, arb upper, ×(1 + 10⁻⁹) sums); `sup(f)` = (max_i U_i + ε)/c + ε with
c = cos(πd/2N) − dN2⁻³⁰ rounded down, ε = 2Bϱ^{−d}/(ϱ − 1) rounded up, d < N integer, B ≥ sup of ‖f‖ on the closed
ellipse E_ϱ (foci e_a, e_b, ϱ ≤ ϱ_max of the poles −1/(2j + 2)).

1. **Centre point.** Every node value is a bound of the exact quantity at x̄(e_i), e_i, not at a solved x_s: a_i ≥ ‖W(1
   − X′(e_i)T(e_i))W⁻¹‖, b_N,i ≥ ‖W_B X′(e_i)T_N(e_i)W_c⁻¹‖, c_i, d_N,i of T(e_i), a†_i ≥ ‖W X′(e_i)W⁻¹‖, R_i ≥
   max(|X′(e_i)PF(x̄(e_i))|, λ‖(1 − P)F(x̄(e_i))‖_w), F in balls of the stored x̄ with every row of its support
   (harmonics to M_c, powers to J_c, the remainder modulo powers above J + 1 only for the rows P reads). If a node
   section is built at x_s ≠ x̄(e_i), then Z_i(x̄) ≤ Z_i(x_s) + a†_i K Z̃₂ G²|x̄ − x_s|_* with |x̄ − x_s|_* printed,
   rounded up.
2. **Whole ellipse.** For f ∈ {1 − X′T(e) (a), X′T_N(e) (b_N), the rows of c and d_N, X′PF, (1 − P)F}: B_f ≥
   sup_{E_ϱ}‖f‖ from structure, not from nodes: B_{1−X′T} = 1 + (Σ_m‖X′_m‖t_m(ϱ))·sup_{E_ϱ}‖T‖, t_m = (ϱ^m + ϱ^{−m})/2,
   and sup_{E_ϱ}‖T‖ from the kernel series (Lemma R) with the fields' norms at complex e, ≤ Σ_m‖x̄_m‖t_m, |H|, |A(ω(e))|
   at complex ω. The Claim then gives sup_{[−1,1]}‖f‖ ≤ sup(f). a† = ‖X′(e)‖ is a polynomial of degree K − 1: ε = 0, d =
   K − 1. Control: B from the interpolant must fail on a planted bump.
3. **G.** |x|_* = max(|x_B|, λ‖x_F‖_w) with ‖·‖_w the weighted ℓ² norm, orthogonal on block and rest, so ‖Y‖_w² =
   ‖Y_B‖_w² + ‖Y_F‖_w² and ‖Y‖_w + |ω| ≤ G|x|_*. C ≥ max(sup a†, λ)·K Z̃₂ G², since the far rows of F″ enter with factor
   λ; no hypothesis a† ≥ λ may remain unchecked. K Z̃₂ must bound ‖F″(h, k)‖_w of the whole vector, block and rest.
4. **Field side, between nodes.** For Q ∈ {Op_σ for each σ, D2, dH, K Z̃₂, the tails, the E terms, the enclosure's
   remainder}: Q̄ ≥ sup_{e ∈ [e_a, e_b]} Q(e). Allowed: Q nondecreasing in the vector of field norms n_k(e) and
   n_k(e) ≤ n̄_k = Σ_m‖x̄_m‖_{k}, evaluated once at n̄ (with e = e_b and ω = ω_min where Q has them explicitly); the
   enclosure of the fields must hold for n̄, with its contraction q < 1. Not allowed: a node maximum alone, or
   (max_i a†_i Op_i)·factor(K − 1). bQ(e) = a†(e)√2 Op_σ(e) e^{−σk} ≤ sup a† · sup Op_σ · √2 e^{−σk}, σ ≤ 0.19.
5. **R for the box.** R_i and ‖(1 − P)F‖_w at each of the N nodes at x̄(e_i), computed, with |X′PF| ≤ (1 + a_i)/(1 −
   a″_i)·|X″_i PF| for X″_i the float inverse of the block at x̄(e_i) and a″_i its residual with the section's errors;
   then sup by 2 with B_R from the ellipse (X′PF is analytic in e, its B from Σ‖X′_m‖t_m times a bound of PF on E_ϱ).
   The D 100 constants (1.9×10⁻¹⁶, 3.43×10⁻¹⁶) are not inputs. The centre's tail is inside F(x̄), not added by a fit.
6. **Joins.** (a) e_b = 1/98: |x̄(e_b) − x_100|_{*,λ} + max(1, λ/λ₁₀₀)·r₁₀₀ ≤ r_box, x_100 = c90_73r, r₁₀₀ = 2.32×10⁻¹⁵,
   the same ρ and J₀ (else convert), difference in balls on the union of supports. (b) e_a = 1/173, old box [0, 1/173]
   in ℓ¹ (ρ 0.04): |x̄(e_a) − x̄_old(e_a)|₁ + S_w·r√(1 + λ^{−2}) + r ≤ r_old, S_w = (Σ_{(p,μ)} w^{−2})^{½} over all
   coefficients with a tail bound beyond the stored ones (37.0 in the D 100 note), and |Δω| ≤ r. r and r_old are the
   radii of the respective Lemma 2 at that e. Containment gives equality of zeros by uniqueness in the larger ball. Also
   for every e: e‖c‖₁² < ρ, |Y(0, 1)| ≥ the bound used, by sup as in 4.
7. **Product bound.** Ball terms times (1 + γ_{k+2}) (nonnegative float products, any order). Hypot: A = hypot(X) has
   absolute error ≤ η₀ = 2^{−1074} when subnormal, so |X||V| ≤ (fl(A B) + η₀(Σ_t|V_tj| + Σ_t|X_it|)(1 + γ))/((1 − γ_k)(1
   − 4u)²) and the bound gains √2 γ_{k+1}η₀(Σ|V| + Σ|X|) entrywise. Rounding up in the weights: Bw is formed with factor
   (1 + 2u)(1 + 10⁻⁹).

### Second round: results (code read at 7eff4a963 of wip/i89-far-box)

Each row compares the code with the inequality above. Planted faults: `far_box_review2.py` (F1 to F7, log
`r2_faults.log`); `CAUGHT` means the author's tool refuses the fault.

| # | Gap | Status | Where | Planted fault and result |
|---|---|---|---|---|
| 1a | centre point, centre's tail in R | closed with a condition | `make_bars`, `BoxR` (far_box_close.py:92, 126) | `own` is a mutation of the author; F5: R_NODE 1000 times too small is accepted |
| 1b | X′(e_i) at the nodes | **not closed** | far_weighted_whole.py:98 `inv(Mx)`, used by far_box_node.py:63 | F1: own inverse gives a = 1e-16, sup step 1.3e-16, true 0.014: NOT CAUGHT |
| 2 | B on the whole ellipse | **not closed** | `ell_g`, hypothesis H_g (far_box_close.py:41) | F2 bump: sup 1.0, bound 0.008, NOT CAUGHT; F7: Bg needed ~2.5e10 for a |
| 3 | G and a† ≥ λ | closed | far_box_close.py:67 `max(a†, λ)` | F3: 12 planted sets, margin ≤ t*, CAUGHT (largest 0.976) |
| 4 | field-side constants between nodes | **not closed** | far_box_once.py Lemma 3.1/3.2 (proved, monotone), H1, H2 | F4: peak between nodes, NOT CAUGHT; ω_lo, m_sup, F_sup not computed in a run |
| 5 | R_NODE, R_REST for the box | closed with a condition | far_box_close.py:292 | defects file has no hash or e; F5 NOT CAUGHT |
| 6a | join at 1/98 | closed with a condition | far_box_join.py:67 `end` | F6a: J0 45 against 90 accepted, exit 0, NOT CAUGHT; F6b control exit 1 |
| 6b | join at 1/173 | **not closed** | far_box_join.py:72 | F6c: ρ 1/25 against 41/1024 refused, exit 1 (right); F6d: ρ_new = 41/1024 joins, κ 59.15, need 2.96e-13 ≤ 6.03e-13 |
| 7 | ball margin, hypot underflow | closed | far_box_bn.py:59, 63 | soft float, p 24 emin −149, 16 entries, 0 above; `compare` exit 0; modulus mutation exit 1; nohypot, nomargin exit 0 here (the author's `mm=` check catches them) |

Reasons behind the three open rows and the conditions:

- **1b.** far_box_node.py builds a, a†, b_N and bQ from the node's own inverse. Between nodes that inverse says nothing
  (a = 0 at every node). The Claim needs X′(e_i) = Σ_k X′_k T_k(s_i), K terms. The float acceptance `box` does this
  (`eval_K`), the certified node program cannot take it as input.
- **2.** The sup step uses B = Bg × the node maximum, one `--Bg` for all quantities. For a = ‖1 − X′T‖ the ratio is of
  the order of a†·‖T‖/a ≈ 10¹⁰ at ϱ_g 3.2 (K 12, X′ coefficients falling 0.14 per degree: *numerical evidence*, F7);
  for c and d_N it is of the order 1 to 10. Then d ≈ 27 for a and b_N (factor 1.96 at N 41) and d ≈ 2 to 5 for c, d_N.
  With the factor on b_N the plan's Z of 0.812 at K 6 becomes about 0.90, margin about 16 (estimate, not run).
  Needed: a function of the ellipse bound per quantity, from the kernel series at complex e (far_box_ell.py grows the
  fields in Om only, at real e′ and not into the multiplier norm; it is not called by far_box_close.py).
- **4.** The corner lemmas are proved. Not in a run: min over the box of the polynomial ω(e) (H1, 3.6006 at D 100
  against ω_lo 3.60, a margin of 6e-4), m_sup of the fields (H2), F_sup entrywise for D2, K Z̃₂ in balls for the box.
- **5.** R₀ = (1 + a)R_NODE needs (1 + a + Cτ_i)/(1 − a″_i) times the raw |X″PF| of the node's refined centre, because
  the block of F′ is at x_i and X′ is the interpolant at x̄(e_i); Cτ is 1e-5 of 1, so the omission is harmless, but the
  file's content (raw or already multiplied) must be stated and hashed with the node's e and centre.
- **6.** Needed: a program for dist_old and dist_new in ≥ 200 bits from the two centres' coefficients; an assertion J0
  and ρ equal for star against star; and at 1/173 either ρ_new ≥ 41/1024 for the box or the old box at ρ 1/25.
