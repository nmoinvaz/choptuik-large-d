# SLAVING_REVIEW: a review of SLAVING_BOUND.md, and what a large-D certificate in form S still needs (#1128, questions 2 to 4)

Part A reviews the four lemmas of [SLAVING_BOUND.md](SLAVING_BOUND.md) with code that shares nothing with
`slaving_bound.py`. Part B maps what a certificate of a form-S solution at one large D would have to bound beyond the
slaving block, and compares it with Reiterer and Trubowitz's formulation. The reviewer is not the author of
SLAVING_BOUND.md, and is a Claude session like it, so the review is a second reading and not an outside referee's.
Status words are AGENTS.md's. No claim here is new: the radii-polynomial method and Lohner-type enclosures are standard
(section 9 says what [LIT_REVIEW.md](LIT_REVIEW.md) holds and what it does not). Code:
`solver/lit_gaps_dss/slaving_review.py` (section 10).

## Verdicts

| Question | Answer | Status |
|---|---|---|
| Are Lemmas 1 to 4 right? | **Yes, as stated for the lemmas.** Every step was redone by hand and tested on 784 L² cases, 70 sup-norm cases, 59 strips, 240 weighted-ℓ¹ cases and 24 derivative cases, with n − 1 from 1 to 10⁴, q_min down to −0.999 (n − 1) and complex q, with no violation. | proved (re-derived by hand, not independent of the first reading's method); numerical evidence for the tests |
| Anything wrong? | **One false remark (R1):** "B > 0 for every periodic solution, with no hypothesis" is false. q ≡ −2(n − 1) gives B ≡ −1. The true statement is: B > 0 if and only if n − 1 + q̄ > 0 (mean of q). Five low-severity points (R2 to R6), none changes a lemma. | R1 *checked symbolically* and by 25 solves |
| The collocation matrix's version (fold, Nyquist, weight modulo the grid) | Right. The fold is antisymmetric and equals the symbol 2il with 0 at the Nyquist index, M from 6 to 48 and for odd M; the weight e^{σ\|k\|} of the representative of smallest modulus is submultiplicative for every pair of indices (268317 pairs). | *checked symbolically* / exhaustive |
| Q2: does the Newton–Kantorovich setup simplify in form S, and could a radii-polynomial bound hold for all D ≥ D₀? | **Partly.** Every block except the selection directions has a D-uniform bound, proved (slaving) or measured with a D-independent order (series). The selection block does not: its inverse is 10³⁰ to 10⁴⁰ and the states are not in its basin. A uniform-in-D statement is within reach for the other blocks, not for it (section 5). | proved / numerical evidence / open |
| Q3: what does RT give that form S does not, and the reverse? | RT: an exactly quadratic residual with a constant second derivative, no series or integration, a published D = 4 certificate, no gauge freedom. Form S: 577 unknowns against 11425, no horizon wall, a D-uniform slaving bound, series orders that do not grow. Table in section 7. | read; numerical evidence |
| Q4: is there a finite reduction near the horizon of a size that does not grow with D? | **Yes for D ≥ 280:** 3M + 1 free numbers (97 at M 32), the horizon series to order 136 to 138 (10⁻⁶⁴), re-measured at D 1000, 4000 and 32000, and the θ spectrum's slope −1.03 per harmonic at D 1000 to 32000. It is for the pinned system, not the full one. | numerical evidence |
| Route | **No route to Corollary C is within reach.** Within reach: a certified solution of the M-truncated, two-series system at M ≤ 8 and one D, 25 unknowns, with stop rules (section 8). | |

## Part A. The review

### 1. What was done

`slaving_review.py` has its own folded derivative matrices (the cot sum, checked against an FFT symbol), its own
continuous solver (a backward exponential integrator on the line Im θ = y with 14-point Gauss panels, closed by the
periodic Green formula, so it is stable for every n − 1 and complex q), its own Fourier–Galerkin matrices, and its own
state reader. It imports no code from `slaving_bound.py`. The equations of the centre check are derived again from the
wave equation (□φ = 0 gives (∂_τ + x∂_x)u = x∂_x(cv/x) and (∂_τ + x∂_x)v = x^{1−n}∂_x(x^{n−1}cu), u = p + m, v = p − m;
they agree with the p and m equations of `mc_check.py`, which I added up and subtracted by hand).

The random q are real-on-axis trigonometric polynomials of degree 1 to 6 (decay 0.3, 0.6 or 0.85 per harmonic) in two
families: max ‖q‖ up to 0.9 (n − 1), and q_min = −(1 − ε)(n − 1) with ε = 0.5, 0.1, 10⁻² or 10⁻³ and q_max up to 3 (n −
1) above it. n − 1 is 1, 2, 5, 30, 300, 3000 or 10⁴ (1, 3, 10, 100, 10³, 10⁴ for Lemma 4). The strip tests use σ = 0.05,
0.25 and 0.6 and, for a second family, complex-valued q that is not real on the axis.

### 2. Lemma by lemma

**Lemma 1.** The energy identity, the adjoint, the lower bound from L1 = −μ and the maximum-principle step of (2) are
right (signs: ωB′ = μB − (n − 1) gives LB = −(n − 1), so L⁻¹1 = −B/(n − 1)). Part (3) is right when m₀ > 0, and its
proof is the one thing that must be read with that hypothesis: see R1. Tested: 784 cases (collocation M = 8, 9, 16, 32,
33 and Galerkin K = 12, 40), 0 violations, worst (n − 1)‖L⁻¹‖₂/(upper bound) = 0.9999993 and lower/norm = 0.9988; 70
continuous cases for the order reversal and for B between (n − 1)/μ_max and (n − 1)/m₀ (worst 0.99999992 of the bound;
the solver's own quadrature error is below 10⁻⁸).

**Lemma 2.** Right. The solution formula converges on every line of the strip, the equation holds on the line, and at
the maximum of |u| on the line Re μ_y |u|² = −Re(ūf). The statement's m_σ is the minimum over the strip of Re μ, which
equals the minimum over the two boundary lines because Re q is harmonic and periodic. The maximum principle for |u|² is
not needed (R2). Tested on 59 strips, real-on-axis and general complex q, n − 1 from 1 to 3000: sup|u|/(sup|f|/m_σ) at
most 0.9988, line by line at most 0.9998; the minimum of Re q over a grid of lines is on the boundary lines every time;
the Fourier continuation of the real-line u to the line y = σ equals the solution on that line to 10⁻⁶.

**Lemma 3.** Right. For the grid, the product of two grid functions is the cyclic convolution of their DFTs, the weight
of the representative of smallest modulus satisfies w(a + b mod M) ≤ w(a)w(b) for every pair (M = 2 to 64, σ = 0.05,
0.5, 2: 268317 pairs, no violation), and the matrix's symbol 2il, 0 at the Nyquist index, has |symbol − μ̄| ≥ μ̄ for
every μ̄ > 0. The weighted operator norm of the inverse of the collocation matrix, computed exactly as max over columns
in the Fourier basis, is below 1/(μ̄ − ‖q̃‖_σ) in 240 cases (M = 8, 9, 16, 17, 32, σ = 0.05 to 0.5, μ̄ − ‖q̃‖ down to
0.1 μ̄), worst ratio 0.9995.

**Lemma 4.** The identities LδB = Bδq and Lδ₁δ₂B = Bδ₁δ₂q + δ₁qδ₂B + δ₂qδ₁B follow from differentiating L(B − 1) = q,
and δ₁δ₂q is the second derivative of the cubic q (the factors 2 are right). The constants W₁, W₂ and the two bounds are
right (I redid the sums). Against central differences: first derivative 3.5×10⁻⁵ relative (the stencil's own error),
mixed second derivative 8×10⁻⁶ with a Richardson step that keeps m₀ > 0 on the stencil. The bounds hold in all 24
cases with the measured values at 0.43, 0.22 and 0.23 of them (‖δB‖, ‖δ₁δ₂B‖ and δ(x c_x/c)), so they are not tight for
random directions.

**The centre.** The second-order formula q = x²[2(n − 1)/(n + 1)(p₁ − p₁′/(n − 1))² − 2p₁′²/(n² − 1)] + O(x³) is
re-derived from the u, v form above with a symbolic expansion (series p = xp₁ + x²p₂ + …, m = −xp₁ + x²m₂ + …, c = c₀ +
c₁x): the order x⁰ and x¹ terms of q vanish, p₂ + m₂ = 2(p₁ + p₁′)/((n + 1)c₀), and q₂ = 2p₁[(n − 1)p₁ − 2p₁′]/(n + 1),
equal to the note's. It uses the wave equation and not `dss.py`, so it also confirms the (n − 1) factors. The completed
square of fact 2 and the ball radius ρ(r) are right (200 random perturbations, worst ratio 0.84).

**The states.** My own solves at all nine states (five nodes and the horizon each, 54 matrices) give (n − 1)‖L⁻¹‖₂ in
the interval at every one, c ≤ 1 (max c = 0.999999996), the collocation matrix's ∞-norm 1.7229 (D 250), 1.0120 (D 32000)
times 1/(n − 1), as the note's table says. At q = 0 the same ∞-norm is 1.94, 1.64, 1.07 and 1.0075 at n − 1 = 30, 300,
3000 and 30000 (M = 32), so the excess is the grid's, as the note says.

### 3. Findings

| # | Severity | Finding | Evidence | Correction |
|---|---|---|---|---|
| R1 | low to medium | The remark after Lemma 1, the verdict row "B > 0 for every periodic solution" and the first lines of section 4 claim B > 0 with no hypothesis. The step "μ(θ*)B(θ*) = n − 1 > 0 forces μ(θ*) > 0" is wrong: μ and B can both be negative. | q ≡ −2(n − 1): μ ≡ −(n − 1), B ≡ −1. 15 of 15 cases of q = q̄ + A cos 2θ with n − 1 + q̄ > 0 give B > 0 (12 of them with m₀ < 0); 10 of 10 with n − 1 + q̄ < 0 give B < 0 everywhere. | B = ((n − 1)/ω)∫₀^∞ exp(−ω⁻¹∫_θ^{θ+s}μ) ds when n − 1 + q̄ > 0 (the integral converges and is positive), and B = −((n − 1)/ω)∫₀^∞ exp(+ω⁻¹∫μ) ds when it is < 0. So B > 0 if and only if n − 1 + q̄ > 0. That is weaker than m₀ > 0 and enough for a = B^{−1/2} real. Replace the remark by this. Nothing downstream uses the false form: Lemma 1(3) and every table assume m₀ > 0. |
| R2 | low | Lemma 2's proof says "\|u\|² is subharmonic, so its maximum over the strip is on the boundary lines". It is not used and not needed: the estimate on each line already bounds sup\|u_y\| by sup\|f_y\|/min Re μ_y. Only the minimum principle for Re q, which gives m_σ from the two boundary lines, is used. | 59 strips; min of Re q over 25 lines is on the boundary lines every time | Delete the sentence on \|u\|². |
| R3 | low | Fact 2 and section 6 ask for ‖(p + m)/x‖_∞ small and then say "p, m = O(n^{−1/2})", which does not give it near x = 0. What is needed is the weighted norm sup\|f\|/x. It is measured here (section 4): sup\|p\|/x, sup\|m\|/x = (2.58 to 2.61)/√n at D 250 to 32000. Still not proved. | section 4 | Say "sup (p + m)/x = O(n^{−1/2}) (the centre-weighted norm of LIT_GAPS_DSS's centre exponents)". |
| R4 | low | The ball version's ρ(r) has 1/x and a sup-norm ball: not uniform to x = 0, and an L² ball of a collocation vector has sup ≤ √M × rms, so the ball must be taken in sup, ℓ¹ or the centre-weighted norm. | ρ(r) formula re-derived; with its r² terms dropped it fails 50 of 200 perturbations | State the ball in the weighted norm of section 4, or keep r ≤ x_min. |
| R5 | low | The verdict row "what q must satisfy: one inequality" holds for Lemmas 1, 2 and 4. Lemma 3 also needs ‖q − q̄‖_σ < n − 1 + q̄. | measured ‖q − q̄‖_σ at σ = 0.25: 5.1×10⁻² at D 250, 4.1×10⁻⁴ at D 32000, so it holds with a margin of 5×10³ to 8×10⁷ | Add the second inequality to the row. |
| R6 | low | Lemma 1(2) is said not to carry to the matrix. Part (3) does not either: the collocation B can leave [(n − 1)/μ_max, (n − 1)/m₀] by the collocation error. | at D 1000 n·max c_x(1) is 13.1089 against its bound 13.1079 (relative 8×10⁻⁵, a difference of B of about 10⁻⁹ from the continuous one, which the note's table gives as up to 1.3×10⁻¹⁰ at D 2000) | State (3) for the continuous operator only, as (2). |

Confirmations worth recording: the sign of w_c in Lemma 4 matters (the control `signc` fails); the lemma's constants are
not slack by more than a factor 2 to 5 for random directions; the horizon identity c_x(1) ≤ 2 max m_h² of section 5 is a
by-product of Lemma 1 and holds on the states.

### 4. Controls (each must exit 1)

| `--mutate=` | what it breaks | exit | check that fires |
|---|---|---|---|
| `qmax` | the bounds use μ_max in place of μ_min | 1 | l2 and sup |
| `nyq` | a real Nyquist symbol in the matrix (not antisymmetric) | 1 | matrix and l2 |
| `nomean` | Lemma 3's bound uses n − 1 in place of μ̄ | 1 | l1 |
| `strip0` | m_σ from the real line only | 1 | strip |
| `signc` | w_c's sign | 1 | lemma4 |
| `rho` | the r-terms of ρ dropped | 1 | ball |
| `centre` | the sign of p₂ + m₂ | 1 | centre |
| `unreduced` | signed, unfolded weights | 1 | submult |
| `xder` | the sign of the n-term in the x-equations | 1 | xder and weights |
| `weightC` | the weight x^{n−1} in place of 1/x | 1 | weights |
| `theta` | the wrong parity of harmonic | 1 | theta |
| `gauge` | the sign of q at the horizon | 1 | gauge |

(The exit codes are from the final run of section 10.)

## Part B. The map

### 5. The linearization as a block operator (Q2)

The unknowns of `hp/form_s.py` are z = (p₁, c₀ | node i = 1..5: p, m, c | m_h | Δ), each a vector of M values on the
half period, L = 3M(K + 1) + 1 = 577 at M 32 (D 250, 300, 519) and 865 at M 48 (D 1000 and above). The rows are the six
segment matches (centre series to node 1, four Taylor flows node to node, horizon series to node 5, each 3M) and one
phase row. Writing Φ_C, Φ_i, Φ_H for the three kinds of flow, which each contain the slaving B(p, m, c, ω) at every x
they pass:

```
            p1,c0     z1        z2      z3      z4      z5     m_h     Δ
  seg 0   [ ∂Φ_C      -I                                                 d_0 ]
  seg 1   [           ∂Φ_1      -I                                       d_1 ]
  seg 2   [                     ∂Φ_2    -I                               d_2 ]
  seg 3   [                             ∂Φ_3    -I                       d_3 ]
  seg 4   [                                     ∂Φ_4    -I               d_4 ]
  seg 5   [                                             -I      ∂Φ_H     d_5 ]
  phase   [ e                                                              0 ]
```

The slaving B enters inside every ∂Φ. Gauge: c(τ, 1) = 1 is data of the horizon series, not an unknown, and c₀ is free;
the one residual freedom is the τ translation, which the phase row fixes.

| Block | Bound that exists | Where | Dependence on D | Status |
|---|---|---|---|---|
| Slaving B inside every flow: ∂B/∂(p, m, c), ∂²B, ∂B/∂ω | ‖L⁻¹‖₂ ≤ 1/(n − 1 + q_min), the sup norm of the continuous inverse, the weighted ℓ¹ norm, explicit first and second derivatives; hypothesis q_min > −(n − 1) | SLAVING_BOUND.md lemmas 1–4; this review | ‖∂B/∂p‖ = O(n^{−3/2}); the c equation's derivative O(1); constants depend on D through n − 1 only | proved, reviewed here (R1 to R6 are corrections of statements) |
| Slaving hypothesis for all x | q_min ≥ −½(1 − x²) sup((p + m)/x)² | SLAVING_BOUND §2 fact 2 | needs sup\|p\|/x = O(n^{−1/2}); measured 2.58/√n | numerical evidence (nine states, five nodes each) |
| Centre block ∂Φ_C | the exponents 1 and 1 − n (the series excludes the singular one: F₁ = 0); the radius of F₀'s centre series R_c = 1.5 (D 1000) to 6.6 (D 2·10⁴) beyond x_l; order K₀ = 184 (D 1000) to 68 (D 2·10⁴) for 10⁻⁶⁴ | FACTORED_FORM_S §6 | the order falls with D | exponents *checked symbolically*; radii and orders numerical evidence |
| Interior flows ∂Φ_i | none for the linearized flow. Today's Taylor steps: 186 at D 1000, 12886 at D 10⁵, set by the fast mode E regenerated from rounding. The weighted sizes of section 6 are for the solution only | FACTORED_FORM_S §6, §7 | no node needed in the factored form | open |
| Horizon block ∂Φ_H | A₀ is Y's first N coefficients (*checked symbolically*); order k₀ = 138, 137, 136 at D 1000, 4000, 32000 (re-measured here), decay 0.34 per order; band E¹A₁ below the residual at the converged states D 1000 to 8000 and 2·10⁴ | FACTORED_FORM_S §2–§5 | none for D ≥ 280 | numerical evidence |
| Gauge and the Δ–μ link | λ = 4πμ/Δ = 1 − ⟨c_x(1)⟩ and 0 ≤ c_x(1) ≤ 2 max m_h², so λ − 1 = O(1/n) | RT_FORMULATION §2 with Lemma 1; check `gauge` | n⟨c_x(1)⟩ = 7.0 to 7.4 | proved for the bound; numerical evidence for the size |
| Δ column d_i | ∂B/∂ω = −L⁻¹B_θ, norm ≤ ‖B_θ‖/m₀ for the slaving part only | SLAVING_BOUND §3 | | proved for B; the flows' ∂/∂ω open |
| Whole inverse (the selection directions) | none. Scaled singular values 5.2×10⁻¹⁰, 1.4×10⁻¹³ and 2.6×10⁻¹⁷ at harmonics 3, 5, 7 (D 100, M 8): a factor 1/(2.7×10³) and 1/(5.3×10³) per step of two, about e^{−4.2k}. κ = 1.7×10³¹ at D 60 (M 32, harmonics above 13 frozen); LU pivot ratio 5×10³⁹ at D 200; the Newton step grows by 10³⁰ to 10⁴⁰ | LARGE_D_FACTORED §5.1; RT_FORMULATION §4; FORM_S_NK §1 | grows with D and with the number of free harmonics | numerical evidence |
| θ truncation (harmonics above M) | none | SLAVING_BOUND §6 item 5 | | open |

**What the stored states are.** They solve the pinned system, not the full truncated one. The full residual is `full_F`
= 1.5×10⁻¹⁹ (D 250, kfreeze 31), 1.5×10⁻¹⁷ (D 1000, 31) and 2.9×10⁻¹⁰ (D 4000, kfreeze 23), against the pinned F of
3.8×10⁻²⁶, 4.7×10⁻²² and 4.5×10⁻¹⁸ (meta of the states, printed by `--part=map`). A certificate of a solution of the
full M-truncated system starts from states that do not exist yet.

**What a radii polynomial needs.** Y = ‖A F‖, Z₁ = ‖I − AJ‖, Z₂ ≥ ‖A‖‖D²F‖. With the inverse's norm β = ‖A‖ the Newton–
Kantorovich condition is about β²γ‖F‖ < ½ (γ the Lipschitz constant of J): the basin of a near-null direction is
σ_min²/curvature (LARGE_D_FACTORED §0, CORRECTOR_BASIN). At β = 10⁴⁰ it asks for ‖F‖ below 10⁻⁸⁰/γ, and the pinned
residuals above are 10⁻¹⁸ to 10⁻²⁶. So the answer to Q2 is:

- *Simpler.* No a-equation and no mass mode; a slaving block with explicit Z₁ and Z₂ pieces for every D; a horizon
  element of fixed order; a gauge relation with λ − 1 = O(1/n). The residual is analytic and not polynomial (B = 1 +
  L⁻¹q), so Z₂ is assembled from Lemma 4 and the series bounds, and not read off a quadratic form.
- *Not simpler.* The selection block's inverse, the full M harmonics, and the flows' linearizations. Their bounds are
  the missing ones below.

**The missing bounds, ranked by difficulty** (each a statement someone could try to prove; n ≥ n₀ means D large, the
constants independent of D, in the ball of radius r_*):

| # | Statement | Why this difficulty |
|---|---|---|
| M1 | In the ball, sup_x\|p\|/x, sup_x\|m\|/x ≤ 3/√n and sup\|c − c₀\|/x² ≤ 7/n, so q_min ≥ −1 and the slaving hypothesis holds | easy given a certified solution and the radius: it is Lemma 1's ball version and the weights of section 6 |
| M2 | The gauge: 0 ≤ c_x(1) ≤ 2 max m_h² and the phase row has a unit Jacobian | easy, done for the first; the second is one row |
| M3 | The horizon element: for n ≥ n₀ and the data m_h in the ball, \|y_k\| ≤ Cρ^{−k} for k < N with ρ ≥ 1 (radius 1 in t) and C independent of n, so the tail after k₀ is below 3^{−k}; the divisors of the recursion are about N − k | moderate. The recursion is quartic, but each divisor is at least N − k₀ ≈ n/2 − 140, which helps; a majorant series argument. FACTORED_FORM_S measures it and proves none of it |
| M4 | The centre element: R_c(F₀) ≥ 1.2 x_l and a sup bound for F₀ on \|x\| = R_c, uniform in n ≥ n₀ | moderate: the same kind of majorant, with the large Euler operator x∂_x + nκ whose inverse in the centre weight is 1/(nκ) (section 6) |
| M5 | The linearized interior: ∂Φ_C and the join map have norm ≤ C in the centre-weighted norm, with the fast direction decaying outward | moderate to hard: a singular perturbation with a stiff algebraic constraint u ≈ (x/nc)(v_τ + xv_x); the fast mode decays outward as E, which helps |
| M6 | The Δ column: ‖∂Φ/∂ω‖ ≤ C in those norms | moderate: follows M3 to M5 |
| M7 | θ-truncation: the solution is analytic in \|Im θ\| ≤ 1 with the weighted ℓ¹ tail beyond M below ε; the slope −1.03 per harmonic is measured | moderate: it is RT's κ₁ weights, and Lemma 3 gives the slaving part. Needs an a priori strip for p, m, c |
| M8 | The selection block: σ_min of the 3M + 1 join Jacobian at M free harmonics ≥ s(M), with s explicit and D independent for D ≥ D₀ | **hard.** It is the harmonic tail of PROOF.md stage 4 ("hard, genuinely new") and the singular values fall as e^{−4.2k}, so the finite-M statement is a finite computation and the M → ∞ statement is the open one |
| M9 | The solution is inside Theorem B's uniqueness class at n_c ≥ n₀ | **out of reach.** n₀ = e^{89.75} for M = 1 (P7_scope.md L3, L5) against the chain's ln n ≈ 5.5 |

M1 to M4 and M6 are within reach and uniform in D. M5 is the main work. M8 and M9 are not.

### 6. The two exponents that are not uniform (Q2, checked)

Write n = D − 2, E = x^{−n}(1 − x²)^{n/2}, the fast mode of FACTORED_FORM_S §1.

*The centre, x^{1−n}.* The regular solutions go like x and the singular one like x^{1−n}. **Centre norm:** ‖f‖_C =
sup\|f\|/x for p and m, sup\|c − c₀\|/x² for c, and the same for x∂_x of these. In it the regular solution is bounded
and the singular one is not (ln of its norm is n ln(1/x)). The model operator x g′ + nκ g = f has the regular inverse g
= x^{−nκ}∫₀^x y^{nκ−1}f dy, with norm 1/(nκ) in sup (proved by hand): the exponent is what makes the inverse small.

*The horizon, the fast mode.* E(x_l) = e^{0.0200 n} at x_l = 0.7 (e^{640} at D 32000), and x∂_x ln E = −n/(1 − x²).
**Horizon norm:** ‖f‖_H = sup\|f\| + n⁻¹ sup (1 − x²)\|x f_x\|. For the fast mode the second term equals the first
(planted check, exact), for a slow field it is O(1/n) of it. The horizon series, in the Möbius variable t, is taken
below order N: ‖y‖ = Σ_{k<N}\|y_k\|r^k, r < 1, which the fast part E_N^j A_j (k ≥ N) does not enter (FACTORED_FORM_S
§2).

**Measured** (`slaving_review.py --part=map`, the x-derivatives from the x-equations with my own B; they agree with the
derivative of the degree-4 interpolant through the five nodes to 1.2×10⁻⁶ relative, and p(0.3)/0.3 = p₁ to 9×10⁻³).
Columns: max over θ of the quantity, times the power of n shown.

| D | n | sup\|p\|/x × √n | sup\|m\|/x × √n | sup\|c − c₀\|/x² × n | sup\|x∂_x(p/x)\| × n^{3/2} | sup\|x∂_x(m/x)\| × n^{3/2} | (1 − x²)\|x p_x\|/\|p\| at x = 0.7 | √n sup\|m_h\| |
|---|---|---|---|---|---|---|---|---|
| 250 | 248 | 2.6129 | 2.6063 | 6.6115 | 39.79 | 31.39 | 0.4912 | 2.5073 |
| 1000 | 998 | 2.5869 | 2.5853 | 6.6384 | 40.49 | 32.29 | 0.5054 | 2.5601 |
| 4000 | 3998 | 2.5804 | 2.5800 | 6.6450 | 41.04 | 32.87 | 0.5038 | 2.5736 |
| 32000 | 31998 | 2.5785 | 2.5784 | 6.6468 | 41.46 | 33.26 | 0.5002 | 2.5776 |

Each quantity is flat within 6% over a factor 129 in n, after the power of n shown. The x-derivative of p/x falls one
more power of n than p/x itself: the slow mode is x times a function of τ to O(1/n). The last two columns say that at
x_l the fields' logarithmic derivative is O(1), so a fast component of relative size r would add about n r to 0.5: the
data bound n r ≲ 0.03, r ≲ 10⁻⁶ at D 32000 (numerical evidence; it assumes no cancellation, and E(x_l)'s size makes any
fast content that large visible).

**Forecast** (`I1128-review/forecast.md` of the raw-data repository, written 03:58 UTC from D 250, 1000, 4000 by a power
law in n, before D 32000's weighted sizes were read; max\|p₁\| at D 32000 had been seen in SLAVING_BOUND.md): all nine
quantities within 10%, met. Worst misses: (1 − x²)\|x m_x\|/\|m\| −3.4%, (1 − x²)\|x p_x\|/\|p\| −3.1%, √n sup\|m_h\|
−2.0%, the n^{3/2} derivative of m/x −2.4%.

**Control with the wrong weight.** The weight x^{n−1} (the singular exponent) gives ln sup\|p\|x^{n−1} = −90.3, −358.5,
−1408.9 and −11103.9 at D 250, 1000, 4000, 32000: not flat, and the check refuses it; `--mutate=weightC` puts it in
place of 1/x and the flatness check exits 1. The planted singular mode x^{1−n}/x has ln norm 571, 1142, 1713 at x = 0.1,
0.01, 0.001 at D 250, against 1.0 for x p₁/x.

### 7. The two formulations compared (Q3)

| | Form S (this repository, `hp/form_s.py`) | RT, as extended by EEG (`solver/rt/`) |
|---|---|---|
| Unknown fields | p, m, c on nodes; a slaved; centre data p₁, c₀; horizon data m_h; Δ | μ and four fields ω₁, ω₂⁻, ω₃⁻, ω₄⁻ on Fourier × Chebyshev |
| Degree of the nonlinearity | the flows are analytic maps; the ODE right side is quartic in (p, m, c, c_x); B = 1 + L⁻¹q is not polynomial | exactly quadratic in (μ, ω) |
| What is slaved | B (the metric function) by a linear periodic solve at each x; the mass mode is absent | the constraint Ω₅ is propagated; parity ties ω⁺ to ω⁻ |
| Horizon condition | the series at x = 1 (the singular branch removed exactly); c(1) = 1 | none: analyticity by the ℓ¹ weights; the singular branch exponent 21.1 at D 40 is invisible to degree-N polynomials |
| Centre condition | the series at x = 0 (the exponent 1 − n excluded) | parity; ξ = 0 is not a grid point |
| Measured κ against D | 1.2×10¹³ (D 10, M 48), 4.6×10¹⁹ (D 20), 1.7×10³¹ (D 60, k > 13 frozen); pivot ratios 6.9×10¹⁹ (D 100), 5×10³⁹ (D 200); form S not measured at fixed M against D | 9.3×10⁶ (D 4, N 81), 3.2×10¹⁴ (D 10); a grid that does not hold Δ: 9.6×10⁸ (D 10) to 1.4×10¹⁷ (D 100); a grid that holds Δ only to D 10 (1.7×10¹⁵) |
| Finite part at D 60: unknowns | 577 (a two-series join: 97) | 11425 (32 × 101); Δ to 10⁻¹² |
| Finite part at D 250 | 577 (97) | not known: 32 × 101 no longer holds Δ to 10⁻¹² past D ≈ 60 |
| Precision for a dense inverse in intervals, D 60 | 192 bits from κ = 1.7×10³¹ (log₂κ + 30, rounded to 64) | 192 bits, from an extrapolation of 1.9×10⁴⁸ |
| Same, D 250 | 256 bits from 4.3×10⁴⁹ (an extrapolation of the pivot ratios) | 576 bits from 2.6×10¹⁵² (an extrapolation; the slope p grows 1.4 per unit D) |
| Memory of one dense matrix, D 60 | 0.029 GB (88 B an entry); a join of 97: 0.0008 GB | 11.5 GB |
| Same, D 250 | 0.032 GB (96 B); 0.0009 GB | at least 17.8 GB (136 B, with L at its D 60 value) |
| A certificate in the literature | none | D = 4: μ and K enclosed to 10⁻⁸⁰, a 654375-dimensional approximate inverse, a few thousand CPU hours |

The bytes an entry are 48 + 8 × limbs + 16 above 128 bits, measured in a fresh process at 128, 256 and 512 bits (48, 96,
128 against the model's 48, 96, 128). The κ at D 250 and the RT rows are extrapolations and say so in the script's
printout; an RT inverse at D 250 would be at least the stated size.

*What RT gives and form S does not.* The exact quadratic structure: the second derivative of the residual is a constant,
so Z₂ needs no bound on a flow, and the Jacobian is exact from one central difference (RT_FORMULATION §5(1)). A function
space with a Banach-algebra norm in both variables, so no validated integration, no series and no stiff ODE. A proof at
D = 4 to follow. A gauge with no freedom but a shift (RT's Sec. 1.4).
*What form S gives and RT does not.* An unknown count 20 times smaller. No horizon wall: RT's σ_min falls like N^{−p(D)}
with p growing 1.4 per unit D, while form S's series orders do not grow. A slaving block with D-uniform bounds. The
price is that form S's residual is a flow map and not a polynomial, so every flow needs a validated enclosure
(Lohner-type) with a stiff coefficient n.

### 8. The finite part, a count, and the recommended route (Q4)

**The count.** In the two-series form of FACTORED_FORM_S §8 (one centre series to x_l, A₀ from the horizon, no interior
node) the free numbers are p₁, c₀, m_h (3M) and Δ: 97 at M 32 and 145 at M 48, with 3M rows at x_l and the phase row.
Per angular harmonic that is three numbers, one of them at the horizon. The slaved content per field and harmonic is the
horizon series to order k₀ = 136 to 138 (10⁻⁶⁴; about ln(1/ε)/1.1 for a tolerance ε, so 38 at 10⁻¹⁸) and the centre
series to K₀ = 184 (D 1000) falling to 68 (D 2·10⁴).

**The stored measurements that show it does not grow with D.** (a) FACTORED_FORM_S §4: k₀ = 138, 136, 137, 136, 136, 136
at D 10³ to 10⁵. Re-run here with `band0_s.py` on the states: 138 at D 1000 (5 min), 137 at D 4000, 136 at D 32000, all
PASS, decay ρ = 0.343, 0.336 and 0.333 per order. D 250 has N = 124 < k₀ = 231 and needs D ≥ 280. (b) §6 there: the
interior's F₀ steps and K₀ fall with D. (c) The θ spectra, `--part=map`: the slope of ln\|a_k\| against the harmonic
number k of m_h is −1.025, −1.035 and −1.030 at D 1000, 4000, 32000 (M 48), of p at x = 0.5 −1.087, −1.041, −1.025 (6%
spread), of p₁ −1.030, −1.045, −1.059. At D 250, M 32, it is −1.43 (m_h): the M 32 states have a steeper fit window. So
10⁻¹⁶ needs k ≈ 36 (18 odd harmonics) and 10⁻⁶⁴ k ≈ 143, more than M 48 holds (2M − 1 = 95).

**Caveats.** The count is for the pinned system. The full system's harmonics add near-null directions e^{−4.2k} small;
the two-series join's conditioning is measured at M 3 to 8 (step 1's result below); the horizon element for D < 280
needs the band.

**Route.** One route within reach, in two steps, and one that is not.

*Step 1: solve the two-series join at M = 3, 5, 8 and D = 1000 and read its σ_min.* Unknowns 3M + 1 = 10, 16, 25. Code:
A₀ to order 160 and F₀ to order 200 in mpmath at 100 digits (`mobius_mp.py` exists; `interior_s.py` has the centre
recurrence in float64 and needs an mpmath port), Newton from the stored state's low harmonics, SVD of J. Time: one to
two days of coding, minutes to run. **Stop rule:** stop if Newton from the state (low harmonics, higher ones held at the
state's values) does not return Δ to 10⁻¹² of the state's at M = 8, or if σ_min at M = 8 is below 10⁻⁴⁰ (then κ outruns
256 bits plus the margin and the route has no finite part to certify).

**Result: the stop rule fired** (numerical evidence, FACTORED_FORM_S.md section 11). With A₀ alone J has rank 2M + 1 of
3M + 1 at M = 3, 4, 5 and 8, and Δ's direction lies in its null space, so this join has no finite part to certify. With
the horizon band E¹A₁ (D 300, M 3) J is regular, σ_min 1.6×10⁻⁵, so step 2 needs a join that keeps the band.

*Step 2: the radii polynomial at that M, in arb, conditional on M3 and M4.* Form J by dual numbers in arb at 512 bits,
its approximate inverse A (dense, 25 × 25 at 512 bits is 80 kB), Y, Z₁ and Z₂ from Lemma 4 for the slaving part and from
the series' tail majorants for the flows, with M3 and M4 as stated hypotheses. Result: a statement "if M3 and M4 hold,
the M-truncated system has a unique root within r_* of the state", with Δ enclosed. Time: a week. **Stop rule:** stop if
the radii polynomial has no positive solution at 1024 bits at M = 5, or if r_* is above 10⁻⁶: it is then σ_min and not
the arithmetic that bounds the route. If both steps pass, scale M and D together: 16, 32, 48 at D 250, 1000, 4000, with
the two caveats above (the memory at M 48, 145 unknowns, is 2 MB).

*What it proves, plainly.* A solution of the M-truncated system at one D. Not a solution of the equations (M7), not
Theorem B's branch (M9) and not Corollary C. **No route to Corollary C is within reach:** M8 is the harmonic tail of
PROOF.md stage 4, M9 asks for n₀ ≤ 248 against n₀ = e^{89.75}, and the pinned stored states have full-system residuals
of 10⁻¹⁹ to 10⁻¹⁰ (`full_F`) against a basin of 10⁻⁸⁰. The most this repository could say within a month is the
conditional radii polynomial of Step 2, with M3 and M4 proved separately.

### 9. What is standard, and what LIT_REVIEW.md holds

Standard: the Newton–Kantorovich theorem and the radii-polynomial method that organizes its constants (Day, Lessard and
Mischaikow, SIAM J. Numer. Anal. 45 (2007) *(volume and pages from memory, unverified)*; Hungria, Lessard and Mireles
James, Math. Comp. 85 (2016), the analytic setting *(publication date 9 March 2016 seen in the MaRDI record; volume and
pages unverified)*); Lohner-type enclosures of ODE flows (Lohner, in Computational Ordinary Differential Equations,
Clarendon Press, Oxford, 1992 *(from a citing paper, unverified)*); the weighted ℓ¹ algebra norm. These entries were
looked up by search on 2026-12-22 and are not in [LIT_REVIEW.md](LIT_REVIEW.md). What LIT_REVIEW.md holds: Reiterer and
Trubowitz (CMP 368, 143 (2019), arXiv:1203.3766) as the computer-assisted incumbent (its lines 185–207), Baldomá,
Capiński, Guardia and Seara (J. Nonlinear Sci. 33 (2023)) as the precedent for a computer-assisted Stokes constant, and
Newton–Kantorovich through Keller §2.23–2.24 (line 1863). I did not read the radii-polynomial papers beyond their
abstracts, so no claim above leans on their contents. The two radii-polynomial papers go into LIT_REVIEW.md
once their entries are verified.

### 10. Reproduction, run times, forecasts and discrepancies

```
python3 solver/lit_gaps_dss/slaving_review.py                                   # part A, 14 checks, exit 0
python3 solver/lit_gaps_dss/slaving_review.py --fast=1 --mutate=qmax            # exit 1 (also nyq, nomean, strip0, signc, rho, centre, unreduced)
python3 solver/lit_gaps_dss/slaving_review.py --part=map --Ds=250,1000,4000,32000      # part B, 8 checks, exit 0
python3 solver/lit_gaps_dss/slaving_review.py --part=map --Ds=250,1000,4000,32000 --mutate=weightC   # exit 1 (also xder, theta, gauge)
cd solver/factored_s && python3 band0_s.py STATE.npz --mobius ../inner_large_d --K 230 --hmob 1      # D 1000 138, 4000 137, 32000 136
```

The states are the form-S states of SLAVING_BOUND.md §5, read from `~/states/`. Part A takes 140 s on one
process at nice 10 with other jobs running (2026-12-22 04:06 to 04:08 UTC); part B takes 1 s. The twelve controls of
section 4 were run again after the last edit of the script, each exit 1 (part A with `--fast=1`); the unmutated runs
exit 0. `band0_s.py` took 5 min at D 1000 on one process; the D 4000 and D 32000 runs ran beside it and finished within
10 min. The logs and the forecast with its scoring are in `I1128-review/`.

R1 to R6 are corrected in SLAVING_BOUND.md; the table of section 3 quotes the text before that.

**Discrepancies.** (1) The remark after Lemma 1 (R1). (2) The note's "holds in all 54 solves" is
right (my 54). (3) SLAVING_BOUND.md §5 says the states' M is 32 up to D 519 and 48 above, and `kfreeze` is 31, 31, 23 at
D 250, 1000, 4000 here (meta): the released harmonics are not M. (4) LARGE_D_FACTORED.md §1 says any layout imposing
analyticity at the horizon carries Taylor orders up to about n; FACTORED_FORM_S.md §5 and §8 find A₀ alone, of order
138, meets the converged states for D ≥ 280. They are consistent only because the band's amplitude is zero at a
solution; for a Newton step off the solution the band's Δ-derivative is large (|w| = 10^{−5.55} in U at D 250,
FACTORED_FORM_S §9), which is why Step 1's stop rule asks that Newton return Δ. (5) The theta spread bar (10%) and the
gauge tolerance (10⁻³) were set after a first look (6% and 8×10⁻⁵ observed); the weights' 25% and the forecast's 10%
were fixed before.
