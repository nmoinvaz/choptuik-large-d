# SECOND_EXISTENCE_D4: what a proof that solution 2 exists at D = 4 would take (#1326)

Written by Claude under Nathan Moinvaziri's direction.

**Verdict.** The best road to a proof that solution 2 exists at D = 4 is the method that Hernanz used for solution 1:
validated flow on light rays, shooting, and a Newton-Kantorovich test. **The test does not close yet.** This note
computed its constants without the part of K₂ that comes from the unknown period. That part is 99 % of K₂ at 280 groups,
and with it the test fails by a factor of 3.5, or 57 with the rounding margin of S
([SECOND_EXISTENCE_D4_matrix.md](SECOND_EXISTENCE_D4_matrix.md)).

1. The other numbers were computed for both solutions, and they close for solution 2 (*numerical evidence*).
   For solution 1 the same programs give numbers compatible with the published proof. One part of a constant is left
   (section 6).
2. The cost is about 90 CPU hours in double precision and 4 GB, counted from a timed pilot. The review puts it at 90 to
   500, since 140 shooting groups may not be enough and 280 pass by little. It is about 700 if every matrix product has
   to be done in two doubles.
3. The reason is the clock. In the time in which the flow is regular on the past light cone, half an echo of solution 2
   is only 23 % longer than that of solution 1, not 2.23 times.
4. The method of Reiterer and Trubowitz would need seven times the unknowns and more than 10⁵ CPU hours.
5. A first piece is *certified* by our programs. An independent review
   ([SECOND_EXISTENCE_D4_review.md](SECOND_EXISTENCE_D4_review.md)) lets both statements stand, the second with two
   reservations: its rounding rests on a margin of 10⁻⁹ per operation, and that its comparison flow bounds the
   linearized one is tested at one state. The stored orbit solves the equations up to 10⁻²⁶ on a complex neighborhood of
   the light ray. Data of degree above 400 and norm 1 are below 5.4×10⁻⁶ after half an echo of the linearized flow. **No
   solution is certified by this.**

## 1. The four roads

What is known. Solution 1 at D = 4 has two independent computer-assisted proofs: Reiterer and Trubowitz (RT,
arXiv:1203.3766) and Hernanz (technical report, 22 December 2026, unrefereed). Gonçalves (preprint, 23 December 2026)
repeats RT's proof at D = 5. Solution 2 has none at any D below 100.

| Road | What has to be bounded | Cost for solution 1 |
|---|---|---|
| **Series in both variables** (RT): Fourier × Chebyshev coefficients in a weighted ℓ¹ norm, weights (65/64)^m (5/4)^n | the residual L₃ of the stored solution; an approximate inverse of a 654,375 × 654,375 matrix, its defect ≤ 2⁻¹⁶ and its norm L₆ = 258; the columns outside that block, at most L₄ = 5/8 < 1; the same for the constraints | "a few thousand CPU hours" (RT); 8,706 CPU hours at D = 5 (Gonçalves), 5,309 of them for the inverse |
| **The same on a collocation grid** (our [EXISTENCE_LOW_D.md](EXISTENCE_LOW_D.md)) | Y, Z, C of a dense block | does not close at any block that fits in 24 GB: Z = 3.5 to 5.5 |
| **Flow on light rays** (Hernanz): data on outgoing rays evolve by ∂_σ x = ∂_s((1 − s)x) + N(x), an echoing solution is x(σ + T) = J x(σ); 35 shooting groups and a Newton-Kantorovich test | the defect ε of the stored orbit; the inverse S of the shooting matrix; the change K₂ of its derivative; Z₁, what the reduction to degree k₁ leaves out; 4 S² K₂ ε ≤ 1 and Z₁ < 1 | about 9 processor hours on a laptop |
| **Our certificates of large D** ([A_all.md](../proof/A_all.md)): one power series in s, all harmonics at once | Z, C of the series' coefficient space | 7 to 90 minutes each, but the series does not reach D = 4 ([A_all_spacetime.md](../proof/A_all_spacetime.md) 3); lowest D certified: 100 |

**The last road is out** before any computation: its series has to converge up to the light cone and does not at low D.

**Why solution 2 is harder, road by road.**

- *Series in both variables.* The fields are larger and need more harmonics (96 points in time against 48 for the stored
  states). The tail outside the block falls like 1/m and 1/n and is multiplied by the norm L₁ of the solution's fields,
  so the block must grow with L₁ in both directions, and the cost of a column with the block.
- *Flow on light rays.* The period is not the trouble. In the time σ = −ln(−u) of this road, u the coordinate that is
  regular on the past light cone, half an echo lasts T = 2πμ. That is 1.0575 for solution 1 and 1.3045 for solution 2,
  23 % longer and not 2.23 times. The trouble is growth. The three growing modes enter S. Above all, the proof bounds
  what the reduction to polynomials leaves out by a positive comparison flow (Hernanz calls it the majorant), which
  grows by e^29 per half echo for solution 1, against a true growth of about 10³. The fields of solution 2 are 1.5 to 2
  times larger (at the center max \|Ψ\| is 3.69 against 2.48 and max \|W\| 4.61 against 2.25), and the exponent of that
  flow grows with them.

### Forecast, written before any of section 2 was computed (2027-01-01 03:33 UTC)

| quantity | solution 1 | forecast for solution 2 |
|---|---|---|
| decay of the orbit's Chebyshev coefficients, per degree | 0.49 (ours) | 0.25 to 0.35 |
| largest multiplier over half an echo | 100.15 (published) | about 4×10⁴, from the rates at D = 4.13 |
| S, measured on polynomials | 3.2×10³ (ours) | 10⁵ to 10⁷ |
| K₂, measured | 7.5 (ours) | 50 to 500 |
| ln of the majorant's growth, general data | 29.0 (published) | 70 to 90 |
| the same, data concentrated at the edge of the ellipse | 10 (published) | 25 to 35 |
| degree k₁ of the reduction / degree n_c of the matrices | 300 / 400 (published) | 500 to 700 / 800 to 900 |
| cost of the flow road | 9 h (published) | 100 to 300 h in double precision, ten times more if double precision fails |
| cost of the series road | 2,000 to 8,700 h (published) | above 10⁵ h |
| verdict | | go by the flow road, 70 % |

## 2. The deciding numbers

**Verdict of this section** (*numerical evidence*). On the flow road the numbers of this section close for solution 2,
with room. K₂ lacks the part from the unknown period here (see the verdict above). The part that no computer matrix
covers falls below 1 at degree 300 and below 10⁻⁵ at degree 400, against degree 300 in the published proof for solution
1. The series road would need a block seven times as large and 10⁵ CPU hours or more.

![What a cut at a degree leaves out, solutions 1 and 2](../solver/rt/data/exist2_tail.svg)

### The flow road

Solution 1 is the known case. Each number of ours has to be compatible with the published proof before the same program
is believed for solution 2.

| quantity | solution 1, published | solution 1, ours | solution 2, ours |
|---|---|---|---|
| T, half an echo in the time −ln(−u) | 1.0575045656 | 1.0575045657 | 1.3044723718 |
| largest multipliers | 100.15, e^T, 1 | 100.1535, 2.8792, 1.0000 | 64392, 878.34, 72.443, 3.6857, 1.0000 |
| all others below | 0.6 | 0.348 | 0.272 |
| decay of the orbit's coefficients, per degree | | 0.49 | 0.40 |
| S, 35 groups (solution 2: also 140, 280) | ≤ 7.84×10⁵ | 3.1×10⁴ | 6.4×10⁴ (2.6×10⁵, 5.1×10⁵) |
| L, 35 groups (solution 2: also 140) | "several hundred" | 410 to 590 | 4.3×10⁶ (2.5×10⁴) |
| largest ball ρ on which the bounds hold, and K₂ = 2L/ρ there | 10⁻⁵ used, K₂ ≤ 2.5×10⁹ | 10⁻⁴, 1.2×10⁷ | 5.6×10⁻⁷, 1.4×10¹¹ with 140 groups; 3.2×10⁻⁶, 4.2×10⁹ with 280 |
| ln of the comparison flow's growth, any data | 29.0 | 27.0 to 27.8 | 54.2 to 56.3 |
| the same, data at the edge, degree 300 (solution 2: 400) | 10 | 9.4 to 10.0 | 32.0 to 36.1 |
| left out above k₁ | 1.5×10⁻⁹ at 300 | 1.7×10⁻¹⁰ to 5.1×10⁻¹⁰ | 2.8×10⁻⁸ to 3.1×10⁻⁶ at 400 |
| k₁ / n_c | 300 / 400 | 300 / 400 | 400 / 500 or 550 |
| Z₁, must be below 1 | ≤ 3.1×10⁻² | 1.1×10⁻⁷ | 3×10⁻⁴ with the float estimate of the tail, 5×10⁻³ with the certified one |
| rounding of double precision alone in Z₁, multiplied in first or not | | 4×10⁻⁸ or 4×10⁻⁷ | 2.7×10⁻⁴ or 4.9×10⁻² |

What the rows are:

- *T, multipliers.* Half an echo in this time, and the eigenvalues of the linearized flow over half an echo. Two belong
  to the coordinates (e^T and 1). One is left for solution 1 and three for solution 2. That is the count of growing
  modes known from other programs, here by a new one.
- *S* bounds the inverse of the shooting matrix, summed as the proof sums it. Ours is the part on polynomials, without
  the error terms of the published bound.
- *L* is the growth of the comparison flow over one shooting group. It sets K₂, so more groups are needed for solution
  2.
- *The ball.* Hernanz's Lemma 21 by numbers (`cone_ball.py`, float64): on every group the comparison flow is run from
  data of size ρ, each coefficient is raised by twice the differences that this allows, and the second run has to stay
  below twice the first. His K₂ also holds a term from the change of T, which ours leaves out.
- *Left out above k₁.* The comparison flow started from T_m / cosh(0.215 m) for m above k₁, after half an echo.
- *Z₁* has four parts: what is left out above k₁, what the cut at n_c discards on the way, the rows above k₁, and
  rounding. The rounding part counts the entrywise bounds of a real substep (section 3) and multiplies the approximate
  inverse in before absolute values are taken, so that the growing modes cancel.

**The defect** is no obstacle. The test is 4 S² K₂ ε ≤ 1. Here ε is the largest residual of section 4 times the length
of a group times L. The published S for solution 1 is 25 times ours, so the last column takes S 25 times larger.

| groups | S | K₂ | ε of the stored orbit | ε allowed, with our S | ε allowed, S 25 times larger |
|---|---|---|---|---|---|
| 140 | 2.6×10⁵ | 1.4×10¹¹ | 3.4×10⁻²⁴ | 2.8×10⁻²³ | 4.5×10⁻²⁶ |
| 280 | 5.1×10⁵ | 4.2×10⁹ | 3.0×10⁻²⁵ | 2.3×10⁻²² | 3.7×10⁻²⁵ |

With 280 groups the stored orbit is good enough even then. With 140 it needs about 20 more degrees in windows 110 to
140. That costs minutes.

**Two resolutions.** The orbits of degree 80 and 100 (time steps 0.003 and 0.002), the comparison flow on 400 and 800
cells and the map with 4 and 2 steps per window give the same multipliers to 6 digits, the same growth exponents to
0.06, and the same Z₁ to two digits, once the rounding noise of the float64 orbit is cut at 10⁻¹¹. Without that cut the
part that n_c discards comes out too large (0.8 at k₁ = 400), because noise in the last coefficients is carried upward
in degree.

### The series road

| | solution 1, published | solution 1, ours | solution 2 |
|---|---|---|---|
| norm of the fields, weights (65/64, 5/4) | 14.43 | 14.425 | 63.4 |
| L₁, their bound of the quadratic term | ≤ 10.5 | 10.14 | 38.4 |
| K₂ = 18/μ | ≤ 107 | 106.9 | 86.7 |
| block with the same bound outside it | 250 × 750 | 242 × 726 | 873 × 2124 |
| the same with the best weight of n | | | 722 × 1757 (weight 1.2) |
| unknowns | 654,375 | 6.1×10⁵ | 4.4×10⁶ |

The blocks of the last two columns are their estimate K₃ M₃ solved for the size, not a computation. Solution 2 needs at
least 6.8 times the columns, and each column costs about as much more. From 2,000 to 8,700 hours that gives 10⁵ to 4×10⁵
CPU hours before the larger inverse is counted. This road is a no.

### Forecast and result

| quantity | forecast | result |
|---|---|---|
| decay of the coefficients, per degree | 0.25 to 0.35 | 0.40 (solution 1: 0.49) |
| largest multiplier | 4×10⁴ | 6.44×10⁴ |
| S, measured on polynomials | 10⁵ to 10⁷ | 1.0×10⁴, better |
| K₂, measured | 50 to 500 | 125 |
| ln of the growth, general data | 70 to 90 | 54.2, better |
| the same, data at the edge | 25 to 35 | 32.0 at degree 400 |
| k₁ / n_c | 500 to 700 / 800 to 900 | 400 / 500 to 550, better |
| cost of the flow road | 100 to 300 h, ten times more if double precision fails | 90 to 500 h, eight times more if it fails |
| series road | above 10⁵ h | 10⁵ to 4×10⁵ h |

## 3. Verdict: go, by the flow on light rays

**Go** (*numerical evidence*, one program of ours, calibrated on a published proof). The norm is the one of that proof:
functions of s analytic on the ellipse with the foci −1/4 and 21/20 and η = 0.215, in the sum of absolute Chebyshev
coefficients times cosh(0.215 m).

| | solution 1, published | solution 2 |
|---|---|---|
| stored orbit: degree, order in time, bits | 352, 54, 256 | 320 to 400, 42 to 52, 256 on 140 windows (section 4) |
| shooting groups | 35 | 140 |
| reduction to degree k₁, matrices of degree n_c | 300, 400 | 400, 500 to 550 |
| size of the matrices | 802 | 1002 to 1102 |

**The cost,** from a timed pilot of the hardest block, the propagator of one substep with its entrywise error bounds
(`solver/rt/data/exist2_pilot.csv`, one core of an i7-7700 at about 20 Gflop/s, other jobs beside it):

| | size | one substep | memory | all windows |
|---|---|---|---|---|
| solution 1, n_c = 400, 70 × 8 substeps | 802 | 41 to 47 s | 0.5 GB | 6.6 to 7.6 CPU hours (published for the whole proof: about 9) |
| solution 2, n_c = 500, 70 × 8 substeps | 1002 | 105 to 138 s | 0.8 GB | 17 to 22 CPU hours |
| solution 2, n_c = 500, 70 × 16 substeps | 1002 | 83 s | 0.7 GB | 26 CPU hours |

The whole proof at n_c = 550, counted from these times on the same core:

| part | CPU hours |
|---|---|
| propagators of 140 windows of 8 substeps (26 at n_c = 500, a third more at 550) | 35 |
| products between all pairs of 140 nodes, with their bounds: 140³/6 triples of three matrix products (eight times that with 280 nodes, unless they are nested in two levels) | 50 |
| runs of the comparison flow with sources in each window, about 2 minutes each | 5 |
| the orbit, its defect and the bounds of the coefficient functions (done, section 4) | 1 |
| **sum** | **about 90, in 4 GB** |

Double precision is enough by our count. With the entrywise bounds of a real substep, rounding adds 0.049 to Z₁ for
solution 2 (4×10⁻⁷ for solution 1), and 2.7×10⁻⁴ when the approximate inverse is multiplied in before absolute values
are taken. The published error bounds for solution 1 are about 10³ times ours. With that loss the first way fails and
the second stays near 0.3. Matrix products in two doubles, each split into several ordinary products, would settle it at
about eight times the cost, 700 CPU hours.

**What could still stop it.** Nothing found here points to a number that cannot be repaired by size. The bounds on a
ball around the orbit (step 6 below), which multiply by L, looked like the weak place, since L is 50 times larger for
solution 2 even with 140 groups. They close, with a smaller ball and more groups (`solver/rt/data/exist2_ball.csv`):

| groups | solution 2: ρ | L | K₂ |
|---|---|---|---|
| 35 | 5.6×10⁻⁹ | 7.9×10⁶ | 2.8×10¹⁵ |
| 70 | 10⁻⁷ | 4.3×10⁵ | 8.5×10¹² |
| 140 | 5.6×10⁻⁷ | 3.8×10⁴ | 1.4×10¹¹ |
| 280 | 3.2×10⁻⁶ | 6.6×10³ | 4.2×10⁹ |
| solution 1, 35 | 10⁻⁴ | 590 | 1.2×10⁷ |

### What a proof has to establish

"Standard" means a textbook theorem. The others are in Hernanz's report, which no referee has checked, so each needs its
own proof and an independent review here.

| step | statement | kind |
|---|---|---|
| 1 | the field equations are equivalent to the flow of (q, W), and a solution of the flow gives a spacetime with a regular center | **not standard**, short; the equations are *checked symbolically* for every real D ([EXISTENCE_LOW_D.md](EXISTENCE_LOW_D.md) 2), the way back is not |
| 2 | the flow exists and is analytic on functions analytic in an ellipse, which the transport enlarges at a known rate | standard, apart from the rate |
| 3 | Newton-Kantorovich for the shooting equations | standard |
| 4 | the defect of a candidate for the cone functions bounds its error (Lemma 1) | elementary, proved in section 4 |
| 5 | profiles on the sets ξE, and the comparison flow (Lemmas 2 and 3) | **not standard**, proved in section 4 |
| 6 | the same bounds along the true trajectories near the stored one, on a ball of radius ρ (his Lemma 21) | **not standard**, the longest argument; not done here |
| 7 | the matrix of the linearized flow over half an echo with entrywise error bounds, composed between all pairs of nodes | **not standard** in its bookkeeping; rounding bounds of matrix products are standard |
| 8 | the inverse of the shooting operator from steps 5 and 7, low and high degrees apart (his Eqs. (41) to (47)) | **not standard** |
| 9 | the period Δ = 2T − 2 ∫ W(σ, 0) dσ, which tells the zero found from solution 1 | elementary |

## 4. First certified piece: the orbit solves the equations up to a small defect, and its high degrees die out

**Statement 1** (*certified* by one program, `cone_defect.py verify`, python-flint 0.9.0; the code has had no
independent review). Let x̄ = (q, W) be the function that the program makes from `solver/rt/data/exist2_orbit.json`: 140
windows of length T/140, T = 1.3044723718250876154435…, on each a polynomial in s and time, of degree 320 and order 42
on windows 1 to 104, 400 and 52 after. Its cone functions exist and are analytic on E, and

| | bound on E, over all times |
|---|---|
| \|∂_σ q − ∂_s((1 − s) q) − N_q(x̄)\| | 9.7×10⁻²⁷ |
| \|∂_σ W − ∂_s((1 − s) W) − N_W(x̄)\| | 2.7×10⁻²⁷ |
| jumps between windows | 0 |
| \|(−q, W)(T) − (q, W)(0)\| | 1.1×10⁻³⁰ |

The residual is largest on window 128 and below 2×10⁻³⁰ on windows 3 to 104 (`solver/rt/data/exist2_defect.csv`). The
period of x̄ in proper time is 2T − 2 ∫ W(σ, 0) dσ = 7.69630852251415843787699027…. The stored period of solution 2 is
7.6963085225141584378769903, from another program in other coordinates.

**Statement 2** (*certified* by one program, `cone_tail.py`, from the bounds of statement 1's run; no independent
review). Let k > m and let v solve v′ = ∂_s((1 − s) v) + DN(x̄(σ)) v with v(0) = (T_k, 0)/cosh(0.215 k) or (0,
T_k)/cosh(0.215 k). Then on E

| m | bound of \|v(T)\|, both components |
|---|---|
| 350 | 1.7×10⁻² |
| 400 | 5.4×10⁻⁶ |
| 425 | 1.1×10⁻⁷ |
| 450 | 2.2×10⁻⁹ |

The same holds with coefficient functions that exceed those of x̄ by up to 10⁻⁶ of their bounds. So the part of the
linearized flow that no finite matrix covers is under control for solution 2 at degree 400: with the approximate inverse
of section 2 it adds 5×10⁻³ to Z₁.

Statement 1 is the defect that the Newton-Kantorovich test needs, and it is small enough by the estimate of section 2.
Statement 2 is its hardest entry, the infinite tail, along the stored orbit.

**Setting.** E is the closed ellipse with the foci −1/4 and 21/20 and elliptic coordinate η = 0.22. It contains the
center s = 0 and the past light cone s = 1 in its interior, and it is star-shaped about 0. s̄ is the largest \|s\| on E,
and ‖·‖ the supremum on E (and over the times of a window). A_j f(s) = s^(−j−1) ∫₀ˢ t^j f(t) dt. The integrals run along
the segment from 0 to s.

**Lemma 1** (Hernanz, Lemma 18). Let all functions be analytic near E.

- (a) Let Γ = exp ∫₀ˢ k. If ‖1 + ∫₀ˢ k y − y‖ ≤ d and ‖1 − ∫₀ˢ k z − z‖ ≤ d′, and G ≥ ‖Γ‖ ‖1/Γ‖, then ‖Γ − y‖ ≤ d (1 +
  s̄ ‖k‖ G) and ‖1/Γ − z‖ ≤ d′ (1 + s̄ ‖k‖ G). Such a G is any number with f(G) < G, if also f(M) < M for M = exp(2 s̄
  ‖k‖), where f(G) = (‖y‖ + d (1 + s̄ ‖k‖ G)) (‖z‖ + d′ (1 + s̄ ‖k‖ G)).
- (b) Let y be a polynomial, k = W − 2y, d = A₁[W + s (W y − Ψ² − y²)] − y, G ≥ ‖Γ‖ ‖1/Γ‖ for Γ = exp ∫₀ˢ k, a = ‖d‖ (1
  + s̄ ‖k‖ G/3) and b = s̄ G/3. If 4ab < 1, then ĉ = A₁[W + s (W ĉ − Ψ² − ĉ²)] has a solution analytic on E with ‖ĉ − y‖
  ≤ 2a.
- (c) Let a₀ = exp ∫₀ˢ ĉ, c = s ĉ, G ≥ ‖a₀‖ ‖1/a₀‖. If y = A_j[g − ℓ c y], then ‖y − z‖ ≤ ‖A_j[g − ℓ c z] − z‖ (1 + ℓ
  ‖c‖ G^ℓ/(j + 1)) for every z.

*Proof.* (a) e = Γ − y solves e = δ + ∫₀ˢ k e with ‖δ‖ ≤ d, so e(s) = δ(s) + ∫₀ˢ (Γ(s)/Γ(t)) k(t) δ(t) dt. The number G₀
= ‖Γ‖ ‖1/Γ‖ is at most M, and G₀ ≤ f(G₀) by the two bounds. f is convex, so f(x) < x on [G, M], and G₀ is not there. (b)
ĉ = y + e solves the equation when e = d + A₁[s (k e − e²)]. With u = e − d that is (s² u)′ = k s² u + s² (k d − e²), so
e is a fixed point of 𝒦(e) = d + s⁻² ∫₀ˢ (Γ(s)/Γ(t)) t² (k d − e²) dt. As ∫₀^\|s\| t² dt = \|s\|³/3, 𝒦 maps the ball of
radius 2a into a + 4a²b < 2a and contracts it by 4ab. (c) e = y − z and δ = A_j[g − ℓ c z] − z give, for v = s^(j+1) (e
− δ), v′ = −ℓ ĉ (v + s^(j+1) δ), so e = δ − ℓ s^(−j−1) ∫₀ˢ (a₀(t)/a₀(s))^ℓ c(t) t^j δ(t) dt. ∎

`cone_defect.py verify` applies it in the order ĉ, χ, a₀, β, Z, M̂ to polynomials in time and s with ball coefficients.
What a product has above the stored degrees goes into the rest with \|T_n\| ≤ cosh(0.22 n) on E. Since ĉ is analytic on
E, a₀ has no zero there and N(x̄) is defined.

**Lemma 2** (profiles; Hernanz, Lemma 19). For f analytic near E let p_f(ξ) = sup of \|f\| on ξE, 0 ≤ ξ ≤ 1, a
nondecreasing function. Then p_(fg) ≤ p_f p_g. p of A_k f at ξ is at most ξ^(−k−1) ∫₀^ξ t^k p_f dt. If y = A_k[f + g y]
with g/s analytic, and P ≥ ξ^(−k−1) ∫₀^ξ t^k (p_f + p_g P) dt, then p_y ≤ P. Let S(t) f(s) = e^(−t) f(1 − e^(−t) (1 −
s)) be the transport, and let the ellipse grow from η to η′ in the time t at most at the rate of its flow, which is the
least value over θ of

```math
\upsilon(\eta)=\frac{h\sinh\eta\cosh\eta-(1-s_c)\sinh\eta\cos\theta}{h(\sinh^2\eta+\sin^2\theta)},\qquad s_c=\tfrac25,\ h=\tfrac{13}{20}.
```

Then the profile of S(t) f on the larger ellipse is at most e^(−t) p_f(d(ξ)), 1 − d = (1 − ξ) (1 − (1 − e^(−t)) g₁), g₁
the gauge of s = 1 in the smaller one.

*Proof.* θs lies in θξE for s in ξE, which gives the second claim, and Picard's iterates give the third. The maps
inverse to c_t(s) = 1 − e^(−t) (1 − s) are the flow of s′ = s − 1. With s = s_c + h cosh ζ, ζ = η + iθ, the real part of
ζ′ = (h cosh ζ − (1 − s_c))/(h sinh ζ) is the quotient above. So c_t maps the larger ellipse into the smaller one. For s
= ξ s′ with s′ on the larger one, c_t(s) = ξ c_t(s′) + (1 − ξ) (1 − e^(−t)), and the gauge is convex. ∎

**Lemma 3** (one step; Hernanz, Lemma 20). Let v′ = ∂_s((1 − s) v) + B(t) v on a time step of length τ, and let B̄ be DN
with every coefficient function replaced by a bound of its profile, every A_k by the operator of Lemma 2 and every sign
by +. Write (𝖳P)(ξ) = P(d(ξ)). If P ≥ p_v at the start and Q ≥ 𝖳P + τ 𝖳B̄Q, all nondecreasing, then p_v ≤ Q during the
step, and at its end p_v ≤ e^(−τ) 𝖳P + τ 𝖳B̄𝖳P + ½ τ² 𝖳B̄𝖳B̄Q.

*Proof.* Duhamel's formula and Lemma 2 give p_v(t) ≤ 𝖳P + ∫₀ᵗ 𝖳B̄ p_v. The iterates of this inequality stay below Q and
converge to v. Then p_v(t) ≤ 𝖳P + t 𝖳B̄Q, inserted once more. At the end the first term carries the factor e^(−τ). ∎

`cone_tail.py` carries P as a step function on about 2,000 cells of gauges, which move with the transport, so that the
main term needs no interpolation. Its formula for B̄ is the one that gives DN with the true signs (its selftest, next
section).

**What this is not.** No solution is certified. Steps 6 to 8 of the list are missing: the bounds hold along the stored
orbit and for coefficient functions within 10⁻⁶ of its own, not yet for the true trajectories near it, and the finite
matrix has no rigorous error bounds.

## 5. Checks

Each row can fail, and the last column shows it failing.

| check | result | control |
|---|---|---|
| `cone_rts.py`: the stored solution satisfies the flow's equation | 3.5×10⁻⁵ of 86 at degree 60; Newton's method then moves T by 9×10⁻⁹, the error of its time steps | `--mutate=sign`, `parity` exit 1 |
| `cone_majorant.py` against the published growth of solution 1 | 27.0 (27.8 rounded up) against 29.0; 10.4 to 10.7 over an eighth against 11; 9.4 to 9.7 at the edge against 10 | with `--expect`, `--mutate=sign` and `jump` exit 1 |
| `cone_linear.py --selftest ../../../choptuik-large-d-raw2/I1326-exist2/s2_n80_h3.npz`: DN and the flow over one group against `cone_core.py` | 4×10⁻¹³ and 4×10⁻¹⁰ | `--mutate=ak`, `semi`, `sign` exit 1 |
| `cone_pilot.py --do 8` against Runge-Kutta steps | 6×10⁻⁹ and 4×10⁻⁸ for solutions 1 and 2 | `--mutate=order` exits 1 |
| `rt_road.py` against the published norm | 14.425 against 14.426 | `--mutate=weight`, `parity` exit 1 |
| `cone_tail.py --selftest ../../../choptuik-large-d-raw2/I1326-exist2/s2_n100_h2.npz`: the formula with its true signs is DN | 2×10⁻¹³; with any one of the 23 functions left out at least 4×10⁻³ | the same loop |
| the same, \|DN v\| ≤ B̄ \|v\| on 160 random v | largest ratio 0.49 | `--mutate=small` (bounds × 0.6) exits 1 at 1.53 |
| `cone_tail.py` for solution 1, float profiles | 5.1×10⁻¹⁰ above degree 300 against the published 1.5×10⁻⁹ | on the certified profiles of solution 2, `--bar 1e-4`: exit 0, and 1 with `--mutate=coef`, `trial`, `rate`, `degree` |
| `cone_ball.py` in the published case, solution 1 with 35 groups at ρ = 10⁻⁵ | closes | `--mutate=once` exits 1 |
| `cone_defect_check.py`: the residual of the stored orbit at ten points of one ray, by closed forms and Taylor steps in s | at most 2×10⁻⁴⁹, 2×10⁻⁵⁹ and 4×10⁻⁵⁹ in windows 1, 40 and 128 | `--mutate=field`, `ray` (a factor 1 + 10⁻¹⁵) exit 1 at 3×10⁻¹⁴ and 3×10⁻¹³ |
| the period of the stored orbit against the stored period | equal to all 26 digits that are stored | |
| `cone_defect.py verify` | section 4 | `--mutate=coef`, `term`, `time`, `cone` (changes of 10⁻¹⁵) exit 1 on window 1; the unchanged run gives the same 7.2×10⁻²⁸ there on a second machine (x86) |

The two selftest commands run from `solver/rt`. Their orbits are in folder `I1326-exist2` of
choptuik-large-d-raw2, commit 45307c86, cloned beside the checkout with
`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`.

What the programs share with the published proof: the equations, the norm, the two lemmas on profiles and the list of
terms, all typed again from its text. No program of it was read or run. What our programs share with each other:
`cone_core.py`.

## 6. Not decided

- **Whether the error bounds of a real proof stay as close to the true sizes as ours.** Our Z₁ for solution 1 is 10⁵
  times below the published bound, since ours counts only what was computed to be there. The same loss at n_c = 500
  would break solution 2. At n_c = 550 the part that the cut discards falls from 3×10⁻⁵ to 2×10⁻¹², which leaves the
  room (`solver/rt/data/exist2_linear_bounds.csv`), but no run with full bounds was made.
- **The part of K₂ that comes from the change of T.** It loses a derivative, is bounded by Cauchy's estimate between two
  ellipses, and makes most of the published K₂. We did not compute it.
- **The number of growing modes of solution 2.** Three multipliers were computed besides e^T and 1. A certified count
  needs the homotopy of Hernanz's section 6, at the same size of matrix, and was not looked at.
- **The best ellipse.** With η = 0.26 in place of 0.22 the part above degree 300 falls from 0.27 to 0.0022, which would
  save about 50 degrees. Not optimized.
- **Solution 3.** Its T is 1.3155, nearly that of solution 2, and its fields are 1.5 times larger again. Not run.

## 7. Reproduce

The states s1_D4_M48.rts and s2_D4_M96.rts are in the raw-data repository, folder I1326-quiet-mm5. Logs, orbits and the
bounds of the coefficient functions: raw I1326-exist2 ea945b43. From `solver/rt`:

```
python3 cone_rts.py s2_D4_M96.rts s2_n80_h3.npz --n 80 --h 0.003 --newton 4      # the orbit, from a stored solution
python3 cone_closing.py s2_n80_h3.npz --h 0.003 --kmax 55 --k1 20,30,40,50,55 --csv data/exist2_closing.csv
python3 cone_majorant.py s2_n80_h3.npz --label 2 --m 200,300,350,400,450,500,600 --groups 35,140 --csv data/exist2_majorant.csv
python3 cone_linear.py s2_n80_h3.npz --nc 500 --k1 350,375,400,425 --S --cut 1e-11 --label 2 --csv data/exist2_linear.csv
python3 cone_pilot.py s2_n80_h3.npz --nc 500 --label 2 --save ratio2.npz --csv data/exist2_pilot.csv
python3 rt_road.py s1_D4_M48.rts s2_D4_M96.rts --scan --csv data/exist2_series_road.csv
python3 plot_exist2.py --check
```

The certified piece (section 4). The check runs in parts, since the last windows need more degrees. They took about 75
minutes in all on two cores of a laptop (Apple M5):

```
V="python3 cone_defect.py verify data/exist2_orbit.json --bar 1e-26"
$V --first 0   --last 73  --extra 160:16:80  --profiles a.npz --csv a.csv
$V --first 73  --last 104 --extra 100:10:60  --profiles b.npz --csv b.csv
$V --first 104 --last 118 --extra 160:16:80  --profiles c.npz --csv c.csv
$V --first 118 --last 129 --extra 240:24:100 --profiles d.npz --csv d.csv
$V --first 129 --last 140 --extra 240:24:100 --profiles e.npz --csv e.csv      # with the closing error and the period
python3 cone_tail.py a.npz,b.npz,c.npz,d.npz,e.npz --m 300,350,400,450 --bar 1 --label 2 --csv data/exist2_tail.csv
```

`data/exist2_defect.csv` is the five tables one after another.
