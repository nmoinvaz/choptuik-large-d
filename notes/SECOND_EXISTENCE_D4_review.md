# SECOND_EXISTENCE_D4_review: an independent review of the first certified piece for solution 2 at D = 4 (#1326)

Branch wip/i1326-existrev, made from wip/i1326-exist2 at 58e9fcc23. The note under review is
[SECOND_EXISTENCE_D4.md](SECOND_EXISTENCE_D4.md). Times are UTC, read from `date -u`. Started 2027-01-01 06:49.

## 1. My derivation of the flow (written before reading section 3 of the note)

Sections 1 and 2 of the note were read first. Nothing from section 3 on, and no code, had been read when this was
written. Programs: `solver/rt/exrev_eqs.py` (sympy, checks every equation below except the scale-free rewriting; its
controls `--mutate=sign` and `--mutate=mass` exit 1).

### 1.1 Field equations

Spherical massless scalar field, D = 4, metric ds² = −Ω² du dv + r² dΩ₂, field equations R_ab = 2 ∂_aφ ∂_bφ. Here
u = const are outgoing rays and v = const ingoing rays, the center is u = v, and c = ln Ω.

| id | equation | source |
|---|---|---|
| E1 | r φ_uv + r_u φ_v + r_v φ_u = 0 | wave equation |
| E2 | r r_uv + r_u r_v + Ω²/4 = 0 | R_θθ = 0 |
| E3 | r_vv − 2 c_v r_v + r φ_v² = 0 | R_vv = 2 φ_v² |
| E4 | r_uu − 2 c_u r_u + r φ_u² = 0 | R_uu = 2 φ_u² |
| E5 | c_uv = −r_uv / r − φ_u φ_v | R_uv = 2 φ_u φ_v |
| E6 | m = (r/2)(1 + 4 r_u r_v / Ω²) has m_v = −2 r² r_u φ_v² / Ω² and r_uv = −m Ω² / (2 r²) | E2, E3 |

### 1.2 Chart and clock

Gauge: Ω = 1 at the center, so u is the proper time of the center (the only freedom left in (u, v) is u → f(u),
v → f(v), and this fixes f up to a constant). The accumulation point P is u = v = 0. Its past light cone is the
ingoing ray v = 0.

Let ε = −u = e^{−σ} and s = (v − u)/(−u), so that v = −ε(1 − s). Then s = 0 is the center and s = 1 is the cone, on
every outgoing ray. Then ∂_v|_u = ε⁻¹ ∂_s and ∂_u|_v = e^σ [∂_σ − (1 − s) ∂_s]. Along an ingoing ray
ds/dσ = −(1 − s): data drift toward the center, and the cone s = 1 is a fixed line. A function analytic at s = 1
stays analytic under the drift, and a piece (1 − s)^p dies as e^{−pσ}.

Scale-free fields (all dimensionless):

| symbol | definition |
|---|---|
| Ψ | φ_s = ε φ_v |
| W | ε φ_u |
| R | r/ε |
| A | R_s = r_v |
| B | r_u |
| E | c_s = ε c_v |
| M | m/ε |
| N | 1 − 2M/R |

### 1.3 Ray equations (s from the center)

```math
R_s = A,\quad A_s = 2EA - R\Psi^2,\quad \Omega_s = E\Omega,\quad M_s = \frac{R^2 N \Psi^2}{2A},\quad
B = -\frac{\Omega^2 N}{4A},\quad (RW)_s = -B\Psi
```

Center data: R(0) = 0, A(0) = Ω(0)/2 = 1/2, M(0) = 0, W(0) = Ψ(0), Ω(0) = 1. The last ODE is E1 written with the
integrating factor R, so W is an average of Ψ weighted by −B. N and B need M/R, which is an average of Ψ² weighted
by R². The ODEs are regular singular at s = 0 and regular on [0, 1], where A > 0 and N > 0.

### 1.4 The flow

From φ_σ = (1 − s)Ψ + W (the transport identity) and E1, E5:

```math
\Psi_\sigma = \partial_s\big((1-s)\Psi\big) + W_s,\qquad
E_\sigma = \partial_s\big((1-s)E\big) - \frac{B_s}{R} - W\Psi,
```

with W_s = −(BΨ + AW)/R and B_s = −Ω² M/(2R²). So x = (Ψ, E) obeys x_σ = ∂_s((1 − s) x) + N(x), where N is a
nonlocal functional through the ray equations. Nothing else is evolved: R, A, Ω, M, B, W are read off from x by
integrating from the center. (Had A been taken as a state variable, its transport would have been (1 − s)∂_s
without the −x term; the −x is a property of the weight ε⁻¹ of Ψ and E.)

Half-period symmetry: φ → −φ sends Ψ → −Ψ, W → −W, and leaves E, R, A, B, M, Ω unchanged. So J = diag(−1, +1).
A DSS orbit is x(σ + T) = J x(σ), and the metric functions have period T, the field 2T.

### 1.5 Regularity

- **Center.** The drift leaves the domain at s = 0: no boundary condition can or need be imposed. Regularity is carried
  by the ray ODEs (W(0) = Ψ(0), A(0) = 1/2) and by the evenness of the fields in r. Evenness of Ω in r, together with
  Ω = 1 at the center, gives c_u = c_v = 0 there, that is E(0) = 0. Expanding E5 at the center gives a second
  condition, E_s(0) = (2/3) Ψ(0)² (from W(0) = Ψ(0) and Ω² M/(2R³) → Ψ(0)²/3, see 1.6). These are conditions on x
  that the flow must preserve. Whether it does is not automatic, since the ray equations used only a subset of the
  field equations.
- **Cone.** No condition: the ray ODEs are regular at s = 1 and the transport has a fixed point there. The cone enters
  only through the function space (analytic in s on a neighborhood of [0, 1] that contains s = 1), and through the
  ODE x_σ(1) = −x(1) + N(x)(1) on the cone itself.

### 1.6 Comparison with the note (after reading section 3 and the code)

1. **Clock.** My first prediction was wrong. I had taken u as the proper time of the center (Ω = 1 at s = 0), which
   makes T equal to half the echoing period Δ/2. The note's chart is another one: u = −e^{−σ} and v = u(1 − s) with the
   same function f for both null coordinates, chosen so that the state x is analytic in s at the cone s = 1 (Koenigs
   linearization of the homothety there). In that chart Ω(σ, 0) is not constant: W(σ, 0) = 2E(0) ≠ 0, the scale of the
   center obeys d ln ℓ/dσ = −1 + W(σ, 0), and the period of the state T is not Δ/2. The proper time of the center per
   half period is T − ∫W(σ, 0) dσ. For solution 2 the note quotes T = 1.3044723718 and Δ = 7.6963085225
   (data/exist2_orbit.json and `cone_realD_check.py: scale_check`). The two are consistent only if ∫₀ᵀ W(σ, 0) dσ ≈ T −
   Δ/2, a negative number of about −2.54. `exrev_tail.py` computes it along the orbit (Simpson, dt = 0.0025, closing
   error 2.3e-4): ∫₀ᵀ W(σ, 0) dσ = −2.54368056 and T − ∫ = 3.84815293, against the note's Δ/2 = 3.84815426; the
   difference 1.3e-6 is the size of the orbit's closing error there. The regularity conditions E(0) = 0 and E_s(0) =
   (2/3)Ψ(0)² of 1.5 hold in the proper-time gauge only. In the note's gauge they become conditions on the Koenigs-gauge
   state that follow from the same expansion with Ω(σ, 0) ≠ 1.
2. **Variables.** W_note = 2E (E = c_s, c = ln Ω). Ψ = φ_s = A₁q, that is q = 2Ψ + sΨ_s. The flow of the note (x_σ =
   ∂_s((1 − s)x) + N(x) with x = (q, W)) is my flow (1.4) rewritten for q in place of Ψ: q_σ − ∂_s((1 − s)q) = −Ψ_s + 2F
   + sF_s with F = W_s (my W), which is the note's N_q, and W_σ − ∂_s((1 − s)W) = 2(−B_s/R − WΨ), which is N_W.
3. **Numerical comparison.** `solver/rt/exrev_flow.py` evaluates both right-hand sides on the stored x0 of window 0 on
   246 Chebyshev points (s > 0.08): the ray-ODE version (my R, A, Ω, M, B, W formulas by collocation) and `cone_core.N`.
   Largest relative difference: N_q 2.6e-11, N_W 3.2e-11. Its controls `--mutate=aeq|mass|nq|wp` all exit 1 (differences
   1.3, 1.1, 0.78, 0.78). Same equations, same averages. The center and cone regularity are in the function space only
   (see section 5).
4. **Near the center.** Not checked here: A = r_v and N = 1 − 2M/R stay positive along the orbit (it is what makes the
   division by A in the ray ODEs harmless). The note's Lemma 1 bounds 1/a on the ellipse (column `sup_1_over_a` of
   data/exist2_defect.csv, at most 2.3).

## 2. Claim A: the defect of the stored orbit

**Statement under review.** The stored orbit solves the flow x_σ = ∂_s((1 − s)x) + N(x) with a defect at most 9.7×10⁻²⁷
on the complex ellipse E_0.22 (foci −1/4 and 21/20, so s runs over the image of the Bernstein ellipse η = 0.22 of [−1/4,
21/20]) in all 140 windows, with a closing error x(T) − J x(0) of 1.1×10⁻³⁰.

### 2.1 What is enclosed

- The defect is a sup over all window times u ∈ [0, 1] and all s ∈ E_0.22, not over nodes. `cone_defect.py` keeps the
  defect as a polynomial in (u, s) with a scalar remainder. Its norm is Σ|c_n| cosh(0.22 n) over the Chebyshev degrees
  in s and a triangle inequality over u ∈ [0, 1], which bounds the sup on the ellipse.
- Every step of the claim-A enclosure (propagation of the cone functions, Lemma 1 for 1/a, the Riccati condition 4ab <
  1) is ball arithmetic in python-flint. The orbit file stores only x₀ and T as hex integers; the windows are rebuilt
  from them by `cd.walk`. No float enters the enclosure of claim A.
- Floats enter only in `Shells.bound`, used for the profile data of claim B (section 3): 1200 boundary angles, a
  maximum-principle argument and a Lipschitz margin. I read it in full and found it sound as a margin argument. It is
  not interval arithmetic.

### 2.2 My own evaluation

`solver/rt/exrev_defect.py` imports nothing from `cone_*.py`. It reads the polynomial rows of a window (from
`exrev_dump.py`, which calls `cd.walk`, so the window polynomials are the note's), and follows the ray s → τ s* from the
center by Picard-iterated Taylor steps in s (700 bits, 60 terms, 30 steps) for the ray ODEs of section 1.3. It forms N_q
and N_W from those, and the residual d_σ x − (1 − s) x_s + x − N(x) with d_σ = (N_w / T) d_u. It shares with the note
only the stored orbit and the window polynomials. The cone functions β, Z, χ, M̂, a are not used.

| window | points | my max q | note's bound q | my max W | note's bound W | exit |
|---|---|---|---|---|---|---|
| 1 | 3 angles, u = 0.5 (20 steps) | 2.6e-32 | 7.2e-28 | 3.6e-33 | 8.3e-30 | 0 |
| 40 | 5 angles × u ∈ {0, 1} | 1.8e-41 | 9.8e-39 | 7.9e-42 | 5.6e-39 | 0 |
| 105 | 5 angles × u ∈ {0, 1} | 8.5e-30 | 1.6e-29 | 1.8e-29 | 2.2e-29 | 0 |
| 128 (worst q) | 5 angles × u ∈ {0, 1}; and 2 points at 60 steps | 3.9e-30 | 9.6e-27 | 3.6e-29 | 2.7e-27 | 0 |
| 140 | 5 angles × u ∈ {0, 1} | 1.7e-33 | 9.8e-28 | 1.6e-33 | 1.1e-27 | 0 |

The angles are θ = kπ/4 on the upper half of E_0.22 (the conjugate half is the same by symmetry of real coefficients).
Data: `r1/def*.log`. Two things follow.

1. In no window does my value exceed the bound, so the bound is not contradicted.
2. In window 105 my value at ten points is 53% (q) and 82% (W) of the bound, so the enclosure is not loose there. In
   window 128 it is 0.04% (q) and 1.3% (W) of the bound. I cannot tell how close the sup over the whole ellipse is to
   the bound in window 105. This is where a sampled check is weakest.

Controls (`--mutate=`, each exit 1, window 1): `coef` (q row 3 scaled by 1 + 1e-20), `sign` (N_W sign), `window` (time
derivative of the next window), `mass` (M' without 1/A). The unmutated run exits 0. The B′ computed from the series and
from −Ω² M/(2R²) agree to 10⁻¹²⁶ or better in every window, which checks the ray-ODE solver itself.

### 2.3 Verdict on A

**Stands.** What stands is the statement about the stored orbit on E_0.22 and all u in a window, at the bound quoted. My
check is a sampled independent evaluation (ten points per window in five of 140 windows), with one shared input (the
stored orbit and window polynomials): it could fail but did not, and it is not a second enclosure. The closing error
1.1×10⁻³⁰ I did not recompute.

## 3. Claim B: high-degree data through the linearized flow

**Statement under review.** Unit data of degree above 400 (normalized by cosh(0.215 k)) are below 5.4×10⁻⁶ in the norm
Σ|c_n| cosh(0.22 n) after half an echo T of the linearized flow along the stored orbit. The certified rows of
`data/exist2_tail.csv` for solution 2 are:

| m | bound |
|---|---|
| 350 | 1.6459×10⁻² |
| 400 | 5.3931×10⁻⁶ |
| 425 | 1.0598×10⁻⁷ |
| 450 | 2.1715×10⁻⁹ |

### 3.1 The inequality, derived again

Write the linearized flow as v_σ = ∂_s((1 − s)v) + DN(x(σ)) v. Three facts carry the bound.

1. **Transport.** S(t) f(s) = e^(−t) f(1 − e^(−t)(1 − s)) maps a function analytic on the ellipse E_η (foci −1/4 and
   21/20) into one analytic on E_(η′) with η′ < η after the time in which the ellipse grows, and the growth rate is υ(η)
   = min over θ of the speed of the drift on the boundary. The gauge of a point s* is ξ = d(s*) = the smallest η-like
   parameter with s* ∈ E_ξ, and the drift gives d(ξ, t) = ξ + (1 − ξ)(1 − e^(−t)) g₁ (convexity of the gauge of an
   ellipse and the drift's fixed point s = 1 with g₁ the gauge of 1). I re-derived this from the segment [s, 1] and it
   holds. The schedule η₀ = 0.091165 → 0.22 over T is the integral of 1/υ; `exrev_eta.py` evaluates it on a grid of θ
   and the margin is +0.002731 (0.22 − the final ellipse reached). Control `--mutate=T` (T halved) gives −0.0493 and
   exits 1.
2. **Comparison flow.** DN is a sum of products of cone functions and A_k. With all signs positive and every cone
   function replaced by its profile majorant, B̄ = "DN with all signs +". The profile of A_k f at ξ is ξ^(−k−1) ∫₀^ξ t^k
   p_f(t) dt, which is monotone in p_f. So B̄ is monotone on nondecreasing profiles and dominates DN coefficientwise. I
   checked the signs of the 23 terms against `cone_core.py` at one state
   (`cone_tail.py --selftest ../../../choptuik-large-d-raw2/I1326-exist2/s2_n100_h2.npz`, from `solver/rt`, the orbit in
   folder `I1326-exist2` of choptuik-large-d-raw2, commit 45307c86: 2×10⁻¹³ against the
   derivative of `cone_core.N`).
3. **Lemma 3 (Duhamel step).** p(σ + h) ≤ S̄(h) p + ∫ S̄(h − t) B̄ p dt. The profile at the end of a step is bounded by
   the solution of the comparison flow by induction on Picard iterates (monotonicity again) and the iterates converge.
   The composition over windows goes first to last (σ increasing) and the part that falls from high degree to low degree
   goes through B̄'s low-degree rows, which are in the 23 functions. The order and the signs are right in the code
   (`cone_tail.py`: windows applied in the order of the orbit).

All three are sound. Two points the note leaves to the reader: (a) the step from the profile of the **sup** on E_η to
the **ℓ¹** coefficient norm uses Cauchy coefficient bounds with the weight cosh(0.215 n) against cosh(0.22 n) and the
geometric sum ksum = 2e^(−(k₁+1)·0.005)/(1 − e^(−0.005)) ≈ 54 at k₁ = 400, which is in `cone_linear.py`, not in the
note; (b) the flow is followed along the **stored** orbit only, which is right for the first piece, and the ball around
it is step 6.

### 3.2 Rounding

`cone_tail.py` carries a margin of 1 + 10⁻⁹ on every floating operation; it does not set the rounding direction. The
relative error of one operation is at most 2⁻⁵³ ≈ 1.1×10⁻¹⁶, so a margin of 10⁻⁹ covers it with seven orders to spare,
and a margin applied after each operation makes the argument sound for the profile values. It is a margin argument and
not an enclosure (an underflow, a cancellation in a difference, or a library function of unknown accuracy is not covered
by the 2⁻⁵³ figure). `Shells.bound` (for the profile data) is likewise float, with 1200 boundary angles and a Lipschitz
margin. I give it **needs a sentence** ("floating-point bounds with a relative margin 10⁻⁹ per operation; a verified run
with directed rounding is still to do").

### 3.3 Float64 runs of my own (`solver/rt/exrev_tail.py`)

Own Lawson-RK4 of the orbit and the linearized solution together (transport exact, by a matrix made from Chebyshev
interpolation; only N and its directional derivative come from `cone_core.py`, and `exrev_flow.py` compares that N with
my ray-ODE one). Data T_k/cosh(0.215 k) in q or in W, for n Chebyshev degrees, over T in steps of dt. A check that the
stepper linearizes the flow: the smooth data (T₃, T₂) against the difference of two nonlinear runs at ε = 10⁻⁸: 1.7×10⁻³
(independent of dt, so it is the finite difference and not RK error), gate 10⁻². Controls: `--mutate=sign` (DN with the
wrong sign) gives 2.2×10⁵ and exits 1, `--mutate=semi` (transport without e^(−t)) exits 1, and the unmutated runs exit 0
(`r1/tail5_*`, `mut5.log`).

Sup on E_0.22 of v(T) (the larger of the two components) in float64:

| k | n | dt | sup, data in q | sup, data in W | bound |
|---|---|---|---|---|---|
| 351 | 370 | 0.0051 | 1.1e-11 | 4.2e-11 | 1.6e-2 |
| 351 | 385 | 0.0051 | 8.0e-10 | 1.7e-9 | 1.6e-2 |
| 351 | 400 | 0.0051 | 1.2e-8 | 1.6e-8 | 1.6e-2 |
| 351 | 420 | 0.0051 | 5.0e-7 | 1.7e-6 | 1.6e-2 |
| 376 | 400 | 0.0051 | 2.1e-10 | 9.4e-11 | 1.6e-2 |
| 376 | 420 | 0.0051 | 5.6e-9 | 1.3e-8 | 1.6e-2 |
| 401 | 440 | 0.0051 | 5.2e-9 | 2.3e-9 | 5.4e-6 |
| 401 | 460 | 0.0051 | 1.1e-6 | 3.4e-7 | 5.4e-6 |
| 401 | 460 | 0.0025 | 9.3e-7 | 4.0e-7 | 5.4e-6 |
| 401 | 520 | 0.0025 | 0.31 | 0.14 | 5.4e-6 |
| 450 | 480 | 0.0051 | 2.9e-9 | 7.4e-10 | 1.1e-7 |
| 450 | 520 | 0.0025 | 4.6e-6 | 1.0e-5 | 1.1e-7 |

(The rows at n = 520 are above the bound and are noise, see below; taken at face value they exit 1.)

**What the table says.** The sup depends on n by a factor of about e^0.21 per added degree (for k = 351: 1.1×10⁻¹¹ at n
= 370 to 5×10⁻⁷ at n = 420, a factor 4.5×10⁴ in 50 degrees), and it does not depend on dt (k = 401, n = 460: 1.1×10⁻⁶
and 9.3×10⁻⁷). That is float64 roundoff (about 10⁻¹⁶) amplified by cosh(0.22 n) in the norm of the ellipse, not the
linearized flow: the true v(T) of data of degree 351 in the ellipse norm cannot grow with n the way that column does.
So:

- The float runs **do not contradict** the certified bound: the lowest-noise runs (n − k about 20 to 40) are 3 to 9
  orders below it.
- They **cannot show how sharp** the bound is. An earlier reading of mine, "the bound is within about 5 times of the
  true value", compared noise with the bound and is **retracted**.
- Low n (n − k < 20) truncates the upward leakage (Galerkin) and is not a faithful test either, so no n gives a
  noise-free, untruncated value in float64. A sharpness test wants 106-bit or 160-bit arithmetic; I did not do it (cost
  ×30 to 100 in a 1 to 3 min job is a few hours, it is feasible if wanted).
- That the bound is far above the true value is expected, not a defect: B̄ has all signs positive, so it majorizes a sum
  with cancellations, and the m = 350 row is the weakest of the four.

### 3.4 Verdict on B

**Stands with a sentence.** The inequality is right, the schedule is right, the signs and composition order are right as
far as the code shows, and no float run contradicts it. The sentence: the bound is a floating-point margin argument
(10⁻⁹ per operation, not directed rounding); B̄ = DN is checked numerically at one state and term by term only by
reading, which is enough for a first piece and not enough for the proof; and the tail part of Z₁ uses the float majorant
`cone_majorant`, not the certified bound (so the note's 5×10⁻³ in statement 2 and 3×10⁻⁴ in the section-2 table, which
differ by a factor 17, should be reconciled: both are far below 1).

## 4. From the claims to a proof: what each lemma and step is

Status words as in AGENTS.md. "Page" means I see a proof of about one page and have not written it out here.

| item | in the note | my status | comment |
|---|---|---|---|
| Lemma 1(a) growth of Γ, 1/Γ | proved | **proved** | I re-derived e = δ + ∫ k e and the convexity argument. |
| Lemma 1(b) defect bounds the error of ĉ | proved | **proved**, needs a sentence | The contraction is on the closed star-shaped E. Analyticity of ĉ *near* E needs the same contraction on a slightly larger ellipse, or the remark that 𝒦 preserves analyticity and the limit is uniform on E. My planted test (`exrev_lemma1.py`, real segment, error e(1 + 3s − s²), e from 10⁻⁸ to 10⁻²) gives error/bound = 0.027 to 0.028 for every e, so the constants are right. Controls `amp` (without the factor 1 + s̄\|k\|G/3) and `small` (a × 0.02) exit 1. |
| Lemma 1(c) | proved | **proved** | Same variation of constants. |
| Lemma 2 profiles, products, A_k | proved | **proved** | p of A_k f at ξ: ξ^(−k−1)∫₀^ξ t^k p_f follows from the segment integral and star-shapedness. |
| Lemma 2 transport | proved | **page**, and checked | The formula for the drift d(ξ) is the convexity of the gauge, and I re-derived it. The ellipse schedule (η₀ = 0.091165 to 0.22 over T) I checked with `exrev_eta.py`: margin +0.0027, `--mutate=T` exit 1. The minimum rate of growth of η is 0.147 at η = 0.215 (at θ ≈ 0.82, not on the real axis), so one group of length T/140 enlarges the space by only 0.0014. |
| Lemma 3 one step | proved | **page** | The Duhamel argument is right if B̄ is monotone on nondecreasing profiles, which it is (all signs +, A_k monotone). The sentence "iterates converge to v" needs the Volterra remark; the inequality itself I re-derived and it is correct. |
| B̄ is DN with true signs, 23 functions | `--selftest` | **open, page** | The selftest checks the formula against the derivative of `cone_core.N` at one state to 2×10⁻¹³, and that dropping any one function gives at least 4×10⁻³. That cannot see a term of B̄ with the right value and the wrong structure (which A_k, which coefficient function), and B̄ must dominate term by term, not in value. The bound on 160 random v (largest ratio 0.49) is a necessary check. The identification needs the variation of the cone-function system written out once. |
| Step 1 flow ⇔ field equations | not done | **open** | Forward (field equations ⇒ flow): E1 to E6 and the ray ODEs are in section 1 here and `exrev_eqs.py`; the note's N equals my ray-ODE N to 3×10⁻¹¹ (`exrev_flow.py`). Backward needs three things: (i) the constraint E4 (R_uu) and the evolution equation of R must follow from the flow, so that the ray ODEs solve all of the field equations; (ii) the regularity conditions at the center of section 1.5 must be preserved by the flow (they are stated there in proper-time gauge; in the note's gauge they carry the factor Ω(σ, 0)); (iii) analytic in s at s = 1 and the drift fixing s = 1 give a spacetime regular at the past light cone of the accumulation point, and only that. (i) and (ii) are a constraint propagation argument of a few pages. Nothing in the certified piece depends on it, and the equivalence is where the error of a wrong equation would hide. |
| Step 2 flow exists | standard apart from rate | **page** | Abstract Cauchy–Kovalevskaya in a scale of ellipses with the rate of Lemma 2 on the transport, and N bounded by the cone functions, which are bounded by Lemma 1. Not written. |
| Step 3 Newton–Kantorovich | standard | **standard** | |
| Step 6 bounds on a ball (Lemma 21) | not done | **open** | The longest argument. It is numerically supported by `cone_ball.py` (float64). |
| Step 7 matrices with entrywise bounds | not done | **open**, bookkeeping | Standard error analysis, long. |
| Step 8 inverse from low and high degrees | not done | **open** | Eqs. (41) to (47) of the report, which I have not seen. |
| Step 9 period | elementary | **checked numerically** | See 1.6: T − ∫W(σ, 0) dσ = 3.84815293 (dt = 0.0025, Simpson) against the note's Δ/2 = 3.84815426. |

### 4.1 Flow and spacetime at the center and at the cone

This is where I would put the next person's time. The note states the equivalence as "short". What I could settle:

- At the cone nothing is imposed, and nothing has to be. The drift s′ = −(1 − s) has the fixed point s = 1, a function
  analytic near it stays analytic, and (1 − s)^p dies as e^(−pσ). But the analyticity of the *spacetime* at the cone is
  an extra assumption carried by the function space. Solution 2 as a physical DSS solution is analytic on the past light
  cone of the accumulation point (as the critical solutions are known to be), and the note does not say that this is
  being used, only that the space is chosen so.
- At the center the ray ODEs are regular singular at s = 0, and their start data (R(0) = 0, A(0) = Ω(0)/2, W(0) = Ψ(0))
  are what keeps the solution regular. The averaging operators A_j do the same job in the note's variables. What is not
  stated is that the flow preserves the constraints between Taylor coefficients at s = 0 that regularity implies (E(0)
  and E_s(0) in section 1.5). I have not found a proof that it does, and I have not found a failure either. The stored
  orbit is a numerical witness: it satisfies the flow to 10⁻²⁶ and it was found from a solution of the spacetime
  equations (`s2_D4_M96.rts`), so the constraints hold on it.
- So "a solution of the flow near the stored one gives a spacetime solution" is the open part. A Newton–Kantorovich
  theorem gives a solution of the flow *in the function space* within the ball. If that space contains only fields with
  the right Taylor data at s = 0 (as the averaging construction suggests), the statement is true and short. If it
  contains more, the statement needs a lemma.

## 5. The part of K₂ that comes from the change of T

The note says this part loses a derivative, is bounded by Cauchy between two ellipses and was not computed.
`solver/rt/exrev_tloss.py` computes the price of the derivative: the norm of f ↦ ∂_s((1 − s) f) from the weight η to the
weight η′ on Chebyshev coefficients (matrix of the operator, column sums, checked against a complex-step evaluation of
the same operator on the worst column; `--mutate=sign` exits 1).

| η | η′ | worst degree | norm | norm × (η − η′) |
|---|---|---|---|---|
| 0.220 | 0.215 | 200 | 661.3 | 3.31 |
| 0.220 | 0.210 | 100 | 338.6 | 3.39 |
| 0.220 | 0.200 | 50 | 177.9 | 3.56 |
| 0.220 | 0.180 | 25 | 98.9 | 3.96 |

So the loss is about 3.3/δ for a gap δ. The transport enlarges the space by 0.0014 over one group of length T/140
(section 4), so the mixed derivative ∂_T D_zΦ_group = (1/140) DV(Φ) DΦ_group costs about 3.3/0.0014/140 ≈ 17 times
‖DΦ_group‖ (and V also has the nonlocal part N, which does not lose a derivative). The second derivative in T alone is
smaller. Against that, 2L/ρ = 1.4×10¹¹ for L = 3.8×10⁴ and ρ = 5.6×10⁻⁷ is the term that multiplies the whole ball.

This is an **estimate, not a computation**. It supposes that the comparison flow on the ball gives ‖DΦ‖ on the enlarged
ellipse (it does, in the profile of Lemma 3, if step 6 is done) and that T is weighted like a unit in the norm. If T
needs a weight of order ‖V(x̄)‖/140 (the size of the T column of the Jacobian is about 3.3/0.0014 × ‖x̄‖/140 ≈ 10³), the
part is of order 10⁴ L, still two orders below 2L/ρ = 3.6×10⁶ L. The published K₂ for solution 1 (2.5×10⁹ at ρ = 10⁻⁵
with "several hundred" for L) is 25 times 2L/ρ, so the route used there is cruder than this one, or holds something
else. I cannot tell which from the note. Not a threat on this estimate; not computed.

## 6. The cost estimate of about 90 CPU hours

I rebuilt the three entries from the pilot file `data/exist2_pilot.csv` and the counts in the note.

| entry | my count | note | comment |
|---|---|---|---|
| propagators | 140 windows × 8 substeps = 1120 substeps × 83 s (n_c = 500, 16 substeps per window in the 70-window pilot) = 25.9 h; × (550/500)³ = 34.5 h | 35 | consistent |
| pair products | 140³/6 = 457,000 triples × 3 products of 1102² × 2 × 1102³ flop = 3.65×10¹⁵ flop at 20 Gflop/s = 50.7 h | 50 | consistent if a triple is three products |
| comparison flows | 140 × 2 min = 4.7 h | 5 | consistent |

Arithmetic is right. What I cannot confirm and what could break it, by weight:

1. **The count of triples is not derived in the note.** A triple is said to be three matrix products with bounds. The
   bound of a product is |A||B| and a second product, so if each of the three products carries its bound the count
   doubles (100 h). The sum of the rounding term D = Σ_a |P(n, a+1)| E_a |P(a, 0)| in `cone_linear.py` is over a for
   each end n, which is 140² terms of two products if all P(n, a) are kept (9,800 matrices of 10 MB each is about 100
   GB, not 4 GB), so the cubic count is what keeps the memory down. The derivation belongs to step 8, which is not
   written.
2. **The headline takes S as we computed it.** The note's own table shows that with S 25 times larger (the published S
   for solution 1 is 25 times ours), 140 groups fail by a factor of 75 (ε allowed 4.5×10⁻²⁶ against the orbit's
   3.4×10⁻²⁴), and 280 groups pass by 1.2 (3.7×10⁻²⁵ against 3.0×10⁻²⁵). 280 groups is eight times the pair products
   unless they are nested: 400 h, plus 70 h of propagators, about 500 h. The honest range is 90 to 500 h and the text
   says 90. A lower ε is cheap (the defect can be pushed down by a few more degrees), so this can be repaired; 1.2 is no
   margin.
3. **Rounding.** The note's Z₁ rounding term is 0.049 if absolute values are taken before the inverse is multiplied in,
   and 2.7×10⁻⁴ if the inverse is multiplied in first. The published bounds are said to be 10³ times ours. 0.049 × 10³
   fails, and 2.7×10⁻⁴ × 10³ = 0.27 passes, a factor 3.7. So the proof has to be organized around the second route,
   which the cost of the triples above assumes.
4. **The pilot's propagator is not the certified one.** In the pilot file the 8-substep run at order 50 has a relative
   error of 1.4×10⁻⁵ against 1.4×10⁻⁹ for 16 substeps at order 36. The 26 h is for the second. A proof needs the
   truncation error of the propagator as a bound, and the file has no such column.
5. **Speed.** 20 Gflop/s on one core of an i7-7700 is below its dgemm (about 40), and below an M5 core. If entrywise
   bounds use non-BLAS kernels, the product with bounds is several times slower than dgemm. The pilot time includes
   `cpu_s_B` (about 16 s of 100), so the bounds of one substep are in it, but the pair products are not timed.
6. **Not in the sum.** Steps 6 and 7 have no code yet, the K₂ bound (section 5), the Z₁ with the certified tail (section
   3.4), the count of growing modes, and the double-double fallback, which the note prices at 8× (700 h) and which I
   think is low: a double-double product costs 10 to 30 ordinary ones depending on the scheme.

**Verdict:** the estimate is a sound count of what the note describes, at the lower end. I would quote it as "about 90
CPU hours if S is as computed, up to 500 if S is as large as the published one, 5× to 8× more in double-double", and say
that the triples are not derived.

## 7. Things to fix, in order of weight

1. **Step 1 (flow and field equations) is not proved, and it is where a wrong equation would hide.** The forward
   direction is checked here (section 1; `exrev_eqs.py`, `exrev_flow.py`). The backward direction needs the constraint
   propagation (E4 and the evolution of R) and the center regularity in the Koenigs gauge, where W(σ, 0) ≠ 0 (section
   4.1). State what the function space contains at s = 0 and prove that the flow keeps it.
2. **The T-part of K₂ is not computed.** My estimate (section 5) is 10⁴ L and is still two orders below 2L/ρ, but it is
   an estimate with a derivative loss of 3.3/δ and a group enlargement of 0.0014. It needs the structure of
   `cone_ball`'s L, which I did not map.
3. **S is 25 times smaller than the published one, and the conclusion depends on it.** With the published S, 140 groups
   fail by 75 and 280 groups pass by 1.2 (note's table). Lower the orbit's ε (cheap) before the 280-group run, so that
   the margin is not 1.2, and quote the cost as 90 to 500 hours (section 6).
4. **Statement 2 and the table disagree about the tail part of Z₁** (5×10⁻³ against 3×10⁻⁴), and Z₁ uses the float
   majorant χ of `cone_majorant`, not the certified bound of `cone_tail`. Use the certified one, or say in the statement
   that it is a float.
5. **The 23 profile functions equal DN by one numerical test (2×10⁻¹³ at one state).** Write the identification once by
   hand, term by term (which A_k, which coefficient function), or test at several random states and at a state on the
   orbit's other windows, with the test able to see a term with the right value and the wrong structure (a permutation
   of two terms that agree at the test state).
6. **Directed rounding** in `cone_tail.py` and `Shells.bound` (10⁻⁹ margin now, section 3.2), or a sentence saying that
   the bound is a float margin argument.
7. **Lemma 1(b): analyticity on a neighborhood of E.** One sentence (section 4).
8. **Lemma 3: the convergence of iterates.** One paragraph (section 4).
9. **Propagator error.** The pilot's 16-substep run has a relative error 1.4×10⁻⁹ as a measured number; the proof needs
   a bound (section 6, item 4).
10. **Sharpness of the tail bound is untested.** Float64 cannot do it (section 3.3). A run in 106-bit or 160-bit
    arithmetic at n − k about 30 would. Not needed for the proof, useful to know how much room there is before the cost
    of higher degrees.

## 8. My programs

All float64 unless noted, all in `solver/rt/`, each with a control (`--mutate=NAME`, must exit 1). Output:
`/home/nathan/Source/out-existrev/r1` and the raw folder `I1326-existrev` of `choptuik-large-d-raw2`.

| program | what it does | controls | exit codes of the controls |
|---|---|---|---|
| `exrev_eqs.py` | sympy check of the double-null equations E1 to E6 and the ray ODEs | `sign`, `mass` | 1, 1 |
| `exrev_flow.py` | my ray-ODE N by Chebyshev collocation against `cone_core.N` on the stored orbit | `aeq`, `mass`, `nq`, `wp` | 1, 1, 1, 1 |
| `exrev_dump.py` | writes the window polynomial rows of the orbit (through the note's `cd.walk`) as JSON | none (a data dump) | |
| `exrev_defect.py` | the defect of the orbit at sample points of E_0.22, python-flint, 700 bits | `coef`, `sign`, `window`, `mass` | 1, 1, 1, 1 |
| `exrev_eta.py` | the ellipse schedule of Lemma 2 (0.091165 to 0.22 over T) | `T` | 1 |
| `exrev_lemma1.py` | planted-truth test of Lemma 1(b) on a real segment | `amp`, `small` | 1, 1 |
| `exrev_tail.py` | unit data of degree k through the linearized flow, own Lawson-RK4, float64 | `sign`, `semi` | 1, 1 (unmutated, k 401, n 460, dt 0.0051: 0) |
| `exrev_tloss.py` | norm of f → ∂_s((1 − s)f) between two ellipse weights | `sign` | 1 |

What the programs share with the note: the stored orbit (`data/exist2_orbit.json`), the window polynomials (through
`cd.walk`, in `exrev_dump.py` and so in `exrev_defect.py`) and `cone_core.py` (in `exrev_tail.py` for N and DN x v only;
`exrev_flow.py` compares that N with mine). `exrev_eqs.py`, `exrev_eta.py`, `exrev_lemma1.py` and `exrev_tloss.py` read
no `cone_*.py`, except that `exrev_lemma1.py` reads the orbit file.
