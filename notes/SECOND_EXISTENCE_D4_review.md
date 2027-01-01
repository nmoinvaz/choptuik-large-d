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

1. **Clock.** My first prediction was wrong. I had taken u as the proper time of the center (Ω = 1 at s = 0), which makes T
   equal to half the echoing period Δ/2. The note's chart is another one: u = −e^{−σ} and v = u(1 − s) with the same function
   f for both null coordinates, chosen so that the state x is analytic in s at the cone s = 1 (Koenigs linearization of the
   homothety there). In that chart Ω(σ, 0) is not constant: W(σ, 0) = 2E(0) ≠ 0, the scale of the center obeys
   d ln ℓ/dσ = −1 + W(σ, 0), and the period of the state T is not Δ/2. The proper time of the center per half period is
   T − ∫W(σ, 0) dσ. For solution 2 the note quotes T = 1.3044723718 and Δ = 7.6963085225 (data/exist2_orbit.json and
   `cone_realD_check.py: scale_check`). The two are consistent only if ∫₀ᵀ W(σ, 0) dσ ≈ T − Δ/2, a negative number of about
   −2.54. I did not compute that integral here (not needed for the claims). The regularity conditions E(0) = 0 and
   E_s(0) = (2/3)Ψ(0)² of 1.5 hold in the proper-time gauge only. In the note's gauge they become conditions on the
   Koenigs-gauge state that follow from the same expansion with Ω(σ, 0) ≠ 1.
2. **Variables.** W_note = 2E (E = c_s, c = ln Ω). Ψ = φ_s = A₁q, that is q = 2Ψ + sΨ_s. The flow of the note
   (x_σ = ∂_s((1 − s)x) + N(x) with x = (q, W)) is my flow (1.4) rewritten for q in place of Ψ: q_σ − ∂_s((1 − s)q) =
   −Ψ_s + 2F + sF_s with F = W_s (my W), which is the note's N_q, and W_σ − ∂_s((1 − s)W) = 2(−B_s/R − WΨ), which is N_W.
3. **Numerical comparison.** `solver/rt/exrev_flow.py` evaluates both right-hand sides on the stored x0 of window 0 on 246
   Chebyshev points (s > 0.08): the ray-ODE version (my R, A, Ω, M, B, W formulas by collocation) and `cone_core.N`. Largest relative
   difference: N_q 2.6e-11, N_W 3.2e-11. Its controls `--mutate=aeq|mass|nq|wp` all exit 1 (differences 1.3, 1.1, 0.78, 0.78).
   Same equations, same averages. The center and cone regularity are in the function space only (see section 5).
4. **Near the center.** Not checked here: A = r_v and N = 1 − 2M/R stay positive along the orbit (it is what makes the
   division by A in the ray ODEs harmless). The note's Lemma 1 bounds 1/a on the ellipse (column `sup_1_over_a` of
   data/exist2_defect.csv, at most 2.3).

## 2. Claim A: the defect of the stored orbit

**Statement under review.** The stored orbit solves the flow x_σ = ∂_s((1 − s)x) + N(x) with a defect at most 9.7×10⁻²⁷ on the
complex ellipse E_0.22 (foci −1/4 and 21/20, so s runs over the image of the Bernstein ellipse η = 0.22 of [−1/4, 21/20]) in
all 140 windows, with a closing error x(T) − J x(0) of 1.1×10⁻³⁰.

### 2.1 What is enclosed

- The defect is a sup over all window times u ∈ [0, 1] and all s ∈ E_0.22, not over nodes. `cone_defect.py` keeps the defect as a
  polynomial in (u, s) with a scalar remainder. Its norm is Σ|c_n| cosh(0.22 n) over the Chebyshev degrees in s and a triangle
  inequality over u ∈ [0, 1], which bounds the sup on the ellipse.
- Every step of the claim-A enclosure (propagation of the cone functions, Lemma 1 for 1/a, the Riccati condition 4ab < 1) is ball
  arithmetic in python-flint. The orbit file stores only x₀ and T as hex integers; the windows are rebuilt from them by `cd.walk`.
  No float enters the enclosure of claim A.
- Floats enter only in `Shells.bound`, used for the profile data of claim B (section 3): 1200 boundary angles, a maximum-principle
  argument and a Lipschitz margin. I read it in full and found it sound as a margin argument. It is not interval arithmetic.

### 2.2 My own evaluation

`solver/rt/exrev_defect.py` imports nothing from `cone_*.py`. It reads the polynomial rows of a window (from `exrev_dump.py`, which
calls `cd.walk`, so the window polynomials are the note's), and follows the ray s → τ s* from the center by Picard-iterated Taylor
steps in s (700 bits, 60 terms, 30 steps) for the ray ODEs of section 1.3. It forms N_q and N_W from those, and the residual
d_σ x − (1 − s) x_s + x − N(x) with d_σ = (N_w / T) d_u. It shares with the note only the stored orbit and the window polynomials.
The cone functions β, Z, χ, M̂, a are not used.

| window | points | my max q | note's bound q | my max W | note's bound W | exit |
|---|---|---|---|---|---|---|
| 1 | 3 angles, u = 0.5 (20 steps) | 2.6e-32 | 7.2e-28 | 3.6e-33 | 8.3e-30 | 0 |
| 40 | 5 angles × u ∈ {0, 1} | 1.8e-41 | 9.8e-39 | 7.9e-42 | 5.6e-39 | 0 |
| 105 | 5 angles × u ∈ {0, 1} | 8.5e-30 | 1.6e-29 | 1.8e-29 | 2.2e-29 | 0 |
| 128 (worst q) | 5 angles × u ∈ {0, 1}; and 2 points at 60 steps | 3.9e-30 | 9.6e-27 | 3.6e-29 | 2.7e-27 | 0 |
| 140 | 5 angles × u ∈ {0, 1} | 1.7e-33 | 9.8e-28 | 1.6e-33 | 1.1e-27 | 0 |

The angles are θ = kπ/4 on the upper half of E_0.22 (the conjugate half is the same by symmetry of real coefficients). Data:
`r1/def*.log`. Two things follow.

1. In no window does my value exceed the bound, so the bound is not contradicted.
2. In window 105 my value at ten points is 53% (q) and 82% (W) of the bound, so the enclosure is not loose there. In window 128 it is
   0.04% (q) and 1.3% (W) of the bound. I cannot tell how close the sup over the whole ellipse is to the bound in window 105.
   This is where a sampled check is weakest.

Controls (`--mutate=`, each exit 1, window 1): `coef` (q row 3 scaled by 1 + 1e-20), `sign` (N_W sign), `window` (time derivative of
the next window), `mass` (M' without 1/A). The unmutated run exits 0. The B′ computed from the series and from −Ω² M/(2R²) agree
to 10⁻¹²⁶ or better in every window, which checks the ray-ODE solver itself.

### 2.3 Verdict on A

**Stands.** What stands is the statement about the stored orbit on E_0.22 and all u in a window, at the bound quoted. My check is a
sampled independent evaluation (ten points per window in five of 140 windows), with one shared input (the stored orbit and window
polynomials): it could fail but did not, and it is not a second enclosure. The closing error 1.1×10⁻³⁰ I did not recompute.
