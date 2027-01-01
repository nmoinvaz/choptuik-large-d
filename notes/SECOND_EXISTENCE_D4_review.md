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

### 1.6 Predictions to compare

1. The clock −ln(−u) with u the proper time of the center gives a period equal to the physical echoing period, which is
   invariant under a smooth change of u. For solution 1 at D = 4 that is Δ = 3.4453 (and Δ/2 = 1.7227 if J halves
   it). The note quotes T = 1.0575. I do not see how a clock that is linear in ln(−u) gives that. **To settle by
   reading section 3 and the code.**
2. Near the center, M = Ψ(0)² s³/12 and R = s/2, so Ω² M/(2R³) = Ψ(0)²/3 and E_s(0) = 2Ψ(0)²/3 (to be checked by the
   stored orbit).
3. A = r_v and N must stay positive on the whole orbit (no trapped surface on the ray).
