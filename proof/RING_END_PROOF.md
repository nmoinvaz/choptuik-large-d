# Where the two closed light rays of solution 1 meet: what can be proved, and what the proof assumes (#1335)

Status words as in [AGENTS.md](../AGENTS.md). This note
states the claims and their closing tests before the code
[ring_end_cert.py](../solver/proof/ring_end_cert.py) is run; the results are added in the sections marked *result*. The
numerical evidence is [RING_END.md](../notes/RING_END.md) (F1300).

## 0. What is and is not proved

No rigorous enclosure of solution 1 exists near D 3.46: the certified solutions have D ≥ 100. So the background is a stored
field, taken as an exact finite sum (section 1). Every statement below is **about that field** (or the family of fields built
from four of them). A statement about "the solution" is *conditional* on a bound for the distance between the stored field
and the true one, in the norm of section 6. That bound is *not* proved here: the comparison with the 240-node and 24-harmonic
samples is *numerical evidence*.

The arithmetic is ball arithmetic of python-flint (arb) at 256 bits; every ± below is an enclosure (a rigorous radius),
unless it is called a spread.

Standard parts, used without proof:

- the Taylor-Lohner method for ODEs: Taylor coefficients by Picard iteration on series, an a-priori enclosure by interval
  Picard, a remainder from the N-th coefficient on the a-priori box. The scheme is the one of
  [validated_int.py](../solver/proof/validated_int.py), whose docstring cites Lohner 1987 and Nedialkov-Jackson. The mean
  value form that keeps the box from wrapping is the C¹ form of that file;
- the Krawczyk test in the form proved in section 2 (a contraction argument, no citation needed);
- the saddle-node of area-preserving maps is textbook: K. R. Meyer, "Generic bifurcation of periodic points", Trans. AMS
  149 (1970) *(unverified: not read here)*. Section 3 proves what the code needs for its explicit neighborhood and does not
  rely on that paper.

Nothing here is claimed as new.

## 1. The field, the rays and the return map

**The stored field.** A sample (`light_rays_higher.py sample`, RT gauge) holds `F[2][i][l]` = ρ/μ at the Chebyshev-Lobatto
nodes u_i = cos(π i/n), i = 0..n (n = 160, so 161 nodes), and at the times t_l = 2π l/M, l = 0..M−1 (M = 96; the stored
2M = 192 columns repeat these), and `om` = ω. Put ν = 1/(2ω), so that a half echo is T = π/ω = 2πν in τ, and t = τ/ν. The
field is the exact interpolant of the stored float64 values (each is a dyadic rational, so the data are exact):

```math
a(t,x) = \sum_{m=0}^{n} \sum_{j=0}^{M/2} \left[ A_{jm} \cos(jt) + B_{jm} \sin(jt) \right] T_m(1 - 2x^2), \qquad
```

where the A, B are the discrete cosine transform in u (nodes of the second kind, end terms halved) and the discrete Fourier
transform in t of `F[2]`, with the usual weights (the Nyquist term j = M/2 has no sine). They are real numbers given by finite
sums of the stored data and of cos and sin of rational multiples of π; the code encloses them in balls of radius below 10⁻⁷⁰.
`State.eval` of [light_rays.py](../solver/newmath/light_rays.py) computes the same function in float64 (its harmonics with all
|coefficients| below 10⁻¹⁸ and all odd ones are dropped; the odd ones vanish exactly in the sum above, the others are not
dropped here). The comparison of the two at random (t, x) is a check of the code (section 7), not a part of the statement.

This field has the noise of the solver in it: the Chebyshev coefficients of the stored samples flatten at about 10⁻¹¹ beyond
m = 30 and the Fourier ones at 10⁻¹² to 10⁻¹¹ beyond j = 15. They are kept. A truncation would be a different field, and the
second derivative of the noise (about 10⁻² to 10⁻¹ at worst, since T_m'' grows as m⁴) is not small against the Jacobian.

**The rays.** In the RT gauge α = a and c = 1, so h = xπ + √(π² + a²/x²). With y = xπ and R = √(y² + a²) the flow in τ is

```math
x' = x + \frac{y}{R}, \qquad y' = \frac{R}{x} - \frac{a\,a_x}{R}, \qquad a = a(t, x),\ t = \tau/\nu ,
```

smooth for x > 0 (a > 0 on the region used). It is the flow of light_rays.py's `field_y` (checked against it in float64 at
random points, section 7, and symbolically by `derive`). In the phase t ∈ [0, 2π] the ODE is dz/dt = ν (x' , y'). The return
map P(z) = z(2π) is the flow over one period, a half echo. A closed ray is a fixed point of P. In (x, π) the flow is
Hamiltonian, so it keeps area; in (x, y) the Jacobian of P has determinant x(2π)/x(0), which is 1 at a fixed point: so at a
fixed point det DP = 1 and the trace tells the kind (|tr| < 2 stable, tr > 2 hyperbolic).

**The family in D.** The four samples of D_j = 3.45751953125, 3.45986328125, 3.46220703125, 3.46455078125 (equal steps of
3/1280, all dyadic). With the Lagrange polynomials ℓ_j(D) of the nodes D_j,

```math
a(t,x;D) = \sum_j \ell_j(D)\, a_j(t,x), \qquad \nu(D) = \sum_j \ell_j(D)\, \nu_j .
```

This is an explicit exact family, not the true field between the nodes: no stored sample lies between the D_j, so the family
cannot be checked against one there. It assumes that the four samples share the origin of t (the rings of RING_END.md
section 1 vary smoothly at phase 0, which is evidence for it, not a proof). The interpolation of ν in D is a choice made
here.

## 2. Claim 1: two rings at D 3.45986

**Statement.** For the stored field at D = 3.45986328125 there are two explicit boxes Z_s and Z_u, each centred at a point
that Newton's iteration on the enclosed map gives, in which P has exactly one fixed point; the trace of DP enclosed at that
point is in (−2, 2) in Z_s and in (2, ∞) in Z_u.

**Test.** F(z) = P(z) − z. For a box Z = z₀ + [−r, r]², a point matrix C ≈ (DP(z₀) − I)⁻¹ and an enclosure 𝒥 of DP(z) over all
z ∈ Z, put

```math
K(Z) = z_0 - C F(z_0) + \left(I - C(\mathcal{J} - I)\right)(Z - z_0).
```

If K(Z) ⊂ int Z then F has a zero in Z, and if in addition the matrix norm ‖I − C(𝒥 − I)‖_∞ (the largest row sum of the
absolute values of the interval entries) is below 1, the zero is unique. Proof: g(z) = z − C F(z) maps Z into K(Z) by the mean
value theorem (the segment from z₀ to z stays in Z, convex), so g(Z) ⊂ Z and a zero of F is a fixed point of g (C is
invertible because ‖I − C(𝒥 − I)‖ < 1 gives that C(𝒥 − I) is invertible for every matrix in the set, so 𝒥 − I is too). And
|g(z) − g(w)| ≤ ‖I − C(𝒥 − I)‖ |z − w| in ‖·‖_∞: g is a contraction, so there is exactly one fixed point.

**Enclosures.** F(z₀) comes from one run of the integrator with a point initial condition (a ball of radius 0 at the dyadic
z₀); 𝒥 is Φ_acc(2π) of a run with the initial set Z, in the form described in section 4. The trace enclosure is the trace of
𝒥 over Z, which contains the trace of DP at the fixed point; it is intersected with the trace of DP(z₀) ± the Lipschitz part.

**Pilot.** One ray, one half echo: its enclosure width and time, to be written in `forecast.md` before and in this note after.

## 3. Claim 2: the meeting, for the family

**Statement.** There is a box W = Z × [D₁, D₂] ⊂ ℝ² × ℝ such that the system

```math
G(z, D) = \left( P(z; D) - z,\ \operatorname{tr} DP(z; D) - 2 \right) = 0
```

has exactly one solution (z\*, D\*) in W, so D\* encloses D_end of the family; at it the matrix N = DP − I has rank 1 (it has
trace 0 and det 0: det DP = 1 holds at a fixed point), and with u a nonzero column of N, ℓ = (−u₂, u₁) the left null vector
and w a null vector,

```math
a = \ell \cdot \partial_D P \neq 0 , \qquad b = \tfrac12\, \ell \cdot \partial_z^2 P [w, w] \neq 0 ,
```

with interval enclosures excluding 0. In section 3a the explicit neighborhood.

**Test.** The Jacobian of G in (z, D) is

```math
\begin{pmatrix} DP - I & \partial_D P \\ \partial_z \operatorname{tr} DP & \partial_D \operatorname{tr} DP \end{pmatrix},
\qquad \partial_{z_k} \operatorname{tr} DP = \operatorname{tr}\, \partial_{z_k} DP ,
```

so the second variation Ψ = ∂²(flow)/∂(z₀, D₀)² is needed (12 components). The Krawczyk test of section 2 is used with the
3 × 3 matrix: K(W) ⊂ int W and ‖I − C 𝒥_G‖_∞ < 1, with C ≈ (DG(z₀, D₀))⁻¹. Unique zero in W follows as above.

**Non-degeneracy.** With N ∈ 𝒥 − I (an interval matrix) the column u = N[:, c] and the row r = N[r, :] of the largest norm
(over all entries of the enclosure, a column and a row that exclude 0 by interval comparison), ℓ = (−N[1, c], N[0, c]), w =
(−N[r, 1], N[r, 0]); since at the fixed point N has rank 1, ℓ N = 0 and N w = 0 hold for them. The numbers a and b are the
interval evaluations of the two expressions above with the enclosures of ∂_D P and ∂_z² P over W.

**3a. The neighborhood.** With a and b nonzero the standard normal form is x'' ≈ a (D − D\*) + b (x − x\*)², two fixed points
for a (D − D\*)/b < 0, none for > 0. To make the neighborhood explicit and not an appeal to the theorem, the code does the
reduction by hand on W: with the basis (w, n) of the plane and the range direction u of N, write F = F_r u + F_n ℓ̂ for the
components; if ∂F_r/∂η has one sign over W (η the coordinate along n), the zeros of F_r define η = H(ξ, D) (monotone
in η), and g(ξ, D) = F_n(ξ, H(ξ, D), D) has g_ξξ of one sign and g_D of one sign over W (interval formulas from F, DF, D²F over
W), so for each D the function g(·, D) is strictly convex with a unique minimum, and its minimum is strictly monotone in D.
Then there are two zeros of F(·, D) in Z for D on one side of D\*, none on the other, and the code reports the interval
of D on which the two ends of Z are not reached. If this part does not close, the claim is stated without it.

## 4. The integrator

The ODE in the phase t is dz/dt = ν F(t, z; D), z = (x, y), F as in section 1. The variational equations for the parameters
p = (x₀, y₀[, D₀]) are Φ' = F_z Φ (+ F_D in the D column) and, for claim 2, the second order system for Ψ; their right sides
are generated by sympy from F with the scalar functions a, a_x, a_xx, a_xxx, a_D, a_xD, a_xxD, a_DD, a_xDD as symbols, so no
derivative is typed by hand. Per step of size h:

1. The a-priori enclosure of (z, Φ, Ψ) over [t_n, t_n + h] by interval Picard, inflated until contained.
2. The Taylor coefficients c_0 .. c_{N−1} of the system from the set at t_n (Picard iteration on arb series), and the
   remainder c_N h^N with c_N computed on the a-priori box and the time interval [t_n, t_n + h].
3. z_{n+1} ∈ Σ c_k h^k + remainder, intersected with the mean value form z_c(t_{n+1}) + Φ_acc(t_{n+1})(Z_0 − z_c0) of the
   whole flow from the initial box (the C¹ form; it does not wrap).
4. Φ_acc, Ψ_acc as interval arrays by the same Taylor formulas.

The field is a sum of 161 × 97 terms; its series at each Picard step come from one recurrence for T_m(1 − 2x(s)²) and a
matrix of coefficient series in s (cos and sin of j(t_n + s)).

## 5. Claim 3: no ring above the end

At D = 3.46689453125 (the sample `samp/D3.46689453125`). A closed ray has a maximum of x, where x' = 0, i.e. y = −x a/√(1 − x²),
with x < 1 and x'' ≤ 0, and x'' on that curve has the sign of

```math
N(t, x) = \frac{a}{x} - (1 - x^2)\, a_x + \frac{x}{\nu}\, a_t
```

(derived in section 5a). So every closed ray passes, at some phase t₀, through the curve at a point with N(t₀, x) ≤ 0, and it is
a fixed point of P_{t₀}, the map from phase t₀ over one period. The set S₋ = {(t₀, x) : N ≤ 0} is enclosed by boxes; on each
box of S₋ the function Ψ(t₀, x) = P_{t₀}(z₀(t₀, x)) − z₀(t₀, x) is enclosed in the mean value form, and the box is discarded if
the enclosure excludes 0. Boxes are bisected. If the number of boxes would exceed what 3 hours on 4 processes allow, the claim
is made for the part of S₋ that was covered, and that part is stated.

**5a.** x'' on x' = 0, in the RT gauge: with s = y/R, x'' = s'; at s = −x, y' = R/x − a a_x/R and R² = a²/(1 − x²); the
time derivative of a along the ray at x' = 0 is a_t. This is checked symbolically by the code.

## 6. Claim 4: how far the true field may be

For a field ã = a + δa with sup norm over the tube of the ring: max(|δa|, |δa_x|, |δa_xx|) ≤ δ, the flow, DP and the traces
move by amounts bounded by κ₀ δ, κ₁ δ and κ_tr δ, with κ from the variation of constants along the enclosed orbit of the
stored field (|Φ(t, s)| enclosures and the Lipschitz constants of F_z over the tube). The statement of claim 1 holds for all ã
with δ below the largest value for which the Krawczyk test with the added slack still closes. The tube is the a-priori box
of the enclosed orbit with its widths.

Comparison: the stored fields differ from the 240-node and 24-harmonic samples by ‖·‖ given by the code (the same norm,
evaluated on the same tube by the exact sums of both). That is *numerical evidence* for the size of the error of a field, not
a bound on the distance to the true solution.

## 7. Controls

| control | what it does | expected |
|---|---|---|
| planted | a static photon sphere: a field with a = √(1 − 2M/r), exact ring radius, found and enclosed on the same code | exit 0 |
| `--mutate=field` | one Chebyshev-Fourier coefficient changed by 10⁻³ | the ring leaves its box: exit 1 |
| `--mutate=sign` | the sign of the y' term flipped in the ray equations | Krawczyk fails: exit 1 |
| `--mutate=drop` | the remainder term of the Taylor step left out; a rerun at twice the order must catch it | exit 1 |
| float64 | every enclosure contains the value of `ring_end_rings.csv` | exit 1 on a miss |
| field | the exact sum against `State.eval` at 200 random points | below 10⁻¹³ |
| flow | x', y' and the Jacobian against `light_rays.field_y` | below 10⁻¹² |
