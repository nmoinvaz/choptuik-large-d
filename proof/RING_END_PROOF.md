# Where the two closed light rays of solution 1 meet: what can be proved, and what the proof assumes (#1335)

Status words as in [AGENTS.md](../AGENTS.md). This note
states the claims and their closing tests before the code
[ring_end_cert.py](../solver/proof/ring_end_cert.py) is run; the results are added in the sections marked *result*. The
numerical evidence is [RING_END.md](../notes/RING_END.md) (F1300).

## 0. What is and is not proved

No rigorous enclosure of solution 1 exists near D 3.46: the certified solutions have D ≥ 100. So the background is a
stored field, taken as an exact finite sum (section 1). Every statement below is **about that field** (or the family of
fields built from four of them). A statement about "the solution" is *conditional* on a bound for the distance between
the stored field and the true one, in the norm of section 6. That bound is *not* proved here: the comparison with the
240-node and 24-harmonic samples is *numerical evidence*.

The arithmetic is ball arithmetic of python-flint (arb) at 256 bits; every ± below is an enclosure (a rigorous radius),
unless it is called a spread.

Standard parts, used without proof:

- the Taylor-Lohner method for ODEs: Taylor coefficients by Picard iteration on series, an a-priori enclosure by
  interval Picard, a remainder from the N-th coefficient on the a-priori box. The scheme is the one of
  [validated_int.py](../solver/proof/validated_int.py), whose docstring cites Lohner 1987 and Nedialkov-Jackson. The
  mean value form that keeps the box from wrapping is the C¹ form of that file;
- the Krawczyk test in the form proved in section 2 (a contraction argument, no citation needed);
- the saddle-node of area-preserving maps is textbook: K. R. Meyer, "Generic bifurcation of periodic points", Trans. AMS
  149 (1970) *(unverified: not read here)*. Section 4 counts the rings by the implicit function theorem and does not
  rely on that paper.

Nothing here is claimed as new.

## 1. The field, the rays and the return map

**The stored field.** A sample (`light_rays_higher.py sample`, RT gauge) holds `F[2][i][l]` = ρ/μ at the
Chebyshev-Lobatto nodes u_i = cos(π i/n), i = 0..n (n = 160, so 161 nodes), and at the times t_l = 2π l/M, l = 0..M−1 (M
= 96; the stored 2M = 192 columns repeat these), and `om` = ω. Put ν = 1/(2ω), so that a half echo is T = π/ω = 2πν in
τ, and t = τ/ν. The field is the exact interpolant of the stored float64 values (each is a dyadic rational, so the data
are exact):

```math
a(t,x) = \sum_{m=0}^{n} \sum_{j=0}^{M/2} \left[ A_{jm} \cos(jt) + B_{jm} \sin(jt) \right] T_m(1 - 2x^2), \qquad
```

where the A, B are the discrete cosine transform in u (nodes of the second kind, end terms halved) and the discrete
Fourier transform in t of `F[2]`, with the usual weights (the Nyquist term j = M/2 has no sine). They are real numbers
given by finite sums of the stored data and of cos and sin of rational multiples of π; the code encloses them in balls
of radius below 10⁻⁷⁰. `State.eval` of [light_rays.py](../solver/newmath/light_rays.py) computes the same function in
float64 (its harmonics with all
|coefficients| below 10⁻¹⁸ and all odd ones are dropped; the odd ones vanish exactly in the sum above, the others are not
dropped here). The comparison of the two at random (t, x) is a check of the code (section 7), not a part of the
statement.

This field has the noise of the solver in it: the Chebyshev coefficients of the stored samples flatten at about 10⁻¹¹
beyond m = 30 and the Fourier ones at 10⁻¹² to 10⁻¹¹ beyond j = 15. They are kept. A truncation would be a different
field, and the second derivative of the noise (about 10⁻² to 10⁻¹ at worst, since T_m'' grows as m⁴) is not small
against the Jacobian.

**The rays.** In the RT gauge α = a and c = 1, so h = xπ + √(π² + a²/x²). With y = xπ and R = √(y² + a²) the flow in τ
is

```math
x' = x + \frac{y}{R}, \qquad y' = \frac{R}{x} - \frac{a\,a_x}{R}, \qquad a = a(t, x),\ t = \tau/\nu ,
```

smooth for x > 0 (a > 0 on the region used). It is the flow of light_rays.py's `field_y` (checked against it in float64
at random points, section 7, and symbolically by `derive`). In the phase t ∈ [0, 2π] the ODE is dz/dt = ν (x' , y'). The
return map P(z) = z(2π) is the flow over one period, a half echo. A closed ray is a fixed point of P. In (x, π) the flow
is Hamiltonian, so it keeps area; in (x, y) the Jacobian of P has determinant x(2π)/x(0), which is 1 at a fixed point:
so at a fixed point det DP = 1 and the trace tells the kind (|tr| < 2 stable, tr > 2 hyperbolic).

**The family in D.** The four samples of D_j = 3.45751953125, 3.45986328125, 3.46220703125, 3.46455078125 (equal steps
of 3/1280, all dyadic). With the Lagrange polynomials ℓ_j(D) of the nodes D_j,

```math
a(t,x;D) = \sum_j \ell_j(D)\, a_j(t,x), \qquad \nu(D) = \sum_j \ell_j(D)\, \nu_j .
```

This is an explicit exact family, not the true field between the nodes: no stored sample lies between the D_j, so the
family cannot be checked against one there. It assumes that the four samples share the origin of t (the rings of
RING_END.md section 1 vary smoothly at phase 0, which is evidence for it, not a proof). The interpolation of ν in D is a
choice made here.

## 2. The integrator

All enclosures are python-flint 0.9.0 (FLINT 3.6.0) at 160 bits. Run times are those of one process on the machine
dh610.

The ODE in the phase t is dz/dt = ν F(t, z), z = (x, y), F as in section 1. Its jets in the initial values (and for the
family in D) are formed by a hand-written truncated power series class `Jet` (degree K in NP parameters, arb series in t
as coefficients); `field_derivs` gives a, a_x, ..., a_xxxx at a series x(s) from the series of the Chebyshev
coefficients (the derivatives of T_m(1 − 2x²) by Faà di Bruno). The step map of size h = 2π/n is the Taylor polynomial
of order N in h, with the remainder c_N h^N, where c_N is computed on an a-priori box B (interval Picard, inflated by
1.2 until `state + [0, h] f(B)` ⊂ B) and the time ball [t_n, t_n + h].

The box wraps badly in the (x, y) frame, since the flow expands by a large factor over a half echo, so the enclosure is
carried in the frame of Lohner: with m_n a point flow, Φc_n a point matrix (a product of point step matrices) and ε_n a
box,

```math
z(t_n) \in m_n + \Phi_{c,n}\, \varepsilon_n , \qquad DP(t_n) \in \Phi_{c,n} (I + E_n) ,
```

and per step, with S_n the step Jacobian over the enclosed set, S_c its midpoint, G = Φc_{n+1}⁻¹ (S_n − S_c) Φc_n and d
the Taylor polynomial and remainder at m_n less m_{n+1}: E ← E + G + G E and ε ← ε + G ε + Φc_{n+1}⁻¹ d. This is the C¹
form of the mean value enclosure. Claim 2 (K = 2) and claim 5 (K = 3) take the first derivatives in this frame and carry
the second and third derivatives by the chain rule on interval arrays with the naive interval wrapping and no frame, so
they are only as sharp as the box allows. The Krawczyk tests close with them.

In the family the field is the cubic in D through the four samples in Newton (divided difference) form, expanded in the
offset from the D ball up to the order of the jets, so the jets in D are those of the cubic itself at every point of the
ball.

| claim | jets | order N | steps | time per run |
|---|---|---|---|---|
| 1 | K = 1 in (x, y) | 24 | 64 | 430 s |
| 2 | K = 2 in (x, y, D) | 32 | 64 | 472 s |
| 3 | K = 1 | 24 | 64 | 90 to 142 s (r = 3·10⁻⁵ and 10⁻⁵) |
| 4 | K = 1 echo; K = 2 in (x, y, α₀..α₃) for the bounds of `pert_consts` | 24 | 64 | 33 to 82 s |
| 5 | K = 3 in (x, y) | 24 | 128 | 137 s |


## 3. Claim 1: two rings at D 3.45986

**Statement.** For the stored field at D = 3.45986328125 (`D3.45986328125_nq160`) there are two explicit boxes Z_s and
Z_u, each centred at a point that Newton's iteration on the enclosed map gives, in which P has exactly one fixed point;
the trace of DP over Z_s is in (−2, 2) and over Z_u in (2, ∞). *Certified*, with the trusted code `ring_end_cert.py`
(section 8).

**Test.** F(z) = P(z) − z. For a box Z = z₀ + [−r, r]², a point matrix C ≈ (DP(z₀) − I)⁻¹ and an enclosure 𝒥 of DP(z)
over all z ∈ Z, put

```math
K(Z) = z_0 - C F(z_0) + \left(I - C(\mathcal{J} - I)\right)(Z - z_0).
```

If K(Z) ⊂ int Z and the matrix norm ρ = ‖I − C(𝒥 − I)‖_∞ (the largest row sum of the upper ends of the absolute values
of the interval entries) is below 1, then F has exactly one zero in Z. Proof: g(z) = z − C F(z) maps Z into K(Z) by the
mean value theorem (Z is convex), so g(Z) ⊂ Z; C(𝒥 − I) is invertible for every matrix in the set because ρ < 1, so C
and every matrix of 𝒥 − I are invertible; a zero of F is a fixed point of g; and |g(z) − g(w)| ≤ ρ |z − w| in ‖·‖_∞, so
g is a contraction and has one fixed point.

**Result.** (r2/ring_stable.json and ring_unstable.json; box radius r = 2·10⁻¹⁰; K/r is the largest of |K_c| / r in each
component.)

| ring | root x | root y | trace over Z | ρ | K/r |
|---|---|---|---|---|---|
| stable | [0.356671648024, 0.356671648026] | [−0.814657998113, −0.814657998105] | [0.86431807, 0.86433651] | 1.4·10⁻⁴ | 0.003, 0.016 |
| unstable | [0.382667998728, 0.382667998730] | [−0.999813471697, −0.999813471685] | [3.2666001, 3.2666476] | 4.9·10⁻⁴ | 0.003, 0.027 |

The Newton centres are (0.356671648025142988…, −0.814657998108928329…) and (0.382667998729104292…,
−0.999813471690727286…). Each enclosure agrees with the float64 row of `solver/newmath/ring_end_rings.csv`: the root
intervals lie within 5·10⁻¹¹ of its x and y, and its trace lies in the trace enclosure (the `csv` field of the JSON
files). The determinant over each box is [0.99996279, 1.0000373] and [0.99989658, 1.0001035], so it contains 1, as it
must at a fixed point.

## 4. Claim 2: the meeting, for the family

**Statement.** In the box W = {|x − x₀| ≤ 10⁻⁹, |y − y₀| ≤ 10⁻⁹, |D − D₀| ≤ 10⁻⁹} the system

```math
G(z, D) = \left( P(z; D) - z,\ \operatorname{tr} DP(z; D) - 2 \right) = 0
```

has exactly one solution (z\*, D\*), for the family field of section 1, and

```math
a = \ell \cdot \partial_D P \neq 0 , \qquad b = \tfrac12\, \ell \cdot \partial_z^2 P [v, v] \neq 0 ,
```

at it, with ℓ the left null vector and v the null vector of N = DP − I, and a/b > 0. *Certified* for the family field;
the consequence below needs a standard theorem.

**Test.** The Jacobian of G in (z, D) is

```math
\begin{pmatrix} DP - I & \partial_D P \\ \partial_z \operatorname{tr} DP & \partial_D \operatorname{tr} DP \end{pmatrix},
\qquad \partial_{z_k} \operatorname{tr} DP = \operatorname{tr}\, \partial_{z_k} DP ,
```

so the second derivatives Ψ of the flow in (x, y, D) enter (K = 2). The Krawczyk test of section 3 is used on the 3 × 3
matrix.

**Non-degeneracy.** With the entries N = (p q; r s) of 𝒥 − I over W (rank 1 at the solution, since the trace of N is 0
and det DP = 1), the code takes v = (q, −p) and ℓ = (r, −p), which satisfy Nv = 0 and ℓN = 0 where det N = 0; a is ℓ·∂_D
P and b is ½ ℓ·Ψ(v, v), both by interval evaluation over W. Their signs do not depend on how ℓ and v are scaled. With a,
b ≠ 0 the rings near D\* are counted by the implicit function theorem. Put F(z, D) = P(z, D) − z, so F = 0 at (z\*, D\*)
and D_z F = N.

- N has rank 1 and ℓ·∂_D F = a ≠ 0, so the 2 × 3 matrix (N, ∂_D F) has rank 2. Near (z\*, D\*) the zeros of F are then
  one smooth curve, with the tangent (v, 0): z = z\* + s v + O(s²), D = D\* + D₂ s² + O(s³).
- The terms s² of ℓ·F = 0 give a D₂ + b = 0, so D₂ = −b/a. Here a/b > 0, so D₂ < 0: there are two rings for D just below
  D\* and none just above.

**Result.** (r7/family_o32.json)

| quantity | enclosure |
|---|---|
| centre (x₀, y₀, D₀) | (0.36993880086636…, −0.90366261287575…, 3.46265560834619…) |
| ρ | 1.1·10⁻³ |
| K/r (x, y, D) | 0.058, 0.41, 1.4·10⁻⁴ |
| D\* | [3.4626556083460, 3.4626556083464] |
| trace of DP over W | [1.9999014, 2.0000987] |
| a | [−19.8301, −19.8282] |
| b | [−40.7461, −40.6300] |

The float64 fits of notes/RING_END.md give D_end 3.4627 (3.46246 to 3.46284 over five fits, a spread over fit choices
and not an error bar). The enclosure lies inside that spread; it is an enclosure for the family field only.

**What the proof leaves.** The neighborhood in which "two rings below, none above" holds is not made explicit: the code
proves the box and the signs, and the argument above holds in some neighborhood. The hand
reduction to two convex functions that the plan had for an explicit neighborhood was not done. The interpolation in D
between the four samples is a choice (section 1); the family is not the true field between the nodes.

## 5. Claim 3: no ring above the end

**Not proved.** What the code does is the exclusion test of section 3 on one box at D = 3.46689453125
(`D3.46689453125_nq160`): the box z + [−r, r]² is discarded if |K_c| > r in some component, so P has no fixed point in
it. (`ring_end_cert.py exclude`.)

The plan was to cover the part of the half-echo plane where a closed ray can pass by a maximum of x (x' = 0, x'' ≤ 0),
with the sign condition N(t, x) ≤ 0 on x'' written in the first version of this note. That reduction was not coded and
not checked, and no result below uses it.

**Result.**

| box centre | r | P − z | lower bound of \|K_c\| | excluded | run |
|---|---|---|---|---|---|
| (0.37, −0.90) | 10⁻⁵ | (0.00531127, −0.00353022) | 0.146, 1.011 | yes | r5/excl_1e-5.json, 142 s |
| (0.37, −0.90) | 3·10⁻⁵ | (0.00531127, −0.00353022) | 0.141, 0.983 | yes | r7/excl_3e-5.json, 90 s |
| (0.37, −0.90) | 10⁻⁴ | | | no enclosure: the a-priori box leaves the domain at 64 and at 128 steps | r5/excl_1e-4.log, r7/excl_1e-4_n128.log |
| stable ring of D 3.45986 (control) | 10⁻⁵ | (±1.5·10⁻¹³, ±9·10⁻¹³) | −1.4·10⁻⁵, −8·10⁻⁵ (K contains 0) | no (ρ = 8.0) | r6/excl_control_stable.json |

The point (0.37, −0.90) was the one of the pilot run; its choice is not an argument. A box of area (6·10⁻⁵)² = 3.6·10⁻⁹
costs 90 s, and the region in which a fixed point could lie was not delimited, so **no cover was attempted and claim 3
is not proved**. No ring was found at that D in float64 (notes/RING_END.md), which is *numerical evidence*.

## 6. Claim 4: how far the true field may be

For a field ã = a + δa with max(|δa|, |δa_x|, |δa_xx|, |δa_xxx|) ≤ δ and |δν| ≤ δ, over the phase t ∈ [0, 2π] and the
a-priori tube of the enclosed orbit widened by the margin 10⁻⁵, `Rays.pert_consts` encloses over each step's tube the
bounds (all of F = (x + y/R, R/x − a a_x/R) with the ν factor left out): F_v = sup \|F\|, L = sup of the row sums of
\|D_z F\|, c₁ = sup(\|F_a\| + \|F_{a_x}\|), c₂ = sup of the row sums of \|∂²F/∂z∂α\| over α = a, a_x, a_xx, and L₂ = sup
of the row sums of \|D_z² F\| (jets of K = 2 in (x, y, α₀..α₃), with the αs balls of radius δ). Per step
(`lohner_echo`): L_z = νL, c₁' = (ν c₁ + F_v + c₁ δ) δ, the flow differs from the stored one by at most p = c₁'(e^{L_z
h} − 1)/L_z, added to d; c₂' = (ν c₂ + L + c₂ δ) δ and the step Jacobian by at most X = h (c₂' + ν L₂ p) e^{(L_z + c₂')
h}, added to S as ±X. The step fails if 2 p e^{L_z h} is not below the margin (the perturbed orbit must stay in the
tube). a_xxx enters only through L₂, which makes the bound conservative. The statement of claim 1 then holds for every
field ã in this norm for which the Krawczyk test with the added slack closes. The derivation of p and X (a Grönwall
argument) was done again by a second reader, with the same result. The code has no control against a planted
perturbation, only the sequence below, where the box fails to close as δ grows.

**Result.** (`ring --delta=δ --iters=0`, r7; the box is in the table)

| ring | δ | r | closes | ρ | K/r |
|---|---|---|---|---|---|
| stable | 10⁻¹⁰ | 2·10⁻⁷ | yes | 0.144 | 0.15, 0.89 |
| stable | 2·10⁻¹⁰ | 4·10⁻⁷ | no | 0.289 | 0.18, 1.04 |
| unstable | 3·10⁻¹¹ | 1.5·10⁻⁷ | yes | 0.367 | 0.10, 0.83 |
| unstable | 4·10⁻¹¹ | 2·10⁻⁷ | yes | 0.490 | 0.12, 0.96 |
| unstable | 5·10⁻¹¹ | 1.5·10⁻⁷ | no | 0.368 | 0.14, 1.15 |

Both rings of claim 1 exist and keep their kind for every field within δ = 4·10⁻¹¹ of the stored one in this norm (and
the stable ring alone for 10⁻¹⁰). A failure at one r does not show that no r works; r was
not scanned.

**Comparison with samplings (numerical evidence, not a bound).** `ring_end_fielddiff.py` takes the same norm between the
stored field and the field of another sampling of the same state, as float64 maxima over a grid of 24 values of t in [0,
2π) and 9 of x in [0.30, 0.46]:

| other sample | δa | δa_x | δa_xx | δa_xxx | δν |
|---|---|---|---|---|---|
| nq240 | 1.6·10⁻¹⁰ | 4.0·10⁻⁸ | 2.0·10⁻⁵ | 1.3·10⁻² | 0 |
| h24, nq160 | 8.6·10⁻¹¹ | 2.1·10⁻⁸ | 9.0·10⁻⁶ | 2.6·10⁻³ | 0 |
| nq40 | 2.7·10⁻¹⁰ | 2.7·10⁻⁸ | 8.1·10⁻⁶ | 2.6·10⁻³ | 0 |

The norm of these differences is 10⁻² to 10⁻³ (all from a_xxx), and even δa alone is 10⁻¹⁰, so the other samplings lie
far outside δ = 4·10⁻¹¹: **claims 1 and 2 are statements about the stored field**, and their persistence in the true
solution is not proved. The claim for the family (claim 2) has no δ run.

## 7. Claim 5: light near the lower ring stays near it

**Statement.** At the stable ring of claim 1 the rotation number ρ = θ/2π with cos θ = ½ tr DP is enclosed away from
k⁻¹ℤ for k ≤ 4, and the twist coefficient of the Birkhoff normal form is enclosed away from 0. *Certified* for the
stored field. Moser's twist theorem then gives the persistence of orbits near the ring, with the assumptions below.

**Test.** `lohner_third` carries the first three derivatives (J, Ψ, T) of P over the box of claim 1. With μ = e^{iθ}, v
= (J₀₁, μ − J₀₀) the eigenvector, ℓ = (J₁₀, μ − J₀₀)/(ℓ·v) the left one, and g₂₀ = ℓ·Ψ(v, v), g₁₁ = ℓ·Ψ(v, v̄), g₀₂ =
ℓ·Ψ(v̄, v̄), g₂₁ = ℓ·T(v, v, v̄), the map in the coordinate w of v is w → μ w + ½ g₂₀ w² + g₁₁ w w̄ + ½ g₀₂ w̄² + ½ g₂₁
w² w̄ + …, with the normal form w → μ w (1 + d |w|²) where

```math
c_1 = \frac{g_{20} g_{11} (1 - 2\mu)}{2(\mu^2 - \mu)} + \frac{|g_{11}|^2}{1 - \bar\mu} + \frac{|g_{02}|^2}{2(\mu^2 - \bar\mu)} + \frac{g_{21}}{2},
\qquad d = \bar\mu\, c_1 ,
```

the formula of the Neimark–Sacker normal form in Kuznetsov, *Elements of Applied Bifurcation Theory* *(unverified:
written from memory, not read here)*; it is checked here only by the planted map below. Re d is the decay per |w|², zero
for an area-preserving map; Im d is the twist. The code requires the Krawczyk test to close, ρ to avoid k⁻¹ℤ for k ≤ 4
(so μᵏ ≠ 1 and no denominator vanishes), Im d to exclude 0 and Re d to contain 0.

**Result.** (r7/twist_stable.json; r = 2·10⁻¹⁰, order 24, 128 steps, 137 s)

| quantity | enclosure |
|---|---|
| ρ of the Krawczyk test | 1.3·10⁻⁴ |
| trace | [0.86431908, 0.86433550] |
| det | [0.99996686, 1.0000332] |
| rotation number | [0.17887441, 0.17887587] |
| Re d | [−0.655, 0.655] (contains 0) |
| Im d | [−262.744, −261.446] |

**Controls.**

| control | result |
|---|---|
| the area-preserving Hénon map of the same `birkhoff` code, α = 0.9 (r8/henon.log) | ρ = 0.143239448783, Re d = 0 ± 1.3·10⁻⁴⁶, Im d = −0.987119609750; the float64 orbit twist per \|w\|² (2·10⁶ iterates) at amplitudes 0.01, 0.02, 0.04 is −0.98172, −0.97637, −0.96645: a line through the first two extrapolates to −0.98707 at amplitude 0, against Im d = −0.98712 |
| the same with the cubic tensor changed (`--henon=0.9 --mutate=T`, r8/henon_mutT.log) | Re d = 0.0286: the area-preservation test fires; the orbit twist (−1.288, −1.127, −1.025) no longer matches Im d = −1.023 at small amplitude |
| `twist --mutate=T` on the ring, r7/twist_stable_mutT.json | Re d ∈ [44.3, 45.6] excludes 0, Im d ∈ [−139.7, −138.4], exit 1 |
| float64 RK4 orbits of the half echo (`ring_end_twist_float.py`, r7/twist_float.json), 800 iterates per orbit, amplitudes 2·10⁻³, 4·10⁻³, 8·10⁻³ | twist per \|w\|²: −259.8, −260.6, −270.5, Richardson −259.6; from the start with the sign of the offset flipped: −265.8, −263.9, −270.1, Richardson −266.4. The two estimates lie 0.7% above and 1.4% below the enclosure and differ by 2.6%: *numerical evidence* that agrees to about 2%, not a tight check. It shares only the stored field with the certificate. |

**Assumptions.**
1. The map in (x, π) is area preserving, being the return map of a time-periodic Hamiltonian flow, and (x, y) → (x, y/x)
   is a smooth change of variable for x > 0, so the map is conjugate to an area-preserving one and the twist
   coefficient is invariant; the enclosure of Re d contains 0, and the mutated map's does not. This is not proved by the
   code.
2. Moser's twist theorem for an analytic area-preserving map with an elliptic fixed point, μᵏ ≠ 1 for k = 1..4 and
   non-zero twist: invariant circles of the map around the fixed point accumulate at it (Moser; Siegel and Moser,
   *Lectures on Celestial Mechanics* *(unverified: neither was read here)*). Each circle bounds a disc that interior
   orbits never leave, so an orbit that starts inside a small enough circle stays near the ring at every return, and
   between returns by the Lipschitz bound of the flow over a period. The size of the discs is not enclosed.
3. The stored field is the field. The twist is enclosed to 0.5% of its value, but no δ run (claim 4) was made for Im d.

Not claimed: that light stays near the ring in the true solution.

## 8. Controls and reproduction

| control | what it does | result |
|---|---|---|
| planted field | a static a = 1 + k x² + m x⁴ with k chosen so that x = ½ is a photon sphere for all t (`plant`); m = −6 hyperbolic, m = 3 elliptic | both close and contain the exact ring (r3/ring_planted_m-6.json, ring_planted_m3.json); m = 0 is degenerate (trace 2.003) and kept as a log (r2/planted_degenerate_m0.log) |
| `--mutate=field` (claim 1) | one cosine coefficient changed by 10⁻³ | does not close: K/r 3.2·10⁴ and 2.2·10⁵, exit 1 (r2/mut_field.json) |
| `--mutate=field` (claim 2) | the same in the family | does not close: K/r 970, 5900, 216 (r7/family_mut_field.json) |
| D off the root by 2·10⁻⁴ (claim 2) | the Krawczyk test at a D that is not the root | does not close: K/r 16, 220, 2·10⁵ (r7/family_offD.json) |
| `--mutate=sign` | the sign of the a a_x/R term flipped | FAIL and exit 1, since the ray leaves the field's domain and no enclosure exists; the control fires, but not through a failed Krawczyk test |
| `--mutate=drop` (`dropcheck`) | the remainder left out at order 12 against order 36 | with remainder overlaps the order-36 value: True; dropped: False, exit 1 (r5/dropcheck_lo12.log) |
| exclusion at a ring | the test of claim 3 at the stable ring | not excluded, ρ = 8.0 (r6/excl_control_stable.json) |
| `derivs` | a_x .. a_xxxx against central differences of the one below at 24 points | relative disagreement 7·10⁻³⁰, 1·10⁻²⁸, 3·10⁻²⁸, 5·10⁻²⁸, exit 0 (r8/derivs.log); `--mutate=derivs` (sign of the a_xxx term): 59 and 12 in a_xxx and a_xxxx, exit 1 (r8/derivs_mut.log) |
| float64 value | every enclosure against `ring_end_rings.csv` | the `csv` field of r2/ring_stable.json and ring_unstable.json: all true |

**A defect found in this work.** `field_derivs` had the wrong sign in the a_xxx term until commit 81d028e88: the
finite-difference check of the field covered a, a_x and a_xx only. Claim 1 (K = 1) and the exclusions of claim 3 do not
use a_xxx. The first claim 2 run (r6) did: its b was [−19.96, −19.89] and is [−40.75, −40.63] after the fix (a is the
same, K/r moved from 0.12, 0.84 to 0.058, 0.41). The claim 4 runs were redone and the claim 2 and 5 results are those of
the fixed code.

**A defect in the plan.** Section 4 of the first version of this note said the variational equations were generated by
sympy; they are written by hand as truncated power series in the parameters (`Jet`), checked at the first derivatives by
the Krawczyk closing and by the `derivs` check of the field. Section 5 gave a reduction to N(t, x) ≤ 0 that was not
implemented.

**Second run.** All parts but the exclusions, the off-root box and the two larger planted fields were run again on
another machine, with the note and the program read by a second reader who derived the ray equations, the recursions of
the enclosure, the Krawczyk tests, the null vectors and the bounds of claim 4 again (raw folder
`I1335-ringpf-review-dh370`).

**Reproduction.** The commands are in `COMMANDS.md` of the raw folder `I1335-ringpf-dh610`, with the logs and JSON files
named above.
