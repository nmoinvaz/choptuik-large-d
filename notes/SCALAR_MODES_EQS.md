# Scalar-type perturbations on a time-dependent scalar-field background: the equations (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_pert/scalar_modes_eqs.py`. Not reviewed. No rates are
computed here (steps 2 to 4 of the issue are not done; section 6 says what they cost). The vector type is in
[A_all_modes_vector.md](../proof/A_all_modes_vector.md).

**Summary.** For l ≥ 2 and any n, in Regge-Wheeler gauge the unknowns are H0, H1, H2, K (metric) and χ (the field), five
functions of (t, r). One equation is algebraic (H0 = H2 + (n−2)K), three are constraints (E_tr, the Hamiltonian one,
E_tθ; E_rθ is a first-order evolution equation), and the rest are second order in t. The free data are four functions of
r: two degrees of freedom, each with a value and a velocity. The equations were derived by sympy on a warped product
with n symbolic (*checked symbolically*): for symbolic l against explicit harmonics l = 1, 2, 3 at q = 2 (D = 5) and q =
7/3; against gauge invariance; and the l = 1 translation, which is in this gauge and has rate λ = 1 (*checked
symbolically*, section 4). Section 5 puts them in the self-similar variables.

## 1. The equations
Background ds² = −α²dt² + a²dr² + r²dΩ_n, φ₀(t, r), R_mn = κ∂_mφ∂_nφ, q = n − 1 = D − 3, L = l(l + n − 1). Perturbation
(RW gauge, scalar harmonic Y, ΔY = −LY): h_tt = α²H0 Y, h_tr = H1 Y, h_rr = a²H2 Y, h_ij = r²K Y γ_ij, h_ai = 0, δφ = χ
Y. The equation is E_mn = R_mn − κ∂_mφ∂_nφ = 0, linearized. S^n = dθ² + sin²θ dΩ_q makes (t, r, θ) a base with fibre S^q
and warp r sin θ, so that R_mn = Ric_B − (q/w)Hess w and R_ij = ĝ_ij S with S = (q−1) − wΔ_Bw − (q−1)|∇w|², all
polynomial in q. Y(θ) is zonal; Y'' is replaced by −LY − q cot θ Y'. The first-order equations, with the background's E
= 0 left in the coefficients (`scalar_modes_eqs.py show` prints all of them, and `selfsim` their self-similar form):

- **Traceless part of E_ij** (absent at l = 1): (n−2)K + H2 − H0 = 0. Algebraic. For n = 2 it is H0 = H2. The equations
  below have it put in, so they hold as printed for l ≥ 2 only. The translation of section 4 has H0 = H2 + qK instead,
  and at l = 1 the trace equation is the Y coefficient of E_θθ minus q/2 times the traceless one, since cot θ Y' = −Y
  (`mode_scalar.py`, [A_all_modes_scalar.md](../proof/A_all_modes_scalar.md)).
- **E_tθ** (constraint: no second time derivatives):
  H1_r/(2a²) − (H2_t + qK_t)/2 − (a_t/a)H2 − (q−1)(a_t/(2a))K − κφ₀_t χ + [α_r/α − a_r/a + (q−1)/r] H1/(2a²) = 0.
- **E_rθ** (evolution of H1):
  (H2_r − K_r)/2 − H1_t/(2α²) + [α_r/α + (q−1)/(2r)]H2 + (q−1)(α_r/α − 1/r)K/2 + (α_t/α − a_t/a)H1/(2α²) − κφ₀_r χ = 0.
- **E_tr** (constraint): −(q+1)K_tr/2 + (q+1)H2_t/(2r) + (q+1)(α_r/α − 1/r)K_t/2 + (q+1)(a_t/a)K_r/2 − κφ₀_t χ_r − κφ₀_r
  χ_t + [L/(2r²) + B]H1 = 0, with B built from the background's second derivatives (vanishing combinations excluded, see
  `show`).
- **Hamiltonian constraint** (G_tt − κT_tt, no second time derivatives): −(q+1)α²K_rr/(2a²) + (q+1)α²H2_r/(2ra²) +
  (q+1)a_t K_t/(2a) − κ(α²/a²)φ₀_r χ_r − κφ₀_t χ_t + (terms in K_r, H2, K, χ) = 0.
- **Field equation** δ(□φ) = 0: χ_rr/a² − χ_tt/α² + (first derivatives of χ) − Lχ/r² + φ₀-weighted terms in H1_r, H1_t,
  H2_r, H2_t, K_r, K_t, K and χ (the coupling) = 0. The trace part of E_ij and E_rr are second order in t (in K and H2).

Which are constraints is checked by the derivative content (`constraints`, 4 s, exit 0): the Einstein-form tt
combination, E_tr, E_tθ and E_rθ have no second time derivative of H1, H2, K or χ; E_rr, the trace of E_θθ and the field
equation have. The traceless equation of E_θθ and of the fibre block agree.

**Minimal set and data.** Unknown after the traceless equation: H1, H2, K, χ. Evolve H1 by E_rθ, H2 + qK by E_tθ, K by
the trace equation, χ by the field equation. Data on a slice: H1, H2, K, K_t, χ, χ_t (H1_t and H2_t follow); E_tr and
the Hamiltonian constraint cut them to four: K, K_t, χ, χ_t, with H2 from the Hamiltonian constraint (an ODE in r) and
H1 from E_tr. That the constraints are then propagated is the contracted Bianchi identity; I did not check it. Two
degrees of freedom, as expected: the field and one gravitational scalar-type mode.

**At the center** (`constraints`, flat background, static power r^s): a nonzero (H0, H2, K) needs s = l, s = −(l + q) or
s = 1 − q; the regular one is s = l, with H2 = K and H0 = qK at leading order, and H1 = O(r^(l+1)) (from E_tθ), χ =
O(r^l). The two others are excluded.

## 2. Checks (`scalar_modes_eqs.py check`, each one can fail)
1. Symbolic l (Y'' reduced) equals the explicit harmonics l = 1, 2, 3 for all E_mn, E_F and W, at q = 2 (D = 5) and q =
   7/3, in exact arithmetic with polynomial fields. `--mutate=angular` (L = l²) fails it.
2. A diffeomorphism ξ = (TY, RY, ZY'/r²) with δφ = ξ·∂φ₀ gives δE = L_ξE (the field equations of the background) for the
   general perturbation (H0, H1, H2, J0, J1, K, G, χ), l = 1, 2, 3, all functions free. This tests the linear operator
   without the harmonic reduction, off shell. `--mutate=coupling` (drop κ∂(δφ)∂φ₀) fails it.
3. `translation` (section 4) and `constraints` (section 1) and `selfsim` (section 5).

## 3. Why n stays symbolic
The Ricci tensor of a warped product with a fibre S^q of dimension q depends on q polynomially, so no value of n is
chosen.

## 4. l = 1: the translation (*checked symbolically*)
The Cartesian translation ∂_z of the background is ξ = cos θ ∂_r − (sin θ / r)∂_θ, but h_rθ = (1 − a²) sin θ is not
zero. Taking ξ^r = cos θ / a² (a gauge change by (T, R, Z) = (0, 1/a², r)) gives h_tθ = h_rθ = 0 and H0 = −2α_r/(α a²),
H1 = −2a_t/a, H2 = −2a_r/a³, K = 2(1 − a²)/(r a²), χ = φ₀_r/a²  (times ε, a length). For l = 1 the term G·Y'' of the
general perturbation joins K, hence 1 − a² (the Cartesian vector has Z = r, so G = 2/r). Every field is ε/(−t) times a
function of (τ, x), so the rate is λ = 1 for any self-similar background (`translation`: F(st, sr)·s = F(t, r) at s =
e^{2π} for sample fields, and the control with s² fails). It solves the first-order equations up to L_ξE for every α, a,
φ₀ (free functions) at q = 2, and exactly, with δE = 0, on Tangherlini (α² = 1/a² = 1 − μ/r^q, φ₀ = 0) at q = 3 and 4.
`translation --mutate=coupling` fails (the identity with χ dropped), `--mutate=gauge` (ξ^r = cos θ) fails (h_rθ ≠ 0).

## 5. Self-similar variables and what a solver needs
With τ = −ln(−t), x = r/(−t): ∂_t → e^τ(∂_τ + x∂_x), ∂_r → e^τ∂_x, and a, α = ca, φ₀ functions of (τ, x) (`selfsim`: the
factor e^τ for E_tθ, E_rθ and e^(2τ) for E_tr, the Hamiltonian constraint and the field equation cancels from every
term; `--mutate=coord` fails). A mode is e^(λτ) times a series in u = ex² and harmonics μ of ωτ. The fields need the
background's c, E (a² = 1 + e₁uE) and the field's derivatives from the series Y, Z of conv.py; the normalization of κφ₀
against Y was not checked here. A solver of the kind of `mode_tensor.py` needs:
- unknowns: (K, H2, H1, χ) and their (∂_τ + x∂_x) derivatives as coefficients on powers j and harmonics μ; four fields
  with two orders each, so a block about 4× the size of the tensor pair (N ≈ 3400 at J = 46, M = 17);
- the equations E_rθ, E_tθ, the trace equation and the field equation as first-order evolution in τ, and E_tr and the
  Hamiltonian constraint solved for H1 and H2 (triangular in j; the flat diagonals (s − l)(s + l + q) do not vanish for
  s = l + 2j, j ≥ 1). The constraint not solved for must stay at rounding level on every eigenvector;
- the center: K, H2, χ = x^l × (even in x), H1 = x^(l+1) × (even), H0 from the traceless relation, and the exponents l
  only.

## 6. Cost of the rates (estimated before they were run)
The rates at D = 200 to 10000 are now in [A_all_modes_scalar.md](../proof/A_all_modes_scalar.md); D = 4 is not started.
D = 4 and the table of Martín-García and Gundlach need the grid solution at D = 4 (the series of conv.py has radius ≈
0.07 in u, the light cone is at 1/n = 0.5): that is a new solver, days. Following ℓ = 2 from D ≈ 200 up uses the states
we have; writing and validating the block above, with the l = 1 translation (λ = 1) and a D = ∞ limit as controls, is
about one session, and each rate costs about 8× the tensor eigenvalue solve (N³): 2 to 3 minutes per case, an hour for a
table like the vector one on 3 processes (estimates, not run).

## 7. Not done and not proved
Propagation of the constraints; the equations in the Einstein form for the note's use with the background equations
substituted (the coefficients keep E = 0 unsubstituted); the D = ∞ limit of the block (whether it depends on λ and l
only through λ + l); the relation of L2_MODE.md's mode to the rates here was found later (it is mode A of
A_all_modes_scalar.md). Check against the covariant equations at D = 5 is the same calculation as section 2 (n = 3), not
an independent covariant derivation.
