# The cubic term of the two-lobed distortion at D = 4: what is built and what is missing (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/size_term.py`; logs in the raw folder
`I1335-sizeterm-dh170/` of choptuik-large-d-raw2. Not reviewed. Context:
[OUT_OF_ROUND_PUZZLE.md](OUT_OF_ROUND_PUZZLE.md).

**Verdict.** The cubic term c is not computed. The residual of the Einstein-scalar equations for an axisymmetric metric,
with its first, second and third orders in an amplitude, is built and passes four exact tests with a control each
(*numerical evidence*, section 2). The step that is missing is a solver for the l = 2 problem and its second and third
orders that converges in the number of x nodes at the harmonic truncation the background needs (section 3). So there is
no value of c, no threshold size and no period change from the equations, and the one-curve value c ≈ 8.5 of
OUT_OF_ROUND_PUZZLE.md stands as it was.

## 1. What is built
- `residual`: R_ab − (q/w) Hess_ab w − ∂_aφ ∂_bφ on the base (t, r, θ), the fibre equation and □φ, for any base metric
  g_ab, fibre radius w and field φ, as numerical jets (value, gradient, Hessian) with q = D − 3. No printed formulas.
- `metric_jets`, `field_jet`, `project`: the Regge-Wheeler form $`g_{tt}=-\alpha^2(1-H_0)`$, $`g_{tr}=H_1`$,
  $`g_{rr}=a^2(1+H_2)`$, $`g_{\theta\theta}=r^2(1+K)`$, $`w=r\sin\theta\sqrt{1+K}`$, $`\phi=\phi_0+\chi`$ with
  Gegenbauer harmonics $`C_l^{(q/2)}(\cos\theta)`$, and the projection of every residual component on l by
  Gauss-Gegenbauer quadrature. The orders in the amplitude come from Cauchy sums over complex amplitudes (`cauchy`).
- `linear_slots`: the first derivative of the projected residual in every field and every (t, r) derivative, by a
  complex step. It reproduces the coefficients of `cone_match.Problem` (section 2, test 2).
- `Colloc`: global Chebyshev collocation in x (rational map in x², b = 0.04) with the harmonics of τ as Toeplitz blocks,
  for the l ≥ 2 equations E_tθ, E_rθ, the constraint combination and the field equation.

## 2. Tests (`python3 solver/newmath/size_term.py check [--mutate=...]`)
All four are run on the D = 4 states `d4hm_D4.0000_M96.npz` and `d4hm_p1_D4.0000_M128.npz`. A residual counts as zero
when it is below 1% of what the same family leaves with the field coupling ∂φ∂φ dropped, and it must fall by a factor of
5 from M = 96 to M = 128.

| test | what is exact | result | control (exit 1) |
|---|---|---|---|
| 1 | Tangherlini, centre shifted along the axis, q = 1 and 2 | max residual 3.2e-15 | `--mutate=q` (wrong q): 6.7e-1 |
| 2 | first derivative against cone_match, l = 2, x = 0.45, E_tθ, E_rθ, G, E_tr, W | max entry difference 8.9e-15 of entries up to 30 | `--mutate=coupling`: 1.8 |
| 3 | pull-back by (t, r) → e^{ε f(θ)}(t, r), f = cos²θ + 0.4 cosθ, l = 0 to 6, orders 1 to 3 | table below | `--mutate=quad` (drop the (∂_θ s)² term of g_θθ): order 2 and 3 fail |
| 4 | time shift of the background as polynomials in H0, H2, K, χ, l = 0, orders 1 to 3 | table below | `--mutate=drop2` (drop the ε² part of H0): order 2 and 3 fail |

Largest residual over l at x = 0.45 (the whole table is in `r2/check_none.log`):

| test | order | M = 96 | M = 128 | coupling dropped |
|---|---|---|---|---|
| 3 | 1 | 6.3e-06 | 1.1e-07 | 5.4 |
| 3 | 2 | 4.0e-04 | 2.0e-05 | 12 |
| 3 | 3 | 2.8e-02 | 1.0e-03 | 35 |
| 4 | 1 | 9.4e-06 | 1.7e-07 | 8.1 |
| 4 | 2 | 6.0e-04 | 3.0e-05 | 17 |
| 4 | 3 | 3.7e-02 | 1.3e-03 | 46 |

The residual grows with the order and falls with M because it is the background's own residual, with τ-derivatives of
its high harmonics, shifted by a complex amount. The amplitude is 0.01 so that the factor $`e^{m\omega\rho}`$ on
harmonic m stays small.

The controls in `r2/exits.log`: none 0, quad 1, drop2 1, coupling 1, q 1.

## 3. What fails: the l = 2 rate by collocation
The collocation rate should come out at λ = −0.017385 + 0.537400i (`cone_match`). `r3/rates.log`:

| method | J | N | λ |
|---|---|---|---|
| cone_match | 6 | | 0.007099 + 0.539221i |
| cone_match | 8 | | −0.011752 + 0.538440i |
| cone_match | 12 | | −0.017067 + 0.537496i |
| cone_match | 16 | | −0.017366 + 0.537407i |
| Colloc | 6 | 16 | 0.049722 + 0.546229i |
| Colloc | 6 | 32 | 0.043890 + 0.533496i |
| Colloc | 6 | 64 | 0.006887 + 0.540682i |
| Colloc | 6 | 96 | 0.007038 + 0.538420i |
| Colloc | 12 | 24 | 0.009065 + 0.535941i |
| Colloc | 12 | 32 | −0.021591 + 0.559256i |
| Colloc | 12 | 40 | −0.044606 + 0.527058i |

At J = 6 the collocation rate tends to cone_match's value at the same J (difference 8e-4 in the imaginary part at N =
96), so the operator is right. The convergence in N is algebraic, not spectral, and the rate needs J ≥ 12 for 1e-4. At J
= 12 a node count of 96 means about 10⁴ unknowns (an estimate: one dense complex LU of that size is 2.5 GB), which is
too large to repeat for the l = 0, 2, 4 and 6 sectors of orders 2 and 3 in the memory of this task. My reading of the
cause (*conjecture*): the second exponent at the light cone, $`u^{D/2-1-\lambda-im\omega}`$ with real part about 1.017,
is almost a polynomial, so polynomials do not exclude it.

## 4. What is not done
- Orders 2 and 3: the sources (Cauchy jets of the l = 2 mode), the l = 0 sector with the period change, the second-order
  responses at l = 0, 2, 4 and the projection on the left null vector. The jet machinery for them exists and is tested
  (section 2); no order-2 or order-3 solve was run.
- The exact translation as a test at orders 2 and 3 in Regge-Wheeler gauge. It needs the nonlinear gauge completion of
  the shift, which was not derived. The first order of the translation (λ = 1) passes as a null vector of `Colloc` up to
  the τ truncation, and tests 3 and 4 cover the nonlinear terms in other families.
- Threshold size, period change against |A|², the picture and the tables: they need c.

A way forward: the linear problem and the sources on a grid that the light-cone series closes (cone_match's matching
with inhomogeneous terms, the sources integrated along with the first-order solution), instead of a global polynomial in
x.
