# Do gravity's waves of scalar type grow on solution 1 below D = 4? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/scalar_waves.py` (its docstring has the commands),
graph `plot_scalar_waves.py`, tables `scalar_waves_*.csv` beside them; logs and forecasts in the raw folder
`I1335-scalarw-win2/` of choptuik-large-d-raw2. Not reviewed.

A scalar-type perturbation moves the field and the metric together, with angular number l ≥ 2 on the sphere Sⁿ,
n = D − 2. The test field of [RING_WAVES.md](RING_WAVES.md) and the metric's vector type of
[VECTOR_WAVES.md](VECTOR_WAVES.md) are the other two kinds. D is a real number in these equations, and no whole D lies
between 3 and 4: growth below D = 4 is growth in the continued equations, not in a spacetime with a whole number of
dimensions.

**Verdict** (*numerical evidence*).

- Yes, and it starts higher than the other two kinds. l = 2 grows below D ≈ 3.98, l = 3 below 3.67, l = 4 below 3.60
  and l = 6 below about 3.555. The test field starts at 3.55 and the vector type at 3.52.
- So between D = 3.55 and 3.98 the first kind of wave to grow on solution 1 is the scalar type.
- At D = 4 every l run decays, and l = 2 and 3 agree with the published rates. l = 2 is closest to growing,
  Re λ = −0.0174.

No whole D lies between 3 and 4. This is growth in the continued equations, not in a spacetime with a whole number of
dimensions.

## 1. What is evolved (*checked symbolically*)

The equations are those of [SCALAR_MODES_EQS.md](SCALAR_MODES_EQS.md) (Regge-Wheeler gauge), imported from
`solver/inner_pert/scalar_modes_eqs.py`. The unknowns are

```math
W=\tfrac12\,(H_0+H_2-nK),\qquad Q=\frac{H_1}{\alpha a},\qquad K,\qquad\chi,\qquad H_0-H_2=(n-2)K .
```

The two first-order equations E_tθ and E_rθ are constraints M_a = 0. The evolved equations are

```math
E_{mn}-\nabla_{(m}M_{n)}=0,\qquad \Box\,\delta\phi+M^a\partial_a\phi=0 ,
```

with 2 rᶜM_c / r also taken from W's equation. Each of W, Q, K, χ then has the wave operator −α⁻²∂t² + a⁻²∂r² and no
other second derivative. By the contracted Bianchi identity M_a obeys wave equations of its own, so data with M_a = 0
keep it, and such a solution solves all of Einstein's equations.

The added term is what makes the center usable. On flat space the four equations are then triangular (W and χ couple to
nothing, Q and K only to W), with W, Q, K, χ going as r^(l+2), r^(l+1), r^l, r^l. Without it W and Q couple by
∓(2/r)∂t in their sum and difference, and the grid blows up (factors of 10⁸ and more in half an echo).

- `eqs` checks the second derivatives, the flat couplings and powers, the coefficients against the stored operator on
  explicit functions, and the constraints' own equations on flat space and on α² = 1/a² = 1 − μ/r^(n−1). Controls
  `--mutate=chat`, `coupling`, `nodamp`.
- The evolution is in ξ = ln x, x = r/(−t), τ = −ln(−t), with u = (W, Q, K, χ), Π = (∂τ + x∂ₓ)u / c, c = α/a, sixth
  order in ξ and RK4, no condition at x = 1. The map over half an echo ends with χ → −χ, and its largest eigenvalues
  μ = e^(λT) come from subspace iteration. Growth is Re λ > 0.
- The background's x-derivatives come from its field equations, and so do a_t and its derivatives (the momentum
  constraint). `bg` puts them back into the background equations: residuals of 5×10⁻⁶ or less of the terms for every
  sample used but one (D = 3.65, the M = 96 state: 4.8×10⁻⁵). Control `--mutate=norm`.
- Two choices matter, both at the ends of the grid. The dissipation inherited from the test-field solver is only a
  fourth difference in its end rows; with those rows the D = 6 rates are off by 0.01 and the constraints broken at
  that level, so the rows are left out (control `--mutate=ends`). And the inner end x_min must be small at low l (next
  section).

## 2. The filter: which eigenvalues are physical

The grid evolves solutions of the four equations whether or not M_a = 0, so some eigenvalues belong to the constraints.
Each eigenvector gets the size of each constraint relative to the sum of the sizes of its terms (the largest of two
times in the half echo), for M_t, M_r and, not used by the filter, the stored E_tr and G_tt, which the evolution does not
use. **The rule, set before the runs: a mode is kept if M_t and M_r are both at most 10⁻³, else dropped.** The CSV rows
give all four numbers for every kept and every dropped mode.

- Planted modes with a known verdict (`plant`): on flat space, exact solutions of the stored equations are kept, and
  exact solutions of the four evolved equations that break a constraint are dropped; on D = 4, l = 2 the leading kept
  mode is kept and the same vector with 10⁻² added to K is dropped. Controls: `--eps=0` plants nothing and exits 1.
- The residual of a kept mode is about 1000 times the residual of the background's own equations, so the sample of
  the background matters. On 240 nodes in x² that residual is 1.3×10⁻⁶ at D = 3.55 and the growing l = 4 mode reads
  1.2×10⁻³, just over the bar, on both stored states and on three grids. On 400 nodes it is 2.8×10⁻⁹ and the mode
  reads about 10⁻⁴, with the same rate. So D ≤ 3.6 and D = 4 use 400 nodes or more (560 at D = 3.4).
- While a converged mode that could be the leading one breaks the constraints by between 10⁻³ and 0.1, the grid is
  refined (x_min × 0.6, spacing × 0.75), at most twice. The bar does not move. Below D = 4.5, where only the sign is
  asked for, this is done only for Re λ above −0.3.
- The rate of a mode barely depends on x_min, but its constraint residual does, about as x_min^(2l+2): at D = 3.8, l = 2
  the growing mode reads 1.1×10⁻² at x_min = 0.01 and 7×10⁻⁶ at 0.003, with the rate unchanged to 2×10⁻⁵. At 0.01 the
  filter would drop physical modes and hide the growth. `default_xmin` sets it, 0.0015 to 0.01, smaller at low l and
  low D.

## 3. Planted truths

Bars set before each run.

PLANTED

## 4. Rates and where they change sign

The leading rate that keeps both constraints, Re λ, on the first set of background states (`scalar_waves_rates.csv`;
the second set is `scalar_waves_m2.csv`):

| D | l = 2 | l = 3 | l = 4 | l = 6 | l = 8 |
|---|---|---|---|---|---|
| 3.4 | not run | not run | not run | not run | not run |
| 3.5 | +0.4427 | not run | not run | +0.2413 | not run |
| 3.55 | +0.3832 | +0.2447 | +0.1543 | +0.0220 | not run |
| 3.6 | +0.3257 | +0.1418 | +0.0105 | −0.1975 | not run |
| 3.65 | +0.2712 | +0.0439 | −0.1272 | not run | not run |
| 3.7 | +0.2203 | −0.0481 | not run | none kept | not run |
| 3.8 | +0.1289 | −0.2139 | none kept | none kept | none kept |
| 4 | −0.0174 | −0.4810 | not run | none kept | not run |
| 5 | not run | not run | not run | not run | not run |

The growing modes oscillate: at each crossing Im λ is not zero. Where the sign changes (`scalar_waves_cross.csv`),
interpolating linearly, or by a parabola, between neighboring D:

| l | between D | crossing, linear | crossing, parabola |
|---|---|---|---|
| 2 | 3.8 and 4 | 3.976 | 3.972 |
| 3 | 3.65 and 3.7 | 3.674 | 3.673 |
| 4 | 3.6 and 3.65 | 3.604 | 3.604 |
| 6 | 3.55 and 3.6 | 3.555 | 3.555 |

"Two grids" are the run's grid and one with 0.75 of its spacing; "two states" are backgrounds with different numbers
of harmonics. All four give the same crossing to the digits shown. So the spread that matters is that of the
interpolation between D values: 0.004 at l = 2, where no solution at D = 3.9 was at hand and the step is 0.2.
These are spreads over choices, not error bounds.

## 5. l = 2 at D = 4, and the work closest to it

PUBLISHED

Read for this, on l = 2 about solution 1 at D = 4:

- J. M. Martín-García and C. Gundlach, Phys. Rev. D 59, 064031 (1999), arXiv:gr-qc/9809059 (Table I and the text
  around it). Linear perturbations: every non-spherical one decays, l = 2 most slowly, (κΔ, ωΔ/2π) = (−0.07, 0.3).
- M. W. Choptuik, E. W. Hirschmann, S. L. Liebling and F. Pretorius, Phys. Rev. D 68, 044007 (2003),
  arXiv:gr-qc/0305003 (the abstract, introduction and growth-rate discussion). Nonlinear axisymmetric evolutions show a
  growing l = 2 deviation, with a rate they put at 0.1 to 0.4; they say their accuracy cannot decide whether it grows
  in the continuum limit.
- T. W. Baumgarte, Phys. Rev. D 98, 084012 (2018), arXiv:1807.10342 (abstract, introduction and the comparison with
  perturbation theory). Nonlinear axisymmetric evolutions: small deformations are damped, consistent with the 1999
  rate and frequency; large ones grow, which is read as a nonlinear effect.

The rows here are linear perturbations, so they speak to the first paper and to the small deformations of the third.

## 6. What is not done

- No solution-1 state at D = 3.9 was at hand, so D = 3.9 is not run and the l = 2 crossing rests on D = 3.8 and 4.
- Not run, for time: l = 8 with the second state; l = 6 with the second state at D = 3.5 and 3.6; l = 6 and 8 at D = 4
  and 3.65 (l = 6 at D = 4 ran).
- At D = 3.7 to 4 the decaying modes of l ≥ 4 mostly break the constraints by more than the bar at the grid used, so
  the tables read "none kept" there. That says nothing about their rates; the unkept ones found near zero are all far
  from the bar (M of order 1).
- The second harmonic count at D = 3.65 is M = 128 against M = 96. The M = 96 state solves the background equations
  only to 4.8×10⁻⁵, above the 10⁻⁵ bar of `bg`; the two agree on every rate shown.
- One method (this time evolution). No second method on the same D, l.
- Not reviewed.
