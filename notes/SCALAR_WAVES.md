# Do gravity's waves of scalar type grow on solution 1 below D = 4? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/scalar_waves.py` (its docstring has the commands),
graph `plot_scalar_waves.py`, tables `scalar_waves_*.csv` beside them; logs and forecasts in the raw folder
`I1335-scalarw-win2/` of choptuik-large-d-raw2. The checks, their controls and fifteen sets of rates were run again on
a second machine, with the same digits (raw folder `I1335-scalarw-review-dh370/`).

A scalar-type perturbation moves the field and the metric together, with angular number l ≥ 2 on the sphere Sⁿ,
n = D − 2. The test field of [RING_WAVES.md](RING_WAVES.md) and the metric's vector type of
[VECTOR_WAVES.md](VECTOR_WAVES.md) are the other two kinds. D is a real number in these equations.

**Verdict** (*numerical evidence*).

- Yes, and l = 2 starts far higher than the other two kinds. l = 2 grows below D ≈ 3.97, l = 3 below 3.67, l = 4
  below 3.60, l = 6 below 3.555 and l = 8 below 3.535.
- The test field starts at 3.55 and the vector type at 3.52. So between D = 3.55 and 3.97 the first kind of wave to
  grow on solution 1 is the scalar type. l = 2, 3, 4 and 6 start above 3.55, l = 8 below it.
- At D = 4, l = 2 and 3 decay and agree with the published rates. l = 2 is closest to growing, Re λ = −0.0174. At
  l = 4 and 6 no mode passes the filter there, so nothing is said about their rates.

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
  constraint). `bg` puts them back into the background equations, with a bar of 10⁻⁵ of the terms. Some states used
  miss it, and the bar is not moved for them: D = 3.65 with M = 96 (4.8×10⁻⁵), D = 3.85 with M = 96 (1.4×10⁻⁵), and
  the states at D = 3.85 to 3.95 with M = 64 (4.8×10⁻⁴ to 6.9×10⁻⁴) and M = 48 (3.6×10⁻³ to 6.1×10⁻³). The last two
  serve as the second and a coarse state. Control `--mutate=norm`.
- Two choices matter, both at the ends of the grid. The dissipation inherited from the test-field solver is only a
  fourth difference in its end rows; with those rows the D = 6 rates are off by 0.01 and the constraints broken at
  that level, so the rows are left out (control `--mutate=ends`). And the inner end x_min must be small at low l (next
  section).

## 2. The filter: which eigenvalues are physical

The grid evolves solutions of the four equations whether or not M_a = 0, so some eigenvalues belong to the constraints.
Each eigenvector gets the size of each constraint relative to the sum of the sizes of its terms (the largest of two
times in the half echo), for M_t, M_r and, not used by the filter, the stored E_tr and G_tt, which the evolution does
not use. **The rule, set before the runs: a mode is kept if M_t and M_r are both at most 10⁻³, else dropped.** The CSV
rows give all four numbers for every kept and every dropped mode.

- Planted modes with a known verdict (`plant`): on flat space, exact solutions of the stored equations are kept, and
  exact solutions of the four evolved equations that break a constraint are dropped; on D = 4, l = 2 the leading kept
  mode is kept and the same vector with 10⁻² added to K is dropped. Controls: `--eps=0` plants nothing and exits 1.
- The residual of a kept mode follows the residual of the background's own equations, so the background matters. Error
  from sampling it is amplified about 1000 times: on 240 nodes in x² that residual is 1.3×10⁻⁶ at D = 3.55 and the
  growing l = 4 mode reads 1.2×10⁻³, just over the bar, on both stored states and on three grids. On 400 nodes it is
  2.8×10⁻⁹ and the mode reads about 10⁻⁴, with the same rate. So D ≤ 3.6 and D = 4 use 400 nodes or more (560 at
  D = 3.4).
- While a converged mode that could be the leading one breaks the constraints by between 10⁻³ and 0.1, the grid is
  refined (x_min × 0.6, spacing × 0.75), at most twice. The bar does not move. Below D = 4.5, where only the sign is
  asked for, this is done only for Re λ above −0.3.
- At l = 8 and D = 3.5 and 3.55 the runs are made directly on a finer grid, without the refinement (`--refine=0`):
  spacing 0.01 at 3.5 and 0.0085 at 3.55. There the residual is set by the spacing and not by x_min. At D = 3.55 the
  mode at −0.0862 reads 2.6×10⁻², 6.9×10⁻³, 1.1×10⁻³ and 5.0×10⁻⁴ at spacings 0.02, 0.015, 0.01 and 0.0085, with
  the rate unchanged to 10⁻⁴. The run at 0.01 is just over the bar, so the one at 0.0085 is used. It has no checks of
  its own; those of the 0.01 run move the rate by 10⁻⁶ (the raw folder's `check_l8_D3.55_h0.01.csv`).
- Error from the number of harmonics M of the background passes to the residual at about its own size, and the rate
  does not move. At l = 2, the growing mode, with the larger of M_t and M_r and, after the slash, the larger residual of
  the background's equations (`scalar_waves_m3.csv`, `scalar_waves_m2.csv`, `scalar_waves_rates.csv`; `bg`):

| D | Re λ | M = 48 | M = 64 | M = 96 |
|---|---|---|---|---|
| 3.85 | +0.0881 | 9.5×10⁻³ / 6.1×10⁻³ | 1.2×10⁻³ / 6.9×10⁻⁴ | 1.2×10⁻⁵ / 1.4×10⁻⁵ |
| 3.9 | +0.0503 | 6.1×10⁻³ / 4.5×10⁻³ | 7.5×10⁻⁴ / 5.4×10⁻⁴ | 6.4×10⁻⁶ / 9.3×10⁻⁶ |
| 3.95 | +0.0152 | 4.1×10⁻³ / 3.6×10⁻³ | 4.9×10⁻⁴ / 4.8×10⁻⁴ | 4.4×10⁻⁶ / 6.4×10⁻⁶ |

  So at M = 48 the rule drops the mode, at M = 64 it drops it at D = 3.85 only, and at M = 96 it keeps it everywhere. A
  finer grid does not mend these, so the D = 3.85 run at M = 64 and the M = 48 runs are made without the refinement
  (`--refine=0`). The D = 3.85 rate of the second set therefore takes no part in the crossings.
- The rate of a mode barely depends on x_min, but its constraint residual does, about as x_min^(2l+2): at D = 3.8, l = 2
  the growing mode reads 1.1×10⁻² at x_min = 0.01 and 7×10⁻⁶ at 0.003, with the rate unchanged to 2×10⁻⁵. At 0.01 the
  filter would drop physical modes and hide the growth. `default_xmin` sets it, 0.0015 to 0.01, smaller at low l and
  low D.

## 3. Planted truths

Bars set before each run. Every control exits 1.

| Check | Result | Bar | Control |
|---|---|---|---|
| `eqs`, the equations, symbolic | pass | exact | `--mutate=chat`, `coupling`, `nodamp` |
| `bg`, background on the grid | pass | 10⁻⁵ | `--mutate=norm` |
| `mms`, manufactured solution | error 3.3×10⁻¹⁰, order 6.0 | 10⁻⁶, order above 3 | `--mutate=chat` |
| `flat`, 48 exact solutions of flat space | pass | 10⁻⁵ | `--mutate=chat`, `angular`, `nodamp` |
| `plant`, the filter | keeps and drops as planted | the filter | `--eps=0`, `--mutate=chat` |
| l = 1 at D = 5, against the gauge equation | within 2.4×10⁻⁴ | 10⁻³ | wrong gauge equation |
| l = 2 at D = 6, 5, against the grid solver | within 2.1×10⁻⁴ | 5×10⁻³ | `--mutate=ends` |
| l = 3 at D = 6, 5, against the grid solver | within 1.1×10⁻³ | 10⁻² | |
| l = 2 at D = 4, published | −0.0174 and 0.537, against −0.0203 and 0.547 | 0.02 and 0.05 | |
| l = 3 at D = 4, published | −0.481 and 0.702, against −0.479 and 0.729 | 0.03 and 0.05 | |

- The grid solver is [mode_scalar_grid.py](../solver/inner_conv/mode_scalar_grid.py), in another gauge and with no code
  in common.
- The l = 1 translation has rate 1, but it is not in this system's gauge: at l = 1 the traceless equation is absent, and
  the translation has H₀ = H₂ + (n − 1)K where this system sets H₀ − H₂ = (n − 2)K. The three rightmost kept rates of
  the full l = 1 system (+0.7216, +0.4132 ± 1.3101i, −0.3265) are instead those of the gauge changes that keep the
  condition, computed from their own equation, which uses no field equation. This replaces the planned check.
- The published values are Table I of Martín-García and Gundlach, κΔ and ωΔ/2π, turned into λ with the period. The
  table's own l = 2 entries over its five grids run from κΔ = −0.08 to −0.06, that is Re λ from −0.023 to −0.017.

## 4. Rates and where they change sign

The leading rate that keeps both constraints, Re λ, on the first set of background states (`scalar_waves_rates.csv`;
the second set is `scalar_waves_m2.csv`):

| D | l = 2 | l = 3 | l = 4 | l = 6 | l = 8 |
|---|---|---|---|---|---|
| 3.4 | +0.5556 | not run | not run | not run | not run |
| 3.5 | +0.4427 | +0.3504 | +0.3005 | +0.2413 | +0.2010 |
| 3.55 | +0.3832 | +0.2447 | +0.1543 | +0.0220 | −0.0862 |
| 3.6 | +0.3257 | +0.1418 | +0.0105 | −0.1975 | not run |
| 3.65 | +0.2712 | +0.0439 | −0.1272 | not run | not run |
| 3.7 | +0.2203 | −0.0481 | −0.2571 | none kept | not run |
| 3.8 | +0.1289 | −0.2139 | none kept | none kept | none kept |
| 3.85 | +0.0881 | not run | not run | not run | not run |
| 3.9 | +0.0503 | not run | not run | not run | not run |
| 3.95 | +0.0152 | not run | not run | not run | not run |
| 4 | −0.0174 | −0.4810 | none kept | none kept | not run |
| 5 | −0.3697 | −1.1340 | not run | not run | not run |

The growing modes oscillate: at each crossing Im λ is not zero. Where the sign changes (`scalar_waves_cross.csv`),
between neighboring D, by a line through them, a parabola through three and a cubic through four:

| l | between D | crossing, linear | crossing, parabola | crossing, cubic |
|---|---|---|---|---|
| 2 | 3.95 and 4 | 3.973 | 3.973 | 3.973 |
| 2, published rate at D = 4 | 3.95 and 4 | 3.971 | 3.971 | 3.972 |
| 3 | 3.65 and 3.7 | 3.674 | 3.673 | 3.673 |
| 4 | 3.6 and 3.65 | 3.604 | 3.604 | 3.604 |
| 6 | 3.55 and 3.6 | 3.555 | 3.555 | — |
| 8 | 3.5 and 3.55 | 3.535 | — | — |

At l = 2 the rates on the near side are +0.0881, +0.0503 and +0.0152 at D = 3.85, 3.9 and 3.95, and −0.0174 at 4.
With the published rate −0.0203 at D = 4 in place of ours, the l = 2 crossing moves down by 0.002, to 3.971 (line and
parabola) or 3.972 (cubic). So over the three fits and the two rates at D = 4 it lies between 3.971 and 3.973.

A grid with 0.75 of the spacing gives the same figures at l = 2 to 6. So does the second set of states, with another
number of harmonics, at l = 2, 3 and 4. It was not run for a crossing at l = 6 or 8. l = 8 rests on two values of D,
so it has the line only. These are spreads over choices, not error bounds.

## 5. l = 2 at D = 4, and the work closest to it

Read for this, on l = 2 about solution 1 at D = 4:

- J. M. Martín-García and C. Gundlach, Phys. Rev. D 59, 064031 (1999), arXiv:gr-qc/9809059 (Table I and the text
  around it). Linear perturbations: every non-spherical one decays, l = 2 most slowly, (κΔ, ωΔ/2π) = (−0.07, 0.3).
- M. W. Choptuik, E. W. Hirschmann, S. L. Liebling and F. Pretorius, Phys. Rev. D 68, 044007 (2003), arXiv:gr-qc/0305003
  (the abstract, introduction and growth-rate discussion). Nonlinear axisymmetric evolutions show a growing l = 2
  deviation, with a rate they put at 0.1 to 0.4 (their ε² = 0) and 0.05 to 0.15 (ε² = 2/3); they say their accuracy
  cannot decide whether it grows in the continuum limit.
- T. W. Baumgarte, Phys. Rev. D 98, 084012 (2018), arXiv:1807.10342 (abstract, introduction and the comparison with
  perturbation theory). Nonlinear axisymmetric evolutions: small deformations are damped, consistent with the 1999
  rate and frequency; large ones grow, which is read as a nonlinear effect.

The rows here are linear perturbations, so they speak to the first paper and to the small deformations of the third.

## 6. What is not done

- At D = 3.4 and at D = 3.85 to 3.95 only l = 2 is run.
- The second set of states is not run at l = 8, at D = 3.4 or 5, at l = 6 except D = 3.55, or at D = 3.5 beyond l = 2.
- l = 6 at D = 3.65 and 5, l = 8 at D = 3.6 to 3.7, 4 and 5, and l = 4 at D = 5 are not in the table. At D = 3.6, l = 8
  the first iteration ran, and its nearly kept mode, at −0.378, breaks the constraints by 9×10⁻³.
- Where the table reads "none kept" (l ≥ 4 decaying fast), every mode found breaks the constraints by more than the bar
  at the grid used. That says nothing about their rates.
- The l = 3 mode at D = 6 agrees with the grid solver but is dropped by the rule: it breaks the constraints by
  5.7×10⁻³ on the first grid, and two refinements bring that only to 2.5×10⁻³ (in the run's log). The refined run's
  grid checks did not finish, so the row in the CSV is the first grid's (`--refine=0`), with its three checks.
- The second set at D = 3.65 is M = 128 against M = 96. The M = 96 state solves the background equations only to
  4.8×10⁻⁵, above the bar of `bg`; the two agree on every rate shown.
- A second method repeats l = 2 at D = 3.85 to 5 to 2×10⁻⁵ ([OUT_OF_ROUND_PUZZLE.md](OUT_OF_ROUND_PUZZLE.md)). For the
  other l there is this time evolution only.
