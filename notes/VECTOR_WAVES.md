# Do gravity's own waves grow on solution 1 near D = 3.2 to 3.8? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/vector_waves.py` (its docstring has the commands),
graph `plot_vector_waves.py`, tables `vector_waves_*.csv` beside them; logs and forecasts in the raw folder
`I1335-vectorw-win2/` of choptuik-large-d-raw2. The test field is that of [RING_WAVES.md](RING_WAVES.md), the equation
that of [A_all_modes_vector.md](../proof/A_all_modes_vector.md), section 1. Not reviewed.

**Verdict** (*numerical evidence*). Yes: the vector type of gravity's own waves grows on solution 1 below D ≈ 3.52.

1. Its growth ends between D = 3.50 and 3.55. The test field's ends at 3.55. By linear interpolation the last vector
   wave to stop is l = 4 at D = 3.52; the last test wave is l = 2 at D = 3.55.
2. No. The vector type's l = 2 grows at no D where the test field's does not. It stops earlier, at D ≈ 3.48, so at D =
   3.5 and 3.55 the test field's l = 2 grows and the vector type's decays.

D is a real number in these equations, and no whole D lies between 3 and 4. This is growth in the continued equations,
not in a spacetime with a whole number of dimensions.

## 1. The equation (*checked symbolically*)

The background is solution 1, with n = D − 2 and c = α/a. A vector-type perturbation of the metric is F_a = r^(1−n)
ε_ab D^bΩ, and Ω obeys M[Ω] = 0: a wave equation with weight r^(−n) and potential (l − 1)(l + n)/r². In x = r/(−t),
τ = −ln(−t) and ψ = Ω/rⁿ it is the test field's equation of RING_WAVES.md section 1 with one more term. With
Π = (∂τψ + x∂ₓψ)/c and Λ = l(l + n − 1):

```math
\partial_\tau\psi=-x\,\partial_x\psi+c\,\Pi,\qquad
\partial_\tau\Pi=-x\,\partial_x\Pi-\Pi+c\Big(\partial_x^2\psi+\big(1+(n-1)a^2\big)\frac{\partial_x\psi}{x}-\frac{\big(a^2\Lambda-n^2(a^2-1)\big)\psi}{x^2}\Big).
```

The added term lowers the potential where a > 1. It vanishes on flat space and at the center, so the regular solution
is ψ ~ x^l as for the test field. It is of lower order in l, so short waves of the two kinds behave alike.

**Regular behavior.** Ω ~ x^(n+l) at x = 0; the other exponent is 1 − l. So ψ ~ x^l. No condition is set at x = 1,
where nothing comes in.

**The rate of the metric perturbation.** The quoted λ is the rate of ψ: e^(λτ) times a function with the period of the
background. It is the rate of F_t/α and F_r/a, the components of the perturbation in an orthonormal frame, and growth
is Re λ > 0. The rate of Ω itself is λ − n. Two derivations:

1. F_t = r^(1−n) c ∂ᵣΩ and F_r = r^(1−n) ∂ₜΩ/c. With Ω = e^(kτ) w(x), both carry (−t)^(−(k+n)), so λ = k + n. α and a
   are periodic, so the frame adds no power.
2. Short waves. ψ obeys the test field's equation up to a term without derivatives that is of lower order, and
   F ∝ r^(1−n) ∂Ω ∝ rψ-derivatives. The amplitude of a short test wave on the light ring grows like e^(nτ/2)
   (RING_WAVES.md), so the scan must give λ → n/2 at large l. A shift by a whole number would show there.

Flat space is the check: Ω = r^(n+l) is static, so its rate in τ is −(n + l) and the perturbation's is −l, as for a
wave that is regular at the center. `eqs --mutate=shift` takes λ = k + n + 1 and fails.

**The exact mode l = n.** ψ = r^l solves the equation on every background with x∂ₓc = (n − 1)c(a² − 1). Its rate is −n.
At D = 4 this is l = 2; at the other D it needs a non-integer l, which the solver takes. It is the planted truth on the
background itself.

## 2. The solver and its checks

`vector_waves.py` imports `ring_waves.py` and changes the potential. Grid, time step, inner condition and eigenvalue
iteration are the test field's. `--var=omega` solves for Ω directly, with weight r^(−n), potential (l − 1)(l + n) and
Ω ~ x^(n+l), and reports the rate of Ω plus n.

| check | bar | result | exit | control, exit |
|---|---|---|---|---|
| `eqs`: M[Ω] of the proof against the first-order systems in ψ and in Ω, a manufactured solution, the rate, flat space, l = n | symbolic; 10⁻³⁰ at three points | all pass | 0 | `notwist`, `weight`, `shift`, `coord`, 1 |
| `mms`: the solver's right-hand side on a manufactured background and field, against the source from M[Ω] | error below 10⁻⁶, order above 3 | 1.4×10⁻¹⁰ (ψ, order 5.9), 4.9×10⁻¹¹ (Ω, order 5.8) | 0 | `notwist` (ψ), `weight` (Ω), 1 |
| `flat`: the exact rates −l − k, n = 1.2, 2, 3, in ψ and in Ω | 10⁻⁵ of the initial state | pass; in ψ this is the test field's check | 0 | `weight`, `shift` (Ω, n = 1.2), 1 |
| `exact`: ψ = x^l at l = n has rate −n, on the sampled backgrounds at D = 3.2 to 6 (ψ; Ω at D = 3.2 and 3.5) | 10⁻⁴ of the final state | 4×10⁻¹¹ to 6×10⁻⁵ | 0 | `notwist`, 1 |
| `stored`: the vector rates at D = 6, 5, l = 2, 3 of [A_all_modes_wave_grid.md](../proof/A_all_modes_wave_grid.md), in ψ and in Ω | 5×10⁻³ | 1×10⁻⁵ to 1×10⁻⁴ (ψ), 3×10⁻⁵ to 7×10⁻⁴ (Ω) | 0 | `notwist`: rates off by 0.47 to 0.80, 1 |
| `resid200`: the eigenvector of `mode_vector.py` at D = 200 in the ψ equation, rate of `mode_vector.csv` | residual 10⁻⁵ of the terms | 3×10⁻⁹ (l = 2, −1.010006), 1×10⁻⁹ (l = 3, −2.026007) | 0 | `notwist`: 4×10⁻², 1 |

`mode_vector.csv` has no rate below D = 200, and at n = 198 the time-domain solver cannot run. So D = 200 is checked
on the equation (`resid200`, a second route that shares only the background state), and the time-domain solver on the
wave-grid rates at D = 6 and 5 (`stored`), which share with it the background samples and the equations.

The shift control of `flat` is caught in 7 of its 8 cases: the bar is relative to the initial state and is weak for the
fastest decaying solution.

`exact` runs without the solver's dissipation term. With it (diss 0.5) the error at D = 5 and 6 is 1.1×10⁻⁴ and
2.7×10⁻³, over the bar: the solution decays by e^(−nT) in half a period and the term's error does not.

## 3. Rates (*numerical evidence*)

Half a period of the background is evolved and the largest multipliers are found by subspace iteration, as in
RING_WAVES.md. Backgrounds are sampled by `light_rays.py sample` with 400 nodes at D ≤ 3.4 and 240 above, except the
first harmonic count at D = 4 and 5 (160 nodes; the second count there has 240). The harmonic counts M of each pair are
in `SETS` of the script. An entry with \* changes by more than 0.01 under one of the three refinements (grid, time step,
inner edge): it is not a mode. At D ≥ 3.8 these are grid states at the light cone.

TABLES

## 4. Checks on the rates

- **Second harmonic count.** Every growing row has one. Over the 72 rows of the vector type and the 16 new rows of the
  test field the two counts differ by less than 5×10⁻⁵ where the wave grows and 5×10⁻⁴ where it decays.
- **Ω in place of ψ.** On the growing rows the two variables differ by at most 0.003. Decaying rows that are not modes
  differ by up to 0.17.
- **Second method** (`second`: the whole map over half a period as a matrix on Chebyshev nodes, no dissipation). It
  confirms the leading rate at (D, l) = (3.2, 2), (3.4, 2), (3.5, 2), (3.5, 6), (3.55, 4) for the vector type and (3.55,
  2) for the test field, to 3×10⁻⁴ (`vector_waves_second.csv`, `vector_waves_second_test.csv`). The last is +0.0022.
  With `--mutate=notwist` it exits 1. **It does not work at D = 4:** its two grids give −0.72 and −0.62.
- **Short waves.** A short wave on the light ring has rate n/2. At l = 24 the vector rate falls short of it by 0.005,
  0.014 and 0.014 at D = 3.2, 3.3 and 3.4, as the test field's does. At l = 64 it is within L64 of n/2
  (`vector_waves_l64.csv`). The bar was first set at l = 24 and failed there.
- **Published rates at D = 4.** Martín-García and Gundlach, PRD 59, 064031 (1999), [gr-qc/9809059](https://arxiv.org/abs/gr-qc/9809059),
  Table I, give the odd-parity perturbations of the D = 4 solution from another code in other variables (800 points):

  | l | κΔ, published | Re λ Δ, here | ωΔ/2π, published | Im λ Δ/2π, here |
  |---|---|---|---|---|
  | 2 | −2.30 | −2.335 | 1.9 | 0.919 |
  | 3 | −3.28 | −3.255 | 1.4 | 0.341 |

  The decay rates agree. The bars (0.05 in κΔ, 0.1 in the frequency) were chosen after the numbers were seen. The
  frequencies agree only after 1 is taken off the published ones, up to sign and multiples of 2. *Inferred*, not
  settled: the scalar field flips sign in half a period, so the paper reads a scalar variable's frequency from spectral
  peaks at ωΔ/2π + 1 + 2N, and the same rule on a metric variable, whose peaks are at ω + 2N, would give this shift.
- **Dissipation.** The three refinements do not vary it. DISS

## 5. Forecasts, written before the runs

| forecast | outcome |
|---|---|
| large l tends to n/2 and to the test field's rate | met |
| small l: the vector rate lies above the test field's | **missed**: below it at l = 2 at every D from 3.2 to 4 |
| growth ends between D = 3.55 and 3.8, no earlier than the test field's | **missed**: it ends between 3.50 and 3.55, earlier |
| no growth at D = 3.8, 4 and 5 | met |
| l = 2 grows where the test field does, possibly at one D more | **missed**: at one D fewer |

## 6. Not done

- No D between 3.50 and 3.55: no sampled solution there. The ends above are interpolated.
- No D below 3.2. No l above 24 except l = 64 at D = 3.2 to 3.4. A vector wave with l > 24 that grows at D ≥ 3.5 is not
  excluded; the test field's l = 32 to 64 decay there.
- No second method at D = 4 and above that works.
- No independent review.
- The scalar type.

## 7. What the scalar type needs at these D (not started)

The equations are those of [SCALAR_MODES_EQS.md](SCALAR_MODES_EQS.md); the large-D rates are in
[A_all_modes_scalar.md](../proof/A_all_modes_scalar.md), and the grid solver of
[A_all_modes_scalar_grid.md](../proof/A_all_modes_scalar_grid.md) works at D = 5 to 10 and not at D = 4.

- **A time-domain solver for a system.** Unknowns H1, H2, K and χ: E_rθ evolves H1, E_tθ evolves H2 + (D − 3)K, the
  trace equation K and the field equation χ. E_tr and the Hamiltonian constraint cut the data to two degrees of freedom.
  They have to be solved on the first slice and watched after it: that the constraints are propagated was not checked
  there.
- **The background's derivatives.** The coefficients contain α, a, φ₀ and their first and second derivatives. The grid
  solver gets the x-derivatives from the field equations; differencing sampled values was not accurate enough.
- **The center.** The regular solution has K, H2, χ ~ x^l. The excluded exponents are −(l + D − 3) and 4 − D. Below D =
  4 the second lies between 0 and 1 here, so it is bounded: boundedness does not exclude it, and the inner condition
  must impose smoothness.
- **Gauge.** Whether the Regge-Wheeler system is stable when evolved in time is not known. The l = 1 translation, rate
  1, and the flat rates are the planted truths to start from.
