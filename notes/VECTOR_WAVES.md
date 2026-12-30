# Do gravity's own waves grow on solution 1 near D = 3.2 to 3.8? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/vector_waves.py` (its docstring has the commands),
graph `plot_vector_waves.py`, tables `vector_waves_*.csv` beside them; logs and forecasts in the raw folder
`I1335-vectorw-win2/` of choptuik-large-d-raw2. The test field is that of [RING_WAVES.md](RING_WAVES.md), the equation
that of [A_all_modes_vector.md](../proof/A_all_modes_vector.md), section 1. Reviewed once. The equation was derived
again by hand. On a second machine (x86 Linux) `eqs`, `mms`, `flat`, `exact` (at D = 3.4, 3.5 and 4) and `stored` (in ψ)
were run again, each with a control, and so were the rates at (D, l) = (3.4, 4), (3.5, 2), (3.5, 8) and (3.55, 4). The
leading rates agree to 10⁻⁶.

**Verdict** (*numerical evidence*).

- Yes: the vector type of gravity's own waves grows on solution 1 below D ≈ 3.52.
- Its growth ends between D = 3.50 and 3.55. The test field's ends at 3.55. By linear interpolation the last vector
  wave of those run to stop is l = 4 at D = 3.52; the last test wave is l = 2 at D = 3.55.
- The vector type's l = 2 grows at no D run where the test field's does not. It stops earlier, at D ≈ 3.48, so at
  D = 3.5 and 3.55 the test field's l = 2 grows and the vector type's decays.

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
| `flat`: the exact rates −l − k, n = 1.2, 2, 3, in ψ and in Ω | 10⁻⁵ of the initial state | pass; in ψ this is the test field's check | 0 | `weight`, `shift` (Ω), 1 |
| `exact`: ψ = x^l at l = n has rate −n, on the sampled backgrounds at D = 3.2 to 6 (ψ; Ω at D = 3.2 and 3.5) | 10⁻⁴ of the final state | 4×10⁻¹¹ to 6×10⁻⁵ | 0 | `notwist`, 1 |
| `stored`: the vector rates at D = 6, 5, l = 2, 3 of [A_all_modes_wave_grid.md](../proof/A_all_modes_wave_grid.md), in ψ and in Ω | 5×10⁻³ | 1×10⁻⁵ to 1×10⁻⁴ (ψ), 3×10⁻⁵ to 7×10⁻⁴ (Ω) | 0 | `notwist`: rates off by 0.47 to 0.80, 1 |
| `steps`: the stored rates at D = 3.2 to 5, l ≤ 16, made with RK4, again with the implicit step of RING_WAVES.md section 2 (`vector_waves_steps.csv`) | 10⁻³, converged rows | all 76 within 1.7×10⁻⁵ | 0 | `notwist`: 6 of 6 fail, 1 |
| `resid200`: the eigenvector of `mode_vector.py` at D = 200 in the ψ equation, rate of `mode_vector.csv` | residual 10⁻⁵ of the terms | 3×10⁻⁹ (l = 2, −1.010006), 1×10⁻⁹ (l = 3, −2.026007) | 0 | `notwist`: 4×10⁻², 1 |

`mode_vector.csv` has no rate below D = 200, and at n = 198 the time-domain solver cannot run. So D = 200 is checked
on the equation (`resid200`, a second route that shares only the background state), and the time-domain solver on the
wave-grid rates at D = 6 and 5 (`stored`), which share with it the background samples and the equations.

The shift control of `flat` is caught in 19 of its 24 cases: the bar is relative to the initial state and is weak for
the fastest decaying solution.

`exact` runs without the solver's dissipation term. With it (diss 0.5) the error at D = 5 and 6 is 1.1×10⁻⁴ and
2.7×10⁻³, over the bar: the solution decays by e^(−nT) in half a period and the term's error does not.

## 3. Rates (*numerical evidence*)

Half a period of the background is evolved and the largest multipliers are found by subspace iteration, as in
RING_WAVES.md. Backgrounds are sampled by `light_rays.py sample` with 400 nodes at D ≤ 3.4 and 240 above, except the
first harmonic count at D = 4 and 5 (160 nodes; the second count there has 240). The harmonic counts M of each pair are
in `SETS` of the script. The samples break the background's identity x∂ₓc = (n − 1)c(a² − 1) by 5×10⁻³ at D = 3.2,
7×10⁻⁴ at 3.3 and at most 2×10⁻⁴ from 3.4 on (`slope_miss`, `vector_waves_slope.csv`).

An entry with \* changes by more than 0.01 under one of the three refinements (grid, time step, inner edge): it is not a
mode. At large D and l these are grid states at the light cone.

**Vector type**, leading Re λ (rate of the metric perturbation):

| l | D 3.2 | D 3.3 | D 3.4 | D 3.5 | D 3.55 | D 3.6 | D 3.8 | D 4 | D 5 |
|---|---|---|---|---|---|---|---|---|---|
| 2 | +0.554 | +0.420 | +0.175 | -0.046 | -0.142 | -0.228 | -0.494 | -0.678 | -0.939 \* |
| 3 | +0.544 | +0.571 | +0.341 | +0.047 | -0.092 | -0.221 | -0.643 | -0.945 | -1.218 \* |
| 4 | +0.585 | +0.613 | +0.431 | +0.084 | -0.091 | -0.258 | -0.837 | -1.150 \* | -1.364 \* |
| 6 | +0.595 | +0.614 | +0.536 | +0.108 | -0.135 | -0.372 | -1.122 \* | -1.310 \* | -1.582 \* |
| 8 | +0.587 | +0.601 | +0.596 | +0.106 | -0.201 | -0.506 | -1.239 \* | -1.426 \* | -1.691 \* |
| 12 | +0.591 | +0.602 | +0.657 | +0.078 | -0.353 | -0.803 \* | -1.379 \* | -1.535 \* | -1.969 \* |
| 16 | +0.597 | +0.628 | +0.679 | +0.035 | -0.516 | -0.927 \* | -1.431 \* | -1.607 \* | -1.939 \* |
| 24 | +0.595 | +0.636 | +0.686 | -0.059 | -0.758 \* | -0.968 \* | -1.421 \* | -1.632 \* | -1.847 \* |

**Test field**, leading Re λ (D = 3.2 to 3.5 and 3.8 to 5 from `ring_waves_rates.csv`):

| l | D 3.2 | D 3.3 | D 3.4 | D 3.5 | D 3.55 | D 3.6 | D 3.8 | D 4 | D 5 |
|---|---|---|---|---|---|---|---|---|---|
| 2 | +0.557 | +0.528 | +0.326 | +0.104 | +0.002 | -0.093 | -0.407 | -0.646 | -1.044 |
| 3 | +0.548 | +0.597 | +0.413 | +0.129 | -0.010 | -0.143 | -0.596 | -0.920 \* | -1.237 \* |
| 4 | +0.593 | +0.617 | +0.473 | +0.139 | -0.036 | -0.204 | -0.768 \* | -1.090 \* | -1.372 \* |
| 6 | +0.594 | +0.613 | +0.554 | +0.139 | -0.102 | -0.341 | -1.154 | -1.320 \* | -1.583 \* |
| 8 | +0.588 | +0.598 | +0.605 | +0.127 | -0.178 | -0.480 | -1.225 \* | -1.422 \* | -1.690 \* |
| 12 | +0.592 | +0.606 | +0.660 | +0.090 | -0.340 | -0.810 \* | -1.377 \* | -1.566 \* | -1.969 \* |
| 16 | +0.597 | +0.628 | +0.679 | +0.044 | -0.509 | -0.926 \* | -1.396 \* | -1.605 \* | -1.939 \* |
| 24 | +0.595 | +0.636 | +0.686 | -0.053 | -0.761 \* | -0.967 \* | -1.420 \* | -1.631 \* | -1.844 \* |

**Where growth ends** (crossing by a straight line between the two D; `vector_waves_ends.csv`):

| l | vector: last growing D | vector: next D | vector: crossing | test: last growing D | test: next D | test: crossing |
|---|---|---|---|---|---|---|
| 2 | 3.4 (+0.175) | 3.5 (-0.046) | 3.479 | 3.55 (+0.002) | 3.6 (-0.093) | 3.551 |
| 3 | 3.5 (+0.047) | 3.55 (-0.092) | 3.517 | 3.5 (+0.129) | 3.55 (-0.010) | 3.546 |
| 4 | 3.5 (+0.084) | 3.55 (-0.091) | 3.524 | 3.5 (+0.139) | 3.55 (-0.036) | 3.540 |
| 6 | 3.5 (+0.108) | 3.55 (-0.135) | 3.522 | 3.5 (+0.139) | 3.55 (-0.102) | 3.529 |
| 8 | 3.5 (+0.106) | 3.55 (-0.201) | 3.517 | 3.5 (+0.127) | 3.55 (-0.178) | 3.521 |
| 12 | 3.5 (+0.078) | 3.55 (-0.353) | 3.509 | 3.5 (+0.090) | 3.55 (-0.340) | 3.510 |
| 16 | 3.5 (+0.035) | 3.55 (-0.516) | 3.503 | 3.5 (+0.044) | 3.55 (-0.509) | 3.504 |
| 24 | 3.4 (+0.686) | 3.5 (-0.059) | 3.492 | 3.4 (+0.686) | 3.5 (-0.053) | 3.493 |

![Leading rate against D, vector type beside test field](../solver/newmath/vector_waves.svg)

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
  0.014 and 0.014 at D = 3.2, 3.3 and 3.4, as the test field's does. At l = 64 it is within 0.003 of n/2
  (`vector_waves_l64.csv`). The bar, 0.01, was first set at l = 24 and failed there. At l = 64 the iteration stops at
  its 60-step cap with residual 3×10⁻² at D = 3.2 and 3×10⁻³ at 3.3, and the three refinements agree to 0.003. The
  other growing rows have residuals of at most 6×10⁻⁵.
- **Published rates at D = 4.** Martín-García and Gundlach, PRD 59, 064031 (1999),
  [gr-qc/9809059](https://arxiv.org/abs/gr-qc/9809059), Table I, give the odd-parity perturbations of the D = 4 solution
  from another code in other variables (800 points):

  | l | κΔ, published | Re λ Δ, here | ωΔ/2π, published | Im λ Δ/2π, here |
  |---|---|---|---|---|
  | 2 | −2.30 | −2.335 | 1.9 | 0.919 |
  | 3 | −3.28 | −3.255 | 1.4 | 0.341 |

  The decay rates agree. The bars (0.05 in κΔ, 0.1 in the frequency) were chosen after the numbers were seen. The
  frequencies agree only after 1 is taken off the published ones, up to sign and multiples of 2. *Inferred*, not
  settled: the scalar field flips sign in half a period, so the paper reads a scalar variable's frequency from spectral
  peaks at ωΔ/2π + 1 + 2N, and the same rule on a metric variable, whose peaks are at ω + 2N, would give this shift.
- **Dissipation.** The three refinements do not vary it (`vector_waves_diss.csv`). At diss 2 instead of 5 the rates at
  (D, l) = (3.5, 2), (3.5, 8) and (3.55, 4) move by less than 10⁻⁴ and at (3.5, 24) by 0.0012, with no change of sign.
  At D = 4, l = 3 it is −0.955 for −0.945. With diss 0.5 the iteration finds no eigenvalue at (3.5, 24) and (4, 3): the
  leading residual is 0.9 and 0.15.

A second program with another method in space and time gives where growth ends for the vector type to within 0.0015 in
D, for l = 2 to 16 ([RING_WAVES_SECOND.md](RING_WAVES_SECOND.md), section 7). Both read the same stored states.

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
