# Do waves with many lobes grow around the light ring of solution 1? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/ring_waves.py` (its docstring has the commands and
the bars); tables `ring_waves_rates.csv`, `ring_waves_second.csv`, `ring_waves_own.csv` and `ring_waves_area.csv` beside
it; logs and forecasts in the raw folder `I1335-mm5/` of choptuik-large-d-raw2. The rings are those of
[LIGHT_RAYS.md](LIGHT_RAYS.md), section 3a. Reviewed once: the equation derived again, the checks rerun, and the check
`own` of section 3 added.

**Verdict** (*numerical evidence*, a test field on the fixed background).

- At D = 3.2, 3.3 and 3.4 a wave grows for every l run, from 2 to 64.
- At l = 64 the rate is within 0.003 of n/2 = D/2 − 1, and the wave sits on the stable ring.
- D = 3.5 has no ring, and waves still grow there, for l = 2 to 16. From l = 24 they decay. The growth of the l = 2 wave
  ends at D = 3.551 ([RING_WAVES_CAUSE.md](RING_WAVES_CAUSE.md), which looks for the cause).
- The metric's own waves of vector type grow too, below D ≈ 3.52 ([VECTOR_WAVES.md](VECTOR_WAVES.md)).
- At D = 3.8, 4 and 5 no run shows growth. 28 of their 33 leading rows are not converged.
- No integer D lies in the range where growth was found. See section 8 for what this does not say.

![Leading rate against l](../solver/newmath/ring_waves.svg)

## 1. The equation (*derived*)

The field obeys □φ = 0 on solution 1, with n = D − 2 and angular eigenvalue Λ = l(l + n − 1). In x = r/(−t), τ =
−ln(−t), c = α/a, W = φ and Π = (∂τW + x∂ₓW)/c:

```math
\partial_\tau W=-x\,\partial_x W+c\,\Pi,\qquad
\partial_\tau\Pi=-x\,\partial_x\Pi-\Pi+c\Big(\partial_x^2W+\big(1+(n-1)a^2\big)\frac{\partial_xW}{x}-\frac{a^2\Lambda W}{x^2}\Big).
```

The domain is 0 < x ≤ 1. No condition is set at x = 1, where nothing comes in. A rate λ is e^(λτ) times a function with
the period of the background. Im λ is defined modulo 2π/T and is quoted folded into [0, π/T], T half an echo.

At integer D ≥ 5 and l ≥ 2 this is also the equation of the tensor-type perturbation of the metric
([A_all_modes_tensor.md](../proof/A_all_modes_tensor.md), section 1). There is no integer D between 3 and 3.5, so where
growth is found here the field is a test field on a background continued in D.

## 2. The solver

Differences of order 6 in ln x, the regular solution x^l behind the inner edge, one-sided stencils at x = 1. In τ the
script steps with RK4 or with an implicit method, Radau IIA of order 5, whichever is cheaper: mostly the implicit one up
to l = 16 and RK4 above. The implicit method takes max(200, 50 l) steps per half echo, and max a²/5 times as many where
a² passes 5 (D < 3.4). All rates stored here were made with RK4, and `--step=rk4` makes them again.

Below D = 3.2 use `--step=implicit` or a smaller `--cfl`: at D = 3.1, l = 4, RK4's default step, which the script picks
there, is off by up to 6×10⁻³ in the three leading rates.

A block of 16 vectors is iterated over half an echo, and Rayleigh–Ritz gives the leading rates. The waves sit at the
ring, so the inner edge is at x = 0.004 or below there.

## 3. Checks

| check | bar | result | exit | control, exit |
|---|---|---|---|---|
| flat space, rates −l − k, n = 1.2, 2, 3 | 1×10⁻⁴ of the final state, then 1×10⁻⁵ of the initial state | the first bar is missed in 9 of 24 cases; the second, set after that, passes | 0 | `noang`: 24 of 24 fail, 1 |
| stored tensor l = 2, 3 at D = 6, 5 | relative error 5×10⁻³ | 1.2×10⁻⁴ to 1.0×10⁻³ | 0 | `a1`, `noang`: 4 of 4 fail, 1 |
| each rate: finer grid, half the time step, half the inner edge | Re λ moves by 0.01 or less | column `converged` | – | – |
| the solution's own field, l = 0, D = 3.2 to 5 | 3×10⁻³ | 5×10⁻⁵ to 9×10⁻⁴ | 0 | `a1`: fails, 1 |
| the stored rates at D = 3.2 to 5, l ≤ 16, again with the implicit step (`steps`, `ring_waves_steps.csv`) | 10⁻³ in Re λ and Im λ, converged rows | all 77 within 1.7×10⁻⁵; 26 of the 119 other rows move by more than 10⁻³, up to 0.15 in a leading one (D = 5, l = 16) | 0 | `--nmap=60`, `a1`: 6 of 6 fail, 1 |
| inner edge, D = 3.2, l = 16 | 0.002 between 0.006 and 0.012 | **failed**: +0.273 at 0.012, +0.596 at 0.006, +0.597 at 0.003 | – | the scan uses 0.004 or less and halves it |

**The solution's own field** (`own`, `ring_waves_own.csv`) is the one check that covers the background samples, which
both methods read. The field of solution 1 obeys the same equation with l = 0 on its own metric. It changes sign after
half an echo, so its rate must be exactly iπ/T. At l = 0 the wave does not vanish at the inner edge, which leaves an
error that falls with the square of the edge: −0.157 at edge 0.008 and −0.040 at 0.004 at D = 3.2. The table gives the
value extrapolated to edge 0. For l ≥ 2 the wave is of order xˡ there and the scan checks the edge directly. The bar was
set after the first of these runs.

At n = 8 the flat test gives errors of order 1 and n = 8 is left out. The stored test failed at first because the grid
that made the reference was too coarse. With a finer reference it passes with its bar unchanged.

## 4. The scan

The leading Re λ (the plot above and `ring_waves.py score`). A star marks a row that moved by more than 0.01 in a
check.

| l | D 5 | D 4 | D 3.8 | D 3.5 | D 3.4 | D 3.3 | D 3.2 |
|---|---|---|---|---|---|---|---|
| 2 | -1.044 | -0.646 | -0.407 | +0.104 | +0.326 | +0.528 | +0.557 |
| 3 | -1.237 \* | -0.920 \* | -0.596 | +0.129 | +0.413 | +0.597 | +0.548 |
| 4 | -1.372 \* | -1.090 \* | -0.768 \* | +0.139 | +0.473 | +0.617 | +0.593 |
| 6 | -1.583 \* | -1.320 \* | -1.154 | +0.139 | +0.554 | +0.613 | +0.594 |
| 8 | -1.690 \* | -1.422 \* | -1.225 \* | +0.127 | +0.605 | +0.598 | +0.588 |
| 12 | -1.969 \* | -1.566 \* | -1.377 \* | +0.090 | +0.660 | +0.606 | +0.592 |
| 16 | -1.939 \* | -1.605 \* | -1.396 \* | +0.044 | +0.679 | +0.628 | +0.597 |
| 24 | -1.844 \* | -1.631 \* | -1.420 \* | -0.053 | +0.686 | +0.636 | +0.595 |
| 32 | -1.622 \* | -1.633 \* | -1.417 \* | -0.158 | +0.685 | +0.641 | +0.596 |
| 48 | -1.901 \* | -1.689 \* | -1.444 \* | -0.390 \* | +0.681 | +0.647 | +0.597 |
| 64 | -1.930 \* | -1.509 \* | -1.391 \* | -0.533 \* | +0.697 | +0.648 | +0.597 |

**Where the leading wave sits** (the peak of its |φ| x^(n/2)):

| D | ring at x | l = 2 | l = 8 | l = 16 | l = 64 |
|---|---|---|---|---|---|
| 3.4 | 0.0640 | 0.583 | 0.070 | 0.066 | 0.064 |
| 3.3 | 0.0440 | 0.047 | 0.041 | 0.044 | 0.044 |
| 3.2 | 0.0297 | 0.028 | 0.029 | 0.030 | 0.030 |

At D = 3.8, 4 and 5, 28 of the 33 leading rows are not converged, and no rank of any row is above −0.40. 19 of the 33
leading states peak at x = 1. At the light cone a solution can lose smoothness, and a grid
holds such states too. These rows therefore say that nothing grows, and their numbers are not rates of smooth modes.

D = 5, l = 2 shows it. The leading value is −1.044 + 1.323i at spacing 0.02 in ln x, −1.062 + 1.429i at 0.01 and
−1.031 + 1.159i at 0.0067, while the row passes the scan's check. The wave-grid note
([A_all_modes_wave_grid.md](../proof/A_all_modes_wave_grid.md)) finds no eigenvalue above −1.22 there. The refinement
says that the −1.044 is not a smooth mode, and it does not test the note's statement.

At D = 3.5 the leading state also peaks at x = 1. The polynomial basis of section 5 holds it at l = 2, 8 and 16 to
1×10⁻³ or better.

## 5. A second method

The full map over half an echo (the monodromy matrix) on polynomials in x, with all its eigenvalues. It shares the
background samples and the equations with the solver of section 2. It does not share the basis, the inner condition,
the dissipation or the eigenvalue iteration.

A polynomial basis has eigenvalues far to the right that move with the grid. So the bar is: on each of two grids an
eigenvalue within 0.01 of the time domain's, and none shared by the two grids (within 0.02 of each other) to the right
of it by more than 0.01.
**This bar was set after the first run**, whose bar ("the rightmost eigenvalue on one grid") failed on those moving
eigenvalues.

| D | l | time domain Re λ | distance, grid 1 | distance, grid 2 | bar |
|---|---|---|---|---|---|
| 3.2 | 8 | +0.5876 | 3×10⁻⁴ | 4×10⁻³ | met |
| 3.2 | 16 | +0.5969 | 6×10⁻³ | 0.115 | **missed** |
| 3.3 | 16 | +0.6281 | 6×10⁻³ | 5×10⁻³ | met |
| 3.4 | 8 | +0.6055 | 2×10⁻⁵ | 2×10⁻⁵ | met |
| 3.4 | 16 | +0.6794 | 1×10⁻³ | 1×10⁻³ | met |
| 3.5 | 2 | +0.1045 | 2×10⁻⁴ | 3×10⁻⁴ | met |
| 3.5 | 8 | +0.1274 | 6×10⁻⁵ | 8×10⁻⁵ | met |
| 3.5 | 16 | +0.0444 | 1×10⁻³ | 1×10⁻³ | met |

At D = 3.5 the rates at l = 2 and 4 were repeated on two more grids (160:0.06 and 210:0.05) and are held to 3×10⁻⁴.

Two controls fail with exit 1: the mutant `a1` at D = 3.4, l = 8, and the second-ranked rate offered as the leading one
at D = 3.4, l = 16.

- At D = 3.2, l = 16 the second grid does not hold the wave. The grids 260:0.04, 200:0.02 and 260:0.02 give +0.599 with
  Im 1.725 to 1.727 against the time domain's +0.597 + 1.713i: distances of 0.012 to 0.014, above the bar, mostly in
  Im λ.
- The method does not work at D = 3.8 and above: at D = 5, l = 3 it is off by 0.03 to 0.16. So the rows there rest on
  the time domain alone, which gives the rate of the solution's own field right at D = 3.8, 4 and 5 (section 3).
- The pencil of `mode_wave_grid2.py` finds no eigenvalue near the time domain's at D = 3.5, l = 8 on any grid tried up
  to 48 × 64.

## 6. The forecast, line by line

The forecast was written before any wave was run below D = 4 (`in/forecast_waves.md` in the raw folder).

| forecast | outcome |
|---|---|
| stable ring: Re λ → n/2 = 0.70, 0.65, 0.60 at D = 3.4, 3.3, 3.2 for large l | met: at l = 64 off by −0.0028, −0.0018, −0.0026 |
| Im λ = (2πl·turns + (j + ½)θ)/T, cos θ = trace/2 | **missed as written**: off by up to 1.5. Met in the form below, with one row out |
| unstable ring: best Re λ = +0.03, −0.25, −0.55 | not tested: no rate was identified with the unstable ring |
| D ≥ 3.5: no such family, the best rate at large l is that of the ray on the cone or lower | **missed at D = 3.5 for l = 2 to 16**, which grow; from l = 24 the waves decay. At D ≥ 3.8 nothing grows |
| below D ≈ 3.45 growing waves, more as l grows | met at D = 3.2 to 3.4; growth also reaches D = 3.5 |
| wrong if nothing up to l ≈ 60 grows at D = 3.3 or 3.2, or the large-l rate misses D/2 − 1 by more than 0.05 | neither happened |

**The phase.** With L = l + (n − 1)/2 in place of l, and Θ the whole angle the linearized ray flow turns in half an echo
in place of θ, the ring's lowest level (j = 0) is

```math
\operatorname{Im}\lambda\equiv\frac{L\,\varphi+\Theta/2}{T}\pmod{2\pi/T},
```

φ the angle the ring's ray advances in T. The shift (n − 1)/2 is the usual one of short-wave theory, l(l + n − 1) ≈ (l +
(n − 1)/2)². This form was fixed after the written one missed.

| D | leading rate minus the form above, j = 0 |
|---|---|
| 3.2 | at most 0.024, l = 2 to 64 |
| 3.3 | at most 0.033 at l = 4, 6, 8 and l ≥ 16; 0.13, 0.08 at l = 2, 3; **0.084 at l = 12** |
| 3.4 | 0.12, 0.085, 0.069, 0.055, 0.052 at l = 16, 24, 32, 48, 64; 0.11 to 0.21 below |

The bar set for this (0.05 for l ≥ 8 at D = 3.2 and 3.3) is **missed by that one row**, D = 3.3, l = 12: `score` exits
1. There the second rate, +0.543, fits j = 0 to 0.011, while the leading one, +0.606, does not. The control
`--mutate=noL` (L = l) exits 1 with 14 rows out.

The other ranks are not identified with higher levels j. With twelve values of j to choose from, a random frequency
also matches one.

## 7. The size of the stable region

Rays from a polar grid around the ring in the plane (ln x, y = xp_x/L), kept if still inside after the run. A is the
area out to the first loss along each direction. A ring holds about LA/2π levels.

| D | A, 48 directions, 100 half echoes | A, 96 directions, finer, 200 half echoes | 2π/A |
|---|---|---|---|
| 3.4 | 0.0687 | 0.0658 | 95 |
| 3.3 | 0.158 | 0.158 | 40 |
| 3.2 | 0.441 | 0.416 | 15 |

The expectation that a wave should start to grow once a level fits inside is **not borne out**. At D = 3.2 the rate and
the phase already agree at l = 2 to 8, where LA/2π is below 1. At D = 3.4 they grow from l = 2, although one level needs
l of about 95. The area does not set where growth begins.

## 8. What this means

- It is a statement about a test field. It does not perturb the metric, except where section 1 says so, and no ring
  exists at those D.
- What should carry over to gravitational and matter waves of large l is the count of quanta on a ray: A²(l/r)rⁿ⁺¹ is
  constant for any massless wave on the same light cones, which gives the rate n/2 (a short-wave estimate, not proved
  here).
- What does not carry over: the rates at low l, which depend on the potential in each equation. The vector and scalar
  types of the metric perturbation were not run.
- At D = 4 nothing is changed. The test field shows no growth there (l = 2: −0.65). This says nothing about the l = 2
  mode of the metric and matter perturbation that Choptuik, Hirschmann, Liebling and Pretorius (2003) report, since a
  2-sphere has no tensor harmonics.
- The literature, as [LIT_REVIEW.md](LIT_REVIEW.md) records it: the review of Gundlach, Hilditch and Martín-García
  (2025) says all non-spherical modes of the Choptuik solution decay; Martín-García and Gundlach (1999) is recorded from
  its INSPIRE entry only; Choptuik et al. (2003), abstract and introduction, report a second unstable mode with l = 2
  in conflict with the perturbative results; Baumgarte (2018) was opened at its title page and introduction for another
  question, and nothing is recorded on what it says about l = 2.

**Not done:** D below 3.2; l above 64; the unstable ring's family; the
exterior x > 1; vector and scalar metric perturbations; a second method that works for decaying rates.

## 9. The rate D/2 − 1, derived a second way (*derived*)

Section V of the paper on light rings gets the rate of a trapped wave from an adiabatic invariant. A conserved current
gives the same rate without that approximation.

For a complex solution φ = W(t, r) Y of □φ = 0 the current i(φ* ∂^μ φ − φ ∂^μ φ*) is conserved. Its charge on a slice of
constant t is

```math
Q=i\int\frac{a}{\alpha}\,r^{n}\,\bigl(W^*\partial_tW-W\,\partial_tW^*\bigr)\,dr,\qquad n=D-2 .
```

Put t = −e^(−τ), r = x e^(−τ) and W = e^(λτ) w(x, τ) with w periodic in τ, like α and a. Then ∂_t gives the factor e^τ,
dr gives e^(−τ), r^n gives e^(−nτ) and W* W gives e^(2 Re λ τ). So Q = e^((2 Re λ − n)τ) q(τ) with q periodic.

If no current leaves through the light cone, Q is constant. When q is not zero, that requires 2 Re λ = n, so Re λ = D/2
− 1. A wave localized on the stable ring loses little through the cone, and less the larger l is, which is why the
solved rates come close to this value only at large l and only where the stable ring exists. The step that is not
derived is the size of that loss.

A ring is a fixed point x of the map over half a period Δ/2, and r = x e^(−τ), so its radius falls by e^(−Δ/2) in each
half period. A change of coordinates that respects the scaling symmetry takes fixed points of the map to fixed points
and conjugates its derivative there, so the existence of a ring, its turns and the trace do not depend on the
coordinates.
