# Collapse without spherical symmetry: an axisymmetric program on null cones (#1335)

The round echoing solution is linearly unstable against a two-lobed distortion below D ≈ 3.973
(`notes/SCALAR_WAVES.md` on branch wip/i1335-scalarw). What a collapse tuned to the threshold does there
needs a program without spherical symmetry. This note records that program and its tests.

**State:** the equations are derived and checked, the program passes its tests at D = 4 and D = 3.8, and round data
at D = 4 give the published echo period and mass exponent. Out of round at D = 4, the thresholds, accumulation times,
ψ₂ and the decay rate and frequency of the l = 2 part agree with paper II and with linear theory. The one comparison
that fails is against paper II's f₂ extrema figure, which also disagrees with that paper's own surface plot.

The method follows Gundlach, Hilditch and Baumgarte (paper I[^p1]) and Gundlach, Baumgarte and Hilditch (paper II[^p2]):
twist-free axisymmetry on outgoing null cones, a hierarchy of equations integrated along each ray, an angular basis of
harmonics and regridding toward the critical point.

## 1. Equations for real D

With n = D − 2, y = −cos θ and S = 1 − y²,

```math
ds^2 = -2 e^{\gamma} du\, dr - 2 e^{\gamma} B\, du^2
  + r^2 \left[ e^{2(n-1) S f} \frac{(dy + S b\, du)^2}{S} + e^{-2 S f} S\, d\Omega_{n-1}^2 \right],
```

with R_ab = 8π ∂_aψ ∂_bψ. The sphere S^(n−1) around the axis enters as a warped product, so every formula is analytic
in n. At n = 2 this is the metric of paper I in the gauge R = r. X = ∂_u − B ∂_r − S b ∂_y is the ingoing null
derivative. On a cone, with ψ and f given, five equations are integrated outward from the regular center, in order:

| step | integrated | from |
| --- | --- | --- |
| 1 | γ | ∂_r γ = r [(n−1) S² (∂_r f)² + (8π/n) (∂_r ψ)²] |
| 2 | Q_b = r^(n+2) e^(2(n−1)Sf − γ) ∂_r b, then b | the (r, y) equation |
| 3 | Q_B = r^(n−1) B | the trace of the angular equations; B(0) = 1/2 |
| 4 | Q_f = r^(n/2) X f | the trace-free angular equation |
| 5 | Q_ψ = r^(n/2) X ψ | the wave equation |

The full sources are in [eqs.rs](../solver/matter/axi_collapse/src/eqs.rs).
[axi_eqs.py](../solver/matter/axi_eqs.py) derives them from the covariant equations.

**Checked symbolically** (`python3 solver/matter/axi_eqs.py check`, exit 0):

- at n = 2 the five sources equal the ones printed in paper I, exactly;
- at l = 0 they equal the round program's equations for every n;
- the warped-product Ricci tensor equals, numerically at 40 digits, the one of the full five-dimensional metric with
  explicit sphere angles (n = 3).

`--mutate=ricci|shear|source|round|warp` each exits 1 with a FAIL line. `python3 solver/matter/axi_eqs.py rust BIN`
compares the hand-written Rust sources with the derived ones at random points (worst relative difference 1.2×10⁻¹⁵);
`--mutate=shear|laplacian|twist` each exits 1.

## 2. The program

[solver/matter/axi_collapse](../solver/matter/axi_collapse), Rust, double precision, one thread.

- **Angle:** ψ in C_l^((n−1)/2)(y) with l = 0, 2, 4, …; b in its first y derivative and f in its second; values at the
  positive Gauss–Gegenbauer points. Only data even under y → −y.
- **Radius:** r itself, not the gauge of paper II. Nodes fall inward at the speed of the most ingoing ray, max over y
  of B, and are removed at the center. Geometric grids are rebuilt about the smallest feature.
- **Integrals:** on each cell, weights exact for r^a times a polynomial, with a the power that the integral carries.
  The sources of X f and X ψ have a 1/r, so they are integrated as r times the source with a = n/2 − 1.
- **Time:** classical Runge–Kutta, step 0.25 of the smallest cell over the fastest ray. Sixth-order dissipation by
  divided differences. With `--local 1` the step is 0.25 of the smallest ratio, over the nodes, of spacing to twice the
  ray speed there: about half as many steps, and central zeros that agree to 10⁻⁵. Runs below say when they use it.

Three choices were needed for stability at the center.

| choice | why |
| --- | --- |
| a node keeps l ≤ 2 and the degrees with l (l + n − 1) ≤ 8 i, i the node's index | without it the centrifugal term times the time step passes the Runge–Kutta limit (`--mutate=nofilter` blows up) |
| for l ≥ 4 a cell interpolates from nodes up to its own outer edge only | with centered stencils the run blows up (`--mutate=centered`) |
| ∂_r b of degree l ≥ 4 is set to 0 at the center | it vanishes there; extrapolated, noise in l = 4 grew from rounding |

Paper II filters with l ≤ max(2, 2i − 2).

## 3. Tests

`python3 solver/matter/axi_tests.py BIN` (BIN the release build) writes
[data/axi_step2.csv](../solver/matter/data/axi_step2.csv) and exits 0; `--check` compares with it. The errors below
are largest absolute differences over all nodes and angles.

**Manufactured solutions** of the full equations (amplitude 0.02, u = 1, uniform grid of nr cells to r = 3, degrees to
l = 8). Error in ψ:

| D | nr 40 | nr 80 | nr 160 |
| --- | --- | --- | --- |
| 4 | 1.12×10⁻⁶ | 7.47×10⁻⁸ | 5.14×10⁻⁹ |
| 3.8 | 1.06×10⁻⁶ | 7.29×10⁻⁸ | 5.12×10⁻⁹ |

f and γ converge at the same order, fourth. b and B fall by more than 100 from nr 40 to 160 and then stop at 3×10⁻⁸
and 6×10⁻⁸: that error comes from the time step at the node next to the center.

**Spectral convergence in l** (fields with all degrees, nr 160): each added degree divides the error in ψ by 9 to 12,
from 2.9×10⁻⁴ at two degrees to 2.4×10⁻⁸ at six (D = 4).

**Flat-space waves** with l = 0, 2, 4 against r^(−(n−1)/2) J_(l+(n−1)/2)(kr) cos(k(u + r) + φ) C_l(y): relative error
about 1×10⁻⁵ at nr 160, order above 4, and below 10⁻¹⁴ leaks into other degrees.

**Long linear waves** (l = 2, 4, 8 of ψ and f to u = 6): runs with 100 and 200 cells differ by at most 3×10⁻³ of the
field.

**Round data stay round:** a D = 4 evolution of round data with l up to 4 keeps the l ≥ 2 coefficients below 4×10⁻¹⁶.

**Controls**, each exit 1 with a FAIL line:

| `--mutate=` | what fails |
| --- | --- |
| shear, laplacian, twist | a source term left out: the manufactured solution stops converging |
| weight | Legendre polynomials at D = 3.8: a flat wave of one degree leaks 4 to 7 % into others |
| seed | an l = 2 part of 10⁻⁶ in the round data |
| centered, nofilter | centered stencils for every degree, or no filter at the center: the run blows up |

The weight control rests on the split into degrees. The equations are solved pointwise in y, so another basis of the
same polynomials gives the same field and the manufactured solution still converges.

## 4. Round data at D = 4

The data are ψ = p (g(t0 + 2r) − g(t0)) / (2r) with g(s) = s exp(−(1 − ε y²) s²) and t0 = −5, the family of paper II,
here with ε = 0; 60 nodes per e-folding of the radius.
[axi_bisect.py](../solver/matter/axi_bisect.py) bisects p between dispersal and black hole, and
[axi_critical.py](../solver/matter/axi_critical.py) reads the critical exponents. Tables:
[bisection](../solver/matter/data/axi_round_bisect.csv), [points](../solver/matter/data/axi_round_points.csv),
[extrema](../solver/matter/data/axi_round_extrema.csv), [fit](../solver/matter/data/axi_round_fit.csv).

| quantity | here | published |
| --- | --- | --- |
| threshold p* | 0.239831824097546 (bracket 5×10⁻¹⁶ wide) | 0.2402 (paper II) |
| accumulation time u* | 5.6123 | 5.609 (paper II) |
| echo period Δ, last four spacings of the central extrema | 3.4511, 3.4446, 3.4456, 3.4424 | 3.4454 |
| mass exponent γ, from 40 runs below threshold | 0.3741 ± 0.0005 | 0.374 |
| Δ from the period of the fine structure, 2γ × 4.626 | 3.461 | 3.4454 |

The ± on γ is how far it moves when the nearest or the farthest quarter of the range is left out. The exponent is read
from the largest central curvature, not from a mass: a run cannot pass the apparent horizon.

The zeros of the central field give 3.48, 3.40, 3.49 instead: the field carries a constant of 0.006 that the data fix
(a massless field may), which moves successive zeros alternately one way and the other. Maxima and minima are not
moved by it.

**At 90 nodes** per e-folding p* is 0.239763088 (6.9×10⁻⁵ lower), γ = 0.3748 ± 0.0010 and u* = 5.6117; the first four
values of Δ agree with those at 60 nodes to 0.002 and the fifth is 3.4378. That bisection stops at a width of
6×10⁻¹¹, which leaves only two settled values of Δ, so `axi_critical.py fit` on it fails its two-echo criterion
([fit](../solver/matter/data/axi_round_per90_fit.csv)).

Controls, each exit 1 with a FAIL line: `axi_bisect.py --mutate=swap` (the ends of the bracket fail),
`axi_critical.py fit --mutate=extrema` (every other extremum dropped) and `--mutate=pstar` (p* moved by 10⁻⁵ of
itself). The digits of p* belong to one build: another build rounds differently and brackets a p* that differs far
above 10⁻¹⁵.

## 5. Out-of-round data at D = 4

The same pulses with ε > 0, which paper II calls ε₂ = ε². Tables:
[thresholds](../solver/matter/data/axi_families_thresholds.csv),
[extrema](../solver/matter/data/axi_families_extrema.csv), and the bisections `axi_bisect_eps*_per40.csv` beside them.

**Thresholds and accumulation times**, at 40 nodes per e-folding, each relative to the round data on the same grid
([axi_thresholds.py](../solver/matter/axi_thresholds.py); `--mutate=swap` and `--mutate=round` exit 1):

| ε² | p*(ε)/p*(0), here | paper II | u*(ε) − u*(0), here | paper II |
| --- | --- | --- | --- | --- |
| 0.1 | 1.0013 | 1.0017 | +0.011 | +0.011 |
| 0.5 | 1.0195 | 1.0208 | +0.047 | +0.048 |
| 0.75 | 1.053 | 1.055 to 1.064 | +0.040 | +0.033 to +0.043 |

At ε² = 0.75 the outer radius is 8. At 5.5, p* comes out 0.34 % higher, at 1.057 times the round value; the cause is
not found. At that ε² and near the threshold the outer edge of the grid, falling inward at up to 3 per unit of u,
reaches the center before u*, so that bisection stops at a width of 9×10⁻⁸.

**Decay and swing of the l = 2 part.** One family, ε² = 10⁻², bisected at 60 nodes per e-folding to a bracket of
1.1×10⁻¹⁴, follows the critical solution to τ = 10.25. Its last three echo periods are 3.4511, 3.4446 and 3.4457.
The recurrence fit v(τ + Δ/2) = a v(τ) + b v(τ − Δ/2), over x from 0.1 to 1
([axi_rates.py](../solver/matter/axi_rates.py), [table](../solver/matter/data/axi_eps0.01_rates.csv)):

| window in τ | κ from ψ₂ | ω from ψ₂ | residual | κ from f₂ | ω from f₂ | residual |
| --- | --- | --- | --- | --- | --- | --- |
| 1.5 to 9.75 | −0.0239 | 0.530 | 0.065 | −0.0324 | 0.539 | 0.184 |
| 3 to 9.75 | −0.0195 | 0.533 | 0.022 | −0.0241 | 0.530 | 0.063 |
| 4 to 9.75 | −0.0151 | 0.536 | 0.009 | −0.0145 | 0.535 | 0.023 |
| 5 to 9.75 | −0.0159 | 0.538 | 0.003 | −0.0139 | 0.536 | 0.016 |
| linear | −0.0174 | 0.537 | | −0.0174 | 0.537 | |

The residual falls as the window starts later: faster modes are still dying early on. Over the windows with a residual
of at most 0.03, κ is −0.0195 to −0.0146 from ψ₂ and −0.0163 to −0.0128 from f₂, and ω is 0.533 to 0.538. These
ranges are spreads over windows, not error bounds, at one resolution. The pass rule in the script (κ within 0.005,
ω within 0.01) was set after seeing them. `--mutate=sign` and `--mutate=delta` fail it.

**Against paper II's extrema figures.** They show the smallest and largest of ε₂⁻¹ e^(0.03τ) ψ₂ and f₂ over
x = r / (u* − u) ≤ 1. Ten extrema of each field were read by eye from the ε₂ = 10⁻² curves
([table](../solver/matter/data/axi_paper2_extrema.csv)). The rule, written before reading any envelope here, was that
every one inside the run be matched within 15 % ([axi_compare.py](../solver/matter/axi_compare.py),
[picture](../solver/matter/data/axi_compare.svg)).

- ψ₂ passes: 10 of 10, largest difference 4 %. `--mutate=scale` and `--mutate=rate` fail it.
- f₂ **fails** as written: 0 of 10, this program's values up to 1.8 times the figure's. The script exits 1 on it.

**The paper's two plots of f₂ disagree.** Its surface plots of both fields at ε₂ = 0.75 are vector drawings, so their
values can be read back ([axi_surface.py](../solver/matter/axi_surface.py), on the arXiv source's figures). Its extrema
figures carry the same ε₂. The extrema figure over the surface has a median of 1.005 for ψ₂ (161 peaks) and 1.69 for
f₂ (62 peaks, quartiles 1.43 and 1.90). `--mutate=curve` fails that check.

This program's ε₂ = 0.75 run agrees with the surfaces. Over −1 ≤ τ ≤ 2 and three ranges of x, their surface of ψ₂ is
0.92 to 1.02 times this program's, and their surface of f₂ is 0.31 to 0.345 times it (correlation 0.97 to 0.99). A
third is what their basis gives: f = Σ f_l P_l''(y) with P₂'' = 3, and f₂ here multiplies 1. `--mutate=norm` and
`--mutate=shift` fail.

## 6. D = 3.9 and 3.8: small distortions grow at the linear rate

Below D ≈ 3.97 the l = 2 mode of the round solution grows. The same pulse with ε² = 10⁻², bisected at 60 nodes per
e-folding (brackets of 3×10⁻¹⁴ at D = 3.9 and 6×10⁻¹⁴ at D = 3.8), follows the critical solution to τ = 10.4 and
10.5. Its last three echo periods are 3.4627, 3.4577, 3.4588 at D = 3.9 (round solution 3.4585) and 3.4693, 3.4652,
3.4677 at D = 3.8 (3.4659). The fit of section 5, over the windows with a residual of at most 0.03:

| D | κ from ψ₂ | κ from f₂ | κ, linear | ω from ψ₂ | ω from f₂ | ω, linear |
| --- | --- | --- | --- | --- | --- | --- |
| 3.9 | 0.049 to 0.051 | 0.049 to 0.053 | 0.0503 | 0.805 to 0.807 | 0.804 to 0.806 | 0.808 |
| 3.8 | 0.127 to 0.131 | 0.126 to 0.130 | 0.1289 | 1.114 to 1.116 | 1.113 to 1.115 | 1.119 |

The linear values are from the separate mode computation (`scalar_waves_rates.csv`, branch wip/i1335-scalarw). The
pass marks, κ within 0.01 and ω within 0.02, were set before the runs
([axi_rates.py](../solver/matter/axi_rates.py) `--D`; tables
[D = 3.9](../solver/matter/data/axi_eps0.01_D3.9_rates.csv),
[D = 3.8](../solver/matter/data/axi_eps0.01_D3.8_rates.csv)). `--mutate=sign` and `--mutate=delta` fail both.

## 7. Large distortions below D = 4

The pulses with ε² = 0.75 need a much finer grid than those of section 6. One run at D = 3.8 just above the threshold
(p = 0.2894), from [axi_converge.py](../solver/matter/axi_converge.py)
([table](../solver/matter/data/axi_converge.csv); `--mutate=coarse` exits 1):

| nodes per e-folding | outer radius | degrees to | u at the black hole | mass |
| --- | --- | --- | --- | --- |
| 40 | 32 | 8 | 5.520 | 0.028 |
| 60 | 16 | 8 | 5.427 | 0.051 |
| 60 | 32 | 8 | 5.397 | 0.110 |
| 60 | 48 | 8 | 5.397 | 0.110 |
| 60 | 32 | 10 | 5.397 | 0.109 |
| 60 | 32 | 12 | 5.397 | 0.110 |
| 80 | 32 | 8 | 5.393 | 0.112 |

- At 40 nodes a feature at r ≈ 0.16 is smeared out and the black hole comes late, with a quarter of the mass.
- With too small an outer radius the edge, falling inward, cuts into the collapsing region. Closer to the threshold
  radius 32 is also too small: the run ends undecided where radius 48 finds a black hole. The bisections below use 64.
- Compactness 0.85 does not mean collapse here: runs that disperse reach 0.95. The bound is 0.99.

## Limits

- The center filter drops high degrees at the innermost nodes, where a regular field has them of order r^l.
- Linear stability is tested up to l = 8.
- The outer edge of the grid is the fastest ingoing ray. For strongly prolate data it can reach the center before u*.
- The radius is r itself, so a run cannot pass an apparent horizon.

[^p1]: C. Gundlach, D. Hilditch and T. W. Baumgarte, "Simulations of gravitational collapse in null coordinates: I.
    Formulation and weak-field tests in generalised Bondi gauges", arXiv:2404.15105.
[^p2]: C. Gundlach, T. W. Baumgarte and D. Hilditch, "Simulations of gravitational collapse in null coordinates: II.
    Critical collapse of an axisymmetric scalar field", arXiv:2404.15839.
