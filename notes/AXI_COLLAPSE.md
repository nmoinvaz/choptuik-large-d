# Collapse without spherical symmetry: an axisymmetric program on null cones (#1335)

The round echoing solution is linearly unstable against an l = 2 distortion below D ≈ 3.973
([SCALAR_WAVES.md](SCALAR_WAVES.md)). What a collapse tuned to the threshold does there
needs a program without spherical symmetry. This note records that program and its tests.

**State:** the equations are derived and checked, the program passes its tests at D = 4 and D = 3.8, and round data
at D = 4 give the published echo period and mass exponent. At D = 4, 3.9 and 3.8 small l = 2 distortions decay or grow
at the linear rate. **The results for large distortions are withdrawn** (section 8): the program cannot yet decide
whether a strongly distorted run forms a black hole.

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
from the largest central curvature, not from a mass: a run does not get past the horizon.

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

**Thresholds and accumulation times** rest on the stop at 2m/r ≥ 0.85, which section 8 shows is not safe out of round.
They are at 40 nodes per e-folding, each relative to the round data on the same grid
([axi_thresholds.py](../solver/matter/axi_thresholds.py); `--mutate=swap` and `--mutate=round` exit 1):

| ε² | p*(ε)/p*(0), here | paper II | u*(ε) − u*(0), here | paper II |
| --- | --- | --- | --- | --- |
| 0.1 | 1.0013 | 1.0017 | +0.011 | +0.011 |
| 0.5 | 1.0195 | 1.0208 | +0.047 | +0.048 |
| 0.75 | 1.053 | 1.055 to 1.064 | +0.040 | +0.033 to +0.043 |

At ε² = 0.75 the outer radius is 8. At 60 nodes, l to 16 and radius 64 (a void run of section 7) p* comes out 0.09 %
lower. At 5.5, p* comes out 0.34 % higher, at 1.057 times the round value; the cause is not found. At that ε² and near
the threshold the outer edge of the grid, falling inward at up to 3 per unit of u, reaches the center before u*, so that
bisection stops at a width of 9×10⁻⁸.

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

The stored table and picture are checked from the repository's root by these. The last one exits 1, on f₂ above.

```sh
python3 solver/matter/axi_rates.py fit solver/matter/data/axi_eps0.01_profile.csv \
    solver/matter/data/axi_eps0.01_rates.csv --check
python3 solver/matter/axi_thresholds.py table solver/matter/data/axi_families_extrema.csv \
    solver/matter/data/axi_families_thresholds.csv --check
python3 solver/matter/axi_compare.py solver/matter/data/axi_eps0.01_envelope.csv eps0.01_per60 0.01 \
    solver/matter/data/axi_compare.svg --check
```

## 6. D = 3.9 and 3.8: small distortions grow at the linear rate

Below D ≈ 3.97 the l = 2 mode of the round solution grows. The same pulse with ε² = 10⁻², bisected at 60 nodes per
e-folding (brackets of 3×10⁻¹⁴ at D = 3.9 and 6×10⁻¹⁴ at D = 3.8), follows the critical solution to τ = 10.4 and
10.5. Its last three echo periods are 3.4627, 3.4577, 3.4588 at D = 3.9 (round solution 3.4585) and 3.4693, 3.4652,
3.4677 at D = 3.8 (3.4659). The fit of section 5, over the windows with a residual of at most 0.03:

| D | κ from ψ₂ | κ from f₂ | κ, linear | ω from ψ₂ | ω from f₂ | ω, linear |
| --- | --- | --- | --- | --- | --- | --- |
| 3.9 | 0.049 to 0.051 | 0.049 to 0.053 | 0.0503 | 0.805 to 0.807 | 0.804 to 0.806 | 0.808 |
| 3.8 | 0.127 to 0.131 | 0.126 to 0.130 | 0.1289 | 1.114 to 1.116 | 1.113 to 1.115 | 1.119 |

A cruder estimate gives the same picture: the slope of the logarithm of the root mean square over half an echo, over the
windows inside τ = 4 to 9.75, is 0.127 to 0.131 at D = 3.8 and 0.044 at D = 3.9. At D = 4 it is 0.014, so it is off by
about 0.03 there and cannot tell a slow decay from none. The run leaves the critical solution near τ = 10, and a window
that reaches past that shows only the dispersal.

The linear values are from the separate mode computation
([scalar_waves_rates.csv](../solver/newmath/scalar_waves_rates.csv)). The pass marks, κ within 0.01 and ω within 0.02,
were set before the runs ([axi_rates.py](../solver/matter/axi_rates.py) `--D`; tables
[D = 3.9](../solver/matter/data/axi_eps0.01_D3.9_rates.csv),
[D = 3.8](../solver/matter/data/axi_eps0.01_D3.8_rates.csv)). `--mutate=sign` and `--mutate=delta` fail both.

## 7. Large distortions below D = 4 (void)

**Everything in this section is withdrawn**, the tables included: every p\*, radius at formation and τ of its 14
bisections, and the statements drawn from them. The stop at 2m/r called runs black holes that disperse when they are
run on (5 of the 14 closest; the other 9 fail numerically), and the rule written to replace it failed on runs it had not
been fitted to (section 8).

The pulses with ε² = 0.75 need a much finer grid than those of section 6. One run at D = 3.8 just above the threshold
(p = 0.2894), from [axi_converge.py](../solver/matter/axi_converge.py)
([table](../solver/matter/data/axi_converge.csv); `--mutate=coarse` exits 1):

*Void:*

| nodes per e-folding | outer radius | highest l | u at the black hole | mass |
| --- | --- | --- | --- | --- |
| 40 | 32 | 16 | 5.520 | 0.028 |
| 60 | 16 | 16 | 5.427 | 0.051 |
| 60 | 32 | 16 | 5.397 | 0.110 |
| 60 | 48 | 16 | 5.397 | 0.110 |
| 60 | 32 | 20 | 5.397 | 0.109 |
| 60 | 32 | 24 | 5.397 | 0.110 |
| 80 | 32 | 16 | 5.393 | 0.112 |

- At 40 nodes a feature at r ≈ 0.16 is smeared out and the black hole comes late, with a quarter of the mass.
- With too small an outer radius the edge, falling inward, cuts into the collapsing region. Closer to the threshold
  radius 32 is also too small: the run ends undecided where radius 48 finds a black hole. The bisections below use 64.
- At D = 3.8 with prolate data a compactness near 1 does not by itself mean collapse. At p = 0.289138079 the run stops
  as a black hole under the bound 0.99, and under the bound 0.999 it goes on, reaches 0.990 and disperses. At 2×10⁻⁵
  above that amplitude it passes 1. Those three prolate bisections use 0.999, all others 0.99.

**Bisections** ([axi_bisect.py](../solver/matter/axi_bisect.py), [axi_families.py](../solver/matter/axi_families.py)),
for the pulse with ε² = 0.75, prolate (ε = 0.75 in y²) and oblate (ε = −0.75). Every run is in
[axi_growth_bisect.csv](../solver/matter/data/axi_growth_bisect.csv), one row per family in
[axi_growth_runs.csv](../solver/matter/data/axi_growth_runs.csv). "Radius at formation" is that of the black hole in
the closest run above the threshold, and τ = −ln(u* − u) is reached by the closest run below it.

*Void:*

| D | data | nodes, highest l | p* | bracket | radius at formation | τ reached |
| --- | --- | --- | --- | --- | --- | --- |
| 4 | prolate | 60, 16 | 0.252816 | 2×10⁻⁹ | 1.4×10⁻³ | 5.1 |
| 4 | oblate | 60, 16 | 0.240685 | 8×10⁻⁹ | 5.5×10⁻⁴ | 5.2 |
| 3.9 | prolate | 60, 16 | 0.269742 | 4×10⁻⁹ | 2.3×10⁻³ | 5.2 |
| 3.9 | prolate | 60, 20 | 0.269742 | 2×10⁻⁸ | 6.1×10⁻³ | 3.5 |
| 3.9 | prolate | 80, 16 | 0.269712 | 1×10⁻⁷ | 9.1×10⁻³ | 3.5 |
| 3.9 | oblate | 60, 16 | 0.258960 | 8×10⁻⁹ | 1.4×10⁻³ | 5.3 |
| 3.9 | oblate | 60, 20 | 0.258961 | 3×10⁻⁶ | 1.5×10⁻² | 3.7 |
| 3.9 | oblate | 80, 16 | 0.258816 | 1×10⁻⁵ | 2.2×10⁻² | 2.3 |
| 3.8 | prolate | 60, 16 | 0.289138 | 3×10⁻¹⁰ | 3.4×10⁻² | 3.6 |
| 3.8 | prolate | 60, 20 | 0.289137 | 2×10⁻¹⁰ | 3.4×10⁻² | 3.6 |
| 3.8 | prolate | 80, 16 | 0.289106 | 1×10⁻⁷ | 3.6×10⁻² | 3.6 |
| 3.8 | oblate | 60, 16 | 0.279991 | 2×10⁻⁹ | 1.4×10⁻³ | 5.4 |
| 3.8 | oblate | 60, 20 | 0.279991 | 2×10⁻⁷ | 5.3×10⁻³ | 3.8 |
| 3.8 | oblate | 80, 16 | 0.279836 | 4×10⁻⁷ | 1.3×10⁻² | 3.8 |

In every family but one the radius at formation shrinks as the bracket closes, as critical collapse should. The
echo periods measured from the central field rise from about 1.4 to 3.3, toward the round 3.45 to 3.47, so the runs
are still settling into the echo when they end.

**Size of the l = 2 part**, the largest over r/(u* − u) ≤ 1 and over half an echo, at 60 nodes and l to 16
([axi_growth.py](../solver/matter/axi_growth.py), [table](../solver/matter/data/axi_growth.csv),
[picture](../solver/matter/data/axi_growth.svg); ψ₄ and f₄ are in the table):

*Void:*

| D | data | ψ₂/ψ₀ at τ = 1.5 | 2.75 | 4.25 | f₂ at τ = 1.5 | 2.75 | 4.25 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 4 | prolate | 0.092 | 0.096 | 0.110 | 0.104 | 0.099 | 0.107 |
| 4 | oblate | 0.070 | 0.048 | 0.050 | 0.062 | 0.056 | 0.058 |
| 3.9 | prolate | 0.106 | 0.146 | 0.144 | 0.116 | 0.158 | 0.157 |
| 3.9 | oblate | 0.065 | 0.068 | 0.069 | 0.076 | 0.094 | 0.094 |
| 3.8 | prolate | 0.135 | 0.176 | – | 0.161 | 0.197 | – |
| 3.8 | oblate | 0.074 | 0.090 | 0.088 | 0.108 | 0.144 | 0.144 |

- It stays between 5 and 19 % of the round part. For the same data it is larger at τ = 2.75 the lower D is, and it
  grows with τ at D = 3.9 and 3.8 more than at D = 4. That is the sense of the linear rates of section 6. The runs are
  too short to fit a rate, and
  none shows the distortion settling to a size.
- No run shows two centers of collapse. The coordinates are centered on one point, so this does not rule them out.
- **Prolate data at D = 3.8** differ. The radius at formation stays at 0.033 as the bracket closes to 2×10⁻¹⁰, and
  the runs below reach a compactness (averaged over angle) of 0.996 to 0.999. Near the black hole it is largest at
  y = ±0.81, about 35° from the axis ([axi_converge.csv](../solver/matter/data/axi_converge.csv)). Both resolutions of
  the ray and of the angle agree. Whether this is a black hole of finite size at the threshold, one that forms away from
  the center, or a failure of the compactness test is not resolved.

**Resolutions.** `axi_growth.py check data/axi_growth.csv data/axi_growth_runs.csv` asks that p* agree to 10⁻³ and the
two distorted fields to a tenth of their largest value. All 8 comparisons at D = 3.9 and 3.8 agree in p*, the largest
gap being 1.5×10⁻⁴. The four prolate ones pass. Three of the four oblate ones **fail** the fields: both at D = 3.8, by
up to 0.12, and 80 nodes at D = 3.9, by up to 0.24. The bisections they come from are the shallower ones, and the gaps
sit at the end of what those reach: up to τ = 2.25 the three D = 3.8 oblate runs give f₂ = 0.107 to 0.108. D = 4 has one
resolution only.

## 8. A black hole cannot be read from 2m/r out of round

### No apparent horizon lies on a cone

A surface r = R(y) on a cone u = const has the cone's generator ∂_r as one of its two null normals. Its induced metric
holds no R′ (the metric has no dr dr and no dr dy term), and its area element R^n S^((n−2)/2) holds neither f nor b.
With k = −∇u = e^(−γ) ∂_r the outgoing expansion of every such surface is

```math
\theta_{\mathrm{out}} = n \, e^{-\gamma} / R > 0 .
```

A horizon is only approached, as γ → ∞ at a finite u. `python3 solver/matter/axi_horizon.py check` derives this from
the metric and passes; `--mutate=area` exits 1. Paper I has the same statement at n = 2 (ρ₊ = 1/g on every surface in
a cone).

### What the stop measured

The compactness is 1 − e^(−γ) (2B + (2r/n) div_y(S b)). It reaches 1 where the ingoing normal of a surface r = const
turns outward, which is not trapping. In round data B > 0 and the compactness stays below 1; out of round B can take
either sign. Paper II stops at the same indicator, the Hawking compactness at 0.99, and says that beyond spherical
symmetry C ≥ 1 "is clearly only necessary, not sufficient".[^p2]

### The rule written to replace it, and its failure

[axi_horizon.py](../solver/matter/axi_horizon.py) makes a run with the compactness stop off, up to γ = 16. It is a
collapse if each of the last three decades of e^(−γ) takes at most half the u of the one before, dispersed if the
program's dispersal test fires and γ never reached 16, and undecided otherwise.

| form of the rule | tested on | result |
| --- | --- | --- |
| decades read at the first crossings | the 93 round D = 4 runs of section 4 | fails: 7 undecided that 2m/r calls black holes |
| read at the last crossings | the same 93 runs, which shaped it | 93 of 93 on the side of 2m/r; not a test |
| the same, frozen | ε² = 0.01 at D = 3.9, unused until then | **fails**: 1 of 12 finished runs is undecided |

- A climb of γ can be given up: it has reached 15, fallen back to 6 and climbed again. So e^(−γ) heading for zero is not
  yet collapse.
- On the round runs, γ divided by 3 changes the side of 42 of the 93, and reading γ = 1 as collapse changes 51
  ([table](../solver/matter/data/axi_horizon_round.csv)).
- The bar of the last test, set before it: every run on the side that 2m/r of the same run gives. At p = 0.26 the run
  is undecided after 2×10⁶ steps with γ = 9.7, where 2m/r says black hole. The 11 dispersing runs agree, with γ at most
  1.87 ([table](../solver/matter/data/axi_horizon_eps0.01_D3.9.csv)). The other 44 runs at D = 3.9 and the 54 at
  D = 3.8 were not finished.
- A round run at the same D and p reaches γ = 16 in 11,632 steps. The program does not follow a collapse that far out
  of round, here with l = 2 data of ε² = 0.01.

### The closest black holes of section 7, run on

`axi_horizon.py ends` runs again, with the stop off, the closest run called a black hole in each of the 14 bisections
([table](../solver/matter/data/axi_horizon_ends.csv)). The old values are void; they say which run is meant.

| D | data | nodes, highest l | old p\* (void) | old radius (void) | old τ (void) | largest γ, stop off | outcome |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3.8 | prolate | 60, 16 | 0.289138130 | 3.4e-02 | 3.6 | 3.1 | **disperses** |
| 3.8 | prolate | 60, 20 | 0.289137154 | 3.4e-02 | 3.6 | 3.1 | **disperses** |
| 3.8 | prolate | 80, 16 | 0.289105557 | 3.6e-02 | 3.6 | 3.1 | **disperses** |
| 3.8 | oblate | 60, 16 | 0.279990817 | 1.4e-03 | 5.4 | 4.8 | **disperses** |
| 3.8 | oblate | 60, 20 | 0.279990915 | 5.3e-03 | 3.8 | 7.3 | not decided: edge at center |
| 3.8 | oblate | 80, 16 | 0.279836289 | 1.3e-02 | 3.8 | 4.3 | not decided: overflow |
| 3.9 | prolate | 60, 16 | 0.269742471 | 2.3e-03 | 5.2 | over 100 | not decided: blow-up |
| 3.9 | prolate | 60, 20 | 0.269742483 | 6.1e-03 | 3.5 | 5.6 | not decided: edge at center |
| 3.9 | prolate | 80, 16 | 0.269711856 | 9.1e-03 | 3.5 | 4.2 | **disperses** |
| 3.9 | oblate | 60, 16 | 0.258959727 | 1.4e-03 | 5.3 | over 100 | not decided: blow-up |
| 3.9 | oblate | 60, 20 | 0.258961290 | 1.5e-02 | 3.7 | 10.5 | not decided: edge at center |
| 3.9 | oblate | 80, 16 | 0.258815977 | 2.2e-02 | 2.3 | 6.3 | not decided: edge at center |
| 4 | prolate | 60, 16 | 0.252816345 | 1.4e-03 | 5.1 | 5.4 | not decided: overflow |
| 4 | oblate | 60, 16 | 0.240685133 | 5.5e-04 | 5.2 | 13.7 | not decided: step limit |

For the five that disperse, the threshold lies above the amplitude that was run. For the other nine it is unknown.
No new p\*, radius or τ can be given. The prolate black hole of radius 0.034 at D = 3.8 was such a run: both closest
runs at 60 nodes disperse, also at half the time step. At 80 nodes the same two amplitudes fail numerically, so they
are undecided there.

### What still stands

- **Round data (section 4).** The 93 runs above are the stored bisection, and each keeps its side.
- **The rates (section 6).** They are read from the closest dispersing run. The other side of the bracket entered only
  through u\*. `axi_rates.py below` takes u\* from the dispersing run alone, after dropping the extrema of its
  dispersal, and fits again. At D = 3.9 and 3.8 it passes the same marks. These rates do not use the black-hole
  criterion.

| D | κ, dispersing run alone, ψ₂ | f₂ | ω, ψ₂ | f₂ | linear κ, ω |
| --- | --- | --- | --- | --- | --- |
| 3.9 | 0.049 to 0.052 | 0.049 to 0.053 | 0.806 to 0.808 | 0.805 to 0.807 | 0.0503, 0.808 |
| 3.8 | 0.127 to 0.129 | 0.126 to 0.129 | 1.119 | 1.117 to 1.118 | 0.1289, 1.119 |
| 4 | −0.019 to −0.013 | −0.015 to −0.012 | 0.535 to 0.540 | 0.534 to 0.538 | −0.0174, 0.537 |

At D = 4 the f₂ fit from the dispersing run alone **misses** its κ mark of ±0.005 by 0.001, and ψ₂ passes. The profiles
are data/axi_eps0.01_below_profile.csv and its D3.9 and D3.8 fellows; `axi_rates.py fit` on them gives these numbers.

- **Out of round at D = 4 (section 5).** The thresholds and accumulation times at ε² = 0.1, 0.5 and 0.75, and so their
  comparison with paper II, rest on the 2m/r stop at 0.85 with a distortion that is not small. Run on with the stop off,
  none of the three closest black holes is decided ([table](../solver/matter/data/axi_horizon_ends_D4.csv)): their edge
  reaches the center or they hit the step limit. The comparison of the fields with paper II's figures, and the decay at
  ε² = 0.01, are read from runs below the threshold.

## 9. What is missing

- A time step that allows for every ray. The step here follows the fastest ingoing one. Allowing for the others was
  tried on one stalled run (D = 3.9, p = 0.25679) and changed nothing: the same largest γ, 9.6, and f₂, 1.6. It is not
  what stops these runs.
- Resolution in angle near a forming horizon, where e^γ differs from angle to angle by large factors.
- A radial coordinate that stays regular where the rays stop expanding, such as their affine parameter, with the areal
  radius a field. Here the radius is the coordinate, as in the gauges papers I and II run.

## Limits

- The center filter drops high degrees at the innermost nodes, where a regular field has them of order r^l.
- Linear stability is tested up to l = 8.
- The outer edge of the grid is the fastest ingoing ray. For strongly prolate data it can reach the center before u*.
- The radius is r itself, so a run approaches a horizon only as γ → ∞ (section 8).
- A black hole is read from the compactness averaged over angle. That is safe for round data only (section 8).
- At ε² = 0.75 below D = 4 the grid needs 60 nodes per e-folding and outer radius 64. Such a run takes 2 to 10 minutes.

## Verdict

1. Below D ≈ 3.97 a small l = 2 distortion grows in near-critical collapse at the linear rate: κ = 0.049 to 0.053 at
   D = 3.9 and 0.126 to 0.131 at D = 3.8, against 0.0503 and 0.1289. These are read below the threshold and do not use
   the black-hole criterion.
2. Nothing is claimed about large distortions. Section 7 is void: the program cannot yet decide whether a strongly
   distorted run forms a black hole (section 8).

[^p1]: C. Gundlach, D. Hilditch and T. W. Baumgarte, "Simulations of gravitational collapse in null coordinates: I.
    Formulation and weak-field tests in generalised Bondi gauges", arXiv:2404.15105.
[^p2]: C. Gundlach, T. W. Baumgarte and D. Hilditch, "Simulations of gravitational collapse in null coordinates: II.
    Critical collapse of an axisymmetric scalar field", arXiv:2404.15839.
