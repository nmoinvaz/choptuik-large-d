# A second program for the passage factors and the flux constant (#1326)

n = D − 2, s = √(D − 1), w₀ = 2 arcoth s, m² = 2 − n/4, tanh θ₀ = s/3. Script
[step_second.py](../solver/newmath/step_second.py), numbers in [step_second.csv](../solver/newmath/step_second.csv).
Sections 1 to 5 were computed and committed without the first program, section 6 compares. The results are computed: the
equation is checked symbolically, sections 2, 4 and 5 hold arguments by hand, and no review has seen them.

## 0. Forecasts, committed before any passage factor was computed (ebcdb8766)

1. The step needs neither f nor Θ. **Held** (section 5).
2. Θ at D = 4 is 2.377 within 1 %. **Held:** 2.37731.
3. f at D = 4 and F = 2, counted from i = 0, is 0.60 within 1 % at 0.26 of a turn within 0.01, and not when counted from
   i = 1. **Held:** 0.60224 at 0.26300; from i = 1 it is 0.85096 at 0.07348.

## 1. The equation

The metric is r²(h + dΩ²). The exact reversal has h = (dθ² − dχ²)/(n − 1), n ln r = ln cosh χ + sθ and
−√2 n φ = θ + s ln cosh χ. A perturbation adds q to the first, p to the second and a conformal factor to h. On the
reversal Z = (s(−√2 n φ) − n ln r)/n = ln cosh χ, so Y = δy − (∂_χ y₀/∂_χ Z) δZ does not move with the coordinates and
is δy on a rest. With S = sech²χ and w = r^(n/2) Y (n + S)²/(n² tanh χ), which is (−1)^j r^(n/2) δy on both sides:

```math
w_{\chi\chi} - w_{\theta\theta} = \Big[m^2 + \frac{2}{\sinh^2\chi} - \frac{3}{4\cosh^2\chi}\Big] w .
```

`derive` checks the reduced field equations against the Ricci tensor at n = 2 and 3, and the rest for any n. The
potential is 1/(4 cosh²χ), that of a test field, after a Darboux step with u = cosh^(1/2)χ sinh χ at −9/4.
[REST_WAVE.md](REST_WAVE.md) section 1 takes the other solution there, 1 + sinh χ arctan sinh χ in place of sinh χ.
Both have log-slopes ±3/2 at the two ends, so passage and reflection are the same.

## 2. The passage factor

M is the rate of a wave against the proper distance from the line. T(M) is the amplitude of e^(Mχ) after the line over
the one before, for the solution with one exponential before it. `passage` integrates along Im χ = ±0.8 between series
solutions at χ = ∓1.5; above |M| = 40 it sums ln T = Σ c_k M^(−k) from the Riccati equation, with rational c_k.

**In closed form** (by hand; `closed`). With z = (1 + tanh χ)/2 and ψ = e^(Mχ) F(z) the test field obeys
z(1 − z)F'' + (M + 1 − 2z)F' − F/4 = 0, so F = ₂F₁(½, ½; M + 1; z). The Darboux step w = ψ' − (u'/u)ψ multiplies e^(Mχ)
by M + 3/2 before the line and M − 3/2 after it:

```math
T(M) = \frac{M - 3/2}{M + 3/2}\;\frac{\Gamma(M)\,\Gamma(M+1)}{\Gamma(M+1/2)^2},
\qquad R = \frac{1}{\sin \pi M},
```

R the reflected part. The crossing at χ = 0 needs no rule: the exponents there are −1 and 2 and the potential is even,
so no logarithm arises and w is the same on both sides of the pole. The table's 30 factors agree within 5×10⁻³⁰.

## 3. Θ and f

Θ = ∏_(i≥1) 1/|T(m cosh(θ₀ + i w₀))| and f = ∏_(i≥0) 1/T(m cosh(q + w₀/2 + i w₀)), with q the core's complex rapidity at
F = 3/s and Im q < 0. Phases are in turns.

| D | 3.5 | 4 | 4.5 | 5 | 5.5 |
|---|---|---|---|---|---|
| Θ | 2.027313 | 2.377312 | 2.732700 | 3.093607 | 3.460035 |
| size of f | 0.683228 | 0.558557 | 0.429821 | 0.300584 | 0.170855 |
| phase of f | 0.215523 | 0.232979 | 0.239724 | 0.230391 | 0.178376 |

The two products start at different i by one rule: a wave crosses every line on its past side. The first has relative
rapidity q + w₀/2 for the core's tail, and θ₀ + w₀ for a reversal's own tail, whose q is θ₀ + w₀/2.

## 4. The flux of one plane wave

With Ψ = e^(mρ sinh(η − q)), φ = e^(λη) J_(−λ)(mρ) and I = ∫₀^∞ (φ ∂_η Ψ − Ψ ∂_η φ) dρ/ρ, finite part at the cone,
`flux` finds I = 2e^(λq) within 3×10⁻⁵⁰ for 10 random complex q and the tail of a reversal at each D.

**Argument.** Both fields solve the wave equation, and no term is left at either end, so I does not depend on η. Taken at
η = q it is the integral of q = 0 times e^(λq). Its value follows from q → ∞, where only the first term x^(−λ) of the
Bessel function counts and gives 2. **It stops** at one plane wave on the whole ray. Where no real ray converges I is
the continuation in q, and that the flux through one rest of a sum of tails may be taken so is not shown here. With
this orientation the sign is +; [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md) section 1 has −2 with the other normal.

## 5. The step needs neither f nor Θ

In α h + β = 2πij of PERIOD_FROM_ENDS.md section 1, β = iπ(q − θ₀ − w₀/2)/w₀ + ln(c f/(8Θ)). Re α vanishes at F = 3/s,
so long rests have F = 3/s + K/h with K set by Re β, and dh/dj = 2π/Im α(3/s) up to 1/h². `step` solves both real
equations for two unrelated c: at h of 360 to 710 each step is within 5×10⁻⁶ of the closed formula, the miss falls
like 1/h², and the two offsets differ by 0.02 to 0.69. f and Θ set the offset only.

## 6. Against the first program (`compare`)

Relative differences at the five D. Every difference found is listed here.

| first program | differs by | what the difference is |
|---|---|---|
| T(M) in `rest_length.through` | 5×10⁻³⁰ | its sign is reversed: r^(n/2) δy without (−1)^j; `between` divides −1 by it |
| T(M) in `rest_length_review.passes` | 10⁻¹³ | double precision, same sign as here |
| Θ in `rest_length.between` | 10⁻¹² | its m and θ₀ in double precision |
| Θ in `rest_length_review.theta` | 2×10⁻⁶ | it drops the factors above M = 10⁶ |
| f in `rest_length_review.core_factor` | 10⁻⁹ | it drops the factors above \|M\| = 10⁹ |
| f in `period_from_ends.tools` | 4×10⁻⁷ to 4×10⁻³ | a spline over 60 rates; 10⁻⁴ at D 5, 4×10⁻³ at D 5.5 |
| α of its formula, and its step | 2×10⁻¹⁶ | double precision |

- **Same:** the count of both products, and the Gamma functions of
  [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 3. There they were read off a numerical solution and stated as not
  proved; section 2 derives them, and its reflected part i/sinh πΩ is R at M = −iΩ.
- **Equation:** the potential of REST_WAVE.md is the other Darboux partner (section 1), with the same T.
- **Flux:** −2e^(λq) there and 2e^(λq) here, from the direction of the normal.

## 7. Reproduce

From the repository's root, with requirements.txt installed; all exit 0.

    python3 solver/newmath/step_second.py derive      # also passage, closed, flux, step, compare, write, check

`--mutate=mass` (m² = 2) must exit 1 in derive, passage, closed, flux and step. `--mutate=line` (line moved by 0.1) must
exit 1 in derive, passage, closed and flux. T, Θ and f do not depend on where the line is, so the moved line bites on
the tail that leaves it and on the equation's own solution.
