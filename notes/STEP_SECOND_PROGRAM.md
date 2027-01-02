# A second program for the passage factors and the flux constant (#1326)

n = D − 2, s = √(D − 1), w₀ = 2 arcoth s, m² = 2 − n/4, tanh θ₀ = s/3. Script
[step_second.py](../solver/newmath/step_second.py), numbers in [step_second.csv](../solver/newmath/step_second.csv).
Sections 1 to 4 were committed before the first program was read. The results are computed (equation checked
symbolically, closed form by hand). Forecasts (ebcdb8766), all held: the step needs neither f nor Θ; Θ at D 4 is 2.377
within 1 % (2.37731); f at D 4, F = 2 from i = 0 is 0.60 at 0.26 of a turn (0.60224, 0.26300; from i = 1 0.85096).

## 1. The equation and the passage factor

The metric is r²(h + dΩ²), with h = (dθ² − dχ²)/(n − 1), n ln r = ln cosh χ + sθ and −√2 n φ = θ + s ln cosh χ on the
exact reversal. There Z = (s(−√2 n φ) − n ln r)/n = ln cosh χ, so Y = δy − (∂_χ y₀/∂_χ Z) δZ does not move with the
coordinates and is δy on a rest. w = r^(n/2) Y (n + sech²χ)²/(n² tanh χ), which is (−1)^j r^(n/2) δy up to one sign,
obeys (`derive`, any n):

```math
w_{\chi\chi} - w_{\theta\theta} = \Big[m^2 + \frac{2}{\sinh^2\chi} - \frac{3}{4\cosh^2\chi}\Big] w .
```

This is the test field's 1/(4 cosh²χ) after a Darboux step with u = cosh^(1/2)χ sinh χ at −9/4;
[REST_WAVE.md](REST_WAVE.md) takes 1 + sinh χ arctan sinh χ for sinh χ, with the same end slopes ±3/2 and so the same T.

M is the rate of a wave against the proper distance from the line, T(M) the amplitude of e^(Mχ) after the line over the
one before, for the solution with one exponential before it. `passage` integrates along Im χ = ±0.8, and above |M| = 40
sums ln T = Σ c_k M^(−k) from the Riccati equation. **By hand** (`closed`): with z = (1 + tanh χ)/2 and ψ = e^(Mχ) F(z)
the test field gives F = ₂F₁(½, ½; M + 1; z), and the Darboux step ψ' − (u'/u)ψ multiplies e^(Mχ) by M ± 3/2, so

```math
T(M) = \frac{M - 3/2}{M + 3/2}\;\frac{\Gamma(M)\,\Gamma(M+1)}{\Gamma(M+1/2)^2},
\qquad R = \frac{1}{\sin \pi M}
```

for the reflected part R. At χ = 0 the exponents are −1 and 2 and the potential is even, so no logarithm arises and w is
the same on both sides of the pole. The 30 factors of the table agree with this within 5×10⁻³⁰.

## 2. Θ and f

Θ = ∏_(i≥1) 1/|T(m cosh(θ₀ + i w₀))| and f = ∏_(i≥0) 1/T(m cosh(q + w₀/2 + i w₀)), q the core's complex rapidity at
F = 3/s with Im q < 0. Both follow from one rule: a wave crosses every line on its past side, the first at relative
rapidity q + w₀/2, and a reversal's own tail has q = θ₀ + w₀/2.

| D | 3.5 | 4 | 4.5 | 5 | 5.5 |
|---|---|---|---|---|---|
| Θ | 2.027313 | 2.377312 | 2.732700 | 3.093607 | 3.460035 |
| size of f | 0.683228 | 0.558557 | 0.429821 | 0.300584 | 0.170855 |
| phase of f, turns | 0.215523 | 0.232979 | 0.239724 | 0.230391 | 0.178376 |

## 3. The flux of one plane wave

With Ψ = e^(mρ sinh(η − q)), φ = e^(λη) J_(−λ)(mρ) and I = ∫₀^∞ (φ ∂_η Ψ − Ψ ∂_η φ) dρ/ρ, finite part at the cone,
`flux` finds I = 2e^(λq) within 3×10⁻⁵⁰ for 10 random complex q and one reversal's tail at each D. **By hand:** both
fields solve the wave equation and no term is left at either end, so I does not depend on η; taken at η = q it is e^(λq)
times the integral of q = 0, which q → ∞ gives as 2 from the term x^(−λ) of the Bessel function. **It stops** at one
plane wave on the whole ray (the continuation in q where no real ray converges): that the flux through one rest of a sum
of tails may be taken so is not shown.

## 4. The step needs neither f nor Θ

In α h + β = 2πij of [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md) section 1, β = iπ(q − θ₀ − w₀/2)/w₀ + ln(c f/(8Θ)),
and Re α = 0 at F = 3/s. So long rests have F = 3/s + K/h with K set by Re β, and dh/dj = 2π/Im α(3/s) up to 1/h².
`step` solves both equations for two unrelated c: at h of 360 to 710 each step is within 5×10⁻⁶ of the closed formula,
the miss falls like 1/h² and the offsets differ by 0.02 to 0.69. f and Θ set the offset only.

## 5. Against the first program (`compare`), every difference found

| first program | relative difference | what it is |
|---|---|---|
| T in `rest_length.through`, `rest_length_review.passes` | ≤ 10⁻¹³ | `through` has the sign reversed, no (−1)^j |
| Θ in `rest_length.between`, `rest_length_review.theta` | 10⁻¹², 2×10⁻⁶ | the second drops factors above M = 10⁶ |
| f in `rest_length_review.core_factor` | 10⁻⁹ | factors above \|M\| = 10⁹ dropped |
| f in `period_from_ends.tools` | 4×10⁻⁷ to 4×10⁻³ | a spline over 60 rates, worst at D 5.5 |

The count of both products agrees, as do the Gamma functions of [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 3, there
read off a numerical solution (i/sinh πΩ = R at M = −iΩ). α and the step agree to 2×10⁻¹⁶. Its flux is −2e^(λq).

## 6. Reproduce

`python3 solver/newmath/step_second.py derive` (also passage, closed, flux, step, compare, write, check) exits 0, with
requirements.txt. `--mutate=mass` (m² = 2) exits 1 in all but write, `--mutate=line` (line moved by 0.1) in derive,
passage, closed and flux: T, Θ and f do not depend on where the line is, so it bites on the equation and the tail.
