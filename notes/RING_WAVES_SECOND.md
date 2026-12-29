# A second look at waves on solution 1 near D = 3.5 (#1335)

Status words as in [AGENTS.md](../AGENTS.md). This goes with [RING_WAVES.md](RING_WAVES.md), where waves of angular
number l grow on solution 1 at D = 3.5 although no light ring was found there. Code `solver/newmath/wave_second.py`
(its docstring has the commands), tables `wave_second_*.csv` and plot `plot_wave_second.py` beside it; logs and
forecasts in the raw folder `I1335-d35two-mm5/` of choptuik-large-d-raw2. All float64, a test field on the fixed
background.

## Verdict

*Numerical evidence*, except where marked.

- A second program gives the same rates: within 0.0011 of `ring_waves_rates.csv` at D = 3.4 and 3.5, l = 2 to 16.
- Growth does not end at one D. It ends at D = 3.551, 3.540, 3.521 and 3.504 for l = 2, 4, 8 and 16.
- The two light rings merge at D ≈ 3.462. These waves keep growing past that point, by less the larger l is.
- In all three energies tried, what the background puts into the growing wave falls with D and what leaves through the
  light cone rises.
- How much of the change each side carries depends on the energy. In the Kodama energy the input carries 19 to 29% of
  the fall from D = 3.4 to 3.6, and in an energy without the volume factor it carries 84 to 96%.
- Nothing in solution 1 itself does anything special at D = 3.5. The one event found between 3.4 and 3.6 is the merger
  of the rings near 3.46.

![What goes in and what leaves, and the rates, against D](../solver/newmath/wave_second.svg)

## 1. The second program

The equations are those of RING_WAVES.md section 1, derived again from the metric (`derive`, *checked symbolically*).

- Unknowns f and g with W = xˡf and Π = xˡg, polynomials in y², x = sinh(3.5y)/sinh 3.5, projected in the inner products
  of the weight x^(2l+n). Nothing is imposed at the light cone x = 1.
- Time: Radau IIA, 3 stages. Rates: all eigenvalues of the matrix of the map over half an echo.
- Background: the stored state, integrated between its nodes by the program's own equations and its own series at x = 1.
- A mode counts when the last quarter of its coefficients is below 1×10⁻³ and a higher degree has one within 1×10⁻³.
  Some such test is needed: the cone lets in non-smooth solutions of every rate below (n − 1)/2.
- At l = 16 the degrees are 160 and 192 with 800 steps. At degree 96 no mode passes, and at 200 steps the rate is off by
  6×10⁻³.

It shares the stored states with `ring_waves.py` and none of its code. RING_WAVES.md section 5 also takes the whole
half-echo map on polynomials, so the two are alike in kind to that method.

| check | bar | result | control, exit |
|---|---|---|---|
| flat space, rates −l − k, l = 0 to 16 | 1×10⁻⁶ | at most 4.5×10⁻⁸ | `flat` (l + 0.001 in the damping): 1 |
| the stored state, node to node in x | 1×10⁻⁸ | at most 4.7×10⁻⁹ | `dtau` (sign of ∂τ): 1 |
| momentum constraint at the nodes | 1×10⁻⁸ | **failed**: 7.0×10⁻⁶, 1.1×10⁻⁶, 2.2×10⁻⁴ at D = 3.4, 3.5, 3.6 | `dtau`: 1 |
| the solution's own field, l = 0, rate iπ/T and its shape | 1×10⁻³ | at most 1.5×10⁻⁵ | `field` (n + 0.01): 1 |
| rates against `ring_waves_rates.csv` | 5×10⁻³ | at most 1.1×10⁻³ | `speed` (1.02 on x∂ₓ): 1 |
| rates under a higher degree and half the step | 2×10⁻³ | at most 2.6×10⁻⁴ | `degree` (96 at l = 16): 1 |

- The momentum bar is missed and was not moved, so `check` exits 1. The miss falls with the harmonics the state keeps:
  at D = 3.5 it is 2.8×10⁻³, 3.7×10⁻⁴, 2.7×10⁻⁵ and 1.1×10⁻⁶ with 80, 96, 128 and 160. It is a property of the stored
  states.
- A first flat-space control, c × 1.001, did not fire, because a constant c only rescales x. It tested nothing and was
  replaced.

## 2. The rates

Leading Re λ (`wave_second_rates.csv`):

| l | D = 3.4 | 3.45 | 3.5 | 3.55 | 3.6 | growth ends at D |
|---|---|---|---|---|---|---|
| 2 | +0.3263 | +0.2136 | +0.1047 | +0.0022 | −0.0930 | 3.5511 |
| 4 | +0.4731 | +0.3135 | +0.1390 | −0.0358 | −0.2042 | 3.5397 |
| 8 | +0.6054 | +0.4066 | +0.1275 | −0.1776 | −0.4840 | 3.5212 |
| 16 | +0.6797 | +0.4966 | +0.0455 | −0.5054 | −1.0804 | 3.5044 |

The last column is where an interpolation through the five rates changes sign (`wave_second_zeros.csv`). The spread over
interpolation degrees 1 to 4 is at most 0.0005.

The larger l is, the closer that D is to the end of the rings. RING_WAVES.md has decay at D = 3.5 from l = 24, which
fits the same order. That the end of growth tends to the end of the rings as l grows is a *conjecture*.

## 3. The energy balance

With V = ∂ₓW and D = ∂τ + x∂ₓ, take E = ∫₀¹ ρxⁿe dx with any weight ρ > 0 and

```math
e=|\Pi|^2+|V|^2+\frac{a^2\Lambda|W|^2}{x^2}.
```

**By hand** (real W; a complex one takes real parts). The equations are ∂τW = −xV + cΠ, ∂τV = ∂ₓ(−xV + cΠ) and
∂τΠ = −x∂ₓΠ − Π + c(∂ₓV + (n/x + ∂ₓc/c)V − a²ΛW/x²). In ∂τe = 2Π∂τΠ + 2V∂τV + ∂τ(a²ΛW²/x²) the two terms in WΠ
cancel. Writing −2a²ΛWV/x as a derivative of the angular term leaves

```math
\partial_\tau e=-x\,\partial_xe-2e+D(a^2)\frac{\Lambda W^2}{x^2}+2\,\partial_x(c\,\Pi V)
+2c\,\Pi V\Big(\frac nx+\frac{\partial_xc}{c}\Big).
```

Multiply by ρxⁿ, take out a divergence, and use the slicing equation ∂ₓc/c = (n − 1)(a² − 1)/x:

```math
\partial_\tau(\rho x^ne)=\partial_x\big[\rho x^n(-xe+2c\,\Pi V)\big]+\rho x^n\Big[\Big(n-1+\frac{D\rho}{\rho}\Big)e
+D(a^2)\frac{\Lambda W^2}{x^2}+2c\,\Pi V\Big(\frac{(n-1)(a^2-1)}{x}-\frac{\partial_x\rho}{\rho}\Big)\Big].
```

At x = 1, where c = 1, the divergence gives minus ρ(1)\[(Π − V)² + a²ΛW²\], which is never positive. So

```math
\frac{dE}{d\tau}=\text{input}-\rho(1)\big[|\Pi-V|^2+a^2\Lambda|W|^2\big]_{x=1}.
```

`derive` checks the identity with sympy for any a, c and ρ (*checked symbolically*); leaving out the D(a²) term or
flipping the sign in the flux fails it.

For a growing mode, E is e^(2 Re λ τ) times a periodic function. So the averages over half an echo of input/E and flux/E
differ by 2 Re λ. **That sum holds by construction.** It closes to 1.4×10⁻⁵ (control `source`: fails). Only the split
says something.

Three weights: ρ = a⁻² (the Kodama energy; its input is (n − 1)e + (c/x)(m²(Π+V)² − p²(Π−V)²), times a⁻²), ρ = 1, and
ρ = x⁻ⁿ (no volume factor). `wave_second_balance.csv` has every l; here l = 4:

| D | 2 Re λ | Kodama: in, out | ρ = 1: in, out | ρ = x⁻ⁿ: in, out |
|---|---|---|---|---|
| 3.4 | +0.946 | 1.028, 0.082 | 1.001, 0.055 | 0.948, 0.001 |
| 3.45 | +0.627 | 0.855, 0.228 | 0.783, 0.156 | 0.632, 0.005 |
| 3.5 | +0.278 | 0.736, 0.458 | 0.607, 0.329 | 0.292, 0.014 |
| 3.55 | −0.072 | 0.675, 0.746 | 0.493, 0.565 | −0.039, 0.033 |
| 3.6 | −0.408 | 0.655, 1.064 | 0.435, 0.843 | −0.345, 0.063 |

The part of the fall of 2 Re λ from D = 3.4 to 3.6 that the input carries (`wave_second_shares.csv`):

| l | Kodama | ρ = 1 | ρ = x⁻ⁿ |
|---|---|---|---|
| 2 | 19% | 35% | 96% |
| 4 | 28% | 42% | 95% |
| 8 | 29% | 41% | 93% |
| 16 | 23% | 32% | 84% |

- **What survives a change of energy:** the input falls and the outflux rises, for every l and every weight here.
- **What does not:** which one is the main cause. The flux is the same boundary expression in all three. The energy it
  is divided by differs: with ρ = x⁻ⁿ the wave near the center counts for much more, and the cone for little.
- So "waves stop growing because more leaves" and "because less is put in" are both statements about a chosen energy.

## 4. What changes in solution 1

`states` reads the stored states; no new solve. "Crossing" is the time of an outgoing radial ray from the center to the
cone, over its starting phase. c is c at the center over the echo. "Turns" and "inside" are the most turns a ray makes
and the longest it stays at x < 0.5, for rays from x = 0.995. All times are in half echoes.

| D | echo Δ | largest 2m/rⁿ⁻¹ (at x) | c, smallest to largest | crossing | rings | turns | inside |
|---|---|---|---|---|---|---|---|
| 3.2 | 3.095 | 0.912 (0.05) | 0.028 to 0.132 | 0.79 to 1.20 | yes | ring | ring |
| 3.3 | 3.267 | 0.855 (0.07) | 0.037 to 0.174 | 0.73 to 1.11 | yes | ring | ring |
| 3.4 | 3.366 | 0.798 (0.09) | 0.047 to 0.219 | 0.69 to 1.05 | yes | ring | ring |
| 3.45 | 3.399 | 0.771 (0.10) | 0.052 to 0.241 | 0.67 to 1.02 | yes | over 24.7 | over 25.4 |
| 3.475 | 3.412 | 0.758 (0.11) | 0.054 to 0.252 | 0.66 to 1.01 | no | 5.77 | 6.68 |
| 3.5 | 3.423 | 0.745 (0.11) | 0.057 to 0.263 | 0.66 to 1.00 | no | 4.10 | 5.07 |
| 3.55 | 3.440 | 0.719 (0.12) | 0.062 to 0.284 | 0.65 to 0.98 | | 3.06 | 4.08 |
| 3.6 | 3.453 | 0.695 (0.13) | 0.067 to 0.305 | 0.64 to 0.96 | | 2.57 | 3.62 |
| 3.7 | 3.465 | 0.649 (0.15) | 0.077 to 0.346 | 0.62 to 0.94 | | 2.04 | 3.19 |
| 4 | 3.445 | 0.533 (0.22) | 0.108 to 0.455 | 0.59 to 0.87 | no | 1.37 | 2.57 |

`wave_second_states.csv` also has D = 3.25, 3.35, 3.425 and 3.65. Flat space gives crossing ln 2 and inside ln 3, and
D = 3.5 and 4 give the turns of `light_rays_turns.csv`. A control with c × 1.02 fails both flat rows.

**The rings** (`wave_second_rings.csv`, from `light_rays.py rings` on four states):

| D | stable ring: x, trace | unstable ring: x, trace |
|---|---|---|
| 3.4 | 0.0640, −1.95 | 0.0950, 9.56 |
| 3.425 | 0.0707, −1.43 | 0.0959, 7.43 |
| 3.45 | 0.0795, −0.25 | 0.0948, 4.87 |
| 3.475 | none | none |

The two approach each other and are gone between D = 3.45 and 3.475. Taking the square of the difference of their traces
to zero gives D = 3.462, with a spread of 0.001 over which two D are used. LIGHT_RAYS.md section 3a has them between 3.4
and 3.5.

**Against what was expected.**

- c at the center does not fall toward a threshold. It rises smoothly with D, and an outgoing ray always gets out, since
  dx/dτ = x + c.
- The turns fall steeply above the ring's end and smoothly after. Nothing happens to them at 3.5.
- One curve crosses a round level there: the slowest radial ray takes exactly one half echo at D ≈ 3.50. No link to the
  waves is shown, and growth ends at a different D for each l.
- The echo was expected to grow with D. It peaks near D = 3.7.
- So nothing special happens at 3.5 itself. The end of growth is where two smooth curves, input and outflux, cross.

`light_rays_check.py turns` stops after 12 half echoes, so below D = 3.475 it would report its own cap as the most
turns. The table above uses 30.

**Not done:** l above 16 and D outside 3.4 to 3.6 for the rates; an energy balance for the decaying ranks; D = 3.45 and
3.475 by the `rings` search from more than its usual starts.
