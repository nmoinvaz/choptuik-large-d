# A second look at waves on solution 1 near D = 3.5 (#1335)

Status words as in [AGENTS.md](../AGENTS.md). This goes with [RING_WAVES.md](RING_WAVES.md), where waves of angular
number l grow on solution 1 at D = 3.5 although no light ring was found there. Code `solver/newmath/wave_second.py`
(its docstring has the commands), tables `wave_second_*.csv` and plot `plot_wave_second.py` beside it; section 6 uses
`wave_lobes.py` and `plot_wave_lobes.py`, and section 7 `plot_wave_vector.py`. Logs and forecasts are in the raw
folder `I1335-d35two-mm5/` of choptuik-large-d-raw2. All float64, linear waves on the fixed background.

## Verdict

*Numerical evidence*, except where marked.

- A second program gives the same rates: within 0.0011 of `ring_waves_rates.csv` at D = 3.4 and 3.5, l = 2 to 16.
- Growth does not end at one D. It ends at D = 3.551, 3.540, 3.521 and 3.504 for l = 2, 4, 8 and 16.
- The two light rings merge at D ≈ 3.46. These waves keep growing past that point, by less the larger l is: at l = 32,
  64 and 128 growth ends at D = 3.491, 3.482 and 3.476. As far as l = 128 can tell, the end tends to the merge
  (section 6).
- The vector type of gravity's own waves stops growing between D = 3.478 and 3.524, below the test wave at every l
  from 2 to 16 (section 7).
- What leaves through the light cone, per unit energy, rises with D in every energy tried (section 3, section 5).
- How much of the fall of 2 Re λ that accounts for depends on the energy. In the Kodama energy the input carries 19 to
  29% of the fall from D = 3.4 to 3.6, and in an energy without the volume factor 84 to 96%.
- This disagrees with `RING_WAVES_CAUSE.md`, where the input hardly changes with D and the flux
  does the work. Its numbers are reproduced here to 6×10⁻⁴, apart from one row. Its conclusion holds for its own
  energies only.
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
| momentum constraint at the nodes (`constraint`) | largest harmonics' estimate (below) | at most 0.66 of it | `planted`, `harmonic`: 1 |
| the solution's own field, l = 0, rate iπ/T and its shape | 1×10⁻³ | at most 1.5×10⁻⁵ | `field` (n + 0.01): 1 |
| rates against `ring_waves_rates.csv` | 5×10⁻³ | at most 1.1×10⁻³ | `speed` (1.02 on x∂ₓ): 1 |
| rates under a higher degree and half the step | 2×10⁻³ | at most 2.6×10⁻⁴ | `degree` (96 at l = 16): 1 |

- A first flat-space control, c × 1.001, did not fire, because a constant c only rescales x. It tested nothing and was
  replaced.

### The momentum constraint

The stored equations imply ∂τa + x∂ₓa = c a(p² − m²)/2x only in the continuum. The first bar for it, 1×10⁻⁸, was missed:
7.0×10⁻⁶, 1.1×10⁻⁶ and 2.2×10⁻⁴ at D = 3.4, 3.5 and 3.6. The cause is the number of harmonics M the state keeps.

| D | M | largest residual | last harmonics of p (top eighth, summed) |
|---|---|---|---|
| 3.4 | 160 | 7.0×10⁻⁶ | 2.6×10⁻⁷ |
| 3.4 | 192 | 2.7×10⁻⁷ | 1.9×10⁻⁸ |
| 3.4 | 256 | 9.5×10⁻¹⁰ | 1.0×10⁻¹⁰ |
| 3.5 | 160 | 1.1×10⁻⁶ | 5.2×10⁻⁸ |
| 3.5 | 192 | 3.1×10⁻⁸ | 3.1×10⁻⁹ |
| 3.5 | 256 | 9.2×10⁻¹¹ | 9.5×10⁻¹² |

- M = 160 is the stored state of this note; M = 192 and 256 are `lift1231` states of the raw-data repository.
- At least 99% of the residual's power is in the top quarter of the harmonics, in all 11 states tried
  (`wave_second_constraint.csv`; against x in `_x.csv`, against the harmonic in `_k.csv`).
- The residual is largest near the center.
- The bar now is an estimate from the state's last harmonics: |ω| M T(a) + |c a|/x (|p| T(p) + |m| T(m)), T the sum over
  the top eighth, taken as the largest value at this x or a smaller one.
- That last step was added after seeing the data. The estimate at x alone was written first and is exceeded up to 2.07
  times, at x where the estimate has already fallen and the miss from the center has not: a is integrated outward.
- It is an estimate of size, not an enclosure.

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
fits the same order. That the end of growth tends to the end of the rings as l grows is a *conjecture*; section 6
follows it to l = 128.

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

- **What survives a change of energy:** the input falls and the outflux rises, for every l and each of these three
  weights. With the weights of section 5 only the rise of the outflux remains.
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
to zero gives D = 3.4625, with a spread of 0.0012 over which two D are used. LIGHT_RAYS.md section 3a has them between
3.4 and 3.5.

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

## 5. Against the other program

`RING_WAVES_CAUSE.md` asks the same question with the solver of `ring_waves.py`
(`ring_waves_cause.py`). It was read after the numbers of sections 1 to 4 were committed. Its energies carry the weight
ρ = c xᵖ, p = 0, 1, 2. Because c = 1 at the cone, its flux over energy is this program's outflux over energy at that
weight, so `compare` computes it here (`wave_second_compare.csv`).

| quantity | rows | largest difference | bar |
|---|---|---|---|
| outflux over energy, D 3.4 to 3.6, l 2, 4, 8, p 0 to 2 | 29 | 7×10⁻³ at D 3.6, l 8; else 6×10⁻⁴ | 0.01 |
| 2 Re λ of the energy runs | 11 | 7×10⁻³ at D 3.6, l 8; else 5×10⁻⁴ | 0.01 |
| input's share of the fall at p = 0, l 2, 4, 8 | 3 | 8×10⁻⁵ | 0.01 |
| leading Re λ, D 3.45, 3.55, 3.6, l 2 to 16 | 12 | 0.154 at D 3.6, l 16; else 4×10⁻³ | 0.005 |

- **One row fails**, so `compare` exits 1. At D = 3.6, l = 16 the other program has −0.926 and this one −1.080. Theirs
  is marked unconverged there (it moves by 0.038 under its own grid). This one moves by 3×10⁻⁴ from degree 160 to 192.
- At D = 3.6, l = 8 the difference of 7×10⁻³ in 2 Re λ matches the 6×10⁻³ that their Re λ moves under their grid.
- Control `--mutate=weight` (weight 1 in place of c): 3 of 4 rows fail.
- Where growth ends, their note gives D = 3.551, 3.540 and 3.521 for l = 2, 4 and 8, within 0.001 of section 2.
- Both put the end of the rings between 3.45 and 3.475. That search is `light_rays.py` in both, so it is no check.

**Where the two readings differ.** The input's part of the fall of 2 Re λ from D = 3.4 to 3.6:

| l | ρ = c (theirs, reproduced) | Kodama | ρ = 1 | ρ = x⁻ⁿ |
|---|---|---|---|---|
| 2 | −4% | 19% | 35% | 96% |
| 4 | 5% | 28% | 42% | 95% |
| 8 | 11% | 29% | 41% | 93% |

So "the input hardly changes with D, what changes is the flux" is true at ρ = c and at ρ = c x, c x², and false at
ρ = x⁻ⁿ. Their note limits its verdict to the energies it tried. The limit matters: the split does not survive a change
of energy, and the wave equation picks none of these weights.

Their frozen backgrounds, averaged rings and count of leaking light have no second program here and were not checked.

## 6. Does the end of growth tend to the end of the rings?

`wave_lobes.py` is a third discretization, made for large l: finite differences of fifth order on [x_in, 1], uniform in
ln x + 4x, with fields W and Π ∓ ∂ₓW, RK4 in time and block Arnoldi on the half-echo map. It reads c and a between the
stored states by a cubic in D. It shares the stored states and their reader with `wave_second.py`, and no
discretization.

The forecasts were written from l = 2 to 16, before l = 32 and up were computed (`wave_lobes_forecast.csv`). Both end at
D = 3.4625, where the two rings merge.

| l | power: D_end − 3.4625 = 0.1681 (l + (n − 1)/2)^−0.498 | log law: √(D_end − 3.4625) ln l = 0.5675 |
|---|---|---|
| 32 | 3.4923 | 3.4893 |
| 64 | 3.4836 | 3.4811 |
| 128 | 3.4775 | 3.4762 |

The power's two constants were fitted to l = 8 and 16, the log law's one to l = 16.

| l | forecast: power | forecast: log | growth ends at D | above 3.4625 | power from l/2 to l | √(excess) ln l |
|---|---|---|---|---|---|---|
| 8 | (fitted) | | 3.52113 | 0.0586 | 0.42 | 0.504 |
| 16 | (fitted) | (fitted) | 3.50436 | 0.0419 | 0.50 | 0.567 |
| 32 | 3.4923 | 3.4893 | 3.49146 | 0.0290 | 0.54 | 0.590 |
| 64 | 3.4836 | 3.4811 | 3.48221 | 0.0197 | 0.56 | 0.584 |
| 128 | 3.4775 | 3.4762 | 3.47575 | 0.0133 | 0.58 | 0.559 |

![The D where growth ends against the number of lobes across](../solver/newmath/ring_waves_lobes.svg)

*Numerical evidence.* As far as l = 128 can tell, the end of growth does tend to the merge of the rings.

- A power law through three successive ends, with its limit left free, gives 3.3823, 3.4510, 3.4593 and 3.4610 for the
  threes ending at l = 16, 32, 64 and 128. The limit rises toward 3.4625. The merge itself is known to ±0.0012.
- At l = 32 and 64 the computed ends lie between the two forecasts. At 128 the end is below both.
- Neither law is exact. The power rises with l, and the log law's constant turns down after l = 32.
- At these l the excess falls like a power of l, roughly l^(−0.6) at the last step, not like (ln l)⁻².
- No finite l proves a limit.

The checks (`wave_lobes_checks.csv`, `wave_lobes_zeros.csv`):

- The ends change by at most 1.0×10⁻⁵ under more points and under half the inner edge x_in, against a bar of 5×10⁻⁵.
- l = 8 and 16 give the polynomial program's 3.5212 and 3.5044 to within 0.0001.
- A static solution of flat space holds to 4×10⁻¹⁰, and rates at l = 8 and 16 agree with section 2's to 4×10⁻⁵.
- Between stored states c and a are interpolated in D. Leaving out the state at D = 3.475 moves Re λ by 1×10⁻³ at
  l = 32, which is 6×10⁻⁵ in D.
- The secant finds one sign change. At 0.002, 0.005 and 0.01 above each end, and at D = 3.5 where that is higher, the
  leading rate is negative for l = 8 to 128 (`wave_lobes_above.csv`), so no other branch grows at those D.
- Controls, each exit 1: `--mutate=mass`, `phase`, `edge`, `below`.

A first run had x_in = 0.05 at l = 128. It passed the bar then set, 5×10⁻⁴, and gave 3.47621, which is 0.0005 too high:
the rate at that D is −0.00002 there and −0.0227 at x_in from 0.0125 to 0.042. x_in is now 0.035 and the bar 5×10⁻⁵.
Both were changed after seeing this.

## 7. The vector type of gravity's own waves

The vector type on the n-sphere, n = D − 2, has a master variable Ω. The scalar field gives it no source, and then
(H. Kodama, A. Ishibashi and O. Seto, Phys. Rev. D 62, 064022 (2000),
[arXiv:hep-th/0004160](https://arxiv.org/abs/hep-th/0004160), eqs. (35), (36) and (141))

```math
r^nD_aig(r^{-n}D^a\Omegaig)=rac{(l-1)(l+n)}{r^2}\,\Omega .
```

Put Ω = rⁿψ and use the background's r□r = (n − 1)(1 − (Dr)²). Then ψ obeys the test wave's equation with one more
term, ∂τΠ gaining c n²(a² − 1)ψ/x². In the program, l²(a² − 1) in the g equation becomes (l² − n²)(a² − 1). `derive`
checks this step with sympy (*checked symbolically*, taking the master equation as given; `--mutate=vector`, another
eigenvalue: exit 1).

ψ = rⁿ at l = n solves the equation exactly on any of these backgrounds, with rate −n. The program finds it to
4.5×10⁻¹¹ at the four D (bar 1×10⁻⁶). With the term dropped (`--mutate=term`) it misses by 0.11 to 0.24, exit 1.

Where growth ends (`wave_second_vector_ends.csv`; the rates of both kinds are in `wave_second_vector.csv`):

| l | 2 | 3 | 4 | 6 | 8 | 12 | 16 |
|---|---|---|---|---|---|---|---|
| test wave | 3.5511 | 3.5462 | 3.5396 | 3.5288 | 3.5210 | 3.5108 | 3.5043 |
| vector type | 3.4776 | 3.5166 | 3.5238 | 3.5221 | 3.5173 | 3.5093 | 3.5035 |

![Where growth ends against l, for the test wave and the vector type](../solver/newmath/wave_second_vector.svg)

*Numerical evidence.*

- The vector type also keeps growing past the merge of the rings. Its lowest end, at l = 2, is 0.015 above 3.4625.
- It stops below the test wave at every l tried. Its end is not monotone in l: it rises to l = 4 and then falls.
- From l = 12 the two kinds are within 0.0015. The added term does not grow with l.
- Each end is the zero of a cubic through the rates at D = 3.45, 3.475, 3.5 and 3.55. A parabola through three of them
  differs by at most 0.0002. The test wave's end at l = 2 lies 0.0011 beyond the last D.
- Rates move by at most 3×10⁻⁴ under a higher degree and half the step (bar 2×10⁻³).
- At l = 2 one rough mode above the leading one is turned down at each D. Its last coefficients are above 10⁻² and its
  frequency moves with the degree.

**Not done:** l above 128; l above 16 and D outside 3.4 to 3.6 for the rates of section 2; a second program for the ends
at l = 32 and up; an energy balance for the decaying ranks; a search for the rings from more starts than `rings` takes;
the scalar type of gravity's own waves.
