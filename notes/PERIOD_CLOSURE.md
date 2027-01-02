# What fixes the period of the higher echoing solutions: one relation of two (#1326)

Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) and [REVERSAL_CORE.md](REVERSAL_CORE.md): $`n = D - 2`$,
$`s = \sqrt{D-1}`$, $`w_0 = 2\,\mathrm{arcoth}\,s`$, $`h = \Delta/2`$, a *rest* is the half echo between two reversals
and F is the rate $`\sqrt2\,d\phi/d\ln T`$ at the center.

**Verdict.**

1. **The period is not derived.** The linear waves on the static patches give one relation between the period and the
   size of the field at the center. Two relations are needed.
2. **The one relation holds from D 3.3 to 5.4** (*numerical evidence*, with a formal argument that has a gap). Between
   neighboring solutions a phase grows by one turn, to 0.022 of a turn. Up to D 7.5 it is off by up to 0.044.
3. **From the center's rate it gives the step of h** to 2.2 %, 0.5 %, 0.6 % and 1.4 % at D 3.4, 4, 5 and 6. The rate is
   taken from the solved solutions, so this is no forecast of the period.
4. **Why the second relation is missing** (*formal*). For D above 10 two waves of different size meet at the core, and
   equal sizes are the second relation. Below D 10 the two have the same size, so nothing is left to demand. A slow
   change of F during a rest dies outward, so the static region does not fix F either. What is left is the reversal of
   the core itself, where the waves are not small.

![Size at the center against half the period at D 4, 5 and 6: one curve per solution from the relation, with the solved solutions on it](../solver/newmath/period_closure.svg)

## 1. The relation

- **Waves on a static patch.** A small change of $`y = (n-1)\,(1/|\nabla r|^2 - 1)`$ obeys the relation of
  [EVEN_SPACING.md](EVEN_SPACING.md) section 3. With $`x = \sqrt n\,\ln r`$, $`t = \sqrt{2n}\,|\phi|`$ and
  $`\delta y = r^{-n/2}\,\psi`$ it is

```math
\psi_{tt} = \psi_{xx} + m^2\,\psi,\qquad m^2 = 2 - \frac n4 .
```

- **Half an echo** is a boost by $`w_0`$ about the point O, with $`r \to r\,e^{-h}`$. So
  $`\psi = e^{-\mu\eta} Z(m\rho)`$ in the distance ρ from O and the boost angle η, with $`\mu = nh/(2w_0)`$. Smooth
  across the light cone through O is $`Z = J_{-\mu}`$ and not $`J_\mu`$.
- **At the core.** Let b be the core's distance from O at a reversal. It follows from the size
  $`A = \max|\sqrt2\phi|`$ at the center (REVERSAL_FORMULA.md section 8). The phase of $`J_{-\mu}`$ there is
  $`\arg H^{(1)}_\mu(mb) + \pi\mu`$. The core's own wave has a fixed sign, so its phase is the same modulo a full turn:

```math
\arg H^{(1)}_\mu(mb) + \pi\mu = 2\pi\,(k + c),\qquad c = c(D).
```

- **The step.** Let each further solution add the same mean rate f, so that $`b = (nh/2)\sqrt{f^2-1}`$. For long rests,
  with $`z = m\sqrt{f^2-1}`$ and $`z w_0 > 1`$,

```math
h_{k+1} - h_k = \frac{4\pi}{n}\Big[\sqrt{z^2 - w_0^{-2}} + \frac1{w_0}\Big(\pi - \arccos\frac1{w_0 z}\Big)\Big]^{-1} .
```

  Otherwise it is $`4w_0/n`$. At large D that makes the period grow by $`16\,(D-2)^{-3/2}`$ per solution, the constant
  that EVEN_SPACING.md section 7 derives in another way.

**What was chosen after seeing numbers.** The first count had half a turn per solution, and gave half the solved step at
all four D. The argument with the sign came after that. The constant c(D) is read from the solved states: 0.31 at D 4,
0.43 at D 5, 0.52 to 0.58 at D 6 (solutions 3 to 5). The bars, 0.025 of a turn below D 5.5 and 0.05 above, were set
after the table was seen.

## 2. Against the solved solutions

`rule`, 93 states of solutions 2 to 5. The next to last column takes the size of solution k + 1 from its period and from
solution k. The last one is a rival without theory: the mean rate of solution k carried over.

| D | solutions | turns added | rate f | step of h, solved | step, from f | miss of the size | rival's miss |
|---|---|---|---|---|---|---|---|
| 3.4 | 3 to 4 | 0.979 | 2.275 | 2.3543 | 2.4072 | +0.59 % | +3.0 % |
| 3.5 | 3 to 4 | 0.982 | 2.216 | 2.2416 | 2.2862 | +0.54 % | +2.5 % |
| 4 | 2 to 3 | 0.986 | 1.969 | 1.8143 | 1.8425 | +0.58 % | +2.5 % |
| 4 | 3 to 4 | 0.995 | 1.954 | 1.8433 | 1.8532 | +0.15 % | +1.5 % |
| 5 | 2 to 3 | 1.001 | 1.663 | 1.3117 | 1.3075 | −0.07 % | +1.4 % |
| 5 | 3 to 4 | 0.993 | 1.631 | 1.3140 | 1.3217 | +0.29 % | +1.2 % |
| 6 | 3 to 4 | 0.971 | 1.499 | 0.9377 | 0.9567 | +1.64 % | +0.7 % |
| 6 | 4 to 5 | 0.975 | 1.463 | 0.9479 | 0.9611 | +1.22 % | +0.9 % |

- **At D 6 and above the rival is closer.** There the phase is almost πμ alone and holds little about the center.
- **The other way round it is weak.** The step of h from the sizes at the center misses by 13 % at D 3.4, 2 % at D 4 and
  5 from solution 3 to 4, and 4 % to 6 % at D 6.
- **A state solved today,** solution 4 at D 3.25, has c = 0.2345. The forecast from D 3.3 to 3.4 was 0.234 ± 0.003.
- **Controls.** $`m^2 = 2`$, no half turn at the light cone, $`\sqrt{D-3/2}`$ for $`\sqrt{D-1}`$, and the core's place
  at mid-rest each miss the bar.
- **Above D 8** one solution adds 0.98 of a turn at D 8.5, 0.98 to 0.97 at D 10 and 0.91 at D 20 (`limit`). The rests
  there are too short for the relation.
- **Forecast for solution 5** (`forecast`), from its period P: size 5.816 − 0.285 (P − 13.80) ± 0.007 at D 5 and
  9.482 − 0.155 (P − 18.81) ± 0.005 at D 4. With P = 18.81 at D 4 it adds the rate 1.886. The guess that f² tends to
  8/(D − 2), which is f = 2 there, would then be wrong.

**Solutions 5 to 7** (`beyond`). The relation had not seen them, except for solution 5 at D 6 and 7. Turns added by one
further solution:

| D | 4 to 5 | 5 to 6 | 6 to 7 |
|---|---|---|---|
| 4 | 0.983 | 0.984 | |
| 4.5 | 0.993 | 0.986 | |
| 5 | 0.994 | 0.994 | 0.991 |
| 6 | 0.975 | 0.978 | 0.981 |
| 7 | 0.968 | 0.975 | |

- **The relation holds within its old bars,** 0.025 of a turn below D 5.5 and 0.05 above.
- **A forecast that failed.** The miss was expected to fall below 0.005 at D 4. It is 0.017 and 0.016, more than from
  solution 3 to 4. So at D 4 the relation is an approximation, and nothing shows that it becomes exact.
- **At D 6 and 7 the step closes in on 8w₀/n,** which has no fitted number. From solution 2 to 3 up to 6 to 7 the solved
  steps are 4.0, 2.6, 1.5, 0.8 and 0.4 % below it at D 6, and 2.6, 1.8, 1.2, 0.8 and 0.5 % at D 7.
- **Part of this closeness is a cancellation.** At D 6, from solution 6 to 7, the phase grows by 0.981 of a turn: 0.996
  from πμ, which alone gives the formula, and −0.015 from arg H. The relation misses its full turn by 0.019, and the
  term that the formula leaves out takes up most of it. At D 8.5 and 10 arg H does not change, and the
  relation itself misses: 0.980 and 0.970 of a turn. Above D 10 the wave no longer oscillates and the relation does not
  apply.
- **Elsewhere it is no description of the solved solutions.** At D 4 and 5 the field at the center grows too fast for
  it, and the steps are 31 to 30 % and 10.5 to 9.2 % below. At D 8.5 they stay 2 % below. From D 10 on, where the rests
  are short, they first move away from it: from 1.2 to 3.0 % at D 10 and from 2.1 to 6.4 % at D 16. At D 20 they stand
  at 8.9 % (solutions 7 to 11).
- **Forecast for solution 8,** not solved yet, if the misses keep shrinking this way: the period is 16.2125 to 16.2133
  at D 6 and 12.4158 to 12.4164 at D 7.
- **The step at D 4 is not one oscillation of the static solution,** 2π/√(2n − n²/4) = 3.628. That value matches only
  the step from solution 2 to 3. The next three are 3.687, 3.677 and 3.704.

## 3. The gap in the argument

- **The wave that is seen has the phase the relation asks for, nearly.** At mid-rest y oscillates in the static region
  between core and light cone. Against $`J_{-\mu}`$ its phase moves by at most 0.026 of a turn per solution at D 4 and
  by 0.014 from solution 3 to 4 at D 3.5 (`offset`, bar 0.03). Its two zeros nearest the core are 0.41 to 0.44 of a turn
  apart on lines of fixed rapidity, not half a turn (`spacing`, bar 0.06). [REST_WAVE.md](REST_WAVE.md) follows this
  wave: it is the outer tail of the core's own field, and it does not know the period.
- **Passing a reversal changes the wave.** A wave of frequency Ω across the reversal's line leaves with the factor

```math
\mathcal T(\Omega) = \frac{\Gamma(1-i\Omega)\,\Gamma(-i\Omega)}{\Gamma(\frac12-i\Omega)^2}\;\frac{\frac32+i\Omega}{\frac32-i\Omega},
```

  and a part $`i/\sinh\pi\Omega`$ comes back reflected in time. This was read off a numerical solution of the linearized
  field equations and agrees with it to 3×10⁻⁴ at n = 1.4, 2, 3 and 4 (`passage`). It is not proved. Fast waves change
  sign. The zero at Ω = 3i/2 is the wave that only moves the reversal. Two attempts to put this factor into the relation
  missed the zeros that are seen, by 0.4 to 1.1 in mρ where the bar was 0.3.

## 4. The second relation

- **Equal sizes.** For D > 10, m² < 0 and one wave falls while the other grows. Equal sizes at the core give, for long
  rests and D → ∞, $`f = \coth f = 1.19968`$ (*by hand*). The known law of EVEN_SPACING.md section 7 leads to the same
  equation in its limit of long rests (*by hand*), and has reached 1.190 at k/n = 5 (`limit`). For D < 10 both waves are
  oscillating beyond $`\rho = \mu/m`$ and have the same size at every ρ.
- **A slow change of F dies outward.** A change of F like $`T^{-\lambda}`$ leaves the core as $`(r/T)^\gamma`$ with

```math
(F^2-1)\,\gamma^2 + (nF^2 - 2\lambda)\,\gamma + 2nF^2 - \lambda^2 = 0
```

  (*checked symbolically*, `slow`). Both real parts are negative for $`\lambda^2 < 2nF^2`$ and $`\lambda < nF^2/2`$. At
  D 4 and F = 1.95 that is any change slower than $`T^{-3.8}`$.
- **Tried and refuted** (`corner`): the wave has the same size at the core's reversal and where two reversal lines meet
  outside the light cone. It gives f = 1.61, 1.52, 1.39 and 1.19 at D 3.4, 4, 5 and 6, against 2.27, 1.95, 1.63 and
  1.46.

**Open.** The reversal of the core for a long rest before and after it, as a problem of its own: which mean rate F can
come back to itself. It has no small number and no closed form is known for it. The constant c(D) hangs on it too.

## 5. One constant for the step below D = 6 (*conjecture*)

Solution 6 at D = 4, 4.5 and 5 gives further steps of the period. Turned into the angle η\* of a rest, with
sinh η\* = √n/(w₀ s) and s the distance of the center over half a period, they look proportional to n w₀: the ratio is
0.225 to 0.230 from D = 3.5 to 5.4 for solutions 3 to 6. The step of long rests above D = 6, 8w₀/n, has such an angle
too, arsinh(2m/√n). At D = 6, where m = 1, it gives the ratio

```math
c = \frac{\mathrm{arsinh}\,1}{4\,w_0(6)} = 0.228947 .
```

**The rule.** η\* = c n w₀ with this c below D = 6, and 8w₀/n above. No number is fitted to the steps. It gives the 22
steps from solution 3 on between D 3.5 and 5.5 that are solved at one D within 1.2 % (`period_step.py check`, *numerical
evidence*).

**Where it fails.** Below D = 3.5 it is too small, by 4.4 % at D 3.15 (solution 3 to 4), and the ratio falls with the
solution's number there. Above D = 6 the solved steps lie up to 5.8 % below it at D 14, as known: the rests are short.
Why the angle should be proportional to n w₀ is not known, and the constant rests on continuity at D = 6 only. The rule
gives for the step from solution 6 to 7 the values 3.708, 3.125 and 2.658 at D 4, 4.5 and 5, written before any of them
was solved. At D = 5 the solved step is 2.6575 ([FLOW_SEVEN.md](FLOW_SEVEN.md)). The other two are open.

## 6. Reproduce

The raw states are those of REVERSAL_CORE.md section 6, unpacked to `../core-states`, with `I1326-low5-mm5`,
`I1326-whole-d-dh170` and `I1326-s4low-win2` of choptuik-large-d-raw2 at dec3c8a2.

```sh
git -C ../choptuik-large-d-raw2 archive dec3c8a2 I1326-low5-mm5 I1326-whole-d-dh170 I1326-s4low-win2 | tar -x -C ../core-states
for c in passage slow "states ../core-states" rule beyond forecast limit "plot --check"; do python3 solver/newmath/period_closure.py $c; done
for c in "spacing ../core-states" "offset ../core-states" corner; do python3 solver/newmath/period_closure.py $c; done
```

The first line's commands and `offset` exit 0. `spacing` and `corner` exit 1: their bars are missed. Planted faults that
exit 1: `passage --mutate=zero`, `slow --mutate=static`, `rule --mutate=mass`, `cone`, `boost` and `place`, and
`beyond --mutate=mass`, `cone` and `boost`.
