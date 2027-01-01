# The center's reversal by itself is a bounce; what holds the period (#1326)

Written by Claude under Nathan Moinvaziri's direction.

Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md), [REVERSAL_CORE.md](REVERSAL_CORE.md) and
[PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): $`n = D - 2`$, $`s = \sqrt{D-1}`$, $`w_0 = 2\,\mathrm{arcoth}\,s`$. Half the
period is h, a *rest* is the time between two reversals of the center, T is the proper time left there and
$`F = \sqrt2\,d\phi/d\ln T`$. The size of the core is $`r_c = 1/|\sqrt2\,d\phi/dT|`$, so $`F = T/r_c`$ exactly. The core
shrinks at the rate β = (1 + F′/F)/F, with F′ = dF/d(−ln T). A self-similar core of rate κ has β = 1/κ. The other field
rate is $`q_v = \sqrt2\,d\phi/d\ln r`$ along an outgoing light ray.

**Verdict.**

1. **The center's reversal alone is a bounce** (*numerical evidence*). A self-similar core that meets the exact reversal
   comes in at the rate β and goes out at the same rate, within 0.06 at D 4 to 7. No second rest follows. So the core's
   rate and the distance of the reversal, two numbers, give no map that repeats itself, and no period.
2. **One bounce is symmetric in time with no wave added** (*derived for the core's tail; numerical evidence for the
   core*). Its core has the rate κ = √(D−1). Nothing in it comes from a DSS solution. Its K, the distance of the pole
   times the root of the product of the two largest rates ([CENTER_POLE.md](CENTER_POLE.md)), is that of the DSS
   solutions within 2.1 % from D 3.2 to 10. It is not equal to it.
3. **In the DSS solutions the core does not bounce** (*numerical evidence*). At D 4 it comes in at β = 0.79 to 0.85 and
   is left standing, β = 0.00, in solutions 2, 3 and 4 alike.
4. **Why the pole's distance δ falls with the solution's number** (*numerical evidence*): the reversal hardly changes,
   but a longer rest leaves more time after it. The time left in units of the core's size follows from the length of the
   rest within 9 % for solutions 3 to 5, with one number read from the states. Its growth from one solution to the next
   comes out 1.4 to 3 times too large, so δ cannot be calculated this way to better than 10 %.
5. **What stops the core is a small field** (*numerical evidence*). At each moment of a rest three numbers give q_v on
   the whole light ray from the center to the light cone, within an rms of 0.004 to 0.013 for solutions 3 and 4. Evolved
   from the three numbers, the center bounces. It takes 16 to 24 numbers to leave it standing.
6. **At low D too the period is held by smoothness on the past light cone** (*numerical evidence*, with the exponent
   *proved* in [CONNECTION_LAWS.md](CONNECTION_LAWS.md)). The field may have a part $`|v|^N`$ there, v the distance from
   the cone and $`N = nh/(2w) = J + n/2`$. Small changes of a solution with such a part repeat after any h nearby. N is
   1.6, 2.9, 4.3 and 5.7 for solutions 1 to 4 at D 4. So nothing at the center alone fixes the period, and each further
   solution is held by a finer condition. This is a condition, not a formula for h.

![The center's rate through a bounce and through a solved reversal, one light ray with three numbers, the time left after a reversal, and the push a half period needs](../solver/newmath/center_flip.svg)

## 1. The two programs

The field equations on light rays u = const, u the proper time at the center, have one unknown function
$`H = \phi + \frac2n\,r\,\phi_r`$ (*by hand*; at D = 4 it is the usual form):

```math
\ln G = 2\!\int\! r\phi_r^2\,dr,\quad \bar G = \frac{n-1}{r^{n-1}}\!\int\! G\,r^{n-2}dr,\quad
\frac{dr}{du} = -\frac{\bar G}2,\quad \frac{dH}{du} = \frac{\phi_r}n\Big[(n-1)\,G - \frac n2\,\bar G\Big]
```

along ingoing light. `center_flow.py` solves them for real D, with Chebyshev points and an ingoing ray as outer edge, so
no boundary condition enters.

- **In proper time**, for any data (`core`, `repeat`). The uniform collapse and self-similar cores keep F to
  4×10⁻⁸ over two units of ln T. The data of solution 2 on one ray at D = 4, evolved, give F with the other sign half a
  period later to 1.1×10⁻⁶, those of solution 3 to 1.6×10⁻⁵. Growing modes amplify errors by up to 10⁵ and 4×10⁷ in that
  time.
- **As a flow** (`flow`). With the past light cone as the edge and $`-\ln R`$ of its radius as the clock, the equations
  are $`dH/ds = f(H)`$ on r/R from 0 to 1. A DSS solution is H → −H after h. This shares no method with the solvers that
  made the states, which work in Fourier series in time.

| solution, D = 4 | mismatch of the stored state | h by Newton's method | stored h | growing rates |
|---|---|---|---|---|
| 2 | 9×10⁻⁸ | 3.848154261 | 3.848154261 | 2.8774, 1.7614, 1.1129 |
| 3 | 8×10⁻⁸ | 5.6624858 | 5.6624862 | 3.0925, 2.1906, 1.6793, 1.1275, 0.7126 |
| 4 | 2×10⁻⁷ | not settled in double precision | 7.5057595 | 3.2127, 2.4421, 2.0138, 1.5582, 1.2037, 0.8279, 0.5285 |

The rates of solution 3 agree with `rt_modes.csv` within 3×10⁻⁷, those of solution 4 within 6×10⁻⁴. For solution 4 a
rounding error of 10⁻⁸ moves h by 10⁻³: near the light cone rays separate only by a factor of 3 per half period, and
rough errors there grow.

## 2. The isolated reversal

The data on a ray are a self-similar core of rate κ and size 1 plus 1 + q of the exact reversal that starts at ln r = L
(`bounce`). They have no free number but κ and L.

| D | κ | β in | β out | after/before | K s | highest DSS solution |
|---|---|---|---|---|---|---|
| 4 | 1.2 | 0.833 | 0.846 | 0.932 | 0.961 | |
| 4 | 1.5 | 0.667 | 0.677 | 0.946 | 1.058 | |
| 4 | √3 | 0.577 | 0.541 | 0.925 | 1.101 | 1.148 |
| 5 | 1.5 | 0.667 | 0.708 | 0.951 | 1.088 | |
| 5 | 2 | 0.500 | 0.448 | 0.994 | 1.187 | 1.214 |
| 6 | √5 | 0.447 | 0.385 | 0.994 | 1.234 | 1.254 |
| 7 | √6 | 0.408 | 0.409 | 0.996 | 1.270 | 1.282 |
| 10 | 3 | 0.333 | 0.17 at 2.5 | 1.012 | 1.346 | 1.339 |

"after/before" compares the largest rates of the field at the center. K s is that of CENTER_POLE.md section 4, here with
the proper time in place of ln T. The pole's strength is 1/s within 1.7 %. β out is read up to 5 core times after the
reversal. The static region outside is unstable, and small errors of the data end some of the runs soon after.

The runs with κ = s become symmetric only as L grows, and below D 5 the static region ends them before that. Two
values of L give K s as a linear function of after/before, which is taken to 1 (an extrapolation):

| D | largest after/before | K s there | taken to 1 | highest DSS solution |
|---|---|---|---|---|
| 3.2 | 0.856 | 0.997 | 1.049 | 1.043 |
| 3.5 | 0.885 | 1.043 | 1.084 | 1.092 |
| 4 | 0.925 | 1.101 | 1.125 | 1.148 |
| 5 | 0.994 | 1.187 | 1.189 | 1.214 |

**Why it is a bounce** (*by hand*). The exact reversal is symmetric in time (χ → −χ). Its own frame moves at the
rapidity w₀/2 against the static frames before and after. A core at rest in that frame has
$`\kappa = \coth(w_0/2) = \sqrt{D-1}`$ before and −κ after. Its tail on the reversal is $`e^{iq\theta}f(\chi)`$ with
$`f = e^{-\chi/2}`$ before, $`q = \tfrac12\sqrt{7-n}`$. In the equation of [REST_WAVE.md](REST_WAVE.md) section 1 that
solution is

```math
\frac{f}{\sqrt{\cosh\chi}} = \frac{\cosh\chi\,A + \tanh\chi}{1 + \sinh\chi\,A},\qquad A = \arctan\sinh\chi ,
```

an odd function from −1 to 1 (*checked symbolically*, `exact`). So the tail leaves as it came, and nothing is
transmitted: the factor $`\mathcal T`$ of PERIOD_CLOSURE.md section 3 is zero there. For any other κ a part is
transmitted.

## 3. The reversal in the solutions, and δ

`speed` reads b = artanh β from F. Just after a reversal it hardly depends on the solution:

| D | solutions | b after a reversal | b before the next | w₀ | T/r_c after, solved | from an evenly growing b |
|---|---|---|---|---|---|---|
| 3.5 | 3, 4 | −0.15, −0.15 | 1.21, 1.30 | 1.49 | 6.05, 6.92 | 6.21, 7.49 |
| 4 | 3, 4 | −0.01, −0.01 | 1.18, 1.26 | 1.32 | 3.62, 3.98 | 3.71, 4.27 |
| 5 | 3, 4 | 0.18, 0.17 | 1.21, 1.27 | 1.10 | 2.30, 2.44 | 2.30, 2.58 |
| 6 | 3, 4, 5 | 0.32, 0.30, 0.29 | 1.25, 1.33, 1.38 | 0.96 | 1.87, 1.95, 2.02 | 1.77, 1.98, 2.13 |

- **The core goes nearly straight through the reversal.** In the flat plane of the static solutions the core is a point
  with rapidity b. A reversal turns the static frame by w₀. A point that keeps its line has b after = b before − w₀. The
  solutions differ from that by at most 0.13.
- **The time left.** The exact relation is $`T/r_c = \int e^{-\int\beta\,d\sigma}\,d\sigma`$ over all that follows, σ
  the core's own time ∫dT/r_c. With b growing evenly by w₀ over the rest it gives the last column. It needs b after the
  reversal, which is read off, and the length of the rest. From one solution to the next the solved values grow by 3 %
  to 15 %, the calculated ones by 8 % to 21 %.
- **So δ is no law of its own.** The pole's distance in units of the core's size is nearly the same in all solutions,
  and δ is that distance over T. Two consequences for long rests, *by hand*: where b after the reversal is positive
  (above D 4) δ tends to a constant, where it is negative it falls to zero. No power of h.

## 4. A light ray needs three numbers, the reversal more

At one time the field on the ray is described by the size of the core, its b, and the place L of the next reversal
(`rays`), the core taken as self-similar and the reversal as exact:

| solution, D = 4 | rms of q_v at 0.2, 0.4, 0.6 of the rest | ln(L/r_c) there | less the straight-line place |
|---|---|---|---|
| 2 | 0.023, 0.019, 0.025 | 2.23, 1.32, 0.52 | −1.04, −1.11, −1.17 |
| 3 | 0.011, 0.009, 0.012 | 3.45, 2.43, 1.45 | −1.03, −1.04, −1.10 |
| 4 | 0.004, 0.007, 0.007 | 4.72, 3.46, 2.25 | −1.00, −1.03, −1.08 |

The straight-line place follows from the center alone. The reversal moves along a line of the plane with the slope 1/s
and meets the core at its next reversal, so

```math
\ln\frac L{r_c} = \frac{(\sigma_f - \sigma) - \frac1s\ln\frac{r_c}{r_f}}{1 + 1/s} + \text{const},
```

the index f at the next reversal. One constant, −1.0 to −1.2, serves all three solutions. So to about 1 % the field at
any time can be written from the center's own rate, with no memory of the time before. This gives no equation for F.

**The last 1 % decides.** Solution 3's ray at 0.75 of the rest, kept by m numbers and evolved through the reversal
(`numbers`):

| m | rms of q_v | β in | rate at which the core goes out |
|---|---|---|---|
| 3 | 0.0175 | 0.69 | 0.81 |
| 7 | 0.0164 | 0.73 | 0.52 |
| 11 | 0.0091 | 0.82 | 0.89 |
| 16 | 0.0022 | 0.82 | 0.12 |
| 20 | 0.0014 | 0.82 | 0.06 |
| 24 | 0.0006 | 0.82 | 0.01 |

## 5. What holds the period

**A push sets any period** (`push`, *numerical evidence*). For a given h the flow of section 1 is asked for a field that
comes back as −H when, once per half period, at the center's reversal, a push μ is added: a bump of q_v at ln(r/R) =
−0.6 with the width 0.3 and the area μ. From solution 3 at D 4 such a field was followed from h = 5.28 to 8.12.

- μ is zero at 5.662, +7.9×10⁻⁴ at 5.28, −3.9×10⁻⁴ at 6.31 and −1.4×10⁻⁴ at 7.93. It does not come back to zero.
- Near the solved solutions μ per unit of h is +2.3×10⁻² for solution 2 and −1.4×10⁻³ for solution 3.
- The curve does not pass through solution 4. At h = 7.506 it has μ = −1.6×10⁻⁴, and the field at the center reaches
  4.73 there, in solution 4 5.44. So for one h there are several such fields. At both ends the steps of the search
  shrink, and it stops.

**Why a small push is enough.** Let $`w = \int(1-g^2)\,d\tau`$ on the light cone over half a period, g the rate of the
field along it. The lemma of CONNECTION_LAWS.md section 1 (*proved* there) says: a change of the field that repeats with
the solution has at the cone the leading part $`|v|^N`$ with

```math
N = \frac{n/2}{1-x} = \frac{n h}{2 w} = J + \frac n2 ,
```

or it is smooth. The power may have an imaginary part. Rougher changes grow and smoother ones decay. In the variables of
section 1 (*by hand*): neighboring ingoing rays at the cone separate by $`e^w`$ per half period, and a sharp change δH
there is multiplied by $`-e^{nh/2-w}`$.

**The test** (`cone`). Neighboring rays at the cone separate by $`e^w`$ within 10⁻⁵ at all eleven states. A push
$`(r/R)^p`$ of H turns, half a period later, into the same with $`p\,e^{-w}`$, times $`-e^{nh/2-w}`$. So its effect on h
must grow by that factor when p grows by $`e^w`$:

| D = 4, solution | from p | to p | grows by | expected |
|---|---|---|---|---|
| 2 | 4 | 14.7 | −8.7 | −12.7 |
| 2 | 14.7 | 54.3 | −12.1 | −12.7 |
| 3 | 4 | 14.9 | −50.6 | −77.3 |
| 3 | 14.9 | 55.6 | −72.6 | −77.3 |

A forecast of 10 % at every clock of the rest held for solution 2 only. The table weights the clocks with the effect
itself, and the miss falls about like 1/p.

The push that moves h by a given amount therefore falls like $`p^{-(N-1)}`$. As p grows it vanishes together with
its first derivatives up to the order N − 1. In the limit no push is left, only a field that is not smooth on the cone
(*formal*). So within small changes of a solution, a field of finite smoothness exists for every h nearby, and only
smoothness beyond N
derivatives picks the solved h. The full equations do this too (`sharp`): at D 4 and a
half period 0.02 above solution 3's a field repeats with one push $`(r/R)^p`$ of H per half period, of the size
2.5×10⁻³, 1.9×10⁻⁵ and 2.1×10⁻⁷ for p = 4, 14.9 and 55.6.

| D = 4, solution | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| w | 1.0575 | 1.3045 | 1.3155 | 1.3172 |
| N | 1.63 | 2.95 | 4.30 | 5.70 |

At D 3.5 N is 3.3 and 4.5 for solutions 3 and 4, at D 5 5.8 and 7.6, and at D 6 6.9, 8.8 and 10.8 for solutions 3 to 5.

At D = ∞ the same condition is the selection rule of [SELECTION.md](../SELECTION.md): a solution sits where the part
that is not smooth on the cone vanishes. For CSS solutions smoothness at the cone or the sonic point selects a discrete
list ([NEW_MATH.md](NEW_MATH.md), section on prior work).

**What follows.**

- The center's rate alone obeys no closed equation. The field on a ray follows from F (section 4), for any F. The
  condition on F is that the field it makes is smooth on the light cone, where the whole future of the center meets.
- The one relation of PERIOD_CLOSURE.md is this condition for a single wave: it takes $`J_{-\mu}`$ and not $`J_\mu`$,
  with μ = N. The wave of a DSS solution has the indices N + iπ(2q+1)/w for all whole q, and each of them must be smooth
  (*formal*). The second relation that PERIOD_CLOSURE.md misses is the rest of these conditions. They fix the course of
  F in a rest together with h.
- A computation that resolves the cone to a finite order finds periods that depend on its grid. In double precision a
  rounding error of 10⁻⁸ there moves h of solution 4 by 10⁻³.

## 6. Tried and failed

- **The map of two numbers** (core rate, distance of the reversal): a bounce, see section 2.
- **A fit of δ by $`h^{-1/2n}`$.** Between solutions 3 and 4 the exponent is 0.47, 0.33, 0.23, 0.15 and 0.15 at D 3.2,
  3.5, 4, 5 and 5.5, where 1/2n is 0.42, 0.33, 0.25, 0.17 and 0.14.
- **The core on an orbit of the boost** (constant distance from the chain's fixed point): b after a reversal comes out
  as −0.13 at D 4 and −0.30 at D 3.5 instead of 0 and −0.15, and δT/r_c differs by 8 % to 24 % between solutions 3 and 4
  below D 4.
- **A wave added to the isolated reversal and tuned** between collapse and dispersal does not give the reversal of the
  solutions. The added wave acts long after the reversal.
- **Three numbers on every ray of a rest,** closed by least squares: any h from 3.9 to 5.7 repeats with a misfit of 2 %
  to 5 %.
- **The next reversal at a node of the core's tail:** the phase between solutions 3 and 4 is 1.1, 0.9, 0.6 and 0.4 of π
  at D 3.5, 4, 5 and 6.
- **A cut of the ray to m numbers** in the repeating map itself: no repeating point was found for m up to 20 (solution
  2), and with 28 numbers the search did not settle (solution 3). After section 5 that is no surprise: a cut is a rough
  change at the cone.

The last seven were done without a script in this repository, so few numbers are given.

**Open.** The size of the field that is not smooth, as a functional of F for long rests. With it the condition of
section 5 would be an equation for h. It needs the wave of REST_WAVE.md through the core's reversal, where the core is
not self-similar.

## 7. Reproduce

`../core-states` holds the states as in REVERSAL_CORE.md section 6 and PERIOD_CLOSURE.md section 5.

```sh
S=solver/newmath/center_flip.py
for c in exact core bounce "repeat ../core-states" "speed ../core-states" "rays ../core-states"; do python3 $S $c; done
for c in "numbers ../core-states" "flow ../core-states" "push ../core-states" "cone ../core-states" "sharp ../core-states" "plot --check"; do python3 $S $c; done
python3 $S push ../core-states --walk=3,8.1,0.025
python3 $S push ../core-states --walk=3,5.28,-0.02
```

All exit 0. The last two follow the push from solution 3 and take hours. The stored curve was computed with an earlier
version of this program, on other grids. The commands repeat it within 0.13 % from h = 5.34 to 6.45, and were stopped
there. Planted faults that exit 1: `exact --mutate=rate`, `core --mutate=dimension`, `bounce --mutate=rate`,
`repeat --mutate=kick` and `dimension`, `speed --mutate=boost`, `rays --mutate=slope`, `flow --mutate=dimension`,
`push --mutate=place`, `cone --mutate=order`, `sharp --mutate=order`.
