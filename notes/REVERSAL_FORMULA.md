# The reversal of the higher echoing solutions against a closed formula (#1326)

On the past light cone let $`g = \sqrt2\,d\phi/d\ln r`$, $`\tau = -\ln r`$, $`n = D - 2`$ and
$`s = \sqrt{n+1} = \sqrt{D-1}`$. The scalar has $`R_{ab} = 2n\,\partial_a\phi\,\partial_b\phi`$. An echoing solution
rests near $`g = \pm1`$ and now and then reverses.

**Verdict.**

1. **An exact solution goes from the static scale-invariant solution to its time reverse** (*proved*, any n). It is one
   member of a family with one constant c, which also holds the static solution and the flat uniform collapse. **Kol
   published it in 2005 for every D**[^kol]: his Eq. (3.10) with t = χ and ρ = e^(θ/s) is the metric of section 1 times
   a constant. He gets it from empty space in one dimension more, a cone whose extra direction has a length like cosh χ.
   At D = 4 the reversal is an orbit in Christodoulou's paper of 1994[^christodoulou] (section 2) and the family is in
   Brady's self-similar system[^brady].
2. **On its ingoing null rays the reversal is in closed form** (exact consequence):
   $`dg/d\tau = (1-g^2)(s+g)`$, with area $`w = 2\,\mathrm{arcoth}\sqrt{D-1}`$. No number is fitted.
3. **The echoing solutions come close to it** (*numerical evidence*). Solution 3 has w within 2.6×10⁻³ of the formula
   from D 3.2 to 5.4, and solution 4 within 1.5×10⁻³ from D 3.35 to 5.5. The errors suggest that
   the limit of high solutions is this reversal, which is not proved (section 4). A forecast that
   allowed 5×10⁻⁴ for solution 4 at D 3.4 missed (−6.2×10⁻⁴). The miss is no single function of the length of the wait.
4. **Open:** why they come close, and what the center does. The center is not the uniform collapse.

![Six panels on the reversal of the echoing solutions against the formula](../solver/newmath/reversal.svg)

## 1. The exact solution

```math
ds^2 = r^2\Big[\frac{d\theta^2 - d\chi^2}{n-1} + d\Omega_n^2\Big],\qquad r^n = \cosh\chi\; e^{s\theta},\qquad
\phi = -\frac{\theta + s\ln\cosh\chi}{\sqrt2\,n},\qquad s^2 = n+1 .
```

As $`\chi \to \pm\infty`$ it tends to the static scale-invariant solution (Hayward[^hayward] at D = 4, Zhao's fixed
points[^zhao] above) and to that solution's time reverse. It has no horizon, since
$`|\nabla r|^2 = (n-1)(s^2 - \tanh^2\chi)/n^2 \gt 0`$, and no regular center.

It is *proved* by substitution into the field equations: by sympy from the Ricci tensor at n = 2, 3, 4 and from the
reduced equations at any n (`reversal.py exact`). A separate check by hand and with a program that shares no code with
it (not in this repository) agrees. With s left free the equations fail.

## 2. The family

```math
ds^2 = r^2\Big[\frac{d\theta^2 - d\chi^2}{(n-1)\,y^2} + d\Omega_n^2\Big],\quad r^n = y^n y'\, e^{s\theta},\quad
\phi = -\frac{\theta + s\ln y'}{\sqrt2\,n},\quad y'^2 = f(y) = \frac{y^2}{n+1} - \frac{1}{n-1} - \frac{c}{y^{n-1}} .
```

These are the self-similar solutions whose field shifts under scaling as the static solution's does,
$`d\phi/d\ln(\text{scale}) = 1/\sqrt{2(n+1)}`$. The equations hold for any n and c (*checked symbolically*:
`reversal.py family`). A second program that shares no code
with it computes the Ricci tensor of the full metric at n = 2 and 3 for three pairs (y, c) each: the equations hold to
rounding, and with y' off by 1 % they miss by 0.05.

| c | Member |
|---|---|
| $`c^* = -2/((n-1)(n+1))`$ | f has a double zero at y = 1: the static solution, its reverse, and in the limit $`c \to c^*`$ from below the reversal of section 1 |
| 0 | the flat uniform collapse, outside its similarity cone |
| $`c \lt c^*`$ | f > 0: y falls from the cone through 1 to an apparent horizon |

**At D = 4 the reversal is an orbit of Christodoulou's paper of 1994**[^christodoulou]. The constant of scaling is his
$`k^2 = 1/3`$. His Theorem 3.1 says that there the stable manifold of one critical point and the unstable manifold of
the other "coincide with the straight line joining" them. The two points are the static solution and its reverse. On
that line his equations (1.1) give, with $`\theta = r\,\partial_r\phi`$ at constant u and $`s = \ln(r/|u|)`$,
$`d\theta/ds = -(1-\theta^2)(\sqrt3+\theta)`$, which is the formula of section 3 (*checked symbolically*,
`reversal.py line`). He does not write this rate, the metric or φ along the line. He does write the uniform collapse in
closed form (his p. 624 to 625). He does not treat D ≠ 4 or echoing solutions. His rays run outward and ours inward. The
rate is the same on both, since the solution of section 1 is even in χ.

In Brady's equations (2.18) to (2.20) the reversal is the orbit $`z = s/(s - T)`$, $`y = (3 - T^2)/4`$ that joins his
two stationary points (*checked symbolically*). Brady writes closed forms for the stationary solution and κ = 0, in the
parts read. In D dimensions Frolov[^frolov] has the first integral of the same form at κ = 0. What was searched and read
is in [LIT_REVIEW.md](LIT_REVIEW.md), in the addendum on this formula.

**Regular center.** Only the inner form with c = 0, the uniform collapse, has $`|\nabla r|^2 \to 1`$ at r = 0
(*checked symbolically* at n = 2, 3, 4, 7). A member can be joined to it across the similarity cone with finite
differentiability, about $`C^{(n+1)/2}`$, from the two rates $`-2/s`$ and $`-s`$ there. With c just below $`c^*`$
that gives a regular center, one reversal and an apparent horizon outside, but no analytic solution (*conjecture*: a
hand argument, not checked).

## 3. The formula

On the rays $`\theta = \chi + \text{const}`$ of section 1, $`g = -(1 + sT)/(s + T)`$ with $`T = \tanh\chi`$, so that

```math
\frac{dg}{d\tau} = (1-g^2)(s+g),\qquad w = \int(1-g^2)\,d\tau = \ln\frac{s+1}{s-1} = 2\,\mathrm{arcoth}\,s .
```

- g leaves $`-1`$ at the rate $`2(s-1)`$ and reaches $`+1`$ at the rate $`2(s+1)`$. The falling reversal is the mirror
  image.
- For a state, $`w = (1-x)\Delta/2`$ with x the mean of g² over half an echo.
- As n grows, $`w \to 2/\sqrt n`$.
- The rate itself (`reversal.py speed`, `reversal_speed.csv`): at D = 3.5, 4, 5 and 6 the largest difference of
  $`dg/d\tau`$ from the formula falls from solution to solution. At D = 4 it is 0.147, 0.014 and 0.002 for solutions 2,
  3 and 4, where the largest rate is 1.86 (*numerical evidence*). Solution 1 is off by 0.85.

**Gravity at a reversal.** With $`C = 2m/r^{n-1} = 1 - |\nabla r|^2`$ the metric of section 1 gives

```math
C = \frac{1 + (n-1)\,T^2}{n^2},\qquad \frac1{n^2} \le C \lt \frac1n .
```

So C stands near 1/n, the value of the static solution, between two reversals, and falls to 1/n² in the middle of one.
At D = 4 it falls from 1/2 to 1/4. There $`|g| = 1/\sqrt{n+1}`$. This is checked in two ways: from the metric by sympy,
and by integrating $`dC/d\tau = C(n-1+g^2) - g^2`$ along the formula above.

The DSS solutions come close to it at low D ([cone_gravity.csv](../solver/newmath/cone_gravity.csv)). The table gives
the least C on the past light cone times n², less 1.

| Solution | D = 4 | D = 5 | D = 6 | D = 7 |
|---|---|---|---|---|
| 2 | +2.1×10⁻³ | | | |
| 3 | +1.2×10⁻³ | | | |
| 4 | −5.0×10⁻⁴ | +1.3×10⁻³ | | |
| 5 | −1.7×10⁻⁴ | +6.6×10⁻⁴ | −4.2×10⁻³ | |
| 6 | −1.3×10⁻⁵ | +2.2×10⁻⁴ | −1.9×10⁻³ | −1.0×10⁻² |

Solution 1 is no such case: its C lies between 0.21 and 0.33 at D = 4. A forecast of 10⁻³ for solutions 5 and 6 was
written before D = 5, 6 and 7 were read. It held at D = 5 and missed at 6 and 7.

What is steady between two reversals is thus the rate $`d\phi/d\ln r`$ and C. The field itself is not at rest: it
changes by $`1/\sqrt2`$ for each unit of ln r.

## 4. The echoing solutions against it

The states are those of the raw-data repositories (section 9). Area w of one reversal:

| D | formula | solution 2 | solution 3 | solution 4 | solution 5 |
|---|---|---|---|---|---|
| 3.35 | 1.55868 |  | 1.55804 | 1.55798 |  |
| 3.4 | 1.53508 |  | 1.53450 | 1.53446 |  |
| 3.5 | 1.49100 |  | 1.49032 | 1.49061 |  |
| 4 | 1.31696 | 1.30447 | 1.31550 | 1.31722 |  |
| 5 | 1.09861 | 1.09094 | 1.09778 | 1.09799 |  |
| 6 | 0.96242 | 0.97906 | 0.97394 | 0.96871 | 0.96564 |

Solution 4 at D 3.35 was solved after a first table. It misses by −7.0×10⁻⁴; the forecast for it was
−7.4×10⁻⁴ with a margin of 1.5×10⁻⁴.

Largest $`|g - \text{formula}|`$ within a quarter echo of the zero of g:

| D | solution 2 | solution 3 | solution 4 | solution 5 |
|---|---|---|---|---|
| 4 | 4.5×10⁻² | 1.0×10⁻² | 2.3×10⁻³ |  |
| 6 | 4.3×10⁻² | 1.3×10⁻² | 5.9×10⁻³ | 2.6×10⁻³ |

- **Extrapolation with one ratio** (`limit`, exit 1). Aitken's limit of the three highest solutions at each D, with the
  spread |limit − highest| as its error. From D 3.2 to 8, 9 of 19 pass and all from 3.4 to 5 fail. This is the rule's
  failure and not the limit's: at D 4 the signs of the errors come in pairs (− − + + −), which one ratio cannot give.
- **Extrapolation with two terms** (paper/reversal, `check_paper.py`). Each error follows from the two before it, with
  the exact area as the limit and the two numbers from solutions 2 to 5. Then solution 6 is predicted at −0.0004 % (D
  4), 0.168 % (D 6) and 1.078 % (D 7), and computed at −0.0005 %, 0.165 % and 1.082 %. With the limit left free it lies
  within 0.04 % of the exact area there. At D 4.5 and 5 the rule does not predict solution 6, whose error is below 0.01
  %. Above D 5.4 the solutions come closer more slowly: each halves the error at D 6 and takes off a third at D 7. Above
  D 8 nothing is decided.
- **Below D 3.2** solution 3 is the only one high enough, and its miss grows to 1.8×10⁻² at D 3.0017.
- **Large D.** At a fixed solution number the miss grows with D: 0.07 at D 12 for solution 6. The higher D, the higher
  the solution needed. The test fails at D 19, 28, 64, 74, 79 and 96.
- **No collapse in the wait** (`collapse`, exit 1). The wait L is the part of a half period with |g| > 0.9. Against L
  the misses of solutions 2 to 6 are not one curve, with or without the factor $`e^{nL/2}`$ of the static solution's
  decay. Solution 4 changes sign at D 3.67, 4.24 and 5.23.
- **Rate** (`rates`, exit 1). The guess that the curve difference falls like $`e^{-2(s-1)L}`$ fails: none of 57 pairs
  is within a tenth of it.
- **Controls.** With $`s = \sqrt n`$, with $`s = \sqrt{n+2}`$, or with the data reversed in time, 0 of 19 D pass.
  Planted curves and sequences come back (`planted`).
- **Numerics.** States at two or more harmonic numbers give w within 1.4×10⁻⁶ of each other, and at D 3.5 to 5.5
  solution 4's agree within 2.6×10⁻⁹ (`agree`).

## 5. The rest of the cone, and inward

Along a null surface the field equations give two first-order equations (*checked symbolically*: `exact`), with
$`y = (n-1)(P-1)`$, $`P = 1/(1 - 2m/r^{n-1})`$ and $`q = \sqrt2\,r\phi_v/r_v`$:

```math
\frac{dy}{d\tau} = (n-1+y)(y-g^2),\qquad \frac{dq}{d\tau} = \frac n2\,g + q\,\Big(y + \frac n2 - 1\Big).
```

On the exact solution both y and q are algebraic in g, with $`\sigma`$ the sign of $`dg/d\tau`$:

```math
y = \frac{n\,(s+\sigma g)^2}{s^2+1+2s\sigma g} - (n-1),\qquad q = -\frac{2s\sigma + (s^2+1)\,g}{s^2+1+2s\sigma g} .
```

The states satisfy the equation of y to 10⁻⁴, their own error (`cone`). The largest misses of the closed forms are
1.9×10⁻³ in y and 4.4×10⁻³ in q for solution 4 at D 4, and 2.0×10⁻³ and 1.8×10⁻³ for solution 5 at D 6.

Inside the cone, with no free number, the exact solution requires
$`|g+q| = u\,(1+gq)`$, $`u = 2s/(s^2+1)`$, and fixes $`2m/r^{n-1}`$ from g (`inside`):

| State | ξ | miss of the relation | miss of 2m/r^(n−1) |
|---|---|---|---|
| D 4, solution 4 | 0.85 | 1.3×10⁻³ | 1.1×10⁻³ |
| D 4, solution 4 | 0.44 | 2.3×10⁻² | 2.0×10⁻² |
| D 4, solution 4 | 0.03 | 7.4×10⁻¹ | 3.6×10⁻¹ |
| D 6, solution 5 | 0.81 | 1.9×10⁻³ | 1.1×10⁻³ |

So the outer part of the higher solutions is near this solution, more of it for each higher one. Near the center it
is not.

**The reversal as a shell that runs inward.** In the metric of section 1 the reversal is the shell $`\chi = 0`$, where
2m/r^(n−1) is least on each ray. Take an outgoing ray, let R be the radius at which it crosses the past light cone, and
count the clock $`\ell = -\ln R`$ from the reversal on the cone. With a parameter $`d \ge 0`$ the shell is at

```math
\ell = \frac{s\,d}{2n} - \frac1n\ln\cosh\frac d2,\qquad
\ln\frac{r}{R} = -\frac{s\,d}{2n} - \frac1n\ln\cosh\frac d2 .
```

Far inside, r/R falls like $`e^{-\ell(s+1)/(s-1)}`$, at D = 4 with the power 2 + √3. No number is free.

At D = 4 the higher DSS solutions follow it down to 1.5 times the size of their core (`solver/newmath/flip_shell.py`,
[flip_shell.csv](../solver/newmath/flip_shell.csv)):

| Solution | rays | r/R from | to | off in ln(r/R), median | at most |
|---|---|---|---|---|---|
| 2 | 30 | 0.98 | 0.35 | 0.027 | 0.035 |
| 3 | 51 | 0.98 | 0.11 | 0.0057 | 0.016 |
| 4 | 57 | 0.98 | 0.036 | 0.0032 | 0.018 |
| 5 | 68 | 0.98 | 0.011 | 0.0014 | 0.018 |
| 6 | 85 | 1.00 | 0.0035 | 0.0007 | 0.018 |

Solution 1 does not follow it (off by 0.4 and more). The largest distances are at the core. The forecast, written before
the data were read, was 2 % for solutions 5 and 6.

**At other D** (`solver/newmath/flow_shell.py`, [flow_shell_states.csv](../solver/newmath/flow_shell_states.csv)) the
path holds within 2 % down to 1.5 core sizes for solutions 4 to 6 from D = 4 to 6, and best at D = 6 (0.2 %). At D = 3.5
and 3.7 it fails near the core, by 0.11 and 0.05 in ln(r/R), where waves cross it, and holds to 2 % only from 6 to 10
core sizes outward. At D = 7 the core is so large that no ray is left to test. A forecast that the path would begin to
fail above D = 5.4, as the least 2m/r^(n−1) on the cone does, was wrong.

The largest 2m/r in the core comes a fixed time after the shell has reached the core's radius: 1.29 in the clock
at D = 3.5 to 4, 1.22 to 1.24 at D = 5 to 5.5 and 1.25 at D = 6. At one D the solutions differ by at most 1.4 %.

![The shell of the reversal at other dimensions](../solver/newmath/flow_shell.svg)

**On to the center** (`solver/newmath/center_timing.py`, [center_timing.csv](../solver/newmath/center_timing.csv)).
Take the clock ℓ at the reversal at the center, where dφ/dX there passes zero, less the clock at which the measured
shell is at 1.6 core radii, the core radius being the place of the largest 2m/r in the core. Is this time one number
for the solutions from the third on, as it is at D = 4? The spread below is the largest of those less the smallest,
over their mean.

| D | solution 2 | 3 | 4 | 5 | 6 | spread, 3 on |
|---|---|---|---|---|---|---|
| 3.5 |  | 1.046 | 1.048 | 1.049 |  | 0.22 % |
| 4 | 1.127 | 1.096 | 1.096 | 1.096 | 1.096 | 0.06 % |
| 4.5 |  | 1.139 | 1.125 | 1.124 | 1.124 | 1.3 % |
| 5 |  | 1.198 | 1.164 | 1.155 | 1.154 | 3.8 % |
| 5.5 |  |  | 1.226 | 1.203 |  | 1.9 %, two only |
| 6 |  | 1.444 | 1.342 | 1.285 | 1.262 | 13.7 % |

- **At D = 3.5 and 4 it is one number** to 1 %: 1.049 at D = 3.5 (solutions 3 to 5) and 1.096 at D = 4 (3 to 6).
- **At other D the solutions with small cores agree, and those with larger cores sit higher.** With a core below 0.1
  of the cone's radius a solution is within 0.2 % of the highest-numbered one at its D. From 0.17 to 0.18 it is off by
  0.8 to 1.3 %, and from 0.23 to 0.62 by 1.8 to 14 %. For solution 3 at D = 6, 1.6 core radii is 0.99 of the cone's
  radius, so its shell has hardly left the cone. At D = 5.5 and 6 no solution read has a core below 0.1, so the late
  value there is not reached.
- **It rises with D**: 1.05 at D = 3.5, 1.10 at D = 4, 1.12 at D = 4.5, 1.15 at D = 5. The forecast, written before a
  center time at any other D was read, was one time at each D from the third solution on, falling with D like
  3/(s + 1). The time rises, and at D = 4.5 to 6 the solutions differ by more than 1 %.
- **The guess √3 s/(s + 1)**, made from D = 4 and 5 alone, does not stand. At D = 3.5, where the late solutions agree,
  it is 1.1 % too high. At D = 4.5 it is within 0.4 %. At D = 5.5 and 6 the highest solution read lies 2.2 and 5.5 %
  above it, but the times there still fall with the solution number, so they test nothing.

The two solutions read on two grids agree to the five decimals of the table. Reading the rays with straight lines
instead of cubics moves a time by 1×10⁻⁴ at most. Both are spreads between choices of method, not error bounds.
Pairing the center with the cone's reversal before it moves each time by half a period, and the solutions then differ
by 17 to 58 %. *Numerical evidence.*

## 6. The center

The exact solution has no regular center, and the one member that has is the uniform collapse, where
$`s\sqrt2\,d\phi/d\ln T = \pm1`$ (T the proper time left at the center). The solutions do not do that (`center`,
exit 1): over half an echo the mean of its size is 3.4 to 5.9, and it is within 0.05 of 1 for at most 0.5% of the time.

Its value when the cone is at the middle of its wait (`midwait`), read at the same similarity time, and in brackets at
$`t - \ln2/\mu`$, from where an outgoing ray reaches the cone then:

| D | solution 2 | solution 3 | solution 4 | solution 5 |
|---|---|---|---|---|
| 3.5, wait |  | 4.40 | 6.65 |  |
| 3.5, value |  | 2.70 (8.02) | 2.69 (7.21) |  |
| 4, wait | 1.89 | 3.68 | 5.52 |  |
| 4, value | 2.87 (5.89) | 2.64 (6.09) | 2.53 (5.30) |  |
| 5, wait | 1.32 | 2.63 | 3.94 |  |
| 5, value | 3.33 (2.65) | 3.19 (4.99) | 3.07 (4.55) |  |
| 6, wait | 0.94 | 1.89 | 2.84 | 3.79 |
| 6, value | 3.71 (0.03) | 3.76 (3.92) | 3.88 (4.60) | 4.00 (4.30) |

The value at mid-wait is level against the length of the wait. Within a wait it is not
([REVERSAL_CORE.md](REVERSAL_CORE.md)). A static core, with a field linear in T, would make it fall like an exponential
in the wait, and $`d\ln/dL`$ is nowhere below −0.05. The two time correspondences do not agree with each other, so
neither is the center's "wait". *Numerical evidence*, waits up to 6.6.

## 7. The period

With $`J = (n/2)(\Delta/2w - 1)`$, a definition, the period is $`\Delta = 2w\,(1 + 2J/n)`$. A closed w leaves J. No law
of J is found (`counts`).

| D | step of J from each solution to the next |
|---|---|
| 4 | 1.32, 1.35, 1.39 |
| 6 | 1.76, 1.92, 1.97, 1.99 |
| 16 | 2.15, 2.11, 2.08 |
| 96.54, solutions 8 to 11 | 2.28, 2.25, 2.22, 2.20 |

From D 6 up the step is near 2 and at large D falls slowly toward it (*conjecture*). The measured wait equals the half
period less the formula's time from g = −0.9 to 0.9 to within 0.004 for the highest solution at D 3.5 to 6, and 0.028
at D 8.

## 8. The inside of the cone as a chain of reversals

![The field against ln r at ten depths inside the light cone of solution 4, with the line of the reversal](../solver/newmath/reversal_chain.svg)

**One reversal is a boost.** In section 1 the metric is r² (h + dΩ²) with h flat. At rest, before and after the
reversal, n ln r and √2 n φ are linear in θ and χ. The direction in which r stays constant has the velocity 1/s before
and −1/s after (*exact*). So one reversal boosts the static frame by the rapidity 2 artanh(1/s) = w: the area w of
section 3 is that boost. The reversal happens on the straight line χ = 0, along which √2 φ changes by 1/s per unit of
ln r.

**A chain of them** (*formal*: h flat across all of them, corrections that fall with the length of the wait dropped).
Half an echo is then a boost by w about a point O of the plane, with r → r e^{−Δ/2} and φ → −φ. Each reversal's line
lies at the distance $`d = n\Delta/4`$ from O, and the past light cone is a null line through O. On the orbit at the
distance b from O the largest $`A = |\sqrt2\phi|`$ is

```math
nA = \sqrt{b^2+d^2} - s\ln 2 + v\,\mathrm{artanh}\frac vs + \frac s2\ln\Big(1-\frac{v^2}{s^2}\Big),\qquad
v = \frac{d}{\sqrt{b^2+d^2}} .
```

On the light cone b = 0 and nothing is left free:

```math
2A = \frac\Delta2 - \frac{1}{s-1}\ln\frac{2s}{s+1} - \frac{1}{s+1}\ln\frac{2s}{s-1} .
```

Light that stays on the orbit b turns $`b\,w/(2\pi\sqrt{n-1})`$ times in half an echo.

**Against the states** (*numerical evidence*, `reversal_chain.py`):

- **Size on the light cone from the period alone.** Solutions 3 and 4 meet it within 6×10⁻⁴ at the 20 states from D 4 to
  D 5.3. Above, the miss grows: at D 6 it is −3.2×10⁻³, −1.2×10⁻³ and −4.7×10⁻⁴ for solutions 3, 4 and 5. A
  forecast of 5×10⁻⁴ for solutions 3 and 4 at every D to 6 missed.
- **The reversal at each depth.** For solution 4 at D 4 its place in the plane of ln r and √2 φ is within 0.014 of the
  line of slope 1/s through the reversal on the light cone, from ξ 0.24 to 0.92. The line is not fitted. The two null
  rates meet there at 1/s within 3 %.
- **Turns of light.** Along a line of fixed ξ from 0.34 out, light would turn as often as the chain says within 4 %,
  with b taken from the size of the field there. Farther in the turns first fall below the chain. The light rings of
  [RING_STATIC.md](RING_STATIC.md) lie there.
- **The core.** At ξ 0.14 the reversal is off the line by 0.04, at 0.05 by 0.13, and light turns 10 % less and 50 % more
  than in the chain. What fixes b at the center is open
  ([REVERSAL_CORE.md](REVERSAL_CORE.md)). In units of d it is 2.05 and 1.96 for solutions 3 and 4 at D 4.
- **Controls.** With $`s = \sqrt n`$, or with a period 1 % too long, every one of the 20 states misses its bar and
  `depth` fails.

## 9. Reproducing

From the repository root, with the raw-data repositories at choptuik-large-d-raw c88f06e8e and
choptuik-large-d-raw2 beb7ba3e. Float64 only; numpy, and sympy for `exact` and `family`.

```sh
python3 solver/newmath/flip_shell.py --check      # the reversal as a shell; --mutate=speed, clock, data must fail
python3 solver/newmath/cone_gravity.py --check    # gravity at a reversal; --mutate=level, orbit, data must fail
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
R=(../choptuik-large-d-raw2/I1326-{quiet-mm5,low4-mm5,s4low-win2,low5-mm5,third96-mm5}
   ../choptuik-large-d-raw/I1326-lowd-mm5 ../choptuik-large-d-raw2/I1326-whole-d-dh170)
for c in states inside cone center midwait; do python3 solver/newmath/reversal.py $c "${R[@]}"; done
for c in limit rates counts collapse plot; do python3 solver/newmath/reversal.py $c; done
python3 solver/newmath/reversal.py agree "${R[@]}"
for c in planted exact family; do python3 solver/newmath/reversal.py $c; done
```

`reversal_chain.py cone "${R[@]}"`,
`reversal_chain.py depth ../choptuik-large-d-raw2/I1326-low4-mm5/s4walk/nodes128/4.rts` and `reversal_chain.py plot`
write section 8's tables and figure. They exit 0, and 1 with `--mutate=sqrt_n` or `--mutate=period`.

`center`, `limit`, `rates` and `collapse` exit 1: each tests a bar or a guess that the data do not meet. The others
exit 0. Each check has a planted fault, `--mutate=`, listed in the script.

The center's times of section 5 need scipy too. The first command exits 0, and 1 with `--mutate=before`, `after`,
`cores`, `exact` or `plant`.

```sh
git clone https://github.com/nmoinvaz/choptuik-large-d-raw3 ../choptuik-large-d-raw3
python3 solver/newmath/center_timing.py check ../choptuik-large-d-raw3/I1326-timing-rpi5
```

[^brady]: P. R. Brady, *Scalar field collapse: self-similarity and criticality*, Phys. Rev. D 51, 4168 (1995),
    gr-qc/9409035.
[^hayward]: S. A. Hayward, *An extreme critical space-time: echoing and black-hole perturbations*, Class. Quantum Grav.
    17, 4021 (2000), gr-qc/0004038.
[^zhao]: W. Zhao, arXiv:1503.00666.
[^frolov]: A. V. Frolov, gr-qc/9806112, Eq. (12).
[^kol]: B. Kol, Choptuik scaling and the merger transition, J. High Energy Phys. 10 (2006) 017, arXiv:hep-th/0502033,
    section 3.3.
[^christodoulou]: D. Christodoulou, Ann. of Math. 140, 607 (1994), Theorem 3.1 and p. 624 to 625.
