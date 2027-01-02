# The core formulas: from the field equations to the length of a rest (#1326)

Fourteen formulas carry what is known about the DSS solutions beside Choptuik's. They stand here in order of descent:
each one follows from those above it. All numbers are computed, in
[core_formulas.csv](../solver/newmath/core_formulas.csv). What is more than that is marked: *exact* (checked
symbolically for every n), *formal* (derived by hand, with the assumed steps named). Each formula is checked again by
[core_formulas.py](../solver/newmath/core_formulas.py), and each check catches one planted mistake. The story is in
[STORY.md](STORY.md), the other formulas of the project in [FORMULAS.md](FORMULAS.md).

![A map: one box for each formula, an arrow to what follows from it, green for exact, blue for derived by hand, yellow for read from computed solutions, red for missing](../solver/newmath/core_formulas.svg)

**In three sentences.** The whole collapse is one function of two variables, and in it a reversal and a steady center
are the same shape that moves at two speeds (formulas 1, 3). A small wave then leaves the same function Z on the light
cone, whether it comes from the center or from a later reversal, and the two must cancel (formula 12). This allows a
ladder of half periods with a step in closed form (formula 13); the slowing of the center, which shifts the ladder by
0.1 to 0.2 of a step, has no formula.

![Size to the right, getting smaller, and the field up and down. The reversal leaves the light cone on a straight line of slope 1/√3 and meets the center; the track of the center is bent, since it slows down in a rest](../solver/newmath/core_formulas_plane.svg)

## Letters

| letter | meaning | other notes |
|---|---|---|
| n, s, m² | D − 2, √(D − 1), 2 − n/4 = (10 − D)/4 | the same |
| w | 2 arcoth s, the area of the exact reversal | w₀ |
| L, σ | ln r, √2 φ, with R_ab = 2n ∂_aφ ∂_bφ. In a rest both are counted from the fixed point O of the boost, σ upward | σ was √2 abs(φ) |
| E, y | −ln abs(∇r)², (n − 1)(e^E − 1). y = 1 in a rest, e^E − 1 = C/(1 − C) with C = 2m/r^(n−1) | y the same |
| a, b | dσ/dL along the two kinds of light rays; g is the one along the past light cone | g, q |
| c | speed of a shape, E(L + cσ) | new here; c = 1/F at a center |
| F | rate dσ/dτ at the center, τ = −ln(time left) | the same |
| γ, q | power and rapidity of a wave, formula 6 | g, q in REST_LENGTH_REVIEW.md |
| κ | rate of a wave against χ beside a reversal | γ or −iΩ in LOOP_SECOND_ROUND.md and PERIOD_CLOSURE.md |
| h, λ | half the period, the power nh/(2w) + iπ/w on the light cone | the same |

## The formulas

### 1. One equation for the whole collapse

```math
(E_L+y)\,E_{\sigma\sigma}-E_\sigma E_{L\sigma}-E_{LL}=2(y-1)\Big(E_L+\tfrac14E_\sigma^2+y\Big)+(y+n-1)\Big(E_L+\tfrac12E_\sigma^2\Big)
```

- **Along light** it is two short laws. On a ray with the rate a, dE/dL = a² − y and db/dL = −(n/2) a − (y + n/2 − 1) b,
  and the same with a and b exchanged. Then E_σ = a + b and E_L = −ab − y.
- **In words:** how strong gravity is, for each size and each value of the field, is all there is to know.
- **Status:** *exact,* from the field equations in double-null form. It fails as a chart where ∇r and ∇φ are parallel:
  there the plane folds over, and that is a reversal.
- **Against stored solutions:** solutions 3 and 4 at D = 4, with all derivatives taken on the stored field, obey it
  within 4×10⁻⁷ of the size of its terms at four depths (`state`).
- **Source:** M. Navarro in 1998[^navarro], for every dilaton gravity in two dimensions with a scalar. His Eq. (25) for
  −n² times the mass, 2m, with the dilaton rⁿ, is this equation times −2n³r^(n−2)e^(−2E) (*exact*, `one`). The two laws
  along light are those of [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 5 and
  [CENTER_BALANCE.md](CENTER_BALANCE.md) section 1. R083.

### 2. It repeats

```math
E(L-h,\,-\sigma)=E(L,\,\sigma),\qquad \int_0^h(1-g^2)\,d\tau=\int_0^h(1-y)\,d\tau=w_{\rm own}
```

- **In words:** after half a period all is back, smaller and with the field reversed. What gravity loses in a reversal
  it has back in the rest: over a period y and g² have the same mean.
- **Status:** the first is the definition of a DSS solution with the odd symmetry that all computed ones have. The
  second follows from formula 1 (*exact*): ln C returns.
- **How well:** the own area is w within 0.11 % for solutions 3 to 6 at D = 4, and 0.80 w for solution 1.
- **Source:** Choptuik; the odd symmetry Gundlach, Phys. Rev. D 55, 695 (1997). R012, R083.

### 3. One shape that moves

```math
E=E(\zeta),\quad \zeta=L+c\,\sigma:\qquad (c^2y-1)\,E''=2(y-1)\Big(y+E'+\tfrac{c^2}4E'^2\Big)+(y+n-1)\Big(E'+\tfrac{c^2}2E'^2\Big)
```

- **In words:** a reversal and a center whose field runs at a steady rate obey the same ordinary equation. Only the
  speed c differs: √(D − 1) in a reversal, 1/F at the center, whose solution starts as E = (F r/(s T))².
- **Status:** *exact.* These are all continuously self-similar solutions whose field shifts with the scale. With c = 1/F
  the program gives the tail of the steady center as another one does, within 5×10⁻⁵ in size and phase.
- **Source:** Christodoulou[^christodoulou] at D = 4, whose constant k of scaling is F = 1/c; Brady at D = 4; Zhao in D
  dimensions, as cited in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md). R073.

### 4. The exact reversal

```math
|\nabla r|^2=\Big(1-\frac1n\Big)\Big(1+\frac{r^2e^{2s\sigma}}n\Big),\qquad \frac{dg}{d\tau}=(1-g^2)(s+g),\qquad w=\ln\frac{s+1}{s-1}
```

- **In words:** gravity leaves its value of the rest, weakens and comes back while the field turns round. All of it is
  one combination of size and field, r e^(sσ) = 1/cosh χ.
- **Status:** *exact,* c = s in formula 3. That the DSS solutions tend to it is not proved.
- **How well:** the area of solutions 4, 5 and 6 at D = 4 is w within 2.6×10⁻⁴, 3.4×10⁻⁵ and 7×10⁻⁶.
- **Source:** Kol[^kol], Eq. (3.10), for every D; at D = 4 the straight line in Christodoulou's Theorem 3.1. R067 to
  R070, R082, F1357, F1358, F1426.

### 5. The rest

```math
y=1,\qquad \frac{2m}{r^{\,n-1}}=\frac1n,\qquad a=-b=\pm1
```

- **In words:** gravity stands still, only the field runs on.
- **Status:** *exact,* E constant in formula 3. Solutions 3 and up rest within 2 % of it up to D = 6.
- **Source:** Hayward at D = 4, Zhao above, as cited in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md). R082.

### 6. The wave of a steady center

A wave $`e^{\gamma(L+c\sigma)}`$ in a rest, times $`r^{n/2}`$, is the plane wave $`e^{m\rho\sinh(\eta-q)}`$ of formula 8
with

```math
(1-c^2)\gamma^2+n\gamma+2n=0,\qquad m\,e^{q}=\frac{\sqrt n}2+\frac{(1+c)\gamma}{\sqrt n}=-K e^{i\delta},\qquad \cos\delta=\sqrt{\frac{n}{(8-n)(F^2-1)}} .
```

- **In words:** how a wave fades with the distance follows from its speed alone. On its way from the center to the light
  cone it fades like K cos δ and swings like K sin δ. So δ is the phase angle of its propagation constant and cos δ its
  damping ratio: at 90° it only swings, at 0° it is critically damped.
- **Status:** *exact,* to first order in the wave. For F² > 8/(10 − D) it swings, and then tanh(Re q) = 1/F, the slope
  of the center's own path. At the speed s of a reversal γ = 2: that is the tail of the reversal itself, with
  $`q_s=\vartheta+w/2`$, tanh ϑ = s/3.
- **Source:** at c = 0 it is Kol's Eq. (2.5) for the cone of merging black strings. R269, R210; the bound is that of
  rings of light without end, [CORE_RINGS.md](CORE_RINGS.md).

### 7. A small wave beside a reversal

Let Ψ be the change of E at fixed r and φ, times $`r^{n/2}\,(1+\mathrm{sech}^2\chi/n)/\tanh\chi`$. For a wave
$`e^{ik\theta}`$ along the reversal and κ² = m² − k²

```math
\Psi''=\Big[\kappa^2+\frac2{\sinh^2\chi}-\frac3{4\cosh^2\chi}\Big]\Psi .
```

- **In words:** this is what a small change of gravity meets while the reversal goes by.
- **Status:** *exact* for every n. It was seen before in numbers only. The pole at χ = 0 is no force: there ∇r and ∇φ
  are parallel, and r and φ are no coordinates.
- **Simpler:** a test field meets 1/(4 cosh²χ) alone. The two are partners under one Darboux step with
  $`u=\sinh\chi\sqrt{\cosh\chi}`$ at κ = 3/2, the wave that only shifts the reversal. The potential of
  [REST_WAVE.md](REST_WAVE.md) section 1 is the same step with another u.
- **Source:** the linear equations of [REST_WAVE.md](REST_WAVE.md), here from formula 1. R269.

### 8. A small wave in a rest

```math
\psi_{tt}=\psi_{xx}+\Big(2-\frac n4\Big)\psi,\qquad \delta E=r^{-n/2}\psi,\quad x=\sqrt n\,\ln r,\quad t=\sqrt n\,\sigma
```

- **In words:** below D = 10 slow waves gain strength by themselves.
- **Status:** *exact,* to first order; formula 7 far from the reversal. The polar coordinates are t = ρ sinh η and x =
  −ρ cosh η, with the light cone at ρ = 0. Sixty points of ten solutions obey it with a median miss of 1.6 %
  ([REST_WAVE.md](REST_WAVE.md)).
- **Source:** [EVEN_SPACING.md](EVEN_SPACING.md) section 3. R098.

### 9. Growth of a small change at the center

```math
\Lambda_\pm=\frac n2\pm\frac12\sqrt{n(8-n)(F^2-1)}
```

- **In words:** the faster the field runs at the center, the faster a small change of it grows. Λ₊ is the upper end.
- **Status:** *formal.* A change $`e^{\lambda\tau}`$ leaves as $`r^\gamma`$ with
  $`(F^2-1)\gamma^2+(nF^2-2\lambda)\gamma+2nF^2-\lambda^2=0`$ (*exact*), and the two γ meet at Λ₊ and Λ₋. That the
  growth is the value where they meet is the usual argument for waves that leave a moving source.
- **How well:** the fastest rate of a core in a wide box is Λ₊ within 0.05 ([CENTER_COURSE.md](CENTER_COURSE.md),
  `spectrum`).
- **One with formula 6:** γ = F[−nF/2 ± √(Λ₊Λ₋)]/(F² − 1). The tail swings exactly when Λ₋ < 0. R293.

### 10. Passing a reversal

A wave $`e^{\kappa\chi}`$ comes out as $`\mathcal T(\kappa)\,e^{\kappa\chi}+e^{-\kappa\chi}/\sin\pi\kappa`$,

```math
\mathcal T(\kappa)=\frac{\Gamma(\kappa)\,\Gamma(\kappa+1)}{\Gamma(\kappa+\frac12)^2}\;\frac{\kappa-\frac32}{\kappa+\frac32} .
```

- **In words:** so much of a wave gets through. The wave that only shifts the reversal, κ = 3/2, does not. The first
  factor is that of a test field, the second the shift.
- **Status:** *exact,* derived below. It had been read off a numerical solution. The sign of
  [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 3 is the opposite one, since there the sign change of δy is counted in.
- **Source:** the first factor is the textbook one of 1/cosh² (Pöschl and Teller). R276.

### 11. Where the field could break

```math
e^{-\lambda w}=-e^{-nh/2},\qquad \lambda_j=\frac{nh}{2w}+\frac{i\pi(2j+1)}w
```

- **In words:** next to the light cone the field may hold the distance from the cone to these powers and no others,
  since half a period takes the distance v to $`v\,e^{-w}`$ and the wave to $`-e^{-nh/2}`$ of itself. In a solution they
  must all be absent.
- **Status:** *exact,* given that half a period is a boost by w. With the solution's own area the real parts at D = 4
  are 1.63, 2.95, 4.30, 5.70, 7.10 and 8.50 for solutions 1 to 6.
- **Source:** C. Ecker et al., arXiv:2602.10185, Eq. (156), for the real part; Christodoulou for a constant shape. R087,
  R241.

### 12. Smooth on the light cone

A plane wave of rapidity q, sent back through all reversals between it and the cone, leaves there the power λ with the
weight $`e^{\lambda q}\,\Pi(q)`$. So with one function

```math
Z(c)=A(c)\;\Pi(q_c)\;\exp\Big[\lambda\,q_c+\frac{\gamma_c\,s\,h}2\Big(\frac1c-c\Big)\Big],\qquad
\Pi(q)=\prod_{j=0}^{\infty}\frac1{\mathcal T\big(m\cosh(q+\frac w2+j\,w)\big)}
```

the condition is

```math
Z(1/F)+Z(s)=0 .
```

- **The amplitudes:** A(1/F) is half the tail's amplitude of the steady center, a number from formula 3, and A(s) = −4
  from formula 4.
- **In words:** the field is smooth on the light cone only if the wave of the center and the tails of all later
  reversals cancel there. Both are the same function, read at two speeds, as if a reversal were a center that runs at
  1/√(D − 1).
- **Status:** *formal.* Assumed: one constant rate F, linear waves, potentials of the reversals that add, the center's
  reversal on the line of the exact one. The product Π(q) in the center's part belongs there, but it was put in after a
  missing quarter of a turn had been seen; without it h is 7 to 8 % off ([PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md)).
- **How well:** half periods 1.5 to 6.1 % too long for solutions 3 to 6, D = 3.5 to 5.5. With the sum in place of the
  closed form 1.2 to 3.8 % from solution 4 on (R292). At D = 6 and 7 it fails.
- **Source:** I₀ = T₀ of [REST_LENGTH.md](REST_LENGTH.md), closed in [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md). R276,
  R292.

### 13. The ladder

```math
h_{k+1}-h_k=\frac{2\pi}{\frac14(8-n)\sqrt n\,\sin\delta+\frac n{2w}(\pi-\delta)},\qquad \cos\delta=\frac{\sqrt{n(n+1)}}{8-n}
```

Where the last fraction is above 1, from D = 98/17 = 5.765 up, δ = 0 and the step is 4w/n.

- **In words:** how much longer each next solution is, from the dimension alone. The first term is the phase that the
  center collects by running through its own wave, the second the phase that the power λ takes up.
- **Status:** *formal,* formula 12 for long rests. At D = 4 it is 2π/[√15/2 + arccos(−1/√6)/ln(2 + √3)] = 1.822.
- **How well:** the 65 solved steps from solution 3 on between D = 3.2 and 12 within −3.8 to +4.2 %, rms 0.48 % from D =
  4.3 to 5.3. At D = 4 the solved steps 1.843, 1.838, 1.852 do not move toward it. Beyond D = 12 it fails.
- **Source:** [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md). R291, R260, F1545.

### 14. How many numbers to tune

```math
N_k=2k-1
```

- **In words:** solution k has 2k − 1 growing modes. One turn more of the wave, which is one solution more, brings two.
- **Status:** counted at D = 4 to 19, 45 of 45 stored solutions 1 to 7. At D = ∞ the mechanism is known: a mode passes
  from decay to growth at each solution, a pair each time, and the field's own mode adds one
  ([WHY_2K_MINUS_1.md](WHY_2K_MINUS_1.md)). On the way down only its parity is protected.
- **Source:** R033, R035, R098.

## Formula 10 by hand

Put $`\Psi=\sinh^p\chi\,\cosh^{3/2}\chi\;f(-\sinh^2\chi)`$ into formula 7. The power at χ = 0 has to satisfy p(p − 1) =
2, so p = 2 or −1, and f is Gauss's function with

```math
a,b=\tfrac12\big(p+\tfrac32\mp\kappa\big),\qquad c=p+\tfrac12 .
```

**No logarithm at χ = 0.** The two powers differ by a whole number, 3, where a logarithm could stand. The potential is
even in χ, so one solution is even (p = 2) and one odd (p = −1). A logarithm would have to multiply the even solution in
the odd one, χ⁻¹(1 + …) + ln χ · χ²(1 + …), and the second term is not odd. So its coefficient is 0. Both solutions are
single-valued round χ = 0, and a path may pass above or below.

**Far away** each grows like $`G_p(\kappa)\,e^{\kappa|\chi|}+G_p(-\kappa)\,e^{-\kappa|\chi|}`$ with

```math
G_p(\kappa)=\frac{2^{-\kappa}\,\Gamma(p+\frac12)\,\Gamma(\kappa)}{\Gamma\big(\frac12(p+\frac32+\kappa)\big)\,\Gamma\big(\frac12(p-\frac12+\kappa)\big)} .
```

The Wronskian of the two is −3 at χ = 0, so $`G_{-1}(\kappa)G_2(-\kappa)-G_2(\kappa)G_{-1}(-\kappa)=-3/(2\kappa)`$.

**The combination that is $`e^{\kappa\chi}`$ before the reversal** has after it, since one solution is even and the
other odd,

```math
\mathcal T=-\frac{4\kappa}3\,G_2(\kappa)\,G_{-1}(\kappa),\qquad
\mathcal R=-\frac{2\kappa}3\big[G_{-1}(\kappa)G_2(-\kappa)+G_2(\kappa)G_{-1}(-\kappa)\big] .
```

Gauss's doubling of Γ turns the first into formula 10. In the second the reflection of Γ leaves
$`\sin^2(\frac\pi4+\frac{\pi\kappa}2)+\sin^2(\frac\pi4-\frac{\pi\kappa}2)=1`$, and $`\mathcal R=1/\sin\pi\kappa`$.

**Checked:** against the Gamma functions within 10⁻¹², and by integration past χ = 0 on both sides within 10⁻⁹ at five
κ, real and complex. With 3/5 in place of 3/4 formula 7 fails. A second session derived formulas 7 and 10 and the
product Π from the field equations at the same time, without a look at this note or a program in common. It has the same
potential, factor, reflected part and count of the factors (branch wip/i1326-second).

## What could be joined

| two or more things | one | how |
|---|---|---|
| exact reversal, steady center | formula 3 | the plane of ln r and √2 φ, and the speed c |
| both sides of I₀ = T₀ | Z(1/F) + Z(s) = 0 | the same |
| 64 − 17n, 8 − n, n(n + 1) | δ | 64 − 17n = (8 − n)² − n(n + 1), so √(64 − 17n)/(8 − n) is sin δ |
| rate at which a change grows, swing of the tail, first term of the ladder | Λ₊ and Λ₋ | the tail's swing is F√(−Λ₊Λ₋)/(F² − 1) per unit of ln r, the first term of the ladder (s/2)√(−Λ₊Λ₋), at F = 3/s |
| wave of gravity, test field | one Darboux step | formula 7; along the reversal k² of the first is k² of the second plus 2, which at D = ∞ is the known shift of all rates by 2 |
| all half periods with a constant rate | h = (k + o) × step | next table |

**What are 64, 17 and 8 − n?** 8 − n = 10 − D is four times the strength m² with which a rest feeds a wave. The center's
wave swings for F² > 8/(8 − n). For a constant rate the sizes in formula 12 agree at F = 3/s, where 3 is twice the κ =
3/2 of formula 10: there the rapidity of the center's path is ϑ, the one that the tail of the next reversal has against
the line of that reversal. The two speeds are equal where 9/(n + 1) = 8/(8 − n), which is 64 = 17n. **Below D = 98/17
the center at that speed swings. Above it only fades:** two waves of complex rate turn into two of real rate, as in a
damped spring at critical damping. Then the center's place no longer counts for the step, and 4w/n is left. The sizes
then agree at another speed, 1.30 in place of 1.22 at D = 7 (run once).

**The ladder is straight.** To first order about F = 3/s the whole ladder needs one more number for each D, the offset
o. It comes from the amplitude A(1/F), one ordinary equation. All roots from h = 3 to 14 lie on it within 0.006 of a
step at D = 4 and 5.

| D | 3.2 | 3.5 | 4 | 4.5 | 5 | 5.5 |
|---|---|---|---|---|---|---|
| step | 2.541 | 2.211 | 1.822 | 1.542 | 1.323 | 1.138 |
| offset o | 0.10 | 0.19 | 0.26 | 0.29 | 0.32 | 0.32 |
| δ | 76° | 73° | 66° | 57° | 46° | 28° |

## What the form says about the missing course F(τ)

**A steady center is never smooth on the cone** (*formal*). The powers λ_j differ by 2πi/w. So from one power to the
next the ratio Z(1/F)/Z(s) gets the factor $`e^{2\pi i(q_c-q_s)/w}`$. The parts at λ₀ and λ₁ can both vanish only if
$`q_c-q_s`$ is a whole multiple of w, a real number, and the center's q has the imaginary part −(π − δ). At D = 4 the
part at λ₁ is then 1.3×10⁴ times too large, at D = 5 6×10⁵ times. So the slowing of the center is no detail of the first
condition. It is what makes the other ones possible.

**A slow change of the speed gives no law.** With c(τ) in formula 3 the next order is the drift term of
[REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md) section 2. A regular center leaves one number free at every moment, so the
core takes every course ([CENTER_COURSE.md](CENTER_COURSE.md)). The course must come from formula 12 for all powers λ_j
at once: one complex number for each j, as much as one real function over half a period.

**One course by hand: constant distance from O** (*formal,* D below 5.9). Let the center keep the distance b from the
fixed point of the boost: F = coth η, and η runs by w in a rest, from $`\eta_m-w/2`$ to $`\eta_m+w/2`$. Both ends lie on
the lines of the exact reversals when b sinh η_m = nh/2. On this path the Bessel function of formula 12 only swings, and
the sum has one saddle η*. Equal sizes give

```math
\eta_*-\coth\eta_*=\vartheta-\tfrac32w,\qquad \sinh\eta_m=\frac{\sqrt n\,w}2\,\sinh\eta_*,\qquad \frac{2A}h=\coth\eta_m,
```

with A the largest √2 φ at the center. This is the relation between h and A that [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md)
was missing, for this path. Its other half is the phase relation R098.

| D | 2A/h by hand | constant rate, 3/s | solved 2 dA/dh, highest pair |
|---|---|---|---|
| 3.5 | 2.316 | 1.897 | 2.216 (3 to 4) |
| 4 | 2.004 | 1.732 | 1.969, 1.954, 1.930, 1.913 (2 to 6) |
| 5 | 1.635 | 1.500 | 1.631, 1.610, 1.601 (3 to 6) |

- The full sum along this path gives $`\eta_m`$ = 0.547 for 0.548 at D = 4 and 0.69 for 0.71 at D = 5 (`curved`).
- **It is no limit of long rests.** The solved rate is below it and still falls.
- **h gets better at D = 4 only:** 4.1, 2.0, 1.0 and 0.3 % too long for solutions 3 to 6, but 8.8 to 1.5 % at D = 5. A
  forecast of 1 % from solution 4 on failed. The size A is within 0.3 % at D = 4, partly because two errors cancel, and
  1.9 to 6.1 % too large at D = 5.
- From D = 5.93 up this path lies inside the turning point of the wave and the step is not allowed.
- Tried before on other grounds: [CENTER_FLIP.md](CENTER_FLIP.md) section 6 and [CENTER_COURSE.md](CENTER_COURSE.md)
  section 3 (k = 3), where the rate near the ends does not fit. The distance itself is constant within 0.5 to 2.6 %
  (R210).

## The gaps

Each as one sentence, the most useful first.

1. Given the course F(τ) of the center in a rest, the half periods would follow within about 0.5 %. It is asked for by
   formula 12 at all powers λ_j. (A test with a tilted course and the powers λ₀ and λ₁ is running on wip/i1326-tilt.)
2. Given the wave that the center sends while it reverses, the sizes of both sides of formula 12 would be known to
   better than the 10 to 25 % by which they miss now.
3. Given a closed form of the phase of A(1/F) at F = 3/s, the offset and so the whole ladder for a constant rate would
   be a formula in D.
4. Given a proof that a long rest must end in the exact reversal, and an estimate of the order e^(−h) of what is left
   out, formula 12 would be a theorem about high solutions.
5. Given the second order of a small wave (formula 1 has it, formulas 6 to 12 drop it), the miss of 0.13 on a closed
   curve in the solved field would be explained, or not.
6. Given a meaning of the product Π for a wave that only fades, the half periods above D = 98/17 would follow and not
   only their step. There κ is real and negative, each factor carries tan²(πκ), and the product has no limit (*by
   hand*).
7. Given a reason why no pair of modes passes from decay to growth between D = ∞ and D = 4, the count 2k − 1 would be
   derived.
8. Given the size of the near part at D = ∞, which is measured only, the ladder there would follow as it does here. The
   two conditions have one structure ([REST_LENGTH.md](REST_LENGTH.md) section 1), and no one has carried one into the
   other.

## Found wrong or too strong on the way

- **"Long rests approach F = 3/√(D − 1)"** ([PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md) section 1) holds for a constant
  rate only, and below D = 98/17. The center of the solutions does not know this speed.
- **Formula 10 "read off a numerical solution"** ([PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 3,
  [STORY.md](STORY.md)): it is derived now. That the potentials of several reversals add is still assumed.
- **[FORMULAS.md](FORMULAS.md) U6** gives 2/((D − 2)(D − 1)) for gravity "in the middle of a reversal". That is its
  value where the field's rate is zero. The least value, 1/(D − 2)², comes where the rate is 1/√(D − 1) in size. Both
  follow from formula 4.

## Two routes for the three formulas with the most weight

| formula | first | second |
|---|---|---|
| 1 | symbolically from the double-null equations | Navarro's equation (*exact*); stored solutions 3 and 4, 3×10⁻⁹ to 4×10⁻⁷ |
| 10 | this note: the hypergeometric solutions of formula 7 | the second session: the test field of formula 7 and one Darboux step; both integrated past χ = 0 |
| 12 | this program: formula 3 integrated, formula 10, no code shared but the table of periods | the closed condition of PERIOD_FROM_ENDS.md, another program, within 10⁻⁴ in size and phase; its long-rest statements again with sympy |

## Prior work on formula 1

- **Navarro**[^navarro], read in full: he takes the dilaton and the matter field as the two coordinates, leaves open how
  much of the spacetime they cover, and gets one equation for any potential. Spherical gravity in four dimensions is
  named as an example. He solves the case of a field that runs one way (Vaidya). No self-similar solution.
- **Christodoulou**[^christodoulou]: an autonomous system in ln(r/u) at D = 4 for the shapes of formula 3, in other
  variables. No equation in r and φ.
- **Kol**[^kol]: the exact solution, from a cone in one dimension more. No equation in r and φ.
- **Martín-García and Gundlach**, Phys. Rev. D 68, 024011 (2003): coordinates τ and x adapted to the scaling. No r and φ
  as coordinates in the part that was read; the rest *(unverified)*.
- The search was short: five queries and two papers opened.

## For the table of relations

| thing_a | thing_b | relation | kind | status | valid for | how well |
|---|---|---|---|---|---|---|
| exact reversal | center of steady rate F | Both are one shape E(ln r + c√2 φ) of one ordinary equation, at the speeds c = √(D − 1) and c = 1/F. | equality | checked symbolically | every D > 3 | exact |
| what a small wave passes at a reversal | test field on the same reversal | The two equations are partners under one Darboux step at κ = 3/2. So the passage factor is that of a test field times (κ − 3/2)/(κ + 3/2). | equality | checked symbolically | every D > 3 | exact; the factor was read from numbers before |
| center of constant rate | smoothness on the past light cone at two powers | It cannot hold for two powers, since the center's wave swings. So the center has to change its rate in a rest. | condition | formal | D < 10, F² > 8/(10 − D) | the second power is 10³ to 10⁷ times too large, D 3.2 to 5.5 |
| mean rate of the center | dimension D | For a center at constant distance from the fixed point of the boost it is coth η_m, η* − coth η* = artanh(s/3) − 3w/2. | law | formal | D 3.5 to 5.5 | within 5 % of the solved 2 dA/dh; no limit, the solved rate falls through it |

**To change:** R291 and R292, the passage factor is derived. R269, the wave's equation beside one reversal is derived,
not that for a chain. R098, it has a partner in size for a center at constant distance.

## Reproduce

```sh
S=solver/newmath/core_formulas.py
python3 $S check; python3 $S mutants; python3 $S curved --D=4
python3 $S state DIR                      # DIR as in reversal_core.py
python3 solver/newmath/core_formulas_map.py --check
python3 solver/newmath/core_formulas_plane.py --check   # --mutate=slope exits 1
```

All exit 0. `check --mutate=NAME` exits 1 for each of the fifteen names. `curved --D=5` exits 1: solution 3 is 8.8 % off
and the bar is 6 %. `write` rebuilds the table but for the rows of `state` and `curved`, which take `--write`.

[^navarro]: M. Navarro, *2D dilaton gravity made compact*, gr-qc/9805070 (1998), Eqs. (20) to (26).
[^christodoulou]: D. Christodoulou, Ann. of Math. 140, 607 (1994), Eq. (1.1), Theorem 3.1.
[^kol]: B. Kol, J. High Energy Phys. 10 (2006) 017, arXiv:hep-th/0502033.
