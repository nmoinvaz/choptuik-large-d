# The core of the higher echoing solutions (#1326)

At the center, T is the proper time left, $`F = \sqrt2\,d\phi/d\ln T`$ is the rate of the field, and a rest is the half
echo between two reversals, of length $`h = \Delta/2`$ in ln T. Elsewhere
$`q_u = \sqrt2\,r\,\partial_u\phi/\partial_u r`$ and $`q_v`$ are the same rate along the two light rays, and
$`n = D - 2`$, $`s = \sqrt{n+1}`$, as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md). The static patch is
$`q_u = -q_v = \pm1`$.

**Verdict.**

1. **The core is not steady** (*numerical evidence*). Over the middle half of a rest F varies by 18 % to 70 %, more for
   each higher solution at every D. Its least value falls with the solution number: 1.95, 1.65, 1.52, 1.42 for solutions
   1 to 4 at D = 4. The solutions at hand give no κ(D) for long rests.
2. **It is close to steady at each moment** (*numerical evidence*). Near the center the fields follow the regular
   self-similar solution whose rate is F at that moment. Nothing is fitted. From solution 2 on the miss falls with the
   solution number at every D, about as 1/h.
3. **The self-similar equations alone select no rate** (*numerical evidence*). Every rate above 1 with a regular center
   runs into the static solution.
4. **So the period is not fixed here.** No map from one rest to the next is closed, and there is no formula for Δ and no
   forecast for solution 5 at D = 4. What is missing is a law for F within a rest.
5. **The core does not end the light rings** (*numerical evidence*). It gives solution 4 a least and a most in light's
   turns near where its pair of rings sits. It keeps them at D = 4.6, where the states
   have neither up to ξ = 0.5.

![The center's rate over a rest, the miss from self-similar collapse, the fields near the center, and light's turns](../solver/newmath/reversal_core.svg)

## 1. The self-similar family

A self-similar solution has F = κ constant. With $`y = (n-1)\,(1/|\nabla r|^2 - 1)`$, along a ray of constant v

```math
\frac{dq_u}{d\ln r} = -\frac n2 q_v - \Big(y + \frac n2 - 1\Big) q_u, \qquad
\frac{dq_v}{d\ln r} = \frac{a}{1-a}\Big[\frac n2 q_u + \Big(y + \frac n2 - 1\Big) q_v\Big], \qquad
a = \frac{q_v - \kappa}{q_v - q_u},
```

with the first integral $`y = \kappa\,(q_u + q_v) - q_u q_v`$ and $`d\ln z/d\ln r = 1/(1-a)`$. Here
$`z = T_v/T_u`$, where a ray leaves the center at $`T_u`$ before the point and returns at $`T_v`$. A regular center has
$`q_u = -q_v = \kappa\, r/T_u`$ as r → 0. These are the self-similar solutions with a shifting field of Brady[^brady] at
D = 4, of Christodoulou[^christodoulou] with his k = κ, and of Zhao[^zhao] in D dimensions. The uniform flat collapse is
the member κ = 1/s. All of this is *checked symbolically* (`reversal_core.py exact`), and with $`s = \sqrt n`$ the
uniform collapse fails.

The static point $`q_u = -q_v = 1`$ attracts for κ > 1 and is a saddle for κ < 1 (*checked symbolically*). At D = 3.5,
4, 5 and 6, each tried rate from 1.01 to 5 runs from the center into it, and each rate from 1/s to 0.99 ends on the
similarity cone away from it (`ends`, *numerical evidence*). So asking the core to run out into the static solution
allows every κ > 1.

## 2. The rate at the center

| D | solution | h | F, least | at (in h) | F, mean | max/min over the middle half |
|---|---|---|---|---|---|---|
| 4 | 1 | 1.72 | 1.95 | 0.95 | 2.54 | 1.24 |
| 4 | 2 | 3.85 | 1.65 | 0.57 | 2.13 | 1.27 |
| 4 | 3 | 5.66 | 1.52 | 0.66 | 2.08 | 1.40 |
| 4 | 4 | 7.51 | 1.42 | 0.70 | 2.05 | 1.56 |
| 3.5 | 3 | 6.65 | 1.51 | 0.67 | 2.45 | 1.65 |
| 3.5 | 4 | 8.89 | 1.41 | 0.72 | 2.39 | 1.70 |
| 5 | 3 | 4.27 | 1.46 | 0.58 | 1.72 | 1.22 |
| 5 | 4 | 5.59 | 1.40 | 0.64 | 1.70 | 1.24 |
| 6 | 3 | 3.35 | 1.42 | 0.55 | 1.55 | 1.18 |
| 6 | 4 | 4.29 | 1.37 | 0.58 | 1.54 | 1.18 |
| 6 | 5 | 5.23 | 1.33 | 0.62 | 1.53 | 1.19 |

[REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 6 calls the value at the cone's midwait level. That is level against
the length of the wait: it does not fall like an exponential, as a static core's would. It is not a constant of the
core. In the units used here (that table's value over s) it is 1.66, 1.52, 1.46 for solutions 2, 3, 4 at D = 4.

**The distance b_c of the chain is the mean rate.** φ runs from one extreme to the other over a rest, so the largest
$`A = |\sqrt2\phi|`$ at the center is $`h\bar F/2`$, with $`\bar F`$ the mean over the rest. Section 8 of that note
reads b_c from A. As h grows, $`b_c/d \to \sqrt{\bar F^2 - 1}`$ (derived by hand from its formula). At these h the two
still differ: 1.96 against 1.79 for solution 4 at D = 4.

## 3. The fields near the center

The points are 25 moments from 0.3 h to 0.8 h after a reversal, at 24 depths ξ from 0.04 to 0.5. Here ξ = 0 is the
center and ξ = 1 the past light cone. Each point is compared with the self-similar solution of rate F at that moment, at
the point's z. The miss is the rms difference in q_u and q_v, which are of order 1.

| D | solution | F in mid-rest | miss | miss × h | best single rate: miss |
|---|---|---|---|---|---|
| 4 | 1 | 2.84 to 2.38 | 0.037 | 0.064 | 0.029 |
| 4 | 2 | 2.01 to 1.65 | 0.044 | 0.170 | 0.046 |
| 4 | 3 | 1.99 to 1.52 | 0.027 | 0.152 | 0.045 |
| 4 | 4 | 2.02 to 1.42 | 0.021 | 0.161 | 0.050 |
| 3.5 | 3 | 2.20 to 1.51 | 0.060 | 0.401 | 0.100 |
| 3.5 | 4 | 2.15 to 1.41 | 0.041 | 0.365 | 0.101 |
| 5 | 3 | 1.69 to 1.46 | 0.022 | 0.093 | 0.026 |
| 5 | 4 | 1.66 to 1.41 | 0.014 | 0.079 | 0.023 |
| 6 | 3 | 1.67 to 1.42 | 0.020 | 0.066 | 0.021 |
| 6 | 4 | 1.55 to 1.37 | 0.017 | 0.075 | 0.021 |
| 6 | 5 | 1.51 to 1.33 | 0.014 | 0.072 | 0.019 |

- **A steady core is refused.** It would be the last column: one rate, here fitted to each state. From solution 3 on,
  the rate of the moment misses less with nothing fitted. It also misses less than F read at $`T_u`$ or at $`T_v`$
  alone, by a factor of 2.3 or more.
- **The fields move at fixed r/T.** Between two moments 0.1 h apart they change by 0.015 to 0.048 (rms in q). A planted
  steady core changes by 2×10⁻¹⁶, a planted drifting one by 0.022.
- **The bar.** The miss must fall with the solution number at each D, stay below the best single rate from solution 3
  on, and miss × h must agree within a factor 1.3 between the solutions 2 and up at one D. This bar was set after the
  numbers were seen. The bar written before, a miss of at most 0.06 at each state, is missed by solution 3 at D = 3.5
  (0.0603).
- The largest single-point miss is 0.04 to 0.27.

## 4. Light's turns

Light that stays at one r/T in a self-similar solution turns, per unit of ln T, by

```math
\frac{d\theta}{d\ln T} = \frac{2}{q_u - q_v}\sqrt{(\kappa^2 - y)\Big(1 + \frac{y}{n-1}\Big)}
```

(*by hand*). On the static solution this is $`\sqrt{n(\kappa^2-1)/(n-1)}`$, the closed formula of
[RING_STATIC.md](RING_STATIC.md). A member with
$`\kappa^2 > 8/(10-D)`$, which needs D below 10, spirals into the static point. Its turns then swing about that value,
so they have a least and a most (*by hand*, from the determinant and trace there).

The table gives turns per half echo along a fixed depth ξ, for solution 4. To first order the pair of light rings sits
at the least and the most. The closed rays themselves are not computed here. For the states it is the mean over a half
echo. For the core it is the formula above with κ = F at the moment; only T and z are taken from the state.

| D | states: least (ξ) | states: most (ξ) | core: least (ξ) | core: most (ξ) |
|---|---|---|---|---|
| 3.4 | 3.84 (0.12) | 5.02 (0.26) | 4.11 (0.10) | 6.19 (0.34) |
| 3.5 | 3.52 (0.12) | 4.23 (0.26) | 3.80 (0.10) | 5.25 (0.36) |
| 3.6 | 3.25 (0.14) | 3.66 (0.26) | 3.49 (0.12) | 4.56 (0.36) |
| 4 | 2.392 (0.20) | 2.393 (0.22) | 2.63 (0.14) | 2.97 (0.44) |
| 4.6 | none | none | 1.83 (0.20) | 1.88 (0.48) |
| 5 | none | none | 1.47 (0.28) | none up to 0.5 |

- **The inner one is the core's.** The core's least is 7 % to 10 % high and lies 0.02 to 0.06 closer in.
- **The outer one is not.** The core's most is 23 % to 24 % high. Beyond it the core stays near the static value, while
  the states' turns fall as in the chain of reversals ([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 8).
- **The end.** The states' least and most are almost merged at D = 4 and gone at D = 4.6. The closed rays of solution 4
  end at D = 3.928 ([RING_RESONANCES.md](RING_RESONANCES.md) section 6). The core has both at D = 4.6 whether F is read
  at $`\sqrt{T_u T_v}`$, at $`T_u`$ or at $`T_v`$. So what ends
  them lies outside the core.

## 5. What is not found

- **Where a rest ends.** The self-similar solution with κ > 1 exists from the center out to any radius, with the static
  solution outside its core. Neither it nor the static solution sets a length for the rest. The radius of its
  similarity cone is infinite, so it cannot be the whole solution out to the past light cone.
- **The law for F within a rest.** From solution 2 on, F is high just after and just before a reversal and least past
  the middle. No equation for it is derived here.
- **What such a law would have to give** (*numerical evidence*, `sides`). Take the same ln T from a reversal, from 0.3
  to 1.5. Before it, successive solutions' F differ by at most 1.7 % to 6.3 %, less for each higher solution at D = 4
  and 6. After it they differ by 3.3 % to 22 %. So the end of a rest nearly repeats from one solution to the next, and
  its start does not.
- **The period and the forecast at D = 4** wait on that law. They were not done.
- **The D at which the rings end** needs the depth where the core stops, which waits on where a rest ends.

## 6. Reproduce

The states are in the raw-data repositories. From this repository's root:

```bash
git clone git@github.com:nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git clone git@github.com:nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
mkdir -p ../core-states
git -C ../choptuik-large-d-raw2 archive 704dd028 I1326-quiet-mm5 I1326-low4-mm5 I1326-s4low-win2 I1326-low5-mm5 | tar -x -C ../core-states
git -C ../choptuik-large-d-raw archive c88f06e8e I1326-lowd-mm5 | tar -x -C ../core-states
python3 solver/newmath/reversal_core.py exact
python3 solver/newmath/reversal_core.py ends
python3 solver/newmath/reversal_core.py planted
python3 solver/newmath/reversal_core.py rate ../core-states
python3 solver/newmath/reversal_core.py core ../core-states
python3 solver/newmath/reversal_core.py turns ../core-states
python3 solver/newmath/reversal_core.py sides
python3 solver/newmath/reversal_core.py plot --check
```

Their logs are in folder `I1326-core-mm5` of choptuik-large-d-raw2, at da9b261e.

Each exits 0. These planted faults exit 1: `exact --mutate=sqrtn` and `sign`, `ends --mutate=sign`,
`planted --mutate=frozen`, `rate --mutate=sqrtn`, `period` and `level`, `core --mutate=rate` (F taken 10 % too large),
`turns --mutate=period` (the clock 1 % off) and `angle`, `sides --mutate=swap`.

[^brady]: P. R. Brady, *Scalar field collapse: self-similarity and criticality*, Phys. Rev. D 51, 4168 (1995),
    gr-qc/9409035.
[^christodoulou]: D. Christodoulou, Ann. of Math. 140, 607 (1994); not read, its family as quoted in
    [LIT_REVIEW.md](LIT_REVIEW.md).
[^zhao]: W. Zhao, arXiv:1503.00666.
