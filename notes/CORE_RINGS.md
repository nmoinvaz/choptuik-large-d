# Light rings of a steady self-similar core, and what reversals leave of them (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D − 2. The core
is the regular continuously self-similar solution whose field at the center has the constant rate κ = √2 dφ/d ln T
([REVERSAL_CORE.md](REVERSAL_CORE.md), whose fields q_u, q_v, y are used here). T_u is the proper time left at the
center when the outgoing radial ray through a point leaves, and x = r/T_u. Code
[core_rings.py](../solver/newmath/core_rings.py), tables `solver/newmath/core_rings_*.csv`. ω is the boost of
[HIDDEN_HORIZON.md](HIDDEN_HORIZON.md), section 3.

**Verdict.**

- **A core that never reverses has infinitely many light rings exactly when κ² > 8/(10 − D)** (*derived*, checked
  symbolically). They come in pairs, one stable and one unstable, and each pair is weaker than the last by a fixed
  factor. Light rays integrated in the core's own metric agree.
- **The light rings of the DSS solutions all lie in the first of these ripples** (*numerical evidence*). The further
  pairs of solutions 2 to 4 are not the core's further ripples. They are swings of light about the first dip
  ([RING_RESONANCES.md](RING_RESONANCES.md)).
- **The last pair ends where the reversal outweighs the first ripple** (*numerical evidence*). One reversal adds a boost
  that hardly depends on the solution, and the time between two reversals takes away its length times the steepest slope
  of √V in the core.

![A core that never reverses has light rings without end; those of the solutions lie in the first ripple](../solver/newmath/core_rings.svg)

## 1. The rings of a steady core (*derived*)

Light does not see a factor in the metric, so its paths are those of ds²/r². In a self-similar solution the scaling
field ξ is a Killing field of ds²/r². As in a static metric, a light ray stays at one place of the scaled picture where

```math
V=-\frac{\xi^2}{r^2}=4\,\lvert a(1-a)\rvert\left(1+\frac{y}{n-1}\right),\qquad a=\frac{q_v-\kappa}{q_v-q_u},
```

has an extremum. A minimum is a stable ring and a maximum an unstable one. V is infinite at the center. For κ > 1 the
core runs out into the static solution, where V goes to (κ² − 1) n/(n − 1), and it does so like r^g with

```math
(\kappa^2-1)\,g^2+n\kappa^2 g+2n\kappa^2=0 .
```

r is taken here at a fixed value of the field. The roots are complex exactly when κ² (8 − n) > 8. Then V ripples without
end: the pairs of rings are spaced by 2π/|Im g| in ln r, and each is weaker than the last by exp(2π Re g/|Im g|). In D
dimensions the condition is

```math
\kappa^2>\frac{8}{10-D},\qquad 3<D<10 .
```

Below this rate the number of rings is finite, not zero: one pair can be left. At D = 3.2 and 0.97 of the critical rate
it sits at x = 0.55 and 96. We found none at 0.97 for D = 4 and 6 (`count`).

| D | κ | pairs found | ripple over the one before | from g | spacing in ln r | from g |
|---|---|---|---|---|---|---|
| 3.2 | 1.3 | 5 | 0.00833 | 0.00833 | 3.2583 | 3.2583 |
| 3.4627 | 1.6 | 5 | 0.01635 | 0.01635 | 3.4276 | 3.4276 |
| 3.4627 | 2.5 | 6 | 0.03638 | 0.03636 | 3.8062 | 3.8066 |
| 4 | 2 | 5 | 0.01176 | 0.01176 | 3.3322 | 3.3322 |

Only ripples up to ln x = 14 and stronger than 10⁻⁹ are counted.

## 2. Light rays in one core (`rays`)

Null geodesics of −f du dv + r² dΩ, integrated from Hamilton's equations without V, at κ = 2 and D = 3.2. The first
minimum of V is at x = 0.41765 and the first maximum at 1.1194. Every ray starts at rest in the scaled picture and is
followed for 12 turns.

| start | what the ray does |
|---|---|
| on the minimum | stays within 6×10⁻⁷ in ln x |
| 1 % inside the maximum | falls in past the minimum, to x = 0.175 |
| 1 % outside the maximum | goes out without returning |
| between them, x = 0.806 | swings between 0.806 and 0.186, two places of equal V (3×10⁻⁶) |
| 2 % outside the minimum | one swing takes 1.2822 turns; the curvature there gives 1.2824 |

## 3. Where the rings of the DSS solutions lie (`place`)

r/T_u along each ring over half a period, against the ripples of the core with the solution's mean rate:

| solution, pair | D | rings: least to largest | mean | first ripple | next ripple from |
|---|---|---|---|---|---|
| 1, last | 3.45 | 0.336 to 0.469; 0.407 to 0.541 | 0.405; 0.473 | 0.307 to 1.143 | 5.69 |
| 2, last | 3.731 | 0.401 to 0.648; 0.463 to 0.715 | 0.543; 0.604 | 0.427 to 1.301 | 4.63 |
| 3, last | 3.85 | 0.402 to 0.768; 0.480 to 0.829 | 0.604; 0.676 | 0.457 to 1.337 | 4.42 |
| 4, last | 3.9 | 0.410 to 0.888; 0.493 to 0.931 | 0.668; 0.739 | 0.470 to 1.352 | 4.35 |
| 2, second | 3.337 | 0.271 to 0.544; 0.260 to 0.533 | 0.381; 0.375 | 0.348 to 1.170 | 5.55 |
| 3, second | 3.45 | 0.256 to 0.572; 0.226 to 0.701 | 0.398; 0.462 | 0.387 to 1.224 | 5.04 |
| 4, second | 3.3 | 0.100 to 0.990 | 0.546 | 0.366 to 1.169 | 5.37 |
| 3, third | 3.22 | 0.128 to 0.560; 0.144 to 0.509 | 0.342; 0.318 | 0.341 to 1.123 | 5.79 |
| 4, third | 3.3 | 0.114 to 0.668; 0.164 to 0.548 | 0.391; 0.342 | 0.366 to 1.169 | 5.37 |

Every mean lies in the first ripple or up to 7 % inside its minimum. No ring goes beyond x = 0.99, and the second ripple
begins at 4.3 to 5.8. So a table that sets pair m of a solution against ripple m + 1 compares
unrelated things for m ≥ 1. We record the numbers, and claim no rule (`ends`, *numerical evidence*):

| solution, pair | ends at D | half period | mean rate | ripple m + 1 at x | its strength |
|---|---|---|---|---|---|
| 1, last | 3.4627 | 1.70 | 3.547 | 0.31 to 1.15 | 0.74 |
| 2, last | 3.7412 | 4.12 | 2.329 | 0.429 to 1.3 | 0.46 |
| 3, last | 3.8704 | 5.89 | 2.156 | 0.46 to 1.34 | 0.37 |
| 4, last | 3.9275 | 7.68 | 2.089 | 0.474 to 1.36 | 0.34 |
| 2, second | 3.3383 | 4.50 | 2.867 | 5.55 to 24.1 | 0.058 |
| 3, second | 3.5052 | 6.64 | 2.449 | 4.92 to 18.5 | 0.029 |
| 4, second | 3.6496 | 8.43 | 2.270 | 4.61 to 16 | 0.016 |
| 2, third | 3.0482 | 4.37 | 4.085 | 273 to 1680 | 0.019 |
| 3, third | 3.2537 | 7.20 | 2.783 | 113 to 506 | 0.0041 |
| 4, third | 3.3869 | 9.27 | 2.507 | 81.4 to 326 | 0.0018 |
| 3, fourth | 3.0188 | 7.39 | 3.604 | 8860 to 52660 | 0.002 |
| 4, fourth | 3.2028 | 9.94 | 2.751 | 2480 to 11340 | 0.0003 |

Strength is the difference of V between maximum and minimum over its value far out.

## 4. Why longer periods keep their last pair to a larger D

In a steady core a curve of fixed x has ω = −h (√V)′, with h the half period and ′ the slope per unit of proper distance
in ds²/r². So ω ≤ 0 somewhere is the same as a rising √V, and there the bound of HIDDEN_HORIZON.md is exact.

For the DSS solutions write ω_least = R − h s, where s is the steepest slope of √V in the core of the mean rate. R is
then what the reversal adds (`slopes`, 75 states):

| D, nearest stored | h, solutions 1 to 4 | ω_least | h s | R |
|---|---|---|---|---|
| 3.5 | 1.71, 4.33, 6.65, 8.89 | 0.106, −0.932, −2.296, −3.517 | 1.945, 3.204, 4.848, 6.249 | 2.051, 2.271, 2.553, 2.732 |
| 3.8 | 1.73, 4.05, 6.03, 8.01 | 0.693, 0.132, −0.489, −1.108 | 0.971, 1.725, 2.453, 3.165 | 1.664, 1.857, 1.964, 2.057 |
| 4 | 1.72, 3.85, 5.66, 7.51 | 0.852, 0.532, 0.135, −0.270 | 0.687, 1.143, 1.603, 2.064 | 1.540, 1.675, 1.738, 1.794 |
| 4.55 | –, 3.33, 4.90, 6.26 | –, 0.965, 0.809, 0.750 | –, 0.371, 0.554, 0.558 | –, 1.336, 1.362, 1.309 |
| 5 | –, 2.94, 4.27, 5.58 | –, 1.040, 0.981, 0.937 | –, 0.113, 0.166, 0.205 | –, 1.154, 1.147, 1.142 |
| 6 | 1.50, 2.45, 3.35, 4.29 | 1.028, 1.013, 0.985, 0.968 | 0.000, 0.002, 0.002, 0.001 | 1.028, 1.015, 0.986, 0.970 |

- R agrees between solutions 2 to 4 to 7 % at D = 4, 1 % at D = 5 and 5 % at D = 6. There it is near
  2 arcoth √(D − 1) = 0.962, the boost of one exact reversal, and solution 5 has 0.961.
- Near the ends R is about 2, and the last pair ends where h s has fallen to about that: 2.12, 1.99, 2.11 and 2.41 for
  solutions 1 to 4, with R = 2.12, 1.93, 1.88 and 1.88.
- So a longer period keeps a weaker ripple. This is a decomposition with one input, the mean rate. R is not derived.

At one D ω_least of solution 4 follows from that of solutions 2 and 3 by a straight line in h, within 0.012 from D = 3.8
to 5, and within 0.07 down to 3.5.

The place of the steepest slope, x = 0.50, 0.61, 0.64 and 0.65 at the ends, is close to where the ring is at the
reversal on the ray that leaves then: 0.50, 0.64, 0.69 and 0.73.

## 4a. Solutions 5 and 6: the climb stops, and the steady core does not say why

The last pairs of solutions 5 and 6 end at D = 3.94036 and 3.93628 ([RING_END_SIXTH.md](RING_END_SIXTH.md)). So the ends
rise from solution 1 to 5 and fall at 6. Two explanations were tested after the forecast was written, and both fail.

- **h s at the end is not near 2.** It is 2.12, 1.99, 2.11 and 2.41 for solutions 1 to 4, and about 2.9 and 3.4 for 5
  and 6 (the mean rate there is that at D = 4, `center_rate.csv`, moved with the slope of solution 4). With 2.41 held,
  the ends of 5 and 6 would lie at D = 4.03 and 4.12.
- **The center does not get too slow for rings.** Between two reversals its rate falls to 2.38, 1.65, 1.52, 1.42, 1.37
  and 1.32 at D = 4 for solutions 1 to 6. All are above the critical 1.155 of section 1. The forecast was 1.17 and 1.12
  for 5 and 6.

`python3 solver/newmath/center_rate.py --check` (`--mutate=norm`, `half`, `slope` exit 1).

The mean rate of `center_rate.csv` is a mean over ln T, T the proper time left at the center, at equal steps of ln T. A
`flow_period track` is sampled in the flow clock s = −ln R at uneven steps, so the mean of its samples (2.3178 for
solution 4 at D = 4) and its mean over s (2.4024) are means over other things; weighted by −d ln T / ds = 2 / (g1 T/R)
the track gives 2.0492, equal to the table's to 3×10⁻⁶
(`python3 solver/newmath/center_mean.py mean TRK 7.50576 --solution=4`, TRK the file `track/s4_4_G1.trk` of the raw
folder `I1335-ringturn-dh170`; `selftest --mutate=clock`, `samples`, `open`, `g1` exit 1).

## 4b. The middle of a rest depends on its share only

Between two reversals the rate F of the center falls, reaches its least value and rises again. In their own time the
curves of the solutions differ. Against the share σ = s/h of the way to the next reversal, with h the half period, those
of solutions 4, 5 and 6 agree in the middle (`solver/newmath/rest_shape.py`, `rest_shape.csv`):

| D | solutions | largest difference of F, σ 0.3 to 0.5 | F at σ = 0.5 |
| --: | :-- | --: | --: |
| 4 | 4, 5, 6 | 0.029 | 1.573, 1.573, 1.568 |
| 4.5 | 4, 5, 6 | 0.051 | 1.524, 1.516, 1.528 |
| 5 | 5, 6, 7 | 0.037 | 1.456, 1.457, 1.467 |
| 6 | 5, 6, 7 | 0.015 | 1.360, 1.351, 1.348 |

- The bar was 0.05, set before D 5 and 6 were read. D 4.5 was read later and misses it by 0.001.
- **Solution 7 is a blind test.** F at σ = 0.3, 0.4, 0.5, 0.6 at D 5 was forecast as 1.724, 1.575, 1.459, 1.372 (±0.008)
  and is 1.716, 1.578, 1.467, 1.379. Its least rate was forecast as 1.311 and is 1.3107, and at D 6 as 1.290 and is
  1.288 (`rest_least.csv`).
- Solution 3 differs by up to 0.1 at D 4 and by 0.06 to 0.09 at D 6.
- From σ = 0.6 on the curves part, and the least rate is the lower the longer the rest.
- F is not a function of itself alone: at the same F the slopes dF/ds of solutions 4 and 6 differ by 50 %. So the
  center does not relax by a law of its own. The length of the whole rest enters from its start.
- The center's distance ρ₀ from the fixed point of the boost ([GROWTH_LOW_D.md](GROWTH_LOW_D.md), section 5) is nearly
  the same multiple of h for every solution: 1.754 to 1.783 at D 4, 2.05 to 2.09 at D 5 (`growth_low_d_path.csv`). On a
  path of constant distance F/√(F² − 1) would be a straight line in time with the slope √n/ρ₀. That was forecast and
  failed: the slope is 10 % short of it for solution 4 at D 4, 6 % for solution 5 and 22 % for solution 5 at D 5
  (`rest_shape.py line`).
- Two further ideas failed. A steady push on the center would make F/√(F² − 1) a straight line of the slope √n h/ρ₀; its
  slope differs from solution to solution. And the boost angle arcoth F grows nearly evenly only for solutions 5 to 7 at
  D 4 to 5 (straight within 0.8 % for σ 0.25 to 0.6), not at D 6 and 7 (up to 3.6 % off; `rest_shape.py line`).
- Why this is so is not derived. At D 4, 1/(F² − 1) is 0.12 + 2.23 σ² for solution 5 within 0.003 for σ 0.25 to 0.5.
  That is a fit.

## 5. Predictions and outcomes

| prediction, written before its run | outcome |
|---|---|
| the minimum is stable, the maximum unstable, rays agree with V | held |
| at the reversal the ring of the last pair lies between minimum and maximum of the mean core | held for solutions 1 to 4 |
| solution 4 follows from 2 and 3 by a straight line in h within 0.06, D = 3.3 to 5 | held from 3.6; **missed** at 3.5 by 0.008 |
| the step per unit of h is the core's slope s within 25 % | **missed**: s is 25 to 36 % larger |
| the rings of the further pairs lie at x = 0.2 to 0.8 | held for the means; single moments reach 0.10 and 0.99 |
| solution 4's last pair ends at D = 3.931 to 3.963, from the strengths of the first ripple | **missed** by 0.004: 3.9275 |

## 6. Checks

| command | a plain run | mutation, exit 1 |
|---|---|---|
| `derive` | V, its value far out, the exponent, the condition (sympy) | `exponent`, `factor` |
| `count` | pairs below and above the critical rate; ratio and spacing | `exponent` |
| `rays` | section 2 | `factor` |
| `rates`, `ends`, `place` | the tables of section 3 | |
| `slopes` | R agrees between solutions within 8 % at D = 4, 5, 6 | `slope` |
| `plot --check` | one dot per ring | `plot --mutate=drop` |

```bash
python3 solver/newmath/core_rings.py derive
python3 solver/newmath/core_rings.py count
python3 solver/newmath/core_rings.py rays
python3 solver/newmath/core_rings.py rates --raw2=../choptuik-large-d-raw2
python3 solver/newmath/core_rings.py ends
python3 solver/newmath/core_rings.py place --raw2=../choptuik-large-d-raw2 --bg=/tmp/hidden
python3 solver/newmath/core_rings.py slopes
python3 solver/newmath/core_rings.py curve
```

**Not done.** R from the exact reversal. Rates that change within a half period, which the core of the mean rate leaves
out. Whether light can ring at the second ripple of a solution with a long enough period: none was found, and none of
the searches looked there on purpose.
