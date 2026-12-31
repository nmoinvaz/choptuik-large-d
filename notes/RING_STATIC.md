# Light in the static and reversal solutions, and its turns against the wait (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Rays
are those of [RING_RESONANCES.md](RING_RESONANCES.md); the wait and the reversal formula are those of
[reversal.py](../solver/newmath/reversal.py). Code
[ring_static.py](../solver/newmath/ring_static.py), tables `solver/newmath/ring_static*.csv`.

## Verdict (*numerical evidence*; section 2 *checked symbolically* and by hand)

- **In the static solution light circles at every radius**, neutrally, at one angular speed. A ray that spirals instead
  can have any number of turns per unit of ln r. The static solution chooses neither, and it makes no ring.
- **The reversal solution has no ring either.** A ray goes through its flip as it goes through its wait, and none
  returns to itself. Rings come from where a solution departs from both.
- **The proposed formula holds: turns = rate × wait + constant.** At D = 3.4 the stable ray has
  0.558 × wait + 1.017 turns per half echo, within 0.046 turns over solutions 1 to 4. Solution 1, which has no wait, has
  1.049.
- **The rate is read from the states, not from either exact solution.** It is 0.87, 0.66, 0.56 and 0.45 at D = 3.2, 3.3,
  3.4 and 3.6.
- **The number of ring pairs does not yet follow from the wait alone.** Pairs count the libration number n
  ([RING_RESONANCES.md](RING_RESONANCES.md)), which grows with the wait less evenly than the turns do.

## 1. Light is a geodesic of a two-dimensional metric

Write the metric of a spherical solution as r² (h + dΩ²), with h two-dimensional. A null geodesic of it projects to a
timelike geodesic of h, and the angle it turns through on the sphere is the proper length of that geodesic. So the turns
of a closed ray are its length in h divided by 2π.

With a = ρ/μ, τ = μθ and x as for the rays, h = (a/x)² [−dτ² + (dx − x dτ)²]. Its Gaussian curvature is

```math
K = \frac{x^{2}\left[(D_\tau+1)D_\tau - \partial_x^{2}\right]\ln a - 1}{a^{2}}, \qquad D_\tau = \partial_\tau + x\,\partial_x ,
```

and a neighbor of a ray obeys J″ = K J along the angle. The trace of this equation over a closed ray equals the trace of
the ray's return map. It does so to 1.1×10⁻⁷ on all 18 rays of `ring_static.csv`.

## 2. The static solution and the reversal solution

**Static.** A ray either circles at one radius, at 1/√(n − 1) radians per unit of the static time, or spirals. With
speed v in the static frame it turns √n √(1 − v²)/(2π √(n − 1) |v|) times per unit of ln r, n = D − 2.

In the rays' coordinates the static solution is a² = C x²/(1 − x²), with C = (k² − n)/(n − 1) and k the lapse against
the time τ = −ln(−t) (`ring_static.py derive`). Then h is flat. Every x is a closed ray, turning at √C radians per unit
of τ, and the trace of its return map is 2. C is free: a patch of static solution inside a longer solution takes it from
what surrounds it.

**Reversal.** `reversal.py exact` gives the metric as r² [(dθ² − dχ²)/(n − 1) + dΩ²], r^n = cosh χ e^{sθ}. Here h is
flat everywhere, wait and flip alike. A ray is a straight line θ = vχ with |v| ≤ 1 and turns by √(1 − v²)/√(n − 1) per
unit of χ. Per unit of ln r that is

```math
\frac{1}{2\pi}\,\frac{n\sqrt{1-v^{2}}}{\sqrt{n-1}\,\lvert \tanh\chi + s v\rvert}\quad\text{turns},
```

with |sv − 1| in the denominator in the wait before the flip and |sv + 1| in the wait after it. A ray with |v| < 1/s
turns around in r during the flip. The symmetry of this solution is the shift of θ, which is spacelike, while χ only
increases along a ray. So no ray returns to itself.

## 3. The states

Along the rays of solutions 1 to 4 the curvature K is between −0.96 and +0.16, so the rays do not run in either exact
solution. The static rate √C = a√(1 − x²)/x is not constant along a ray: it runs from 5.5 to 7.1 for solution 1 and from
13.5 to 29.1 for solution 4 at D = 3.4 (stable rays).

A closed ray stays at fixed x, and each half echo takes its radius down by the factor e^{−Δ/2}, as it does every radius.
So its turns per unit of ln r are its turns per half echo over Δ/2.

| D = 3.4, stable ray | solution 1 | solution 2 | solution 3 | solution 4 |
|---|---|---|---|---|
| x | 0.303 | 0.201 | 0.160 | 0.125 |
| turns per half echo | 1.049 | 2.182 | 3.516 | 4.914 |
| half echo Δ/2 in ln r, on the cone | 1.677 | 4.452 | 6.873 | 9.228 |
| wait on the cone | 0 | 2.133 | 4.564 | 6.921 |
| turns per unit of ln r | 0.626 | 0.490 | 0.512 | 0.533 |

Δ/2 less the wait is 2.31 to 2.32 for solutions 2 to 4: the flip takes the same span of ln r in each. The rays' own time
τ runs only 2πμ in a half echo (1.534 for solutions 3 and 4, the reversal formula's time ln((s+1)/(s−1)) = 1.535 with
s = √(D−1)). That is a property of the coordinate, not of the radius.

## 4. Turns against the wait

`ring_static.py turns` fits turns = rate × wait + constant at each D. Turns of solutions 1 to 3 are the stored ones of
`ring_map_branches.csv`; those of solution 4 are computed here.

| D | ray | rate | constant | largest miss, turns | solutions |
|---|---|---|---|---|---|
| 3.2 | stable | 0.869 | 1.351 | 0.061 | 1 to 3 |
| 3.2 | unstable | 0.961 | 1.803 | 0.222 | 1 to 3 |
| 3.3 | stable | 0.656 | 1.168 | 0.003 | 1 to 3 |
| 3.3 | unstable | 0.731 | 1.350 | 0.121 | 1 to 3 |
| 3.4 | stable | 0.558 | 1.017 | 0.046 | 1 to 4 |
| 3.4 | unstable | 0.594 | 1.113 | 0.068 | 1 to 4 |
| 3.6 | stable | 0.448 | 0.780 | 0.023 | 2 to 4 |
| 3.6 | unstable | 0.458 | 0.826 | 0.015 | 2 to 4 |

The libration count of the averaged ring grows by 0.43 and then 0.30 per unit of wait at D = 3.2, and by 0.39 and then
0.28 at D = 3.3.

## 5. Forecasts

Pushed before any state was read for them.

| forecast | outcome |
|---|---|
| every x of a static patch is a closed ray, trace 2, rate free | held (`derive`); the forecast gave the rate per unit of ln r, it is per unit of τ |
| the static rate along a ray is not constant to 10 % | held |
| the slopes from one solution to the next agree within 25 % and not within 5 % | five of eight rows; one is above 25 %, two are below 5 % |
| solution 4 at D 3.6: stable ray 3.59 turns, unstable 3.67 | 3.656 (+1.8 %) and 3.765 (+2.6 %) |
| solution 4 at D 3.4: stable ray 4.90 turns | 4.914 (+0.3 %) |
| pairs do not follow from the turns; librations come from the flips and the departures | not decided; the exact flip gives no libration |

For a later test: solution 5 at D = 3.4 should have about 6.2 turns on its stable ray. This takes its wait from the
step of solutions 3 to 4, 2.36 longer, as no state of it is stored there.

## 6. What is not settled

- Why the rate has the value it has. Neither exact solution gives it.
- How the turns of one ray divide between wait and flip. That needs the radius along the ray, and so the conformal
  factor, which the rays' samples do not hold.
- Which part of a solution bends the rays. The curvature along them is not small, and no formula for it is known here.
- Solution 4 has no state below D = 3.35, and solution 2 none between D 3.1975 and 3.2975, so no ray is computed there.
- One integrator and one interpolation of the states in D.

## 7. Commands

From the repository root. `BG`, `BG4` are the samples of solutions 1 to 3 and of solution 4 of
[RING_RESONANCES.md](RING_RESONANCES.md) section 11, `BG4` with the states of `I1326-s4low-win2`;
`S=solver/newmath/ring_static.py`.

| command | writes | exit |
|---|---|---|
| `python3 $S derive` | | 0; `--mutate=static`, `curvature` each 1 |
| `python3 $S rings --bg=BG --bg4=BG4 --out=solver/newmath/ring_static.csv` | ring_static.csv | 0; `--mutate=curvature` 1 |
| `python3 $S turns --rings=solver/newmath/ring_static.csv --reversal=solver/newmath/reversal.csv --out=solver/newmath/ring_static_turns.csv` | ring_static_turns.csv | 0; `--mutate=shift` 1 |
