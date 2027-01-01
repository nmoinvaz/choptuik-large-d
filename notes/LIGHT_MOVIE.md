# Moving pictures of light near the middle of solutions 1 and 2 (#1335)

Can light keep circling there? These pictures follow rays of light on the stored states of solution 1. They add
pictures to [LIGHT_RAYS.md](LIGHT_RAYS.md), section 3a, and solve nothing anew. Everything here is *numerical evidence*.
[light_movie.py](../solver/newmath/light_movie.py) draws it.

![The same twelve rays at D = 3.4, 3.5 and 3.8](../solver/newmath/light_movie_three.svg)

![Twelve rays at D = 3.5, as the solution is and with the echo averaged out](../solver/newmath/light_movie_35.svg)

![Of 2000 rays, how many are still inside after 1 to 5 half echoes](../solver/newmath/light_stay.svg)

[LIGHT_TRAP.md](LIGHT_TRAP.md) adds where light could circle at each moment of the echo.

## What the pictures show

Each is the flat slice through the center in the shrinking coordinates x = r/(−t). The outer circle is the light cone
x = 1, and a ray that crosses it does not come back. The drawn distance from the center goes as √x. Time runs in half
echoes: the metric repeats after half of the echo period Δ.

**Three dimensions, the first movie.** Twelve rays, started on the closed ray of D = 3.4, with the echo.
Nothing is averaged.

| D | rays gone | turns made |
|---|---|---|
| 3.4 | none in 6 half echoes | 6.3 |
| 3.5 | all, at 1.61 to 1.64 half echoes | 1.4 |
| 3.8 | all, at 1.01 to 1.02 half echoes | 0.65 |

At D = 3.5 the rays are not nearly held: they stay only 0.6 half echoes longer than at D = 3.8. The result also
depends on the moment of the echo at which they start. All here start at τ = 0, where the closed ray of D = 3.4 was
found.

**D = 3.5, the second movie.** Twelve rays start at one point of an averaged ring, within 2.5° of its direction.
The average is one of the seven below.

| panel | rays gone | turns made |
|---|---|---|
| as the solution is | all twelve, between 1.83 and 2.02 half echoes | 1.5 to 1.7 |
| echo averaged out | none in the 6 half echoes shown | 5.8 |

With the echo no ray makes two turns before it leaves.

**2000 rays, the still picture.** They start as in `light_rays_check.py caught`: x from 0.005 to 0.6, any direction,
any moment of the echo. [light_movie_counts.csv](../solver/newmath/light_movie_counts.csv) goes to 20 half echoes. With
the echo, rays are left after 20 half echoes at D = 3.4 and 3.45 and none from D = 3.475 up.

## Where the ring of solution 2 ends

![The same twelve rays on solution 2 at D = 3.73, 3.93 and 4.53](../solver/newmath/light_movie_second.svg)

Solution 2 has a closed ray at D = 3.73125, at ξ = 0.286. The search over its states found none at D = 3.93125 or
4.53125, and D = 3.73125 is the last of its D with one. Twelve rays start on that ray, within 0.3° of its direction,
and run on all three states. The search, not the movie, says where the ring ends: rays lost at another D could also
have missed a ring that moved.
[light_movie_second.py](../solver/newmath/light_movie_second.py) draws it.

| D | rays gone | turns made |
|---|---|---|
| 3.73125 | none in 6 half echoes | 9.2 |
| 3.93125 | all, at 1.37 to 1.39 half echoes | 1.7 to 1.8 |
| 4.53125 | all, at 1.00 to 1.01 half echoes | 0.9 |

The bundle is narrower than in the movies of solution 1, because this ring holds fewer directions. Of 12 rays on
D = 3.73125 itself
([light_movie_second_spread.csv](../solver/newmath/light_movie_second_spread.csv)):

| spread of directions | inside after 6 half echoes | after 20 | after 40 |
|---|---|---|---|
| ±0.1° | 12 | 12 | 12 |
| ±0.3° (the movie) | 12 | 12 | 12 |
| ±0.5° | 12 | 9 | 8 |
| ±1° | 10 | 6 | 5 |
| ±2.5° (solution 1) | 4 | 2 | 2 |

The distance here is the coordinate ξ of the stored states, not x = r/(−t). Turns and whether there is a ray that closes
do not depend on the coordinate; the place does. So the two solutions' rings cannot be compared in size.

## "Averaged out" depends on what is averaged

Whether a ring is left at D = 3.5 depends on the average. The average that follows from the ray equations has none.

The metric has two functions: the stretch of distances a and the clock rate α. Their ratio c = α/a is the speed of
light. Holding the metric at a mean over one echo can be done in more than one way. A ring of a metric that does not
change is a minimum of α²/x² − a². With y = x p_x/L a ray has the energy y + (c/x) √(y² + a²) per unit of
its angular momentum, and first-order averaging of the ray equations averages that energy at fixed x and y. x of the
stable closed ray ([light_movie_averages.csv](../solver/newmath/light_movie_averages.csv)); at D = 3.8 no way has one:

| what is averaged | 3.4 | 3.45 | 3.475 | 3.5 | 3.55 | 3.6 |
|---|---|---|---|---|---|---|
| the ray energy | 0.0554 | 0.0670 | 0.0744 | none | none | none |
| a and c (the pictures) | 0.0508 | 0.0608 | 0.0667 | 0.0740 | none | none |
| a and α | 0.0572 | 0.0698 | 0.0786 | none | none | none |
| a² and c | 0.0509 | 0.0607 | 0.0664 | 0.0733 | none | none |
| a² and c² | 0.0558 | none | none | none | none | none |
| a² and α² | none | none | none | none | none | none |
| ln a and ln α | 0.0487 | 0.0568 | 0.0611 | 0.0657 | 0.0759 | 0.0882 |

No average is a good approximation here. At D = 3.5 the metric repeats every 1.71 units of τ, and one turn of the light
on the ring of the pictures takes 1.78. The echo is as quick as the light, so it cannot be averaged away. With the echo,
no ray of the 2000 is left after 20 half echoes at D = 3.55 or 3.6, where one average still keeps a ring.

The pictures average a and c. So the ring "only on average" at D = 3.5 belongs to that choice.

Another recipe also gives rings up to D = 3.6. It averages a and c but keeps taking the slope of c from the field
equation x c′ = (n − 1) c (a² − 1), which the averages do not satisfy. The slope is then not that of the averaged α,
and the flow is not that of light in any metric. Its closed point is not a stable ring: nearby rays spiral slowly
outward, at 0.018 to 0.037 per unit of τ from D = 3.4 to 3.6 (rows `formula_slope` of
[light_movie_rings.csv](../solver/newmath/light_movie_rings.csv)).

## Checks

From the repository root. `DIR` holds the states of `hp/data/lowD_states` sampled with 240 or 400 nodes, under the
names `light_movie.py` lists:

```sh
python3 solver/newmath/light_rays.py sample hp/data/lowD_states/lift1231_D3.5000_M192.npz --out=DIR --Nq=240 --refine=20
python3 solver/newmath/light_movie.py rings --bg=DIR
python3 solver/newmath/light_movie.py averages --bg=DIR
python3 solver/newmath/light_movie.py counts --bg=DIR
python3 solver/newmath/light_movie.py draw --bg=DIR
python3 solver/newmath/light_movie.py --check --bg=DIR
```

`--check` reads the drawn positions back from the two movies and compares them with a second integrator
(`light_rays_check.py`: Cartesian coordinates, its own interpolation). It passes at these values.

| check | largest value | bar |
|---|---|---|
| drawn frames against the second integrator (light cone radius 1) | 1.9×10⁻⁴ | 10⁻³ |
| halfway between frames, where the movie interpolates | 7.1×10⁻⁴ | 10⁻³ |
| rays that leave in one and not the other | 0 | 0 |
| 2000-ray counts recomputed at D = 3.4, 3.5, 3.6 | equal | equal |
| 200 of those rays by the first integrator: inside or out | 0 differ | 0 |

The last row leaves out the rays that pass within x = 0.01 of the center (53 to 57 of 200). The first program turns
them back there instead of taking them through, which changes when they reach the cone.

The three controls each exit 1: `--mutate=shift` moves one drawn frame, `--mutate=echo` holds the averaged panel to
the rays with the echo, and `--mutate=count` recounts D = 3.4 on the D = 3.45 state.

`averages` checks itself before it writes its table. The planted case has a ring at x = 0.07 by construction.

| check of `averages` | largest value | bar |
|---|---|---|
| planted ring, the six averages of the metric: x | 1.1×10⁻¹⁵ | 10⁻⁸ |
| planted ring, the ray energy: x, y and angle turned per unit of τ | 8.1×10⁻⁹ | 10⁻⁶ |
| rows a and c, a and α against the closed rays of the ray equations: x | 4.1×10⁻⁷ | 2×10⁻⁶ |
| ray energy with the echo removed first against row a and c: x | 2.2×10⁻¹⁵ | 10⁻⁹ |

Its two controls each exit 1: `--mutate=apart` averages c and √(y² + a²) separately, and `--mutate=slope` takes the
slope of c from the field equation.

### The movie of solution 2

The states come from the ring search for solution 2, raw folder `I1335-ringsup-dh610`. `DIR` holds their samples and
the closed rays found on them:

```sh
python3 solver/newmath/light_rays_higher.py sample D3.731250000000008.rts D3.9312500000000083.rts \
    D4.531250000000008.rts --out=DIR --Nq=160
python3 solver/newmath/light_rays_higher.py rings DIR/*.npz --out=DIR/rings.csv
python3 solver/newmath/light_rays_check.py rings DIR/rings.csv DIR/D3.731250000000008_nq160.npz
python3 solver/newmath/light_movie_second.py spread --bg=DIR
python3 solver/newmath/light_movie_second.py draw --bg=DIR
python3 solver/newmath/light_movie_second.py --check --bg=DIR
```

The second program follows both closed rays of D = 3.73125 once round and finds them closed within its bar of 10⁻³.
Here each dot is stored as a distance and an angle, so between two frames it moves along an arc.

| check | largest value | bar |
|---|---|---|
| drawn frames against the second integrator (light cone radius 1) | 9.2×10⁻⁴ | 10⁻³ |
| halfway between frames | 9.5×10⁻⁴ | 10⁻³ |
| trails against the drawn frames | 3.8×10⁻⁴ | 10⁻³ |
| rays that leave in one and not the other | 0 | 0 |

The two controls each exit 1: `--mutate=shift` moves one drawn frame, and `--mutate=state` follows the D = 3.73125 panel
on the D = 3.93125 state.

## The two rings of solution 2 that belong together

![Two light rings of solution 2 at D 3.53 and 3.73, none at 3.83, and their distances from the center against D](../solver/newmath/light_movie_pair.svg)

The picture of solution 2 above shows one ring, the stable one at D 3.73125. It has a partner. The picture here follows
one ray on each ring ([light_movie_pair.csv](../solver/newmath/light_movie_pair.csv)). Each comes back to its start
after half a period, with its own number of turns. *Numerical evidence.*

| D | ring | distance from the center, in xi | turns per half period | trace |
|---|---|---|---|---|
| 3.53125 | inner | 0.178 to 0.342 | 1.84885 | −5.6 |
| 3.53125 | outer | 0.370 to 0.443 | 1.95969 | 64.7 |
| 3.73125 | inner | 0.285 to 0.348 | 1.52549 | −1.4 |
| 3.73125 | outer | 0.324 to 0.381 | 1.52639 | 7.1 |

The rings approach each other as D rises and merge at D 3.7412 ([RING_END.md](RING_END.md)). At D 3.83125 the search
finds none, and rays started where the two rings sat at D 3.73925 cross the light cone after 1.57 half periods.

Solution 1 has such a pair too ([light_movie_pair_one.csv](../solver/newmath/light_movie_pair_one.csv)). Its rings merge
at D 3.4627, and at D 3.5 two rays from the places of the rings at D 3.46221 cross the light cone after 2.3 half
periods.

![Two light rings of solution 1 at D 3.30 and 3.46, none at 3.50, and their distances from the center against D](../solver/newmath/light_movie_pair_one.svg)

| D | ring | turns per half period |
|---|---|---|
| 3.3 | inner | 1.16598 |
| 3.3 | outer | 1.28413 |
| 3.45986 | inner | 0.98642 |
| 3.45986 | outer | 0.98659 |

`python3 solver/newmath/light_movie_pair.py --check` passes for solution 1, and with `--solution=2` for solution 2. With
`--mutate=swap` (the two rings exchanged) and `--mutate=open` (a ray that misses its start by 10⁻³) it exits 1.

## The ring in its true size, and the wave it holds

`light_ring_size.py` follows the area radius r along the two rings of Choptuik's solution at D = 3.3
(`light_ring_size.csv`). In half a period both rings return to their ξ, and ln r falls by 1.6336063, which is Δ/2
(1.6336063). The ray is thus back at the same place of a solution that is 5.12 times smaller. Two tests can fail: the
fall of ln r (`--mutate=sign`) and the turns of the ray from the metric, which see the moment of the start
(`--mutate=phase`).

`light_and_waves.py` carries the leading test wave of ring_waves.py into the same coordinate
(`light_and_waves_profile.csv`). For ℓ = 16 at D = 3.3 the wave is highest at ξ = 0.26, on the stable ring, and grows
2.79 times in half a period. At D = 3.5 it reaches the light cone and grows 1.08 times. At D = 3.625 it is highest at
0.70 and keeps 0.15 of its size. The figures `ring.svg` and `wave.svg` of paper/light are drawn from the two files.

`light_ring_size.py ray` follows the ray with the most turns at D = 4 from light cone to light cone
(`light_ray_four.csv`): 1.368 turns against the stored 1.370, closest to the center at ξ = 0.358.

`threshold_copies.py` runs Choptuik's solution at D = 4 and two copies with a bump of 10⁻⁵ forward
(`threshold_copies.csv`). The copies leave it in opposite directions, and their distance from a run without a bump grows
92 times in half a period, against 100.2 from the critical exponent: the rate is met within 2 %. Measured from the
stored solution instead, the program's own error, 6×10⁻⁵ after a quarter of a period, hides the start of the growth. The
file also has the field at the center, which for three quarters of a period stays within 0.3 % of its peak from that of
solution 1 in both copies. The figures of paper/light use both files, and Fig. 3 of paper/family the copies.
