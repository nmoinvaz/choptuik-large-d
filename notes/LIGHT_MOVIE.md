# Moving pictures of light near the middle of solution 1 around D = 3.5 (#1335)

Can light keep circling there? These pictures follow rays of light on the stored states of solution 1. They add
pictures to [LIGHT_RAYS.md](LIGHT_RAYS.md), section 3a, and solve nothing anew. Everything here is *numerical evidence*.
[light_movie.py](../solver/newmath/light_movie.py) draws it.

![Twelve rays at D = 3.5, as the solution is and with the echo averaged out](../solver/newmath/light_movie_35.svg)

![The same twelve rays at D = 3.4, 3.5 and 3.8](../solver/newmath/light_movie_three.svg)

![Of 2000 rays, how many are still inside after 1 to 5 half echoes](../solver/newmath/light_stay.svg)

## What the pictures show

Each is the flat slice through the center in the shrinking coordinates x = r/(−t). The outer circle is the light cone
x = 1, and a ray that crosses it does not come back. The drawn distance from the center goes as √x. Time runs in half
echoes: the metric repeats after half of the echo period Δ.

**D = 3.5, the first movie.** Twelve rays start at one point of the averaged ring, within 2.5° of its direction.

| panel | rays gone | turns made |
|---|---|---|
| as the solution is | all twelve, between 1.83 and 2.02 half echoes | 1.5 to 1.7 |
| echo averaged out | none in the 6 half echoes shown | 5.8 |

With the echo no ray makes two turns before it leaves.

**Three dimensions, the second movie.** The same twelve rays, started on the closed ray of D = 3.4, with the echo.

| D | rays gone | turns made |
|---|---|---|
| 3.4 | none in 6 half echoes | 6.3 |
| 3.5 | all, at 1.61 to 1.64 half echoes | 1.4 |
| 3.8 | all, at 1.01 to 1.02 half echoes | 0.6 |

At D = 3.5 the rays are not nearly held: they stay only 0.6 half echoes longer than at D = 3.8. The result also
depends on the moment of the echo at which they start. All here start at τ = 0, where the closed ray of D = 3.4 was
found.

**2000 rays, the still picture.** They start as in `light_rays_check.py caught`: x from 0.005 to 0.6, any direction,
any moment of the echo. [light_movie_counts.csv](../solver/newmath/light_movie_counts.csv) goes to 20 half echoes. With
the echo, rays are left after 20 half echoes at D = 3.4 and 3.45 and none from D = 3.475 up.

## "Averaged out" depends on what is averaged

The metric has two functions: the stretch of distances a and the clock rate α. Their ratio c = α/a is the speed of
light. Holding each at a mean over one echo can be done in more than one way, and the answers differ. In both ways
below the slope of α is the slope of the averaged α itself
([light_movie_rings.csv](../solver/newmath/light_movie_rings.csv)). x of the stable closed ray:

| D | a and c averaged | a and α averaged |
|---|---|---|
| 3.4 | 0.0508 | 0.0572 |
| 3.45 | 0.0608 | 0.0698 |
| 3.475 | 0.0667 | 0.0786 |
| 3.5 | 0.0740 | none |
| 3.55, 3.6, 3.8 | none | none |

- The pictures average a and c. That is the one of the two that keeps a ring at D = 3.5.
- So the ring "only on average" at D = 3.5 depends on this choice. With α averaged there is none.
- Neither keeps a ring at D = 3.55 or 3.6. The 2000 rays agree: none is left after 20 half echoes there.

A third recipe gives rings up to D = 3.6. It averages a and c but keeps taking the slope of c from the field equation
x c′ = (n − 1) c (a² − 1), which the averages do not satisfy. The slope is then not that of the averaged α, and the
flow is not that of light in any metric. Its closed point is not a stable ring: nearby rays spiral slowly outward, at
0.018 to 0.037 per unit of τ from D = 3.4 to 3.6 (rows `formula_slope` of the same table).

## Checks

From the repository root. `DIR` holds the states of `hp/data/lowD_states` sampled with 240 or 400 nodes, under the
names `light_movie.py` lists:

```sh
python3 solver/newmath/light_rays.py sample hp/data/lowD_states/lift1231_D3.5000_M192.npz --out=DIR --Nq=240 --refine=20
python3 solver/newmath/light_movie.py rings --bg=DIR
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
