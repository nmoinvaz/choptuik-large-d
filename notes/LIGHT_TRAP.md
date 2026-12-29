# How the echo opens and closes a trap for light, D = 3.4 to 3.8 (#1335)

With the space-time of solution 1 held still at one moment, there is a region near the center where light can circle.
The echo opens and closes that region once in every half echo. These pictures and tables say what that does to real
rays, which fly through the echoing space-time. Everything here is *numerical evidence* on the stored states; nothing is
solved anew. [light_trap.py](../solver/newmath/light_trap.py) computes it and
[light_trap_draw.py](../solver/newmath/light_trap_draw.py) draws it. It adds to [LIGHT_MOVIE.md](LIGHT_MOVIE.md) and
[LIGHT_RAYS.md](LIGHT_RAYS.md), section 3a.

![The trap opening and closing at D = 3.4, 3.5 and 3.8, with the same twelve rays](../solver/newmath/light_trap.svg)

![How far out light still turns back at D = 3.5, held still and echoing](../solver/newmath/light_trap_turn.svg)

![One ray at D = 3.45, 3.475 and 3.5, each time the trap reopens](../solver/newmath/light_trap_drift.svg)

## In short

- The held-still trap closes once per half echo at every D from 3.4 to 3.8, also where rays stay for ever (3.4, 3.45).
- A closed spell does not by itself lose light. At D = 3.45 one ray comes back to the same place at every reopening.
- At D = 3.475 and 3.5 the same start drifts outward and leaves. The drift starts to show around the closing and goes on
  after the trap has reopened.
- The held-still picture understates how far out light is turned back, at every moment the trap is open.

## The trap

The metric has two functions, the stretch of distances a and the clock rate α, in x = r/(−t) and τ = −ln(−t). At a fixed
τ, light with too little energy to pass a wall stays inside it. The wall follows from V = α²/x² − a²: light can circle
at its least value, and slips off at the next greatest. The shaded ring of the movie runs from the wall inward to where
V has the wall's value again.

A half echo is one repeat of the metric. Moments are fractions of it
([light_trap_open.csv](../solver/newmath/light_trap_open.csv), and [light_trap.csv](../solver/newmath/light_trap.csv) at
96 moments):

| D | share of the time open | closes at | opens at | largest 2m/r, low to high |
|---|---|---|---|---|
| 3.4 | 72.8 % | 0.419 | 0.691 | 0.56 to 0.80 |
| 3.45 | 70.4 % | 0.398 | 0.694 | 0.52 to 0.77 |
| 3.475 | 69.2 % | 0.387 | 0.695 | 0.51 to 0.76 |
| 3.5 | 68.0 % | 0.377 | 0.697 | 0.49 to 0.74 |
| 3.55 | 65.5 % | 0.355 | 0.700 | 0.46 to 0.72 |
| 3.6 | 63.0 % | 0.333 | 0.703 | 0.43 to 0.69 |
| 3.8 | 52.6 % | 0.248 | 0.721 | 0.33 to 0.61 |

The trap is closed while gravity is near its weakest.

## How much does "held still" mean?

A ray circling at the held place moves neither out nor in. Start a ray that way at any x, and ask whether it moves
inward at any time in the next half echo. With the metric held still, the largest x that does so is the wall, within 0.1
% at all 444 open moments of the seven D. In the echoing metric the largest x that does is compared with the wall
([light_trap_turn.csv](../solver/newmath/light_trap_turn.csv), column `x_echoing` against `x_wall`; not every smaller x
need turn back).

| D | echoing beyond the wall, trap open: range (median) | closed moments that still turn a ray back | farthest x then |
|---|---|---|---|
| 3.4 | +6 to +127 % (+21 %) | 15 of 26 | 0.092 |
| 3.45 | +6 to +131 % (+22 %) | 15 of 28 | 0.104 |
| 3.475 | +7 to +134 % (+23 %) | 15 of 29 | 0.129 |
| 3.5 | +7 to +137 % (+24 %) | 15 of 30 | 0.150 |
| 3.55 | +8 to +154 % (+24 %) | 16 of 33 | 0.190 |
| 3.6 | +8 to +155 % (+26 %) | 17 of 36 | 0.244 |
| 3.8 | +12 to +166 % (+30 %) | 21 of 46 | 0.403 |

Where the held-still picture misleads:

- **In the closed spell it says nothing is turned back.** At D = 3.5 rays still turn back at its start and its end.
  Only from moment 0.43 to 0.57 does no start at all.
- **In the open spell it puts the edge too close in.** The real flow turns rays back from farther out at every moment,
  most of all shortly before the closing.
- **Turning back is not staying.** It means one inward stretch within a half echo. The next section asks about staying.

The table also has rays that all start at the held place's angle (columns `x_angle_still` and `x_angle_echoing`). Held
still, those do not reach the wall in one half echo, so they do not measure it.

## Does the closed spell lose the ray?

At D = 3.45 one ray circles for ever. Start it, at the same x and y, in the metrics of 3.45, 3.475 and 3.5, where
y = x p_x/L is its outward push per unit of angular momentum. Each time the trap reopens, note x and y
([light_trap_drift.csv](../solver/newmath/light_trap_drift.csv)):

| D | x at the first reopening | at the second | at the third | stays one more half echo |
|---|---|---|---|---|
| 3.45 | 0.054 | 0.054 | 0.054 | from all 10 reopenings |
| 3.475 | 0.060 | 0.085 | 0.520 | from the first only |
| 3.5 | 0.067 | 0.183 | past the light cone | from the first only |

"Stays" means inside x = 0.3 and farther than 0.01 from the center. The shade in the graph marks every start at a
reopening that stays one more half echo, or six more
([light_trap_edge.csv](../solver/newmath/light_trap_edge.csv), a grid of 180 by 160 starts with x from 0.02 to 0.2 and y
from −2 to 0.4). Six more: 309 of those starts at D = 3.45, none at 3.475 or 3.5.

How the ray leaves ([light_trap_drift_path.csv](../solver/newmath/light_trap_drift_path.csv)): its x at D = 3.5 is
farther out than at 3.45 by 0.001 at moment 0.4, by 0.013 at 0.7, by 0.030 at 1.0 and by 0.130 at 1.7. So it is not one
kick in the closed spell.

## Where random rays leave

4000 rays per D start at any moment, x from 0.012 to 0.1, any direction, and are followed for 8 half echoes. Those that
pass within 0.01 of the center are left out. Some stay at least a half echo and then go out through x = 0.12 for the
last time ([light_trap_exit.csv](../solver/newmath/light_trap_exit.csv)):

| D | such rays | share that cross while the trap is closed | share of the time it is closed | median half echoes since the last closing |
|---|---|---|---|---|
| 3.4 | 579 | 24 % | 27 % | 0.41 |
| 3.45 | 480 | 24 % | 30 % | 0.44 |
| 3.475 | 411 | 24 % | 31 % | 0.43 |
| 3.5 | 331 | 23 % | 32 % | 0.45 |
| 3.55 | 192 | 24 % | 34 % | 0.46 |
| 3.6 | 99 | 28 % | 37 % | 0.43 |

At D = 3.8 no ray does. They do not leave more often while the trap is closed. At D = 3.5, 198 of the 331 cross between
moments 0.6 and 0.95 and 12 between 0.2 and 0.45 ([light_trap_rays.csv](../solver/newmath/light_trap_rays.csv)). A ray
takes time to get from the trap to x = 0.12, so this is when it crosses that sphere, not when it was lost.

## Expected before the runs, and what came out

| expected | came out |
|---|---|
| the echoing flow turns rays back from farther out than the wall while the trap deepens | yes |
| and from less far out shortly before it closes | **no**: farther out then too, and by the most |
| some rays are still turned back in the closed spell | yes, at its start and end, not in its middle |
| the differences are tens of percent | the medians yes; the largest exceed 100 % |
| the closed spell does not by itself lose the ray | yes |
| at D = 3.475 the ray drifts and stays a pulse or two, at 3.5 it drifts faster | yes |
| the drift is steady, not a kick in the closed spell | partly: it grows through and after the spell, but not evenly |

## Checks

From the repository root. `DIR` holds the states sampled as in [LIGHT_MOVIE.md](LIGHT_MOVIE.md).

```sh
python3 solver/newmath/light_trap.py trap --bg=DIR
python3 solver/newmath/light_trap.py rays --bg=DIR
python3 solver/newmath/light_trap.py turn --bg=DIR
python3 solver/newmath/light_trap.py drift --bg=DIR
python3 solver/newmath/light_trap_draw.py graphs
python3 solver/newmath/light_trap_draw.py movie --bg=DIR
python3 solver/newmath/light_trap_draw.py --check --bg=DIR
```

| check | largest value | bar |
|---|---|---|
| planted metric: held place, wall and inner edge against its formula | 5.6×10⁻⁸ | 10⁻⁶ |
| planted metric held still: energy kept along rays | 6.3×10⁻⁷ | 10⁻⁶ |
| planted metric held still: rays the wall must hold that leave, or cannot hold that stay | 0 of 243, 0 of 557 | 0 |
| random rays against a second integrator, D = 3.4, 3.5, 3.8, x | 5.7×10⁻⁶ | 10⁻⁴ |
| planted metric held still: turning rays reach the wall, relative miss in x | 6×10⁻⁵ | 10⁻⁴ |
| D = 3.5: the second integrator turns a ray back just inside `x_echoing` and not just outside, 9 moments | 0 disagree | 0 |
| the drifting ray against the second integrator | 9.8×10⁻⁶ | 10⁻⁴ |
| the movie's rays against the second integrator (light cone radius 1) | 1.9×10⁻⁴ | 10⁻³ |
| the movie's shaded ring against the metric at its moments, x | 4.9×10⁻⁵ | 2×10⁻³ |

The second integrator is that of `light_rays_check.py`: Cartesian coordinates and its own interpolation. It reads the
same sampled states.

A second grid in x for the held place and the wall moves them by at most 3.4×10⁻¹⁴, and four times as many moments move
the open share by at most 4.9×10⁻¹². Twice the table and steps give the same exit counts.

Each control exits 1:

| command | control | what it breaks |
|---|---|---|
| `trap` | `--mutate=c` | V without the factor a² |
| `trap` | `--mutate=floor` | the held place is sought only above x = 0.06 |
| `rays` | `--mutate=field` | a term is dropped from the equation of motion |
| `rays` | `--mutate=still` | the rays fly in the metric of one moment |
| `turn` | `--mutate=angle` | rays start at the held place's angle |
| `turn` | `--mutate=still` | the echoing columns are followed in the still metric |
| `drift` | `--mutate=field` | a term is dropped from the equation of motion |
| `drift` | `--mutate=start` | the second integrator starts 1 % away |
| `--check` | `--mutate=point` | one mark of a graph is moved |
| `--check` | `--mutate=shift` | one drawn dot of the movie is moved |
| `--check` | `--mutate=late` | the shaded ring is read a tenth of a half echo late |
