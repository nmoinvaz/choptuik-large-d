# Moving pictures of light near the middle of solution 1 around D = 3.5 (#1335)

## Verdict

Done, with the round of changes: two movies, the still picture, the tables, the checks and the note. Whether a ring is
left at D = 3.5 depends on the average. The first-order average of the ray equations has none; three of seven ways keep
one. The echo repeats every 1.71 units of tau and a turn of the light takes 1.78, so no average is a good
approximation. With the echo the rays at D = 3.5 leave before two turns.

Branch `wip/i1335-lightmovie`. Open `notes/LIGHT_MOVIE.md` for the three pictures.

## The round of changes

- Both criteria derived before reading `avgV.py` and `avgH.py`; they agree. Both scripts rerun here (exit 0) give the
  same rings.
- `light_movie.py averages` writes `light_movie_averages.csv`: seven ways, with the planted case and the controls
  `--mutate=apart` and `--mutate=slope` (each exit 1).
- One difference from the request: the average of ln a and ln alpha keeps a stable ring up to D 3.6, so "no average
  keeps one at 3.55 or 3.6" is not true. The note's table has it.
- Note: three-panel movie first, the table, the two numbers. Movie 1 subtitle: one way of averaging, others leave no
  ring.

## Differences from the premise

1. With the echo averaged out the ring lasts to different D for different averages: none at all (a^2 and alpha^2),
   3.4 (a^2 and c^2), 3.475 (the ray energy; a and alpha), 3.5 (a and c; a^2 and c), 3.6 (ln a and ln alpha).
   The movies average a and c and say so in the picture.
2. The averaged-ring search `avgring` in `solver/newmath/ring_waves_cause.py` on `wip/i1335-growwhy` (not on main)
   keeps c_x = (n - 1) c (a^2 - 1) / x with averaged a and c, which do not satisfy it. Its rings up to D 3.6 come from
   that. Its Jacobian is trace-free by construction, but the Jacobian of its own flow at its points has growth 0.018
   to 0.037 per unit of tau (rows `formula_slope` of light_movie_rings.csv): slow outward spirals, not stable rings.
   It reports 2.000083i at D 3.5; finite differences give 0.0279 +- 1.9902i. Any row or statement resting on a ring
   "up to D 3.6" should be rechecked.
3. Movie 1: with the echo all 12 rays leave between 1.83 and 2.02 half echoes, after 1.5 to 1.7 turns.
4. Movie 2: the common start is the closed ray of D 3.4 with the echo, at tau = 0. D 3.4 holds all 12; D 3.5 loses
   them at 1.61 to 1.64 half echoes, D 3.8 at 1.01 to 1.02. The title says "lost", not "almost held".

Agrees with the repository: with the echo no ray is left after 20 half echoes from D 3.475 up, and some are at 3.45
and 3.4; the counts are in line with light_rays_caught.csv.

## Commits

| Commit | Title |
|---|---|
| 43160542b | newmath: add rays near the averaged ring of solution 1 around D = 3.5 |
| fa81e06d3 | newmath: draw light rays circling on solution 1 around D = 3.5 |
| e9b2aba33 | notes: list LIGHT_MOVIE in the index |
| 00c58ba51 | newmath: find the averaged ring of solution 1 by seven averages |
| ef87b8d69 | notes: re-wrap the end of the averaging section of LIGHT_MOVIE |

The branch has two report commits, a8dcec2d4 and the last one, both to be dropped. The last adds `REPORT_lightmovie.md`
(this file), to be dropped.

## Commands

From the repository root, `PY` = `~/Source/venv-1326k/bin/python`, `B` = `~/Source/out-lightmovie/in/bg`, one thread.

| Command | Exit | Decisive line |
|---|---|---|
| `light_rays.py sample <state> --out=B --Nq=N` (default refine) | 1 | not finite: raise --refine |
| same, `--refine=20`, four states | 0 | four npz written |
| `light_movie.py rings --bg=B` | 0 | 34 rows |
| `light_movie.py counts --bg=B` | 0 | 21 rows |
| `light_movie.py draw --bg=B` | 0 | 297, 339, 29 kB |
| `light_movie.py --check --bg=B` | 0 | all checks passed (frames 1.9e-4, between frames 7.1e-4) |
| `... --check --mutate=shift` | 1 | drawn frames are within 1.3e-02 (bar 0.001) |
| `... --check --mutate=echo` | 1 | drawn frames are within inf: the ray has left |
| `... --check --mutate=count` | 1 | 6 rays inside by one program and out by the other |
| `light_movie.py averages --bg=B` | 0 | 70 rows; ray energy with the echo removed within 2.2e-15 |
| `... averages --mutate=apart` | 1 | planted ring 7.1e-02 off |
| `... averages --mutate=slope` | 1 | no planted ring |
| `avgV.py B`, `avgH.py B` | 0, 0 | same rings |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3271 links, 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | 952 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

The first run of `--check` exited 1: key times rounded past the last half echo, 40 frames per half echo left 1.0e-3
between frames, and the first ray program turns rays back at x = 0.01. Fixed by clipping the times, 48 frames, and
leaving the central rays out of that one comparison (53 to 57 of 200), which the note says.

The first run of `averages` exited 1: the two sides of the echo-removed comparison interpolated the metric differently
(2.7e-8, bar 1e-9). Each way now fits its mean metric functions and combines them at x (2.2e-15). One push went out
before `wrap_prose.py` passed; the last work commit fixes it.

Frames were looked at in an own headless Chrome, light and dark.

## Not done

- The first program does not check rays that pass within 0.01 of the center. The full recount of 2000 rays is by the
  second program's flow, the same one that made the table, at three D.
- Held rays in the movies lie on top of each other and look like one; the pictures say so.
- The dependence on the moment of the echo at which the bundle starts is not in the pictures.

## Wrong in notes

Nothing found in notes on main. Item 2 above concerns a branch.

## Proposed findings row

*Numerical evidence.* Solution 1, light rays, D = 3.5: whether a ring is left with the echo averaged out depends on the
average. The first-order average of the ray equations keeps one to D = 3.475 only; averages of the metric to 3.4 to 3.6.
With the echo none of 2000 rays is left after 20 half echoes from D = 3.475 up (LIGHT_MOVIE.md, #1335).

## Proposed issue comment

Pictures of light near the middle of solution 1 around D = 3.5 are in `notes/LIGHT_MOVIE.md`. With the echo the rays
started on the averaged ring leave before two turns. Whether an averaged ring is left at D = 3.5 depends on the average,
and the one that follows from the ray equations has none.
