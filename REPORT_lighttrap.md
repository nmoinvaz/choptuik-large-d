# Light trap (#1335): report

## Verdict

Done: all five items, on branch `wip/i1335-lighttrap`. The trap closes once per half echo at every D from 3.4 to 3.8.
At D = 3.5 the closed spell alone does not lose the ray: the D 3.45 ring ray keeps its place through the same kind of
spell. At 3.475 and 3.5 it drifts out, through and after the spell. Numerical evidence.

The percentages in the task (73, 71, 69, 69, 66, 63, 53) are counts over 96 moments. The exact open shares are 72.8,
70.4, 69.2, 68.0, 65.5, 63.0, 52.6 %. "Closed from about 0.39 to 0.69 at D 3.5" is 0.377 to 0.697.

## Where I departed from the task

- Item 2: rays at one fixed angle (the held place's) do not reach the wall in one half echo even with the metric still,
  so they do not measure it. The main measure starts each ray level (neither out nor in), the state of the circling ray.
  The fixed-angle columns are kept in `light_trap_turn.csv`.
- Item 4: the rays are those of `light_movie_three` (started on the D 3.4 closed ray); each panel has its own strip.

## Item 3 and the trap, in numbers

| D | x at reopening 1, 2, 3 | stays one more half echo | starts that stay six more (of 180x160) |
|---|---|---|---|
| 3.45 | 0.054, 0.054, 0.054 | all 10 reopenings | 309 |
| 3.475 | 0.060, 0.085, 0.520 | first only | 0 |
| 3.5 | 0.067, 0.183, past the cone | first only | 0 |

Item 2 at D 3.5: the echoing flow turns rays back 7 to 137 % beyond the wall while the trap is open (median 24 %).
In the closed spell, 15 of 30 moments still turn a ray back; none from 0.43 to 0.57.

Random rays do not leave more often while the trap is closed (23 % of crossings of x = 0.12 against 32 % of the time at
D 3.5).

## Expected before the runs (forecast.md)

Item 2: right that the echoing flow turns from farther out while the trap deepens. **Wrong** that it turns from less far
out shortly before closing: the excess is largest there. Item 3: right that the closed spell does not by itself lose the
ray, and about 3.475 and 3.5; "steady drift, not a kick" only partly (it grows unevenly).

## Commands (from the repository root, DIR = ~/Source/out-lightmovie/in/bg)

| command | exit | decisive line |
|---|---|---|
| `light_trap.py trap` | 0 | planted held, wall, inner x within 5.6e-08 (bar 1e-6) |
| `trap --mutate=c` | 1 | planted missed by 5.8e-02 |
| `trap --mutate=floor` | 1 | open share 0.067756 against 0.767672 |
| `light_trap.py rays` | 0 | real rays against the second integrator within 5.7e-06 (bar 1e-4) |
| `rays --mutate=field` | 1 | H kept to 3.4e+00 (bar 1e-6) |
| `rays --mutate=still` | 1 | x differs by 8.2e-01 (bar 1e-4) |
| `light_trap.py turn` | 0 | level rays 0.116004 against wall 0.116011; 0 disagree at D 3.5 |
| `turn --mutate=angle` | 1 | level test gives 0.111495 against 0.116011 |
| `turn --mutate=still` | 1 | the echoing columns equal the still ones |
| `light_trap.py drift` | 0 | second integrator within 9.8e-06; D 3.45 returns within 6.7e-09 |
| `drift --mutate=field` | 1 | second integrator off by 3.8 |
| `drift --mutate=start` | 1 | second integrator off by 1.3e-02 |
| `light_trap_draw.py graphs` | 0 | writes the two graphs |
| `light_trap_draw.py movie` | 0 | writes light_trap.svg, 391 kB |
| `light_trap_draw.py --check` | 0 | all checks passed |
| `--check --mutate=point` | 1 | a mark is 2.002 px off (bar 0.05) |
| `--check --mutate=shift` | 1 | a drawn frame is 2.4e-02 off (bar 0.001) |
| `--check --mutate=late` | 1 | 42 moments with an area where there is no trap or the reverse |

The four `light_trap.py` runs, the trap, rays and turn controls, and the graphs, movie and check were repeated on the
final commit; the tables and pictures came out unchanged. Drift's controls ran on the same code.

Lints, each exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`.

## Commits

- 0ad45ff9f newmath: table where light can be held at each moment of the echo
- bda13fda9 newmath: find when random rays leave as the echo goes round
- ecdf8eb8d newmath: compare the still wall with how far the echo turns rays back
- 0d7cf1add newmath: follow the D 3.45 ring ray from reopening to reopening
- 1328e8eac newmath: graph how far the echo turns light and whether the ray stays
- f192c1580 newmath: draw the trap for light opening and closing with the echo
- 5eb3ec262 notes: say what the opening and closing of the trap does to light
- 59d027f33 notes: say what the held-still turning edge was measured to be

## Not done

- Solution 2's three-panel movie (parked for this task; it is next).
- The merge with origin/main, which moved by 20 commits while this ran.
- Why the ray drifts at 3.475 and 3.5 (for example the closed ray ending with its unstable partner) is not tested.

## Wrong in the notes

Nothing found.

## Proposed findings row

numerical evidence: on solution 1 at D 3.4-3.8 the held-still trap for light closes once per half echo (open 72.8% down
to 52.6%). A closed spell alone does not lose light (the D 3.45 closed ray returns); the same start at D 3.475 and 3.5
stays one more half echo from the first reopening only. The echo turns level rays back 6-166% beyond the held-still wall
(light_trap.py).

## Proposed issue comment

Light on solution 1 around D = 3.5: with the space-time held still at one moment there is a region where light can
circle, and the echo shuts it once every half echo. A shut spell does not by itself lose light: at D = 3.45 one ray
comes back to the same place at every reopening. At 3.475 and 3.5 the same start moves outward and leaves. The
held-still picture puts the turning edge too close in, by 24 % in the median at D 3.5. Note: notes/LIGHT_TRAP.md.
