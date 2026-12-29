# Light movie of solution 2 (#1335): report

## Verdict

Done, on branch `wip/i1335-lightmovie2`. Twelve rays started on solution 2's closed ray of D = 3.73125 stay for all six
half echoes there, and are all gone at 1.37 to 1.39 half echoes at D = 3.93125 and at 1.00 to 1.01 at D = 4.53125.
Numerical evidence. That the ring ends is the ring search's finding (no closed ray at the two higher D), not the
movie's.

## What differs from the movies of solution 1

- The bundle is spread 0.3 degrees, not 2.5: at 2.5 degrees only 4 of the 12 stay six half echoes on D = 3.73125 itself.
- Each dot is stored as a distance and an angle. Straight steps between frames missed the 1e-3 bar on this faster ring.
- The drawn distance is the coordinate xi of the stored states, so ring sizes do not compare with solution 1's.

## Expected before the runs (forecast.md)

Right that D = 3.93125 loses all rays by six half echoes, later than D = 4.53125. That D = 3.73125 holds them was not a
test: the spread was chosen after trying it.

## Commands (from the repository root, DIR = samples of the three states)

| command | exit | decisive line |
|---|---|---|
| `light_rays_higher.py sample` (three .rts) | 0 | series and integration meet within 6.7e-13 |
| `light_rays_higher.py rings DIR/*.npz` | 0 | two closed rays at D 3.73125, none at 3.93125 and 4.53125 |
| `light_rays_check.py rings DIR/rings.csv` | 0 | both closed again within 3.3e-08 |
| `light_movie_second.py spread` | 0 | 0.3 degrees: 12 of 12 after 40 half echoes |
| `light_movie_second.py draw` | 0 | light_movie_second.svg, 391 kB |
| `light_movie_second.py --check` | 0 | all checks passed, largest miss 9.5e-04 (bar 1e-3) |
| `--check --mutate=shift` | 1 | a drawn frame is 2.2e-02 off |
| `--check --mutate=state` | 1 | the rays are not on the D 3.93125 state |

All were run on the final code; the tables and the movie came out unchanged.

Lints, each exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`.

## Commits

- c009a8b5e newmath: round the turn counter of the light movies to tenths
- 5d19a65c4 merge of origin/wip/i1335-ringsup
- 3d7504e0f merge of origin/main
- 4461cb20e newmath: draw where the light ring of solution 2 ends

## Before merging

`light_rays_higher.py` and its note are not on main yet: this branch carries them from `wip/i1335-ringsup`.
The states are named as raw folder `I1335-ringsup-dh610`, which was not yet in either raw repository when this ran.

## Wrong in the notes

Nothing found.

## Proposed findings row

numerical evidence: on solution 2, twelve rays within 0.3 degrees of the closed ray of D 3.73125 stay 6 half echoes
there and are all gone by 1.39 half echoes at D 3.93125 and by 1.01 at D 4.53125; the ring holds a narrow bundle (at
2.5 degrees 4 of 12 stay 6 half echoes) (light_movie_second.py).

## Proposed issue comment

A movie for solution 2: light can circle it at D = 3.73, and the same rays leave at D = 3.93 and 4.53, where no closed
ray was found. Picture: solver/newmath/light_movie_second.svg, in notes/LIGHT_MOVIE.md.
