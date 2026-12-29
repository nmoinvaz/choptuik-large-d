# A second look at waves on solution 1 near D = 3.5 (#1335)

## Verdict

*Numerical evidence*, linear waves on the fixed background.

- A second program gives the same rates: within 0.0011 of `ring_waves_rates.csv` (D 3.4 and 3.5, l 2 to 16).
- Growth ends at D 3.551, 3.540, 3.521, 3.504 for l 2, 4, 8, 16 and 3.491, 3.482, 3.476 for l 32, 64, 128. The light
  rings merge at D 3.4625 +- 0.0012.
- As far as l = 128 can tell, the end tends to the merge. A power law through three successive ends, limit free, gives
  3.3823, 3.4510, 3.4593, 3.4610. No finite l proves a limit, and neither forecast law is exact.
- Gravity's vector type stops at D 3.478, 3.517, 3.524, 3.522, 3.517, 3.509, 3.504 (l 2, 3, 4, 6, 8, 12, 16), below
  the test wave at every l.
- What leaves through the light cone, per unit energy, rises with D in every energy tried. The input's share of the fall
  of 2 Re lambda from D 3.4 to 3.6 is -4% to 11% at weight c, 19 to 29% at a^-2, 32 to 42% at 1, 84 to 96% at x^-n.
- Nothing in solution 1 itself does anything special at D = 3.5.

The note is `notes/RING_WAVES_SECOND.md`.

## Commits on wip/i1335-d35two

First task: 5f250c90f to c88b3a43a, listed by `git log`; my numbers were committed at 0167a195c before the other branch
was read. 212bccbfa is the earlier report (drop it).

Since the review:

    11330f18a  forecast where growth ends at 32, 64, 128 lobes
    03181b092  finite-difference solver for many lobes
    76bac3dc9  momentum constraint: own command and bar
    c4eea1f84  vector type of gravity's own waves
    3c76aa4ca  where growth ends up to 128 lobes
    583603198  plot of the end against the lobes
    acea9b604  note: large l and vector waves
    6e985f0dd  SOFTWARE.md file count
    a54c8c417  comparison against the merged ring_waves_cause tables
    and this report in a last commit of its own (drop it)

**Merging.** `git merge-tree HEAD origin/main` (58 commits ahead) reports conflicts in `notes/README.md` and
`SOFTWARE.md`, both in text that `make_doc_index.py write` generates.

Raw: choptuik-large-d-raw2, folder `I1335-d35two-mm5`.

## Commands and exit codes

`wave_second.py` (in solver/newmath):

| command | exit | decisive line |
|---|---|---|
| `check` | 0 | 25 rows ok |
| `check --mutate=flat`, `dtau`, `field` | 1, 1, 1 | the named row FAILS |
| `constraint` | 0 | at most 0.66 of the tail estimate |
| `constraint --mutate=planted`, `harmonic` | 1, 1 | |
| `derive` | 0 | all 10 rows |
| `derive --mutate=drop_a`, `flux`, `vector` | 1, 1, 1 | identity fails |
| `rates` | 0 | worst difference 1.10e-3 (bar 5e-3) |
| `rates --mutate=speed`, `degree` | 1, 1 | |
| `rates --field=vector` | 0 | exact solution off by at most 4.5e-11; worst change with resolution 3.0e-4 |
| `rates --field=vector --mutate=term` | 1 | off by 0.11 to 0.24 |
| `balance` / `--mutate=source` | 0 / 1 | gap 1.44e-5 (the sum is true by construction) |
| `states` / `--mutate=c` | 0 / 1 | |
| `compare --theirs=<main's tables>` | 0 | 0 of 54 rows over the bar |
| `compare --mutate=weight` | 1 | 3 of 4 rows over the bar |

`rates`, `balance`, `states` and their controls ran before the vector term was added. The term is off by default, and
`check` and the 21 test-wave rows of `rates --field=vector` (within 5e-7 of the stored rates) ran after it.

`wave_lobes.py`:

| command | exit | decisive line |
|---|---|---|
| `check` / `--mutate=mass`, `phase` | 0 / 1, 1 | |
| `zeros` | not captured | largest change of D_end 1.0e-5 (bar 5e-5); the script returns 1 only above it |
| `zeros --l=64 --mutate=edge` | 1 | D_end 3.54, change 1.9 |
| `above` | 0 | 17 rates, all negative |
| `above --l=8,16,32 --mutate=below` | 1 | growing rates below the ends |

Plots: `plot_wave_second.py --check` 0 (`--mutate=ring` 1), `plot_wave_lobes.py --check` 0 (`--mutate=merge` 1),
`plot_wave_vector.py --check` 0 (`--mutate=ring` 1).

Repository checks, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`.

## Things decided after seeing data

- The momentum bar is the estimate at x or a smaller one. The estimate at x alone is exceeded up to 2.07 times.
- At l = 128 the first run had the inner edge at 0.05, passed a 5e-4 bar and was 0.0005 high. The edge is now 0.035, the
  bar 5e-5, and `--mutate=edge` was added.

## Against vector_waves.py (branch wip/i1335-vectorw, b9b12e14e)

Vector rates differ by at most 0.0011 on 14 shared rows, the ends by at most 0.0015 (theirs are linear between two D).
Test rates differ by at most 0.0037 on 7 rows (D 3.55, l 16). Log: `vectorw_compare.log` in the raw folder.

## Not done

- l above 128; l above 16 and D outside 3.4 to 3.6 for the rates.
- A second program for the ends at l = 32 and up.
- An energy balance for the decaying ranks.
- The scalar type of gravity's own waves.
- The other note's frozen backgrounds, averaged rings and leak count have no second program.
- The ring search is `light_rays.py` in both, so their agreement on D 3.45 to 3.475 is not a check.

## Wrong or weak elsewhere

1. `solver/newmath/light_rays_check.py:90` stops `turns` after 12 half echoes. Below D 3.475 the number is the cap.

## Proposed findings row

*Numerical evidence.* Waves on solution 1 stop growing at D 3.551 (l = 2) falling to 3.504 (16), 3.482 (64) and 3.476
(128), toward the merge of the light rings at 3.4625; gravity's vector type stops at 3.478 to 3.524. The flux out rises
with D, but its share of the fall of 2 Re lambda depends on the energy chosen.

## Proposed issue comment

A second program repeats the wave rates to 0.001. The D where growth ends falls with l, from 3.551 (l = 2) to 3.476
(l = 128), toward the merge of the light rings at 3.4625; gravity's vector type stops a little lower. The flux through
the light cone rises with D, but whether it or the input ends the growth depends on which energy is used.
Note: `notes/RING_WAVES_SECOND.md`.
