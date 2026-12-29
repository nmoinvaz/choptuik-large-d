# A second look at waves on solution 1 near D = 3.5 (#1335)

## Verdict

*Numerical evidence*, a test field on the fixed background.

- A second program gives the same rates: within 0.0011 of `ring_waves_rates.csv` (D 3.4 and 3.5, l 2 to 16).
- Growth ends at D 3.551, 3.540, 3.521, 3.504 for l 2, 4, 8, 16, not at one D. The light rings merge at D 3.4625.
- What leaves through the light cone, per unit energy, rises with D in every energy tried.
- How much of the fall of 2 Re lambda that accounts for depends on the energy. From D 3.4 to 3.6 the input carries
  -4% to 11% at weight c (the other program's), 19 to 29% at a^-2, 32 to 42% at 1, 84 to 96% at x^-n.
- So "the input hardly changes, the flux does the work" (`RING_WAVES_CAUSE.md`, branch wip/i1335-growwhy) does not
  survive a change of energy. Its numbers are reproduced; its conclusion holds for the energies it tried.
- Nothing in solution 1 itself does anything special at D = 3.5.

## Commits on wip/i1335-d35two

042699e3c (start), 5f250c90f, 2499a7216, 50c6adf42, d1c157ba2, c3159a451, 066dac5a2, 0525247e1, 0167a195c,
953cc8a5d, dcab9ade0, c88b3a43a, and this report in a last commit of its own (drop it).

My numbers were committed at 0167a195c before the other branch was read. `origin/main` is 11 commits ahead of the
branch point; `git merge-tree` reports no conflict.

Raw: choptuik-large-d-raw2, folder `I1335-d35two-mm5`, commit 0845872.

## Commands and exit codes

`wave_second.py` (in solver/newmath):

| command | exit | decisive line |
|---|---|---|
| `derive` | 0 | identity holds for any a, c, rho |
| `derive --mutate=drop_a`, `flux` | 1, 1 | identity fails |
| `check` | **1** | momentum constraint 7.0e-6, 1.1e-6, 2.2e-4 over the bar 1e-8; all other rows pass |
| `check --mutate=flat`, `dtau`, `field` | 1, 1, 1 | the named planted row FAILS |
| `rates` | 0 | worst difference 1.10e-3 (bar 5e-3), worst change with resolution 2.59e-4 (bar 2e-3) |
| `rates --mutate=speed` | 1 | worst difference 3.35e-1 |
| `rates --mutate=degree` | 1 | no smooth mode found twice at D = 3.5, l = 16 |
| `balance` | 0 | worst gap from 2 Re lambda 1.44e-5 (bar 1e-3); the sum is true by construction |
| `balance --mutate=source` | 1 | 4.76e-2 |
| `states` | 0 | flat space ln 2 and ln 3, turns at D 3.5 and 4 |
| `states --mutate=c` | 1 | flat rows FAIL |
| `compare` | **1** | 1 of 55 rows over the bar: rate at D 3.6, l 16, theirs -0.926 (unconverged), mine -1.080 |
| `compare --mutate=weight` | 1 | 3 of 4 rows over the bar |
| `plot_wave_second.py --check` / `--mutate=ring` | 0 / 1 | files current / DIFFERS |

Repository checks, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`.

`make_doc_index.py write` changed `notes/README.md` (one row) and `SOFTWARE.md` (a file count).

## Not done

- l above 16 and D outside 3.4 to 3.6 for the rates.
- An energy balance for the decaying ranks.
- The other program's frozen backgrounds, averaged rings and leak count have no second program.
- The ring search is `light_rays.py` in both, so their agreement on D 3.45 to 3.475 is not a check.

## Wrong or weak elsewhere

1. `solver/newmath/light_rays_check.py:90` stops `turns` after 12 half echoes. Below D 3.475 the number is the cap.
2. `RING_WAVES_CAUSE.md` verdict, first bullet: true for weights c x^p only, see above.
3. `RING_WAVES_CAUSE.md` rates table: the value at D 3.6, l 16 is off by 0.15 (starred there as unconverged).

## Proposed findings row

*Numerical evidence.* Solution 1 near D 3.5: a second program repeats the wave rates to 0.001. Growth ends at D
3.551, 3.540, 3.521, 3.504 (l 2, 4, 8, 16); the light rings merge at 3.4625. The flux through the light cone rises
with D, but its part of the fall of 2 Re lambda from D 3.4 to 3.6
runs from 4% to 104% with the energy chosen, so the split names no single cause.

## Proposed issue comment

A second program repeats the rates to 0.001 and finds the end of growth at D 3.50 to 3.55, depending on l. The flux
through the light cone rises with D, but whether it or the input ends the growth depends on which energy is used, which
disagrees with the first reading. Note: `notes/RING_WAVES_SECOND.md`.
