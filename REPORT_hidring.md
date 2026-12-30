# Light rings of low dimensions on both sides of D 3.463 (#1335)

## Verdict (numerical evidence)

- Solution 1 has both real rings down to D 3.04375. They merge at D 3.46268 and go on at complex x, followed to D 10.
- All six pairs of solutions 1, 2 and 3 end in a merger at trace 2 and leave the real axis.
- The complex ring of solution 1 gives the solved wave rates, with a miss that falls about like 1/l.
- Nothing singular happens to the ring at D 3.55. The large slope there was the center series past its limit. The
  continued background does have singular points at complex x (the nearest at 0.0635-0.0246i, 0.0660-0.0264i and
  0.0711-0.0301i for D 3.475, 3.5, 3.55), but the ring's path stays at least 0.024 away from them.
- Just above D 3, solutions 2 and 3 each have one more pair near the center, so "solution k has k pairs" fails there.

| solution, pair | meet at D | turns there | complex ring followed to D |
|---|---|---|---|
| 1 | 3.46268 | 0.983 | 10 |
| 2, first | 3.74047 | 1.512 | 4.131 |
| 2, second | 3.33829 | 2.121 | 3.431 |
| 3, first | 3.87042 | 2.026 | 3.95 |
| 3, second | 3.50520 | 2.623 | 3.6 |
| 3, third | 3.25372 | 3.298 | 3.3 |

Every merger rests on samples interpolated in D. No +- is given on a merger: the note gives the difference between two
fits (3e-3 for the first pair of solution 2, at most 9e-5 for the others).

The highest pairs turn 0.983, 1.512 and 2.026 at their mergers, near the guess of 0.98, 1.5 and 2.06.

## Where to look

- Branch `wip/i1335-hidring`, note `notes/RING_MAP.md`, figure `solver/newmath/ring_map.svg`.
- Raw: choptuik-large-d-raw2, folder `I1335-hidring-macm3/`.
- Forecasts and their scores: `forecast.md` (there and in this folder).

## Commits

Tip before this report: `07a5bceb7`, on base `3fc144d4d`. Oldest first.

```
43702e847 newmath: find light rings on an inner region of a stored state
08e879952 newmath: follow a light ring in D and step through stiff centers
81ab93224 newmath: fit a window in x to follow light rings at complex x
f0b230c55 newmath: interpolate ring samples in D and compare with wave rates
2f5e2ed49 newmath: finer integration for ring samples below D 3.06
26afcdd32 newmath: follow complex light rings in the second gauge
e6be3dcc7 newmath: add the command that regenerates the complex light rings
64a4df434 newmath: add rational continuation, ring checks and solutions 2 and 3
a08a8eefd newmath: record the merger and the complex light ring of solution 1
b31012675 newmath: follow the rings of solutions 2 and 3 past their mergers
fd884d63b newmath: record both light rings of solution 1 below D 3.2
34ab066a7 newmath: compare the ring's rate and turning speed with solved waves
200928162 newmath: continue the complex ring past the series and locate its pole
5590c5179 newmath: use the continued ring in the rates table
fb8a9eca6 newmath: record the complex ring along bent time paths
9f01a8e4c newmath: find every closed ray of solution 2 from D 3.05 to 3.53
ab33f20e3 newmath: compare where the ring says growth ends with solved waves
4b0321965 newmath: carry the very unstable rays of solution 2 by shooting
951ddc2af newmath: find every closed ray of solution 3 and where each pair meets
976d9c78e newmath: carry the very unstable rays of solution 3 by shooting
ea19c2641 newmath: run the light ring controls to their checks and follow lower pairs
e77209036 newmath: add the light ring map table and guard the ring window
915debfde newmath: follow the lower light ring pairs above their meeting points
c3ba45179 newmath: tabulate every pair of closed light rays and where it ends
8682daa45 newmath: shoot the missing light ray of solution 3 at D 3.22
3c7b47ee3 newmath: find a further pair of light rays close to D = 3
6defa7fbd ringmap: draw every ring against D on one panel
64ae3b347 ringmap: keep the window mutation's rows out of the table
fc0761996 ringmap: repeat the complex ring on 240 nodes
5e0ecb752 ringmap: measure the slope of the ray equations on the path
b4dd4b484 notes: map the light rings of low dimensions
3b93ae75a notes: index the map of light rings
8afa89fca notes: compare the light ring map with the study of their ends
a787ee2ee notes: say which light ring mergers rest on interpolated samples
d7374f498 notes: say where the states of the light ring map are stored
c680998b1 ringmap: make the figure check fail on its mutation
32bd40b04 newmath: locate the ring's nearest singular point at three D
07a5bceb7 notes: give the singular point near the light ring at three D
```

Raw repository: `54ddcc5` on its main.

## Commands, exit codes, decisive lines

From the worktree root, one thread, `nice -n 10`.

| command | exit | decisive line |
|---|---|---|
| `ring_map.py check` | 0 | second gauge trace differs 2.22e-06; abs(det − 1) 2.2e-10; ring − solved at l 128 +0.0031 |
| `check --mutate=phase` | 1 | FAIL second gauge (5.35), solved wave (+2.1971) |
| `check --mutate=neighbor` | 1 | FAIL second gauge (2.45), solved wave (−3.8932) |
| `check --mutate=real` | 1 | FAIL ring: no closed ray from this start |
| `ring_map.py merger` | 0 | table equal byte for byte to the committed one |
| `merger --mutate=pair` | 1 | solution 3 third: mean trace 6.5617 FAIL |
| `ring_map.py map` | 0 | both tables equal byte for byte |
| `map --mutate=order` | 1 | FAIL solution 3 pair last D 3.85: traces 18.71, −8.632 |
| `ring_map.py small` | 0 | `ring_map_small_ends.csv` equal byte for byte |
| `small --mutate=drop` | 1 | FAIL solution 3 D 3.006: 1 rays close to the center |
| `ring_map.py beyond` | 0 | `beyond` and `branch` tables equal byte for byte on a rerun; `point` has 24 rows |
| `ring_map.py lower` | 0 | all lower pairs inside their window |
| `lower --mutate=window` | 1 | FAIL solution 2 D 3.2975: ray outside the window 0.15 .. 0.6 |
| `plot_ring_map.py --check` | 0 | PASS 374 drawn, 374 in the CSVs |
| `plot_ring_map.py --check --mutate=drop` | 1 | FAIL 373 drawn, 374 in the CSVs, 1 missing |
| `wrap_prose.py --since origin/main` | 0 | 0 of 400 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3374 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass (after `write`) |
| `check_csv_makers.py` | 0 | 1063 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

The committed `--check --mutate=drop` passed until the last round: it read the committed figure and never drew the
mutated one. Fixed.

None of the new scripts needs an 80-bit `np.longdouble`.

## Not done

- Real rings nearer D 3 than 3.04375: the states there were not readable.
- The lower end of the extra pair of solution 2.
- Complex rings past the last D in the table above.
- The ring's path does not reach the singular point up to D 4, so there is no "D where the path reaches it" to give.
- The complex rings of solutions 2 and 3 have one harmonic count and one node count each.
- The merge with origin/main was not made.

## To know before merging

- `git merge-tree` with origin/main conflicts in `SOFTWARE.md` and `notes/README.md`, both written by
  `make_doc_index.py`. Run `make_doc_index.py write` after resolving.
- `notes/RING_MAP.md` names RING_END.md as plain text, since this branch's base does not have it. It can become a link.

## Wrong or out of date elsewhere (not edited)

- LIGHT_RAYS.md 3a: the rings go on to D 3.1 and below; the 0.05 miss is a resolution fault.
- LIGHT_RAYS_HIGHER.md: solution 3 at D 3.55 has two rays, not a hole. Its "solution 1 ends between D 3.3 and 3.5" is
  also superseded by RING_END.md.
- RING_WAVES.md "D = 3.5 has no ring" holds for a real ring only.
- RING_END.md leaves the end of solution 3's last pair open. On interpolated samples it is a merger at D 3.87042.

## Other

- Three of my processes ran at once for about 2 minutes, against the limit of 2. No other run was touched.
- A value quoted in a task message, growth at l 256 solved at D 3.47134, against the ring's 3.47141 here, is not in a
  file of the repository.

## Proposed findings row

Light rings at low D (#1335, numerical evidence): all six pairs of solutions 1, 2, 3 merge at trace 2 and go on at complex x; solution 1 merges at D 3.46268. Its complex ring gives the solved wave rates with a miss near 1/l. The D 3.55 failure was the center series past its limit. Just above D 3 solutions 2 and 3 have an extra pair.

## Proposed issue comment

The light rings of low dimensions are mapped on both sides of D 3.463 (numerical evidence), in `notes/RING_MAP.md`.

All six pairs of closed rays of solutions 1, 2 and 3 end in a merger at trace 2 and continue at complex radius. The complex ring of solution 1 gives the solved wave rates, with a miss that falls about like 1/l.

| scenario | what holds |
|---|---|
| solution 1, D 3.04375 to 3.46268 | two real rings, one stable |
| solution 1, D above 3.46268 | a complex ring and its conjugate, followed to D 10 |
| D 3.55 | nothing singular on the ring; the earlier failure was the center series past its limit |
| solutions 2 and 3 at D 3.05 | 2 and 3 pairs |
| solutions 2 and 3 just above D 3 | one more pair each, near the center |

The merger values rest on samples interpolated in D.
