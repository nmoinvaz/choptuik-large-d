# Light rings of solutions 2, 3 and 4 (issue 1335 task): report

## Verdict (*numerical evidence*)

The ring pair of solution 2 ends between D = 3.73125 (two rings) and 3.83125 (none), that of solution 3 between 3.85 and
3.90, and solution 1's between 3.3 and 3.5. Solution 4 has no ring at any of 22 scanned D from 5 to 16, and solution 6
has none at D = 7.4. So the earlier forecast (onsets at D 4.8-5.0, 6.2-6.5, 7.6-8.0, k/(D-2) kept at 0.667-0.714) is
wrong and stays recorded as wrong.

- The three ring ends are closer in D (midpoints 3.4, 3.78, 3.875; 13 % of their mean) than in k/(D-2) (0.67-0.77 to
  1.58-1.62). Three intervals do not tell a constant D from a slow function of k.
- The most turns of a ray against D do not fall together in D or in k/(D-2). Over 30 levels (0.95 to 2.40 turns,
  solutions 1 to 4) the spread over solutions is a median 0.389 in D (0.296-0.502) and 0.635 in k/(D-2) (0.569-0.747).
  Each is a spread of the crossing D over solutions at one level, not an error bar. D is the closer; neither collapses.
- Item 3 (largest 2m/r^(n-1) against smallest alpha/a at the center) was to be made only if the lines fell together in
  D. They do not, so it was not made. A form (D-2)/sqrt(k) has median spread 0.086; it was picked after seeing the data
  (*conjecture*).
- Caught light: no ray of 4000 is inside after 3 half echoes at D = 4, 5 or 6 for solutions 2, 3, 4 (solution 1 at D 4
  and 5 likewise; solution 1 at D 6 not run). So no solution traps light there.
- A pair of rings need not be stable and unstable: at solution 3, D = 3.8 and 3.85, both rings are unstable (traces
  -16.8 / +44 and -8.6 / +18.7). Solution 2 at D = 3.73125 has trace -1.37 (stable) and +7.09. Turns are per half echo,
  in turns (|angle| / 2 pi).

Note: `notes/LIGHT_RAYS_HIGHER.md`. Tables: `solver/newmath/light_rays_higher*.csv`. Figure:
`solver/newmath/light_rays_higher.svg` (paths at D = 5, ring ends, most turns by D and by k/(D-2); one color per
solution from `ramp([1,2,3,4,6])`, dots 8 px).

## Issue number

Issue 1335 is titled "Non-spherical perturbations of solution 1...", not light rings. The task text and the note use
"#1335" as given; the mismatch is flagged in the note, the raw folder README and here.

## Commits (branch `wip/i1335-ringsup`, base origin/main 042699e3c; raw: choptuik-large-d-raw2 9ffab66, folder I1335-ringsup-dh610)

- c92d69f86 newmath: sample RT states for light rays and find their rings
- dd55ba940 newmath: check the RT sampler against the stored rings of solution 1
- 318a691b6 newmath: write a solution column in the RT rings table
- 26f10ba46 newmath: add merge, table and a start grid to the RT rings scan
- 3931f2fed newmath: add the light-ring graph, mergeturns and a harmonic cut
- cc7826d2f newmath: add the interp start for a state between two solved Ds
- 8d64ce199 newmath: sample log-radius states into the frame of light_rays.py
- 77ba38293 newmath: sample chained log-radius states, polish most turns
- f5a67b865 newmath: add the ring tables of solutions 2 to 6 and the first note
- bfb2501d8 newmath: add most-turns tables of solutions 1-6 and their spread
- 6d8d63b40 newmath: add the caught-ray table at D 4, 5 and 6 for solutions 2-4
- 1d4f15816 newmath: draw the paths, ring ends and turns curves of solutions 1-6
- 2c07810c2 newmath: check samplelog's slope miss, with an Nq mutation
- 43ace0d9e newmath: list LIGHT_RAYS_HIGHER.md in the note and software indexes

## Commands, exit codes, decisive lines

| command | exit | decisive line |
|---|---|---|
| `light_rays_higher_collapse.py --selftest` | 0 | planted in D and in k/(D-2): own-coordinate spread 0, other above 0.15 |
| `light_rays_higher_collapse.py --selftest --mutate=swap` | 1 | the check fires |
| `plot_light_rings_higher.py --check` | 0 | ok: 220 dots, smallest 8.00 px, 49 ring dots, 150 turn dots, five colors |
| plot made with `--mutate=small`, then `--check` | 1 | smallest dot 3.00 px across, under 3.6 |
| `light_rays_higher.py samplelog` (S4 D 6, Nq 160) | 0 | slope miss 1.99e-04 (bar 0.005) |
| same with `--mutate=nq` | 1 | slope miss 143 |
| `light_rays_higher.py polish` S4 D 16 (`s4_16_nq160`) | 0 | spread 9.8e-09 (27 min) |
| same with `--mutate=step` (steps 25, 50, 100) | 1 | spread 9.8e-04 against the bar 2e-04 |
| `light_rays_higher.py polish` S4 D 7, RT sample | FAIL | 1.12051 / 1.12137 / 1.12094; spread 8.5e-04 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 390 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 56 results in the reference |
| `check_links.py` | 0 | 3266 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 3215 sites, 3215 exempt |
| `check_csv_makers.py` | 0 | 955 tracked CSVs |

Sampler test on solution 1 (`light_rays_higher.py selftest`, rings within 1 %, `--mutate=x` must exit 1) was run in the
first window; the commit dd55ba940 holds it.

## Not done, or not met

- Log sampler against the RT sample of solution 4 at D = 7 to 1e-4 in the rays: NOT MET. The RT polish fails its bar,
  and the log polish was stopped after 2 h 30 min (one `turns` evaluation takes 33 s there, 13x the RT sample's).
  Levels: 1.1279 (log), 1.1239 (RT).
- No second harmonic count (`sample --harm=K`) and no second Nq (160 against 320) except solution 4 below D 6 (Nq 160
  against 640). Start grids: 26 x 21 everywhere, 52 x 41 (S4 D 5, S6 D 7.4) and 104 x 81 (S2, S3 around the end).
- Solution 4 has no solved D below 5, so "every solution ends near D 3.9" is untested for it. S6 only at D 7.4 (D 8-14
  in `I1326-low6-macm3` not sampled). S1 D 6 caught not run. Leading waves of solution 2 (`ring_waves.py`) not run.
- Solution 3 has a hole at D = 3.55 (no ring found between rings at 3.5 and 3.6 scans): a Newton scan can miss one.

## Wrong or odd in the notes and tools (not fixed)

- `inputs` FAILs, two: solution 2 RT `D3.43125` has no stored best row; solution 4 RT `7.rts` is M 48 and its Delta
  differs by 6.1e-05 relative (bar 1e-05, relaxed from 1e-6 with a `--mutate=delta` control).
- `light_rays.py` and `light_rays_check.py` parse `sys.argv` at import.
- `light_rays_check.py turns` levels jitter by about 1e-3 (its bar is 0.01).
- No `rtshoot` binary here takes `rt_low.py`'s flags (`--cut`, `--noise`, `--fast`, `--tau_c`); `interp` plus `newton`
  with `bin/rtshoot2` was used.
- `slope_miss` reads only the sample's own columns, so it cannot show a too-coarse theta grid. The first-window numbers
  0.073 (one column per line) and 2.2e-4 (two) are in `forecast.md` and not reproduced (rerun: 1.9e-08 both).
- At Nq 160 the slope miss is 6.5 at S4 D 5.39 (0.033 at 320, 4.9e-07 at 640): Nq 160 is too few below D 6.

## The wrong forecast

Written 16:17 (`~/Source/out-ringsup/forecast.md`). It kept k/(D-2) at the end at 0.667-0.714 (S2 D 4.80-5.00, S3
6.20-6.50, S4 7.60-8.00). Falsified: S2 has no ring at D 4.53, 4.83, 4.93, 5.03 or 5.53. The second forecast (S4 no ring
at D 5 and above) was met. Scores of every timed forecast are in `forecast.md`; two samplelog check forecasts at 22:45
and 22:55 were not met (see above).

## Proposed findings row (status: *numerical evidence*)

Light-ring pairs end at D 3.3-3.5, 3.73-3.83, 3.85-3.90 for solutions 1-3 (closer in D than k/(D-2)); solution 4 has
none at D 5-16, solution 6 none at D 7.4; most-turns curves fall together in neither D (39 %) nor k/(D-2) (63 %); no
solution traps light at D 4, 5, 6.

## Proposed issue comment

Light rings of solutions 1 to 4 (numerical evidence): the pair ends between D 3.3 and 3.5 (solution 1), 3.73125 and
3.83125 (2), 3.85 and 3.90 (3). Solution 4 has no ring at any of 22 D from 5 to 16, solution 6 none at D 7.4. The
earlier forecast of onsets at D 4.8-8.0 was wrong. The most turns of a ray fall together in neither D (spread 39 %) nor
k/(D-2) (63 %). No ray stays inside after 3 half echoes at D 4, 5 or 6. Note `notes/LIGHT_RAYS_HIGHER.md` on branch
`wip/i1335-ringsup`. Issue 1335's title is about non-spherical perturbations of solution 1, so this may belong on
another issue.
