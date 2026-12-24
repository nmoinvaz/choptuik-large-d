# #1326: winding counts at D = infinity, areas 5 and 10 (surface-laptop-4, 2026-12-24)

## Verdict

- **Area 5** (A 3.95-5.55 x w/w_inf 1.45-2.45, radius 0.12): winding 0 on 100% of the area, no zero, no point without a
  value.
- **Area 10** (A 5.55-7.15 x w/w_inf 0.30-1.10, radius 0.15): winding 0 (CLEAR) on 43.73% of the area, two zeros
  located,
  at (7.012253, 0.502467) and (6.281668, 0.473998), no value on 37.32% (25.60% INCOMPLETE, 11.72% open) and 18.96%
  undecided (REFINE).

"Zero" means a zero of r1 at M = 3. It says nothing on whether higher harmonics confirm it (#1027's rule).

## Area 10 (radius 0.15)

Radius: above A = 6 at w 1.0-1.1, |r1| is 1e-25 to 1e-23 at radius 0.12 and 1e-18 to 1e-15 at 0.15, and the median
sheet residual is 7.6e-05 against 8.9e-07 (`logs/radius_check.log`). B3, C3 differ by up to 6.8e-05 between the two. At
0.10 none of 24 points finished in 6 minutes. So the whole area is at 0.15, one radius on each contour.

class | cells | share of area
open (w <= 0.4, A >= 5.65) | 15 | 11.72%
CLEAR | 393 | 43.73%
REFINE | 287 | 18.96%
INCOMPLETE | 279 | 25.60%
ZERO | 0 | 0.00%

The count is not finished. Midpoints were not taken until none is new: the last round stopped at 16:45 UTC with 470 of
its 738 queued midpoints tried. Of the INCOMPLETE cells, 11.13% of the area has a corner that was tried and failed, and
14.47% only has corners never tried (`why10.py`). Every point has 6 minutes of CPU.

Sheet test on 2932 boundary steps: largest residual 1.34e-03 (bar 5e-3), pass. Winding sum of all leaves: -3. The box's
own boundary has no winding, since corners are missing. At 192 bits, order 30, |r1| at 9 grid points differs by at most
6.9e-11 of itself (`gap_count.py noise`).

**Leaves that wind.** 15 leaves wind +1 or -1. The one at the zero is above. The others each rest on a step of
179.2-180 deg, where r1 changes sign along a curve and the part across is too small to say which way the phase went.

`resolve10.py` keeps the count's leaves and bisects their steps above 170 deg (`edge.jsonl`): five rounds, stopped at
17:25 UTC. 8 leaves still wind.

| A | w/w_inf | winding | largest step, deg | what it is |
|---|---|---|---|---|
| 7.00625-7.0125 | 0.5-0.50625 | -1 | 164.1 | the zero above |
| 6.275-6.3 | 0.45-0.475 | +1 | 127.8 | the second zero |
| 6.85-6.875 | 0.625-0.65 | -1 | 178.5 | undecided |
| 5.825-5.85 | 0.775-0.8 | -1 | 180.0 | undecided |
| 6.45-6.475 | 0.9-0.925 | +1 | 179.9 | undecided |
| 6.575-6.6 | 0.925-0.95 | -1 | 179.8 | undecided |
| 7-7.025 | 0.95-0.975 | +1 | 179.9 | undecided |
| 7.05-7.075 | 0.975-1 | -1 | 179.9 | undecided |

The other leaves lost their winding or passed it to a neighbor. Each undecided one may be an artifact or a zero. The
second zero was one of them until its edge was bisected, so do not read them as artifacts.

The full lists are at the end: every cell that is not CLEAR, and every point without a value.

Open cells (t5): w/w_inf 0.3-0.4 and A >= 5.65 are open, not clear. The tune fails there: the path integrator's Taylor
step shrinks (smallest logged 4.68e-07, at A 5.65, w 0.327; the smallest among valued points is 6.02e-05), or the tuned
harmonics jump by up to 2.6 from the neighbor's prediction. `open10.py` lists each tried point. The likely cause is a
singularity of the inner solution near the path, which I have not shown.

## The first zero

`third_zero.py locate` from (7.02, 0.5): **A = 7.012253155, w/w_inf = 0.502467316** (M = 3, radius 0.15, |r1| 9.5e-29
after 5 Newton steps). I started the locate there because it was the one place where r1's part across the line of its
phases changed sign together with the part along it.

The box A 7.00-7.025 x w 0.50-0.525 around it winds -1, largest step 149.9 deg. The count's own leaves put that -1 in
A 7.0125-7.01875 x w 0.50-0.50625, just right of the located zero (2.5e-4 left of the line A = 7.0125), by a 179.5 deg
step on that line. `edge10.py` tunes two more points on the line. The step is a true -180.5 deg that the leaf had read
as +179.5, and the -1 moves into A 7.00625-7.0125, which holds the zero (exit 0; `--mutate=coarse` exit 1). Count and
located zero agree. The CSV keeps the leaf as the script counted it, REFINE at the depth limit.

| repeat | result |
|---|---|
| radius 0.12 | the tune at that place converges, \|r1\| 1.6e-34; 0.001-0.002 away 4e-29 to 5e-28; Newton step 4.7e-07 in A. `locate` itself stopped: its two difference tunes hit 14 evaluations |
| radius 0.10 | the tune does not converge in 14 evaluations (348 s): no statement |
| 192 bits, order 30, tolerance 1e-30, radius 0.15 | converges; Newton step 4e-10 in (A, w) |

`zero_check.py` prints these (exit 0; `--mutate=shift` exit 1).

Harmonics, F1 = A and F3 = |(B3, C3)|:

| zero at M = 3 | A | w/w_inf | \|F3/F1\| | at higher M |
|---|---|---|---|---|
| this one | 7.012253 | 0.502467 | 0.247 | not tried (t5) |
| x1 | 3.446218 | 0.347607 | 0.234 | M = 5 not located |
| x2 | 3.526473 | 0.211498 | 0.277 | \|F7/F5\| 0.53, fails #1027's rule |

F1 is 4.05 times F3, so this is not a one-harmonic solution at 3 x 0.50247 = 1.507 read with three times the period.
The ratio is under 0.3, but x1 and x2 were too and still failed, so it does not show that the zero is a solution.

## The second zero

`third_zero.py locate` from (6.278, 0.4744): **A = 6.281668217, w/w_inf = 0.473998343** (M = 3, radius 0.15, |r1|
5.6e-28 after 4 Newton steps). It is in the leaf A 6.275-6.3 x w 0.45-0.475, which winds +1. The first winds -1.

The leaf alone did not show it: one edge step read either way. The bisection and three more points (`cand10.py`: largest
step 127.8 deg) gave the +1 before the locate.

| repeat | result |
|---|---|
| radius 0.12 | `locate` converges, 1.2e-08 from the 0.15 place, \|r1\| 5.0e-35 |
| radius 0.10 | the tune does not converge in 14 evaluations: no statement |
| 192 bits, order 30, tolerance 1e-30, radius 0.15 | converges; Newton step 5e-10 in (A, w) |

F1 = 6.281668, F3 = 1.536852, \|F3/F1\| = 0.245. Not followed to M = 5. `zero2.py` prints these (exit 0;
`--mutate=shift` exit 1).

## Solutions 4 and 5 (t5's D = infinity limits)

Neither lies in my cells, so these counts say nothing about them. Solution 5 (A 5.4394, w/w_inf 1.33838) and solution 4
(A 4.939749, w/w_inf 1.265883) have w below area 5's 1.45, and A below area 10's 5.55.

## Planted zero

- `gap_count.py plant` counts it once, in area 5 at (4.73, 1.93): one ZERO cell, winding +1, box 1, exit 0. Without the
  plant: exit 1. With the four-corner rule: 2 cells, exit 1.
- `third_zero.py cells` (the task's command) counts it twice and exits 1. It is not on a grid line: it is 0.02 inside
  the line A = 4.75. The finer cell left of that line has the midpoint (4.75, 1.9) on the shared edge, and the unsplit
  cell right of it is judged by its four corners only. The true phase change along that edge is +203.8 deg (39.0 +
  164.8), which the corners-only step wraps to -156.2 deg. That gives the neighbor a false winding of +1; with the
  midpoint it winds 0.
- In area 10 `gap_count.py plant` cannot pass as it stands, since it asks that nothing be left unresolved. `plant10.py`
  runs the same count and plant on the largest all-CLEAR block, A 6.05-6.85 x w 0.5-0.6, plant at (6.48, 0.53): one ZERO
  cell, winding +1, block 1, exit 0. `--mutate=noplant`: exit 1. `--mutate=corners` also counts it once there (exit 0),
  so this spot does not separate the two rules.

## Commits (wip/i1326-highcount)

- f1245b28 inner_stokes: add areas 5 and 6 to gap_count.py
- 96c61191 inner_stokes: give third_zero.py's points a CPU-time limit
- ca52335a inner_stokes: step third_zero.py's points outward and halve failed steps
- 99a9db83 inner_stokes: add area 10 to gap_count.py
- e80405a2 inner_stokes: extend gap_count's area 6 to w/w_inf 1.10
- bc96c456 inner_stokes: plant a zero through gap_count.py's own count
- 72d0516c inner_stokes: tune gap_count's area 10 at radius 0.15
- 7ace76c3 inner_stokes: add the cell counts of gap_count.py's areas 5 and 10
- b2f2c124 inner_stokes: update the folder's file count in SOFTWARE.md

The base, origin/wip/i1326-gapcount, has gained three commits since I branched (bcd2ad4a, 491e8b51, fc2c4f09), all in
`gap_count.py`. A merge conflicts in that file. I did not merge or rebase.

## Commands, exit codes, decisive lines

The repository scripts run from `solver/inner_stokes` or the root, my own (`python3 ...`) from $OUT; $OUT is
C:/Users/nathan/Source/out-1326hw (raw folder `I1326-surface-count/`). The full
list is `logs/steps.log`.

| command | exit | decisive line |
|---|---|---|
| gap_count.py selftest | 0 | PASS |
| gap_count.py selftest --mutate=corners | 1 | |
| gap_count.py known --dir=$OUT/count/known | 0 | zero at (3.7705945806, 1.1285925048), 2.8e-8 from hier.py xi1 0.2 |
| ... --mutate=noplant / nozero / place | 1 / 1 / 1 | |
| third_zero.py limit_check | 0 | 'no value', rc 75, last step recorded |
| third_zero.py limit_check --mutate=nolimit | 1 | |
| gap_count.py cells, area 5 | 0 | 160 leaves CLEAR, box 0, sheet max 7.57e-05 (bar 5e-3) |
| third_zero.py cells --plant=4.73,1.93 --expect=1 | 1 | 2 ZERO cells (above) |
| ... --mutate=noplant | 1 | 0 ZERO cells |
| gap_count.py plant --gap=5 --at=4.73,1.93 | 0 | 1 ZERO cell, windings 1, box 1, 0 unresolved |
| ... --mutate=noplant / corners | 1 / 1 | |
| python3 radius.py (in $OUT) | 0 | RADIUS PASS |
| python3 radius.py --mutate=shift | 1 | |
| gap_count.py cells --dir=$OUT/count --csv=data/gap_count_cells.csv | 0 | area 10 sheet max 1.34e-03, PASS |
| ... --mutate=sheet | 1 | 6.80e-02, FAIL |
| gap_count.py noise --dir=$OUT/count | 0 | 9 points, largest \|dr1\|/\|r1\| 6.93e-11 |
| ... --mutate=noise | 1 | |
| python3 plant10.py (in $OUT) | 0 | 1 ZERO cell (above) |
| ... --mutate=noplant / corners | 1 / 0 | |
| python3 edge10.py | 0 | the -1 is in the box that holds the zero |
| python3 edge10.py --mutate=coarse | 1 | |
| python3 zero_check.py | 0 | 0.12 step 4.7e-07 |
| python3 zero_check.py --mutate=shift | 1 | |
| python3 resolve10.py --check | 1 | 8 leaves wind, 6 with a step above 170 deg |
| python3 resolve10.py --mutate=coarse | 1 | 15 wind, all without the edge points |
| python3 cand10.py | 0 | second zero's leaf winds +1, largest step 127.8 deg |
| python3 zero2.py | 0 | 0.12 place 1.2e-08 from 0.15 |
| python3 zero2.py --mutate=shift | 1 | |
| python3 open10.py / list10.py / why10.py | 0 | |
| python3 join_stored.py | 0 | against the stored records of #995, largest residual 1.26e-04 (bar 5e-3) |
| python3 join_stored.py --mutate=sheet | 1 | |
| wrap_prose.py --since origin/wip/i1326-gapcount | 0 | 0 of 185 files |
| proof_status_lint.py / check_links.py | 0 / 0 | 0 broken links |
| make_doc_index.py check | 1, then 0 | after `write` (SOFTWARE.md file count, committed) |
| check_la_sites.py / check_csv_makers.py | 0 / 0 | |

## Not done

- Area 10's midpoints until none is new. The count still asks for 1350, most under cells that need a failed corner or
  lie where r1 changes sign.
- Area 6: handed to a sprite (t5).
- The two zeros: no repeat at radius 0.10 (the tune does not converge), and not followed to M = 5 (t5).
- The six leaves that still wind on a step near 180 deg.
- w/w_inf 0.3-0.4 at A >= 5.65: open, no further passes (t5).
- `third_zero.py cells` was not run on area 10. It reads its own four-corner count, and the plant there uses
  `gap_count.py`'s.

## Forecasts (`forecast.md`)

| run | forecast | result |
|---|---|---|
| known box | 10-20 min, passes | passed, 28 min |
| area 5 | 1-2 h, every point valued | hit: 1 h 32 min, winding 0 |
| radius test | 25-45 min, B3, C3 agree to 1e-6 | missed: 66 min, 6.8e-05, 0.10 values nothing |
| area 10 | 50-100 min, no zero | missed: about 9 h with the bisection, two zeros |
| noise check | 8-15 min, passes | passed, 9 min |
| edge bisection | 10-30 min, only the zero's leaf keeps a winding | missed: 27 min, 8 keep one, one a second zero |

## Wrong or misleading in the notes and code

1. notes/HARMONY.md: "A planted zero is counted in its cell" holds for its plant, not in general.
   `third_zero.py cells` can count one twice (above). Its stored count of A 3.9-5.5 uses that rule.
2. `gap_count.py`'s docstring names raw `I1326-win2-gap/`, which the raw repository does not hold. I computed the known
   box myself.
3. `third_zero.local_record` cannot find records on macOS or Linux from a grid written on Windows: the stored path has a
   backslash before the file name.

## Other

- At 02:55 UTC a `git fetch` of mine in the shared raw clone filled C: to 1.1 GB. I stopped it and removed its own
  partial pack (1.1 GB). Nothing else was touched.
- A sparse checkout in my worktree turned on `extensions.worktreeConfig` in the shared repository config. The checkout
  is full again.
- C: fell to 1.2 GB at 07:45 from other projects' files; the count stopped and resumed on t5's word.

## Proposed section for notes/HARMONY.md

```
**Areas 5 and 10 (#1326).** `gap_count.py` at D = ∞, M = 3 (numerical evidence); raw `I1326-surface-count/`.
- A 3.95–5.55 × ω/ω∞ 1.45–2.45, ξ₁ 0.12: winding 0 on every cell, every point valued. No zero.
- A 5.55–7.15 × ω/ω∞ 0.30–1.10, ξ₁ 0.15: two zeros located, (A, ω/ω∞) = (7.012253, 0.502467) and
  (6.281668, 0.473998), windings −1 and +1, |F₃/F₁| = 0.247 and 0.245. Neither was followed to M = 5, and x1 and x2,
  with similar ratios, failed there. Six more leaves wind on a step near 180° and are undecided.
- Of the second area 43.73% is CLEAR, 18.96% REFINE, 25.60% INCOMPLETE and 11.72% open (ω/ω∞ ≤ 0.4, A ≥ 5.65: the
  inner integration fails). Its midpoints were not finished.
- A planted zero is counted once by `gap_count.py plant`. `third_zero.py cells` counted the same plant twice: it judges
  a cell by four corners and misses a finer neighbor's midpoint on a shared edge.
```

## Proposed findings row

```
D = ∞, M = 3 (numerical evidence): A 3.95–5.55 × ω/ω∞ 1.45–2.45 winds 0 everywhere. A 5.55–7.15 × ω/ω∞ 0.30–1.10 (ξ₁ 0.15) has two located zeros, (7.012253, 0.502467) and (6.281668, 0.473998), |F₃/F₁| 0.247 and 0.245, not followed to M = 5. 43.7% of that area winds 0; the rest is undecided, without values or open. Raw I1326-surface-count/.
```

## Proposed issue comment

```markdown
Two more winding counts at D = ∞, M = 3 (numerical evidence; branch `wip/i1326-highcount`, raw `I1326-surface-count/`).

- A 3.95–5.55 × ω/ω∞ 1.45–2.45: winding 0 on every cell, every point valued. No zero.
- A 5.55–7.15 × ω/ω∞ 0.30–1.10: two zeros located.

| A | ω/ω∞ | winding | \|F₃/F₁\| |
|---|---|---|---|
| 7.012253 | 0.502467 | −1 | 0.247 |
| 6.281668 | 0.473998 | +1 | 0.245 |

Neither has been followed to M = 5. Two earlier low-frequency zeros with similar ratios did not converge there, so these are not solutions yet.

The second area is only partly counted. 43.7% winds 0, 19.0% is undecided, 25.6% lacks a corner, and ω/ω∞ ≤ 0.4 above A = 5.65 (11.7%) is open because the inner integration fails there. Six more leaves wind ±1 on a step near 180° and are undecided.
```

## Area 10: every cell that is not CLEAR

```
not CLEAR: class | w strip | A intervals (cells)
INCOMPLETE | 0.3-0.4 | 5.55-5.65 (1)
open | 0.3-0.4 | 5.65-7.15 (15)
INCOMPLETE | 0.4-0.45 | 5.55-5.85 (6), 6.05-6.35 (6)
INCOMPLETE | 0.4-0.5 | 6.35-7.15 (8)
INCOMPLETE | 0.45-0.475 | 5.65-6.125 (19), 6.3-6.35 (2)
REFINE | 0.45-0.475 | 6.125-6.3 (7)
INCOMPLETE | 0.475-0.5 | 5.65-6.125 (19), 6.3-6.35 (2)
REFINE | 0.475-0.5 | 6.275-6.3 (1)
INCOMPLETE | 0.5-0.50625 | 7.025-7.0375 (2)
REFINE | 0.5-0.50625 | 7-7.025 (4)
INCOMPLETE | 0.5-0.525 | 6.95-7 (2)
REFINE | 0.5-0.525 | 6.875-6.95 (3)
INCOMPLETE | 0.5-0.6 | 7.05-7.15 (1)
INCOMPLETE | 0.50625-0.5125 | 7.025-7.0375 (2)
INCOMPLETE | 0.525-0.55 | 6.95-7 (2)
INCOMPLETE | 0.55-0.575 | 5.8-5.85 (2), 5.95-6 (2)
REFINE | 0.55-0.6 | 5.55-5.8 (5)
INCOMPLETE | 0.575-0.5875 | 6-6.025 (2)
INCOMPLETE | 0.575-0.6 | 5.8-5.85 (2), 5.95-6 (2)
REFINE | 0.575-0.6 | 5.85-5.95 (4)
INCOMPLETE | 0.5875-0.6 | 6-6.025 (2)
REFINE | 0.5875-0.6 | 6.025-6.0375 (1)
INCOMPLETE | 0.6-0.625 | 6-6.05 (2), 6.1-6.2 (4), 6.25-6.3 (2), 6.35-6.4 (2), 6.45-6.5 (2), 6.8-6.85 (2)
REFINE | 0.6-0.625 | 6.05-6.1 (2), 6.2-6.25 (2), 6.4-6.45 (2)
REFINE | 0.6-0.65 | 6.3-6.35 (1)
INCOMPLETE | 0.6-0.7 | 7.05-7.15 (1)
INCOMPLETE | 0.625-0.65 | 6-6.05 (2), 6.1-6.2 (4), 6.25-6.3 (2), 6.35-6.4 (2), 6.45-6.5 (2), 6.8-6.85 (2)
REFINE | 0.625-0.65 | 6.425-6.45 (1), 6.5-6.8 (12), 6.85-6.9 (2)
INCOMPLETE | 0.65-0.675 | 5.7-5.75 (2), 6.85-6.9 (2), 6.95-7 (2)
REFINE | 0.65-0.675 | 5.55-5.65 (4), 6.9-6.95 (2), 7-7.05 (2)
REFINE | 0.65-0.7 | 5.75-5.95 (4)
INCOMPLETE | 0.675-0.7 | 5.7-5.75 (2), 6.85-6.9 (2), 6.95-7 (2)
REFINE | 0.675-0.7 | 5.625-5.7 (3)
INCOMPLETE | 0.7-0.725 | 5.55-5.6 (2), 5.9-6.05 (6)
REFINE | 0.7-0.75 | 6.05-6.65 (12)
INCOMPLETE | 0.725-0.75 | 5.55-5.6 (2), 5.9-6.05 (6)
INCOMPLETE | 0.75-0.775 | 5.6-5.65 (2), 5.75-5.8 (2), 6.05-6.1 (2), 7.05-7.1 (2)
REFINE | 0.75-0.775 | 5.55-5.6 (2), 5.65-5.75 (4), 5.8-5.825 (1)
REFINE | 0.75-0.8 | 6.6-7.05 (9)
INCOMPLETE | 0.775-0.8 | 5.6-5.65 (2), 5.75-5.8 (2), 6.05-6.1 (2), 7.05-7.1 (2)
REFINE | 0.775-0.8 | 5.8-6.05 (10), 7.1-7.15 (2)
INCOMPLETE | 0.8-0.825 | 5.7-5.75 (2), 5.8-5.85 (2), 6.05-6.1 (2), 6.25-6.3 (2), 6.5-6.55 (2)
REFINE | 0.8-0.825 | 6.1-6.15 (2), 6.3-6.35 (2)
INCOMPLETE | 0.8-0.85 | 5.55-5.65 (2), 6.15-6.25 (2)
REFINE | 0.8-0.85 | 6.55-6.65 (2)
INCOMPLETE | 0.825-0.85 | 5.7-5.75 (2), 5.8-5.85 (2), 6.05-6.1 (2), 6.25-6.3 (2), 6.5-6.55 (2)
REFINE | 0.825-0.85 | 5.65-5.7 (2), 6.325-6.5 (7)
REFINE | 0.8375-0.85 | 5.75-5.8 (4)
REFINE | 0.85-0.8625 | 5.8125-5.85 (3)
INCOMPLETE | 0.85-0.875 | 5.85-5.9 (2), 6.6-6.65 (2), 6.8-6.85 (2)
REFINE | 0.85-0.875 | 5.9-6.075 (7), 6.65-6.8 (6)
INCOMPLETE | 0.85-0.9 | 5.55-5.65 (2), 6.15-6.25 (2)
REFINE | 0.85-0.9 | 6.85-7.15 (6)
INCOMPLETE | 0.875-0.8875 | 6.25-6.275 (2)
INCOMPLETE | 0.875-0.9 | 5.85-5.9 (2), 6.6-6.65 (2), 6.8-6.85 (2)
REFINE | 0.875-0.9 | 5.65-5.7 (2), 6.025-6.15 (5)
INCOMPLETE | 0.8875-0.9 | 6.25-6.275 (2)
REFINE | 0.8875-0.9 | 6.275-6.2875 (1)
INCOMPLETE | 0.9-0.9125 | 6.275-6.3 (2)
INCOMPLETE | 0.9-0.925 | 5.8-5.85 (2), 6.3-6.35 (2), 6.75-6.8 (2)
REFINE | 0.9-0.925 | 5.65-5.8 (6), 5.85-5.9 (2), 6.45-6.55 (4)
INCOMPLETE | 0.9-0.95 | 6.35-6.45 (2)
INCOMPLETE | 0.9125-0.925 | 6.275-6.3 (2)
INCOMPLETE | 0.925-0.95 | 5.8-5.85 (2), 6.3-6.35 (2), 6.75-6.8 (2)
REFINE | 0.925-0.95 | 5.875-6.125 (10), 6.525-6.75 (9)
REFINE | 0.95-0.9625 | 6.15-6.2 (4)
INCOMPLETE | 0.95-0.975 | 5.8-5.9 (4), 6.1-6.15 (2), 6.2-6.3 (4), 6.325-6.35 (1), 6.45-6.5 (2), 6.75-6.8 (2), 6.95-7 (2)
REFINE | 0.95-0.975 | 5.55-5.675 (5), 6.075-6.1 (1), 6.3-6.325 (1), 6.8-6.95 (6), 7-7.05 (2)
INCOMPLETE | 0.95-1 | 6.35-6.45 (2)
INCOMPLETE | 0.975-1 | 5.8-5.9 (4), 6.1-6.15 (2), 6.2-6.3 (4), 6.325-6.35 (1), 6.45-6.5 (2), 6.75-6.8 (2), 6.95-7 (2)
REFINE | 0.975-1 | 5.6-5.8 (8), 6.3-6.325 (1), 6.5-6.55 (2), 7.025-7.15 (5)
INCOMPLETE | 1-1.025 | 6.15-6.2 (2), 6.9-6.95 (2)
REFINE | 1-1.025 | 5.85-6.125 (11), 6.525-6.55 (1), 6.75-6.775 (1)
INCOMPLETE | 1-1.05 | 6.55-6.75 (4)
INCOMPLETE | 1.025-1.0375 | 6.95-6.975 (2)
INCOMPLETE | 1.025-1.05 | 6.15-6.2 (2), 6.9-6.95 (2)
REFINE | 1.025-1.05 | 6.075-6.15 (3), 6.2-6.35 (6), 6.75-6.9 (6)
INCOMPLETE | 1.0375-1.05 | 6.95-6.975 (2)
REFINE | 1.0375-1.05 | 6.975-6.9875 (1)
REFINE | 1.05-1.0625 | 6.975-7 (2)
INCOMPLETE | 1.05-1.075 | 7-7.05 (2)
REFINE | 1.05-1.075 | 5.55-5.75 (8), 6.3-6.55 (10), 7.05-7.15 (4)
INCOMPLETE | 1.05-1.1 | 6.55-6.75 (4)
INCOMPLETE | 1.075-1.1 | 7-7.05 (2)
REFINE | 1.075-1.1 | 5.675-6.025 (14), 6.525-6.55 (1), 6.75-6.8 (2)
```

## Area 10: points without a value

```
no value at the 6-minute CPU limit: 37 points: A | w | path leg | t | h | steps
5.65 | 0.32734375 | arc | 0.086415 | 1.03e-06 | 2450
5.65 | 0.341015625 | arc | 0.093845 | 3.29e-05 | 950
5.65 | 0.347314453 | arc | 0.0464 | 0.00013 | 250
5.65 | 0.35055542 | ray | 0.221178 | 6.76e-05 | 1250
5.77938232 | 0.3 | ray | 0.485346 | 8.63e-05 | 3250
5.7796875 | 0.3 | arc | 0.220017 | 0.000273 | 1650
5.78020019 | 0.3 | ray | 0.045306 | 2.1e-05 | 2100
5.78125 | 0.3 | arc | 0.475654 | 0.0121 | 50
5.7859375 | 0.3 | arc | 0.024563 | 0.000162 | 150
5.8 | 0.3 | arc | 0.603612 | 0.00983 | 100
5.85 | 0.3375 | arc | 0.246589 | 0.000123 | 2150
5.85 | 0.34375 | ray | 0.479202 | 0.000127 | 3150
5.85 | 0.35 | ray | 0.937626 | 0.000176 | 2750
6.05 | 0.3 | arc | 0.175521 | 5.22e-05 | 2300
6.05 | 0.35 | ray | 0.292939 | 6.09e-06 | 1400
6.15 | 0.35 | arc | 0.096278 | 4.2e-06 | 2000
6.25 | 0.3 | ray | 0.154198 | 7.13e-05 | 2050
6.25 | 0.3375 | arc | 0.098289 | 0.00303 | 100
6.25 | 0.3390625 | ray | 0.408768 | 0.011 | 50
6.25 | 0.35 | ray | 0.187742 | 3.13e-05 | 2750
6.25 | 0.35625 | ray | 0.50902 | 7.17e-05 | 3150
6.25 | 0.3640625 | ray | 0.951524 | 0.000159 | 3050
6.25 | 0.365625 | arc | 0.185687 | 9.09e-06 | 1700
6.25 | 0.36875 | arc | 0.7546 | 0.00994 | 100
6.35 | 0.375 | ray | 0.453701 | 0.0128 | 50
6.35 | 0.3875 | ray | 0.910906 | 0.000171 | 250
6.35 | 0.387646484 | arc | 0.115147 | 3.33e-06 | 2150
6.35 | 0.392901611 | ray | 0.422802 | 0.0117 | 50
6.35 | 0.393823242 | ray | 0.998245 | 0.000183 | 1600
6.35 | 0.394140625 | arc | 0.171623 | 8.12e-05 | 1450
6.45 | 0.4 | ray | 0.449529 | 0.0126 | 50
6.55 | 0.4 | arc | 0.713772 | 0.0102 | 100
6.55 | 0.4078125 | ray | 0.928155 | 5.06e-07 | 1150
6.65 | 0.415820313 | arc | 0.043949 | 0.000301 | 350
6.75 | 0.42109375 | arc | 0.460201 | 0.0104 | 50
6.85 | 0.4 | arc | 0.349894 | 0.0102 | 50
6.85 | 0.425 | arc | 0.457065 | 0.0103 | 50
```
