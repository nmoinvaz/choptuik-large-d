# #1331: growing modes of solution 4 at D = 4

## Verdict

**Not settled for rates 0.02 to 0.25. Exactly seven growing modes for rates 0.25 to 6** (λ 0.21 to 5.0), all real.

det M was counted on 64 points over rates 0.02 to 6, and every piece closes. Beyond the seven and the gauge shift of u
there are five complex zeros, and on 64 points none keeps the constraint. The task asks for a 96-point check before such
a zero is called breaking. Two of them, 0.030+0.209i and 0.087+0.441i, have none: no 96-point run settles on them.

```
Zeros of det M for solution 4, D = 4, 64 points. Across: rate (not to scale). Up: Im rate, 0 to 0.5.
● growing (the seven)   g gauge shift of u   x breaks the constraint   ! not checked on 96 points
? unresolved on 64 points

 0.50 |                               ?0.769+0.5i
      |      !0.087+0.441i
      |       x0.104+0.333i
      |  !0.030+0.209i
      |                    x0.451+0.101i
 0.00 +-----------g-------------●----●----●----●----●----●------●------------> rate
           0.02    0.21       0.63 0.99 1.44 1.86 2.41 2.92   3.84          6
      |<-- rectangles -->|<--------------- four ellipses ------------------->|
                        0.49
```

| rate σ | λ | on 64 points | on 96 points |
|---|---|---|---|
| 0.630602, 0.989035, 1.437963, 1.861349, 2.405643, 2.917311, 3.837797 | 0.527887 to 3.212678 | physical | three of them physical |
| 0.209645 | 0.175497 | gauge (3.2e-6 from mu) | gauge (1.0e-10 from mu) |
| 0.030495+0.208989i | 0.025528+0.174948i | violates (1.1) | not checked: none settled |
| 0.104031+0.333162i | 0.087086+0.278895i | violates (1.1) | 0.088941+0.348868i violates (1.0) |
| 0.086809+0.441282i | 0.072669+0.369404i | violates (1.1) | not checked: none settled |
| 0.450632+0.101266i | 0.377230+0.084772i | violates (1.0) | 0.448774+0.099657i violates (1.0) |
| 0.769249+0.5i | 0.643950+0.418558i | unresolved (0.33) | 0.769249+0.5i violates (0.33) |

The number in brackets is the linearized constraint. The seven keep it to 9.4e-3 or better.

## Commits (wip/i1331-count4)

- a13ac9f49 rt: count solution 2's box at D 4.13125 again on three ellipses
- 58475e4b9 rt: count solution 4's modes at D 4 between rates 1.35 and 4.1
- 1217261eb rt: count solution 4's modes at D 4 between rates 4.1 and 6
- 0e9acd34f rt: count solution 4's modes at D 4 between rates 0.45 and 1.35
- dbed37e5f rt: take solution 4's constraint-breaking rate 0.45 to 96 points
- 37d4c6ac7 rt: add two constraint-breaking rates of solution 4 below 0.45
- f76cc0a7d rt: take solution 4's constraint-breaking rate 0.09 to 96 points
- 22e1415a5 rt: add solution 4's gauge rate at D 4 on 96 points
- 4a6f1ed9e rt: count solution 4's rectangle of rates 0.25 to 0.49 at D 4
- eaf62467a rt: add solution 4's constraint-breaking rate 0.03 at D 4
- abb365265 rt: put solution 4's mode count at D 4 in the second-solution note
- then `REPORT_count4.md`, this report, in the branch's last two commits (both to drop)

## Commands, exit codes, decisive lines

Logs are in `/Users/nathan/Source/out-count4` and raw folder `I1331-count4-mm5` (raw2) at 5feae371 and later.

| command | exit | decisive line |
|---|---|---|
| `ring r1/k_L.log --count=3`, `k_M --count=3`, `k_C --count=1` (solution 2, D 4.13125, M 32) | 0, 0, 0 | 3, 3, 1 zeros less poles (`k/known.log`) |
| same with a wrong `--count` (2, 4, 2, 0) | 1 each | FAILED |
| same with `--count` and `--mutate=zero` | 1, 1, 1 | one zero more than the count: FAILED |
| `knownrings.py`: those ellipses against the table / with 1.0359 left out | 0 / 1 | the ellipse about 1.165 fails |
| `check --csv=k/modes_less_one.csv` | 1 | box 0.04..2.5: winding 4, 5 zeros, 2 poles FAIL |
| `rt_shoot_modes.py check` | 0 | `check_now.log` |
| `check --mutate=drop, basis, sign, ratio, ring, stays` | 1 each | `check_<name>.log` |
| `boxcheck.py W b1/box1.csv v4/mu.refine` | 0 | 16 rectangles close; 0.02..0.25: winding 1, 4 zeros, 3 poles, sum off 2.4e-4 |
| same, `--mutate=drop`, `--mutate=extra` | 1, 1 | the 9 rectangles that hold zeros fail |
| `cover.py ... 4 64 0.02 6 --boxes=b1/box1.csv` | 0 | re 0.02..6.0084 covered |
| same, `--mutate=drop`, `--mutate=thin` | 1, 1 | FAILED |
| `wrap_prose.py --since origin/main` | 1 | `AGENTS.md`, not touched here (below) |
| `wrap_prose.py --since fa15585ff` (branch point) | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`, `check_terms.py` | 0 each | |

## Forecasts

`forecast.md` has each with its score. The time forecast (6 h) was wrong by a factor of two: the pieces near the poles
needed about 300 points, and the low ellipse did not close and was replaced by two rectangles. The count forecast (seven
growing modes) held above rate 0.25. Zeros that break the constraint below rate 0.45 were not forecast well, in number
or place.

## Not done

- Rates below 0.02 (the gauge shift of t sits at 0) and above 6 are not counted.
- The count is on 64 points only. No count on 96 points.
- 0.104+0.333i moves by 0.02 from 64 to 96 points, so its place is not converged.
- **The 96-point check of 0.030+0.209i and 0.087+0.441i.** Newton from random vectors: the first round stops near
  -0.007+0.233i and near -0.006+0.435i with |Mv| about 1e-10 and steps of 3e-7, and the next round jumps away. One
  0.087 run all but settled (step 1.5e-8, |Mv| 3.5e-12) at -0.083+0.419i, a decaying rate 0.17 from the 64-point place.
  `--beyn` circles of radius 0.035, 6 points and 2 columns, about 0.055+0.450 and 0.005+0.225 list no zero inside
  (`v11/`, `v12/`); their estimates lie outside and move with the points used. The second circle holds -0.007+0.233i, so
  that Newton stop is not confirmed. A circle is not a count. The commit titled "add solution 4's constraint-breaking
  rate 0.03" means on 64 points.
- The rectangle 0.02..0.25 is not in `rt_boxes.csv` (below). It is checked by `boxcheck.py`, outside the table.

## A command the permission check declined

A compound shell command that included an unused loop with a nested zsh expansion was declined as a possible removal.
It did not run and nothing was removed. It would have run `kinds` on unconverged 96-point vectors, on a copy of the
table. I did not retry it in any form.

## To know before merging

- main added solution 1 rows to `rt_modes.csv`, `rt_boxes.csv` and `rt_rings.csv` after this branch was cut
  (589cc56b9, 7be045736). Both sets of rows are needed.
- `wrap_prose.py --since origin/main` fails only because main has since shortened `AGENTS.md`, which this branch does
  not
  touch.

## Wrong or out of date outside my files (not changed)

- `README.md:369`, `FINDINGS.md` F1331, `notes/ECHO_LADDER.md:314` and `notes/FOURTH_SOLUTION_RT.md:104` still say
  "at least seven".

## Faults seen in `rt_shoot_modes.py` (not changed)

- `ring SOLUTION STATE LOG --count=N` ignores `--count`. With `--mutate=zero` in that form it exits 1 by printing the
  usage, which looks like a control firing.
- `ring` rounds b a little high when the point count is 2 mod 4 (406 points: 0.800023951 for 0.8). No committed row has
  such a count.
- `check` does not count copies z + i of table zeros inside an ellipse.
- `check` allows a gauge row below the top M only 1e-6 from mu. Solution 4's 64-point gauge zero is 3.2e-6 off.

## Proposed findings row

| 2026-12-31 | Solution 4 at D = 4 has exactly seven growing spherical modes at rates 0.25 to 6, all real (numerical evidence: det M counted at M 64). Rates 0.02 to 0.25 are not settled: two complex zeros there break the constraint at M 64 and have no converged M 96 check. |

## Proposed issue comment

Solution 4 at D = 4 has exactly seven growing modes at rates 0.25 to 6 (λ up to 5.0), all real. Rates 0.02 to 0.25 are
not settled: two complex zeros there break the constraint on 64 points, and their 96-point check did not converge.

| criterion | verdict | number |
|---|---|---|
| method repeats solution 2's known count | pass | 3, 3, 1 as the table; fails with a zero left out |
| strip covered, every piece closes | pass | 0.02 to 6.008, 4 ellipses, 2 rectangles |
| every zero beyond the seven has a kind | pass | 1 gauge, 5 complex |
| growing modes above rate 4.1 | none beyond 3.8378 | the ellipse about 5.05 holds one zero, 3.8378 |
| constraint-breaking zeros repeated on 96 points | fail for two | 0.030+0.209i and 0.087+0.441i |

Recommended tasks:

- **Are solution 4's low complex zeros artifacts of the discretization?** What: count rates 0.02 to 0.45 on 96 points.
  Why: two of the zeros there have no 96-point check, and Newton does not settle on them. Accept: the rectangle closes
  on 96 points, and each zero's constraint is above 0.5; it fails if one is below 0.01. Depends on: nothing.
- **Make `ring` refuse options it ignores.** What: exit 2 for `--count` or `--mutate` with a solution and state, and
  round
  b correctly for 2 mod 4 points. Why: a control can look as if it fired. Accept: a test with a wrong `--count` fails
  for
  the right reason. Depends on: nothing.
