# #1335: waves of scalar type on solution 1

## Verdict (numerical evidence)

Yes, they grow below D = 4. l = 2 grows below D = 3.97, far above the test field (3.55) and the vector type (3.52).
No whole D lies between 3 and 4, so this is growth in the continued equations.

Leading kept Re lambda changes sign (line / parabola / cubic through neighboring D; spreads over fits, not error bounds):

| l | between D | linear | parabola | cubic |
|---|---|---|---|---|
| 2 | 3.95 and 4 | 3.973 | 3.973 | 3.973 |
| 2, published rate at D = 4 | 3.95 and 4 | 3.971 | 3.971 | 3.972 |
| 3 | 3.65 and 3.7 | 3.674 | 3.673 | 3.673 |
| 4 | 3.6 and 3.65 | 3.604 | 3.604 | 3.604 |
| 6 | 3.55 and 3.6 | 3.555 | 3.555 | - |
| 8 | 3.5 and 3.55 | 3.535 | - | - |

At D = 4, l = 2 decays (-0.0174, published -0.0203) and so does l = 3 (-0.481, published -0.479). Nothing at D = 4
contradicts the published table.

## Commits

Branch `wip/i1335-scalarw`, tip before this file `089c6ffd0`. Not rebased: origin/main was 52 commits ahead at 06:46 UTC,
and a trial merge conflicts in `SOFTWARE.md` only (rerun `make_doc_index.py write` after merging).

```
7edcd12ad add the hyperbolic system of the scalar type and its check
f89db4fdc add the background on the grid and its check
7bf36f2c8 add the manufactured-solution check
066831dce take the constraint term that makes the center regular
4e55cb805 add the scan over D and l
999f41502 check l = 1 against the gauge equation alone
59d339d25 keep dissipation off the end rows and cache coefficients
b7a494dd8 bound the coefficient cache
c7ba37bac add planted keep and drop controls and crossings
925b146c3 name the commands that write each CSV
05ac50f23 take x_min small enough for the constraint filter
d04723310 let x_min fall with D
dc32d2c04 count only marginal modes beside a crossing
61be1a520 compare rates with the stored and published ones
55ba522e4 take x_min 0.003 at l = 3 near D 3.6
1da8990ba refine the grid while a mode is near the constraint bar
ec59bc3bc sample the low-D backgrounds on 400 nodes or more
ef70ba4ce say how the background samples are made
5cafb7728 refine decaying modes only near zero below D 4.5
8aa05db05 add the rates and crossings so far
040b4daec note the verdict and the crossings
0bb7d9f4a name the states between D 3.8 and 4
b4c5618a8 take the walked states at M 64 and 48
4158ee7cd take M 96 and 64 for the walked states
80127dec1 note the published work on l = 2 at D = 4
cfb525c5a add a cubic and the published D = 4 rate to the crossings
cb57dc8ac hold l = 1 to 1e-3 and name every CSV's command
0cd4d0b48 take l = 2 at D 3.85, 3.9 and 3.95 into the crossing
2b10debed add the M = 48 states, D = 3.4 and l = 8 at D = 3.5
b85b90fa0 note the walked states' background residuals
e525de676 take D = 6, l = 3 from the first grid
0497c11c3 finish the rates, crossings, controls and graph
089c6ffd0 docs: list the note on scalar-type waves in the indexes
```

Raw: choptuik-large-d-raw2 main at `9e068fb`, folder `I1335-scalarw-win2/`.

## Checks

`S` = `solver/newmath/scalar_waves.py`. Full command lines: `finals/r7/exits.txt` in the raw folder.

| Command | Exit | Decisive line |
|---|---|---|
| `S eqs` | 0 | PASS |
| `S eqs --mutate=chat` / `coupling` / `nodamp` | 1 / 1 / 1 | 8 / 4 / 3 FAILED |
| `S bg` (the states of the tables that meet the bar) | 0 | PASS |
| `S bg` on D 3.65 M 96 | 1 | 1 FAILED (state misses the bar) |
| `S bg --mutate=norm` | 1 | 1 FAILED |
| `S bg` on d39c D 3.9, 3.95 (M 96) | 0 | PASS |
| `S bg` on d39c D 3.85 (M 96) | 1 | 1 FAILED (1.4e-5 against 1e-5) |
| `S bg` on d39b M 48 / M 64 | 1 / 1 | 3 FAILED / 3 FAILED |
| `S mms` | 0 | PASS |
| `S mms --mutate=chat` | 1 | FAILED |
| `S flat --dxi=0.02` | 0 | PASS (48 solutions) |
| `S flat ... --n=2 --mutate=chat` / `angular` / `nodamp` | 1 / 1 / 1 | 8 / 8 / 6 FAILED |
| `S plant` | 0 | PASS |
| `S plant ... --eps=0` | 1 | 1 FAILED |
| `S plant --mutate=chat` | 1 | 2 FAILED |
| `S truths` (planted, rates, l1, gauge) | 0 | PASS (10 compared) |
| `S truths` with the end rows left in | 1 | 2 FAILED (5 compared) |
| `S truths` with the wrong gauge equation | 1 | 3 FAILED (10 compared) |
| `plot_scalar_waves.py --check` | 0 | scalar_waves.svg is current |
| `plot_scalar_waves.py --check --mutate=rate` | 1 | scalar_waves.svg DIFFERS |
| `check_parts.py parts/m[12]_*.csv` | 0 | 470 rows, 0 off the rules |
| `check_parts.py r4_void/m[12]_*.csv` (control) | 1 | 193 rows, 171 off the rules |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3350 links, 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | 1010 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale, 0 false premises |

## What is not done

- At D = 3.4 and at D = 3.85 to 3.95 only l = 2 is run.
- No second set of states at l = 8, at D = 3.4 or 5, at l = 6 except D = 3.55, or at D = 3.5 beyond l = 2.
- Not run: l = 4 at D = 5; l = 6 at D = 3.65 and 5; l = 8 at D = 3.6 to 3.7, 4 and 5.
- l = 8 at D = 3.55 is taken from a run on spacing 0.0085 with no checks of its own. The checked run on 0.01 gives the
  same rate (-0.0862) with M_r = 1.1e-3, just over the bar.
- l = 3 at D = 6 comes from the first grid only (`--refine=0`). It is dropped by the rule (M_r = 5.7e-3).
- The translation at l = 1 (rate 1) is not in this system's gauge. The l = 1 check is against the gauge equation instead.
- One method only. Not reviewed.
- States that miss the 1e-5 bar are used and named in the note: D 3.65 M 96, D 3.85 M 96, and the M 48 and 64 walked
  states.

## Forecasts

`forecast.md` has them with scores. Missed: the queue finished hours later than forecast; l = 8 at D = 3.55 on 0.01 was
forecast kept and was not; l = 8 at D = 3.6 was forecast kept and was not.

## The notes

Fixed in this task's own files: the `GaugeCo` docstring, and the note's lines on which second-set runs exist. I found
nothing wrong in other notes, and did not search them beyond what I used.

## Processes and files

- Stopped, all started by this session: the first l = 8 run at D = 3.55, the l = 8 checks at D = 3.6, the refined
  l = 3 run at D = 6, and my second runner.
- Created `r4/stop`, `r6/stop`, `r6/stop3`. Edited `priority.txt` (copy in `priority.before_0341.txt`).
- Left running, started by the earlier session: `stage2.py` (PID 49464) with its end-row control at D = 6 on the finest
  grid (PID 29088, writes only into `r5/`). With `r4/stop` it takes no new case. The control used in the checks is the
  one-grid run in `r7/`.
- The SVG was not opened on this machine; it was viewed as a headless screenshot.

## Proposed findings row

numerical evidence: scalar-type waves grow on solution 1 below D 3.97 (l=2), 3.67 (l=3), 3.60 (l=4), 3.555 (l=6),
3.535 (l=8); between D 3.55 and 3.97 they are the first kind to grow. l=2 decays at D 4 (-0.0174; published -0.0203).
One method, not reviewed. No whole D lies in (3,4).

## Proposed issue comment

Gravity's waves of scalar type grow on solution 1 below D = 4 (numerical evidence, one method). No whole D lies between
3 and 4, so this is about the continued equations.

| l | grows below D |
|---|---|
| 2 | 3.97 |
| 3 | 3.67 |
| 4 | 3.60 |
| 6 | 3.555 |
| 8 | 3.535 |

The test field starts at 3.55 and the vector type at 3.52. At D = 4, l = 2 and 3 decay and agree with the published
rates. Note: `notes/SCALAR_WAVES.md`. Raw: `I1335-scalarw-win2/`.
