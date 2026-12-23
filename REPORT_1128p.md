# #1128: the two-series join with Theorem A(M)'s truncation

## Verdict

With Theorem A(M)'s projected truncation the join tends to Theorem A(M)'s zero at M = 3 and M = 5. Both pass the
bar (numerical evidence). The guess about aliasing is right in the main and not complete: aliasing moves the limit L
from 1.565 to 1.615 at M = 3, and the two harmonics the grid lacks move it on to 1.6186.

| M | Fit from D >= 200 | L - 2 pi/omega* | s/s0 - 1 | A - A* |
|---|---|---|---|---|
| 3 | orders 2 to 4, 6 points | 3.0e-9 to 6.4e-6 | -0.090% to -0.00008% | -1.1e-8 to 6.6e-6 |
| 5 | orders 2 to 4, 7 points | 4.5e-9 to 6.3e-6 | -0.082% to -0.00010% | -5.4e-9 to 8.3e-6 |

The ranges are spreads over fit choices, not error bounds. The D >= 200 window was coded before the first solve.
From D >= 50 the two-term fit misses the bar on L (1.3e-4 at M = 3 and M = 5); the three- and four-term fits
pass there.

sigma_min/E, p in a n^-p:

| D | M = 3, projected | M = 3, grid join | M = 5, projected | M = 5, grid join |
|---|---|---|---|---|
| 50 to 120 | 4.061 | 2.967 | 5.932 | 3.891 |
| 120 to 500 | 3.591 | 3.142 | 4.311 | 3.496 |
| 200 to 1000 | 3.446 | 3.259 (to 700) | 3.856 | 3.453 (to 500) |

The M = 5 grid join's odd power is not a property of the solution alone: the two joins differ (5.9 and 3.9) on the
same window. No power has settled.

M = 3 is solved at D 30 to 1000 (13 points), M = 5 at D 50 to 1000 (12 points).

## D 1000 at M = 5

The first run was killed at 13:55, one step short, and wrote no point. The rerun started at 13:58 UTC and converged
at 15:14 (4576 s): max |F| 2.0e-100, Delta 1.655536641894, A 2.7330292485, sigma_min 4.20e-10, not perturbed. It is
plain Newton from the polynomial through D 250, 320, 400, 500 and 700 (`m5t_*`), one process.

| Forecast (written 13:58) | Result | Score |
|---|---|---|
| Delta(1000) = 1.6555366 +- 1e-7 | 1.655536641894 | inside, off by 4e-8 |
| fit order 4 from D >= 200: L - L0 8e-9, s/s0 - 1 -0.00015% | 4.5e-9, -0.00010% | both bars pass |
| done 15:00 to 15:20 UTC | 15:14 | inside |

My "about 50 min" for the rerun in the first report was low: it took 76 min.

## Where this differs from the task's text

- "the grid join's 3.0 (M = 3)": its window fits give 2.97, 3.14, 3.26, and its powers between neighboring D run from
  -4.8 to 6.8.
- L = 1.56485 and s = 9.11 to 9.13 for the grid join: reproduced, 1.564843 and 9.127 (order 2, D >= 300).

## Commits (branch wip/i1128-proj, on top of origin/wip/i1128-m5)

- `a7d1968a` factored_s: add the two-series join with every product projected
- `d48623d1` factored_s: add the checks, solver and tables of the projected join
- `34ea7297` factored_s: start the projected solve from fewer harmonics
- `fb4322ea` factored_s: solve the projected join on its weak directions first
- `c326007c` factored_s: solve the projected join on the grid's harmonics too
- `3f484a19` factored_s: fit the singular value's power over D windows
- `0a9b284f` factored_s: cap the step on the weak directions
- `4d98db34` factored_s: predict the next D from three points
- `16376e21` factored_s: let the ladder predict from up to five points
- `07bab41f` factored_s: save a projected point before its perturbed check
- `fea33320` factored_s: add the points of the projected join
- `d4fdeb7c` factored_s: add the projected join's points to D 500 at M = 5
- `2ce51dc0` notes: add the join with Theorem A(M)'s truncation as section 16
- `25f4953c` docs: regenerate the folder list
- `a5f6c150` factored_s: fit the grid join's own limit beside the projected one
- `4ec1d7c8` factored_s: print the range of the singular value's local powers
- `0052ebbf` factored_s: name the inputs of the projected join's checks
- `4d7eb7fd` factored_s: add the projected join's point at D 700, M = 5
- `827a47c9` docs: add the report (to drop)
- the point at D 1000, M = 5, then the updated report (the second to drop)

## Commands

From `solver/factored_s/`, Python `~/Source/venv-1128m/bin/python`. Raw paths are in choptuik-large-d-raw.
STATE = `I1098-mac-a/ladder_records/D300/release_ls_h31_D300.0000.npz`,
GRID = `I1128-band-sprite/m3a_D50_M3_xl0.7.json`. The full log of the first eight rows is `checks.log`.

| Command `join2_proj.py ...` | Exit | Decisive line |
|---|---|---|
| `limit` | 0 | y, sigma, c, G: ratios 1.000e-04 per 100 in n (M = 3, 5); q identity, 6e-92 |
| `limit --mutate=q`, `W`, `As`, `G` | 1 | ratios 1e-2 or 1.0 |
| `series` | 0 | centre 1.2e-125, horizon 1.9e-68 at worst |
| `series --M=3 --mutate=q`, `W`, `As`, `G`, `alias`, `centre`, `horizon` | 1 | 4.9e-10 to 0.27 |
| `jac`, `jac --M=5`, `jac --set=grid` | 0 | worst column 2.6e-80, 3.8e-80, 2.6e-76 |
| `jac --mutate=jac` | 1 | worst column 2.0 |
| `full --state=STATE` | 0 | difference / dropped harmonics 0.008, 0.023, 0.056 at M 9, 13, 17 (bar 0.2) |
| `full --state=STATE --mutate=alias` | 1 | ratios 1.01, 1.54, 2.11 |
| `grid --from=GRID` | 0 | stored 8.2e-110, on M samples 7.6e-81, exact products 6.5e-3 |
| `grid --from=GRID --mutate=exact` | 1 | FAIL |
| `fit --csv=join2_proj.csv --grid=join2_band.csv,join2_m5.csv` | 0 | M 3: PASS, M 5: PASS |
| `fit --csv=join2_proj.csv --set=grid` | 1 | L - L0 -0.0031 to -0.0036, s +14% to +16%, A - A* 0.054 |
| `fit --csv=join2_proj.csv --mutate=target` | 1 | M 3: FAIL, M 5: FAIL |

`full` first passed its own mutation: the bar was then tightened to 0.2 of the dropped harmonics, after which the
mutation fails. The checks above the `fit` rows ran at 12:29 to 12:48 UTC; later commits changed only the fit's printout
and the docstring.

Repository checks from the root: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, and `check_la_sites.py` in `solver/proof`: all exit 0, run again
after the D 1000 point, as were the three `fit` rows above.

## Runs that did not converge

Starts from the grid join's points that drifted (`drifted/summary.txt`). Each is known wrong because max |F| never
came near 1e-60; the D = 500 and 700 values of Delta also sit far from the converged ones (1.638 at D 500, against
1.456 here).

| Run | Start | First max \|F\| | End | Last max \|F\| |
|---|---|---|---|---|
| M 3 D 500 | grid m3b_D500 | 6.7e-4 | Delta 1.455876 | 1.6e-4 |
| M 3 D 700 | grid m3c_D700 | 4.7e-4 | Delta 1.477565 | 1.9e-4 |
| M 3 D 1000 | grid m3d_D1000 | 2.6e20 | did not move | 2.6e20 |
| M 5 D 50 | grid down2_D50 | 2.6e-2 | stalled | 4.1e-3 |
| M 5 D 80 | grid down2_D80 | 1.4e-2 | did not move | 1.4e-2 |
| M 5 D 120 | grid s_D120 | 7.2e-3 | Delta 1.286116 | 3.1e-5 |
| M 5 D 200 | grid up_D200 | 3.0e-3 | stalled | 3.4e-6 |
| M 5 D 63.246 | M 3 point | 1.6e-3 | Delta 1.801403 (true 1.803150) | 8.4e-11 |
| M 5 D 92 | M 3 point | 8.8e-4 | Delta 1.752440 (true 1.755060) | 1.1e-11 |

The last two rows matter: along the valley a residual of 1e-11 is not a solution.

Also in `stopped/`: plain Newton from a predictor stalls at M = 5 (`m5l_*`); at D 700 and 1000 the reduced solve
does not end (no plain step lowers max |F| = 5e19 to 8e19 at D 1000, and its damped steps then print nothing). D 700
was solved by plain Newton from the predictor (`m5o_M5_D700`, `--plain=1`).

## Deviations and limits

- The solves run Newton on the weak directions first, then plain Newton at 420 bits. A cap of 0.3 on the weak step was
  added after the M = 3 points to D 300 were made without it.
- `--set=grid` (the grid's harmonics with exact products) was not asked for. It separates the two differences.
- Perturbed by 1e-6, all 13 M = 3 points return. At M = 5, D 50, 80, 92, 200 return; D 63.246, 120, 250 stop short
  (max |F| 2e-11 to 3e-12) and return from 1e-10 (`m5q_*`). D 320 and up at M = 5 and the grid set's D 500 were not
  perturbed.
- No M = 5 run with `--set=grid`.
- I left two D 1000 runs going after moving their files aside; they held two cores for up to 70 minutes before I
  stopped them by pid. I stayed within 6 processes.

## Wrong or stale in the repository

- SOFTWARE.md: the `solver/proof/review_354/` line was stale on the base branch. `make_doc_index.py write` changed it
  along with the count of `solver/factored_s/` (commit "docs: regenerate the folder list").

## Proposed findings row

> #1128: with Theorem A(M)'s projected truncation the two-series join tends to the theorem's zero at M = 3 and 5:
> fits from D >= 200 give L within 9e-6 of 2pi/omega*(M), slope within 0.1%. The grid join's other limit at M = 3
> comes mostly from aliasing. Numerical evidence.

## Proposed issue comment

> The join with every product projected (odd |mu| <= M, even |nu| <= M + 1) tends to Theorem A(M)'s zero: at M = 3
> and 5 the fits from D >= 200 give the limit of Delta within 9e-6 of 2pi/omega*(M) and the 1/n slope within 0.1%
> (numerical evidence; spreads over fit choices, not bounds). The grid join's different limit at M = 3 is mostly
> aliasing (1.565 to 1.615) and partly its two missing harmonics (to 1.6186). Code `solver/factored_s/join2_proj.py`,
> table `join2_proj.csv`, text in notes/FACTORED_FORM_S.md section 16, records `I1128-proj-mm5/`.
