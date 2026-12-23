# REPORT: a converged M = 5 join (#1128), macmini-m5-pro

## Verdict
M = 5 converges: max|F| <= 8.2e-76 at 26 D from 50 to 500, with quadratic last steps and a 1e-6 perturbed start
returning (numerical evidence). The smallest singular value does not keep n^-3 on these D: sigma_min/E falls like
n^-3.6 on average (3.89 on D 50..120, 3.45 on D 200..500; M = 3 stays at n^-3 with an oscillating factor), and whether
it reaches 3 at larger D is open.

The task's pass line "Delta within the prediction's error" is NOT met, because the prediction is wrong here: it
already fails at M = 3.

## The method that works
Take a point, v = its unit residual, and walk mu from -|r| to 0 in H(a,1) + mu v = 0 (`solve`); Newton at 420 bits.
Steps in D by secant in 1/n (`ladder`). The first point came from M = 3 by coupling continuation, then the bordered
path, then the walk.

## Numbers (solver/factored_s/join2_m5.csv; M = 3 from join2_band.csv)
| D | 50 | 63.246 | 80 | 120 | 200 | 500 |
|---|---|---|---|---|---|---|
| Delta M=5 | 1.695516 | 1.659463 | 1.631803 | 1.598360 | 1.572938 | 1.551259 |
| Delta M=3 | 1.777352 | 1.727810 | 1.690648 | 1.646201 | 1.612427 | 1.583410 |
| sigma_min n^3/E M=5 | 3.15e-5 | 2.36e-5 | 1.89e-5 | 1.38e-5 | 1.04e-5 | 6.80e-6 |
| sigma_min n^3/E M=3 | 0.850 | 1.313 | 1.145 | 0.930 | 0.961 | 0.716 |

Fit windows are fit choices, not error bars.

## Commits (branch wip/i1128-m5, from origin/main 4cbdb6ab)
`git log --oneline origin/main..wip/i1128-m5`: d7dba89f through b196936e, then this report's commit. Files:
solver/factored_s/join2_m5.py, join2_m5.csv, join2_m5_valley.csv, notes/FACTORED_FORM_S.md section 15, SOFTWARE.md
(generated folder count).

## Commands and exit codes
O = /Users/nathan/Source/out-1128m, R = O/raw/I1128-band-sprite. All run from the worktree with
`~/Source/venv-1128m`, one thread, nice 19. Script: solver/factored_s/join2_m5.py.

| command | exit | decisive line |
|---|---|---|
| `join2_band.py sweep --M=3 --Ds=120 --from=R/m3a_D200_M3_xl0.7.json --out=O/repro_m3` | not logged | 10 z strings equal to the stored ones, max\|F\| 7.8e-105 |
| `solve --from=O/f5_D120_ckpt.json --D=120 --expect=O/s_D120.json` | 0 | max\|F\| 3.6e-105, Delta difference 0.0 |
| `ladder --from=O/s_D116.json --from2=O/s_D120.json --Ds=110,104,98,92,86` | 0 | all converged |
| `ladder` from down_D86, down_D92, Ds=80,72,63.246,56,50 | 0 | all converged |
| `ladder` from s_D128, s_D122, Ds=135,...,200 | 0 | all converged |
| `ladder` from up_D200, up_D186, Ds=230,270,320,400,500 | 0 | D 500: max\|F\| 2.6e-81 |
| `joins --from=O/s_D120.json` (also down2_D50, up2_D320, M 3 repro) | 0 | max\|F\| <= 1.3e-64 at x_l 0.65, 0.75 |
| `joins --from=O/up2_D500.json` | 1 | 1.1e-51 at x_l 0.65: point stopped at 2.6e-81 |
| `joins --from=O/up2_D500.json --polish=1e-100` | 0 | 9.4e-95 |
| control `joins ... --mutate=delta` (D 120; D 500 polished) | 1, 1 | 3.4e-27; 1.4e-3 |
| control `solve` M 3, R/m3a_D108.432 to D 120 | 0 | Delta difference 0.0 |
| control same, `--mutate=coupling` | 1 | Delta off 0.0093 |
| control `ladder` M 3, from D 108.432 and 97.98, Ds=120 | 0 | Delta difference 0.0 |
| control `solve --from=O/s_D120.json --mutate=coupling` (M 5) | 1 | Delta off 0.53, max\|F\| 1.6e61 |
| control `couple --border` M 3 (e1) / `--mutate=coupling` (e2, e3) | 0 / 1, 1 | e2: Delta 1.4687 |
| `hold --M=3 --D=300 --Dl=1.596` (control) / `--mutate=centre` | 0 / 1 | reaches the stored Delta |
| `hold --M=5 --D=300` (default Delta; `--Dl=1.596`) | 1, 1 | max\|F\| 7.9e-8; 1.8e-8 |
| `tail` at the stalled D 120, 200 / `--mutate=none_longer` | 0, 0 / 1 | F changes 6e-9, 2e-10 of max\|F\| |
| `weak` at stalled D 200; D 120; control M 3 perturbed | 0; 1; 1 | share of \|F\| 0.999; 0.49; 0.0006 |
| `join2_m5.py csv`, `valley` (commands in the docstring) | 0, 0 | 35 and 290 lines |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py` | 0, 0 | 0 lines; 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | check: pass |
| `check_csv_makers.py`; `check_la_sites.py` (solver/proof) | 0, 0 | 0 left |

No script needs an 80-bit long double (all gmpy2/mpmath).

## Forecast, scored (forecast.md)
"No route reaches 1e-60" (65%): wrong. Delta at D 120 "1.65 +- 0.08": 1.598, inside. M = 4: did not converge.
The D 230..500 ladder ran without a written forecast: missed.

## Not done, and limits
- Uniqueness. A walk from the stalled m5f_120 point ran toward Delta 1.587 with sigma_min ~ 0.021 |mu|; Newton stops
  at 7.5e-10. Not a solution, and it suggests a nearby singular point of the walk's family.
- D above 500, M = 7, a reason for the power, a D-uniform statement. M = 2 and 4 did not converge.
- No second implementation: every check uses join2_mp.py's series. `joins` changes x_l, ks and K only.
- The first point's chain from M = 3 has resumed runs from intermediate checkpoints, so no single command repeats it.
  `solve` from f5_D120_ckpt.json does repeat the point.
- Records, logs and checkpoints (3.1 MB) are only in /Users/nathan/Source/out-1128m on this machine, not in the
  raw-data repository. The CSV commands need that folder.
- k_D120.json came from a scratch script (out-1128m/scratch/mucont.py), the prototype of `solve`.

## What reads differently in the notes (not edited)
- FACTORED_FORM_S.md 12.5, 14's verdict and 14.5 say no M = 5 point converged: section 15 supersedes them. The note's
  top "Verdicts" list has nothing on section 15.
- 14.6's command block has its lines joined (re-wrapped); they do not run as written, and `dump`'s line would pass
  "python3 join2_power.py" as arguments. Present on origin/main.
- The task's premise: the D = infinity zero with its 1/n slope does not describe the finite-D join up to D 1000, at
  M = 3 (n(Delta - 2 pi/3.88177) = 9.5, 3.3, -6.7, -45 at D 30, 120, 300, 1000; slope 9.89) or at M = 5.

## Proposed findings row
M = 5 join (#1128) converges at 26 D, 50 to 500 (max|F| <= 1e-75), by walking the start's residual to zero.
sigma_min/E falls like n^-3.6 there, the power easing from 3.9 to 3.45; M = 3's n^-3 is not kept by D 500.
Delta(5) - Delta(3) is -0.08 to -0.03. The D = infinity 1/n slope does not describe these D (nor M = 3).
Status: numerical evidence.

## Proposed issue comment
M = 5 now converges (numerical evidence): 26 D from 50 to 500, max|F| <= 1e-75, perturbed starts return, and the
points also join at x_l 0.65 and 0.75 with longer series (checked at D 50, 120, 320, 500). The route: follow the
start's residual multiple to zero, then step in D by a secant in 1/n. The smallest singular value over E does not keep
n^-3 as measured: n^-3.6 on average, easing to n^-3.45 on D 200..500. Delta(M=5) is 0.03 to 0.08 below Delta(M=3), so
Delta is not converged in M there. The D = infinity 1/n prediction fails already at M = 3. Open: whether the power
reaches 3 above D 500, uniqueness, M = 7. notes/FACTORED_FORM_S.md section 15.
