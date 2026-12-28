# #1326: solutions 4 and 5 walked up to large D (mm5, 2026-12-24)

## Verdict

**Solution 4.** Its estimate at D = infinity falls inside Z2's window. The fixed verdict is still not met: the left-out
test misses its 1e-9 bar (worst 1.73e-9 at K 6), so the limit column is empty. This is numerical evidence that
solution 4 belongs to Z2.

| | Delta | A | w/w_inf |
|---|---|---|---|
| solution 4, estimate | 1.2986141345 | 4.939749 | 1.265883 |
| spread over K | 2.15e-7 | 8.9e-7 | (frequency 4.7e-6) |
| Z2 (M = 7) | 1.297545 | 4.935217 | 1.266926 |
| difference | +1.07e-3 | +0.092% | -0.082% |

Solution 4 lies above Z2 in Delta. Solution 3 lies 1.26e-3 below its own zero, so the two gaps have opposite signs.

**Solution 5** (the number for the search). An estimate, not a limit: the rows reach only D 200.

| | Delta | A | w/w_inf |
|---|---|---|---|
| K 6, the K with the smallest left-out miss | 1.228220 | 5.439382 | 1.338436 |
| middle of K 4 to 7 | 1.228269 | 5.439610 | 1.338382 |
| half spread over K 4 to 7 | 1.04e-4 | 4.9e-4 | (frequency 2.8e-3) |

By judgment (not a fit spread) Delta = 1.22822 +- 1e-5. The worst left-out miss is 5.09e-9 at D 105.

## Harmonic and M checks

| solution | change | D | change of Delta |
|---|---|---|---|
| 5 | harmonics 9 to 11, M 32 | 92 | -6.6e-9 |
| 5 | harmonics 9 to 11, M 32 | 105 | -7.5e-9 |
| 5 | harmonics 9 to 11, M 32 | 120 | -9.1e-9 |
| 5 | harmonics 9 to 11, M 32 | 200 | -6.4e-11 |
| 4 | harmonics 7 to 9, M 32 | 140 to 360 | 9e-11 to 4.5e-10 |
| 4 | M 32 to 48, third stage both | 250 | -4.0e-12 |

- Solution 5's kf 9 rows at D 92 to 120 are off by 7e-9 to 9e-9 from the harmonic cut. That is above its left-out miss,
  so the 1e-9 bar cannot be met with those rows.
- Fits with the kf 11 rows mix two cuts. With D 105 and 200 the miss is 2.33e-9; with D 92, 120 also it is 3.05e-8.
  A at K 6 stays within 7e-6 of the kf 9 fit in both.
- Solution 4's kf 9 rows use another tie table and still move up to 3.6e-9 in their last stage, so they check the rows
  to a few 1e-9 only. Its D 250 row moves +9.9e-11 in a third stage.
- **Solution 4's quotient-9 table failed its node check** (`ladder_high_q9.py`, rc 1: a left-out node off by 4.09e-4,
  bar 3e-4). At D 140 to 360 the kf 9 rows, where harmonic 9 is free, agree within 4.5e-10. D 425.1 to 1291 use
  extrapolated quotients and have no such check, and their effect there may be of the size of the 1.73e-9 miss.

## What is solved

- Solution 4: D 140, 170, 200, 250, 300, 360, 425.1, 519, 747, 896, 1291, and 1000. D 140 to 519 have harmonics to 7
  free; D 747 up have harmonics to 5 free, since the slope's refinement fails at kf 7 there. D 519 is left out of the
  fit (5.3e-12 off the curve).
- Solution 5: D 92, 105, 120, 140, 155, 170, 200 with harmonics to 9 free. D 185 solved to kf 7 only; D 212 and 250
  solved at lower stages only and crawled above them; D 82 did not solve.
- Solution 3 (known return): D 170, 200, 250, 300. PASS.

## Checks

All commands run in `hp/` with `~/Source/venv-1326t/bin/python`; `O` is `~/Source/out-1326hi`.

| command | exit | decisive line |
|---|---|---|
| `ladder_high_table.py $O --known=third_solution.csv` | 0 | 4 rows compared, 0 off by more than 1E-7 (worst 6.4e-10) |
| the same with `--mutate=row` | 1 | 4 rows compared, 4 off by more than 1E-7 |
| step 1 walk with `--mutate=left` | 1 | stopped at D 170 after 18 s |
| `ladder_high_table.py $O -o data/ladder_high_D.csv` | 0 | 120 rows |
| `ladder_high_limit.py --skip=519 --csv=data/ladder_high_D_limit.csv` | 1 | FAIL fourth 1.73e-9, FAIL fifth 5.09e-9 at K 6 |
| the same with `--mutate=point` | 1 | worst 9.8e-7 and 1.3e-6; solution 5's known control fails too |
| `ladder_high_smooth.py` | 0 | every judged point within 1.0e-7 of its curve |
| the same with `--mutate=point` | 1 | judged points off |
| `ladder_high_restart.py ... --shift=1e-4`, D 747, 1000, 1291 | 0 | back within 4.5e-14, 2.1e-14, 1.2e-14 |
| the same at D 747 with `--mutate=left` | 1 | not solved |
| `ladder_high_restart.py ... --shift=0.01`, D 140 to 250 | 1 | D 200 back within 7.2e-11; D 140, 170, 250 not solved |

The `$O/third_solution.csv` used by the first row is `run/third_solution.csv`, taken from origin/wip/i1326-third-solve.

Lints from the root: `wrap_prose.py --since origin/wip/i1326-curve`, `proof_status_lint.py`, `check_links.py`,
`check_csv_makers.py`, `make_doc_index.py write` and `check`, `solver/proof/check_la_sites.py`: all exit 0.

## Forecasts, scored

- Solution 4 limit: forecast 1.2962 (1.2950 to 1.2975), got 1.298614: outside. A 4.942, got 4.9397: inside. It also
  forecast a passing left-out test: wrong.
- Solution 5: forecast Delta 1.223 (1.210 to 1.235), A 5.45: both inside.
- The rest are scored in `forecast.md`.

## Not done

- Solution 5 above D 200 at kf 9, D 250 included (your last request). It solved at kf 7 (Delta 1.350919) and crawled at
  kf 9 again, |s| 5e-30 to 3.7e-29 with no fall. Stopped.
- Solution 5 at kf 11 at D 140, 155, 170: the path stalls at t near 1e-7. At D 155 `--inner=qd` stalls the same way.
- M 48 for solution 5: no point at t = 0 at D 200 or D 140. No result.
- M 48 for solution 4 at one D only (250), not three. M 64 gave no point.
- Solution 3 at D 300 with harmonic 13 free, and at D 1291 with kf 11,13 (left, as you said).

## Seen in the tools (t5's; not changed)

- A kf 9 stage started from an interpolated state crawls even between solved rows; `--kf=5,7,9,9` solved D 155.
- Two stages were not always enough: each further stage cut the change 15 to 30 times.
- Nothing wrong found in the notes.

## Branch

wip/i1326-highladder, from origin/wip/i1326-curve (ef3fef6e7). Code:
`hp/ladder_high_{walk,table,limit,q9,restart,smooth}.py`. Data: `hp/data/ladder_high_D.csv`,
`hp/data/ladder_high_D_limit.csv`. `git log origin/wip/i1326-curve..` lists the commits. Raw: `I1326-ladder/high/`.

## Proposed findings row

Numerical evidence (#1326): solutions 4 and 5 walked to D 1291 and 200. At D = infinity 4 gives Delta 1.298614,
A 4.93975, near zero Z2 (1.297545, 4.935217); its left-out miss 1.7e-9 is above the 1e-9 bar, so no limit is quoted.
5 predicts a zero near Delta 1.22822, A 5.4394, w/w_inf 1.3384.

## Proposed issue comment

Solutions 4 and 5 are walked up in D, to 1291 and 200. Solution 4's estimate at D = infinity is Delta 1.298614 and
A 4.93975, within 1.1e-3 and 0.1% of zero Z2, but its left-out test misses the 1e-9 bar by 1.7 times, so it is not
quoted as a limit. Solution 5 points to a zero near Delta 1.22822, A 5.4394, w/w_inf 1.3384.
