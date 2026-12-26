# Solutions 8 and 9 below D 46 (#1326)

## Verdict

Solutions 8 and 9 go on from D 46 down to D 19.  Every row has its M step, J step, a step and leave-one-out miss below
1e-6.  At D 20 Delta is 3.460989873458 (8) and 3.650095546557 (9).  At D 19, the last, it is 3.618384627614 (8) and
3.825543982196 (9).  The walks stopped at the cap (8 hours, extended to 22:30 UTC), not at a wall.

Delta is numerical evidence.  The four misses are: M against M - 8, J against a J at least 15% lower, a against a -
0.002, and the polynomial in x = 1/(D - 2) through the 8 nearest other points, 6 for each solution's lowest row (your
rule).  Seven early rows (8 at D 37 and 34, 9 at D 43 to 31) have a J step over 9.5 to 13% only, and you took them on
it.  All rows come from one program, so no row has an independent check.

The limit below D 25 is J, the number of series terms: 1120 for 8 and 1600 for 9 at D 19, growing by 100 to 220 per unit
of D.  A point at D 20 takes 1.4 and 2.2 hours on this laptop, so D 9 needs a faster solver or a better map, not more
time here.

## Rows

Solution 8

| D | Delta | M | J | J below | a | M step | J step | a step | leave-one-out | point, s |
|---|---|---|---|---|---|---|---|---|---|---|
| 43 | 2.066836368341 | 57 | 300 | 260 | 0.03157 | +3e-08 | +7e-09 | -1e-10 | +3e-09 | 765 |
| 40 | 2.147721621557 | 57 | 300 | 260 | 0.03157 | +7e-08 | +4e-07 | +8e-10 | -1e-09 | 557 |
| 37 | 2.243269829806 | 57 | 340 | 300 | 0.03357 | +2e-07 | +1e-09 | -1e-10 | +3e-09 | 894 |
| 34 | 2.357893851948 | 57 | 380 | 340 | 0.03357 | +4e-07 | +1e-07 | -1e-10 | -7e-10 | 2440 |
| 31 | 2.497972851158 | 65 | 500 | 420 | 0.0468 | -2e-10 | +0e+00 | +0e+00 | -1e-09 | 1542 |
| 28 | 2.673078525530 | 65 | 440 | 380 | 0.0512 | -6e-09 | -2e-11 | +1e-13 | +1e-09 | 872 |
| 26.4082 | 2.785039066962 | 65 | 520 | 440 | 0.0502 | -2e-08 | +1e-11 | +4e-14 | -2e-09 | 1970 |
| 25 | 2.898241828339 | 65 | 520 | 440 | 0.0509 | -8e-08 | +3e-07 | -2e-12 | +3e-09 | 1584 |
| 24 | 2.988310514742 | 65 | 660 | 560 | 0.0509 | -2e-07 | -9e-13 | +7e-15 | -2e-09 | 1774 |
| 23 | 3.087855799876 | 65 | 660 | 560 | 0.0509 | -5e-07 | +4e-08 | +1e-12 | +3e-09 | 1866 |
| 22 | 3.198448536374 | 73 | 740 | 640 | 0.0509 | -1e-08 | +2e-08 | -2e-12 | -6e-09 | 3022 |
| 21 | 3.322023479089 | 73 | 860 | 740 | 0.0509 | -3e-08 | +6e-09 | -1e-13 | +2e-08 | 3745 |
| 20 | 3.460989873458 | 73 | 980 | 840 | 0.0509 | -7e-08 | +2e-08 | -3e-12 | -8e-08 | 5033 |
| 19 | 3.618384627614 | 73 | 1120 | 960 | 0.0509 | -2e-07 | +6e-08 | -3e-11 | +6e-08 | 6327 |

Solution 9

| D | Delta | M | J | J below | a | M step | J step | a step | leave-one-out | point, s |
|---|---|---|---|---|---|---|---|---|---|---|
| 43 | 2.109659298955 | 65 | 340 | 300 | 0.03 | +2e-09 | -9e-08 | -1e-09 | +3e-10 | 662 |
| 40 | 2.198170900703 | 65 | 380 | 340 | 0.03 | +8e-09 | -1e-07 | -2e-11 | +1e-09 | 1022 |
| 37 | 2.302895902399 | 65 | 420 | 380 | 0.032 | +3e-08 | -3e-08 | +3e-09 | -1e-09 | 914 |
| 34 | 2.428756291396 | 65 | 460 | 420 | 0.032 | +1e-07 | -9e-08 | -7e-09 | +9e-09 | 1042 |
| 31 | 2.582882699202 | 65 | 420 | 380 | 0.046 | +6e-07 | -2e-08 | +2e-09 | -9e-09 | 1052 |
| 29 | 2.706420076339 | 73 | 520 | 440 | 0.0497 | +6e-09 | -7e-10 | +7e-14 | +3e-09 | 1951 |
| 27 | 2.851700759030 | 73 | 580 | 500 | 0.0499 | +9e-09 | -3e-09 | +4e-12 | -4e-09 | 1682 |
| 25 | 3.024992568035 | 73 | 680 | 580 | 0.0499 | -3e-08 | +2e-08 | +3e-11 | +1e-08 | 1876 |
| 24 | 3.124786765157 | 73 | 760 | 660 | 0.0499 | -2e-07 | +2e-09 | +2e-11 | -6e-09 | 1611 |
| 23 | 3.235200566202 | 73 | 880 | 760 | 0.0499 | -6e-07 | -4e-10 | +3e-12 | +9e-09 | 2818 |
| 22 | 3.358008253315 | 81 | 960 | 820 | 0.0499 | -3e-08 | +5e-08 | +3e-11 | -1e-08 | 2829 |
| 21 | 3.495397514611 | 81 | 1060 | 920 | 0.0499 | -8e-08 | +3e-07 | +7e-11 | +4e-08 | 3565 |
| 20 | 3.650095546557 | 81 | 1380 | 1200 | 0.0499 | -2e-07 | -3e-11 | +2e-13 | -2e-07 | 7959 |
| 19 | 3.825543982196 | 81 | 1600 | 1380 | 0.0499 | -5e-07 | +6e-10 | +5e-13 | +3e-07 | 9611 |

`solver/inner_conv/data/nodes_eight.csv` and `nodes_nine.csv`, rows of kind `low`.  `nodes_eight_a.csv` and
`nodes_nine_a.csv` hold the miss against a.

**D 19, the lowest rows.**  A miss at the end of a row is an extrapolation, and its weights add up to 149 with the 6
nearest points, 341 with 7 and 717 with 8 (solution 9), so the errors of 1e-9 to 2e-7 in the rows above grow with them.
9 at D 19 misses by 3.2e-7 with 6, 1.1e-6 with 7 and 2.0e-6 with 8; it is in the table on your decision, by the 6-point
rule.  Its M step is M 81 less M 73 at J 1200, not at the row's J 1600; its J step, from J 1380, is 6e-10 and its a step
5e-13.  The same note is in the header of `nodes_nine_a.csv`.

## Commits

Branch `wip/i1326-s89-low`, from origin/main 576573fcb.  `git log --oneline origin/main..` lists them; the tip before
this report is 6ecca9dbd.

## Commands and exit codes

Run from the worktree's root with `venv-i1326u`'s python; `O` is `C:/Users/nathan/Source/out-1326s89`, `S` is
`solver/inner_conv`.

| command | exit | line |
|---|---|---|
| `python O/ctl.py` (8 at D 46, M 57, J 340, a 0.02957, from D 50) | 0 | PASS Delta 1.997465128174, off by +3.8e-13, 148.6 s on 3 threads |
| `O/walk8.cmd`, `O/walk9.cmd` (`series_low_a.py walk`, started by `O/start.ps1`) | stopped by me at the cap | one line per point in `walk8.log`, `walk9.log` |
| `python O/finish9.py J`, `python O/finish9.py a`, `python O/fin9row.py` (the last two solves of 9 at D 19, started by hand, and its record) | 0 | D 19: counts True |
| `python S/series_low_a.py rows 8 O/walk8 --csv=S/data/nodes_eight.csv --above=46:1.997465128174,50:1.918980607575 --check` | 0 | PASS: 14 low rows of solution 8 |
| the same for 9, `--above=46:2.033855911566,50:1.948220176121` | 0 | PASS: 14 low rows of solution 9 |
| both with `--mutate=jump`, `--mutate=step`, `--mutate=loo` | 1 each | the mutated point drops out or misses |
| both with `--mutate=low` (D 19 shifted by 5e-6) | 1 each | 13 low rows: the 6-point miss is 5.1e-6 (8), 5.3e-6 (9) |
| `python S/series_low_a.py ascan O/scan 9 31 none --J=1 --a= --ref=0:1 --csv=S/data/nodes_nine_a.csv --walk=O/walk9 --check` | 0 | PASS |
| `python S/series_low_a.py ascan O/scan 8 40 none --J=1 --a= --ref=0:1 --csv=S/data/nodes_eight_a.csv --walk=O/walk8 --check` | 0 | PASS |
| both with `--mutate=miss` | 1 | differs from what is made from the records |
| `python wrap_prose.py --since origin/main` | 0 | no long lines |
| `python proof_status_lint.py`, `python check_links.py` | 0 | pass |
| `python make_doc_index.py write`, then `check` | 0 | the index counts `series_low_a.py` |
| `python check_csv_makers.py` | 0 | every CSV has a maker |
| `python check_la_sites.py` in `solver/proof` | 0 | pass |

## What the walks learned

- **a has a window.**  At M 33, J 340, solution 9 at D 31 misses by -1.9e-3 at a 0.038, -1.5e-5 at 0.047 and +3.7e-3 at
  0.050; a 0.032 finds a wrong root.  Solution 8 at D 25 with a 0.0563 has coefficients of 5e3 at power 380.  The walks
  take min(quadratic fit, 0.95 of -2 Re u_*), and below D 29 a fixed 0.0509 (8) and 0.0499 (9).
- **0.88 of -2 Re u_* is too small at low D.**  At D 25, M 33, J 340, solution 8 reads 2.9533 at a 0.0472 and 2.8942 at
  0.0525 (row: 2.8982).
- **Too small a J gives another root, not a rough value.**  At D 23 the solves at J 440 (8) and 580 (9) converged 0.39
  and 0.35 above the row, with a residual like any other.  The driver now gives up on a solve more than 0.05 from the
  8-point prediction.
- **The J step falls fast once J is near enough.**  Solution 9 at D 25: 2.4e-4 from J 500 to 580, then 2e-8 from 580 to
  680.
- **Never re-expand a float64 state to a larger a.**  The high powers become rounding noise, and cutting them drops
  terms of size 1e2 to 1e4.  Below D 25 the lead-in at small M fails; the guess is instead the extrapolation of states
  within 3% in a, with omega from the prediction.
- **The Newton step has a rounding floor** (5e-11 at M 57, 8e-9 at M 65, a near 0.05).  At the tolerance 1e-12 converged
  solves were thrown away.  The walks now stop at your 1e-6.
- **Solution 9 needs more harmonics than 8.**  M 33 is 1.2e-2 off at D 31 and 3e-2 off at D 29.  It runs at M 81, the
  most the walk takes, from D 22; its M step is 3e-8, 8e-8, 2e-7 and 5e-7 at D 22 to 19, so at that rate it passes 1e-6
  at D 18 and 9 needs a larger M there.

## Not done

- D below 19.  The next points take 2 hours or more each.
- A second a was tried at every row, but the miss against a was mapped at one D for each solution only.
- The fit a(D) holds down to D 29; below it a is the cap, not a fit.
- No cross-check by a second solver.

## Wrong, or worth fixing, elsewhere

- On Windows, `ladder_newton_n.cpp` built against gmpy2's MPFR crashes (0xC0000409) after converging: `mpfr_fprintf`
  hands this program's `FILE*` to a DLL with another C runtime.  A shim that prints through `mpfr_snprintf` and `fputs`
  fixes it (raw `inc/win_shim.h`).
- `series_low.py` calls `/usr/bin/time -l`, which Windows lacks.
- I ended a solver of my own walk by wrapping a scan in Git Bash `timeout` (exit 143).  Only that solve was lost.

## Raw

choptuik-large-d-raw, folder `I1326-s89low-surface/`: walk records, solver logs, the value state of each point, scans,
the control, forecasts.

## Proposed findings row

[numerical evidence] Solutions 8 and 9 continue from D 46 to D 19 with the series in v = u/(u + a): Delta(19) =
3.618384627614 and 3.825543982196.  a stays under -2 Re u_*.  J grows by 100 to 220 per unit of D (1120 and 1600 at D
19); too small a J finds a root 0.4 off.

## Proposed issue comment

Solutions 8 and 9 now have rows down to D 19 (they ended at D 46).  At D 19: Delta = 3.618384627614 (8) and
3.825543982196 (9), with M, J, a and leave-one-out misses below 1e-6 (the lowest row is left out of its 6 nearest rows).
The series needs 1120 and 1600 terms there and a point takes hours, so going much lower needs a faster solver.
Numerical evidence; one program.
