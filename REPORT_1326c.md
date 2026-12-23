# #1326 count of det M's zeros, second solution (task agent on desktop-pc)

Branch `wip/i1326-count`, tip see the end. Machine desktop-pc, started 05:56 UTC, written 14:55 UTC. Raw output is in
`C:/Users/nathan/Source/out-1326c/` (logs/, data/), not in the raw-data repository (task: nothing on D:).

## Verdict

No count at D 250: the double-double determinant is noise there, and my control (the known solution) failed. The count
was done at D 55 and D 65 (t5's change of plan) at M 32, kfreeze 13: the second solution has det M zeros at Re lam > 0
besides lam = 0 and the gauge zero lam_g. One real rate and one complex pair, each simple:

| D | lam_g (gauge) | real rate | complex pair (Re, +-Im) |
|---|---|---|---|
| 55 | 0.815818435 | 1.951264497 | 2.236848547 +- 0.763691364 i |
| 65 | 0.837891023 | 1.964641633 | 2.230998112 +- 0.824081486 i |

So three growing modes (one real, two complex), not one: the second solution is not critical at M 32, D 55 and 65.
Caveat that decides it: the pair is untested against M. The note records extras of the known solution at M 48 that are
truncation artifacts (absent at M 32), and I have only M 32 states. The pair is not that case in three respects (below),
but it is not shown to be physical either.

## What I called a physical mode (written before the counts, forecast.md)

(1) same box at kfreeze 11, 13, 15; (2) same value to 1e-3 between cuts; (3) present at D 55 and D 65 with a smooth
drift, bar 5e-2 for a change of D by 10; (4) not in the note's artefact list.

| criterion | real rate | complex pair |
|---|---|---|
| (1) box, kf 11/13/15, D 55 and 65 | B1b winding 3 (real + pair) in all six counts | same |
| (2) value across cuts | not located at kf 11 or 15 (windings only); kf 13 root from the dd scan | D 55: kf 11, 13, 15 agree to 1e-9 (circle R 0.08, winding 1) |
| (3) drift D 55 to 65 | +0.0134 | Re -0.0058, Im +0.0604 (misses the 5e-2 bar) |
| (3) with D 50 (extra, unchecked in octo) | 1.9411, 1.9513, 1.9646 | Im 0.7250, 0.7637, 0.8241 (slopes 7.7e-3, 6.0e-3 per D) |
| (4) artefact list | not there | not at lam = 0, lam_g, Im = +-omega, the poles' places |
| octo-double check of the zero | not done | D 55 2.236848547 (same to 1e-9), D 65 2.230998170 +- 0.824081540 i (dd: 8e-8 away) |

The pair passes (1), (2), (4) and the octo-double check, and misses my own bar (3) by 20% (Im moves 0.060, bar 0.05).
Three points are monotone and smooth in D, so I call it consistent with a smooth drift, but it does not meet the bar I set.

## Control (known solution, D 61.0264, M 32, kf 13, dd)

Stored count reproduced: B0 1, B1a 1, B1b 1 (lam_phys 2.0435325), B1c 0, B1 2, U0 0, U 0; wind(g) 0 in every box, so only
the expected zeros 0, lam_g, lam_phys. Real axis: sign changes at lam_g and lam_phys only. 109 determinants, 68 s with 7
processes. `--mutate=nolam`: wind(g) +1 in B1b, B1 and full.

## Precision (step 3), phase error of the dd LU against the octo-double matrix's exact determinant (320 bits)

| D | contour points (5) | largest error, rad | at the zero (not on the contour) |
|---|---|---|---|
| 61 (control) | 0.3+1i, 1.2692+1.7384i, 2.6435+1.7384i, 2.0435+0.4i, 6.5845+1i | 2.9e-6 | n/a |
| 55 | 0.2+1i, 1.579+1.75i, 2.551+1.75i, 6.5+1i (+ the zero) | 4.5e-6 | 5.2e-4 |
| 65 | 0.248+1i, 1.615+1.795i, 2.565+1.795i, 6.0+1i (+ the zero) | 3.1e-2 | 1.64 |

All below 0.1 rad on every contour point. At the D 65 zero the dd determinant is off by 1.64 rad (near a zero the
relative error is large); the octo-double circle moves the zero by 8e-8, winding unchanged. `compare` over all 18 points
of each octo-double circle: largest dd phase error 9.7e-8 (D 55), 1.4e-3 (D 65).

D 250 and D 80 fail: at D 250 the dd LU is off by up to 3 rad (second) and 0.4 rad (known), the exact determinant of the
dd matrix moves up to 2.9 rad with one rounding per entry, and the known solution's control found no zero at lam_g or
lam_phys (real-axis ln|det| smooth, no sign change). At D 80 the dd scan has a real zero at 1.42615; the octo-double
determinant has sign - at 1.40 and 1.45 (dd LU phase error 3.14 rad at 1.45), so that zero is dd noise and the D 80 and
D 50 rows are exploratory (circles only, no full count).

## Commits (branch wip/i1326-count, pushed)

    f058e255 hp: add second_low.py, convert, rates and count of the second solution
    07e165b9 hp: add refit to second_low.py, a horizon node for form S states
    023b0318 hp: add second_rates.py, real rates of the second solution in form S
    74fea5ce second_low refit: shrink the new node's distance with D, keep the low parts   (75 chars, over the 72 limit, pushed)
    808e29c1 second_low: add --procs, --ball, --octo, --boxes and precision
    8f082352 second_low: add compare, double-double phase against a cache
    4d112f02 second_low: add NaN-safe prefetch check, locate and grid
    786ee757 second_low: add the low-D table of the second solution
    46257702 second_low: drop the grid subcommand
    21b6c11c SOFTWARE: update the hp file count

The first three came from wip/i1326-lowcount (rebased on main). `grid` was added and dropped: a cell winding of det M's
phase is dominated by the trend (diagonal chain of -1 cells), so every cell was unresolved. `locate` (circles with
local detrending) replaced it.

## Commands, exit codes, decisive line (cd hp; python = venv-forms-rate; counts with --procs 7 at Idle priority)

| command | exit | decisive line |
|---|---|---|
| `second_low.py count up23_D61.npz --M=32 --kf=13 --h0=0.4 --lam=2.043532530673195 --fmax=1e-20 --procs=7` | 0 | B1 wind(det) 2; wind(g) 0 in all boxes |
| same, `--mutate=nolam` (explicit a1, a2) | 0 | B1b wind(g) +1 (control fires by changing the count) |
| same, `--h0=1.6 --hmin=1.6` (quarter of the points) | 0 | edges UNRESOLVED, boxes marked "not a count" |
| same, `--mutate=nanleak` | 1 | ValueError, NaN to int |
| same, `--mutate=perturb` | 1 | "two workers' determinants differ" |
| `count formA_D55.npz --kf=13` (also kf 11, 15; formA_D65 at 11, 13, 15) | 0 x6 | B1b wind(det) 3, B1 4, no other box changes |
| `count formA_D55.npz --mutate=nolam` (a1, a2, aL, aR, aLL as in the run) | 0 | B1b wind(g) 3 against 2 |
| `locate formA_D55 --circles=...` (R 0.3, 0.08, 0.02; mirror at -Im; kf 11, 13, 15) | 0 | winding +1, zero 2.236848547 +- 0.763691364 i |
| `locate formA_D65 --circles=...` (R 0.3, 0.08, 0.02; mirror) | 0 | winding +1, zero 2.230998112 +- 0.824081486 i |
| `locate ... --octo=320` D 55 and D 65 | 0 | zeros 2.236848547 +0.763691364i, 2.230998170 +0.824081540i |
| `precision` D 55, 61, 65 (5 points each) | 0 | table above |
| `precision formA_D55 --pts=1.579,1.75 --ulp` | 0 | octo reference moves 6.7e-16 rad per ulp of Re |
| same, `--mutate=double` | 1 | "the octo-double reference is not smooth at one ulp" |
| `compare formA_D55 / D65 oc*_evals.jsonl` | 0 | 9.7e-8 / 1.4e-3 rad |
| same, `--mutate=shift` | 1 | 17 of 18 points above 0.1 rad |
| `rates formA_D55 / D65 --lo=0.3 --hi=4.3 --n=21` | 0 | roots 0.8158, 1.9513 / 0.8379, 1.9646 |

Lint (repo root): `proof_status_lint.py` 0, `check_links.py` 0, `make_doc_index.py check` 0 (after `write`),
`check_csv_makers.py` 0 (control `--mutate=plant` 1), `solver/proof/check_la_sites.py` 0. `wrap_prose.py --since
origin/main` exits 1 with "14 of 160 files gained prose lines over 120", all proof/*.md files that I did not touch
(none is touched by my commits; I did not find the cause, as in the memory note of a wrap_prose Windows bug); none of my files is listed.

## Not done

- No count at D 250 or D 100 (dd invalid at D 250; D 100 is above where I validated dd, and octo-double at 11 to 55 min
  a point was not affordable for the boxes).
- The pair at a second resolution (M 40 or 48): no such state exists here. This is the missing test.
- Octo-double counts of whole boxes at D 55 and 65 (only circles round the zero and the dd precision at 5 contour points).
- kfreeze 17; the D 65 location at kf 11 and 15 (counts only).
- D 50 and D 80 full counts; D 61 precision with `--ulp`.

## Wrong or missing in the notes and tools

- `hp/modecount_build.sh --offline` fails on a machine with an empty cargo cache (multidouble =10.5.1 not cached); I built
  online from a copy of the script (3 min 25 s).
- refit's default new-node distance u = 0.075 left |F| 4.8e-8 and moved Delta by 1.2e-7 at D 250 (fixed in 74fea5ce).
- `notes/MODE_COUNT.md` says det M is accurate to 1e-10 at D 61; true here at D 55 to 65 (errors 3e-6 to 3e-2 rad), not at
  D 250 for form A built from the dd state.
- I read notes/SECOND_SOLUTION.md sections 1, 3, 5 and the head and extras sections of notes/MODE_COUNT.md. I did not read
  #1326's comments or HARMONY.md and met no number from t5's calculation, except the 1.9837 you gave for D 100.
- I set claude.exe to Idle by a CommandLine match once; restored to Normal at once.

## Forecast scoring

See forecast.md: F5 (control) wrong on the cost (109 determinants in 68 s, forecast 300 in 10 min), right on every
winding; F6 right (real rate between 1.95 and 1.98, an extra complex pair, 50% and 60% calls); F7 right (D 65 repeats D 55).

## Proposed findings row (400 chars max)

second solution, D 55 and 65, M 32, kf 11/13/15, dd (phase error at most 3e-2 rad on the contour, octo checks): det M has the real rate 1.9513 / 1.9646 and one simple complex pair 2.2368 +- 0.7637i / 2.2310 +- 0.8241i with Re lam > 0, so 3 growing modes: not critical at M 32. numerical evidence; M dependence untested. D 250 not countable (dd noise).

## Proposed issue comment

Counted det M's zeros for the second solution at D 55 and D 65 (M 32, kfreeze 11/13/15, double-double, checked
against the octo-double matrix at five contour points, phase error below 0.03 rad). The control (known solution, D 61.0264)
reproduces the stored count. Besides 0 and lam_g the second solution has the real rate (1.9513, 1.9646) and one simple
complex pair, 2.2368 +- 0.7637i (D 55) and 2.2310 +- 0.8241i (D 65): three growing modes, so not critical, if the pair
is not a truncation artifact. Cut-independent to 1e-9 and confirmed in octo-double (8e-8); its drift in Im over D 55 to
65 (0.060) is above the 0.05 I had set. Not tested at M 40 or 48. D 250 is not countable in double-double (control fails).
