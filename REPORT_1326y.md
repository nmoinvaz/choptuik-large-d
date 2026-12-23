# #1326: the third echoing solution at D = infinity (mm5, 2026-12-23)

## Verdict
**Confirmed by #1027's rule (numerical evidence): Z1 is a third zero, and Z2 is a fourth.** Both pass the task's bars at
M = 7 at xi1 0.10 and 0.12, and Z2 also passes the three criteria below, written before its result.

The M = 3 count is finished: 1135 points, no unvalued cell, two winding cells in the box (at Z1 and Z2), REFINE left
on 0.04% of the area.

## What Z2 at M = 7 must show to count (written 07:50 UTC, before the restarted tunes gave a result)
Already seen when writing this: one Newton step from a tuned point lands at (4.935217, 1.266928) at both radii,
|F7/F5| = 0.106 at that tuned point, and det dr1/d(A, w) > 0 in a fit of the tuned points. 1 and 2 are the task's bars.
3 is mine.
1. Solved: a full Newton step of at most 1e-8 at a tuned point (inner step at most 1e-20) at xi1 0.10 and 0.12, the two
   zeros within 1e-6. A step that stalls above 1e-8 is a floor, reported with the condition number.
2. #1027's rule: |F7/F5| up to 0.2 (0.2 to 0.3 undecided), |F5/F3| under 0.3, and a shift M 5 to 7 below the M 3 to 5
   shift 0.136.
3. The same zero as at M = 3 and 5: |F3 (M 7) - F3 (M 5)| below |F3 (M 5) - F3 (M 3)|, F5 moving from M 5 to 7 by
   less than 0.3 |F5|, and index +1 (det dr1/d(A, w) > 0) as in its M = 3 and M = 5 cells.

## Results

| quantity | Z1 | Z2 |
|---|---|---|
| M = 3 (A, w/w_inf) | 4.3241998, 1.1262555 | 5.0036162, 1.4036515 |
| M = 5 | 4.3617397, 1.1955292 (sprite) | 4.9449048, 1.2812043 |
| M = 7 | 4.3591215184, 1.1855918358 | 4.9352174079, 1.2669262207 |
| \|F5/F3\| at M 7 | 0.097 | 0.106 |
| \|F7/F5\| | 0.096 | 0.106 |
| shift M 3 to 5 | 0.079 | 0.136 |
| shift M 5 to 7 | 0.010 | 0.017 |
| Delta* = 2 pi/omega*, M = 7 | 1.386560 | 1.297545 |
| Delta*, M = 5 | 1.375034 | 1.283085 |

The change of Delta* from M 5 to 7 (+0.0115, +0.0145) is the truncation's movement, not an error bar.

Full Newton steps (the distance to the zero of the linearization, not a bound):

| radius xi1 | Z1 | Z2 |
|---|---|---|
| 0.12 | 2.1e-13 | 3.4e-11 |
| 0.10 | 1.4e-10 | 3.4e-11 |
| zeros of the two radii apart (point plus step) | 4.5e-19 | 4.3e-21 |

Z1's two radii are two separate `locate` runs. Z2's are not: the 0.12 run is at the 0.10 run's (A, w), started from its
harmonics. It evaluates that point a second time and does not search again. It converged in 2 evaluations, so no half
steps were needed. The full 8x8 Jacobian at Z2 has condition number 1.04e24 (0.10) and 1.05e24 (0.12); no step
stalled above 1e-8.

Z2 against the criteria: 1, met. 2, met (0.106, 0.106, 0.017 < 0.136). 3, met: |F3(M7) - F3(M5)| 0.0090 < 0.0742, F5
moves 0.054 |F5|, det dr1/d(A, w) = 1.0e-59 > 0 at xi1 0.10. The index is from differences of three tuned points at
0.10. r1 is scaled by about 1.3e8 between the radii, so it has no index at 0.12 from the records at hand.

## Commits (branch wip/i1326-third7)
- 1c8cb262 third_zero.py: do not value a point whose record can't be read
- 9aaf9736 third_zero: check one stored point, let points take a process file
- f4b5c9ee third_zero: ask for every missing midpoint and quote the cell reasons
- 11c55bb7 third_zero: finish the M = 3 count, no cell left unvalued
- 05eeb063 third_zero: add the M = 7 verdict and report a failed locate
- 8df5a6cd software: count third_zero.py in the folder list
- 15cca53c third_zero: refuse a verdict on a zero with untuned harmonics
- 80027fb1 third_zero: judge untuned harmonics by the inner Newton step
- 705117fb third_zero: print the verdict's radii and require two of them
- ab52f383 harmony: the third zero passes the M = 7 rule
- 7a734518 harmony: wrap the third-zero section
- 1f8226a7 harmony: give the M = 7 estimate for the fourth zero (superseded by 5680bb17)
- c62924ed harmony: interim report for #1326 (REPORT_1326y.md)
- 87ed1d5a third_zero: compare the two radii at point plus full step
- 84fc7f3e third_zero: write the solved M = 7 zeros to a CSV
- 5680bb17 harmony: Z2 passes the M = 7 rule too

SOFTWARE.md (8df5a6cd) is not a file the task named; make_doc_index.py write made the change.
data/third_zero_zeros.csv is new: it holds the M = 7 numbers the note quotes.

## Commands
Python is ~/Source/venv-1274/bin/python; raw records are in ~/Source/out-1326y. They are not in the raw-data repository.

| step | command (from out-1326y, T = solver/inner_stokes/third_zero.py) | exit | decisive line |
|---|---|---|---|
| 1a, 1b | run/check_s1.py | 0 | (a) relative difference 0.0e+00; (b) M = 5 locate 6.4e-11 from the stored zero |
| 1, control | run/check_s1.py --mutate=ref | 1 | both FAIL |
| locate exit | run/loctest.sh | 0, 1 | LOCATED at the zero; NOT LOCATED off it with --iters=1 |
| count | third_zero_checks.sh on final/full | 0 | checks: PASS (noplant: expected 3 ZERO cells, found 2) |
| count, control | third_zero_checks.sh --mutate=blind | 1 | |
| Z1 | T verdict --zero=z1/f7_r012.json --zero2=z1/f7_r010.json --m3=4.3241998,1.1262555 --m5=4.3617397,1.1955292 | 0 | CONFIRMED |
| Z1, controls | the same with --mutate=step, radius, ratio, same / shift / untuned | 3 / 1 / 4 | UNDECIDED / NOT CONFIRMED / UNTUNED |
| Z2 | T verdict --zero=z2/m7/y_r012.json --zero2=z2/m7/y2_r010.json --m3=5.0036162,1.4036515 --m5=4.944904781,1.281204291 | 0 | CONFIRMED |
| Z2, controls | the same with --mutate=step, radius, same / ratio, shift / untuned | 3 / 1 / 4 | ratio x3 is 0.317, over 0.3 |
| Z2, criterion 3 | run/same.py z2/m7/w2_r010.json | 0 | PASS |
| Z2, controls | run/same.py with --mutate=far, --mutate=index | 1, 1 | FAIL |
| mixed radii | run/same.py z2/m7/w_r012.json | 1 | mixed radii: no index |
| condition | run/cond.py z2/m7/y2_r010.json, y_r012.json | 0 | 1.04e24, 1.05e24 |
| CSV | the Z1 and Z2 verdict commands with --csv=<worktree>/solver/inner_stokes/data/third_zero_zeros.csv --name=Z1 (Z2) | 0 | 4 rows |
| untuned record | T verdict on z1/n7_r012.json, z1/n7_r010.json | 4 | inner Newton step 1.9e-08 above 1e-20 |

Before the report, from the root: wrap_prose.py --since origin/main 0, proof_status_lint.py 0, check_links.py 0,
make_doc_index.py write then check 0 (with the venv's Python), check_csv_makers.py 0, solver/proof/check_la_sites.py 0.

## Where the task's route was not followed
- Step 2 said `m7_zero_mp.py run --modes=auto` from the tuned point. Its full step is falsely small at iterates whose
  inner harmonics are not tuned (1e-10 at points 1e-4 from the zero; auto and nest runs did not converge). Z1 was
  found by `locate` on tuned points, and `m7_zero_mp.py` gave only the full step at each located point
  (`--modes=full --max_iters=1`).
- Z2: `locate` and tunes at xi1 0.12 stalled or diverged, and so did one full Newton run at 0.12. It was solved by
  alternating a tune at 0.10 with one full step (run/z2m7.sh), two rounds. No winding grid at M = 7.
- Z1's M = 5 zero is the sprite's (locate5b); it was not solved again here.
- No forecast was written in forecast.md before the last restart (07:49), which ran an hour.

## Wrong things found (fixed in third_zero.py or third_zero_checks.sh unless said)
- A record that could not be read counted as harmonics moved 0.
- third_zero_checks.sh's planted-zero check read PIPESTATUS after echo and could never fail.
- `cells` never asked for the remaining midpoints of a partly valued REFINE cell (35 were never requested).
- data/third_zero_cells.csv had unquoted commas.
- `locate` printed LOCATED when the iterations ran out, with the previous |r1|.
- The message of 80027fb1 says the inner jumps are above the outer ones even at a tuned point. That holds for the last
  evaluation of a tune, not at its final point. The change itself (judge by the inner Newton step) stands.

- The stored 8x8 Dg (about 20 digits, condition 1e24) cannot be reduced to the 2x2 dr1/d(A, w): my first index check
  did that and got the wrong sign. It now takes differences of tuned points.

## Not done
- Nothing was searched above A 5.5 or w/w_inf 1.5, so there may be further zeros.
- The 4 REFINE cells beside Z2 (A 4.9875-5.0125, w/w_inf 1.3875-1.40625) are still unresolved.
- No certificate: numerics at 256 bits, order 30.
- The raw records are only on mm5, in ~/Source/out-1326y.

## Proposed findings row
Numerical evidence (#1326): at D = infinity two more zeros of the selection rule pass #1027's rule at M = 7:
(A, w/w_inf) = (4.359122, 1.185592), |F7/F5| 0.096, Delta* 1.3866, and (4.935217, 1.266926), 0.106, 1.2975. The M = 3
count over A 3.9-5.5, w 0.95-1.5 has no other winding cell; 0.04% of it is unresolved.

## Proposed issue comment
Both candidates pass the M = 7 rule (numerical evidence).

| | third zero | fourth zero |
|---|---|---|
| (A, w/w_inf) at M = 7 | 4.359122, 1.185592 | 4.935217, 1.266926 |
| Delta* = 2 pi/omega* | 1.3866 | 1.2975 |
| \|F7/F5\| | 0.096 | 0.106 |
| shift M 3 to 5, M 5 to 7 | 0.079, 0.010 | 0.136, 0.017 |

Each is solved at xi1 0.10 and 0.12 with a full Newton step below 2e-10. The M = 3 count over A 3.9-5.5,
w/w_inf 0.95-1.5 is finished: no other winding cell, 0.04% of the area unresolved.
