# #1326: the third echoing solution at D = infinity (mm5, 2026-12-23)

## Verdict
**Confirmed by #1027's rule (numerical evidence): Z1 is a third zero.** Its M = 7 zero is (A, w/w_inf) =
(4.3591215184, 1.1855918358), |F7/F5| = 0.096, shift M 3 to 5 0.079, M 5 to 7 0.010, Delta* = 2 pi/omega* = 1.386560
(M = 5: 1.375034; the change +0.0115 is the M 5 to 7 movement, not an error bar).

The M = 3 count is finished: 1135 points, no unvalued cell, two zeros (Z1, Z2), REFINE left on 0.04% of the area.

**Z2 (A, w/w_inf near 4.94, 1.27) has no M = 7 verdict yet.** The restarted tunes are running (cap 11:30 UTC).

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
| M = 7 | 4.3591215, 1.1855918 | not solved (estimate 4.935217, 1.266928) |
| \|F5/F3\| | 0.097 (at M 7) | 0.102 (at M 5) |
| \|F7/F5\| | 0.096 | 0.106 (estimate) |
| shift M 3 to 5 | 0.079 | 0.136 |
| shift M 5 to 7 | 0.010 | 0.017 (estimate) |

Z1 radii: 0.12 and 0.10 differ by 1.4e-10; full Newton steps 2.1e-13 and 1.4e-10 (the distance to the zero of the
linearization, not a bound).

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
- 1f8226a7 harmony: give the M = 7 estimate for the fourth zero (its title says "fourth zero": it is Z2, a candidate)

SOFTWARE.md (8df5a6cd) is not a file the task named; make_doc_index.py write made the change.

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
| untuned record | T verdict on z1/n7_r012.json, z1/n7_r010.json | 4 | inner Newton step 1.9e-08 above 1e-20 |

Before the report, from the root: wrap_prose.py --since origin/main 0, proof_status_lint.py 0, check_links.py 0,
make_doc_index.py check 0 (with the venv's Python), check_csv_makers.py 0, solver/proof/check_la_sites.py 0.

## Where the task's route was not followed
- Step 2 said `m7_zero_mp.py run --modes=auto` from the tuned point. Its full step is falsely small at iterates whose
  inner harmonics are not tuned (10^-10 at points 10^-4 from the zero; auto and nest runs did not converge). The zeros
  were found by `locate` on tuned points, and `m7_zero_mp.py` gave only the full step at each located point
  (`--modes=full --max_iters=1`). No winding grid at M = 7.
- Z1's M = 5 zero is the sprite's (locate5b); it was not solved again here.

## Wrong things found (fixed in third_zero.py or third_zero_checks.sh unless said)
- A record that could not be read counted as harmonics moved 0.
- third_zero_checks.sh's planted-zero check read PIPESTATUS after echo and could never fail.
- `cells` never asked for the remaining midpoints of a partly valued REFINE cell (35 were never requested).
- data/third_zero_cells.csv had unquoted commas.
- `locate` printed LOCATED when the iterations ran out, with the previous |r1|.
- The message of 80027fb1 says the inner jumps are above the outer ones even at a tuned point. That holds for the last
  evaluation of a tune, not at its final point. The change itself (judge by the inner Newton step) stands.

## Not done
- Z2 at M = 7 (running).

## Proposed findings row
(to follow with the Z2 result)

## Proposed issue comment
(to follow with the Z2 result)
