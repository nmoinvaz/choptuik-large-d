# REPORT 361s3: solutions 3, 4 and 5 by the convergent series, at D 46 and D = infinity (#361, #1326)

Machine dh610-fedora, branch `wip/i361-conv-ladder`, started 2026-12-24 12:55 UTC, report written 21:15 UTC (cap 21:55).
All status words are *numerical evidence*.

## Verdict

`conv_v.py` now converges for solutions 3, 4 and 5 at D 46, D 250 and D = infinity, and for solutions 3 and 5 at D 1291,
from a start read off the center row of the full solver's state (conv_start.py, conv_seed.py). The Delta of the last
rung agrees with the full solve to the truncation of the ladder at every D that has a full solve, with two caveats that
go against the brief:

- **The brief's rule |R| < 1e-10 cannot be met** for states with coefficients of 1e2 to 1e3 (solutions 4 and 5): |R|
  sits at the float64 floor, the residual one rounding of the state makes (the "ulp floor", column `R_ulp_floor`). I
  accept a state when
  |R| < 1e-10 or |R| < 10 times its ulp floor. Solution 4 at D = infinity (M 21, J 120) has |R| 3.0e-6 against a floor of 6.9e-6;
  its Delta (1.2986142) matches the quoted limit (1.2986141) to 5.6e-8, but the state is not a 1e-10 solution.
- **The limits of solutions 4 and 5, and their D 46 values, are from the brief only**; no file in the repository or the
  raw-data repository holds them. The D = infinity limit of solution 5 is "by judgment, 1e-5" in the brief.

Solution 4 has no D 1291 ladder (its walk to D 1291 at M 13, J 80 has |R| 5.4e-10, floor-accepted). Solution 5 at D 1291
has no full solve to compare with.

## Table (`solver/inner_conv/data/conv_ladder.csv`)

Last rung of each ladder. `change by M` = Delta(M2, J0) - Delta(M1, J0), `change by J` = Delta(M2, J1) - Delta(M2, J0):
estimates from the ladder, not enclosures. `difference` = Delta(M2, J1) - the full solve (for D = infinity, the quoted
limit; the "±" of solution 3's limit, 1.32e-7, is a spread over fit choices).

| solution | D | M, J | \|R\| | ulp floor | Delta | change by M | change by J | difference |
|---|---|---|---|---|---|---|---|---|
| 3 | inf | 21, 140 | 1.2e-13 | | 1.385298615 | -2.6e-7 | 0 | -9.7e-9 |
| 3 | 46 | 21, 160 | 2.7e-14 | | 1.860955172 | -8.1e-6 | 1e-14 | 1.4e-7 |
| 3 | 250 | 21, 140 | 7.0e-14 | | 1.473591156 | -8.0e-7 | -1e-14 | -2.2e-9 |
| 3 | 1291 | 21, 140 | 1.2e-13 | | 1.402486270 | -3.4e-7 | 0 | -1.1e-9 |
| 4 | inf | 21, 120 | 3.0e-6 | 6.9e-6 | 1.298614156 | 8.7e-6 | 0 | 5.6e-8 |
| 4 | 46 | 21, 120 | 1.0e-13 | 4.3e-14 | 1.878490110 | 1.5e-4 | -3e-12 | -9.3e-6 |
| 4 | 250 | 21, 120 | 2.2e-9 | 6.1e-10 | 1.405148267 | 1.7e-5 | 1e-14 | -2.8e-7 |
| 5 | inf | 25, 120 | 6.9e-10 | 8.2e-11 | 1.228212343 | -1.9e-6 | 3e-13 | -7.7e-6 |
| 5 | 250 | 25, 140 | 1.1e-12 | | 1.350936158 | -5.3e-6 | -5e-14 | 7.5e-6 |
| 5 | 46 | 25, 140 | 3.0e-14 | 3.7e-14 | 1.902520519 | -1.3e-4 | 1.2e-5 | 8.6e-6 |
| 5 | 1291 | 25, 140 | 9.6e-11 | 3.4e-11 | 1.252066598 | -2.4e-6 | -8e-14 | (no full solve) |

Reading: solution 3 is limited by M at D 46 (the difference is below the last change by M); solution 4 at D 46 by M
(1.5e-4 by M against 9.3e-6 from the full solve); solution 5 at D 46 by J (1.2e-5 by J) and by M elsewhere. Solution 4
and 5 differences of 1e-5 to 1e-6 are not at the truncation of the full solves (M 32), so they are the error of these
ladders, not a discrepancy.

w/w_inf at D = infinity (column `w_over_winf`): 1.186671041 (solution 3; quoted 1.186670), 1.265883128 (4; 1.265883),
1.338444251 (5; 1.33838, 6.4e-5 off).

Walks (data/conv_walk_sol*.csv), Delta at D = infinity from the walk's own M, J: solution 3 (M 13, J 80) 1.3853413, 8
points in 11 min; solution 4 (M 17, J 100 to D 250, then M 13, J 80) 1.2985806; solution 5 (M 17, J 80) 1.2282163, 12
points in 69 min.

## What the start needed (not in the brief)

- A cold seed stalls at large M, J. Lifting from small M:J (7:30, 9:40, ...) works for solutions 2 to 4.
- `a` depends on the solution: 0.07 (1), 0.06 (2), 0.05 (3, 4), 0.04 (5). Solution 5 only seeds with
  `conv_seed.py --go=1`, which lifts a state that stalled (9:40, 11:50 stall at |R| 8e-2 and 1e-1; the lift to 13:60
  converges to 4e-14).
- `conv_v.newton` stops on a small step in omega with a large |R| after a J lift (5e-8 at solution 4, D 250, 21:120);
  the ladder now repeats it up to 4 times while |R| falls.

## Commits (branch tip below; each pushed with `git push -f origin HEAD:refs/heads/wip/i361-conv-ladder`)

```
f5ca1a173 SOFTWARE.md: update the file count of solver/inner_conv
5b7772482 conv_ladder.py: add merge, repeat Newton, data/conv_ladder*.csv
a034a1839 conv_walk.py, conv_ladder.py: accept |R| within 10 ulp floors
38ddfc6c7 conv_walk.py: measure the predictor's miss relative to the state
a6f3bfd41 conv_seed.py: add --go to continue a ladder past a stalled step
32c9b118d conv_walk.py, conv_ladder.py: walk to D = infinity, and the table
b16637fb6 conv_seed.py: solve conv_v's system from a stored state's center
b7ed56c8a conv_start.py: the center series of a stored state, in v
```

## Commands and exit codes (from solver/inner_conv, venv-1274)

| command | exit | decisive line |
|---|---|---|
| `conv_start.py check rows46.json known/D46 --ref=... --noclock=...` | 0 | recursion vs conv_mp 9.2e-83; v series vs conv_v power 0 1.1e-7; clock left out differs by 9.7e-2 |
| same, `--mutate=clock` | 1 | v series vs conv_v: power 0 9.7e-2 (limit 1e-6) |
| same, `--mutate=sign` | 1 | recursion vs conv_mp 3.2e+01 |
| same, `--mutate=e` | 1 | recursion vs conv_mp 5.3e-3 |
| `conv_walk.py check walk5_M17/D250.npz` | 0 | state \|R\| 4.0e-13 accepted; state moved by 1e-9 of itself \|R\| 9.4e-7 rejected |
| same, `--mutate=floor` | 1 | 1 FAILED (the moved state is accepted) |
| `conv_ladder.py check` | 0 | PASS |
| same, `--mutate=swap` | 1 | 2 FAILED |
| same, `--mutate=full` | 1 | 1 FAILED |
| `wrap_prose.py --since origin/wip/i361-convergent` | 0 | 0 of 206 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 1907 links, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | pass |
| `check_la_sites.py` (solver/proof) | 0 | 3005 sites |
| `check_csv_makers.py` | 0 | 360 tracked CSVs |

Walk controls (D 250 to 260, solution 5, M 17, J 80, 2 threads):

- Plain and `--mutate=planted` (predictor moved by 1e-3) both land D 260 at Delta 1.346236588644 (identical to 1e-12;
  |R| 4.8e-13 and 5.3e-13). The planted move did not make a try fail (step_e is the full 1.563e-4 in both), so this
  control shows the walk is insensitive to it and does not exercise the halving. The halving itself ran on real points
  (solution 4, |R| 8e-9 and 1.6e-8 near D 250 to 1000).
- `--tol=1e-16 --floor=0` rejects the point at |R| 4.8e-13 and halves the step twice (killed by me after 9 min, so no
  exit code); with `--mutate=dropR` the same walk writes D 260 at |R| 4.8e-13, above its tolerance (killed after two
  more points). The `dropR` control therefore shows in the R column and not in an exit code.

## Not done

- Solution 4 ladder at D 1291; solution 4 at D 46 and solution 5 at D 46 are not below 1e-6 of the full solve (M 21 and
  M 25 are the largest used).
- No M 17 → 21 → 25 ladder with J 160 or more for solution 5 at D 46, where the J change (1.2e-5) is the largest
  unconverged term.
- Solution 4 at D = infinity and 250 is at the float64 floor (coefficients 1e3 and above); a higher-precision solve
  (conv_vmp.py) would be needed to bring |R| below 1e-10.
- Raw output convention: outputs are in `/home/nathan/Source/out-361s3`, not a folder `I<issue>-dh610/` of
  choptuik-large-d-raw (the brief named out-361s3 for outputs, so t5 decides what to push). The run files raw3.csv,
  raw4.csv, raw5a/b/c.csv there are merged into data/conv_ladder_raw.csv.
- The walks of solutions 3, 4 (to D 250) and 5 ran with the first, absolute step test (now relative since 38ddfc6c7).
  The points at the stops do not depend on the step schedule. Their walk.csv have no `R_ulp_floor` column; the raw CSV
  headers of the ladder files differ (10 and 11 columns), and `conv_ladder.py merge` leaves the missing column empty.
- The first accepted states at D 46 were further from the full solves than the table's last rungs; those rungs are in
  the run logs (chain*.log) only.

## Wrong or missing in the notes

- notes/CONVERGENT_SERIES.md section 3 gives radii for the first three solutions only and no `a`; the working values for
  solutions 3 to 5 (0.05, 0.05, 0.04) and the need for `--go` are not in it. I did not edit it.
- Brief: "|R| < 1e-10" is below the float64 floor for solutions 4 and 5 (above).

## Proposed findings row (<= 400 characters)

F-361s3,2026-12-24,"*numerical evidence*: conv_v with a start from the full solver's center row converges for solutions
3, 4, 5 at D 46, 250, infinity (3 and 5 also 1291); Delta within 1e-5 of the full solves, solution 3 within 2e-7. Needs
a = 0.05 / 0.04, a lift ladder and --go for solution 5. |R| < 1e-10 is below the float64 ulp floor for solutions 4 and
5; solution 4 at D inf sits at 3e-6."

## Proposed issue comment (#361)

Solutions 3, 4 and 5 now converge in `conv_v.py` at D 46, 250 and infinity from a start read off the full solver's
center row (branch `wip/i361-conv-ladder`, table `solver/inner_conv/data/conv_ladder.csv`). Delta at D = infinity:
1.385298615 (3), 1.298614156 (4), 1.228212343 (5), against 1.3852986, 1.2986141 and 1.22822. At D 46 the differences
from the full solves are 1.4e-7 (3), -9.3e-6 (4) and 8.6e-6 (5); the ladders' changes by M and J are in the table. For
solutions 4 and 5 the |R| < 1e-10 test is replaced by 10 ulp floors, which gives |R| up to 3e-6 for solution 4 at D =
infinity.
