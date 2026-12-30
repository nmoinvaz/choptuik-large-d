# #1331 round 2: the u* time-shift conjecture is not supported, so I stopped before the planted case

Bar missed: the u* shift moves the 4 % drift point by 0.0 to 0.6 half echoes per two decades in three of four series (2.3 in the fourth), where 3.9 are predicted (1.93 per decade). Per the task I stopped there. Items 1 to 4 were not run, so nothing in round 2 changes the round 1 verdict, and no family's end can be called "not solution 1".

## What was done

`one_strength.py drift` runs solution 1's data at p = 0 with `--aim=2`: the cone is replaced by a periodic template of its first period (ln r_c against the time to go) and u* is moved by 1e-6, 1e-5 and 1e-4 of either sign. It reports the half echo at which |peak/0.0545 − 1| reaches 4 %.

| u* moved by | float64 | double-double |
|---|---|---|
| +1e-6 | 6.09 | 6.50 |
| +1e-5 | 5.84 | 6.50 |
| +1e-4 | 5.53 | 6.55 |
| −1e-6 | 6.36 | 8.17 |
| −1e-5 | 5.99 | 7.70 |
| −1e-4 | 5.89 | 5.89 |

The unshifted double-double run reaches 4 % near half echo 8. The steps per decade are 0.5 or less in 9 of the 10 cases except one of 1.8, against 1.93 ± 0.5 predicted. The mechanism also conflicts with the premise that the solution inside does not depend on a characteristic edge: u* only enters through the edge. The drift at p = 0 also holds the mismatch of p from the data's strength, which I did not separate.

`--aim=1` (u* aimed anew at each crossing after the second) is coded in `run` and `run_dd` but was not run, so the check of d = .05 against .1 is not done.

## Commits (branch wip/i1331-cutpick)

| commit | what |
|---|---|
| 5d923d4c7 | removes `REPORT_cutpick.md` |
| 45da462e1 | `--aim`, `--ushift`, the `drift` command |
| cbea9b147 | section 8 of the note |

"Drop REPORT_cutpick.md in the first commit" was read as removing it from the branch.

## Commands

| command | exit | decisive line |
|---|---|---|
| `drift` (float64, r21) | 1 | FAIL 4 of 4 steps outside the bar |
| `drift --dd=1` (r22) | 1 | FAIL 3 of 4 steps outside the bar |
| `drift --selftest=1` | 0 | PASS 0 of 4 steps outside the bar |
| `drift --selftest=1 --mutate=growth` | 1 | FAIL 4 of 4 steps outside the bar |
| `check`, and `--mutate=floor\|drop\|noise` | 0, then 1, 1, 1 | all four checks PASS in the plain run |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `check_la_sites.py` | 0 each | see logs |
| `check_csv_makers.py --mutate=plant\|stale\|gone` | 1 each | |

Raw: `I1331-cutpick-dh370` in raw2, commit 4a927cf8.

## Not done

- The edge-independence check, items 1 to 4 and every run of `--aim=1`.
- Tests of the template's own accuracy: its period is closed on the cone's data, and shift 0 on the template differs slightly from the old cone path (peaks .05450 to .05451 for six swings in both).

## Wrong in the notes or a probable error

- The solution 2 cones of round 1 were aimed with q = .30283 (solution 1's) unless `--q` was passed, and `scripts/s2fix.sh` and `dd1.sh` do not pass it. Solution 2's value is exp(−2.90256/2) = .2342. That moves u* by about 13 % of the last gap. I did not rerun them.

## Proposed findings row (≤400 characters)

Solution 1's data at p = 0 with u* moved by 1e-6 to 1e-4 on a periodic cone template: the half echo where the peak drifts 4 % moves by 0.5 or less per two decades in most series (3.9 predicted); the time-shift conjecture is not supported (*numerical evidence*, f64 and dd, `one_strength.py drift`, raw I1331-cutpick-dh370).

## Proposed issue comment

Round 2: moving u* of the edge law by 1e-6, 1e-5 and 1e-4 does not move the drift of solution 1's data at p = 0 as a time-shift mode would (*numerical evidence*, float64 and double-double). Stopped before the planted case as agreed. Branch wip/i1331-cutpick.
