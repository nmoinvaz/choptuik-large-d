# REPORT scan4 (#1326): is there another echoing solution in four dimensions? A scan over the period

Machine dh610-fedora. Branch `wip/i1326-scan4`. Raw folder `I1326-scan4-dh610/` in choptuik-large-d-raw2 (last push 7c1f0758d).
Run from 2027-01-01 15:55 to about 23:30 UTC.

## Verdict

No seventh solution was met at D = 4: the misfit of the least-squares minimizers followed from each of the six solutions, over
periods 1 to 24, is at least 2.3e-6 away from a solution, against 1e-16 to 1e-17 at the six. **But the known-case check at D = 12
failed**: branches from solutions 2 and 4 and blends of their fields did not reach solution 3, so this scan has not been shown to find a
solution it does not start from. Read the result as "none on the branches followed and the few blends tried", not "none".

## What it covers and what it does not

- Misfit $\mu$: the least closing error of the flow over half a period $h$ held fixed, as an integral norm relative to the field (no
  dependence on the grid or the piece count; 10 against 20 pieces differ by 1.0% at $h$ = 1.8). Floor 1e-13 at D = 4 (the six zeros
  are 1e-16 to 1e-18), 1e-11 at D = 12 (solution 4's own field: 1.2e-12).
- Covered: D = 4, $h$ from 0.5 to 12 along 12 branches (each solution, both ways, to 0.4 in $h$ past the middle between neighbors) at
  steps of 0.1 ($h$ steps of 0.4 for solutions 5 and 6), coarse grid `c20`. Branch values of $\mu$ are upper bounds from unconverged
  rounds (`maxit`, `flat`), not enclosures or least values.
- Not covered: starts in other basins. The fields of D = ∞ and D = 5 to 7 were not run. Blends: three at D = 4, three at D = 12. Steps below
  0.1 (D = 4) and 0.04 (D = 12). No proof of anything.

## Results

| item | result |
|---|---|
| six zeros on `c20` | 4e-17, 9e-18, 4e-17, 4e-18, 2e-18, 4e-16 |
| lowest branch point away from a solution | 2.3e-6 at period 14.21 (0.8 from solution 4) |
| below period 3.445 | $\mu$ rises monotonically from 2.1e-3 (3.245) to 1.1e-1 (1.0) |
| envelope maximum per gap | 4.0e-3, 7.2e-5, 4.0e-5, 7.7e-4, 5.6e-3 (gaps 1-2 to 5-6) |
| local maxima of the envelope per gap | 1, 1, 5, 3, 1 (forecast: 1; the 5 and 3 are unconverged zigzag) |
| confirm on F1 and F2 (periods from both sides of each solution agree to 5e-14) | solutions 1 to 5 ok; solution 6: F1 and F2 differ by 2.2e-8 (> 1e-9), F2 is 2.3e-12 from the stored period |
| D = 12 known case | s3 not reached (blends 3.4 to 4.2; branches stall at $\mu$ 0.07 and 0.66, 0.12 and 0.13 in $h$ from s3) |

## Commits (branch `wip/i1326-scan4`, none on main)

```
c774c1df5 flow_period: add a least-squares misfit server for fixed half period
88522d2b3 period_scan4: add branch runs, sweep, zero and verify commands
b5d3b8078 period_scan4: add the confirm command and the misfit plot
fe3c81383 period_scan4: add a selftest with the planted-source and label controls
07e72465d period_scan4: add the blend command for mixed-field starts
ab5abdc9b period_scan4: keep one nice level for the child processes
e7a9faa76 period_scan4: add the D = 4 misfit plot, data and draft note
31875d2da period_scan4: add the D = 12 table and figure, name each CSV
afcee483f period_scan4: add the gap envelope table and the D = 12 section
5d6892534 period_scan4: add the finer-grid confirm table and finish the note
```
plus one last commit with this file as `REPORT_scan4.md`.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `period_scan4.py selftest r1/s1_c10.txt --label s1 --grid c10` | 0 | clean 0 (3.5e-17), field 1 (2.0e-5), wrong label 1 (period 3.479907 against 3.445452) |
| `period_scan4.py verify r3/zero.csv --dim 4` | 0 | the six zeros, $\mu$ below 4e-16 |
| `period_scan4.py verify d12/r1/zero.csv --dim 12` | 0 | s4 $\mu$ = 1.2e-12 (s2 row added later, 2.1e-18) |
| `period_scan4.py verify solver/newmath/period_scan4_confirm_d4.csv` | 1 | solution 6 F1/F2 differ by 2.2e-8 |
| the same with `--only 1 2 3 4 5` | 0 | all ok |
| the same with `--only 1 2 3 4 5 --mutate=period` | 1 | planted 1e-6 shift fails |
| `plot_period_scan4.py --dim 4 --check` and `--dim 12 --check` | 0, 0 | is current |
| the same with `--mutate=stale` | 1, 1 | DIFFERS |
| `wrap_prose.py --since origin/main` | 0 | 0 of 480 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | pass |
| `check_csv_makers.py` | 0 | 1558 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 0 left |

The script needs no 80-bit `np.longdouble`.

## Not done

- D = 12 solution 3 was not found; no step below 0.04, no other starts.
- D = ∞ and D = 5 to 7 fields as starts; more than three blends at each D.
- Converged minimizers; a finer grid for the scan itself; periods above 24; solutions 5 and 6 have 3 to 4 points per branch.
- The criterion for a seventh solution was never applied to a candidate (none arose); it was applied to the six known ones.

## Anything wrong in the notes or the forecast

- Forecast time: 40 to 90 min for the D = 4 sweep; it took about 6 h (load 25 to 30 and a double nice that left the first runs a fifth of a core).
- Forecast "one maximum between neighbors": not met in two gaps (5 and 3 maxima, unconverged).
- Forecast "F2 = same with 30 pieces": F2 is n0 24, nn 28, nf 22, k 60 with 30 pieces, finer still.
- The confirm step moves the half period by 0.003, not 0.001, and the drift is the first Newton step's, not `WeakPairs::drift`.
- Nothing in the existing notes was found wrong.

## Proposed findings row

`F<n>, numerical evidence: a least-squares scan of the misfit against the period at D = 4 (periods 1 to 24, coarse grid, branches of local minimizers from each of the six solutions) meets no zero besides the six; min 2.3e-6 away from one. The D = 12 known case (find s3 from s2 and s4) failed, so the scan is not shown to find an unseen solution.` (about 340 chars)

## Proposed issue comment

Scan of the period at D = 4, half periods 0.5 to 12 (`notes/PERIOD_SCAN_D4.md`, branch wip/i1326-scan4, raw `I1326-scan4-dh610`). The misfit (least closing error at a held half period) is 1e-16 to 1e-18 at the six solutions and at least 2.3e-6 on every branch point away from one; it rises monotonically below period 3.445. The six periods are confirmed on two finer grids (solution 6 needs F2). The D = 12 check did not pass: solution 3 was not reached from solutions 2 and 4, so this is a search along branches of local minimizers and not evidence that no seventh exists.

## relations.csv

No existing row found that this confirms or refutes (R019 concerns D 35 to 82 solver stops). New rows without an id:

| topic | thing_a | thing_b | relation | status |
|---|---|---|---|---|
| Echoing period | periods 1 to 24 at D = 4 | a seventh DSS solution | none met on the branches followed and three blends; D = 12 check failed | conditional |
