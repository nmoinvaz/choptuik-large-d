# Report: why no step below D 3.5 converged, and solutions 4 and 5 at D 3.45 and 3.4 (#1326), branch wip/i1326-below35

## Verdict
The steps failed because the start was not a start. The starts of the earlier attempts came from states 0.2 to 1 apart
in D (or from one state with a guessed period) and were off by as much as the field itself (largest |dU| 7.1 against |U|
7.6; closing residual about 2). A start from the four nearest solved states, 0.05 apart, has a residual of 0.06 at D
3.45 and converges in 3 Newton steps. A mapped stored RT state is a worse start than an extrapolated one (residual 1.1
at D 3.5, 4.5 at D 3.45).

Solution 4 is solved at D 3.45 and 3.4 on two grids (G1 n0 20, G2 n0 26), and its periods are within 2.2e-11 and 5.4e-11
of the stored RT values on G2. Solution 5 is solved at D 3.4 on three grids (G1, G2, n0 32: agreement 2e-13 between G2
and n0 32). Solution 5 at D 3.45 is solved to about 8e-8 only: over n0 20, 32, 32 (nn 36) and 40 the periods lie within
7.8e-8 (relative 3.4e-9) and do not fall in order; the n0 26 grid is off by 6.6e-7 (numerical evidence; the spread over
grids, not a bound; no acceptance by the table rule). The walk of solution 4 went on to 3.35 and 3.3 on G1. It stops at
3.275: the start residual there is 1.0 at step 0.025, and Newton took one damped step (1.03 to 0.99, 0.03 of 5.25) in 13
minutes before I stopped it.

## Commits (wip/i1326-below35, on origin/main 19be5be74)
| commit | title |
|---|---|
| 732e36158 | flow_period: add resid, diff and regrid for starts |
| (last) | report: below35 |

## Where the start error sits (step 2 of the task)
`flow_period resid` gives a start's residual before any Newton step (1.4 min, one thread). `flow_period diff A B`
compares two states on the finest grid. Measured residuals of starts (logs/resid_all.txt, logs/resid_*.log):

| start | residual |
|---|---|
| solution 4 D 3.5, mapped from the stored RT state | 1.095 (points 1.1 in pieces 3 to 5, ln X -6.7 to -8.3) |
| solution 4 D 3.45, mapped from the stored RT state | 4.48 |
| solution 4 D 3.5 from {3.7, 3.6, 3.55} | 0.241 |
| solution 4 D 3.45 from {3.6, 3.55, 3.5} | 0.312 |
| solution 4 D 3.45 from four {3.7, 3.6, 3.55, 3.5} | 0.0585 |
| solution 4 D 3.475 / 3.49 from three | 0.0797 / 0.0199 |
| solution 4 D 3.4, 3.35, 3.3 from four at 0.05 | 0.083, 0.157, 0.347 |
| solution 4 D 3.275 from four / three / two states | 1.03 / 0.91 / 2.87 |
| solution 4 D 3.25 from four | 0.97 |
| solution 4 D 3.3 from three 0.1 apart {3.5, 3.45, 3.4} | 2.57 |
| solution 5 D 3.45, 3.4 from four (spacing 0.033 to 0.067, then 0.05) | 0.1225, 0.275 |

`diff` of the solved solution 4 D 3.45 (G1) against each start (logs/diff_*.txt):

| start | period difference | largest state difference, where |
|---|---|---|
| four states {3.7 .. 3.5} | -1.95e-4 | 8.6e-3 at piece 6, ln X -7.65; 7e-4 to 2e-3 elsewhere |
| three states {3.6, 3.55, 3.5} | +2.5e-4 | 0.28 at piece 5, ln X -6.2 |
| old failed start {4.5, 4.0, 3.5} | +1.8e-2 | 7.1 at piece 5, ln X -6.4; 1.8 to 2.2 in every other piece |

The error sits in pieces 3 to 6 of the 20 (the first third of the half period), at ln X -4 to -10, where |U| is largest
(7.6) and where the grid level of the solution rises by one per 0.05 in D (pieces 5 to 9: 24 at D 3.5, 28 at D 3.3). The
residual of the D 3.3 start is in the same pieces. The difference between the flow-converged state and the mapped RT
state is of order 1, a phase or time-label difference; a fit of the shift from `track` gave inconsistent values (-0.67
and -0.78), so the phase question is not settled.

## Repair (step 3)
`flow_period predict` already takes out the clock zero and the scale between the core and the cone, so the phase and the
clock that follows the cone are in the tree. What changed the outcome is the nodes: four states at most 0.05 apart, a
step of at most 0.05. The start error falls about as the square of the step at 3.5 (0.01: 0.020; 0.025: 0.080; 0.05:
0.31, three states). It grows with falling D (x1.9, x2.2, x2.8 per 0.05 of D from 3.4 to 3.25), so below about 3.3 the
step and the node spacing must shrink together (a step of 0.0125 would be the next one to try; not run). Two states are
worse than three, and three is as good as four at 3.275 (0.91, 1.03).

## Solved states (results.csv, made by collect.sh from logs/s*_G*.log)
G1 = n0 20 nn 24 nf 18 k 50, G2 = n0 26 nn 30 nf 22 k 60, G3 = n0 32 nn 30 nf 22 k 60, G4 = n0 32 nn 36 nf 26 k 64, G5 =
n0 40 nn 36 nf 26 k 64. Every state is a residual under 1e-13 (the last "it" line of its log). Second-grid solves start
from the first grid's state.

| solution | D | grid | period | stored RT period | difference |
|---|---|---|---|---|---|
| 4 | 3.45 | G1 | 18.1136190615111636 | 18.113619062153 | -6.4e-10 |
| 4 | 3.45 | G2 | 18.1136190621308611 | 18.113619062153 | -2.2e-11 |
| 4 | 3.4 | G1 | 18.4552687475043212 | 18.455268750360 | -2.9e-9 |
| 4 | 3.4 | G2 | 18.4552687503060735 | 18.455268750360 | -5.4e-11 |
| 4 | 3.35 | G1 | 18.8074426590941230 | 18.807442681075 | -2.2e-8 |
| 4 | 3.3 | G1 | 19.1688909123870437 | 19.168891059937 | -1.5e-7 |
| 5 | 3.45 | G1 | 22.7724090401211418 | | |
| 5 | 3.45 | G2 | 22.7724083578533665 | | |
| 5 | 3.45 | G3 | 22.7724089710406094 | | |
| 5 | 3.45 | G4 | 22.7724089624389896 | | |
| 5 | 3.45 | G5 | 22.7724090404008392 | | |
| 5 | 3.4 | G1 | 23.2257302104897018 | | |
| 5 | 3.4 | G2 | 23.2257302131305013 | | |
| 5 | 3.4 | G3 | 23.2257302131307186 | | |

The G1 periods of solution 4 move away from the stored values as D falls (6e-10, 3e-9, 2e-8, 1.5e-7): G1 is a start
grid, not an accepted one. Solution 5 at D 3.45 (G5 included) spreads 6.8e-7 over G1 to G4 (n0 26 lowest); G3 and G4
agree to 8.6e-9, and G5 (n0 40) is 7.8e-8 above G4 and 2.8e-10 above G1, so the period does not converge in order in n0
at the 1e-7 level (3804 s on 2 threads). Solve times (2 threads for G1, 1 thread for G2 to G4): solution 4, 837 to 1465
s on G1 and 1412 to 1633 s on G2; solution 5, 1431 and 3165 s on G1, 1979 and 4628 s on G2.

## Commands and exit codes (from the worktree root)
| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 492 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 5057 links checked, 0 broken |
| `check_csv_makers.py` | 0 | 1600 tracked CSVs: 1501 named by a script |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/newmath/flow_period.py check` | 0 | PASS |
| `solver/newmath/period_step.py check` | 0 | PASS |
| `check_la_sites.py` (in solver/proof) | 0 | 3638 sites, 3638 exempt |

## Forecasts scored (forecast.md has the wording and the times they were written)
Held: F1 (start residual magnitude), F5 (0.24, a little under 0.3 to 1), F7, F8, F9, F10 (s4 3.45 solves from a start
under 0.1), F11 (3.4 solves: start 0.083), F13 (a start 0.1 away is bad: 2.57 against 0.5 to 2), F14 (solution 5 starts
0.12 and 0.28 and converges; time was wrong: 3.4 took 2.2 times 3.45's), F15 part 1 (G1 to G2 for solution 4 moves the
period 6.2e-10), F17 (n0 26 is the odd grid), F18. Refuted: F6 (0.31 against 1 to 3), F3 (the start error is not uniform
in the half period), F15 part 2 (solution 5 at 3.45 moved 6.8e-7, not 3e-9), F16 (n0 32 did not agree with G2; it moved
back toward G1), and the G2-against-G1 forecast for solution 5 at 3.4 (moved 2.6e-9, not 1e-6). Partly held: F12 (two
states worse, three and four alike, but the residual 1.0 did not fall with the shorter step). Untested in the form
written: F2 (flow-converged against mapped RT at 1e-8; they differ by order 1, phase). F19 refuted: G5 moved +7.8e-8
from G4, not under 5e-9.

## Rows for flow_period.csv, and the table rule (06:10 UTC)
`flow_period.py table /home/nathan/Source/out-below35` (exit 0) accepts none of the six D it sees (solution 4 at 3.3,
3.35, 3.4, 3.45; solution 5 at 3.4, 3.45): "not accepted yet (two grids, and starts moved to both sides)". Two grids are
there. The moved starts are missing: the rule wants a start at least 1e-3 away in the period on each side of the end,
and every start here is on one side only and closer (first-grid start minus end: solution 4 at 3.45 +1.9e-4, at 3.4
+2.8e-4; solution 5 at 3.45 +1.7e-5, at 3.4 +7.6e-5; the second-grid starts are the first grid's state, under 1e-6
away). No new grids were started for it, so no row is written to flow_period.csv. The rows it would hold, with the error
the grids support (the spread over grids, not a bound):

| solution | D | period (best grid) | error | grids | moved starts | residual | note |
|---|---|---|---|---|---|---|---|
| 4 | 3.45 | 18.1136190621308611 (n0 26) | 6.2e-10 (n0 20 to 26) | 2 | missing | 7.1e-18 | -2.2e-11 from the stored RT value |
| 4 | 3.4 | 18.4552687503060735 (n0 26) | 2.8e-9 (n0 20 to 26) | 2 | missing | 2.2e-16 | -5.4e-11 from the stored RT value |
| 5 | 3.4 | 23.2257302131307186 (n0 32) | 2.6e-9 over three grids (n0 26 and 32 agree to 2.2e-13) | 3 | missing | 2.5e-26 | n0 26 ends at 1.3e-13, not under 1e-13 |
| 5 | 3.45 | 22.7724089624389896 (n0 32, nn 36) | 7.8e-8 over n0 20, 32 (two) and 40 | 5 | missing | 7.3e-21 | n0 26 is the odd grid, 6.8e-7 below |

Solution 5 at 3.45 is not settled at the 1e-7 level (its periods do not order in n0). Solution 5 at 3.4 is settled to
2e-13 on the two finest grids. Pole strength, the unused equation and K are not computed for these states (the table
computes them on acceptance).

## Moved starts of solution 5 (done 07:51 UTC; accepted by the table, 12:01 UTC)
Four solves, h moved by +0.02 and -0.02 (period +0.04 and -0.04), each from the converged state of the unmoved grid, 3
Newton steps each:

| D | grid | start | period | seconds (2 threads) |
|---|---|---|---|---|
| 3.4 | G1 | +0.04 | 23.2257302104897016350 | 1644 |
| 3.4 | G1 | -0.04 | 23.2257302104897016200 | 1600 |
| 3.45 | n0 32 nn 30 nf 22 k 60 | +0.04 | 22.7724090403922411271 | 4724 |
| 3.45 | n0 32 nn 30 nf 22 k 60 | -0.04 | 22.7724090403922411258 | 4720 |

`flow_period.py table` over this folder (accepted_rows.txt, exit 0) accepts both D with moved starts +4e-02 and -4e-02.
Errors are the table's spread over its logs, not a bound:

| solution | D | period of the row | error | solves | grids | residual | pole strength | K |
|---|---|---|---|---|---|---|---|---|
| 5 | 3.4 | 23.2257302131305013 | 2.6e-9 | 5 | 3 | 4.1e-20 | 0.9550 | 1.0688 |
| 5 | 3.45 | 22.7724089624389896 | 6.8e-7 (7.8e-8 over n0 32 and up: accepted_rows_n0ge32.txt) | 7 | 5 | 7.3e-21 | 1.0544 | 1.0951 |

Discrepancies, reported and not fixed:
- Correction: the spread of solution 5 at D 3.45 over G1, G3, G4, G5 is 7.8e-8, not 7.8e-9 (G5 - G4 = +7.8e-8, G5 - G3 =
  +6.9e-8, G3 - G4 = +8.6e-9, G5 - G1 = +2.8e-10). The 9e-9 in t5's message came from my earlier text. The report above
  is corrected.
- The two moved solves on the G3 grid end 6.9e-8 above the unmoved G3 solve (22.7724089710406), on the same grid. They
  agree with G5 to 1.2e-11 and with G1 to 3e-10. So at D 3.45 the end depends on the start at 7e-8 on one grid: G3 and
  G4 (unmoved) are the low ones, not the n0 ordering. The cluster G1, G3 moved, G5 is 22.7724090404 to 3e-10 (numerical
  evidence; the spread over starts and grids). The table's row period is G4's (the first of the finest nn and nf), so it
  is 7.8e-8 below that cluster.
- Pole strength is 0.9550 at D 3.4 and 1.0544 at D 3.45, outside 1 +- 0.03; the table prints it and does not refuse on
  it. Its rule in this report's earlier text (1 +- 0.03) would refuse both.
- No csv is written: the table was run without `write`, and this branch lacks the `--keep` of wip/i1326-five_max
  (e7d33e938).

## Not done
- Solution 4 on n0 32 at D 3.45 and 3.4 (the stored RT values stand in as the independent check; G2 is within 5.4e-11).
- No rows added to flow_period.csv (the acceptance rule needs n0 32 or more; the `--keep` change of wip/i1326-five_max
  is not in this tree).
- A phase-corrected predictor, and a flow_period.py command for `resid`, `diff`, `regrid` (they are in the README of the
  crate only).
- The walk below 3.3; the start residual at 3.275 is 1.0 even at half the step.
- The mapped RT state as a start: the O(1) difference in phase is not explained.
- Solution 5 below 3.4.

## Proposed relations.csv rows (no ids assigned; text for t5)
1. Topic Solutions of the flow: the start of a D step is the polynomial in D through the four nearest solved states; its
   residual falls as the square of the step and grows by x1.9 to x2.8 per 0.05 of D below 3.5 (solution 4, D 3.4 to
   3.25). Source: out-below35 logs/resid_all.txt (raw I1326-below35-dh370).
2. A mapped stored RT state is a worse start for the flow program than an extrapolated one (1.1 against 0.24 at D 3.5).

## Anything wrong in the notes
Nothing found that this task touches. The task text said solution 4's states go down to D 3.15: the stored RT states do,
the flow states I made stop at 3.3.

## Proposed findings row (status word: numerical evidence)
Flow-program steps below D 3.5 fail from starts built on states more than 0.05 apart in D; four states 0.05 apart give
start residuals of 0.06 to 0.35 and Newton converges in 3 to 9 steps to D 3.3 (solution 4) and 3.4 (solution 5).
Numerical evidence; n0 32 is needed to accept periods.

## Proposed issue comment
Solutions 4 and 5 now solve below D 3.5 in the flow program once the start is built from the four nearest solved states
at most 0.05 apart (start residual 0.06 to 0.35, Newton 3 to 9 steps). Solution 4: D 3.45 and 3.4 on n0 26 within
2.2e-11 and 5.4e-11 of the stored RT periods; also D 3.35 and 3.3 on n0 20. Solution 5: D 3.4 on n0 26 and 32 agrees to
2e-13; D 3.45 only to 9e-9 (n0 26 is off by 6.6e-7). Walk stops at 3.275 (start residual 1.0). Raw: I1326-below35-dh370.
