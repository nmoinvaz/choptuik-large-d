# REPORT, #1076 job 2 "through the turn" (branch wip/i1076-arc, session choptuik-dh170-i1076-me2)

Written 2026-12-23 from the files in this folder. Status: numerical evidence, one inner solver, nothing certified.

## Verdict

Both ends of the gap on the row wf 0.20654 are folds of S_3 = 0 (A 3.70780 and 3.73951), and R and L are one curve through the
west fold. No quarter of the lower half is counted: the surface over SW and SE has 9 to 23 roots per corner node, not 1 or 2,
and the search for pieces did not end. Over SW, 12 of 14 boundary curves close and have a stated count (+1 x3, -1 x3, 0 x6,
sum 0); the R-L curve is one of them, count 0. The count of a curve is the count of the piece it bounds only if it is that
piece's only boundary, which is not shown. NW on R (winding 0) stays valid for R. The fold line of the R-L curve does not reach
NW's south edge, so NW has an L half, not counted. NE was not done.

## Commits on wip/i1076-arc (from f524fa21)

| commit | what |
|---|---|
| 0e0a84da, 421fd098, ed4755fe | sheetarc.py: arclength continuation, the surface count over a quarter, selftests |
| be00291c | `--assemble_only`, the curves of a partial search, interior `--npoints` and `--mutate=droppieces`, csv rows |
| 1f86bbb1 | notes/DIRECTION_REVIEW.md 2.3: the count through the folds |
| last | REPORT_1076a.md (t5 drops it) |

Raw output: `I1076-dh170/arc/` of the raw-data repository, commit 224f27980.

## Commands, exit codes, decisive lines

| command (venv-m937, nice 10, one BLAS thread) | exit | decisive line |
|---|---|---|
| `sheetarc.py --selftest` | 0 | planted surface: whole box +2, left half +1, right half +1; R step 0.488 rad (bar 0.5) |
| `--selftest --mutate=natural` / `looseconv` / `noorient` / `nophase` | 1 each | noorient: "eps is not one sign along a curve"; nophase: planted R step 2.889 rad against 0.5 |
| `check` (row 0.24404321, R root, A 3.7873456 +-0.03125) | 0 | 8 points, largest abs(F_3 - stored) 1.62e-12, bar 1e-9 |
| `check --mutate=shift` | 1 | largest abs(F_3 - stored) 1.00e-08: FAIL (bar 1e-9) |
| `arc` pilot, both ends of the gap | 0 | det J_3 changes sign at both ends (A 3.70784 and 3.73955); the legs run to A 3.4545 and 3.9130 |
| `loops` (discovery, SW and SE) | stopped by me at 10:34 UTC | 110 pieces; roots per node 22 18 23 23 10 9; new roots at most piece ends |
| `loops --assemble_only --csv=...` | 0 | SW 14 curves, 12 closed with a stated count, sum 0; SE 11 curves, 3 closed, sum +1 |
| `interior --quarters=SW --npoints=3 --seconds=90` | 1 | 3 points, 33 roots, 6 not on a listed piece; no lift closes inside |
| `interior --mutate=droppieces --npoints=1` | 1 | 10 of 12 roots on no piece, against 2 of 11 at the same point unmutated: the check can fail |
| wrap_prose --since origin/main, proof_status_lint, check_links, make_doc_index write then check, check_la_sites, check_csv_makers | 0 each | after re-wrapping my paragraph (it had 15 lines over 120) |

The interior run exits 1 by design when a root lies on no piece. Its 6 such roots are consistent with pieces not yet found
(the discovery did not end) and are not shown to be a bubble. All 33 lifts reached an edge or ran out of time (one at 90 s).

## What each number is

- The winding is the sum of R's phase steps over 2 pi along a closed curve, each step at most 0.5 rad (largest 0.500 on a counted
  curve). A winding is accepted as an integer to 1e-6 and the curves' windings are within 1e-9 of one.
- The count of a curve is eps x winding, eps the orientation of the surface (sign of det J_3 times the direction round the quarter).
  eps is one sign along each curve (checked and listed).
- The "0.75 rule" is my reading of `accept_tol`: a corrector miss must be at most `min(0.02, 0.75 jump + 3e-3)`. I did not find a
  separate rule in the task text.
- Fold positions are bisected to the step size of the arc, not to a certified bound.

## Forecast scores (forecast.md)

| forecast | result |
|---|---|
| control reproduces to 1e-9, 60% | yes, 1.62e-12 |
| both gap ends are folds, 60% | yes |
| roots per node 1 or 2 | miss: 9 to 23 per node (the first polish found 4 to 7) |
| discovery 30 to 60 min | miss: 3 h and not ended |
| the quarter's boundary is one closed curve through both bubbles, 65% | miss for the quarter (14 curves in SW); the R-L curve does run through both bubbles and closes (count 0, largest R step 0.482) |
| signed count 0 for SW, 60% | not stated; the R-L curve is 0 |
| fold line below wf 0.2190, not reaching NW, 60% | yes |
| interior: 10 to 20 roots per point | yes (11, 10, 12) |
| interior: most lifts on a piece, 70% | yes (27 of 33) |
| interior: no closed bubble, 75% | yes (none seen, at 3 points) |
| interior run time 30 to 45 min | under 31 min (done by 11:07 UTC) |

## What the count cannot see

A closed bubble of the surface wholly inside a quarter has no boundary curve. Three interior points of SW were checked (the task
asked for 5 to 10), none closes inside. Beyond that: a curve that closes by itself counts nothing until it is the piece's only
boundary; the ring scan of edge interiors (`scan_edges`) is selftested but was not run on the real boxes; the pieces are deduplicated
by (segment, sorted ends) and two distinct arcs with the same ends would merge.

## Not done

- NE (step 5) and the L half of NW: no anchor from a walk to the corner (3.9123456, 0.30654321) in the time.
- The end of the root discovery in SW and SE, so no whole-quarter count.
- 5 to 10 interior points: 3 were run, one control point.

## Anything wrong in the notes (reported, not fixed)

- `solver/inner_stokes/sheetcount_box.csv` rows `SW,R`, `SW,L`, `SE,R`, `SE,L` from job 1 read "unresolved ... continuation lost S3's
  zero" at the gap. That is the fold, now located; the rows are not wrong for the plain per-sheet pass.
- `sheetcount.py csv` rewrites the file from box_*.json and drops the new `surface` and `curve<k>` rows. Run it before `sheetarc.py loops --csv`, not after.
- The design README (`fu022mp_sheet_design`, addendum) says the data do not show the L root ending in a fold with the R root. They do, at A 3.70780 and 3.73951.

## Findings row (kind: numerical evidence)

#1076 through the turn: the gap ends of the row wf 0.20654 are folds (A 3.70780, 3.73951), R and L one curve; SW has 14 boundary curves over its edges, 12 closed with stated counts summing to 0 (R-L curve 0), 9 to 23 roots per corner node, discovery not ended; SE and whole-quarter counts not stated; NE not done. Numerical evidence.

## Proposed issue comment (not posted)

The gap on the row wf 0.20654 is two folds of S_3 = 0 (A 3.70780 and 3.73951), and R and L are one curve through the west fold. The surface over the lower quarters has 9 to 23 roots per corner node, so the quarters are not counted. Over SW, 12 closed boundary curves have a signed count (+1 x3, -1 x3, 0 x6, sum 0); the R-L curve counts 0. NW on R still reads 0, and NW's L half is not counted. Numerical evidence, one inner solver.

| scenario | expected behavior |
|---|---|
| NW on R | winding 0, no zero (unchanged) |
| NW on L | not counted; the R-L fold line does not reach NW's south edge |
| SW, whole quarter | not stated: the root discovery did not end |
| SE, whole quarter | not stated: 3 of 11 curves close |
| NE | not done |
