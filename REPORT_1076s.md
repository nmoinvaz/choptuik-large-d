# #1076 sheet count of the last M = 3 box (task dh170 i1076-me2): REPORT

Written 2026-12-23 07:05 UTC. Branch `wip/i1076-sheet`, tip f524fa21 (plus the report commit). Outputs and logs in `~/Source/out-1076s`.

## Verdict
The box is not closed. On the sheet continuous with the known zero (R, found by a chain from the known solution), the NW quarter is resolved with winding -2.8e-16 and no zero. The lower quarters (SW, SE) are unresolved on R and on L: the R root at wf 0.20654 has no value for A in (3.7077, 3.7395), at the south edge, with J_3 nearly singular at both ends (a fold past the last valued point fits; not shown). No zero is counted in the lower half and none is excluded there. Status: *numerical evidence*, one inner solver. NE was not run (its corner (3.9123, 0.30654) has no anchor).

## Commits (origin/main..HEAD, all pushed with `git push -f origin HEAD:refs/heads/wip/i1076-sheet`)
```
f524fa21 SOFTWARE: refresh the folder list
97ae26f3 DIRECTION_REVIEW: add the M = 3 last box followed on one sheet
19a8846c sheetcount: state a count only for a resolved cell, document the commands
af4a85e4 sheetcount: take extra anchors, count only mean-seeded points beyond the old limit
7fd0b28b sheetcount: refine a point beyond 0.02 of its hint by a walk, log accepted hints
53d3218f sheetcount: check a mean-seeded point against the smallest root gap
e9131324 sheetcount: accept a midpoint within 0.75 of the jump plus 3e-3, at most 0.03
2ca1addb, 1fc1d5ea, 545f821e, a9344261, 91220aa0, 166310ca  (chain start, walk fixes, modes, seed rule, diag)
```
`argcount.py` is unchanged. Files: `solver/inner_stokes/sheetcount.py`, `sheetcount_box.csv`, a 25-line part in `notes/DIRECTION_REVIEW.md` 2.3 (before 2.4), `SOFTWARE.md` (folder count 38 to 39).

## Runs (each with its forecast first, in `forecast.md`, scored there)
| step | command (units; nice 10, 1 BLAS thread) | exit | decisive line |
|---|---|---|---|
| item 2 diag | `sheetcount.py diag` rows 0.23154321, 0.24404321 | 0 | det J_3 never changes sign (-3e15 to -9e15); smin/smax toward the + end 0.23 to 0.004 and 0.33 to 0.020; max abs Y flat 1.4 to 2.1; + end "no value" at A 3.8453 and 3.8183 |
| selftest | `sheetcount.py --selftest` | 0 | each of nearest, nocontinuity, noaccept, sheetmix, norefine exits 1 |
| repeat | `sheetcount.py repeat` | 0 | 8 of 8 at the six two-root points, |diff| 4e-13 to 2.7e-12; `--mutate=swap` exits 1 (all 8 FAIL) |
| chain | `sheetcount.py chain` | 0 | known zero (2.7265, 1.0156) reaches NW corner in 28 points, (3.7873, 0.3065) in 3 more, lands on R at (3.7873, 0.2565): R 1.5e-13, L 0.0657 away |
| NW on R, null control (run 4, final rules) | `sheetcount.py box --sheet=R --quarter=NW` | 0 | resolved, winding -2.8e-16, leaf sum 0, 40 leaves, 213 points, 633 s |
| R SW, R SE (first, L-type anchor at the south corner) | `box --sheet=R --quarter=SW,SE` | 0 | unresolved; sheet break at A 3.7873 wf 0.23987 (the pass followed L: the corner has one root, of L type) |
| walk R root south on A 3.7873 | `diagR/walk_south.py` | 0 | reached (3.7873, 0.20654): F_3 0.022307-0.598465i, a second root there the map did not hold |
| R SW, R SE (R anchor, `--anchors_extra diagR/anchors_R.json`) | `box --sheet=R --quarter=SW,SE` | 0 | unresolved: no value at (3.7248, 0.20654) (SW); (3.8498, 0.20654) and (3.9123, 0.23154) (SE) |
| L SW, L SE | `box --sheet=L --quarter=SW,SE` | 0 | unresolved: (3.7248, 0.20654) and sheet break (3.7873, 0.25654) F_3 step 0.0657; (3.9123, 0.23154) and (3.8498, 0.25654) |
| walks on the south edge (wf 0.20654) | `diagR/walk_edge.py west|east` | 0 | R root valued A 3.7395 to 3.7873 and 3.6623 to 3.7077; nothing between (gap 0.032); R changes sign between A 3.73949 and 3.73969 (R is real times a fixed direction) |
| J_3 at the gap | `diagR/jac_gap.py` | 0 | det J_3 positive at all 10 points; smin/smax 0.052 (A 3.7077) and 0.027 (A 3.7395) against 0.36 at 3.687 and 0.43 at 3.7467; max abs Y 1.4 |
| csv | `sheetcount.py csv --out=csvsrc --csv=sheetcount_box.csv` | 0 | 5 rows |
| wrap_prose --since origin/main / proof_status_lint / check_links / check_csv_makers / check_la_sites | | 0 each | 0 files over 120; 0 broken of 1662 links; 0 sites left |
| make_doc_index.py check | | 1, then 0 after `write` | the failure was my new file (inner_stokes count 38 to 39), not origin/main (checked on a clean origin/main worktree: pass) |

## For t5's condition (acceptance rule)
The design's rule (limit 0.5 jump + 1e-3) rejected smooth points. The final rule: a bisection midpoint is accepted within min(0.02, 0.75 jump + 3e-3) of the mean of its ends; a mean-seeded point beyond 0.02 is refined by a walk from the nearest valued point (reach 0.1), and stays without value if the walk fails. Their file: `accept_stats.txt` (from the `.acc` files, hinted rows with jump above 0).
- Run 1's two points: (3.7560956, 0.30654321): jump 0.0216, old limit 0.0118, distance 0.0129, rejected; final rules: jump 0.0033, distance 0.0086, limit 0.02. (3.7639081, 0.26591821): jump 0.00035, old limit 0.0012, distance 0.0016, rejected; final: jump 0.0032, distance 0.00088. Run 1's log and `.rej` are kept in `boxNW/`.
- Points accepted by the new rule only: NW run 4: (3.7560956, 0.30654321) distance 0.0086 against old 0.0027, and (3.7717206, 0.30029321) distance 0.0040 against 0.0018. First R SW and R SE passes: (3.7873456, 0.24404321) distance 0.0193 against 0.0173. None in the final R SW, R SE, L SW, L SE passes.
- Largest accepted distance from a hint, and largest edge step, per corner (the 0.034 gap is the smallest gap between two roots of S_3 at one point):

| corner | max distance from hint | max edge step | largest end spread of a bisected piece |
|---|---|---|---|
| NW on R | 0.0086 | 0.0099 | 0.0128 |
| R SW (final) | 0.0086 | 0.0094 | 0.0568 |
| R SE (final) | 0.0086 | 0.0094 | 0.0293 |
| L SW | 0.0102 | 0.0094 | 0.0568 |
| L SE | 0.0112 | 0.0094 | 0.0491 |
| R SW, R SE first passes | 0.0193 | 0.0094 | |

The spread of a piece is where continuity bisection starts (it exceeds 0.034 where the pass crosses the two roots' gap); the accepted steps after bisection are at most 0.0099. No point in SW or SE jumped by more than 0.02 and was accepted: points beyond 0.02 were refined by a walk or left without value (`.rej` files).

## Deviations
- Acceptance: three rule changes after the first NW runs rejected smooth points (above).
- Forecast misses: R SW and R SE wall time (forecast 3 to 8 h, took 40 to 45 min, the loop ends early); first R SW/SE were anchored on the wrong root (my forecast did not foresee the south corner holds two roots, the map one).
- NE not run: no anchor at its corner.
- One foreground `sleep 45` against the no-sleep rule; `diagR/walk_south.py` first launch lacked a `__main__` guard (spawn re-import), relaunched.

## Not done
NE; the L sheet's NW; pseudo-arclength continuation through the fold (item 5 of t5's list, not to be started); the xi1 and extended-precision controls of the design (items 5 to 7 of its section 4); a second implementation. The walk and J_3 scripts live in `~/Source/out-1076s/diagR/`, not in the repository.

## Wrong or stale in the notes
- The design (`fu022mp_sheet_design/README.md`) reads the map's south edge as "L-type from A 3.7873"; the map holds one root at (3.7873, 0.20654), the L root, but a second root (R) exists there (walk). Its section 1 sketch of "two folds" is replaced by the gap above.
- The design's "no value at (3.7248, 0.20654)" is inside the R root's gap on that row (3.7077 to 3.7395), not an isolated failure.

## Proposed findings row (status word included, under 400 chars)
#1076 sheet count: R sheet NW winding -2.8e-16 no zero; R and L lower quarters unresolved (R root on wf 0.20654 has no value for A 3.7077-3.7395, J_3 near singular at both ends); lower half uncounted, NE not run. *numerical evidence* (sheetcount.py, wip/i1076-sheet).

## Proposed issue comment
The last box of the M = 3 count is not closed. On the sheet continuous with the known zero (R, chain from the known solution lands on it), NW has winding -2.8e-16 and no zero (213 points, max distance of an accepted point from its hint 0.0086, against the 0.034 root gap). SW and SE are unresolved on R and on L: the R root at wf 0.20654 has no value for A in (3.7077, 3.7395), with det J_3 positive and its smallest singular value over its largest falling to 0.05 and 0.03 at the ends; a fold past the last valued point fits, not shown. Lower half: no zero counted, none excluded. NE not run (no anchor at its corner). Pseudo-arclength continuation through the fold would be the next step. *numerical evidence*; code `solver/inner_stokes/sheetcount.py`, table `sheetcount_box.csv`, branch `wip/i1076-sheet`.
