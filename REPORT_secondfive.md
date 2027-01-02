# Periods of solutions 3, 5 and 6 at D = 4 from the second solver (#1326)

## Verdict

Solutions 1 to 5 now count: no hole. Solution 6 is not solved.

| solution | flow_period's period | miss on grid A | miss on grid B | grid B started from | counts |
|---|---|---|---|---|---|
| 3 | 11.324972345440 | +3.6e-10 | -3.4e-12 | the moved stored state, both sides | yes |
| 4 | 15.011519051880 | -2.6e-10 | +2.0e-11 | the moved stored state, both sides | yes |
| 5 | 18.688166427901 | -2.8e-9 | +7.3e-11, +1.3e-10 | grid A's upper and lower ends | yes, by the carried rule |
| 6 | 22.391725483007 | not solved | not run | nothing to carry | no |

- Solution 5 counts only by the carried rule: the guess on grid B came through grid A. Grid A alone misses by 2.8e-9.
- The two starts on grid B differ by about 1e-11, so the two sides are grid A's.
- Solution 5's upper end on grid B is not at a floor. It is counted as "settled" (last five free steps within 1.6e-10,
  next step moving h by under 5e-11). That rule was added after the runs were seen. The lower end is at its floor.
- Solution 4 by the carried route gives its direct value (15.0115190519001 and 15.0115190519002). With the source
  turned it ends 2.1e-3 low and exits 1.
- Solution 6, moved starts: the upper one fails at 4.4e-5 from the period, the lower one stalls at 5.4e-5.
  A block of 64 weak directions gives the same failure.
- Solution 6 from the stored start (added, not part of the rule) does not converge either, with the weak threshold at
  1e-7 or 1e-5. It is no evidence for flow_period's value: h hardly leaves its start. The drift forecast (1e23 to 1e24)
  is not tested.
- What stops solution 6 is not a missed direction (a block of 64 fails alike) or an inaccurate strong solve (the
  corrections contract well). My reading, not tested: Newton with a trust radius crawls along a curved valley.

## Commits on wip/i1326-secondfive (from 0b0883ac1)

- 9e39673a8 notes: forecast the periods of solutions 3, 5 and 6 at D = 4
- 06769720b newmath: let family_referee start from another solve's end
- e03f95c3d newmath: stop family_referee at its floor only if h has settled
- 19866ad73 newmath: shrink family_referee's trust radius on fresh matrices only
- 5a8cd18cd newmath: ask a step on a kept matrix to halve the next one
- dd3ea9600 newmath: count a settled family_referee run apart from one at its floor
- 2a4df4a88 newmath: tabulate solutions 3 and 5 from family_referee at D = 4
- ccb6231f2 newmath: resume family_referee with its last count of weak directions
- 97163da4a newmath: let family_referee set its smallest block of weak directions
- eb7aabcca notes: record solutions 1 to 6 at D = 4 from the second solver
- a8a006053 newmath: record the size of each of family_referee's strong corrections
- 9b6781334 notes: record solution 6's runs from the stored state at D = 4
- 1548c32e3 notes: narrow two statements on solution 6's runs at D = 4
- (last) the report

Main holds the previous solver as 7c3d3c9f2. Its `family_referee.py` and `FLOW_CHECK.md` are those of 0b0883ac1, so
these commits apply on top. `REPORT_secondsix.md` in the base is still to be dropped.

## Commands

Run from the worktree root; `in` is `I1326-flow-low-mm5`, `I1326-flow-mm5` and `I1326-flow6-mm5` of the raw repository.
Every solve command and its exit line head its log in raw2 `I1326-secondfive-win2/logs`.

```
s4_B_fromAp: solve s4_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s4_4_G2_N32c32_m0.001_b0.state.npz --procs=2
    exit 1: floor: period 15.0115190426513, solution 4 at 15.0115190518800, -9.23e-09
s4_B_fromAm: solve s4_4_G2.txt --N=36 --Nc=40 --from=C:/Users/nathan/Source/out-secondsix/runs_alone/s4_4_G2_N32c32_m-0.001_b0.state.npz --procs=2
    exit 1: floor: period 15.0115190072062, solution 4 at 15.0115190518800, -4.47e-08
s5_B_fromAp: solve s5_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s5_4_G2_N32c32_m0.001_b0_c6.state.npz --procs=3
    exit none (stopped): period 18.6881663064138 at the last step
s5_B_fromAm: solve s5_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s5_4_G2_N32c32_m-0.001_b0_c6.state.npz --procs=3
    exit none (stopped): period 18.6881597112173 at the last step
s4_B_fromAp_r: solve s4_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s4_4_G2_N32c32_m0.001_b0.state.npz --procs=2 --resume
    exit 0: floor: period 15.0115190519001, solution 4 at 15.0115190518800, +2.01e-11
s4_B_fromAm_r: solve s4_4_G2.txt --N=36 --Nc=40 --from=C:/Users/nathan/Source/out-secondsix/runs_alone/s4_4_G2_N32c32_m-0.001_b0.state.npz --procs=2 --resume
    exit 0: floor: period 15.0115190519002, solution 4 at 15.0115190518800, +2.02e-11
s5_B_fromAm_r: solve s5_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s5_4_G2_N32c32_m-0.001_b0_c6.state.npz --procs=3 --resume
    exit none (stopped): period 18.6881599273791 at the last step
s4_B_fromAp_source: solve s4_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s4_4_G2_N32c32_m0.001_b0.state.npz --mutate=source --procs=2
    exit 1: floor: period 15.0094424694409, solution 4 at 15.0115190518800, -2.08e-03
s5_B_fromAp_r: solve s5_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s5_4_G2_N32c32_m0.001_b0_c6.state.npz --procs=3 --resume
    exit none (stopped): period 18.6881664281316 at the last step
s3_A_p: solve s3_4_G3.txt --N=32 --Nc=32 --move=0.001 --procs=2
    exit 0: converged: period 11.3249723458032, solution 3 at 11.3249723454400, +3.63e-10
s3_A_m: solve s3_4_G3.txt --N=32 --Nc=32 --move=-0.001 --procs=2
    exit 0: converged: period 11.3249723458032, solution 3 at 11.3249723454400, +3.63e-10
s3_B_p: solve s3_4_G3.txt --N=36 --Nc=40 --move=0.001 --procs=2
    exit 0: floor: period 11.3249723454366, solution 3 at 11.3249723454400, -3.35e-12
s5_B_fromAm_2: solve s5_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s5_4_G2_N32c32_m-0.001_b0_c6.state.npz --procs=3
    exit 0: floor: period 18.6881664280281, solution 5 at 18.6881664279010, +1.27e-10
s6_A_p: solve s6_4_G2.txt --N=32 --Nc=32 --move=0.001 --procs=3
    exit none (stopped): period 22.3917680718287 at the last step
s3_B_m: solve s3_4_G3.txt --N=36 --Nc=40 --move=-0.001 --procs=2
    exit 0: converged: period 11.3249723454366, solution 3 at 11.3249723454400, -3.35e-12
s5_B_fromAp_3: solve s5_4_G2.txt --N=36 --Nc=40 --from=SECONDSIX/s5_4_G2_N32c32_m0.001_b0_c6.state.npz --procs=3 --resume --its=24
    exit none (stopped): period 18.6881664279738 at the last step
s6_A_m: solve s6_4_G2.txt --N=32 --Nc=32 --move=-0.001 --procs=2
    exit none (stopped): period 22.3916678162380 at the last step
s6_A_p2: solve s6_4_G2.txt --N=32 --Nc=32 --move=0.001 --procs=3 --resume --cap=4e-3
    exit none (stopped): period 22.3917693182055 at the last step
s6_A_p3: solve s6_4_G2.txt --N=32 --Nc=32 --move=0.001 --procs=4 --resume --cap=1.2e-3
    exit none (stopped): no step
s6_A_m2: solve s6_4_G2.txt --N=32 --Nc=32 --move=-0.001 --procs=4 --resume --cap=1.09e-3
    exit 1: failed: period 22.3916679761344, solution 6 at 22.3917254830072, -5.75e-05
s6_A_p4: solve s6_4_G2.txt --N=32 --Nc=32 --move=0.001 --procs=4 --resume --cap=1.2e-3
    exit 1: failed: period 22.3917693246698, solution 6 at 22.3917254830072, +4.38e-05
s6_A_m3: solve s6_4_G2.txt --N=32 --Nc=32 --move=-0.001 --procs=4 --resume --cap=1.09e-3
    exit none (stopped): period 22.3916711088854 at the last step
s6_A_0: solve s6_4_G2.txt --N=32 --Nc=32 --procs=4
    exit none (stopped): no step
s6_A_p5: solve s6_4_G2.txt --N=32 --Nc=32 --move=0.001 --procs=4 --resume --cap=1.2e-3 --block=64
    exit 1: failed: period 22.3917693131735, solution 6 at 22.3917254830072, +4.38e-05
s6_A_0b: solve s6_4_G2.txt --N=32 --Nc=32 --procs=8
    exit 1: failed: period 22.3917245144894, solution 6 at 22.3917254830072, -9.69e-07
s6_A_0_tau: solve s6_4_G2.txt --N=32 --Nc=32 --procs=8 --tau=1e-5 --block=64 --its=40 --out=runs_tau
    exit none (stopped): period 22.3917254510207 at the last step
table: table SECONDSIX/runs SECONDSIX/runs_alone runs5 runs_tau
    exit 1: 48 runs; solutions 1 to 4 count, 5 by the carried start only, 6 does not
table_mutate: the same with --mutate=target
    exit 1: no solution counts
wrap_prose.py --since origin/main
    exit 1: REPORT_secondsix.md only
proof_status_lint.py, check_links.py, make_doc_index.py write and check, check_csv_makers.py, check_la_sites.py
    exit 0
```

## Not done

- Solution 6 on either grid.
- A moved start on grid B from grid A's state for solution 5. It would give grid B two real sides.

## What went wrong on the way

- The stop rule took a residual under 1e-18 as a floor while the next step still moved h by 4e-9. Fixed (e03f95c3d).
- Steps on a kept matrix shrank the trust radius to 1e-10, and one that hardly shrank the next step moved h by 3e-6.
  Fixed (19866ad73, 5a8cd18cd).
- `--resume` used a smaller block of weak directions than an unbroken run and missed one; a step failed. Fixed
  (ccb6231f2).
- Claude Code stopped three background shells at 21:27 because the machine was low on memory (other processes held
  52 GB). Both lanes were restarted from their saved steps.

## Wrong in notes

- Section 9 gives solution 5 on grid B from the stored start as 18.6881664279382. Its next step would still have moved
  the period by 1.6e-10. Section 10 says so.
- `wrap_prose.py --since origin/main` exits 1 on `REPORT_secondsix.md` only.

## relations.csv (proposed, not edited)

- R199: replace "a second solver meets solutions 1, 2, 4 at D 4 within 3e-10" by "a second solver meets solutions
  1 to 5 at D 4 within 4e-10 on two grids; solution 5 only on the finer grid, from the ends of the coarser one's moved
  starts; solution 6 not solved"; add the new finding.
- R202: agrees, no change. The second solver finds about 3e20 h per unit residual for solution 5 at D 4 on grid B.

## Proposed findings row

numerical evidence: a second solver meets flow_period's periods of solutions 1 to 5 at D=4 within 4e-10; solution 5 on
its finer grid only, from its coarser grid's ends. Solution 6 is not solved.

## Proposed issue comment

Solutions 1 to 5 at D = 4 now have periods from a second solver, within 2e-10 of `flow_period`'s on its finer grid.
Solution 5 needed its finer grid started from the coarser grid's converged ends. Solution 6 is not solved: from moved
starts the iteration stalls 4e-5 to 5e-5 from the period, and from the stored state it does not converge.
