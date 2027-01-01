# #1331 report: a collapse that starts near solution 2, tuned in double-double

## Verdict

No visit. With four growing amplitudes of solution 2 tuned in double-double (D 4), both sides of the last bracket (a horizon
at s 19.14, a dispersal at s 20.44) follow solution 2's orbit for four half periods of 3.8482 and leave along the fast
mode with H at the center reaching −0.011 and +2.02; no extremum of ±1.546 and no gap of 1.7227 appears.
Bisecting x1 with the 1.76 mode seeded at 1e-8, 1e-11 and 1e-14 gives the same: both ends leave solution 2 at clocks 9.2
to 13.9 with gaps below 3.7 and above 2.9 (*numerical evidence*, D 4 only). The dwell is 17 to 20 in s, not 25 to 27.6,
because the double-double floor (residual 1.5e-25 for solution 2) sets the fast amplitude to 1e-30 at best.

## Commits (branch wip/i1331-cascade_dd)

| commit | title |
|---|---|
| 0c165a14c | newmath: add flow_cascade, a run of the flow on a stored orbit |
| c4c5e0dd6 | newmath: add cascade_dd.py, modes, tune and bisect of flow_cascade runs |
| fd5395be6 | newmath: add visit and check readouts and a trace of retries |
| 54f5daf96 | newmath: add notes/CASCADE_DD.md and the flow_cascade README |
| 0832d08bc | notes: wrap CASCADE_DD and regenerate the document indexes |
| f296a735c | notes: add the V1-seeded bisections to CASCADE_DD |

Raw output: choptuik-large-d-raw2, folder `I1331-cascade_dd-dh610/` (commits 2aac5074 and 6e297082).

## Commands

| command | exit | decisive line |
|---|---|---|
| `cascade_dd.py visit chk/s1.rec` (solution 1 tuned, 12.3 half periods) | 0 | two extrema 1.7227 apart, ±1.546 |
| `cascade_dd.py visit r6/v_lo.rec`, `v_hi.rec` | 3, 3 | last gaps 2.07 and 2.61 |
| `cascade_dd.py visit r7/end_*.rec` (six runs) | 3 each | last gaps 2.897 to 3.663 |
| `cascade_dd.py check chk` | 0 | solution 1 visits, both solution 2 ends do not |
| `cascade_dd.py check chk --mutate=swap` | 1 | check fires |
| `flow_cascade run … mutate=sign` (cs_lo, cs_hi) | horizon at step 1 | s 0.001665 |
| `flow_cascade run …` with b wrong by 1e-3 (cb_lo, cb_hi) | blow-up | s 5.169, f 0.29 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 459 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4725 links checked, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 0 left, 0 stale |
| `check_csv_makers.py` | 0 | 1454 tracked CSVs |

The control "solution 2's profile in place of solution 1's" was replaced by `check --mutate=swap` on the extrema readout.

## Not done

- b is not tuned apart from x1, and no quantity with two signs was measured to say how "b too large" differs from "b too small".
- The decay rate −0.894691 is not measured: no approach to solution 1 was seen.
- The profile distance to solution 1 is not measured. The curve distance in (H, f, p) failed its control (solution 2's own orbit is within 0.063 of solution 1's curve).
- The eps = 1e-3 bisections (`r4`, `r5`) close on a numerical branch (retry of a piece with split steps), not a result.
- No run on the 25 to 27.6 dwell.

## Wrong in the notes

- The shift mode is said to have rate 1. Measured: +0.613855 (solution 1) and +0.338987 (solution 2).
- Polished double-double residual is said to be below 1e-28. Measured: 1.3e-26 (solution 1) and 1.5e-25 (solution 2).
- The dwell of 22 to 27 in s is not reached: 17 to 20.
- The task asked for a running label and a started comment; neither was made, since no comment on the issue was allowed.

## Forecast scored

| item | forecast | result |
|---|---|---|
| polish residual | below 1e-28 | wrong: 1.3e-26, 1.5e-25 |
| undisturbed solution 1 leaves | s 28 | 23 to 26.7 |
| time per half period | 6 s | 5 s |
| stage 2 | 14 to 16 half periods | 12.3 |
| bisection end clock (eps = 1e-3) | 9 ± 2 | wrong: 4.4 to 4.8, a branch artifact |
| stage 3 visit | 20% | no visit |
| stage 4 rate | 0.89 | not measured |
| four-amplitude tune | 8 steps, dwell 20 to 22 | noise floor, dwell 17 to 20 |
| V1 ladder | rising clocks, no visit (80%) | as forecast |

## Relations

R173 sharpened (no visit within 17 to 20 in s at D 4, four amplitudes tuned in double-double). R174 and R216 unchanged.

## Proposed findings row

D 4, double-double flow: a start tuned in solution 2's four growing amplitudes and bisected in x1 leaves solution 2 along its fast mode at s 19 to 20 (noise floor 1e-30) and ends in collapse or dispersal; the last bracket shows no extremum of ±1.546 and no 1.7227 gap on either side, and 1.76-mode-seeded brackets at 1e-8 to 1e-14 agree. R173 sharpened. *numerical evidence*

## Proposed issue comment

Done in wip/i1331-cascade_dd (tip in the branch). Answer: no visit of solution 1. Both ends of the last x1 bracket (horizon at s 19.14, dispersal at s 20.44) keep solution 2's gap 3.8482 to s 17.07 and then leave along the fast mode without a gap of 1.7227; three brackets seeded with the 1.76 mode at 1e-8, 1e-11, 1e-14 agree. The dwell stops at 17 to 20 because of the double-double floor. Not done: b tuned apart, the decay rate, the profile distance. Details in notes/CASCADE_DD.md and REPORT.
