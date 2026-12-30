# Report: does a black hole start to form when the first light ring appears

Branch `wip/i1335-ringidea`, note `notes/RING_THRESHOLD.md`, raw folder `I1335-ringidea-dh370` (raw2). Date 2026-12-30.

## Verdict

1. Held still, solution 1 has a ring at some moment of its echo up to D about 4.6 (interpolated crossing 4.63 / 4.59 / 4.49 for s = 0 / 0.5 / 1) and none from D 4.75, in both slicings.
2. In the collapse the ring of the cone-slice indicator comes before the black hole by 7.3 % of p* (Gaussian D 4), 0.49 % (shell D 4), 0 within 1e-10 (Gaussian D 5) and 20 % (Gaussian D 3.4, N 320): a close estimate, exact in none.
3. The largest ray turning angle levels off at 1.88π, 2.07π, 1.49π at D 4 and D 5 (same at N 160 and N 320 for D 4) and rises by about π per decade of 1 − p/p* at D 3.4 up to 5.2π, then the grid (about two echoes) sets the level: a closed ring is felt at D 3.4 and not at D 4 or 5.

Statements that survive the slicing change: rings exist at D 4 and are absent at D 5 and above, and the crossing D moves by 0.14 (4.63 to 4.49). The size of the largest M does not survive (D 10: 0.57 at s = 0, 0.20 at s = 1).

## Commits (branch, on e76de7952)

- 633125ec5 newmath: add ring_threshold.py, Hod's estimate in D dimensions and held-still ring scan
- 7d4dc0c4b ring_threshold: add collapse bisection and a faster ring count
- 2dcdae1e1 ring_threshold: add ray control, angles and p* control commands
- f5c871fcc ring_threshold: add scan and document the collapse commands
- 5c912d555 ring_threshold: add summary of p* and p_ring brackets and extra flags
- 10bf3cfab ring_threshold: add held and angle tables and the picture
- f56f1c87e ring_threshold: check p* against the null-cone note's value
- 458b07076 ring_threshold: add D 4.5 state and the D where the indicator crosses 1
- 45d0e25fd ring_threshold: run the pctl control at the note's disp and all digits of p
- 9f3319739 ring_threshold: add the p* convergence table
- 847d25aa0 ring_threshold: add the D 3.4 turning angles and draw them
- 091028f1c ring_threshold: add the D 3.4 row of the p* table
- 0e227342b ring_threshold: add the D 3.4 section and the verdict to the note
- cfd789375 ring_threshold: register the D 3.4 N 160 table, index the note

Raw repository: 4bef4f87 (and e9c2845d, 0c6829a4 before it). Titles over 72 characters, pushed and not amended: 633125ec5 (87), 45d0e25fd (75). The branch is based on e76de7952; origin/main has moved to c4f570fd2.

## Commands

| command | exit | decisive line |
|---|---|---|
| `python3 wrap_prose.py --since origin/main` | 0 | 0 of 402 files gained prose lines over 120 since origin/main |
| `python3 proof_status_lint.py` | 0 | proof_status_lint: 0 lines listed, 56 results in the reference |
| `python3 check_links.py` | 0 | 3381 links checked, 0 broken (40 in quoted proposal text, also resolved from the root); 0 split table rows |
| `python3 make_doc_index.py check` | 0 | check: pass |
| `python3 check_csv_makers.py` | 0 | 1070 tracked CSVs: 967 named by a script, 175 covered by the registry (73 by both), 154 registry rows |
| `python3 make_doc_index.py write` | 0 | wrote notes/README.md (210 notes) and SOFTWARE.md's folder list |
| `check_la_sites.py` (solver/proof) | 0 | check_la_sites: 398 files (370 under solver/proof, 28 outside it), 3215 sites, 3215 exempt (132 in the 30 file |
| `ring_threshold_draw.py --check` | 0 | 86 marks against the tables |
| `--mutate=point`, `--mutate=unit` of it | 1, 1 | CHECK FAILED |
| `ring_threshold.py summary ...` | 0 | all checks passed (`--mutate=flip`, `--mutate=ref`: 1, 1) |
| `ring_threshold.py angles` D 3.4 N 320, N 160, D 4 N 320 | 0 | all checks passed (k = 9 at N 320 failed the dispersal check and is not in the table) |
| the other controls (hod, static, rays, pctl, conv, cross) | 0 / 1 as designed | note section 8 |

## Not done

- D 3.4 is resolved for about two echoes (third Δ is −16 %); p* at D 3.4 is not converged in N (+0.098 % from N 160 to N 320); p_ring at D 3.4 only at N 320.
- Solution 2 at D 3.73: states are not stored. Solution 2's largest M sits at the scan edge (lower bound).
- Only three families/D combinations in the collapse (plus D 3.4); one resolution each except D 4 and D 3.4 angles.
- The shell's early ring (u = 5.12 in a run that disperses) was not looked into.

## Things to know

- The issue number mismatch: #1335 is titled "Non-spherical perturbations of solution 1".
- No `running` label and no "started" comment on the issue, per the task text.
- The private patch of `null_collapse` (`--nr --npsi --kexit --dspawn --cstep --stopm`, rays) is not committed; its diff is in the raw folder. `near_null.py` is driven from `nc/tune.py`, also raw only.
- 8 pilot runs of the Gaussian at N 80 came before the first forecast (disclosed in forecast.md).
- A third process ran briefly twice (limit 2), once of them during the D 4.5 sampling.
- The D 4.75 state is converged only to |F| 1.1e-12 at M 128 (I1231-macm3b README).
- The first `ring_threshold_echo.csv` was stale; moved to Trash and regenerated by `held`.
- `notes/NEAR_SECOND_NULL.md` exists only on `wip/i1331-nulledge`.
- The pctl control failed twice (dispersal fraction 0.1; then p rounded to 10 digits) before passing with the note's 0.001 and 17 digits; the verdict at N 640 flips with a change of 7e-12 in p. VOID logs kept.
- VOID runs: r1, the pctl logs, the first D 3.4 pring start (wrong binary, usage error, no run).
- Hod's printed eq. 17 has no factor ½ on C''; 6/25 at D 4 is reproduced with it (what was tested, not a claim about the paper).
- `open` is not installed on this machine, so the SVG was not opened in a browser; it was rendered and read with render_svg.py.
- The home network was down 09:52 to 13:19 UTC; the cap moved by 3.5 hours.

## Wrong in the notes

Nothing found wrong. RING_END.md's D 3.4627 is consistent with the D 3.4 angle growth.

## Proposed findings row

Numerical evidence: a held-still light ring of solution 1 exists up to D about 4.6; in the collapse the ring precedes the black hole by 0.5 to 20 % of p*; the ray turning angle levels off at D 4 and D 5 and grows by about pi per decade at D 3.4 (N 320, two echoes). Note RING_THRESHOLD.md, raw I1335-ringidea-dh370.

## Proposed issue comment

The idea was tested in three meanings of "ring". Held still, solution 1 has a ring up to D about 4.6 and none from 4.75. In the collapse the cone-slice ring precedes the black hole by 7.3 % of p* (gauss D 4), 0.49 % (shell D 4), 0 (gauss D 5), 20 % (gauss D 3.4). The largest ray angle levels off at D 4 and 5 and rises about pi per decade at D 3.4 until the grid limit. Branch wip/i1335-ringidea, raw I1335-ringidea-dh370.
