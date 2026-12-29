# REPORT: solution 5's growing rates in double-double and the first pair's meeting (#1326)

**Verdict.** Solution 5's first pair meets on the real line at D = 39.0 (38.95 to 39.06 over fit degrees 1 to 3, two point sets and the choice of the D 38 block; a spread over fit choices, not an error bar). It is still a pair at D 40.5 (2.000929 ± 0.098086i) and two real rates at D 38 (2.076218, 1.916025), so 41.5 is out and 38.8 is 0.2 below the fits, inside its written range 38.2 to 39.3. Solution 5 has 9 growing rates and the two known modes (11 roots) at all 7 D from 49.79 to 35.5, with winding 11 equal to the list's length.

Branch `wip/i1326-findd`, note `notes/MODES_FINITE_D_DD.md`, table `solver/inner_conv/data/mode_finite_dd.csv`, raw `I1326-finite-dd-dh370` (raw repository commit 10f394d).

## Commits (tip before this file: 496fccdba)
10 commits db09e81f9 .. 496fccdba. Title lengths are at most 72 except 044336f6d ("unwrap the determinant's phase by its slope, add winding command", 80), which was pushed before I measured it; I did not amend it.

## Commands and results (all from the worktree, 5 procs, nice 10)
| command | exit | decisive line |
|---|---|---|
| `mode_finite_dd.py check --J=12 --M=9` | 0 | (a) 5.0e-16, (c) winding +8 against 8, (d) Newton converges |
| same with `--mutate=term`, `--mutate=drop`, `--mutate=f64` | 1, 1, 1 | the controls fail |
| `compare` solution 3 D 24.4812 (J 110, M 33) | 0 | 5 float64 rates within 2.7e-6 |
| `compare` solution 4 D 38.9488 (J 110, M 33) | 0 | 7 rates within 3.2e-4 |
| same with the term left out | 1 | 7 rates 0.02 to 0.16 away |
| `compare` solution 4 D 30.5369 | 0 | 2 rates within 5.9e-5, known modes 1.1e-3 |
| `winding` D 49.79, 43, 40.5, 38, 35.5 at 0.5 and 0.25 | 0 | +11 each, list 11 |
| `winding` D 46.9096, 46 at 0.5 | 0 | +11, list 11 |
| `finite_dd_meeting.py selftest` / `--mutate=shift` | 0 / 1 | planted zero 38.8 recovered / 0.5 off |
| `finite_dd_meeting.py fit` | 0 | zeros 38.953 to 39.029 (default), 39.007 to 39.063 (160:25 from D 36) |
| wrap_prose, proof_status_lint, check_links, make_doc_index check and write, check_la_sites, check_csv_makers | 0 each | |

Times: build (J 160, M 25) 711 to 737 s wall; spectrum 135 to 160 s; winding 180 to 215 s per pass; (J 200, M 25) build 1362 s, spectrum 584 s; (J 160, M 33) build 1482 s.

## Comparison with float64 (brief's numbers, not stored in the repository)
D 43: pair 2.003437 ± 0.161518i, front 1.487496, known modes off 3.5e-4, 5.3e-4 against float64's 2.00456 ± 0.16127i, 1.4870 (8.8e-3, 1.1e-3). D 40.5: 2.000929 ± 0.098086i, front 1.443081 against 1.99953 ± 0.09756i, 1.4456. Same meeting near 39.0.

## Not done
- (J 160, M 33) at D 38: built, spectrum ended after 38 min with no root (the dependence on M is unmeasured). No second block at D 49.79, 46.9, 46, 43, 40.5, 35.5.
- D 35.5: second known mode 1.3e-3 off, over the 1e-3 cut; no larger block.
- Winding step 0.25 at D 46.9096 and 46. The pilot at (J 140, M 41). The `--mutate=f64` control at a large block of solution 5.
- Solution 5 below D 35.5; solutions 6 and 7.

## Wrong in the notes
Nothing found wrong. MODES_FINITE_D.md Sec. 6 still lists "solution 5 below D 100" as not done; the new note covers D 35.5 to 49.8 and I left that file alone.

## Proposed findings row
tool-gap: wait-arriba log sees only new lines without --existing; a queue waited 14 min on a line already written. A check with a wait should default to --existing or print a warning.

## Proposed issue comment
Solution 5 in double-double (block J 160, M 25, 11 roots and winding 11 at D 49.79 to 35.5): the first pair is 2.0009 ± 0.0981i at D 40.5 and two real rates 2.0762, 1.9160 at D 38. Fits of the signed half-square give the meeting at D 39.0 (38.95 to 39.06, a spread over fit choices). 41.5 is out; 38.8 is 0.2 below. Not measured: dependence on M. Note and table on `wip/i1326-findd`, raw `I1326-finite-dd-dh370`.
