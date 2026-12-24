# #1326 ladder report (dh370, branch wip/i1326-ladder)

## Verdict
A fifth zero exists at M = 5: (A, ω/ω∞) = (5.455002685, 1.362650708), |r1| 1.1e-32, winding +1 in its cell, |F5/F3| 0.108,
Δ* = 1.2064 (numerical evidence). At M = 7 it is NOT confirmed: no M = 7 tune finished, so #1027's rule is not applied and
no Z3 row was added to third_zero_zeros.csv. The sixth zero was not tried. No law of the ladder was found: left-out fits
miss by 7e-2 to 2e-1 spacings (bar 1e-2).

## Commits (tip: see hc message)
- e6c7b365 zero_ladder.py
- 4e264937 fifth_zero_checks.sh
- 6736887d M = 5 table and --z3_m5
- 6382d070 zero_ladder.csv
- 5f2c414d fifth_zero_cells.csv, fifth_zero_points.csv
- f73f507b HARMONY.md "A fifth zero?" (40 lines), SOFTWARE.md folder list
Raw: I1326-dh370/ladder in choptuik-large-d-raw (f86d624b3).

## Commands, exit codes, decisive lines
| command | exit | decisive line |
|---|---|---|
| `third_zero.py locate` M 5, from Z2 + (0.05, 0.02) | 0 | LOCATED 4.944904790, 1.281204278; stored differs 9e-9, 1.3e-8 (bar 1e-6) |
| same with `--iters=1` (control) | 1 | NOT LOCATED, \|r1\| 1.3e-23 |
| `third_zero.py locate` fifth zero, M 5 160 bit | 0 | LOCATED 5.455002685, 1.362650708, \|r1\| 1.090e-32 |
| `third_zero.py cells` final grid | 0 | 174 points, 173 valued; CLEAR 105, REFINE 17, INCOMPLETE 2, ZERO 1 leaf cells |
| `fifth_zero_checks.sh grid2.jsonl` | 0 | plant counted; noplant fails; drop reports; unreadable 0 valued |
| `fifth_zero_checks.sh grid2.jsonl --mutate=blind` | 1 | unreadable records were valued |
| `zero_ladder.py --M=5 --z3_m5=... --write` | 3 | no model is a law (scores 7e-2, 2e-1, 2e-1) |
| `zero_ladder.py --M=5 --z3_m5=... --mutate=point` | 1 | scores change by -7.9e-3, -2.3e-2, +2.4e-2 |
| wrap_prose.py --since origin/main | 0 | 0 of 172 files gained long lines |
| proof_status_lint.py | 0 | 52 results |
| check_links.py | 0 | 1736 links, 0 broken |
| make_doc_index.py check (after write) | 0 | pass (first run failed: SOFTWARE.md stale; write fixed it) |
| check_la_sites.py | 0 | 0 left |
| check_csv_makers.py | 0 | 302 tracked CSVs |
| check_numbers.py --selftest (venv python) | 0 | 0 items differ |

Area of the M = 5 box (0.175): CLEAR 88.4%, ZERO 2.9%, REFINE 3.0%, INCOMPLETE 5.7%. 128-bit order-18 numerics (r1 to 7 digits
of 160-bit at one point).

## What is not done
- M = 7 tune, two radii, `verdict`, Z3 rows in third_zero_zeros.csv, M 3 → 5 shift of the fifth zero.
  Cause: the M = 7 tune from M = 5 harmonics (+ Z2's shifts) spent 4900 s in one evaluation (arc h 3.7e-6); from harmonics
  extrapolated from Z1 and Z2 the step fell to 1.6e-5 at t 0.70 after 3500 s. Z2's evaluations take 280 s. A continuation
  in small A steps from Z2's tuned M = 7 point is the way; it costs hours per step under this load (12-17).
- 17 REFINE and 2 INCOMPLETE leaf cells in the grid.
- The sixth zero.
- The `--mutate=point` control cannot fail the 1e-2 bar with a 1e-3 move; it exits 1 on the change of scores instead.
- M = 5 model forecasts of the fifth zero were computed after `locate` printed its iterates (not blind). The M = 7 ones were blind
  but are untested.

## Wrong or odd in the notes / data
- second_zero_by_M.csv has four `known,5` rows (readers must pick by method).
- The grid's bilinear zero at M = 5 (5.4656, 1.3424) is 0.02 off in w from the located zero; grid estimates near the 128-bit floor are not zeros.
- HARMONY.md's Z1 M = 5 zero is given to six digits only; zero_ladder.csv uses it as given.
- My forecast that the first M = 7 evaluation takes about an hour was wrong (forecast.md).

## Proposed findings row (≤ 400 chars)
numerical evidence: #1326 fifth echoing zero at M = 5 (A 5.455003, w 1.362651, Δ* 1.2064, |F5/F3| 0.108, winding +1, locate |r1| 1e-32; M = 5 box 88% CLEAR, one ZERO cell); NOT confirmed at M = 7 (tune from extrapolated harmonics did not finish); no law of the ladder (left-out fits 7e-2 to 2e-1 spacings).

## Proposed issue comment
Fifth zero at M = 5: (A, ω/ω∞) = (5.455003, 1.362651), located by Newton in multiprecision (|r1| 1e-32), winding +1 in A 5.4-5.5 × 1.32-1.37, Δ* = 1.2064, |F5/F3| 0.108. The M = 5 box A 5.1-5.8 × 1.22-1.47 is 88.4% CLEAR, 2.9% ZERO (this cell), 3.0% REFINE, 5.7% INCOMPLETE. Not confirmed at M = 7: no tune finished from an extrapolated start, so #1027's rule is not applied and the zero is not yet counted. Fits of x, ω/ω∞, Δ against k with each zero left out miss by 7e-2 to 2e-1 spacings, so no law. Notes: HARMONY.md "A fifth zero?". Raw: I1326-dh370/ladder.
