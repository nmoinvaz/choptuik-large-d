# REPORT ringturn (#1335), written 2027-01-01 18:0x UTC

## Verdict
Failure report (step 5). No formula passes the six ends, so there is no forecast for solution 7.
The F1390 second-order estimate finds the end of solution 4 (crossing 3.93478, end 3.92721, miss +0.0076, bar 0.012) and has no
crossing at the ends of solutions 5 and 6: est is +0.2117 at D 3.9405 (flat 0.21 over D 3.9 to 3.99) and +0.8933 at D 3.936
(margin 0.2; +0.120 and +0.705 at margin 0.3). The part that grows and turns the sum is the long fall of the center's rate
(first peak to least): net +0.069, +0.210, +0.800 for solutions 4, 5, 6; the other three parts together are -0.081, +0.001, +0.093.
The Taylor cost of the drift is 1.0, 1.23, 1.64 times the omega it must cancel, at displacements of 1.2, 1.8, 2.3 in proper
length, beyond the expansion. Status: numerical evidence. This agrees with t5's idea that the fall competes with the first
dip, but does not show it.

## Commits (branch wip/i1335-ringturn)
- ae16ec234 ... b09928712 ring_turn.py with CSVs and figure (5 commits)
- 3c3eec1e1 ring_turn: record largest displacement per part, label the figure
- fd503e45c RING_TURN: add why the second-order boost fails at solutions 5 and 6 (tip before the report commit)
- raw2: e7e08ea2 on origin/main, folder I1335-ringturn-dh170

## Commands (from solver/newmath with venv-1326s5; exit code, decisive line)
| command | exit | line |
|---|---|---|
| selftest | 0 | selftest: ok |
| selftest --mutate=sign / --mutate=null | 1 / 1 | selftest: FAILED |
| check --track=out-ringturn/track | 0 | all checks passed (11 PASS) |
| check ... --mutate=sign / planted / rate | 1 / 1 / 1 | FAILED |
| plot --check | 0 | PASS 3 of 3 solutions in the picture, 19 points |
| plot --check --mutate=drop | 1 | FAIL 2 of 3 solutions in the picture, 13 points |
| wrap_prose.py --since origin/main | 0 | 0 of 484 files gained prose lines over 120 |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 4973 links checked, 0 broken |
| make_doc_index.py check (after write) | 0 | check: pass |
| check_csv_makers.py | 0 | 1575 tracked CSVs |
| solver/proof/check_la_sites.py | 0 | 0 left, 0 stale exemptions |
Logs: out-ringturn/controls.log, est_s{4,5,6}.log, parts.log; in raw2 logs/.

## Not done
- Solutions 1 to 3 and the second pairs (no flow tables): the bar is untested there.
- No momentary-core (R096) formula; the drift theory ("R - integral (N' + tanh eta Ndot/N) ds") is on paper only.
- t5's waves at D 4.2 on solution 5 not run.
- The hull margin (0.2 or 0.3) moves est by 0.09 (s5) and 0.19 (s6) at the ends. C0 is spacelike at 4 and 7 of 256 points at
  the two ends, so F1390 as published has no value there; the hull is a repair.
- Second K = 0 curve: K has 2 up-crossings per column on s5 and s6, but a second curve exists in none of the three tables.
- Second-order cost 1.0/1.23/1.64 times needed: third order not computed.

## Wrong or unclear in other notes
- The end of solution 4 is 3.92721 in RING_END_SIXTH.md and 3.92747 in HIDDEN_HORIZON.md lines 123-126 (listed ends); not resolved.
- center_rate.csv: its mean (2.0492, D 4, solution 4) is not the mean of the tracks' samples in s, while the three extrema agree to 1e-4. Time axes not resolved.
- Earlier versions of ring_turn_parts.csv (out-ringturn/ring_turn_parts_old_every2_cut95.csv) are void: the second-peak window was cut.

## Relations
R121: limited (finds s4 again, no crossing at s5, s6). R096: not confirmed. R245, R246: untouched.
New rows (no id): (a) est at the ends of s5, s6 = +0.2117, +0.8933, no crossing; (b) the long fall carries the growth, net +0.069, +0.210, +0.800.

## Proposed findings row (status: numerical evidence)
The F1390 second-order estimate finds the end of solution 4 (miss +0.0076) but not 5 or 6: est = +0.2117 and +0.8933 at the ends, no crossing; the long fall of the center's rate carries the growth (net +0.069, +0.210, +0.800); cost/needed 1.0, 1.23, 1.64. No formula passes the six ends.

## Proposed issue comment
ringturn on #1335: failure report, notes/RING_TURN.md on wip/i1335-ringturn. F1390's estimate reproduces solution 4 (crossing 3.93478) and has no crossing at the ends of solutions 5 and 6 (est +0.2117, +0.8933; margin 0.3: +0.120, +0.705). Split along the half period, the long fall of the center's rate gives net +0.069, +0.210, +0.800; the other three parts sum to -0.081, +0.001, +0.093. No formula passes the six ends, so no forecast for solution 7. Not tested: solutions 1 to 3, second pairs, the waves at D 4.2. Raw: I1335-ringturn-dh170 (e7e08ea2).
