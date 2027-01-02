# coarserow (#1326): the fine state of solution 2 at D 8.5 is in the table, and `check` now catches the coarse one

The used row of solution 2 at D 8.5 now reads F_least 1.42367 (was 1.36913). The n0 = 14 row stays with used 0.
No other line of the CSV changed. Crossings, limit and statement 5's numbers are unchanged except 389 -> 390 points.
Numerical evidence.

## The rule
A used, sound F_least lies within 1 % of the straight line through the used rows of its solution on both sides, each
within 1 in D. It judges 362 of 390 sound points; 28 lack such neighbors.

| table | largest departure | rows over 1 % |
|---|---|---|
| coarse row used | 3.8 % (solution 2, D 8.5) | D 8.5, and D 8 (1.9 %), D 9 (2.6 %) through it |
| fine row used | 0.30 % (solution 2, D 3.53125) | none |

Other rows: none among the sound used rows. With weak rows let in (not judged by `check`), solution 3 at D 14 to 15.9
departs by 1.1 to 2.5 % (uncovered.log). A least grid size (n0 >= 20) would also flag solution 4 at D 12, flow, n0 14:
unused, weak, and its F_least agrees with the used row to 3e-5.

## Commits (wip/i1326-coarserow, base origin/merge/batch478)
- 2edfc8338 newmath: take solution 2 at D 8.5 from the fine state and check F_least
- 228575a31 docs: regenerate the note index and folder list (can be dropped)
- raw3 ae037377: s2_8.5_G4.log, a copy of the solve output, which the table reads

## How the table reads the state
- LATER reads the folder I1326-rpi5-leastrate at ae037377; the rest of raw3 stays at f8dbdfb6 (the tip has 890 new files).
- KEPT names the coarse state; without it the table drops it, since it has no log and a logged state exists.
- Pairs of one program at one point are left out of the two "two programs" verdicts.

## Commands (from the root, out-checks2 python; RAW..BIN as in the note)
| command | exit | decisive line |
|---|---|---|
| center_course_table.py table | 0 | 588 rows, 423 points |
| center_course_table.py check | 0 | PASS; 222 flow states, 0 unsolved |
| check --mutate=share, swap, field, unsolved, least, coarse | 1 each | coarse: over 0.01 at 3 |
| plot --check | 0 | matches the table |
| cover, lines, rivals, one, limits, ends | 0 | only solution 2 at D 8.5 moves (lines; one: 0.169 -> 0.168) |
| center_least.py check | 0 | crossing 2-3 at D 10.09, rate 1.350 |
| center_least.py check --mutate=middle, coarse, log | 1 each | |
| center_ringing.py check | 0 | 390 points, 258 of solutions 4 to 7 |
| center_ringing.py check --mutate=unit, rate, beta, sign, unused | 1 each | |
| center_ringing.py rate --mutate=unused, middle | 1 each | |
| center_ringing.py plot --check | 0 | |
| wrap_prose --since origin/main, proof_status_lint, check_links, make_doc_index check, check_la_sites, check_csv_makers | 0 each | |

center_least.csv and center_ringing.csv come out byte for byte the same.
`table` run again from the committed script leaves the tree clean: the CSV is the committed one byte for byte.

## Wrong on the base, not mine
`make_doc_index.py check` exits 1 on origin/merge/batch478: notes/README.md and SOFTWARE.md are stale. The second commit
regenerates them.

## Deviation
Python is out-checks2/venv (the named venv has no numpy).

## Relations
No row of relations.csv changes. R246 and R251 mention the least or middle rate and do not use solution 2 at D 8.5.

## Findings row (proposed)
numerical evidence: at D 8.5 solution 2's least rate on a flow grid n0 = 14 is 3.8 % below n0 = 26, while the period
agrees to 2e-7 and the series tail is 9e-18. Neither number shows a least rate that is wrong.

## Issue comment (proposed)
The center table now takes solution 2 at D 8.5 from a fine grid (F_least 1.424, not 1.369) and its check holds every
used F_least to 1 % of the line through its neighbors in D. No other sound row departs by more than 0.3 %.
