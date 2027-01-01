# Solution 6 below four dimensions, and where its last light rings end (#1326, #1335)

Machine dh170-fedora, started 2027-01-01 08:33 UTC, written 16:27 UTC (cap 16:33). Branch `wip/i1326-six_low`.

## Verdict

The last pair of light rings of solution 6 ends at D = 3.93628 ± 0.00003 (line against parabola through the squared
distance of three pairs; a spread over the fit, not an enclosure), below the end of solution 5, 3.94036, and below D 4.
No rule of nine carries both the end of 5 (from 1 to 4) and that of 6 (from 1 to 5) to 0.003; the nearest, a geometric
tail, misses by +0.0117 and +0.0071.

## Forecasts

| forecast | found | score |
|---|---|---|
| end 3.946 ± 0.006 (60 %) | 3.93628 | missed by 0.0097 |
| below D 4 (90 %) | 3.93628 | met |
| 3.65 to 3.75 turns in half a period (60 %) | 3.9459 | missed by 0.20 |
| my Δ at D 3.98, 3.95, 3.9: 22.54 ± 0.02, 22.77 ± 0.03, 23.15 ± 0.06 | 22.5440, 22.7760, 23.1724 | met |
| my end near 3.946 from shrinking steps | 3.93628 | missed |
| my "no rule survives" (80 %) | 0 of 9 | met; written 13:58 UTC, after the ring net at D 3.935, 3.9375, 3.94 |

## What was done

| step | result |
|---|---|
| `flow_period` solves of solution 6 on the first grid, D 3.9999 to 3.9 | 14 D, all SOLVED (`flow_period_solves.csv`) |
| known case, D 4 | second grid 22.39172548300541, third 22.39172548300718 vs stored 22.391725483007; first grid 2.1e-8 high |
| moved starts (h ± 0.003) at D 3.95 and 3.9 | same period to 1e-15 (both sides) |
| second grid | SOLVED at D 3.93 and 3.935 (+1.3e-8, +1.1e-8). D 3.95 and 3.9: stopped at the step floor, NOT SOLVED at tol 5e-15 and again at 1e-14 (16:17, 16:22 UTC) |
| rings of the last pair, first grid | pairs at D 3.9, 3.92, 3.93, 3.935, 3.936; none at 3.9365, 3.9375, 3.94 |
| rings, second grid | D 3.93 and 3.935: X agrees to 5e-8, turns to 5e-9 |
| end | 3.93628 ± 0.00003; bracket (3.936, 3.9365], width 5e-4 (bar 2e-3 met) |
| traces | ±33, ±38 at D 3.936; mean of the two traces reaches 2 at 3.93624 ± 0.00001 by the same fit |
| turns at the end | 3.9459 ± 0.0001 |

## Not done, and why

- **Periods are not accepted.** `flow_period.py table` (`table_acc2.log`) accepts no D: the second grid is SOLVED only
  at D 3.93 and 3.935, which have no moved starts; D 3.95 and 3.9 have moved starts but their second-grid logs never end
  in SOLVED (step floor ~1e-15, so the next step is 1e-15 to 8e-15 and the full step is not taken). `flow_period.csv` is
  unchanged; the periods above are first-grid, good to about 2e-8.
- **The end is read on the first grid.** The second grid agrees on the two pairs it has (D 3.93, 3.935), but no
  second-grid table exists at D 3.92 or 3.936, so no end is fitted on it.
- **The traces were not followed to ±2 by a ring.** The nearest pair is at D 3.936 (±33, ±38). The mean of the traces
  reaches 2 at 3.93624, 4e-5 from the fold's zero.
- A D 3.9362 solve (about 40 min with table and net) would have closed the last two; it did not fit the cap.

## Commits (branch `wip/i1326-six_low`, tip before this report 2d127bae7)

Eleven on top of `wip/i1326-five_low`, plus this report in a last commit of its own:

- `7167c9944`, `ae78c9c48` flow_period: first-grid solves from D 3.9999 to 3.9, second-grid and D 3.936 rows
- `08e4aa80c`, `1e565569c` flow_rings: rings of solution 6 near the end and at D 3.92
- `9b2413b09`, `51021382a`, `bf8c69997`, `025916551` flow_ends_sixth: the end, rules, trace check, graph, grid
  comparison
- `23dbb08f5`, `2d127bae7` RING_END_SIXTH: the note

The raw output is in `I1326-six_low-dh170/` of choptuik-large-d-raw2, on its main.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `flow_rings.py selftest` | 0 | selftest: ok |
| `flow_rings.py selftest --mutate=angle`, `--mutate=clock` | 1, 1 | selftest: FAILED |
| `flow_rings.py validate` (solution 4, D 3.9) | 0 | 2 rings found, 2 stored: ok (turns 3e-8, trace 2e-6) |
| `flow_rings.py validate … --mutate=angle` | 1 | FAILED |
| `flow_ends_sixth.py fit` | 0 | all checks passed |
| `fit --mutate=pair`, `power`, `trace`, `grid` | 1, 1, 1, 1 | FAILED |
| `flow_ends_sixth.py plot --check` | 0 | 6 of 6 ends in the picture |
| `plot --check --mutate=drop` | 1 | 5 of 6 |
| `wrap_prose.py --since origin/main` | 1 | only `REPORT_five_low.md` (4 lines over 120, from the base branch) |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py` | 0 | all pass |

`wrap_prose.py --since origin/main` fails on a file of the base branch, not mine; with this task's note alone it exits
0. One command was declined by the permission check: a stray `rm -rf /dev/null` in a compound line of mine, with no
purpose. I did not repeat it.

## Wrong or stale notes

- `relations.csv` R123 says each solution adds "a little more than half a turn"; the step to
  solution 6 is 0.70.
- `REPORT_five_low.md` has four prose lines over 120 characters.

## relations.csv

- **R110** (end below D = 4, open), sharpened: "Six ends 3.463, 3.741, 3.870, 3.927, 3.940 and 3.936 lie below D = 4.
  The sixth is below the fifth, so the ends do not rise with the solution's number; nine rules miss one of the last two
  by 0.007 or more." Stays open: nothing says where solution 7 ends.
- **R123** (turns), sharpened: "0.98, 1.51, 2.03, 2.60, 3.25 and 3.95 turns for solutions 1 to 6, steps 0.53, 0.51,
  0.58, 0.65, 0.70." The wording "a little more than half a turn" is wrong for the last two steps. The forecast 3.65 to
  3.75 missed.
- **R109** (k/(D − 2) refuted), confirmed: the form k/n linear in k misses E5 by +0.032 and E6 by +0.043.
- **R122** (period Δ), not tested for solution 6. Across solutions the period at the end (19.06, 22.88) does not order
  the ends (3.940, 3.936).
- New rows without an id:
  1. The ends of the last pairs of solutions 1 to 6 are not monotone in k (*numerical evidence*, 3.93628).
  2. A line in D through the mean of the two traces of the last pair reaches 2 within 5e-5 of the zero of the squared
     distance (solutions 5 and 6).
  3. Turns at the ends rise with each step larger than the last but the first.

## Proposed findings row

> Proposed, numerical evidence: the last pair of solution 6 ends at D 3.93628 ± 0.00003 (line against parabola, first
> grid; pairs D 3.93, 3.935, 3.936), below solution 5's 3.94036; 3.9459 turns; no rule of nine carries ends 5 and 6.

## Proposed issue comment

Solution 6 solved from D 4 down to D 3.9 on the flow program. Its last pair of light rings ends at D 3.93628 ± 0.00003
(first grid; second grid agrees to 5e-8 in X at D 3.93 and 3.935), with 3.9459 turns in half a period. The end is below
that of solution 5 (3.94036), so the six ends 3.463, 3.741, 3.870, 3.927, 3.940, 3.936 are not monotone in the
solution's number; all are below D 4. Of nine rules, none forecasts both the end of 5 (from 1 to 4) and that of 6 (from
1 to 5) within 0.003. The periods are first-grid values and not accepted (second-grid solves at D 3.95 and 3.9 stopped
at the step floor). Note `notes/RING_END_SIXTH.md`, raw folder `I1326-six_low-dh170`.
