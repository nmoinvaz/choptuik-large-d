# REPORT: solution 5 below four dimensions, and where its light rings end (#1326, #1335)

Branch `wip/i1326-five_low`, machine dh370-fedora, raw folder `I1326-five_low-dh370/` in choptuik-large-d-raw2.

## Verdict

The last pair of light rings of solution 5 ends at D = 3.94036 ± 0.00006 with 3.249 ± 0.0002 turns of light in half a
period (*numerical evidence*, one grid; ± is the spread between a line and a parabola through the last three pairs, not
an error bar). The forecast 3.952 ± 0.005 and 3.10 to 3.18 turns both missed. The ends of solutions 1 to 5 all stay below
D = 4; six extrapolation rules give limits from 3.93 to 4.37, so whether they stay below 4 for every solution is open.

Solution 5 has a second pair that ends at D = 3.7452 ± 0.0015 (3.561 turns). The period of solution 5 rises as D falls,
18.75 at D = 3.99 to 22.3347 at D = 3.5, with no peak. It is accepted by the rule of the note at D = 3.95, 3.9 and 3.7
only. D = 3.5 is not accepted: its solves spread by 7.3e-6 and its pole strength is 1.0307 against the bar 1 ± 0.03.

## Commits (wip/i1326-five_low, after origin/main)

```
d53fb6b76 flow_period: add a metric dump for the light ring reader
3addbf15c flow_rings: read light rings from a flow solution's metric
8e95bc87b flow_rings: widen the ring search reach to five cells
57a872571 flow_rings: drop rays whose return map is not area preserving
1781d3818 flow_rings: record a D with no closed ray as an empty row in the csv
607b96587 flow_rings: add the rings of solutions 4 and 5 as flow_rings.csv
9cbfa7efa flow_ends: fit the ends of the last pairs of solutions 1 to 5
f20607cd4 flow_period: add solution 5 at D 3.95, 3.9, 3.7 and the walk to 3.5
a85891372 RING_MAP: add solution 5 below D 4 and the ends of its light rings
(last: REPORT_five_low.md, to be dropped)
```

## Commands, exit codes, decisive lines (from solver/newmath in the worktree)

| command | rc | decisive line |
|---|---|---|
| `flow_rings.py selftest` | 0 | selftest: ok |
| `flow_rings.py selftest --mutate=angle` / `--mutate=clock` | 1 / 1 | selftest: FAILED |
| `flow_rings.py validate met/s4_3.9_G1.npz` | 0 | 2 rings found, 2 stored: ok (turns 3e-8, trace 2e-6) |
| `flow_rings.py validate met/s4_3.9_G1.npz --mutate=angle` | 1 | FAILED |
| `flow_ends.py fit` | 0 | all checks passed |
| `flow_ends.py fit --mutate=pair` | 1 | FAILED |
| `flow_ends.py fit --mutate=power` | 1 | FAILED |
| `flow_ends.py plot --check` | 0 | all checks passed (5 of 5 ends in the picture) |
| `flow_ends.py plot --mutate=drop --check` | 1 | FAILED (4 of 5) |
| `flow_period.py check` | 0 | PASS |
| `flow_period.py check --mutate=period` / `moved` / `pole` | 1 / 1 / 1 | FAIL |
| `flow_period.py smooth` | 0 | PASS |
| `wrap_prose.py --since origin/main` | 0 | 0 of 455 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results |
| `check_links.py` | 0 | 4691 links checked, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1445 tracked CSVs, 157 registry rows |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

Solution 4 as a test of the walk: flow periods at D 3.9 to 3.5 agree with `hp/data/solutions_all_D.csv` (D 3.9:
15.5005447193174 against 15.500544719397, 8e-11, inside the stored error 3.4e-7).

## Results

Ends of the last pair (`flow_ends.csv`; solutions 1 to 4 from the stored tables):

| solution | end D | turns |
|---|---|---|
| 1 | 3.46268 | 0.9834 |
| 2 | 3.74047 | 1.5118 |
| 3 | 3.87042 | 2.0264 |
| 4 | 3.92721 | 2.6033 |
| 5 | 3.940361 ± 6.4e-5 | 3.2491 ± 2.1e-4 |

Step between ends: 0.2778, 0.1300, 0.0567, 0.0131. Turns added per solution: 0.529, 0.514, 0.577, 0.646.
Rules fitted to ends 1 to 4 (`flow_ends_rules.csv`) predict end 5 at 3.8820 to 4.0163, observed 3.9404 (no rule is right
to 0.005; D_inf − c/k misses by +0.0070).

Period of solution 5 (G1 walk, `flow_period_solves.csv`): 3.99 18.7500; 3.95 19.0014; 3.9 19.3247; 3.81 19.9335;
3.7 20.7283; 3.6 21.5038; 3.5 22.3347. A cubic in ln(D − 2) through the six nearest walk values fits all 30 walk D to
1.6e-7 except the edges (1.1e-5 at 3.5): ad hoc check, no peak, not quoted in the notes.

## Forecasts scored (out-five_low/forecast.md)

Met: solution 4 periods; solution 5 periods (3.9: 19.3247 against 19.30 ± 0.1; 3.5: 22.3347 against 22.2 ± 0.3); turns
of the outer pair below 3.9; second pair end 3.74 ± 0.02. Missed: end and turns of the last pair; "no second pair".

## relations.csv

- R105 (ends at the D where light oscillates a whole number of times about the stable ring in half a period) and R106
  (pair exists while n − m > 3(κF²/4)^(1/3), end moves as the 2/3 power): the ends of solution 5 (3.9404 at 3.249 turns)
  was not tested against them here. Not confirmed, not refuted.
- R059 (light rings do not set the ℓ = 2 onset at D 3.973): unchanged; solution 5's last pair ends at 3.9404, below 3.973.
- Proposed new row, columns without id: `Light rings,end of the last pair of solution 5,end of the last pair of solution 4,`
  `Solution 5 ends at D 3.94036 ± 0.00006 (fit over line and parabola) and solution 4 at 3.92721: a step of 0.0132. The`
  `turns rise by 0.646 (solutions 2 to 4: 0.514 to 0.577).,numbers,numerical evidence,D 3.93 to 3.94 one grid,...`

## Wrong or changed in the notes

- RING_MAP gives the end of solution 2 as 3.74047; RING_END.md and `core_rings_ends.csv` give 3.7412. Not resolved here.
- The sentence "each solution adds 0.51 to 0.58 of a turn" holds to solution 4; solution 5 adds 0.646.
- FLOW_PERIOD.md follows solution 5 down to D 4; the walk now reaches 3.5.

## Mistakes in this run

- `accept.sh` ran two acceptance solves without `RAYON_NUM_THREADS`: about 382% CPU against the limit of 6 threads in
  all. Fixed in the script (`RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-1}`), a findings row is in `~/.claude/findings`.
- `flow_period.py table` reads `w5_*` solution file names beside `s5_*`; the first run failed with FileNotFoundError until I copied them in.

## Not done

- The omega = 0 bracket of the end (needs RT backgrounds).
- D = 3.5 accepted: fails the pole check and shows a 7.3e-6 spread between G1 (22.3346762) and G2 (22.3346771);
  the moved starts of G1 give 22.3346835 (both sides equal to 1e-15). The walk periods between 3.95 and 3.5 other than
  3.9 and 3.7 are single-grid walk values, not accepted.
- Rings at D = 3.567 (no closed ray found by the net or by five guessed starts) and the inner pair at D = 3.6; the
  partner of a large-trace pair is missed by the 300 × 300 net (basin about 1/trace).
- Third and fourth pairs of solution 5, and the last pair at the second grid below D 3.9 (G2 only at D 3.7).
- The flat direction at D 3.5: two discrete solutions of one grid.
- Solution 4 walk below D 3.5.

## Proposed findings row (≤ 400 characters)

F689: solution 5 below D 4, *numerical evidence*: the last pair of light rings ends at D 3.94036 ± 0.00006 (3.249
turns; forecast 3.952 missed), a second pair at 3.7452 ± 0.0015, and the period rises to 22.3347 at D 3.5 with no peak
(accepted at D 3.95, 3.9, 3.7; D 3.5 spread 7.3e-6).

## Proposed issue comment

Solution 5 was followed from D 4 to 3.5 (flow_period, 20 pieces). Its last pair of light rings ends at D 3.94036 with
3.249 turns, 0.0131 above solution 4's end (3.92721), so the ends of solutions 1 to 5 stay below D 4. A second pair ends
at D 3.7452. The period rises monotonically to 22.3347 at D 3.5; accepted by the rule at D 3.95, 3.9 and 3.7, and D 3.5
is not accepted (7.3e-6 spread between grids). Branch wip/i1326-five_low; rows in `flow_period.csv`,
`flow_rings.csv`, `flow_ends.csv`; section 9 of notes/RING_MAP.md.
