# Where the last light rings of solution 6 end (#1326, #1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). A ring is a closed
light ray of the half-echo map: a fixed point of its return map, stable when the trace is between −2 and 2. Rings, turns
and traces are read as in [RING_MAP.md](RING_MAP.md), here from the flow states of [FLOW_PERIOD.md](FLOW_PERIOD.md) by
`solver/newmath/flow_rings.py`. Code [flow_ends_sixth.py](../solver/newmath/flow_ends_sixth.py) (its docstring has the
commands), tables `solver/newmath/flow_ends_sixth*.csv` and `flow_rings.csv`, figure
[flow_ends_sixth.svg](../solver/newmath/flow_ends_sixth.svg). Logs, solutions and ring tables are in the raw folder
`I1326-six_low-dh170/` of choptuik-large-d-raw2; the solves and tables of solution 4 near its end, in
`I1335-ringfix-dh170/`.

**Verdict** (*numerical evidence*).

1. Solution 6 solved down from D 4 to D 3.9 has its last pair of light rings end at D = 3.93628 ± 0.00003 (a spread
   over a line and a parabola through the squared distance of the three nearest pairs, not an enclosure). Pairs exist at
   D 3.936 and below; none was found at 3.9365, 3.9375 and 3.94. This is **below** the end of solution 5, 3.94036.
2. The ends of solutions 1 to 6 are 3.46268, 3.74047, 3.87042, 3.92746, 3.94036 and 3.93628. All are below D = 4. They
   do not rise with the solution's number: the sixth is the first to fall.
3. Light makes 3.9459 turns in half a period at the end of solution 6. The turns at the ends go 0.983, 1.512, 2.026,
   2.603, 3.249 and 3.946, and each step is larger than the one before but the first.
4. None of nine rules of one to three constants forecasts both the end of solution 5 (from 1 to 4) and that of solution
   6 (from 1 to 5) to 0.003. The nearest, a geometric tail, misses by +0.0121 and +0.0070.

![The ends of the last pairs of light rings and the turns of light there, solutions 1 to 6](../solver/newmath/flow_ends_sixth.svg)

## 1. The ends

`flow_ends_sixth.py fit` reads the ends of solutions 1 to 5 from `flow_ends.csv` and fits that of solution 6 from the
first-grid rings of `flow_rings.csv` (`flow_ends_sixth.csv`).

| solution | end D | ± (line against parabola) | turns at the end | ± | period Δ at the end |
|---|---|---|---|---|---|
| 1 | 3.46268 | 0.00001 | 0.9834 | 0 | 3.4054 |
| 2 | 3.74047 | 0.00276 | 1.5118 | 0 | 8.2439 |
| 3 | 3.87042 | 0.00006 | 2.0264 | 0 | 11.7892 |
| 4 | 3.92746 | 0.000001 | 2.6032 | 0.000002 | 15.3634 |
| 5 | 3.94036 | 0.00006 | 3.2491 | 0.0002 | 19.0630 |
| 6 | 3.93628 | 0.00003 | 3.9459 | 0.0001 | 22.8835 |

The steps between neighboring ends are 0.2778, 0.1300, 0.0570, 0.0129 and −0.0041. The ends of solutions 1 to 3 are from
`ring_map_merger.csv`, those of solutions 4 and 5 from the flow rings of `flow_rings.csv` (`flow_ends.csv`; section 7
for solution 4).

The last pair of solution 6 at each D (`flow_rings.py ring`, first grid, 300 × 300 net of starts; X is the column of
`flow_rings.csv`):

| D | X of the two rings | turns | trace | \|det − 1\| |
|---|---|---|---|---|
| 3.9 | 0.0076035, 0.0077388 | 4.0838, 4.0865 | −486.4, +597.3 | 4×10⁻⁶ |
| 3.92 | 0.0081779, 0.0082821 | 4.00687, 4.00765 | −294.1, +340.3 | 3×10⁻⁶ |
| 3.93 | 0.0084840, 0.0085532 | 3.96926, 3.96945 | −174.7, +193.9 | 2×10⁻⁶ |
| 3.935 | 0.0086492, 0.0086812 | 3.95065, 3.95066 | −76.3, +83.3 | 2×10⁻⁶ |
| 3.936 | 0.0086875, 0.0087019 | 3.94694, 3.94694 | −33.2, +37.8 | 2×10⁻⁶ |
| 3.9365, 3.9375, 3.94 | none | | | |

The squared distance of the two rings falls nearly in a straight line in D (6.9×10⁻⁵, 3.2×10⁻⁵ and 1.4×10⁻⁵ in X at D
3.93, 3.935 and 3.936) and the mean of the two traces reaches 2 at D = 3.93624 ± 0.00001 by the same fit, 4×10⁻⁵ from
the distance's zero. The two traces have not been followed to ±2 by a ring: the nearest pair is at ±33 and ±38, and the
bracket (3.936, 3.9365] is 5×10⁻⁴ wide.

### Grids

The pairs at D 3.93 and 3.935 were solved again on a second grid (nn 30, nf 22; `flow_ends_sixth_grids.csv`). X agrees
with the first grid to 5×10⁻⁸ relative and the turns to 5×10⁻⁹. The two tables differ in the distance of the rings by
2×10⁻⁵ of it at D 3.935, so the squared distance moves by about 4×10⁻⁵ of itself, far below the spread of the fit. The
end of solution 6 is **not** read on a second grid, since no second-grid state below D 3.93 has a table. The pair of
solution 4 at D 3.9273 is on both grids (section 7).

## 2. Rules for the ends

Each rule is fitted to the ends of solutions 1 to k − 1 and forecasts that of solution k, for k = 5 and k = 6
(`flow_ends_sixth_rules.csv`). The six first are the forms of `ring_map_fourth.py`. The bar is 0.003, between the
spreads of the ends and the step 0.013 from 4 to 5. A rule that misses either end is refuted.

| rule | constants | E5 miss | E6 miss | limit from all six |
|---|---|---|---|---|
| k/n linear in k | 2 | +0.0317 | +0.0429 | 4.080 |
| D∞ − c/k | 2 | +0.0071 | +0.0290 | 4.056 |
| D∞ − c/√k | 2 | +0.0442 | +0.0653 | 4.324 |
| D∞ − c/k² | 2 | −0.0434 | −0.0205 | 3.934 |
| steps s/k | 1 | +0.0761 | +0.1118 | ∞ |
| steps s/k² | 1 | −0.0583 | −0.0429 | 3.946 |
| D∞ − c r^k (last three ends) | 3 | +0.0121 | +0.0070 | 3.937 |
| D∞ − c k^−p, p fitted | 3 | +0.0363 | +0.0412 | 4.051 |
| period at the end linear in k | 2 | −0.0751 | −0.0277 | |

No rule is within 0.003 on both. The rules that rise with k miss solution 6 above, since its end lies below that of
solution 5. The last rule forecasts the period of the end and turns it into a D through each solution's own period
curve; that curve is steep there (Δ falls by about 8 per unit D), so an error of 0.2 in Δ, 1 %, is 0.03 in D.

## 3. Periods of solution 6 below D = 4

| D | Δ, first grid | second grid − first | moved starts − first (up, down) | accepted |
|---|---|---|---|---|
| 3.999 | 22.399294976981 | not run | not run | no |
| 3.997 | 22.414447770153 | not run | not run | no |
| 3.99 | 22.467628519524 | not run | not run | no |
| 3.98 | 22.543997822550 | not run | not run | no |
| 3.96 | 22.698157312675 | not run | not run | no |
| 3.95 | 22.775958799656 | not run | +1.0e-15, +4.0e-16 | no |
| 3.94 | 22.854249177056 | not run | not run | no |
| 3.9375 | 22.873898854601 | not run | not run | no |
| 3.9365 | 22.881767406128 | not run | not run | no |
| 3.936 | 22.885703545018 | not run | not run | no |
| 3.935 | 22.893579552831 | +1.1e-08 | not run | no |
| 3.93 | 22.933034389892 | +1.3e-08 | not run | no |
| 3.92 | 23.012320502320 | not run | not run | no |
| 3.9 | 23.172420279292 | not run | +1.1e-15, +5.0e-16 | no |

Δ is the full period 2h. Every D was solved on the first grid (nn 24, nf 18), on 20 pieces; none is accepted by the rule
of [FLOW_PERIOD.md](FLOW_PERIOD.md) (two grids, and starts with the half period moved 0.003 to both sides). What is in
hand:

- Starts moved to both sides at D 3.95 and 3.9 return the first-grid period to 1×10⁻¹⁵.
- The second grid (nn 30, nf 22) is solved at D 3.93 and 3.935 only and differs from the first by 1.3×10⁻⁸ and 1.1×10⁻⁸.
  At D 3.95 and 3.9 the second-grid solves stopped at the step floor of about 10⁻¹⁵ and their logs do not end in SOLVED,
  at tol 5×10⁻¹⁵ or after a second try at 10⁻¹⁴; their last states differ from the first grid by 4.7×10⁻⁹ and 2.2×10⁻⁸.
  They do not count.
- The known case: solution 6 at D 4 solved again gives 22.39172548300541 on the second grid and 22.39172548300718 on the
  third, against the stored 22.391725483007; the first grid gives 22.391725504478, 2.1×10⁻⁸ higher.

So the periods above are the first grid's, good to about 2×10⁻⁸ (the spread over two grids, not an enclosure). The ends
of the rings in section 1 do not depend on that: the second grid moves X by 5×10⁻⁸ relative.

## 4. Forecasts and their scores

Written before the runs (`forecast.md` in the raw folder); the rule forecast was written after the ring net at D 3.935,
3.9375 and 3.94 was known, so it is a forecast of the rules' fate, not of the ends.

| forecast | made | found | score |
|---|---|---|---|
| end of the last pair 3.946 ± 0.006 | task | 3.93628 | **missed** (0.0097 low) |
| end below D = 4 (90 %) | task | 3.93628 | met |
| 3.65 to 3.75 turns at the end | task | 3.9459 | **missed** (0.20 high) |
| Δ at D 3.98, 3.95, 3.9: 22.54 ± 0.02, 22.77 ± 0.03, 23.15 ± 0.06 | me | 22.5440, 22.7760, 23.1724 | met |
| end near 3.946 from the steps shrinking by 0.45 to 0.25 each | me | 3.93628 | **missed** |
| no rule carries both ends (80 %) | me | 0 of 9 | met |

## 5. Controls

| command | exit | decisive line |
|---|---|---|
| `flow_rings.py selftest` | 0 | selftest: ok |
| `flow_rings.py selftest --mutate=angle` | 1 | selftest: FAILED |
| `flow_rings.py selftest --mutate=clock` | 1 | selftest: FAILED |
| `flow_rings.py validate` on the table of solution 4 at D 3.9 | 0 | validate s4_3.9_G1.npz: 2 rings found, 2 stored: ok |
| `flow_rings.py validate … --mutate=angle` | 1 | validate s4_3.9_G1.npz: 2 rings found, 2 stored: FAILED |
| `flow_ends_sixth.py fit` | 0 | all checks passed |
| `flow_ends_sixth.py fit --mutate=pair` | 1 | FAILED |
| `flow_ends_sixth.py fit --mutate=power` | 1 | FAILED |
| `flow_ends_sixth.py fit --mutate=trace` | 1 | FAILED |
| `flow_ends_sixth.py fit --mutate=grid` | 1 | FAILED |
| `flow_ends_sixth.py plot --check` | 0 | all checks passed |
| `flow_ends_sixth.py plot --check --mutate=drop` | 1 | FAILED |
| `flow_ends.py fit` | 0 | all checks passed |
| `flow_ends.py fit --mutate=pair` | 1 | FAILED |
| `flow_ends.py fit --mutate=power` | 1 | FAILED |
| `flow_ends.py plot --check` | 0 | all checks passed |
| `flow_ends.py plot --check --mutate=drop` | 1 | FAILED |

## 6. What this does and does not show

- The end of solution 6 comes from rings of one grid and three pairs; a second grid agrees on two of the pairs.
- The fall from 3.94036 to 3.93628 is 0.0041, about 140 times the spread of the fit of solution 6 and 65 times that of
  solution 5. It is not a fit artifact, but it rests on the pair at D 3.936 and on no pair at 3.9365.
- Nothing here says where the ends of solutions 7 and higher lie. Six points that rise and then fall do not fix a limit;
  the rules' limits run from 3.934 to 4.32, five of them above 4 and one with no limit.
- Why the end falls is not explained. The turns still rise by 0.70, and the period at the end by 3.8, against 3.6 to 3.7
  at the steps from solution 2 to 5.

## 7. The end of solution 4

The end of solution 4 is 3.92747 ± 0.00003 (*numerical evidence*), as in [HIDDEN_HORIZON.md](HIDDEN_HORIZON.md). The
value 3.9272 of `ring_map_fourth_ends.csv` (rows `stored`, 3.92716 to 3.92720) is low by 2.6×10⁻⁴: its RT states are
solved at D 3.8, 3.9, 4.0 and 4.1, and the rings at D 3.91, 3.92 and 3.925 are those of a state interpolated in D. The
interpolation moves the pair at D 3.92 by 1.5 % of its separation.

The pair at D 3.92 from three sources (`ring_map_fourth.csv`, rows `stored`, `new`; `flow_rings.csv`, table
`s4_3.92_G1.npz`):

| source | turns of the two rings | traces |
|---|---|---|
| RT, interpolated from the stored states | 2.620436, 2.620720 | −17.174, +25.055 |
| RT, state solved at D 3.92 | 2.620753, 2.621051 | −17.475, +25.481 |
| flow, solved at D 3.92 (first grid) | 2.620753, 2.621051 | −17.475, +25.482 |

The two solved states agree to 10⁻⁷ in the turns and the interpolated one is off by 3×10⁻⁴. The flow states of solution
4 were solved at D 3.92, 3.925, 3.9273 and 3.9274 (`flow_period solve`, first grid). A pair of closed rays exists at D
3.9273 (X = 0.1165010 and 0.1172866, traces −1.004 and +5.088) and at 3.9274. Both D lie above 3.9272, so that end is
refuted by a ring, not only by a fit.

| source | end of the last pair |
|---|---|
| RT, interpolated stored states (`ring_map_fourth_ends.csv`, set stored) | 3.92716 to 3.92720 |
| RT, states solved at D 3.92 and 3.94 (set new) | 3.92746 to 3.92749 |
| the four variants of that set (raw folder `I1335-ring4-dh170/r5/ends.csv`) | 3.92744 to 3.92750 |
| flow, line and parabola through D 3.925, 3.9273, 3.9274 (`flow_ends.csv`) | 3.92746019, spread 6×10⁻⁷ |
| flow, through D 3.92, 3.925, 3.9273 | 3.92747, spread 1×10⁻⁵ |
| flow, through D 3.92, 3.925, 3.9273, 3.9274 | 3.92747, spread 8×10⁻⁶ |

The end is 3.92747 ± 0.00003, where the ± is the spread over the sets of states and the choice of three D (not an
enclosure). The spread of the fit alone, 6×10⁻⁷, is smaller than that because the three D lie within 0.0025 of the end.
The grids: the second flow grid (nn 30, nf 22) solved at D 3.9273 gives the pair with X equal to 5×10⁻⁹ relative and the
same end to 10⁻⁸ (`flow_ends_sixth_grids.csv`, `flow_ends_sixth.py fit`, which exits 1 under `--mutate=grid`). The
three RT states of D 3.9 of different harmonic counts and node sets (M 96, nodes128, fine128b of `I1326-low4-mm5`) give
the same two rings to 10⁻⁹ in x (`I1335-ringfix-dh170/rtgrid/rtgrid.log`; the state of D 3.8 in its place gives other
rings, which is the control).

The period at the end of solution 4 in the table of section 1 is from the quadratic through three stored periods 0.02
apart. The solves of D 3.9273 and 3.9274 give 15.364402 and 15.363907, which continue to about 15.36361 at D 3.92746, so
15.3634 is low by 2×10⁻⁴. That is the only column of the table not read from a solved state near the end.
