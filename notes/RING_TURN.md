# Why the last light rings stop climbing at solution 5: what the second-order boost does at solutions 5 and 6 (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Light sees the
metric ds²/r²; its closed geodesics are the light rings, and ω, the boost of one turn, is zero on each
([HIDDEN_HORIZON.md](HIDDEN_HORIZON.md), section 3). Code [ring_turn.py](../solver/newmath/ring_turn.py) (its docstring
has the commands), tables `solver/newmath/ring_turn_est_s4.csv`, `ring_turn_est_s5.csv`, `ring_turn_est_s6.csv` and
`ring_turn_parts.csv`, figure [ring_turn.svg](../solver/newmath/ring_turn.svg). The flow tables are those of
`flow_rings.py` in `I1326-five_low-dh370/met` and `I1326-six_low-dh170/rings` of choptuik-large-d-raw2; the center-rate
tracks and the logs are in its folder `I1335-ringturn-dh170/` (commit e7e08ea2).

**Verdict.** No formula was found that passes its bar at the six ends and nowhere else, and there is no forecast for
solution 7.

1. The second-order estimate of F1390 does **not** find the ends of solutions 5 and 6 (*numerical evidence*). For
   solution 4 it reproduces the published crossing, D = 3.93478 against 3.9346, and misses the end by +0.0076. For
   solution 5 it is positive at all nine tables from D 3.7 to 3.99, flat at +0.21 from D 3.9 up. For solution 6 it is
   +0.89 at the end and falls by 6 per unit D, so a straight line through the last two tables reaches 0 near D 4.08, far
   above the end.
2. The part of the half period that grows is the long fall of the center's rate, from the first peak to the least rate
   (*numerical evidence*). Its net boost, ω of the part plus the second-order cost, is +0.069, +0.210 and +0.800 for
   solutions 4, 5 and 6, and the other three parts together are −0.081, +0.001 and +0.093. The fall is where the sum
   turns from −0.012 to +0.211 to +0.893.
3. The second-order formula is outside its range there, so its failure does not say that no ring exists (*conjecture*).
   The displacement from the curve K = 0 that it asks for grows to 1.2, 1.8 and 2.3 in proper length, and the cost it
   adds is 1.0, 1.2 and 1.6 times the ω it must cancel.

![The second-order estimate against D, and the boost gained and lost in the four parts of the half period](../solver/newmath/ring_turn.svg)

## 1. The quantities

C₀ is the curve where K, the curvature of ds²/r² in the flow variables (s = −ln R, x = ln(r/R)), first turns positive
going out from the center. ω(C₀) is computed in the null frame, ω = −∮(Γ^x_sx + Γ^x_xx x′) ds, which needs no timelike
curve (equal to the timelike ω to 1×10⁻¹³ on a planted table). The estimate is that of F1390:

```math
\mathrm{est}=\omega+\oint\left(K\,y+\tfrac12 K_y\,y^2\right)N\,ds,
```

with y the proper normal displacement of the curve of constant acceleration that has the least ω, and N the lapse of the
curve (N² = −(g_ss + 2 g_sx x′)). The end is where est = 0. Nothing is fitted.

C₀ is not timelike everywhere at the ends of solutions 5 and 6 (4 of 256 points at D 3.9405 and 7 of 256 at D 3.936, the
`bad_points` column). There the published formula has no value. The tables use the lowest closed curve above C₀ whose
slope stays above the null slope by a margin, 0.2 or 0.3 (`timelike_hull`). The margin moves est: by 0.09 for solution 5
and 0.19 for solution 6 at the ends (below), and by 0.034 for solution 4 at D 3.93. The curvature's normal slope uses a
step e = 5×10⁻³; e = 2×10⁻³ and 10⁻² move est by at most 0.014 at the ends and 0.03 at any table (0.028 at D 3.7 of
solution 5; `est_e2`, `est_e10`; these are spreads over the step, not errors).

## 2. The estimate against D (margin 0.2; margin 0.3 in brackets)

| solution | D | ω(hull) | est |
|---|---|---|---|
| 4 | 3.8 | −1.1074 | −0.2542 (−0.2902) |
| 4 | 3.85 | −0.8570 | −0.1593 (−0.1951) |
| 4 | 3.9 | −0.6349 | −0.0664 (−0.0996) |
| 4 | **3.93** (end 3.92746) | −0.5137 | **−0.0091** (−0.0429) |
| 5 | 3.7 | −2.4711 | +0.7785 (+0.6670) |
| 5 | 3.78 | −1.8530 | +0.4808 (+0.3283) |
| 5 | 3.81 | −1.6511 | +0.3474 (+0.2501) |
| 5 | 3.84 | −1.4633 | +0.2945 (+0.1934) |
| 5 | 3.87 | −1.2885 | +0.2436 (+0.1551) |
| 5 | 3.9 | −1.1258 | +0.2207 (+0.1324) |
| 5 | 3.93 | −0.9741 | +0.2134 (+0.1213) |
| 5 | **3.9405** (end 3.94036) | −0.9235 | **+0.2117** (+0.1197) |
| 5 | 3.99 | −0.7008 | +0.2109 (+0.1261) |
| 6 | 3.9 | −1.6154 | +1.1306 (+0.9019) |
| 6 | 3.92 | −1.4922 | +0.9979 (+0.7874) |
| 6 | 3.93 | −1.4327 | +0.9325 (+0.7357) |
| 6 | **3.936** (end 3.93628) | −1.3977 | **+0.8933** (+0.7054) |
| 6 | 3.94 | −1.3746 | +0.8675 (+0.6863) |
| 6 | 3.96 | −1.2619 | +0.7468 (+0.5932) |

Solution 4 is the published case: its crossing, a straight line through D 3.9 and 3.93, is 3.93478, 0.0002 from the
value of [HIDDEN_HORIZON.md](HIDDEN_HORIZON.md) (3.9346), and 0.0076 above the end, inside the bar of 0.012 (the worst
miss of solutions 1 to 4 was 0.0108). Solutions 5 and 6 have no crossing within 0.012 of the end at either margin. ω of
the hull is negative at every table above.

Solutions 1 to 3 have no flow table, so the bar is not
tested on them, and the second pairs of [RING_MAP.md](RING_MAP.md) are not tested.

## 3. The parts of ω along the half period (margin 0.2)

Phases come from the rate of the center's field, F = √2 |p₀| T/R, with T/R(s) = ∫ 2e^−σ/g₁(s+σ) dσ, from the track of
the same state (`flow_period track`). At D = 4 on solution 4 its first peak, least and second peak are 4.4594, 1.4233
and 3.4384, against 4.4594, 1.4233 and 3.4385 of `center_rate.csv`. Each part's "ω part" is −∫α dτ over it and "cost" is
the second-order term of est over it.

| part | solution | s-length | ω part | cost | net | largest displacement |
|---|---|---|---|---|---|---|
| reversal to first peak | 4 | 0.483 | −0.1353 | +0.0095 | −0.1258 | 0.29 |
| | 5 | 0.497 | −0.1377 | +0.0021 | −0.1355 | 0.18 |
| | 6 | 0.524 | −0.1614 | +0.0145 | −0.1469 | 0.43 |
| first peak to least (the long fall) | 4 | 5.753 | −0.3769 | +0.4460 | +0.0691 | 1.23 |
| | 5 | 7.535 | −0.8513 | +1.0616 | +0.2103 | 1.76 |
| | 6 | 9.383 | −1.3832 | +2.1833 | +0.8001 | 2.32 |
| least to second peak | 4 | 1.110 | +0.2268 | +0.0483 | +0.2751 | 1.21 |
| | 5 | 1.169 | +0.3343 | +0.0620 | +0.3963 | 1.74 |
| | 6 | 1.220 | +0.4054 | +0.0513 | +0.4566 | 2.30 |
| second peak to reversal | 4 | 0.329 | −0.2307 | +0.0007 | −0.2300 | 0.16 |
| | 5 | 0.330 | −0.2695 | +0.0094 | −0.2601 | 0.43 |
| | 6 | 0.316 | −0.2584 | +0.0419 | −0.2165 | 0.78 |

Totals (ω part, cost): solution 4 −0.516, +0.505; solution 5 −0.924, +1.135; solution 6 −1.398, +2.291. The cost needed
to reach est = 0 is −ω, so the ratio cost/(−ω) is 0.98, 1.23 and 1.64. In the fall alone cost/gain is 1.18, 1.25 and
1.58, and the cost per unit s is 0.077, 0.141 and 0.233 against a gain per unit s of 0.065, 0.113 and 0.147.

At margin 0.3 the fall's net is −0.048, +0.143 and +0.757, so its growth from solution 4 to 6 (+0.73 at 0.2, +0.80 at
0.3) is the same to 0.07. The small parts do: at 0.3 the reversal and second-peak parts of solutions 5 and 6 move by up
to 0.5, since the hull is pushed furthest there. Read the three small parts together only.

What this says (*numerical evidence*): the cost of the drift grows faster than its gain as the rest lengthens, as
expected before the split (`forecast.md` in the task's output, scored below). What it does not say is that a closed ray
fails to exist: a displacement of 1.2 to 2.3 in proper length is not small, and the third-order terms were not computed.

## 4. Forecasts and their scores

Written before the runs.

| forecast | found | score |
|---|---|---|
| est reaches 0 at 3.94 ± 0.02 (solution 5) and 3.93 ± 0.02 (solution 6) | no crossing; +0.2117 and +0.8933 at the ends | **missed** |
| the fall carries the growth | net +0.069, +0.210, +0.800; the other three parts −0.081, +0.001, +0.093 | met |
| the fall's part turns positive between solutions 4 and 5 | it is +0.069 at solution 4; the sum of the parts turns (−0.012, +0.211) | **missed** in detail |
| the fall's part grows roughly as h | it grows 3.0 and 3.8 times where h grows 1.24 and 1.20 times | **missed** |
| the peaks and the reversal hardly change | they move by 0.17 in total from solution 4 to 6 | **missed** (partly) |
| a momentary-core formula (R096, nothing fitted) passes the six ends | none found | **missed** |

A steady-core slope with the momentary rate in place of the mean rate was tried in a scratch script: the constant it
should give at the three ends was not constant. No file holds it, so no number of it is quoted, and it is not a formula
for the ends. t5's waves at D 4.2 on solution 5 (l = 8, 12, 16, 0.05 to 0.10 below the rates of the complex rings) were
kept as a test and not run; the long fall is the place where a second dip would compete with the first, but nothing here
tests that.

## 5. Controls

| command (in `solver/newmath`) | exit | decisive line |
|---|---|---|
| `ring_turn.py selftest` | 0 | selftest: ok |
| `ring_turn.py selftest --mutate=sign` | 1 | selftest: FAILED |
| `ring_turn.py selftest --mutate=null` | 1 | selftest: FAILED |
| `ring_turn.py check --track=TRACKS` | 0 | all checks passed |
| `ring_turn.py check --track=TRACKS --mutate=sign` (the second-order term with the opposite sign) | 1 | FAILED |
| `ring_turn.py check --track=TRACKS --mutate=planted` (D 3.93 in place of the wrong D 3.9) | 1 | FAILED |
| `ring_turn.py check --track=TRACKS --mutate=rate` (the rates of the track set to 0) | 1 | FAILED |
| `ring_turn.py plot --check` | 0 | PASS 3 of 3 solutions in the picture, 19 points |
| `ring_turn.py plot --check --mutate=drop` | 1 | FAIL 2 of 3 solutions in the picture, 13 points |

The selftest is Minkowski (K = −1, a static observer has α = −1), Gauss–Bonnet on a planted table and the null frame
against the timelike ω (13.3579867749 in both; the null mutation gives −13.3579867749). The check fails a D that is not
the end: the table of solution 4 at D 3.9, which has est −0.0664, is outside 0.02 of 0. The logs are `logs/controls.log`
of the raw folder.

## 6. What is not done, and what is wrong or unclear in other notes

- Solutions 1 to 3 and the second pairs of the ring map have no flow tables here. Every test above is on solutions 4, 5
  and 6.
- No formula, so no forecast for solution 7 (t5's parabola, 3.915 ± 0.01 and 4.69 ± 0.05 turns, stands untested).
- The second-order formula is used at displacements far outside its range at solutions 5 and 6; an exact family of
  curves (a flow-invariant curve with the constant acceleration that closes it) was tried through the area of K between
  two curves and did not give a usable predictor; nothing of it is kept.
- The hull margin changes est by up to 0.19 at solution 6; the hull is a repair, not a ring.
- `center_rate.csv`: the three extrema of solution 4 at D 4 agree with the tracks to 10⁻⁴. Its mean (2.0492) is a mean
  over ln T at the center, and the track's mean over its samples (2.3178) and over s (2.4024) are means over other
  things; weighted by −d ln T / ds the track gives 2.0492 (`center_mean.py`, CORE_RINGS.md section 4a). The mean of the
  tracks is not used here.
- The w0 = −12 tables have curvature noise of about 10⁻³ and are not used; every table here has w0 = −7.5.

## 7. Relations

| id | status |
|---|---|
| R121 (F1390: the ω bound and estimate) | limited: the estimate finds the end of solution 4 again and has no crossing at the ends of 5 and 6 |
| R096 (the momentary core) | not confirmed: no formula with it passed |
| R245, R246 | not touched |
