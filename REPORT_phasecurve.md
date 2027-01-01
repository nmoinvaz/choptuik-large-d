# The two curves of the half-turn rule: not derived

**Verdict.** Neither curve follows from the linear wave with nothing fitted (*numerical evidence*). The core's shift
gives the mean of the two at D 4 (within 0.035) and misses it at D 5 (high by 0.060 to 0.096); the difference, the D 6
split and the fastest mode are not obtained.

Branch `wip/i1326-phasecurve`, page `notes/PHASE_CURVES.md`. Start 2027-01-01 06:38 UTC, end about 08:00 UTC.

## The test, item by item

| item of the task | verdict | number |
|---|---|---|
| 1. which modes get which sign | answered, not as the lead assumed | all 2k-1 modes have the same half-period multiplier sign; odd and even are the parity of the count of half turns |
| 2. both curves by hand, forecast first | mean: D 4 hit, D 5 miss. Difference: size only | mean off by at most 0.035 (D 4), 0.096 (D 5); difference 1.1 to 2.4 times the table's; sign not fixed |
| 3. D 6 | the split does not come out | solution 3 above 5: table 0.119 to 0.145; by hand the three lie within 0.027 |
| 3. D 7 | not tested | `growth_low_d.py path` exits 1: the core's tail does not oscillate, no phase |
| 4. fastest mode | not derived | above the estimate's band by 0.018 to 0.063 at D 4 and 5; the wave has none |
| 5. control, R = 0 | met | zigzag at most 0.043 without reflection, at least 0.242 with it |
| 5. control, sign of R flipped | **not met** | cannot flip V's R alone; the nearest pair (-l(l+1)/cosh^2, l = 0.75 and 1.25) gives no mirrored alternation |
| 5. control, odd and even exchanged | met (fails as it should) | right sign at 0 of 16 pairs |

**Which factor fails.** The core, while a reversal's line crosses rho_0. It is not one rate: D 4 is wrong in size at
every rate, D 5 and 6 have no wave for any mode.

- The same core phase as a log slope instead of a moved wall gives the opposite sign at 5 of 5 pairs (D 4, solution 4).
- A hard wall at f rho_0 gives neighbors' differences of 0.315 to 0.379 at f = 0.9, 0.116 to 0.169 at f = 1, and at
  most 0.012 from f = 1.3 on (modes from 3).

**Next leads.** The light cone's side is already in the wave that was solved exactly (smooth at the light cone). The
metric's answer: with the perturbation's metric held at zero (flow coordinates, a gauge choice), D 4 solutions 3, 4, 5
and D 5 solution 4 have no real growing rate of the modes' sign above 0.01. Complex growing pairs remain.

## Commits

| commit | what |
|---|---|
| 8882691f7 | newmath: add phase_curves for the odd and even modes |
| fb203a75f | newmath: compare the odd and even curves with the linear wave |
| 201d453b6 | newmath: fix the phase-curve plot's legend |
| d3f2ea0d9 | notes: add PHASE_CURVES on the odd and even phase curves |
| last | REPORT_phasecurve.md, to be dropped |

Raw output: choptuik-large-d-raw2, folder `I1326-phasecurve-m3`, commit bd6f8c98.

## Commands

Python `/Users/nathan/Source/venv-1328s4/bin/python`, at most three processes of one thread, nice 10.

| command | exit | decisive line |
|---|---|---|
| `phase_curves.py run TABLE STATES` | not recorded (nohup) | `386 rows in solver/newmath/phase_curves.csv` |
| `phase_curves.py compare` | 0 | no FAIL line |
| `compare --mutate=noR` | 1 | table's sign at 9 of 16 pairs |
| `compare --mutate=swap` | 1 | table's sign at 0 of 16 pairs |
| `compare --mutate=lead0` | 1 | 2\|R\|/pi is 0.0 times the table's difference |
| `compare --mutate=low` | 1 | mean within 0.145 on average |
| `compare --mutate=split` | 1 | solution 3 lies -0.011 above 5 |
| `compare --mutate=pt` | 1 | the mirrored-alternation check |
| `compare --mutate=wave` | 1 | `wall, D 5 and 6: no mode has a wave` |
| `compare --mutate=unfrozen` | 1 | metric frozen: a mode grows |
| `compare --mutate=form` | 1 | table's sign at 5 of 5 pairs |
| `compare --mutate=near` | 1 | at most 0.125 from 1.3 rho0 on |
| `plot --check` | 0 | `phase_curves.svg matches the CSV` |
| `plot --check --mutate=stale` | 1 | `phase_curves.svg is out of date` |
| `growth_low_d.py path st/s5_7_G3.txt 5` | 1 | `'NoneType' object has no attribute 'real'` |
| `wrap_prose.py --since origin/main` | 0 | 0 of 459 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | `check: pass` |
| `check_csv_makers.py` | 0 | 1470 tracked CSVs |
| `check_la_sites.py` | 0 | 0 left |

Forecasts (`forecast.md`): the runs took 13 and 9 minutes against 25 and 20 forecast. One frozen rate of 0.006 (D 4
solution 5) was not forecast.

## What is not done

- No derivation of either curve's shape, of the difference's sign by hand, of the D 6 split or of the fastest mode.
- D 7: no core phase, so no estimate and no wave.
- The frozen-metric test holds the metric in one gauge only, on four states, on grid c only.
- The thresholds of several checks in `compare` were set after the numbers were seen. They describe the result; they
  are not forecasts. The by-hand forecast was written first, with the table already seen in outline.
- Solution 6 at D 4 is from the first grid (preliminary) and is not among the states of the run.

## Anything wrong in the notes

Nothing found. Two limits worth knowing:

- `growth_low_d.py path` stops with an `AttributeError`, not a message, where the core's tail does not oscillate.
- The task's lead assumed that odd and even modes take the multipliers +1 and -1. They take the same one.

## Proposed findings row

The half-turn rule's odd and even curves are not derived (numerical evidence). The core's shift gives their mean at D 4
within 0.035 and misses it at D 5 by 0.06 to 0.10; a wall at the core gives the difference's sign at D 4, at 0.8 to 6
times its size, and no wave at D 5 and 6. With the perturbation's metric held at zero, no mode is left at D 4 and 5.

## Relations rows

- **R036**, stays *open*. New relation: "Where in the phase the odd and the even modes sit is read off, not derived. The
  core's shift gives the mean place at D 4 and misses it at D 5. The alternation needs the reflection at the reversals;
  a wall at the core gives its sign at D 4 and not its size." New `valid_for`: "solutions 2 to 6, D 4 to 6". New
  `how_well`: "mean within 0.035 at D 4, high by 0.06 to 0.10 at D 5; difference 0.8 to 6 times the table's with the
  wall, 1.1 to 2.4 times by hand".
- **R035**, **R033**: unchanged.

New rows, without ids:

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well | source |
|---|---|---|---|---|---|---|---|---|
| Growing modes | odd-even alternation of the half-turn rule | reflected part of the reversal's potential | Without reflection the alternation goes | condition | numerical evidence | solutions 3 to 5, D 4 | zigzag at most 0.043 without, at least 0.242 with | notes/PHASE_CURVES.md |
| Growing modes | growing modes of a solution | the metric's answer to the perturbation | With the metric held fixed in the flow's coordinates no mode is left | condition | numerical evidence | solutions 3 to 5 at D 4, solution 4 at D 5 | no real rate of the modes' sign above 0.01 | notes/PHASE_CURVES.md |

## Proposed issue comment

The two curves of the half-turn rule are not derived from the linear wave with nothing fitted. The core's shift gives
their mean at D 4 but not at D 5, and the difference between odd and even comes out in sign only at D 4, with a wall at
the core, and not in size.

| criterion | verdict | number |
|---|---|---|
| mean of the curves | D 4 yes, D 5 no | off by at most 0.035 and 0.096 |
| difference | no | 0.8 to 6.0 times the table's (wall), 1.1 to 2.4 (by hand) |
| D 6 split | no | by hand 0.027 at most, table 0.12 to 0.15 |
| D 7 | not tested | no core phase |
| fastest mode | no | 0.018 to 0.063 above the estimate's band |
| controls | R = 0 and exchange met, sign flip not possible | 0.043 against 0.242; 0 of 16 |

Ran `phase_curves.py compare` (exit 0, ten mutations exit 1) and `plot --check` (exit 0). Raw: choptuik-large-d-raw2
`I1326-phasecurve-m3` at bd6f8c98. Page: notes/PHASE_CURVES.md.

Recommended tasks:

- **Solve the core while a reversal crosses it.** Linear wave inside rho_0 over the whole reversal, joined outside with
  no single radius. Why: it is the failing step. Accept: D 4 difference within 0.02 of the table, a wave at D 5 and 6,
  and a failure with the reflection removed. Depends on: the core's static solutions (GROWTH_LOW_D.md section 5).
- **Metric test in a second gauge.** Why: the frozen-metric result holds in the flow's coordinates only. Accept: the same
  verdict, or a named gauge where modes survive. Depends on: nothing.
