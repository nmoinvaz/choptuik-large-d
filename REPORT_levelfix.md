# levelfix (#1326): report

## Verdict

- The fix holds: v agrees within 0.003 with three readings that do not use `levels`, and the old polynomial fails that.
- No number in either paper or in the README changes.
- **Above D 4 the loop's gain no longer closes.** It is 1.10 to 1.12 at D 4.5 and 1.19 to 1.24 at D 5, past the bar set
  beforehand in 6 of the 7 states there. D 4 is unchanged.
- The forecast before step 5 held from D 3.9 to 4.7 (solutions 4 to 6 within 0.028) and failed at D 5 (0.052). The
  lowest gain crosses 1 at D 4.10, 4.14, 4.12 for solutions 4, 5, 6.
- A script that is new on the base branch, `center_balance.py`, rests on the changed offsets. Its note needs four
  corrections (patch below). I did not commit them: the files are not on my list.

## Commits (branch wip/i1326-levelfix)

- 8c42bf45e newmath: check the center's clock against readings of its own
- 0735e65ee newmath: share the spline of ln r with the reversal at each depth
- 99196e17c newmath: write the core's rows again with the spline
- 338e21be9 newmath: compute the reversal's gain again with the fixed readers
- 3a4b78258 newmath: compute the core's wave again with the spline of ln r
- 5e5bfb84c newmath: read the rest's offsets at each D from states
- 5887ae242 newmath: compute the loop's gain again at the read offsets
- 9014f8099 newmath: take the wave on the cone from the new rest_wave rows
- dce26bc01 rest_length: correct the note's numbers at D 3.5 to 6
- 9e7a3b854 rest_length: correct the review's numbers over the solved field
- e9b90fc9b period_closure: take the seen wave's zeros and phase from the spline
- dc4e04157 rest_gain: correct the note's numbers and what follows from them
- 87700462c rest_return: take the split's correlations from the spline level
- 107fbb77d story: the loop's gain closes at D 4 and is too large above it
- e5bd230c9 notes: wrap the over-long lines of the rest and loop notes
- 068d00970 notes: rebuild the document index
- 5affed972 newmath: read the loop's gain over each depth and cut

Raw: choptuik-large-d-raw3, folder `I1326-levelfix-mm5`, commits 200509f and 490d182.

## Step 1: the test of the fix (`reversal_core.py clock`)

| solution, D | v from the state | independent reading | from | difference | old polynomial, difference |
|---|---|---|---|---|---|
| 3, 4 | 1.1302 | 1.1299 | harmonics | +0.0003 | −0.0418 |
| 4, 4 | 1.1835 | 1.1825 | harmonics | +0.0011 | +0.0035 |
| 3, 3.5 | 1.8709 | 1.8726 | flow state | −0.0017 | −0.1553 |
| 4, 3.5 | 1.9487 | 1.9472 | flow state | +0.0014 | +0.0759 |
| 4, 4.5 | 0.7906 | 0.7894 | flow state | +0.0012 | −0.0141 |
| 3, 5 | 0.5180 | 0.5175 | flow state | +0.0006 | −0.0123 |
| 4, 5 | 0.5500 | 0.5488 | flow state | +0.0012 | −0.0233 |

## Step 2: what changes

Papers and README first.

| file | old | new | does the statement hold? |
|---|---|---|---|
| paper/reversal, paper/family, README | | no number changes | yes |
| R083, R210, R252, R289 | | unchanged | yes |
| R276 | 1.11 at D 5 | 1.10 to 1.12 at D 4.5, 1.19 to 1.24 at D 5 | only at D 4 |
| R280 | 0.66 to 1.07; D 4: 0.74 0.82 0.87 0.92; phase 0.016 | 0.75 to 0.88; 0.78 0.81 0.83 0.85; 0.021 | yes; "R276 supplies it" only at D 4 |
| F1531 | same numbers; 1.07 at D 4.7 | as R280; no value reaches 0.88 | "1 is no limit" fails; the doubling holds (0.74 to 1.59) |
| F1538 | 1.02 to 1.05 at D 4.5, 1.11 at D 5 | 1.10 to 1.12, 1.19 to 1.24 | D 4 only |
| F1441, F1528, F1540, F1542 | | unaffected | yes |
| STORY.md, STORY_OSCILLATOR.md | closes at D 4 and 4.5 | closes at D 4 | no, corrected |
| story_oscillator.csv, .svg | D 4.5: 1.18 1.18 1.20; D 5: 1.51 to 1.69 | 1.25 1.26 1.29; 1.61 to 1.86 | corrected |
| REST_GAIN.md, rest_gain.csv, .svg, rest_gain_hslope.csv | size 0.66 to 1.07 | 0.75 to 0.88 | "1 is no limit" fails, corrected |
| rest_length.py, REST_LENGTH.md, rest_length.csv | OFFSET at D 4.5: 0.760 0.770 0.772; D 5: 0.526 0.533 0.535 0.536 | 0.789 0.809 0.813; 0.549 0.566 0.574 0.576 | yes, numbers corrected; D 4 table unchanged |
| REST_LENGTH_REVIEW.md | 1.11, 1.38, 0.67, 0.83 | 1.18, 1.35, 0.71, 0.81 | numbers corrected |
| PERIOD_CLOSURE.md, period_closure.csv | offset moves 0.013 (D 4), 0.04 (D 3.5) | 0.026, 0.014 | yes, numbers corrected |
| reversal_core.csv, reversal_chain*.csv, .svg | | written again | yes (REVERSAL_CORE.md, REVERSAL_FORMULA.md §8) |
| story_review.csv, claim 14 | 0.33, 0.47, 0.16, 0.13 | 0.32, 0.46, 0.19, 0.14 | STORY_REVIEW.md line 37 not edited |
| rest_wave.csv, .svg, _curves.csv | | written again | REST_WAVE.md not edited, see below |
| rest_return.csv | | written again | REST_RETURN.md not edited, see below |
| CENTER_BALANCE.md, center_balance.csv, .svg (base) | see below | see below | forecasts keep their outcomes |

OFFSET at D 4.5 and 5 is now read from states, for solutions 4 to 6 and 4 to 7. EDGE is unchanged and comes from the
states (`rest_length.py readings`). For solution 3, and for solution 4 at D 4.5, EDGE read the same way differs:
1.119/1.198 (3, D 3.5), 0.805/0.847 (3, D 4), 0.777/0.818 (4, D 4.5, 3.5 % below the interpolation), 0.618/0.637 (3, D 5).

### CENTER_BALANCE.md (on the base branch)

Patch: `/Users/nathan/Source/out-levelfix/center_balance_after.patch` (note and CSV; the SVG is redrawn by `plot`).
`push` exit 0 and `boost` exit 1 before and after.

| place in the note | old | new |
|---|---|---|
| section 2 table, D 5 solution 5: part at 60 %, push there | 3×10⁻³, 1.6 % | 4×10⁻³, 1.7 % |
| section 2 table, D 5 solution 7: push there | 1.3 % | 1.4 % |
| "A guess for the free motion", D 5, solution 4 | +0.104 +0.075 +0.048 +0.008 | +0.102 +0.072 +0.045 +0.005 |
| solution 5 | +0.078 +0.046 +0.032 +0.017 | +0.076 +0.043 +0.028 +0.013 |
| solution 6 | +0.055 +0.026 +0.016 +0.013 | +0.052 +0.023 +0.013 +0.008 |
| solution 7 | +0.041 +0.010 −0.003 −0.003 | +0.039 +0.008 −0.006 −0.006 |
| forecast 5 outcome | at most 0.041 | at most 0.039 |

## Step 5: the lowest |L| over the depth, cut 0.7 (`gain_readings.csv`)

| D | 3 | 4 | 5 | 6 | 7 | spread of 4 to 6 |
|---|---|---|---|---|---|---|
| 3.5 | 0.895 | 0.885 | 0.883 | | | |
| 3.7 | 0.926 | 0.928 | 0.933 | | | |
| 3.85 | | | | 0.961 | | |
| 3.9 | 0.946 | 0.965 | 0.964 | 0.969 | | 0.005 |
| 4 | 0.955 | 0.983 | 0.978 | 0.984 | | 0.007 |
| 4.1 | 0.965 | 1.000 | 0.993 | 0.998 | | 0.007 |
| 4.3 | | 1.033 | 1.026 | 1.025 | | 0.008 |
| 4.5 | 1.003 | 1.062 | 1.068 | 1.059 | | 0.010 |
| 4.69 | | | | | 1.096 | |
| 4.7 | 1.001 | 1.088 | 1.116 | 1.110 | | 0.028 |
| 4.7668 | | | | | 1.118 | |
| 5 | 0.829 | 1.064 | 1.097 | 1.115 | 1.114 | 0.052 |

- The spread is the largest difference between solutions, not an error bar.
- At other cuts it is larger: 0.037 at D 3.9 (cut 0.55), 0.076 at D 4.7 and 0.24 at D 5 (cut 0.8).
- Over cuts 0.55 to 0.8 the crossing of solutions 4 to 6 moves over D 4.05 to 4.36.
- At D 4.7 (solutions 4, 5) and D 5 (solutions 4 to 7) the lowest value sits at z = 0.4, the end of the range. There
  is no turning point there.

## Step 3: every command

`DIR` is `/Users/nathan/Source`. Logs: the raw folder's `logs/`. Each `story_oscillator.py gain --mutate` puts all 5 of the 5 D 4 lines
past their bar, which the run without a fault does not. `reversal_core.py plot --check` and `reversal_chain.py plot --check` exit 0,
`reversal_chain.py --mutate=sqrt_n` and `period` exit 1. `story_review.py check` exits 1 (141 rows, 83 hold, 14 fail; 10 differ from
the CSV, 6 on the base).

**reversal_core.py**

| command | exit | decisive line |
|---|---|---|
| `clock DIR` | 0 | PASS v agrees with the readings that do not use `levels` within 0.003 |
| `clock DIR --mutate=poly` | 1 | FAIL v agrees with the readings that do not use `levels` within 0.003 |
| `rate` | 0 | PASS no state holds F within 5% over the middle half of a half echo, and h x mean F / 2 gives reversal_chain.csv's size and b/d |
| `core` | 0 | PASS the core's miss from the self-similar solution at the center's rate of the moment falls as 1 / (half echo) |
| `turns` | 0 | PASS the static limit of the turns holds, and the core's turns meet the solved ones at the center |
| `core --mutate=rate` | 1 | FAIL the core's miss from the self-similar solution at the center's rate of the moment falls as 1 / (half echo) |

**reversal_chain.py**

| command | exit | decisive line |
|---|---|---|
| `depth` | 0 | reversal on the light cone at ln r 0.1419, field 3.1522; missed: none (bars 0.02 in the field from xi 0.2, 0.04 in the turns from xi 0.3) |

**rest_gain.py**

| command | exit | decisive line |
|---|---|---|
| `check` | 0 | pass |
| `check --mutate=plant` | 1 | FAIL |
| `check --mutate=line` | 1 | FAIL |
| `check --mutate=place` | 1 | FAIL |
| `check --mutate=flowshift` | 1 | FAIL |

**rest_wave.py**

| command | exit | decisive line |
|---|---|---|
| `plane` | 0 | PASS psi_TT - psi_XX = m^2 psi at 60 random points of the open rests: median miss 0.021 of the local size (bar 0.03), nine in ten below 0.128 |
| `tail` | 0 | PASS correlation above 0.9 at 40 of 40 states (bar 85 %) |
| `carry` | 0 | PASS planted waves come back within 0.01 (median, bar 0.1), worst 0.24 |
| `count` | 0 | PASS solution k has k turns to the first zero outside the core within 0.11, D 3.6 to 5.5: 29 of 29 |
| `free` | 0 | PASS no half period from 5.3 to 8.1 is refused: misfit 0.0107 to 0.0164 (bar 0.02) |
| `blind` | 0 | PASS planted waves come back within 0.01 (median, bar 0.1), worst 0.05 |
| `cone` | 1 | FAIL the core's tail alone has correlation above 0.8 with the leftover on the cone at 9 of 40 states (bar 70 %) |
| `push` | 0 | PASS the push is not in proportion to the wave's part with as many turns: for each m the ratio changes more than fivefold over the states |
| `plane --mutate=origin` | 1 | FAIL psi_TT - psi_XX = m^2 psi at 12 random points of the open rests: median miss 0.867 of the local size (bar 0.03), nine in ten below 2.582 |
| `plane --mutate=mass` | 1 | FAIL psi_TT - psi_XX = m^2 psi at 18 random points of the open rests: median miss 0.303 of the local size (bar 0.03), nine in ten below 0.361 |
| `tail --mutate=rate` | 1 | FAIL correlation above 0.9 at 3 of 10 states (bar 85 %) |
| `tail --mutate=reverse` | 1 | FAIL correlation above 0.9 at 0 of 10 states (bar 85 %) |
| `carry --mutate=swap` | 1 | FAIL carried to the cone the leftover near the core has correlation above 0.85 with the leftover there and misses it by less than 0.55 at 0 of 6 state |
| `carry --mutate=mass` | 1 | FAIL carried to the cone the leftover near the core has correlation above 0.85 with the leftover there and misses it by less than 0.55 at 2 of 6 state |
| `carry --mutate=depth` | 1 | FAIL carried to the cone the leftover near the core has correlation above 0.85 with the leftover there and misses it by less than 0.55 at 4 of 6 state |
| `count --mutate=origin` | 1 | FAIL solution k has k turns to the first zero outside the core within 0.11, D 3.6 to 5.5: 0 of 7 |
| `free --mutate=mass` | 1 | FAIL no half period from 5.3 to 8.1 is refused: misfit 0.0319 to 0.0368 (bar 0.02) |

**rest_length.py**

| command | exit | decisive line |
|---|---|---|
| `plot` | 0 | (silent) |
| `plot --check` | 0 | PASS the picture is that of the table |
| `steps` | 0 | PASS D 6.0: step 4, flux of J_lam -774.234-277.548j, closed form -774.234-277.548j |
| `sum` | 0 | PASS and one phase within 0.028 of a turn (bar 0.05) |
| `planted` | 0 | PASS planted misfits come back within 0.4 % (bar 3 %) |
| `power` | 0 | PASS at D 7, where the core fills the cone, it is not: off by 48 % or more (bar 20 %) |
| `next` | 0 | PASS from solution 3: size within 30 %, step of h within 5 %, rate within 10 % |
| `limit` | 0 | shape of solution 6: h 11.2: step of p 1.324, rate 1.942; h 22.4: step of p 1.363, rate 1.897; h 44.8: step of p 1.377, rate 1.883 |
| `periods` | 1 | FAIL every half period within 1 % |
| `modes` | 1 | FAIL every mode of the steady core is of the size of its right side |
| `index` | 1 | FAIL D 4.5 to 7, solutions 4 and up: within 0.0238 (bar 0.01) |
| `pair` | 1 | FAIL the ratio is one number per D: it moves by +0.36 to +1.19 per solution (bar 0.3) |
| `table` | 1 | FAIL one C at each D, within 5 % and 0.05 of a turn |
| `steps --mutate=tail` | 1 | FAIL D 6.0: step 1, tail -1.099243e-14, plane wave -2.181994e-15 |
| `steps --mutate=sum` | 1 | FAIL D 6.0: step 3, alternating sum -4.258990e-42, powers -4.684889e-42 |
| `steps --mutate=flux` | 1 | FAIL D 6.0: step 4, flux of J_lam -774.234-277.548j, closed form -851.658-305.303j |
| `sum --mutate=mass` | 1 | FAIL and one phase within 0.298 of a turn (bar 0.05) |
| `sum --mutate=period` | 1 | FAIL solutions 3 to 6: one size within 87.0 % (bar 5 %) |
| `power --mutate=boost` | 1 | FAIL up to D 6 the power is that of the geometry within 10.1 % (bar 4 %) |
| `next --mutate=mass` | 1 | FAIL from solution 3: size within 30 %, step of h within 5 %, rate within 10 % |
| `readings DIR` | 0 | PASS OFFSET within 0.003 and EDGE within 0.0005 of the states |
| `readings DIR --mutate=edge` | 1 | FAIL OFFSET within 0.003 and EDGE within 0.0005 of the states |
| `readings DIR --mutate=offset` | 1 | FAIL OFFSET within 0.003 and EDGE within 0.0005 of the states |

**story_oscillator.py**

| command | exit | decisive line |
|---|---|---|
| `gain` | 1 | FAIL: size within 0.1 of 1 and 0.05 of a turn at D 4 and 4.5, 0.2 and 0.1 at D 5 |
| `gain --mutate=mass` | 1 | FAIL: size within 0.1 of 1 and 0.05 of a turn at D 4 and 4.5, 0.2 and 0.1 at D 5 |
| `gain --mutate=sign` | 1 | FAIL: size within 0.1 of 1 and 0.05 of a turn at D 4 and 4.5, 0.2 and 0.1 at D 5 |
| `gain --mutate=factor` | 1 | FAIL: size within 0.1 of 1 and 0.05 of a turn at D 4 and 4.5, 0.2 and 0.1 at D 5 |
| `gain --mutate=period` | 1 | FAIL: size within 0.1 of 1 and 0.05 of a turn at D 4 and 4.5, 0.2 and 0.1 at D 5 |
| `write` | 0 | (silent) |
| `plot` | 0 | (silent) |
| `plot --check` | 0 | pass: the picture is that of the table |
| `loop` | 1 | FAIL: both steps within 5 % at D 4 from solution 4 on |
| `steps` | 0 | pass: the step is not half a static turn, the two cross near D 4.1 |
| `steps --mutate=same` | 1 | FAIL: the step is not half a static turn, the two cross near D 4.1 |
| `rest` | 0 | pass: the cone comes close to the static solution, the center does not |
| `rest --mutate=level` | 1 | FAIL: the cone comes close to the static solution, the center does not |
| `next` | 0 | pass: h within 0.1 % and A within 1 % |
| `next --mutate=back` | 1 | FAIL: h within 0.1 % and A within 1 % |
| `core` | 0 | pass: both identities within 6.5e-04 |
| `zeros` | 0 | pass: solutions 2 and 3 within 10 % of a step, 4 within 25 %, none besides 2 and 3 inside the fields |
| `count` | 0 | pass: 2k growing numbers at D 4, and the phase has room for 2k up to there |
| `pulse` | 0 | pass: sizes within a factor 2 of the three values seen |
| `wave` | 0 | pass: both within 1 % |
| `carry` | 0 | pass: planted within 0.1 %, one factor for both solutions within 20 % |
| `score` | 1 | FAIL: every place and time within a factor 2 |
| `log` | 1 | FAIL: at least 0.7 everywhere, a flip-flop has 0.732 |

**period_closure.py**

| command | exit | decisive line |
|---|---|---|
| `spacing DIR` | 1 | FAIL the two zeros nearest the core are half a turn apart within 0.06 |
| `spacing DIR --mutate=mass` | 0 | PASS the two zeros nearest the core are half a turn apart within 0.06 |
| `offset DIR` | 0 | PASS the phase of the perturbation against that wave is the same for each solution: it moves by up to 0.03 turn |
| `plot` | 0 | (silent) |
| `plot --check` | 0 | period_closure.svg matches the CSV |

**rest_return.py**

| command | exit | decisive line |
|---|---|---|
| `split DIR` | 0 | PASS the fitted wave follows the leftover with correlation above 0.9 in the middle and last third of the rest, at all 10 states |
| `split DIR --mutate=mass` | 1 | FAIL the fitted wave follows the leftover with correlation above 0.9 in the middle and last third of the rest, at all 10 states |
| `split DIR --mutate=period` | 0 | PASS the fitted wave follows the leftover with correlation above 0.9 in the middle and last third of the rest, at all 10 states |
| `ratio DIR` | 1 | FAIL D 3.5, solutions 3,4: b from 12.32 to 15.65; ln\|T_0\| spread 0.050 (bar 0.3), arg T_0 spread 0.0278 turn (bar 0.02) |
| `ratio DIR --mutate=index` | 1 | FAIL D 5, solutions 3,4: b from 10.53 to 13.08; ln\|T_0\| spread 0.213 (bar 0.3), arg T_0 spread 0.1357 turn (bar 0.02) |
| `level DIR` | 1 | FAIL D 4 solution 2: h solved 3.8482, from the level curve 4.0590 (+5.5%); b 8.530 against 8.268 (-3.1%); ln\|T_0\| there -8.827 against C -8.947 |
| `level DIR --mutate=fixed_b` | 1 | FAIL D 5 solution 4: h solved 5.5848, from the level curve 6.3598 (+13.9%); b 13.079 against 10.526 (-19.5%); ln\|T_0\| there -12.078 against C -11.89 |
| `level DIR --mutate=ray` | 1 | FAIL D 4 solution 2: h solved 3.8482, from the level curve 4.0406 (+5.0%); b 8.530 against 8.289 (-2.8%); ln\|T_0\| there -8.827 against C -8.947 |
| `level DIR --mutate=turns` | 1 | FAIL D 5 solution 4: h solved 5.5848, from the level curve 4.8520 (-13.1%); b 13.079 against 12.003 (-8.2%); ln\|T_0\| there -12.078 against C -11.892 |

**gain_readings.py**

| command | exit | decisive line |
|---|---|---|
| `write DIR` | 0 | solution 6: lowest \|L\| is 1 at D 4.116 |
| `check DIR` | 0 | pass: 28 gains at D 4 against story_oscillator.csv, largest difference 0.0033 at (4, 'depth', '1'), bar 0.005 |
| `check DIR --mutate=v` | 1 | FAIL: 28 gains at D 4 against story_oscillator.csv, largest difference 0.0618 at (3, 'depth', '1'), bar 0.005 |
| `check DIR --mutate=cut` | 1 | FAIL: 28 gains at D 4 against story_oscillator.csv, largest difference 0.1628 at (6, 'end', '0.6'), bar 0.005 |
| `check DIR --mutate=period` | 1 | FAIL: 28 gains at D 4 against story_oscillator.csv, largest difference 3.3300 at (6, 'depth', '0.4'), bar 0.005 |
| `check DIR --mutate=mass` | 1 | FAIL: 28 gains at D 4 against story_oscillator.csv, largest difference 2.0476 at (6, 'depth', '1'), bar 0.005 |
| `check DIR --mutate=sign` | 1 | FAIL: 28 gains at D 4 against story_oscillator.csv, largest difference 0.5019 at (3, 'end', '0.6'), bar 0.005 |
| `check DIR --mutate=factor` | 1 | FAIL: 28 gains at D 4 against story_oscillator.csv, largest difference 1.6970 at (3, 'depth', '1'), bar 0.005 |

## Finishing checks

`wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`check_csv_makers.py` and `solver/proof/check_la_sites.py` exit 0 (the last and the index with Python 3.14).
`make_doc_index.py write` also changed SOFTWARE.md's folder counts and added a row for TAILFAC.md, stale from before.

## Not done

- REST_WAVE.md, REST_RETURN.md, STORY_REVIEW.md and CENTER_BALANCE.md are not edited: not on my list.
- Figures of the graphs repository (P033, and probably P031, P032, P034) show the old values.

## Wrong or stale in notes and scripts

1. REST_WAVE.md, summary (lines 9 to 24) and §1 to §8. Median miss 1.6 % is 2.1 %; 7 of 40 on the cone is 9 of 40; the
   misfit under `--period=1.03` is 1.07 to 1.64 % (was 0.8 to 1.4 %). Lines 169 to 170: "at most 0.013 at D 4 and by 0.04
   at D 3.5" is 0.026 and 0.014. Take the other numbers from rest_wave.csv.
2. REST_RETURN.md §4: `split` now passes (exit 0). The note says it misses at solution 3, D 4 (0.872; now 0.933).
   "0.18 to 0.84" is 0.16 to 0.97; misfit "0.021 to 0.147" is 0.007 to 0.099.
3. `period_closure.py spacing --mutate=mass` passes (exit 0) while `spacing` fails: it is no valid control.
4. STORY_REVIEW.md claim 17 and 5 other rows of story_review.csv were already stale on the base (`check` exit 1). Only
   claim 14 is committed.
5. The archive command of REVERSAL_CORE.md and CENTER_POLE.md (raw2 704dd028) lacks six states that `rest_wave.py`
   reads: I1326-s4low-win2/walk/M160/{3.15, 3.175, 3.225} and M192/{3.2, 3.25, 3.3}. They are on raw2 origin/main.

## New wording

- **R276**, how_well: "1.03 at D 4 (solutions 3 to 6), 0.95 to 1.00 in a blind second derivation, 1.10 to 1.12 at D 4.5
  and 1.19 to 1.24 at D 5; tested to 10 to 20 % in size at 25 fields that are no solutions, 15 of them within 10 % and
  0.05 of a turn". valid_for: "solutions 3 to 6, D 4".
- **R280**, how_well: "size 0.75 to 0.88 where 1 is due, at D 4 0.78 0.81 0.83 0.85 for solutions 3 to 6 with the phase
  within 0.021 of a turn; the level depends on the reading". End of the relation: "At D 4 the change of the center's rate
  during a rest supplies it (R276); at D 4.5 and 5 that gives too much."
- **F1531**: "... its size is 0.78, 0.81, 0.83, 0.85 of the tails at D 4 for solutions 3 to 6 (1 is due), its phase within
  0.021 of a turn, and it stays below 0.88 from D 3.5 to 5. Without the loss the size doubles from D 3.5 to 5."
- **F1538**: "The balance that ends a rest closes without a fitted constant at D 4. ... is 1.028, 1.036, 1.025, 1.029 at
  D 4 for solutions 3 to 6, within 0.013 of a turn. It is 1.10 to 1.12 at D 4.5 and 1.19 to 1.24 at D 5, too large."
- **New relation row** (no id): Reversals and rests | lowest gain of the loop over the depth | dimension D | At cut 0.7
  the lowest size over the depth is nearly one function of D for solutions 4 to 6 and crosses 1 near D 4.1. | law |
  numerical evidence | solutions 4 to 6, D 3.9 to 4.7 | spread 0.005 to 0.028, 0.052 at D 5; crosses at D 4.10 to 4.14 |
  | | solver/newmath/gain_readings.py |

## Proposed findings row (numerical evidence)

> With the center's clock read by a spline the loop's gain is 1.03 at D 4 as before, but 1.10 to 1.12 at D 4.5 and 1.19
> to 1.24 at D 5. Without the ends of its integral, its lowest value over the depth (cut 0.7) is one function of D
> within 0.03 for solutions 4 to 6 from D 3.9 to 4.7, and crosses 1 at D 4.10 to 4.14. One program.

## Proposed issue comment

> Two reading errors are fixed and what rests on them is calculated again; no number of a paper or the README changes.
> The loop's gain still closes at D 4 but is 10 to 24 % too large at D 4.5 and 5. Its lowest value over the depth is
> nearly one function of D from 3.9 to 4.7 and crosses 1 at D 4.10 to 4.14. REST_WAVE.md, REST_RETURN.md and
> CENTER_BALANCE.md still carry old numbers.
