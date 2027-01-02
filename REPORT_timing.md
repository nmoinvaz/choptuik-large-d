# The center's reversal at other D

**Verdict.** The time from the core's reversal to the center's is one number at D 3.5 and 4, but not at D 4.5 to 6
from solution 3 on. Solutions with small cores agree; those with larger cores sit higher. The time rises with D. The trial
formula fails.

Time: reversal at the center less the clock at which the measured shell is at 1.6 core radii, in −ln R.

| D | s2 | s3 | s4 | s5 | s6 | s3 on, spread | held at 1 % |
|---|---|---|---|---|---|---|---|
| 3.5 | | 1.046 | 1.048 | 1.049 | | 0.22 % | yes |
| 4 | 1.127 | 1.096 | 1.096 | 1.096 | 1.096 | 0.06 % | yes |
| 4.5 | | 1.139 | 1.125 | 1.124 | 1.124 | 1.3 % | no |
| 5 | | 1.198 | 1.164 | 1.155 | 1.154 | 3.8 % | no |
| 5.5 | | | 1.226 | 1.203 | | 1.9 % | no |
| 6 | | 1.444 | 1.342 | 1.285 | 1.262 | 13.7 % | no |

Off the highest-numbered solution at the same D, by core size (part of the cone's radius):

| core | off by |
|---|---|
| below 0.1 | 0.22 % at most |
| 0.17 to 0.18 | 0.8 to 1.3 % |
| 0.23 to 0.62 | 1.8 to 14 % |

The ± behind these: two grids agree to five decimals (two states), and linear against cubic reading moves a time by
1.1×10⁻⁴ at most. Both are spreads between methods, not bounds.

## Forecasts against results

| Forecast | Result |
|---|---|
| time falls with D like 3/(s+1): 1.16, 1.045, 1.00, 0.96, 0.93 at D 3.5 to 6 | wrong at every D read; it rises |
| held within 1 % at every D | wrong at D 4.5 to 6 |
| solution 2 stays 1 to 4 % above | +2.8 % at D 4, the only D with solution 2 |
| guess √3 s/(s+1), from D 4 and 5 | D 3.5 fails (1.1 % high), D 4.5 holds (0.4 %), D 5.5 and 6 fail on unsettled times |
| off by over 1 % exactly where the core is above 0.15 | one exception: D 5 solution 4, core 0.17, 0.8 % |

The forecast file set the guess's bar first against the mean of solutions 3 on, then against the highest solution, both
before D 3.5 and 4.5 to 6 were read. The four verdicts are the same either way.

Control: pairing the center with the cone's reversal before it moves every time by half a period; the spreads become
17 to 58 %.

## Commits (wip/i1326-center-timing)

| commit | what |
|---|---|
| cabdc206c | the script |
| d1f09aece | the table and the stated claims |
| bc622e791 | the paragraph in notes/REVERSAL_FORMULA.md section 5, and the command in section 9 |
| 83e34aa80 | SOFTWARE.md script count (generated), wording of one bullet |
| d3894fb12 | solution 3 at D 3.5 |

Raw: choptuik-large-d-raw3 `I1326-timing-rpi5/`.

## Commands

| command | exit | decisive line |
|---|---|---|
| `center_timing.py check ../choptuik-large-d-raw3/I1326-timing-rpi5` | 0 | 24 states read again, largest difference 0.0 |
| `... check --mutate=before` | 1 | 8 failed |
| `... check --mutate=after` | 1 | 10 failed |
| `... check --mutate=cores` | 1 | 8 failed |
| `... check --mutate=exact` | 1 | 5 failed |
| `... check --mutate=plant` | 1 | planted time off by 1.0e-02 |
| `wrap_prose.py --since 417d28fd4` | 0 | 0 files gained long prose lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | pass (failed once on the script count, fixed in 83e34aa80) |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1723 tracked CSVs |
| `check_numbers.py --selftest` | 0 | 0 items differ |

## Not done

- Solution 6 at D 5.5: left out. The solver ended NOT SOLVED after 7 steps, with residual 1.4×10⁻¹⁹ and a last
  correction of 2.2×10⁻¹⁵ against its bar of 10⁻¹⁷. Reading it would mean loosening that bar after the fact, so it
  was not read. The D 5.5 verdict does not depend on it: solutions 4 and 5 already differ by 1.9 %. The state is in the
  raw folder under `unconverged/`.
- Solution 3 at D 5.5: not run. Its core is too large to change the reading.
- Solutions 2 at D other than 4, and solutions past 6, were not read.

## Wrong or worth knowing

- Nothing found wrong in the notes.
- The D 4 numbers of the task are reproduced within 0.0012.
- The D 3.5 solution 5 row is a copy of the stored one with the table reaching ln X = −10 (the core is inside −7.5).
- The predicted start of solution 6 at D 5.5 from D 4.5, 5, 6 and 7 cannot be evolved; the stored walk state at
  D 5.5 itself never converged.
- A variant read from the shell's far-inside straight line was tried after the results. It moves D 4 solution 3 off by
  1.6 %, so it is not used and not in the script.

## relations.csv (not edited)

Related: R237 (the shell runs inward on the exact path), R238 (the largest 2m/r comes a fixed time after the shell).
Proposed row: "time of the center's reversal after the shell is at 1.6 core radii | one number for all solutions |
holds at D 4, not at D 4.5 to 6 from solution 3 on | numerical evidence".

## Proposed findings row

numerical evidence: the center's reversal comes 1.096 in −ln R after the shell of the reversal is at 1.6 core radii, D 4
solutions 3 to 6. At D 4.5 to 6 it is not one number from solution 3 on (1.3 to 14 %): solutions with cores above 0.17
of the cone sit higher. It rises with D, 1.05 (D 3.5) to 1.15 (D 5).

## Proposed issue comment

The center's reversal was timed against the shell at D 3.5 to 6. It is one number at D 4 (1.096). At other D only the
solutions with small cores agree, and the value rises with D: 1.05, 1.10, 1.12, 1.15 at D 3.5, 4, 4.5, 5. A forecast
of a falling time and a trial formula √3 s/(s+1) both failed. Section 5 of notes/REVERSAL_FORMULA.md,
`solver/newmath/center_timing.py`.
