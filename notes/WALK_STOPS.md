# What stopped the walks up in D: the rules of Newton's method (#1326)

[flow_period](../solver/newmath/flow_period) follows a DSS solution from one D to the next. Walks of solutions 2 to 5
toward higher D had stopped at D = 19.03, 16.32, 11 and 9.375. This note says why, and which settings carry them on. The
numbers are computed. Raw output: `I1326-wall-dh170` in choptuik-large-d-raw2.

**Verdict.**

1. **No bound and no precision stopped them, but four rules:** the cap on a Newton step (`max`, 0.3 by default), the cap
   of 10 iterations, a rule of the walker that gave up when the first residual was above 10³, and its cutoff of 10⁻²²
   for the last one. Most of the failing solves were one to three iterations from the solution.
2. **With `max=100`, `it=20`, a cutoff of 10⁻¹⁹ and initial guesses from four states 0.15 to 0.3 apart** the same
   program goes much farther:

   | solution | stopped at D | now solved to D | what ends the walk now |
   |---|---|---|---|
   | 2 | 19.03 | 20 | nothing, the target is reached |
   | 3 | 16.32 | 19.76 | the initial guess: its residual grows about 7 times per 0.05 in D |
   | 4 | 11 | 19.73 | not identified; the residual of the guess rises as in solution 3 |
   | 5 | 9.375 | 17.55 | the time limit |

3. **The periods are those of the stored solutions** on the one grid of each walk: within 1.4×10⁻⁹, 2.7×10⁻⁶, 1×10⁻⁷ and
   9×10⁻⁸ for solutions 2 to 5. The larger miss of solution 3 is smooth in D, as an error of the grid would be. No
   second grid was run, so these periods are not entered in the tables of solutions.
4. **Four states are enough.** At 0.2 ahead the first residual is 71.5, 22.6, 3.7 and 2.7 from two to five states.
5. **The stops are no property of the solutions.** Neither k/(D − 2) nor the growth of the fastest mode over half a
   period is the same at the four stops: 2.96 to 6.78, and 18 to 2.4×10⁴.

More pieces per half period, another spread of the coordinate shift and a step cap of 10⁶ do not help solution 3 past
D = 19.8. Whether the same rules stop solution 7 on its way down ([FLOW_SEVEN.md](FLOW_SEVEN.md)) is open.

## Programs

| program | what it does | its table |
|---|---|---|
| [wall_walk.py](../solver/newmath/wall_walk.py) | walks with these settings | |
| [wall_reasons.py](../solver/newmath/wall_reasons.py) | sorts the logs by what ended each solve; `--mutate=floor` must exit 1 | `wall_reasons.csv`, `wall_reasons_old.csv` |
| [wall_growth.py](../solver/newmath/wall_growth.py) | the state at each stop | `wall_growth.csv` |
| [wall_period.py](../solver/newmath/wall_period.py) | the periods of the walks against the stored ones | `wall_period.csv` |
| [wall_probe.py](../solver/newmath/wall_probe.py) | one initial guess with other settings | |
