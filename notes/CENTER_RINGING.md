# The center's rate around a reversal, in the length of the reversal (#1326)

Notation: F = √2 |dφ/d ln T| at the center, T the time left, τ = −ln T counted from a reversal, h half a period,
η = arcoth F. The length l of a reversal is F′(0)^(−1/2), the slope of F at the zero. The time left at the reversal is
1/l in units of l. All results are computed from stored solutions (D 3.4 to 7, solutions 2 to 7) by
`solver/newmath/center_ringing.py`; its bars were written before the run. Status of every statement: numerical evidence.

![One panel per statement: the rate in units of l; the time left at a reversal; the parting of neighbors; the slowing after a reversal; the least rate of a rest](../solver/newmath/center_ringing.svg)

## What is measured

| # | Statement | Command | Measured |
|---|---|---|---|
| 1 | In units of l the course around a reversal is one curve for solutions 3 to 6 (D 4). | `course` | largest spread 5.9 % at 4 lengths after the reversal, 1.3 % at 1 before |
| 2 | The time left at a reversal, over l, is L(D) − a e^(−h/2). | `left` | L from solutions 4 up: 6.881, 5.257, 4.493, 3.815, 3.546 at D 4, 4.5, 5, 6, 7 |
| 3 | Neighbors part like C e^(αx − βh) with β/α near 1/2. | `part` | β/α 0.488, 0.542, 0.479, 0.497 at D 4, 5, 6, 7 |
| 4 | After a reversal the slowing of the center rings in even beats and dies at D 3.8 to 5, not at D 6 and 7. | `ring` | first two turns 0.75 apart (D 4), 1.05 to 1.09 (4.5), 1.36 to 1.38 (5); one turn at D 6, 7 |
| 5 | From solution 4 on the least rate of a rest changes by 2.4 to 4.7 % over all D solved while the rest shortens to a third. | `rate` | solution 4 to 7: 4.7, 3.6, 2.9, 2.4 %; h ratio 0.35, 0.37, 0.31, 0.35 |

`check` runs all five, and `check --mutate=unit|rate|beta|sign|unused` must exit 1 (each does). `write` makes
`center_ringing.csv` and `plot` the picture; `plot --check` compares it with the CSV.

## Statement by statement

1. **One curve.** x is the time since the reversal in units of l, and the rate is |F|/T times l, with T the time left
   over the time left at the reversal. Solutions 3 to 6 differ by 1.3 to 5.9 % from 4 lengths before to 4 after.
2. **Time left.** With the rate 1/2 held, solutions 4 and 5 forecast solutions 6 and 7 within 0.0042 at D 4, 0.018 at
   D 4.5 (solution 6) and 0.0034 at D 5 to 7. With the rate free, it is c = 0.4855, 0.4466, 0.4779, 0.4786, 0.4834 at
   D 4, 4.5, 5, 6, 7: near 1/2 but not equal, and lowest at D 4.5. Counted to a common end L after the reversal,
   neighbors from solution 4 up are within 1.5 % at x = 0.5, where e^(−x) is the share of the time left still to run.
   They are 10 % apart at x = 2.1, 3.0 (D 4) and 1.65, 2.11, 2.56 (D 6).
3. **Parting.** d = ln(C_k/C_(k+1)) on the common course, fitted over d from 0.03 (0.06 at D 4) to 0.5 and x > 0.8 by
   least squares in ln d = c + αx − βh_k. α = 2.467, 2.055, 1.957, 2.097 and β = 1.204, 1.115, 0.937, 1.042. The fit
   recovers a planted α = 2, β = 1 to 10⁻⁹. The ± of β/α is a spread over four windows of d, not a statistical error:
   0.485 to 0.488 (D 4), 0.541 to 0.546 (5), 0.469 to 0.496 (6), 0.483 to 0.519 (7).
4. **Ringing.** A turn is a zero of F″(F² − 1) − 2F F′², where dη/dτ is at an extreme. D 4, solution 6: turns at
   0.362, 1.109, 1.843, 2.582 with swings −0.211, +0.070, −0.013. Each swing is 0.33, then 0.18 of the one before. D
   3.8, solution 6: turns at 0.308, 0.935, 1.527, 2.183. At D 6 and 7 the top two solutions have one turn and so no
   beat.
5. **Least rate.** A parabola through the lowest of 37 shares of a rest and its neighbors. Solution 4 at D 3.4, 3.5,
   4, 4.5, 5, 6, 7: 1.402, 1.408, 1.423, 1.419, 1.404, 1.367, 1.360. Solution 7 stays at 1.281 to 1.312 from D 4.69 to
   9.3. Off the D 4 value, D 3.3 to 7: solution 4 −4.5 to 0 %, solution 5 −3.0 to +0.5 %, solution 6 −1.8 to +1.1 %.

## Beat and damping against D (`beat`, not in `check`)

Forecast first. Between neighboring turns, q = (π/s)²/(F² − 1) is the squared frequency of a wave of half period s (the
spacing), over F² − 1, F in the middle of the pair. Test: q at n(8 − n) = 7, 12, 15 or 16 (D 3.4 to 5, 36 pairs).

- **Formula refuted.** No pair is within 5 % of those values, and q runs from 0.56 to 7.91 (forecast: refuted).
- **Damping held.** First damping ratio of the top solution at D 3.8, 4, 4.5, 5, 3.4: 0.399, 0.331, 0.211, 0.151, 0.380
  (forecast 0.35, 0.35, 0.2, 0.15, 0.35, bar 0.07).
- **Equal beat in the top two solutions** holds at D 4.5, 5 (4.1, 1.1 %) and misses at D 4 (+5.1 %, bar 5 %).
- **First pair.** q is 1.70 to 1.94 at D 3.8 to 5 (2.37 at D 3.4): about 1.8, not 7 to 16. Over 8/(10 − D) it is 1.34,
  1.27 to 1.39, 1.30 to 1.33, 1.09 to 1.17 at D 3.8, 4, 4.5, 5, so it does not follow the threshold. This is
  after the fact.

Nothing fits a frequency √(n(8 − n)(F² − 1)). `beat --mutate=fm` exits 1 on a planted wave; the forecast's sign flip
cannot fire, as it leaves spacings and absolute ratios unchanged.

## Where neighbors cross

Forecast, written before any crossing was computed. Known then: each solution's range of least rates, and that at
D 20 the least rate rises with k from solution 4 to 11. A crossing is a D at which solutions k and k + 1 have the same
least rate of a rest.

1. 2-3 to 7-8 cross once each, and D rises with k, by under 1 per step from 3-4 on. 8-9 to 10-11 cannot be read, as
   solutions 9 to 11 are solved from D 19.
2. The common value is not one number: it falls with k, by more than 0.01 from 3-4 to 6-7.
3. No link with where the rests end (D 15 to 39), with equal period steps, with the light rings (all end below D 4),
   or with one share of the half period (the shares at the crossings spread by more than 0.02).
4. At D 20 the least rate has a limit in k of 1.26 to 1.27 (solutions 7 to 11, spread under 0.01). It is not the
   D = ∞ limit, as every solution's least rate still falls with D there.

## Differences from the numbers quoted before

| Where | Quoted | Here | Cause |
|---|---|---|---|
| L at D 4.5 | 5.27 | 5.257 | the quoted L is from solutions 4 and 5 alone (5.274); the fit over 4 to 6 gives 5.257 |
| α at D 4 | 2.47 | 2.426 | α moves 1.7 % when the common end moves 0.003; the end is fixed at 6.884, 4.494, 3.815, 3.546 |
| 10 % apart, D 6 | 1.6 | 1.65 | the quoted times were read between the rows x = 0.2, 0.5, 1, 1.5, …; read so, 1.607 |
| points in statement 5 | 264 | 251 | the table leaves out unconverged states, among them solution 5 at D 3.4 (1.336) and solution 6 at D 3.8 (1.315) |

The 264 came from an earlier table, not kept; that the 13 missing points are the left-out states is read from the
table's commit message, not checked point by point.

## What has no derivation

- The value of L(D), its rate 1/2 (the free rate is 0.447 to 0.486), and why solutions 4 and 5 forecast the rest.
- β/α near 1/2 is a measured ratio, 0.479 to 0.542 over D 4 to 7, with no reason why it sits there.
- The beat and the damping of statement 4 have no formula (section above); the turn count is a definition, not a model.
- The least rate of statement 5 has no law. It belongs to the solution's number within 5 %, and it is flatter for higher
  solutions.

Related rows of `relations.csv`: R251 (rate in a rest; statements 1, 2 and 5 sharpen it), R209, R080.
