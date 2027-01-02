# The center's rate around a reversal, in the length of the reversal (#1326)

Notation: F = √2 |dφ/d ln T| at the center, T the time left, τ = −ln T counted from a reversal, h half a period,
η = arcoth F. The length l of a reversal is F′(0)^(−1/2), the slope of F at the zero. The time left at the reversal is
1/l in units of l. All results are computed from stored solutions (D 3.4 to 7, solutions 2 to 7; statement 5
and the crossings D 3.2 to 20, solutions 2 to 11) by `solver/newmath/center_ringing.py` and `center_least.py`; its
bars were written before the run. Status of every statement: numerical evidence.

![One panel per statement: the rate in units of l; the time left at a reversal; the parting of neighbors; the slowing after a reversal; the least rate of a rest](../solver/newmath/center_ringing.svg)

## What is measured

| # | Statement | Command | Measured |
|---|---|---|---|
| 1 | In units of l the course around a reversal is one curve for solutions 3 to 6 (D 4). | `course` | largest spread 5.9 % at 4 lengths after the reversal, 1.3 % at 1 before |
| 2 | The time left at a reversal, over l, is L(D) − a e^(−h/2). | `left` | L from solutions 4 up: 6.881, 5.257, 4.493, 3.815, 3.546 at D 4, 4.5, 5, 6, 7 |
| 3 | Neighbors part like C e^(αx − βh) with β/α near 1/2. | `part` | β/α 0.488, 0.542, 0.479, 0.497 at D 4, 5, 6, 7 |
| 4 | After a reversal the slowing of the center rings in even beats and dies at D 3.8 to 5, not at D 6 and 7. | `ring` | first two turns 0.75 apart (D 4), 1.05 to 1.09 (4.5), 1.36 to 1.38 (5); one turn at D 6, 7 |
| 5 | Solutions 4 to 7: the least rate of a rest changes by 2.4 to 5.6 % from D 3.3 to 9, then falls. Neighbors cross at D 12.5 to 14.3, where their order turns round. | `rate` | D 3.3 to 9: 5.6, 3.6, 2.9, 2.4 %; to D 20: 22.5, 15.0, 10.2, 6.9 % |

`check` runs all five, and `check --mutate=unit|rate|beta|sign|unused` must exit 1 (each does), as must
`rate --mutate=middle`, which reads the rate at share 0.5 in place of F_least. `write` makes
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
5. **Least rate.** F_least of `center_course_table.csv`: the least |F| between the first and last peaks of |F| over half
   a period (notes/CENTER_COURSE_DATA.md), unconverged states left out. The percentages are the largest over the
   smallest value, minus 1, over the solved D. Solution 4 at D 3.4, 3.5, 4, 4.5, 5, 6, 7: 1.403, 1.408, 1.423,
   1.419, 1.404, 1.367, 1.360.
   - From D 3.3 to 9 solutions 4 to 7 change by 5.6, 3.6, 2.9, 2.4 %, while h falls to 0.27, 0.26, 0.29, 0.36 of its
     first value.
   - Beyond D 9 they fall. Up to D 20 the change is 22.5, 15.0, 10.2, 6.9 %.
   - Neighbors 4-5, 5-6, 6-7 cross once each, at D 12.49, 13.44, 14.33, at least rates 1.297, 1.286, 1.277.
   - Up to D 9 the higher solution is the slower in all 177 pairs of neighbors, and from D 15 to 20 the faster in all
     18.
   - At D 20, solutions 4 to 11: 1.162, 1.193, 1.213, 1.227, 1.237, 1.243, 1.248, 1.251.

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

Results (`center_least.py check`; `write` makes `center_least.csv`). Each solution is a monotone cubic (pchip) in D
through its own solved D. The ± is the distance to the crossing of the linear interpolations, not a statistical error.

| k, k+1 | D | ± | least rate | share of h, k and k+1 | rests of solution k end at D (F1529) |
|---|---|---|---|---|---|
| 2, 3 | 10.09 | 0.012 | 1.350 | 0.490, 0.512 | not given |
| 3, 4 | 11.42 | 0.020 | 1.316 | 0.505, 0.518 | 14.86 |
| 4, 5 | 12.49 | 0.0002 | 1.297 | 0.514, 0.524 | 18.18 |
| 5, 6 | 13.44 | 0.041 | 1.286 | 0.521, 0.529 | 22.23 |
| 6, 7 | 14.33 | 0.033 | 1.277 | 0.527, 0.534 | 25.74 |
| 7, 8 | 15.28 | 0.045 | 1.271 | 0.531, 0.538 | 29.23 |

- The common value is not one number. It falls with k, and the shares rise with k.
- 7, 8 is read across a step of 3.9 in D: solution 8 is solved at D 11.6 and next at 15.5.
- No link with where the rests end: they end 3.4 to 14 higher in D, further off as k grows.
- No link with equal period steps, Δ(k+1) − Δ(k) = Δ(k+2) − Δ(k+1), with Δ from `hp/data/solutions_all_D.csv`.
  For k = 2 to 7 they are at D 8.2 and 27.9; 3.9, 4.3, 8.5 and 26.1; 4.4, 4.7, 8.7 and 22.6; 22.0; 21.4; 20.9.
- No link with light rings, whose last pairs end at D 3.46 to 3.94 (R109).
- At D 20, solutions 7 to 11 carried on in k give 1.2625 (L − c k^(−p)), 1.2566 (L − c r^k) and 1.2558
  (L + a/k + b/k²): 1.259 ± 0.003, half the spread over the three forms. Starting at solution 4 or 8, the forms give
  1.248 to 1.285. On a planted ln k, which has no limit, they give 1.32 to 3.34.
- It is not a D = ∞ limit: at D 20 solutions 7, 8, 9, 11 still fall by 0.0099, 0.0082, 0.0067, 0.0044 per unit of D.

Score. 1: one crossing each and the unreadable pairs held; the steps in D are 1.33, 1.08, 0.95, 0.89, 0.95, so "under
1" missed at one step. 2 and 3 held. 4: 1.259 misses the range by 0.001; the spread and the D = ∞ part held.

Solution 2 at D 8.5 is read from a state on a grid of n0 = 26 (raw3 `I1326-rpi5-leastrate`), F_least 1.4237. The
table keeps the state on n0 = 14, F_least 1.3691, as an unused row; put in its place, 2 and 3 cross three times.
`check --mutate=middle|coarse|log` must exit 1 (each does).

## The angle a rest would turn (`center_least.py angle`)

b h is the slope of η per share of h, and w₀ = 2 arcoth √(D − 1) the angle of one exact reversal. **Whether b h < w₀
depends on the shares read.** It holds at every point over 0.15 to 0.6 (404 points; solutions 2 to 7 reach 0.58, 0.72,
0.80, 0.87, 0.92, 0.95 of w₀), 0.2 to 0.6 and 0.15 to 0.7. It fails over 0.1 to 0.5 (93 of 374 points, up to 1.21),
0.15 to 0.5 (73) and 0.2 to 0.5 (49), where the line is straighter. It is on the signed b h: 12 points are below −w₀.
The angle itself, the largest η of a rest less η at share 0.15, is at most 0.47 w₀ (402 points). Over 0.15 to 0.6 the
largest part is not shown to go to 1: three forms from solutions 2, 3, 4 up to 7 give 1.03 to 1.77. At fixed D they
give 0.80 ± 0.06 (D 4), 0.95 ± 0.02 (7), 1.07 ± 0.07 (8), half the spread of the forms; at D 5, 6 it turns down in k.
Forecast, made before solution 8 near D 9 was in the table: b h/w₀ = 0.984 ± 0.006 there (b h = 0.727). Steps in k of
solutions 4 to 7 give 0.982, and 0.927 at D 11.6, where solution 8 has 0.932. A geometric carrying-on puts solution 9
at 1.003, too close to 1 to call. Missed: that all windows hold, and that the angle itself passes 1 at large D.

## Differences from the numbers quoted before

| Where | Quoted | Here | Cause |
|---|---|---|---|
| L at D 4.5 | 5.27 | 5.257 | the quoted L is from solutions 4 and 5 alone (5.274); the fit over 4 to 6 gives 5.257 |
| α at D 4 | 2.47 | 2.426 | α moves 1.7 % when the common end moves 0.003; the end is fixed at 6.884, 4.494, 3.815, 3.546 |
| 10 % apart, D 6 | 1.6 | 1.65 | the quoted times were read between the rows x = 0.2, 0.5, 1, 1.5, …; read so, 1.607 |
| points in statement 5 | 264 | 390 | read from `center_course_table.csv`, D 3.2 to 20, solutions 2 to 11; the table behind 264 was not kept |

## What has no derivation

- The value of L(D), its rate 1/2 (the free rate is 0.447 to 0.486), and why solutions 4 and 5 forecast the rest.
- β/α near 1/2 is a measured ratio, 0.479 to 0.542 over D 4 to 7, with no reason why it sits there.
- The beat and the damping of statement 4 have no formula (section above); the turn count is a definition, not a model.
- The least rate of statement 5 has no law, nor have the D at which neighbors cross and the value there. From D 3.3 to 9
  it belongs to the solution's number within 5.6 %, and it is flatter for higher solutions.

Related rows of `relations.csv`: R251 (rate in a rest; statements 1, 2 and 5 sharpen it), R209, R080.
