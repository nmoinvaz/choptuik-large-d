# Gravity, mass and growth in the story of the reversals (#1326)

Does the field's pattern of rests and reversals explain how strong gravity is, how the mass shrinks and how many growing
modes a solution has? All numbers are computed from stored tables, no field equation was solved for this note. Notation of
[STORY.md](STORY.md): h = Δ/2, g the field's rate on the light cone, τ = −ln r, C = 2m/r^(D−3), w₀ = 2 arcoth √(D − 1).

**Answer.**

1. **Gravity: yes, exactly.** Over a period the mean of (D − 3) C/(1 − C), which is 1 in a static solution, equals the mean
   of g². At D = 4 that is 39 % for solution 1 and 88 % for solution 6. From solution 2 on it is the period in other words.
2. **Mass: no.** The mass shrinks by e^((D−3)Δ) per period because the solution repeats, whatever the field does.
3. **Growth: half.** At D = 4 to 6 the period places all modes but the fastest. The count 2k − 1 does not need rests.
4. **"The collapse loses its fuel" is only a picture.** Mass leaves, but the ball keeps the mass that its size asks for.

![Left: mean of g² against D for solutions 1 to 6. Middle: growth rates at D = 4 on one curve. Right: for solution 1 the mass lost per period rises with D while the growth of an error falls](../solver/newmath/story_gravity.svg)

## 1. The mean of g²

| D = 4, solution | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| mean of g² | 0.3861 | 0.6610 | 0.7677 | 0.8245 | 0.8591 | 0.8824 |
| 1 − w₀/h, from the period alone | 0.2355 | 0.6578 | 0.7674 | 0.8245 | 0.8591 | 0.8824 |
| mean of C, 0.5 in a rest | 0.276 | 0.388 | 0.424 | 0.442 | 0.454 | 0.461 |

**One fact told four times.** With q² = (D − 3) C/(1 − C) the equation of R083 reads d ln q²/dτ = (q² + D − 3)(1 − g²/q²).
Averaged over a period, ln C and ln q² return, so mean q² = mean g² (*derived*). Hence mean g², the mean strength of
gravity read as q², the rate a = 1 − mean g² at which light leaves the cone (R240) and the area w = (1 − mean g²) h of one
reversal (R012) carry the same number. Two programs, one giving g and the other a, agree within 1×10⁻⁸ at 19 states.

**What is a second fact:** that w is the same for all reversals, w₀. It holds from solution 2 on (0.5 % at solution 2), and
not in solution 1. So solution 1 needs two numbers, its period and its area, and the others one. The 39 % is not the mean of C, which is at 55 % of its value in a rest.

## 2. The mass

- **How much leaves.** The mass inside the cone falls by 10^1.50, 10^3.34, 10^4.92, 10^6.52, 10^8.12 and 10^9.72 per period
  for solutions 1 to 6 at D = 4. That is 96.8 % for solution 1 and more than 99.95 % for the others.
- **Where it goes: out through the light cone, all of it** (*derived*). On the cone dm/d ln r = ½ r^(D−3) g² (1 − C), which
  is never negative, so mass only crosses outward. It does not stay nearby: at a fixed radius the future light cone finds
  5×10⁻⁶ of what the past one found in solution 1 at D = 4, 1.2 % in solution 3, and 6.5 % in solution 3 at D = 3.2.
- **It leaves in bursts.** The relative flow g²(1 − C)/C has the mean D − 3, its value in a rest. It is 0 where the field
  turns back. Just before, it is 1.547 times that of a rest at D = 4, from the exact reversal; solutions 4 to 6 meet this
  within 1.1×10⁻⁴, solution 1 has 1.75.
- **Not starved.** A black hole of the same size needs C = 1. C does not fall from period to period: it runs between 0.21
  and 0.33 in solution 1 and between 0.25 and 0.50 in solutions 3 to 6, period after period.
- **The loss does not cause the instability.** For solution 1 the loss rises with D and the growth of an error falls:

| D | 3.00001 | 3.05 | 4 | 6 | 10 |
|---|---|---|---|---|---|
| mass shrinks per period by | 0.002 % | 12 % | 10^1.50 | 10^3.92 | 10^7.66 |
| a small error grows by | 10^13.9 | 10^6.6 | 10^4.00 | 10^3.04 | 10^2.40 |

- **To test the picture** one needs the flow through the cone in runs just below and above the threshold, before they part.

## 3. Growth

- **No further rests, longer ones.** Every solution from 2 on has two rests per period (R266). Solution 1 has none and has a
  mode. Solution 2 at D = 12 and 16 and solution 3 at D = 16 have no rest left (largest C 0.68 to 0.80 of its value in a
  rest), and still 3 and 5 modes.
- **The rates follow from the period, not from the rest.** At one D all rates but the fastest are one function of
  (j + const)/h, j the number of the mode, with one constant for odd and one for even j. Fitted to two solutions it gives
  the others within 1.6 % at D = 4, 0.6 % at 5 and 0.9 % at 6, and 2.1 % for solution 2. With h less the time of the
  reversal, 1.97, the largest miss is 19 %. So the waves use the whole half period, reversals included.
- **Two modes per solution and the full turn of R098 are one count,** from D = 4 to 8. Mode j lags j half turns and a
  constant behind the solution's own wave (F1402). The lag can grow until the mode's wave stops oscillating, and there its
  phase is −0.333 of a half turn in every solution. So the room for modes is the own phase of R098 and a constant: one turn
  more, two modes more. Room less count, in half turns:

| solution | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| D = 4 | 1.83 | 2.00 | 1.97 | 1.96 | 1.92 | 1.89 | |
| D = 5 | | 2.21 | | 2.19 | 2.18 | 2.17 | 2.15 |
| D = 8 | 3.97 | 3.95 | | 3.86 | 3.82 | | |

- **The number itself is not explained.** The constant is 2 at D = 4 and near 4 at D = 8, where neighboring modes are 1.08 to
  1.20 half turns apart. The same rule would allow one mode more. That the count is 2k − 1 is counted (R033).

## 4. Where it breaks

| Statement | Close to D = 3 | High D |
|---|---|---|
| mean q² = mean g² | holds | holds |
| mean g² = 1 − w₀/h | solution 2: area 4 % short at D = 3.2; solution 3 holds there | area up to 1.7 % too large at D = 6, 3 to 5 % at 8 (solutions 4 and 5), 36 % at 16 (solution 3) |
| 39 % for solution 1 | 24 % at D = 3.0000065, though C = 0.99997 all the time | highest, 38.7 %, near D = 4.25; 3.5 % at D = 200, where C is 6.9/(D − 2)² and a rest has 1/(D − 2) |
| the mass shrinks like the size | it stops shrinking, since D − 3 goes to 0 | it shrinks faster than any length |
| a turn is two modes | not tested below D = 4 | rates 3 % off from D = 5.5 (F1402); no turn is defined from D = 10 on, where the waves stop oscillating; the count stays |

## 5. Forecasts and checks

Written before the script (commit 597074aaa); the values of 1, 2, 4, 5 and 8 at D = 4 were known roughly by hand. Held: the
identity, 1 − w₀/h, the bursts, one phase at the end of the lag, the rates from the period (bar 3 % from solution 3 on), h
and not h less the reversal, modes without rests, loss against growth. **Half wrong:** mean g² of solution 1 does not fall
all the way with D, it has a top near 4.25. **Failed:** the distance of the fastest rate from the end of the lag was to go
like h^(−2/3) within 10 %; times h^(2/3) it falls from 3.86 to 3.29, 16 %, from solution 3 to 6. So the fastest mode stays open.

`python3 solver/newmath/story_gravity.py check` exits 0. With `--mutate=mean`, `loss`, `phase`, `period` or `rest` it
exits 1. `table` and `plot` rebuild [story_gravity.csv](../solver/newmath/story_gravity.csv) and the graph. A *miss* is the
largest difference over the states named, a *spread* the largest less the smallest. None is an error bar of a solve.

**For relations.csv:** R083 gains "mean (D − 3)C/(1 − C) = mean g² over a period"; R035 and R098 gain "one count, D 4 to 8";
new: rates of the growing modes against the period (law, D 4 to 6); mass lost per period against growth of an error (refuted).
