# How the rate at the center arrives at the next reversal (#1326)

F = √2 |dφ/d ln T| at the center, t the time in ln T left before the next reversal, l the length of that reversal. The
*fall* is the straight line of arcoth F over 0.15 to 0.6 of the rest; the *climb* is F less the fall. All from stored
solutions (`center_course_table.csv`, the harmonics tables). Status: numerical evidence.

![Six panels: F at D 4 by solution; the climb alone; D 4 to 8 after one time scale; the climb's local rate; predicted and measured time and value of the least rate](../solver/newmath/center_arrival.svg)

**1. One curve at one D: from solution 4 on**, within 5 % (F up to t = 1.5; the climb alone to t = 1, with the base line
only). Largest spread of F at one D, D 3.5 to 10, percent of the median, while every solution compared still climbs:

| from solution | t = 0.3 | 0.6 | 1 | 1.5 | 2 |
|---|---|---|---|---|---|
| 2 | 13.1 | 5.3 | 8.1 | 14.7 | 11.4 |
| 3 | 7.4 | 3.0 | 4.8 | 7.9 | 11.4 |
| 4 | 3.9 | 1.7 | 2.9 | 4.3 | 5.9 |

At t = 3 some least rate is nearer than t; over the whole rest solutions from 4 spread 32.8 %. The climb alone, from 4
at D 3.5 to 5: 4.9, 3.1, 4.7, 10.6 % at t = 0.3 to 1.5, and up to 8.3, 7.6, 13.5, 32.2 % over the four windows of the
line (also 0.2 to 0.6, 0.15 to 0.7, 0.1 to 0.5). In units of l (|F|/T times l, D 3.5 to 7) solutions from 3 spread 0.5,
1.3, 2.3, 7.6 % at 0.3, 1, 3, 12 lengths (3 are t = 0.23 to 0.65, 12 are t = 0.72 to 1.54): no gain.

**2. One curve across D: not near its peak; away from it after one scale of time.** Largest miss in F
against D 4 over D 4.5 to 8, percent, F compared up to t = 2:

| from t | free factor | 2(s − 1) | n/2 | w₀ | growth rate | l | none |
|---|---|---|---|---|---|---|---|
| 0.3 | 10.9 | 21.2 | 11.5 | 33.2 | 31.7 | 52.7 | 47.7 |
| 0.5 | 3.1 | 4.8 | 10.5 | 13.9 | 12.1 | 52.2 | 34.1 |
| 0.8 | 2.3 | 4.8 | 8.6 | 5.0 | 3.7 | 47.2 | 23.4 |

From t = 0.5 the factors are 1.29, 1.61, 1.90, 2.19 at D 5, 6, 7, 8. With D 5 or 6 as the reference the free factor
misses 6.4 or 24.7 % from 0.5, and 2.0 or 3.2 % from 0.8. No scale of time alone joins the peaks: F reaches 5.99, 3.46,
2.31, 1.87, 1.71 at D 3.5, 4, 5, 7, 8. w₀ is taken as a duration. Nothing happens at D 10: the second difference of F
in D is 0.68, 0.43, 0.29 % at D 9, 10, 11.

**3. Exponential: only roughly**, the local rate drifts. Rests of h ≥ 6, D 3.4 to 6. The local rate −d ln(climb)/dt
spans 1.31 to 2.53 at t = 0.5, 1.61 to 1.81 at 1, 1.32 to 1.84 at 1.5, 1.18 to 2.30 at 2. At t = 1 solutions at one D
differ by 0.08 and the window moves it by 0.36. At F = 2 (D 3.4 to 5) it is 1.74 to 1.93. Up to D 4.05 one line holds
ln(climb) within 0.1 over 1.9 units or more (solutions from 4, any window), with rates 0.81 to 1.71; at D 8 and above
never over more than 1.6. The rate is none of 2(s − 1), n/2 or the growth rate at the least rate, and it does not follow
the solution.

**4. It starts at no fixed time, share or size**: the one climb meets each rest's own fall. Over solutions from 3 up to
D 7 the least rate's time before the reversal spreads by 15 to 43 % and its share of the half period by 13 to 53 %, and
the climb there by 112 % or more at its worst D in every window (its share spreads 12 % at most at D 8 to 16). What
works is its own fall plus the climb of the longest rest at that D (a flatter fall shows it further back). From solution
4 at D 3.4 to 5 the predicted time of the least rate is off by at most 0.04 and F by 0.01 (0.04 and 0.05 over the four
windows; 0.07 and 0.05 with solution 3); at D 6, 7 by 0.05 and 0.08. The longest rest's own time is off by 0.43, its
share by 0.58.

**What fails:** solution 2; the peak across D; one exponential (short rests, D 8 and up, the drift); a fixed time, share
or size for the start. The test in 4 fits each rest's own fall; it does not predict the fall.

**Forecast**, committed before the climb was read, was wrong in that it takes solution 4, not 3; l is the worst scale,
not the best; the rate at D 4 is above 1.3 to 1.6; and the start is at no fixed time.

**Commands**, from the root: `python3 solver/newmath/center_arrival.py check` (statements and planted tests);
`one --mutate=shift`, `scales --mutate=level`, `left --mutate=rate`, `begin --mutate=slope`, `planted --mutate=bent`
each exit 1; `write` makes `center_arrival.csv`, `plot` the picture, and `plot --check` compares them.
