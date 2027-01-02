# Forecast (#1326), 2027-01-02 12:23 UTC, before any comparison beside D 4.5

Only D 4.5 was compared with solved values while the method was made. There h came out -0.50, +0.04 and +0.74 % off for
solutions 4 to 6, the slope b 0.136, 0.113, 0.090 against 0.137, 0.120, 0.098 where the field is zero. The solved h at D 4
and 5 stand in notes that I had read. They are not used by the program.

Calculated by `ask`, nothing solved put in. F0 is the rate of the center at the moment when the field there is zero.

| D | solution | h | b | F0 |
|---|---|---|---|---|
| 4 | 4 | 7.5288 | 0.1457 | 1.731 |
| 4 | 5 | 9.4737 | 0.1138 | 1.829 |
| 4 | 6 | 11.3409 | 0.0927 | 1.877 |
| 5 | 4 | 5.6523 | 0.1960 | 1.472 |
| 5 | 5 | 6.8716 | 0.1044 | 1.479 |
| 5 | 6 | 8.2208 | 0.0877 | 1.520 |
| 5 | 7 | 9.5875 | 0.0777 | 1.557 |
| 3.4 | 4 | 7.6498 | 0.2296 | 2.222 |
| 3.4 | 5 | 9.9251 | 0.1662 | 2.224 |

Numbered by the place in the list of roots of the constant rate at D 4 and by the nearest stored h of `none` elsewhere.

1. **h within 1.5 % at D 4 and 5,** solutions 4 to 6. At D 4.5 other readings of the same theory move h by up to 1 %.
2. **b within 15 %,** F0 within 0.07.
3. **Mean and least value of F are not given.** The line says nothing about the two ends, where the mean and the least
   value are made.
4. **Steps of h** as differences of these h are worse than the formula for a constant rate: an error of 0.7 % in h is
   4 % of a step. In the limit of long rests the exponent can be followed with b h held. With b h from the table the
   step is longer than that of the constant rate by 3.7 to 5 % at D 3.4, 0.7 to 0.9 % at D 4, 0 at D 4.5, and shorter by
   0.1 % at D 5. I knew the solved steps before (message of 12:14 UTC): +1.9 and +3.3 % at D 3.4, +1.2, +0.9, +1.6 % at D
   4, -0.6 to +0.6 % at D 5. At D 6 and 7 the method has no root and says nothing.

# Second forecast, for all stored solutions from number 4 on, D 3.4 to 5.5, before they are run

Time: that of this commit. Known by now: D 4, 4.5 and 5, rms 0.78 % where the constant rate has 2.11 %, and -0.50 to +1.39 %.

1. rms over all between 0.7 and 1.4 %, that of the constant rate about 2.3 %. In steps 0.03 to 0.07 against about 0.11.
2. More than half, but not all, within 1 %. Every root that is found within 3 %.
3. Some solutions 4 at D 5 and above have no root from the usual starts.
4. h too long at D 3.4 to 3.8, by more with each step toward 3.

# Outcome of both forecasts, and a third, before the third is run

Time: that of this commit.

**First.** At D 3.4 I called the roots solutions 4 and 5. They are 3 and 4, +11 and +7.6 % off: **failed**, worse than
the constant rate. D 4 and 5: held, -0.55 to +1.4 %, but the root of solution 4 at D 5 is not found from the usual start.
**Second.** Two roots missing, rms 2.3 % where the constant rate has 2.8 %: **failed** through D 3.4 to 3.7 and 5.5.

**Cause below D 4.** The line was begun at F = 5, the end of a table. At D 3.4, solution 4, h is off by +7.6, +4.0, +1.7,
+0.6, +0.4 % for beginnings at F = 5, 6, 8, 12, 20. The sum has a natural beginning: the line enters there the region
between the two light cones of the point O. That lies at F = 6 to 12, where the integrand is 10^-4 of its largest
value. The stop was the second choice. Now it is the one of six at which the closing part is least.

**Third forecast.** The program was changed after the misses were seen. D 4 and 4.5 were used (rms 0.69 %, constant rate
1.99 %), and three readings at D 3.4 and 3.7 were seen. For all other D from 3.4 to 4.9, solutions 4 and up: rms below 1.2 %,
each within 2 %, and better than the constant rate in nine of ten. Solution 3 within 4 %. Above D 5.2 it fails: the
rate falls below that at which the core's tail stops to oscillate soon after the field's zero, so the closing part is not
small.

# Fourth forecast, for solutions that no version of the program has been compared with

Time: that of this commit. The program is final now, only its table in F reaches higher below D 3.4. Solutions 3 and 4 at
D 3.15 to 3.35, solution 5 at D 3.4 and 3.45. Their periods are in the repository or were told to me. Calculated so far:
D 3.35, solutions 3 and 4, h 6.8710 and 9.3178; D 3.2, 7.1975 and 9.8350.

Too short by 1.4 to 2 % (solution 3), 0.7 to 1.4 % (4) and 0.3 to 0.8 % (5), as it runs on from D 3.4 to 3.7. The
constant rate is too long by 4 to 6, 3 to 5 and 2 to 3.5 %.

The third forecast held for D up to 4.9: rms 0.9 %, all within 1.3 %, solution 3 within 2.8 %. Its last sentence
**failed:** above D 5.2 the rows come out within 1.5 % too.
