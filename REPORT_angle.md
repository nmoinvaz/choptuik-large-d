# angle (#1326): b h < w0 does not survive every window, so it is a matter of the reading

```
largest b h / w0 by solution (1 = the bound)          | under 1 . over 1 !
window      over     k=2    3     4     5     6     7
0.15-0.60   0/404   .58   .72   .80   .87   .92   .95
0.20-0.60   0/420   .51   .71   .77   .81   .83   .86
0.15-0.70   0/404   .40   .63   .72   .79   .82   .76
0.10-0.50  93/374   .77   .92  1.03! 1.11! 1.16! 1.21!
0.15-0.50  73/404   .74   .89   .99  1.06! 1.12! 1.16!
0.20-0.50  49/420   .68   .83   .92   .99  1.04! 1.07!
```
The windows that end at 0.5 break the bound, and the line in arcoth F is straighter on them (median miss 8 to 9 % of
the rise, against 15 % for 0.15-0.6). Numerical evidence.

1. Your numbers reproduce: 404 points, none over w0, largest shares and their D as you gave them. The bound is on the
   signed b h (12 points are below -w0). 19 used points have F <= 1 in the window and no b h at all. 17 of the 404 are
   weak rows; none of the 387 sound ones is over either.
2. The angle itself (largest arcoth F less that at share 0.15) over w0 is at most 0.472 (solution 6, D 3.8), 402 points.
3. Largest share going to 1? Not called 1. From solutions 2, 3, 4 up to 7: power 1.45 to 1.77, geometric 1.03 to 1.07,
   1/k and 1/k^2 1.19 to 1.22. None is 1 or less. On a planted geometric truth of limit 1 the power form reads 1.69, so
   only the geometric one would have caught such a truth. The limit itself is not determined.
4. At fixed D, solutions 3 to 7, middle and half spread of the three forms: D 4 0.80 +- 0.06, D 7 0.95 +- 0.02,
   D 8 1.07 +- 0.07. At D 5 and 6 the values turn down in k and no limit is read.
5. Forecast (committed first, 4194813df): solution 8 at D 9 has b h / w0 = 0.984 +- 0.006, b h = 0.727. The +- is a
   guess at the method's miss. A geometric carrying-on puts solution 9 at 1.003: too close to call.

## Commits (wip/i1326-angle, rebased on origin/main e03814547)
- 9200e3692 coarserow's commit, which main does not have yet
- 4194813df notes: forecast solution 8's rest angle at D 9
- 99ec34724 newmath: hold the angle a rest would turn against one reversal's

## Commands (from the root, out-checks2 python)
| command | exit | decisive line |
|---|---|---|
| center_least.py angle | 0 | 93 points over at 0.1-0.5; nine limits 1.032 to 1.769 |
| center_least.py check | 0 | all three parts |
| center_least.py check --mutate=half, steep, log | 1 each | half: 313 points over; steep: 18; log: limits 1.098 to 27 |
| center_least.py check --mutate=middle, coarse | 1 each | |
| center_least.py write | 0 | 61 rows, center_least.csv unchanged |
| wrap_prose --since origin/main, proof_status_lint, check_links, make_doc_index check, check_la_sites, check_csv_makers | 0 each | |

## Not done
Solution 8 near D 9 is not scored. No picture was added to the repository.

## Forecasts missed
That all three of your windows would keep the bound, and that the angle itself would pass w0 at large D.

## Relations (proposed, no id)
- Reversals and rests,angle a rest would turn (slope of arcoth F per half period),angle w0 of one exact reversal,"Read over shares 0.15 to 0.6 it stays below w0; read over windows that end at 0.5 it passes it. The bound is a matter of the reading. The angle turned from share 0.15 is at most 0.47 w0.",order,numerical evidence,"solutions 2 to 11, D 3.2 to 20","404 points under over 0.15 to 0.6; 93 of 374 over on 0.1 to 0.5",,,notes/CENTER_RINGING.md,
- Center,largest part of w0 that a rest would turn (shares 0.15 to 0.6),solution number k,"It rises with k by shrinking steps and is not shown to stop at 1.",order,numerical evidence,"solutions 2 to 7, each at its own D","0.578 0.715 0.802 0.866 0.915 0.952; limits 1.03 to 1.77, form dependent",,,notes/CENTER_RINGING.md,
No row is refuted. R289 (straight line in artanh(1/F), D 4) should not be read as holding at D 6 to 10: there the line
from 0.15 to 0.6 misses by 15 % of its rise (median, solutions 4 up).

## Findings row (proposed)
numerical evidence: the slope of arcoth F per half period is below one reversal's angle 2 arcoth sqrt(D-1) over shares
0.15 to 0.6 (404 points) but not over 0.1 to 0.5 (93 of 374 over, up to 1.21), so it is no bound by itself.

## Issue comment (proposed)
The slope of arcoth F in a rest stays below the angle of one exact reversal only if the window reaches share 0.6. Over
0.1 to 0.5 it passes it from solution 4 on. The angle actually turned is at most 0.47 of a reversal's.
