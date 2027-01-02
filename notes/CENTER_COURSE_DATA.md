# The course of the field at the center during a rest: the data (#1326)

At the center F = √2 |dφ/dln T| (T the proper time left). A reversal is a zero of F, h is half a period, the share is
the time since the reversal over h. Computed from stored states: everything here is *numerical evidence*.
Script [center_course_table.py](../solver/newmath/center_course_table.py), table
[center_course_table.csv](../solver/newmath/center_course_table.csv): 531 rows, 403 points, F and f at 37 shares, F at 40 times.

1. **artanh(1/F) is the straightest of five quantities at D 4 and 5, not at every D.** At D 3.5 it is 1/F², at D 4.5
   ln(F − 1). At D 6 and 8 the best three are within 7 % of each other.
2. **No D has one curve for all solutions** over shares 0.15 to 0.85 (bar 0.05 in F). From solution 4 up the stored
   neighbors agree at D 8 to 9.5, from 5 at D 10 to 12, from 7 at D 19 and 20; elsewhere only from higher ones or none.
   In the middle, 0.3 to 0.6, every stored pair from solution 4 up agrees at every D.
3. **The line's slope has no established limit.** At D 4 it rises with k and three forms give 1.10 to 1.39.
4. **Before the next reversal the higher solutions follow nearly one curve of time.** After a reversal they do not
   at D 4.

![F at the center at D 4 and 8 against share, against time before and after a reversal, the distance between neighboring
solutions, the line's slope against 1/k, and five candidate straight lines](../solver/newmath/center_course_table.svg)

## The states
- Of 386 solved points of solutions 2 to 11 at D 3.2 to 20, 301 have a stored state and 277 a sound one. 85 have none
  (56 are solution 2 at D 6.16 to 9.5). The table also has 102 flow states of solutions 6 and 7 with no row in hp/data.
- 24 points have weak states only ([center_size.py](../solver/newmath/center_size.py)'s rule). They are in the CSV and
  left out of the results.
- 16 flow files whose solve never reached a residual of 1e-10 are left out. Solution 6 at D 5.5, 5.75 and 7.3 had no
  other state; [center_size.csv](../solver/newmath/center_size.csv) reads all three.
- Error, from two programs at one point (largest relative difference in F, neither weak): 3e-5 or less, except series
  against rt, 1e-3. Against rest_shape.csv: 1.1e-3, or 6e-4 with one reversal moved by a step of its grid.

## The five quantities (largest miss in F of a line, shares 0.15 to 0.60, median over solutions 3 up)
| D | solutions | artanh(1/F) | 1/F | ln(F − 1) | F² | 1/F² |
|---|---|---|---|---|---|---|
| 3.5 | 2 | 0.132 | 0.223 | 0.232 | 0.523 | **0.067** |
| 4 | 4 | **0.039** | 0.096 | 0.090 | 0.271 | 0.071 |
| 4.5 | 4 | 0.058 | 0.043 | **0.039** | 0.125 | 0.067 |
| 5 | 5 | **0.036** | 0.063 | 0.052 | 0.099 | 0.041 |
| 6 | 5 | **0.096** | 0.110 | 0.102 | 0.122 | 0.102 |
| 8 | 3 | **0.068** | 0.075 | 0.070 | 0.080 | 0.072 |

At D 4, solutions 2 to 6: slopes 0.697, 0.814, 1.005, 1.058, 1.092; largest miss in artanh 0.056, 0.015, 0.013,
0.004, 0.003. At D 5 and 6 the slope turns down after solution 5 or 6, so the spread of the three forms there
(0.03 to 0.09) is not an error bar.

## Near the reversals (|difference in F| at equal time, no division by h)
- D 4, before: solutions 4, 5, 6 differ from their neighbor by under 0.05 from time 0.2 to 2 in ln T. Solution 3
  differs from 4 by 0.24 at 0.1 and 0.14 at 0.2.
- After: from time 0.1 to 2, solutions 3 to 6 at D 4 are 0.48 to 0.86 apart, and 3 to 7 at D 6 are 0.12 to 0.25.
- Before a reversal, equal time from it brings solutions closer than equal share does, at every D. After it, share is
  mostly closer below D 5.3 and time above.

## Reproduce
From the repository's root. `RAW`, `RAW2`, `RAW3` are clones of choptuik-large-d-raw, -raw2, -raw3; `BIN` is
`flow_period`, built as in [flow_period/README.md](../solver/newmath/flow_period/README.md).
```sh
python3 solver/newmath/center_course_table.py table --raw=RAW --raw2=RAW2 --raw3=RAW3 --bin=BIN
python3 solver/newmath/center_course_table.py check --raw=RAW --raw2=RAW2 --raw3=RAW3
python3 solver/newmath/center_course_table.py plot --check
```
`cover`, `lines`, `rivals`, `one`, `limits` and `ends` need no clone. All exit 0. Planted faults that exit 1:
`check --mutate=share`, `swap`, `field` and `unsolved`, and `limits --mutate=planted`.
