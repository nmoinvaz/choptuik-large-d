# Second tuned border at D = 4

## Forecast (written before any run of border_second.py, 2027-01-01)

Read before writing this: the section "The domain must reach past the end point" of notes/AIM_TUNE_D4.md and the
three numbers of the task (gap ratio 0.1786, separation 100.15, 6 or 7 half periods). No table of aim_tune_d4.

Programs: the evolution of solver/newmath/family_referee.py (h = d(r phi)/dr on outgoing cones, X = r/R), started
from stored solutions of raw I1326-flow-low-mm5 and I1326-flow-mm5. 2m/r = 1 - gbar/g (checked: solution 1's
largest over its period comes out 0.5326 against the note's 0.53283).

## Test 3, known case: solution 1 times (1+p), double precision

| quantity | forecast |
|---|---|
| the grid error of the map puts the fixed point of the discrete map 1e-7 to 1e-5 from the stored state | p* of that size, not 0 |
| half periods followed on solution 1 after bisection of p to the last bit | 6 (range 4 to 8) |
| ratio of successive u gaps between central zeros | 0.1786 within 0.5 % |
| separation of the two sides per half period | 100.15 within 2 % (range 1 to 4 %) |
| the difference of the two sides | smooth growth from 1e-16 up; a flat floor at 1e-16 to 1e-13 first is possible if the edge at the cone amplifies rounding |
| the control (a flip of the bracket: two sides of equal sign) | must show no smooth growth |

Risk: the notes say an error that is not smooth grows by 1e4 per half period near the cone. If the edge sits on
the cone, double precision may end the run below 3 half periods. Then the edge goes beyond the cone (margin) or the
code goes to double-double.

## Test 4, solution 2 + eps mode, times (1+p)

| start | forecast |
|---|---|
| eps = -1e-3 of mode 2 | a border exists; leaves solution 2 within one half period; 4 to 7 half periods on solution 1 |
| eps = -1e-5 of mode 2 | same border as -1e-3 to within the growth of mode 2 (it is the same unstable manifold); half periods on solution 2 longer by ln(100)/(rate of mode 2 x half period) |
| eps = -1e-4 of mode 3 | border exists; 3 to 6 half periods on solution 1 |
| eps = +1e-3 of mode 2 | border present only with a domain that reaches past the end point (margin > 1); if it passes the end test, 3 to 6 half periods on solution 1 |
| the two sides separate by | 100.15 per half period on solution 1 (within 3 %), the growth of solution 2's mode along solution 2 |
| gap ratio on solution 1 | 0.1786 within 1 % |
| double precision ends before 3 half periods on solution 1 | 35 % probability; then double-double in Rust |

## Cost

One half period on one grid (N = 16): a few seconds in numpy. A bisection of 55 steps over 10 half periods: 1 to 3 h
single process at N = 16. Whole task: 10 h cap; I expect tests 3 and 4 in double by hour 5 and a double-double
decision by hour 6.
