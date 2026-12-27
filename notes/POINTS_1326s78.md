# Solution 7 by the series route, D 14.75 to 50: 20 points (#1326)

Status: numerical evidence. The rows are `hp/data/points_series78.csv`, made by
`solver/inner_conv/points_series78_csv.py` from `solver/inner_conv/data/nodes_seven.csv` (kind `low`) and the logs and
states of the raw folder I1326-1326s78 (`ser7/low`). Each row is the series solver (`ladder_newton_n.cpp` of 645e0ec79,
double-double build) at the M, J and a of its row, a = 0.03 down to D 40, 0.046 to 0.06 below. Solution 7 is followed
down in D from the first node of its family.

A row counts when its M step and its J step are each below 1e-6, the cubic in 1/(D-2) through the four nearest other
rows meets it to 1e-3 (1e-2 at the two ends), and the residual of conv_v.py's equations on its state over the powers
below 30 is below 1e-8. `error` is the larger of the two steps: a step, not a bound. The J step is Delta at J against J
+ 25 % at M 41 (J + 11 % at D 45.05, 42.05, 40, which were made before the 15 % rule), and the M step is the last step
of the M ladder 41, 49, 57, 65, 73.

| D | M | J | a | M step | J step | cubic leave-one-out |
|---|---|---|---|---|---|---|
| 28 | 57 | 400 | 0.052 | 3.8e-8 | 0 | -2.5e-6 |
| 19 | 73 | 1020 | 0.06 | 3.9e-11 | 0 | -9.2e-7 |
| 17 | 65 | 1020 | 0.06 | 3.8e-7 | 1.2e-11 | -1.1e-6 |
| 16 | 73 | 1020 | 0.06 | 5.2e-9 | 3.4e-7 | -1.1e-6 |
| 15 | 73 | 1500 | 0.06 | 3.3e-8 | 1.5e-7 | +8.0e-7 |
| 14.75 | 73 | 1500 | 0.06 | 5.3e-8 | 4.6e-7 | -1.3e-6 (end) |

The M step is the larger of the two at every D from 50 to 17; at D 16, 15 and 14.75 the J step is. A
J step of 0 means two equal doubles. Below D 16 J 1020 fails: at D 15 Delta is 4.2417262457 (J 1020), 4.2409371457 (J
1500), 4.2409372926 (J 1900).
## Checks
- `points_series78_csv.py RAW --check=hp/data/points_series78.csv` exits 0 (20 rows). Its controls `--mutate=jump`,
  `step` and `state` (middle Delta + 1e-2, a J step of 2e-6, a coefficient of the first state times 1 + 1e-6) each exit
  1.
- The second a (a + 0.002, M 41) moved Delta by 0 (D 19), 3.2e-14 (D 18), 1.0e-10 (D 17), 2.8e-7 (D 16), 8.9e-8 (D 15)
  and 8.4e-8 (D 14.75) (`ser7/low/checked41_*.log`). Rows above D 19 have their a tests in `atest*.log`, not tabulated
  here.
- M 33 bends below D 19 and is left out of the rows; M 41 passes D 18.25 to D 13.5 smoothly
  (`ser7/low/march41*.log`), so the bend belongs to M 33's truncation (a reading from two M values, not a proof).
- The three points at M 49 (D 45.05, 42.05, 40) were solved with the earlier exe FAST (before the double-double build);
  their J step is J 270 to 300.
## Not done
No solution 8 or grid row is accepted here (solution 8 went to another machine). No row below D 14.75. No Richardson
step in M, J or a: the rows are the last M, J and a solved. The RT walk was not started.
