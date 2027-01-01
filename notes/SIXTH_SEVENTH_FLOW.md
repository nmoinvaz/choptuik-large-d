# The sixth and seventh echoing solutions from the flow program (#1326)

**Verdict.** In progress. The flow program in double-double decides the period of a solution; in float64 it does not.
Solution 5 at D 7 and solution 4 at D 5 are met to 1×10⁻¹¹ from starts moved by ±0.1 % (section 2). Solution 6 at D 8 and
7.4 is met to 1×10⁻¹² of the stored periods, and at D 8.25 it is 1.8×10⁻⁷ below the stored row, whose own error column is
4.6×10⁻⁷. Raw files: folder `I1326-flow67-dh610` of the second raw-data repository.

## 1. Why float64 does not decide the period

The program closes a half period with a matrix that maps one direction of (H, h) to almost nothing, and the ridge of the
first version forbade that direction, so h stayed at its start. A plain solve in float64 (no ridge, full steps, 28 pieces,
N 20, rtol 1×10⁻¹²) does not converge from a start with h moved by ±0.1 %: solution 5 at D 7 ends at residuals 4×10⁻⁴ to
2×10⁻⁸ and solution 4 at D 5 at 4×10⁻⁵ to 2×10⁻⁴ (`r3/s*_h*.log`).

The singular values of the closing matrix explain it (`r3/cond2_5_7_*.log`, `r3/cond_*.log`, float64 SVD at the stored
state; the smallest values sit at or below the float64 noise of 5×10⁻¹⁵ times the largest, so they are upper bounds):

| case | pieces | T | σ_max | σ_min | κ_h = ‖row h of A⁻¹‖ |
|---|---|---|---|---|---|
| solution 5, D 7 | 14 | 2105 | 78 | 2.8×10⁻¹³ | 3.6×10¹⁰ |
| solution 5, D 7 | 40 | 6804 | 19 | 9×10⁻¹⁵ | 3.4×10¹¹ |
| solution 5, D 7 | 56 | 9518 | 16 | 4×10⁻¹⁴ | 1.1×10¹¹ |

A residual error ε moves h by ε κ_h, so 10⁻¹⁰ in h needs ε near 10⁻²¹. The weakest right vectors are smooth profiles in
the core (X below 0.03) spread over every piece, and they carry h at 0.001 to 0.05. More pieces do not help: σ_min does
not rise. The multipliers of the monodromy of solution 5 at D 7 (1.6×10⁶ down to 4×10³ in modulus) have none near +1, so
the small singular values come from growth of nearby rays, not from a neutral mode. Double-double (1×10⁻³² per operation)
is needed in the residual, the time steps and the grid.

## 2. Known cases

Program: `solver/newmath/flow_period` on the branch `wip/i1326-flow5` in double-double, cfl 5.
The periods below are in `solver/newmath/flow67_periods.csv`, which `flow67_periods.py table` makes from the logs in the raw
folder (`python3 solver/newmath/flow67_periods.py check <raw folder>` exits 0 when they agree). A row is *accepted* when two
grids agree and starts with h moved by at least 1×10⁻³ of the period on both sides come back to it. The error is the spread
of the solves, and never below 1×10⁻¹¹, which is what the time step (cfl 5) sets.

| solution | D | period | error | grids | starts moved | accepted | stored | new − stored |
|---|---|---|---|---|---|---|---|---|
| 4 | 5 | 11.16955146069 | 7.5×10⁻¹¹ | 2 | ±1×10⁻² | yes | 11.16955146069 (pieces, 1.4×10⁻⁷) | −3.6×10⁻¹² |
| 5 | 7 | 8.278286185236 | 5.1×10⁻¹¹ | 2 | +8×10⁻³ only | no | 8.278286184024 (RT, 3×10⁻⁸) | +1.2×10⁻⁹ |

Solution 5 at D 7 is not accepted by this rule: the start moved down by 0.1 % stopped at residual 4×10⁻⁵ in float-sized
steps, and the run that reached the period from below began at a state only 6×10⁻⁴ away. The period agrees with the earlier
8.2782861852458 to 4×10⁻¹¹ (its 28-piece grid 8.27828618523609).

## 3. Solution 6

Fine grid (n0 26, nn 30, nf 22, k 60, 20 pieces) unless a row says second grid (n0 28, nn 36, nf 26, k 64, 24 pieces), cfl 5.
`flow67_periods.csv` lists the rows; the stored period is the best row of `hp/data/solutions_all_D.csv` that the flow
program did not make.

TABLE6

Each error is the spread of the solves of that D, or 1×10⁻¹¹ when the spread is smaller. The last column compares with the
stored period, whose own error is in the stored table. D 8.25 is 1.8×10⁻⁷ below its stored row, inside that row's error of
4.6×10⁻⁷. D 8 and D 7.4 were solved once: they are not accepted by the rule, and agree with the stored periods to 5×10⁻¹³
and −1×10⁻¹², which is inside their stored errors (6×10⁻⁹ and 2.8×10⁻¹¹).

### What made D 7.6 go wrong

Three faults, in the order they appeared.

1. The first `predict` moved the core by c = th, about −0.4. The composed cone series then diverged: the program said
   the start could not be evolved, with a series residual of 15. The fix sets c to the smaller of th and −1, and
   `predict` refuses a start when the series' sum after the shift passes 0.8. With c = −0.3 it refuses, as a control.
   The patch is `solver/newmath/flow_period_predict_core.patch`.
2. With the fix, a walk to D 7.6 from D 7.5 alone, or from three points and a short base, reached a small residual at
   the wrong period: 8.577358 at residual 5.8×10⁻⁶, and 8.5321208 at 6.6×10⁻⁷, 1.4×10⁻⁴ below the stored
   8.532258085112. At D 7.45 the same run gave 8.78886 where the stored curve gives 8.7859. A falling residual does not fix h:
   a rough part of the solution on the past light cone allows nearby periods (R087, R215).
3. The cure is to take D and h from the stored curve and let `predict` move only the fields. The period then wandered
   (8.53219 at the lowest, −6×10⁻⁵ from stored) and came back to the stored value in four steps, and starts moved by
   ±0.1 % and a second grid gave the same period.

D 7.8 went the same way, wandering to 8.2151 (−2.8×10⁻³ from stored) before returning.

## 4. Solution 7

SECTION7

## 5. Relations

RELATIONS
