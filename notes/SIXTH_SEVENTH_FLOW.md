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

Program: `solver/newmath/flow_period` on the branch `wip/i1326-flow5`.

To be filled.
