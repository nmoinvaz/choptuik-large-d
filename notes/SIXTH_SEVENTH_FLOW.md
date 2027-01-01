# The sixth and seventh echoing solutions from the flow program (#1326)

**Verdict.** The flow program in double-double decides the period of solution 6 from D 7.4 to 8.25 and does not decide
that of solution 7. Solution 6 agrees with the stored periods to 2.4×10⁻¹² at D 7.4 to 7.8, and D 7.6 and 8.25 pass the
rule (two grids, starts moved by ±0.1 % come back to the same h; section 3); D 7.4 and 8 were solved from one start
each. Solution 7 at D 9.3 stalls at a residual of 1×10⁻⁷ on the first grid and 4×10⁻⁶ on the fine one, with h undecided
(section 4), and D 11.75 drifts, so its starts converted from the Python states are the limit. Solution 5 at D 7 and
solution 4 at D 5 are met to 1×10⁻¹¹ (section 2). Each ± is the spread of the solves, never below 1×10⁻¹¹, the time
step's error at cfl 5. Raw files: folder `I1326-flow67-dh610` of the second raw-data repository.

## 1. Why float64 does not decide the period

The program closes a half period with a matrix that maps one direction of (H, h) to almost nothing, and the ridge of the
first version forbade that direction, so h stayed at its start. A plain solve in float64 (no ridge, full steps, 28
pieces, N 20, rtol 1×10⁻¹²) does not converge from a start with h moved by ±0.1 %: solution 5 at D 7 ends at residuals
4×10⁻⁴ to 2×10⁻⁸ and solution 4 at D 5 at 4×10⁻⁵ to 2×10⁻⁴ (`r3/s*_h*.log`).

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
the small singular values come from growth of nearby rays, not from a neutral mode. Double-double (1×10⁻³² per
operation) is needed in the residual, the time steps and the grid.

## 2. Known cases

Program: `solver/newmath/flow_period` on the branch `wip/i1326-flow5` in double-double, cfl 5. The periods below are in
`solver/newmath/flow67_periods.csv`, which `flow67_periods.py table` makes from the logs in folder
`I1326-flow67-dh610` of choptuik-large-d-raw2, commit 45307c86 (cloned beside the checkout with
`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`;
`python3 solver/newmath/flow67_periods.py check ../choptuik-large-d-raw2/I1326-flow67-dh610` exits 0 when they agree).
A row is *accepted* when two grids agree and starts with h moved by at least 1×10⁻³ of the period on both sides come
back to it. The error is the spread of the solves, and never below 1×10⁻¹¹, which is what the time step (cfl 5) sets.

| solution | D | period | error | grids | starts moved | accepted | stored | new − stored |
|---|---|---|---|---|---|---|---|---|
| 4 | 5 | 11.16955146069 | 7.5×10⁻¹¹ | 2 | ±1×10⁻² | yes | 11.16955146069 (pieces, 1.4×10⁻⁷) | −3.6×10⁻¹² |
| 5 | 7 | 8.278286185236 | 5.1×10⁻¹¹ | 2 | +8×10⁻³ only | no | 8.278286184024 (RT, 3×10⁻⁸) | +1.2×10⁻⁹ |

Solution 5 at D 7 is not accepted by this rule: the start moved down by 0.1 % ended at residual 4×10⁻⁵ within its
iteration limit, and the run that reached the period from below began at a state only 6×10⁻⁴ away. The period agrees
with the earlier 8.2782861852458 to 4×10⁻¹¹ (its 28-piece grid 8.27828618523609). The rows of solutions 4 and 5 were
made with the build before `cfl` existed (rtol 1×10⁻¹²), and so were D 7.4, 8 (first grid) and 8.25 of solution 6.
Everything made since has rtol 1×10⁻¹⁴ and cfl 5 (column `step_control` of the CSV).

## 3. Solution 6

Fine grid (n0 26, nn 30, nf 22, k 60, 20 pieces) unless a row says second grid (n0 28, nn 36, nf 26, k 64, 24 pieces).
`flow67_periods.csv` lists the rows; the stored period is the best row of `hp/data/solutions_all_D.csv` that the flow
program did not make.

| D | period | error | grids | starts moved | accepted | stored (error) | new − stored |
|---|---|---|---|---|---|---|---|
| 7.4 | 8.87401499861201 | 1.0e-11 | 1 | no | no | 8.874014998613 (2.8e-11) | -9.9e-13 |
| 7.6 | 8.53225808511250 | 1.0e-11 | 2 | +9e-03 -9e-03 | yes | 8.532258085112 (1.9e-10) | +5.1e-13 |
| 7.8 | 8.21789336108232 | 1.0e-11 | 2 | +8e-03 | no | 8.217893361082 (2.7e-09) | +3.2e-13 |
| 8 | 7.92795535629315 | 1.0e-11 | 2 | no | no | 7.927955356294 (6.2e-09) | -8.4e-13 |
| 8.25 | 7.59597908381849 | 1.0e-11 | 2 | +8e-03 -8e-03 | yes | 7.595979080303 (1.1e-07) | +3.5e-9 |

Each error is the spread of the solves of that D, or 1×10⁻¹¹ when the spread is smaller. The last column compares with
the stored period, whose own error is in the stored table. D 8.25 is 3.5×10⁻⁹ above its stored row, inside that row's
error of 1.1×10⁻⁷. D 8 and D 7.4 were solved once: they are not accepted by the rule, and agree with the stored periods
to 5×10⁻¹³ and −1×10⁻¹², which is inside their stored errors (6×10⁻⁹ and 2.8×10⁻¹¹).

### What made D 7.6 go wrong

Three faults, in the order they appeared.

1. The first `predict` moved the core by c = th, about −0.4. The composed cone series then diverged: the program said
   the start could not be evolved, with a series residual of 15. The fix sets c to the smaller of th and −1, and
   `predict` refuses a start when the series' sum after the shift passes 0.8. With c = −0.3 it refuses, as a control.
   The patch is `solver/newmath/flow_period_predict_core.patch`.
2. With the fix, a walk to D 7.6 from D 7.5 alone, or from three points and a short base, reached a small residual at
   the wrong period: 8.577358 at residual 5.8×10⁻⁶, and 8.5321208 at 6.6×10⁻⁷, 1.4×10⁻⁴ below the stored 8.532258085112.
   At D 7.45 the same run gave 8.78886 where the stored curve gives 8.7859. A falling residual does not fix h: a rough
   part of the solution on the past light cone allows nearby periods (R087, R215).
3. The cure is to take D and h from the stored curve and let `predict` move only the fields. The period then wandered
   (8.53219 at the lowest, −6×10⁻⁵ from stored) and came back to the stored value in four steps, and starts moved by
   ±0.1 % and a second grid gave the same period.

D 7.8 went the same way, wandering to 8.2151 (−2.8×10⁻³ from stored) before returning. Its +0.1 % start and its second
grid agree with the first run to 3×10⁻¹³; the −0.1 % start was at residual 3×10⁻⁹ after three steps when the time ran
out, so D 7.8 is not accepted.

## 4. Solution 7

Solution 7 has no flow start. The only states of it are the Python-flow states of the walks (`x7` at D 9.3, M 145, and
at D 11.75, M 97). Each was converted with the element reconstruction of the Python program and saved as a start of
`flow_period`. Nothing here is accepted.

**The conversion.** The reconstruction builds the field on each element from the stored nodes. On element 0 it used the
center series out to the first node, which lies at x = 0.1 for solution 7 and at 0.042 for solution 6. The mismatch at
the next node was 6×10⁶ at D 9.3 and 11.56 at D 11.75, against 7×10⁻⁹ for solution 6 at D 8.25, and the ray of the start
jumped in ln r by ±50. The fault was in the state's reconstruction, not in the ray. The series now covers only x ≤ 0.04,
and the field above it is integrated backward from the node. The mismatch falls to 1.7×10⁻⁷ at D 9.3 and 1.4×10⁻⁶ at
D 11.75. The later elements are integrated from both ends with the same result.

**The start.** `flow_period` cannot evolve these starts with its default cone range (x1 0.2, xs 0.4). With x1 0.1 and xs
0.3 the step stalls at 0.02 to 0.5. With x1 0.05 and xs 0.2 the series residual of the D 11.75 start is 2.8×10⁻³ and
falls to 1.2×10⁻⁵ in one full step.

**D 9.3, first grid (n0 20, nn 24, nf 18, k 50, x1 0.05, xs 0.2, 2 threads).** The stored period is 7.260914408873
(error 5.9×10⁻⁸).

| step | residual | step size | dh asked | period after |
|---|---|---|---|---|
| 0 | 2.1×10⁻³ | 0.125 | −1.1×10⁻⁶ | 7.2609142 |
| 1 | 1.8×10⁻³ | 0.25 | +1.9×10⁻⁵ | 7.2609236 |
| 3 | 6.8×10⁻⁴ | 0.5 | −2.7×10⁻⁵ | 7.2609033 |
| 4 | 3.4×10⁻⁴ | 1 | +8.5×10⁻⁶ | 7.2609203 |
| 5 | 1.15×10⁻⁷ | 0.5 | −4.3×10⁻⁴ | 7.2604912 |
| 6 | 4.6×10⁻⁷ | 1 | +2.4×10⁻⁴ | 7.2609705 |
| 7 | 1.8×10⁻⁷ | 0.01 | +3.1×10⁻¹ | 7.2668734 |

The residual falls to 1×10⁻⁷ and stops there. From step 5 the period moves by 4×10⁻⁴ a step, and at step 7 the Newton
step asks for a change of 0.31 in h for a residual of 1.8×10⁻⁷. The ratio, 1.7×10⁶, is κ_h of the grid: at this residual
h is not decided. The coarse grid cannot decide the period of solution 7 at D 9.3. A cap on the step (`max=0.003`) gave
the same steps up to step 6. The log is `r8/g1/sol_9.3_e.log`.

**D 9.3, fine grid (n0 26, nn 30, nf 22, k 60, 2 threads).** Step 0 is a full step and takes the residual from 2.1×10⁻³
to 4.3×10⁻⁶, where the first grid took five steps to reach 1×10⁻⁷. Then it stalls again:

| step | residual | step size | dh asked | period after | period − stored |
|---|---|---|---|---|---|
| 0 | 2.1×10⁻³ | 1 | +2.4×10⁻⁶ | 7.2609192 | +4.8×10⁻⁶ |
| 1 | 4.3×10⁻⁶ | 0.031 | +3.7×10⁻⁴ | 7.2609422 | +2.8×10⁻⁵ |
| 2 | 4.2×10⁻⁶ | 0.031 | +7.0×10⁻⁴ | 7.2609860 | +7.2×10⁻⁵ |
| 3 | 4.0×10⁻⁶ | 0.016 | +1.7×10⁻³ | 7.2610386 | +1.2×10⁻⁴ |

The residual floor of 4×10⁻⁶ is higher than the first grid's 1×10⁻⁷, and the period walks away from the stored one by
1×10⁻⁴. The start, converted from a float64 state whose own residual is 1×10⁻⁸ per piece, is not a state of this grid.
The residual cannot fall until the fields agree with the closing conditions, and h follows the noise. The log is
`r8/g1/sol_9.3_g.log`.

**D 11.75.** The start's period is 5.443203075 (the state's). Three steps of 0.1 to 0.25 moved it to 5.431 and the solve
was stopped. The start holds the basin no better than D 9.3's.

So the walk down from D 11.75 did not start, and solution 7 has no period from this program. What is needed: a start
that the first grid can follow, for instance from a state with more elements near the center, or the second grid from
the first step.


## 5. Relations

Rows of `relations.csv` that this work bears on, listed for the owner, who edits the table. None is edited on this
branch.

- R215 (conjecture, solution 5 at D 6): holds at solution 6, D 7.4 to 7.8 too. A solve from a start with the period
  1.4×10⁻⁴ off stood at residual 6.6×10⁻⁷ on that wrong period. Suggested wording: "…a solver that damps this direction
  keeps the period it was given, as solution 5 at D 6 and solution 6 at D 7.5 to 7.8 show."
- R202 (numerical evidence, solution 5, D 6 to 7.5): the closing matrix of solution 5 at D 7 has κ_h of 3.6×10¹⁰ to
  3.4×10¹¹ at 14 to 56 pieces in float64, which is the growth R202 names; a residual of 10⁻²¹ would be needed for 10⁻¹⁰
  in h.
- R087: no change. The periods of solution 6 at D 7.4 to 8.25 agree with the stored ones, whose condition it was.
- R046, R047, R011: no change; solution 7 was not reached below D 9.3.

New rows, in the table's columns (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings,
source):

- Echoing period | half period h of solution 5 at D 7 | closing matrix of the flow program in float64 | The smallest
  singular value sits at the float64 noise and κ_h is 3.6×10¹⁰ to 3.4×10¹¹ from 14 to 56 pieces; more pieces do not help
  and the weakest vectors are smooth core profiles | numerical evidence | — | solution 5, D 7, float64 | σ_min are upper
  bounds |
  | notes/SIXTH_SEVENTH_FLOW.md
- Echoing period | periods of solution 6 at D 7.4 to 8.25 | flow program in double-double | They agree with the stored
  periods to 2.4×10⁻¹² at D 7.4 to 7.8 and to 3.5×10⁻⁹ at D 8.25, inside the stored errors | numerical evidence | — |
  solution 6, D 7.4 to 8.25 | error at least 1×10⁻¹¹ | | notes/SIXTH_SEVENTH_FLOW.md
- Echoing period | half period h of solution 7 at D 9.3 | flow program, first and fine grids | The residual stops at
  1×10⁻⁷ (first grid) and 4×10⁻⁶ (fine grid) and the Newton step asks for a change of h that grows, so h is not decided
  | numerical evidence | — | solution 7, D 9.3, first grid
  | one run | | notes/SIXTH_SEVENTH_FLOW.md

