# Is there another echoing solution in four dimensions? A scan over the period (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Scripts: `solver/newmath/period_scan4.py` (the scan, its controls and the tables), `solver/newmath/walk_d.py` (the walk in D
that makes the D = 12 starts), `solver/newmath/plot_period_scan4.py` (the figure). The program is `flow_period` (`ls` mode,
`solver/newmath/flow_period/src/misfit.rs`; its Newton solver is described in [FLOW_PERIOD.md](FLOW_PERIOD.md)). Logs and
states of the runs are in the raw-data repository, folder `I1326-scan4-dh610/`. No sentence here claims that a result is new.

In four dimensions the six discretely self-similar solutions have periods 3.44545, 7.69631, 11.32497, 15.01152, 18.68817 and
22.39173, and no systematic search for others was made. This note scans the period for a seventh.

## 1. What is computed

**The misfit.** Hold the half period $`h`$ fixed. The shooting equations of `flow_period` (the field on a light ray at the
start of each of $`S`$ pieces of the half period, closing after $`h`$ into minus itself) then have one equation more than
unknowns: the time shift of the orbit is a free direction, fixed by a phase row, and $`h`$ is no longer free. The least
closing error over the field is zero only if a solution of half period $`h`$ exists.

```math
\mu(h) = \min_u \frac{\sqrt{S\sum_j \lVert e_j\rVert^2}}{h\,\lVert H\rVert_{\mathrm{rms}}}, \qquad
\lVert H\rVert_{\mathrm{rms}}^2 = \frac1S\sum_j \lVert u_j\rVert^2 .
```

$`e_j`$ is the closing error of piece $`j`$ and $`u_j`$ its start. The norm is the integral $`\int e^2\,dX`$ over the light
ray: Clenshaw-Curtis weights in $`X`$ on the core, $`X\,d\ln X`$ weights on the logarithmic domains, the value at the
series' edge with the weight of that point, and the cone's Taylor coefficients in their own $`\ell^2`$ norm scaled by the
cone's length. It does not depend on the node counts. A forcing $`f`$ that is constant over a piece gives
$`e_j = f h/S`$, so $`\mu`$ is the root-mean-square forcing per unit of $`H`$ that closes the orbit in the time $`h`$, and
it does not change with the number of pieces. It is a minimum over piecewise-constant forcing, so it approaches its limit
from above as $`S`$ grows.

**Rounding floor.** The residual is formed in double-double. At a converged solution the program prints
$`\mu \approx 10^{-17}`$ to $`10^{-18}`$ (table in section 3); a solution converged to the coarse Newton tolerance $`10^{-13}`$
has a floor of about $`10^{-13}`$. The floor quoted for the scan is $`10^{-13}`$.

**The minimizer.** Levenberg-Marquardt over the starts of all pieces at once (multiple shooting, block-cyclic normal
equations formed densely, $`N \approx 1600`$ unknowns at 10 pieces and $`3200`$ at 20), with the exact piece matrices of the
program's linearization. The damping is $`\lambda\,Q^{T}Q`$ in the integral norm, and the phase row enters through a bordered
system. After each linearization the step is repeated on the frozen matrices (chord iterations) and only the residual is
re-evaluated. Each $`h`$ starts from the tangent prediction through the last two minimizers.

**The scan.** From each known solution the minimizer is followed in $`h`$ to both sides in steps of 0.1 (0.4 for solutions
5 and 6, section 4), to 0.4 past the middle between two neighbors, with half periods 0.5 and 12 as the outer limits.
A branch is a chain of local minimizers: it is a search, not a proof that nothing else exists.

**What each number is.** $`\mu`$ on a branch after a step that ended `flat` or `maxit` is an upper bound of the least misfit
at that $`h`$, not the least misfit. Convergence of a least-squares solve at a nonzero residual is linear and slow (a few
tenths of a percent per round at larger $`h`$); it is quadratic only near a zero. `status` in the CSV says which.
No quoted value of $`\mu`$ here is an error bar or an enclosure.
## 2. Checks of the misfit

**Grid independence.** At solution 1, held at $`h = 1.8`$, one step from the solution with the same minimizer:

| pieces $`S`$ | $`\mu`$ | status |
|---|---|---|
| 10 | 1.2470e-3 | maxit |
| 20 | 1.2347e-3 | maxit |

The two differ by 1.0%. Both are upper bounds from unconverged rounds (`r6/s1_c10_branch.log`, `r1/s1_c20_branch.log` in the
raw folder), so the 1% includes the unconverged part.

**Zeros.** `period_scan4.py zero` evaluates the misfit of each solution's own field at its own half period, on the coarse
grid `c20` (n0 14, nn 16, nf 12, k 30, 20 pieces). `verify` exits 1 if a row of kind `zero` has $`\mu \ge 10^{-10}`$ or a period
more than $`2\times10^{-3}`$ from the known one.

| solution | period | $`\mu`$ |
|---|---|---|
@@ZEROS4@@

The coarse periods of solutions 5 and 6 are off the stored ones by 1.4e-4 and 1.2e-3 (section 5 confirms them on finer grids).

**Controls that must fail.** `period_scan4.py selftest STATE --label s1 --grid c10` runs the clean solution and the two
controls, and exits 0 only if the clean run verifies and both controls fail (`r3/selftest.log`):

| run | what is broken | $`\mu`$ | period | `verify` exit |
|---|---|---|---|---|
| clean | nothing | 3.5e-17 | 3.445452 | 0 |
| field | the source 1e-3 too large (`FLOW_FIELD_EPS=1e-3`, default 1e-6) | 2.0e-5 | 3.445452 | 1 |
| label | the period written as 1.01 times the solved one (`--plabel 1.01`) | 3.5e-17 | 3.479907 | 1 |

The field control moves every zero: $`\mu`$ is 2e-5 where the clean run has 4e-17. The label control leaves $`\mu`$ alone and
fails on the period. The selftest itself exits 0.

## 3. What the scan covers

- D = 4, half periods 0.5 to 12 (periods 1 to 24), coarse grid `c20`, steps of 0.1 in $`h`$ (0.4 for the branches of solutions 5
  and 6, and for their outer ends).
- Branches start at each known solution and go both ways to 0.4 past the middle between two neighbors. The ends are
  @@ENDS4@@.
- Each branch is a chain of local minimizers. Between solutions the branches from the two sides overlap over part of the range;
  where they do, the lower of the two is the best known upper bound of the misfit.

What it does not cover:

- A minimizer that falls into another basin than the branch it follows. The branches' misfit is an upper bound of the least
  misfit, not the least misfit, and a narrow well of another solution between two steps would be missed (section 6).
- The fields of D = ∞ and of D = 5 to 7 brought down to D = 4. Not run.
- Blends: one pair (solutions 2 and 3, equal weights) at the middle half period, two clock shifts (`r4/blend.csv`). Not a search.
- Complex solutions, solutions with a different sign structure, and any period above 24 or below 2.

## 4. Results at D = 4

Branch ranges and misfit (`plot_period_scan4.py --dim 4` prints the table from `solver/newmath/period_scan4_d4.csv`):

@@BRANCHES4@@

- No zero was found other than the six. The lowest misfit on any branch away from a solution is @@LOWMIN@@, which is above
  the $`10^{-13}`$ rounding floor by 7 orders of magnitude, but the branches are unconverged upper bounds (statuses `maxit` and
  `flat`), so this is not a lower bound on the misfit.
- Below period 3.445: $`\mu`$ rises steadily as the period falls, from 2e-3 at 3.25 to 1.1e-1 at 1.0. No zero and no dip.
- Between neighbors the lower branch envelope has one maximum: about 4e-3 between solutions 1 and 2, 7e-5 between 2 and 3,
  and a range of 4e-5 to 8e-5 between 3 and 4 and between 4 and 5. Solutions 3 to 6 have far smaller slopes than 1 and 2,
  and their branches zigzag: the minimizer is not converged at the step's round limit, so the zigzag is a property of the
  upper bound and not of the misfit.

![Misfit against period at D = 4](../solver/newmath/period_scan4_d4.svg)

## 5. Zeros confirmed on finer grids

`period_scan4.py confirm` solves for the period with `flow_period solve` from the coarse field with its half period moved by
$`\pm 0.003`$, on grid F1 (n0 20, nn 24, nf 18, k 50, 20 pieces) and F2 (n0 24, nn 28, nf 22, k 60, 30 pieces; the forecast
said "the same with 30 pieces", so F2 is finer still than forecast). `drift_per_residual` is the first Newton step's change of
the half period over the residual it answers, read from the log; it is not multisolver's `WeakPairs::drift`, which `flow_period
solve` does not print. A residual of $`10^{-13}`$ moves the period by about that times the drift.

@@CONFIRM@@

Periods from the two sides agree to the last printed digits. @@CONFIRM_NOTE@@

## 6. Known case at D = 12

The task for this check was: start from solutions 2 and 4 of D = 12 only, and the scan must find solution 3
(period 3.396246, half period 1.698123) without being told. **It did not.** The check failed, and the scan's finding at
D = 4 has to be read with that in mind (section 3).

*Starts.* Solutions 2 and 4 were carried to D = 12 on the coarse grid by `walk_d.py` (solution 2 from its D = 4 state in
steps of 0.1 to 0.8 in D, solution 4 from the D = 8 state of the raw-data repository, `I1326-flow6-mm5/s4flow/g2_8.txt`,
turned onto the coarse grid). Their periods on the coarse grid are 2.90255918 and 3.88109449, against the known 2.902559 and
3.881117 (for solution 4, $`-2.3\times10^{-5}`$). `period_scan4.py verify` passes both zero rows (exit 0). Solution 4's own
field has $`\mu = 1.2\times10^{-12}`$ (status `flat`), not $`10^{-17}`$: the floor at D = 12 is 11 decades, $`10^{-11}`$, not the $`10^{-13}`$ of D = 4.

*What was run* (all `c20`, 20 pieces; `period_scan4_d12.csv`):

| run | from | step in $`h`$ | reached | $`\mu`$ there |
|---|---|---|---|---|
| branch | solution 4, down | 0.08 | $`h`$ = 1.7805 | 0.53 (`flat`) |
| branch | solution 4, down | 0.04 | $`h`$ = 1.8205 | 0.070 (`flat`) |
| branch | solution 2, up | 0.04 | $`h`$ = 1.5713 | 0.66 (`flat`) |
| blend | 2 and 4, weights 0.5 and 0.7, clock shift 0 | none | at $`h`$ = 1.695913 | 4.2 (`flat`) |
| blend | 2 and 4, weight 0.5, the second field with its sign flipped (clock shift 20 of 20 pieces) | none | at $`h`$ = 1.695913 | 3.4 (`flat`) |

Solution 3's half period is 1.698123, 0.0022 above the blends' $`h`$ (the mean of the half periods of 2 and 4).

*Why it failed, as far as the data show.* Solution 4's branch at step 0.04 has $`\mu`$ = 4.3e-3, 1.4e-2 and 7.0e-2 at
$`h`$ = 1.9005, 1.8605 and 1.8205; solution 2's has 2.3e-3, 0.23 and 0.66 at 1.4913, 1.5313 and 1.5713. Both rise as they
approach solution 3, and both stall (`flat`) at 0.12 and 0.13 in $`h`$ from it. At the same $`h`$ = 1.8605 the step of 0.08
ends at $`\mu`$ = 0.12 against 1.4e-2 for the step of 0.04: $`\mu`$ on a branch is an upper bound that depends on the step,
and at D = 12 it depends on it strongly. A blend of the two fields is not near any orbit ($`\mu`$ above 3).

What this shows: at D = 12 a chain of local minimizers in $`h`$ with steps of 0.04 to 0.08 does not reach the solution
between the two it started from, and the two-field blends tried do not either. What it does not show: that no chain
would. The steps were not reduced below 0.04, the minimizer ends each step unconverged, and no other start was tried. Not
run: steps below 0.04, a walk in D of a half-way orbit, starts from fields of other D.

*Consequence.* The scan as built has not been shown to find an unlabeled solution from its neighbors, so its negative result at
D = 4 (section 4) cannot be read as "there is none": it says that no zero was met on the branches followed and on the
few blends tried. At D = 4 the solutions are 1.8 to 2.1 apart in $`h`$ (0.24 at D = 12) and the steps were 0.1 to 0.4.

## 7. Timings and forecast scoring

@@TIMINGS@@

## 8. Not done

@@NOTDONE@@
