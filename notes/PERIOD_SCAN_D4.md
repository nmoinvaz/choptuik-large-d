# Is there another echoing solution in four dimensions? A scan over the period (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Scripts:
`solver/newmath/period_scan4.py` (the scan, its controls and the tables), `solver/newmath/walk_d.py` (the walk in D that
makes the D = 12 starts), `solver/newmath/plot_period_scan4.py` (the figure). The program is `flow_period` (`ls` mode,
`solver/newmath/flow_period/src/misfit.rs`; its Newton solver is described in [FLOW_PERIOD.md](FLOW_PERIOD.md)). Logs
and states of the runs are in the raw-data repository, folder `I1326-scan4-dh610/`. No sentence here claims that a
result is new.

In four dimensions the six discretely self-similar solutions have periods 3.44545, 7.69631, 11.32497, 15.01152, 18.68817
and 22.39173, and no systematic search for others was made. This note scans the period for a seventh.

## 1. What is computed

**The misfit.** Hold the half period $`h`$ fixed. The shooting equations of `flow_period` (the field on a light ray at
the start of each of $`S`$ pieces of the half period, closing after $`h`$ into minus itself) then have one equation more
than unknowns: the time shift of the orbit is a free direction, fixed by a phase row, and $`h`$ is no longer free. The
least closing error over the field is zero only if a solution of half period $`h`$ exists.

```math
\mu(h) = \min_u \frac{\sqrt{S\sum_j \lVert e_j\rVert^2}}{h\,\lVert H\rVert_{\mathrm{rms}}}, \qquad
\lVert H\rVert_{\mathrm{rms}}^2 = \frac1S\sum_j \lVert u_j\rVert^2 .
```

$`e_j`$ is the closing error of piece $`j`$ and $`u_j`$ its start. The norm is the integral $`\int e^2\,dX`$ over the
light ray: Clenshaw-Curtis weights in $`X`$ on the core, $`X\,d\ln X`$ weights on the logarithmic domains, the value at
the series' edge with the weight of that point, and the cone's Taylor coefficients in their own $`\ell^2`$ norm scaled
by the cone's length. It does not depend on the node counts. A forcing $`f`$ that is constant over a piece gives
$`e_j = f h/S`$, so $`\mu`$ is the root-mean-square forcing per unit of $`H`$ that closes the orbit in the time $`h`$,
and it does not change with the number of pieces. It is a minimum over piecewise-constant forcing, so it approaches its
limit from above as $`S`$ grows.

**Rounding floor.** The residual is formed in double-double. At a converged solution the program prints
$`\mu \approx 10^{-17}`$ to $`10^{-18}`$ (table in section 3); a solution converged to the coarse Newton tolerance
$`10^{-13}`$ has a floor of about $`10^{-13}`$. The floor quoted for the scan is $`10^{-13}`$.

**The minimizer.** Levenberg-Marquardt over the starts of all pieces at once (multiple shooting, block-cyclic normal
equations formed densely, $`N \approx 1600`$ unknowns at 10 pieces and $`3200`$ at 20), with the exact piece matrices of
the program's linearization. The damping is $`\lambda\,Q^{T}Q`$ in the integral norm, and the phase row enters through a
bordered system. After each linearization the step is repeated on the frozen matrices (chord iterations) and only the
residual is re-evaluated. Each $`h`$ starts from the tangent prediction through the last two minimizers.

**The scan.** From each known solution the minimizer is followed in $`h`$ to both sides in steps of 0.1 (0.4 for
solutions 5 and 6, section 4), to 0.4 past the middle between two neighbors, with half periods 0.5 and 12 as the outer
limits. A branch is a chain of local minimizers: it is a search, not a proof that nothing else exists.

**What each number is.** $`\mu`$ on a branch after a step that ended `flat` or `maxit` is an upper bound of the least
misfit at that $`h`$, not the least misfit. Convergence of a least-squares solve at a nonzero residual is linear and
slow (a few tenths of a percent per round at larger $`h`$); it is quadratic only near a zero. `status` in the CSV says
which. No quoted value of $`\mu`$ here is an error bar or an enclosure.
## 2. Checks of the misfit

**Grid independence.** At solution 1, held at $`h = 1.8`$, one step from the solution with the same minimizer:

| pieces $`S`$ | $`\mu`$ | status |
|---|---|---|
| 10 | 1.2470e-3 | maxit |
| 20 | 1.2347e-3 | maxit |

The two differ by 1.0%. Both are upper bounds from unconverged rounds (`r6/s1_c10_branch.log`, `r1/s1_c20_branch.log` in
the raw folder), so the 1% includes the unconverged part.

**Zeros.** `period_scan4.py zero` evaluates the misfit of each solution's own field at its own half period, on the
coarse grid `c20` (n0 14, nn 16, nf 12, k 30, 20 pieces). `verify` exits 1 if a row of kind `zero` has
$`\mu \ge 10^{-10}`$ or a period more than $`2\times10^{-3}`$ from the known one.

| solution | period | $`\mu`$ |
|---|---|---|
| 1 | 3.445452 | 4.1e-17 |
| 2 | 7.696308 | 8.5e-18 |
| 3 | 11.324972 | 3.6e-17 |
| 4 | 15.011518 | 4.4e-18 |
| 5 | 18.688300 | 2.1e-18 |
| 6 | 22.390517 | 4.0e-16 |

The coarse periods of solutions 5 and 6 are off the stored ones by 1.4e-4 and 1.2e-3 (section 5 confirms them on finer
grids).

**Controls that must fail.** `period_scan4.py selftest STATE --label s1 --grid c10` runs the clean solution and the two
controls, and exits 0 only if the clean run verifies and both controls fail (`r3/selftest.log`):

| run | what is broken | $`\mu`$ | period | `verify` exit |
|---|---|---|---|---|
| clean | nothing | 3.5e-17 | 3.445452 | 0 |
| field | the source 1e-3 too large (`FLOW_FIELD_EPS=1e-3`, default 1e-6) | 2.0e-5 | 3.445452 | 1 |
| label | the period written as 1.01 times the solved one (`--plabel 1.01`) | 3.5e-17 | 3.479907 | 1 |

The field control moves every zero: $`\mu`$ is 2e-5 where the clean run has 4e-17. The label control leaves $`\mu`$
alone and fails on the period. The selftest itself exits 0.

## 3. What the scan covers

- D = 4, half periods 0.5 to 12 (periods 1 to 24), coarse grid `c20`, steps of 0.1 in $`h`$ (0.4 for the branches of
  solutions 5 and 6, and for their outer ends).
- Branches start at each known solution and go both ways to 0.4 past the middle between two neighbors. The ends are the
  periods 1.0 (half period 0.5) below solution 1 and 24.0 (half period 12) above solution 6; solutions 5 and 6 were run
  with steps of 0.4 and their branches have 3 or 4 points each.
- Each branch is a chain of local minimizers. Between solutions the branches from the two sides overlap over part of the
  range; where they do, the lower of the two is the best known upper bound of the misfit.

What it does not cover:

- A minimizer that falls into another basin than the branch it follows. The branches' misfit is an upper bound of the
  least misfit, not the least misfit, and a narrow well of another solution between two steps would be missed (section
  6).
- The fields of D = ∞ and of D = 5 to 7 brought down to D = 4. Not run.
- Blends: one pair (solutions 2 and 3, equal weights) at the middle half period, two clock shifts (`r4/blend.csv`). Not
  a search.
- Complex solutions, solutions with a different sign structure, and any period above 24 or below 2.

## 4. Results at D = 4

Branch ranges and misfit (`plot_period_scan4.py --dim 4` prints the table from `solver/newmath/period_scan4_d4.csv`):

| branch | points | period range | misfit range |
|---|---|---|---|
| s2s3w0.5q0 c20 | 1 | 9.511 to 9.511 | 4.83e-05 to 4.83e-05 |
| s2s3w0.5q5 c20 | 1 | 9.511 to 9.511 | 2.88e-01 to 2.88e-01 |
| s1down c20 | 14 | 1.000 to 3.445 | 2.08e-03 to 1.12e-01 |
| s1up c20 | 16 | 3.445 to 6.371 | 1.63e-03 to 3.98e-03 |
| s2down c20 | 16 | 4.771 to 7.696 | 5.56e-05 to 5.09e-03 |
| s2up c20 | 15 | 7.696 to 10.311 | 3.21e-05 to 7.22e-05 |
| s3down c20 | 15 | 8.711 to 11.325 | 1.54e-06 to 1.05e-04 |
| s3up c20 | 15 | 11.325 to 13.968 | 4.00e-06 to 3.98e-05 |
| s4down c20 | 15 | 12.368 to 15.012 | 1.47e-06 to 7.55e-05 |
| s4up c20 | 9 | 15.012 to 16.612 | 2.95e-06 to 5.70e-05 |
| s5down c20 | 4 | 16.600 to 18.688 | 7.44e-05 to 1.37e-03 |
| s5up c20 | 4 | 18.688 to 20.600 | 2.93e-04 to 5.11e-03 |
| s6down c20 | 4 | 20.400 to 22.391 | 1.09e-03 to 1.49e-02 |
| s6up c20 | 4 | 22.391 to 24.000 | 4.30e-04 to 4.97e-03 |

| gap (periods) | branches | envelope maximum | at period | local maxima |
|---|---|---|---|---|
| 3.445 to 7.696 | 2 | 3.98e-03 | 4.645 | 1 |
| 7.696 to 11.325 | 2 | 7.22e-05 | 8.696 | 1 |
| 11.325 to 15.012 | 2 | 3.98e-05 | 13.725 | 5 |
| 15.012 to 18.688 | 2 | 7.65e-04 | 17.088 | 3 |
| 18.688 to 22.391 | 2 | 5.59e-03 | 21.191 | 1 |

The first two rows are the blends of solutions 2 and 3 (section 3). Branch rows are upper bounds; the envelope of a gap
is the lower of the two branches that cross it, and its maximum is the best known upper bound of the largest
least-misfit in the gap.

- No zero was found other than the six: no branch point or blend has $`\mu`$ below 2.3e-6 away from a solution (2.3e-6
  at period 14.21, 0.8 from solution 4), and a solution's own field has $`10^{-17}`$ to $`10^{-16}`$. Those 2.3e-6 are
  upper bounds from unconverged rounds (statuses `maxit` and `flat`), not lower bounds of the least misfit.
- Below period 3.445: $`\mu`$ rises steadily as the period falls, from 2e-3 at 3.25 to 1.1e-1 at 1.0. No zero and no
  dip.
- The forecast said one maximum between neighbors. The envelope table above has one local maximum in three of the five
  gaps and 5 and 3 in the gaps 3 to 4 and 4 to 5. In those two gaps the branches zigzag between steps: the minimizer
  ends each step unconverged (`maxit`), and the extra maxima are unconverged upper bounds, so the forecast is neither
  met nor refuted there.
- The slope at a zero falls with the solution's number: the branch point 1 in period from solution 1, 2, 3 (up), 3
  (down), 4 (up) and 4 (down) has $`\mu`$ = 4.0e-3, 7.2e-5, 5.6e-6, 1.0e-5, 2.5e-5 and 5.2e-6.

![Misfit against period at D = 4](../solver/newmath/period_scan4_d4.svg)

## 5. Zeros confirmed on finer grids

`period_scan4.py confirm` solves for the period with `flow_period solve` from the coarse field with its half period
moved by $`\pm 0.003`$, on grid F1 (n0 20, nn 24, nf 18, k 50, 20 pieces) and F2 (n0 24, nn 28, nf 22, k 60, 30 pieces;
the forecast said "the same with 30 pieces", so F2 is finer still than forecast). `drift_per_residual` is the first
Newton step's change of the half period over the residual it answers, read from the log; it is not multisolver's
`WeakPairs::drift`, which `flow_period solve` does not print. A residual of $`10^{-13}`$ moves the period by about that
times the drift.

| solution | grid | period | sides differ by | grids differ by | known period differs by | drift per residual | verdict |
|---|---|---|---|---|---|---|---|
| 1 | F1 | 3.4454524022279 | 1.7e-18 | 6.4e-14 | 6.5e-14 | +5.06, -5.08 | ok |
| 1 | F2 | 3.4454524022278 | 3.8e-19 | 6.4e-14 | 5.3e-16 | +7.62, -7.63 | ok |
| 2 | F1 | 7.6963085225124 | 1.9e-18 | 1.7e-12 | 1.8e-12 | +3.57, -3.56 | ok |
| 2 | F2 | 7.6963085225142 | 5.5e-19 | 1.7e-12 | 4.9e-14 | +5.41, -5.31 | ok |
| 3 | F1 | 11.3249723454238 | 1.7e-18 | 1.9e-11 | 1.8e-11 | +3.11, -3.11 | ok |
| 3 | F2 | 11.3249723454424 | 1.2e-19 | 1.9e-11 | 4.3e-13 | +4.51, -4.50 | ok |
| 4 | F1 | 15.0115190519095 | 1.4e-17 | 3.4e-11 | 3.5e-11 | +2.81, -2.80 | ok |
| 4 | F2 | 15.0115190518753 | 8.2e-18 | 3.4e-11 | 3.4e-13 | +4.21, -4.22 | ok |
| 5 | F1 | 18.6881664271429 | 4.9e-17 | 7.6e-10 | 7.6e-10 | +2.66, -2.79 | ok |
| 5 | F2 | 18.6881664279009 | 3.4e-15 | 7.6e-10 | 9.4e-13 | +3.86, -4.02 | ok |
| 6 | F1 | 22.3917255047796 | 1.9e-15 | 2.2e-08 | 2.2e-08 | +2.22, -2.67 | FAILS |
| 6 | F2 | 22.3917254830049 | 4.8e-14 | 2.2e-08 | 2.3e-12 | +4.62, -3.04 | FAILS |

The table is `period_scan4.py verify solver/newmath/period_scan4_confirm_d4.csv` (`r6/verify_confirm.txt` in the raw
folder). A row is `ok` when the solves from the two sides end at one period to $`10^{-9}`$, the two grids agree to
$`10^{-9}`$, the period is the solution's to $`10^{-9}`$, the drifts have opposite signs and are below 100 in size, and
Newton ended `solved`. Exit 1 if any row fails. Every solve ended `solved` in 2 iterations.

The periods from the two sides of each solution agree to 5e-14 or better on both grids (the largest is solution 6 on F2,
4.8e-14), so what the solve ends at does not depend on where it starts, to that size. The grids do not agree that well:

- Solutions 1 to 5: F1 and F2 differ by 6.4e-14, 1.7e-12, 1.9e-11, 3.4e-11 and 7.6e-10, and F2 is within 1e-12 of the
  stored period in each case, F1 is not (for solution 5, 7.6e-10). F1 is the coarser grid, so the change between grids
  is F1's discretization error.
- **Solution 6 fails the criterion.** F1 and F2 differ by 2.2e-8, more than $`10^{-9}`$. F2 is within 2.3e-12 of the
  stored period, F1 is 2.2e-8 away. So the solution is confirmed on F2 against the stored value, but the forecast's "two
  finer grids agree to 1e-9" is not met for it: F1 is too coarse for solution 6. `verify` exits 1 for this reason, and
  for no other row (`--only 1 2 3 4 5` exits 0, and with `--mutate=period`, which moves one period by 1e-6, exits 1).
- The drift per residual is 2.2 to 7.6 in size on both grids, and it is larger on F2 than on F1 for every solution. A
  residual of $`10^{-13}`$ moves the half period by at most $`10^{-12}`$, far below the grid differences. The signs are
  opposite on the two sides for every row. The two sizes are within 2% of each other for solutions 1 to 4, within 5% for
  solution 5, and 20% (F1) and 52% (F2) apart for solution 6.

These confirm the six known periods on finer grids. They say nothing about a seventh.

## 6. Known case at D = 12

The task for this check was: start from solutions 2 and 4 of D = 12 only, and the scan must find solution 3
(period 3.396246, half period 1.698123) without being told. **It did not.** The check failed, and the scan's finding at
D = 4 has to be read with that in mind (section 3).

*Starts.* Solutions 2 and 4 were carried to D = 12 on the coarse grid by `walk_d.py` (solution 2 from its D = 4 state in
steps of 0.1 to 0.8 in D, solution 4 from the D = 8 state of the raw-data repository, `I1326-flow6-mm5/s4flow/g2_8.txt`,
turned onto the coarse grid). Their periods on the coarse grid are 2.90255918 and 3.88109449, against the known 2.902559
and 3.881117 (for solution 4, $`-2.3\times10^{-5}`$). `period_scan4.py verify` passes both zero rows (exit 0). Solution
4's own field has $`\mu = 1.2\times10^{-12}`$ (status `flat`), not $`10^{-17}`$: the floor at D = 12 is 11 decades,
$`10^{-11}`$, not the $`10^{-13}`$ of D = 4.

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
$`h`$ = 1.9005, 1.8605 and 1.8205; solution 2's has 2.3e-3, 0.23 and 0.66 at 1.4913, 1.5313 and 1.5713. Both rise as
they approach solution 3, and both stall (`flat`) at 0.12 and 0.13 in $`h`$ from it. At the same $`h`$ = 1.8605 the step
of 0.08 ends at $`\mu`$ = 0.12 against 1.4e-2 for the step of 0.04: $`\mu`$ on a branch is an upper bound that depends
on the step, and at D = 12 it depends on it strongly. A blend of the two fields is not near any orbit ($`\mu`$ above 3).

What this shows: at D = 12 a chain of local minimizers in $`h`$ with steps of 0.04 to 0.08 does not reach the solution
between the two it started from, and the two-field blends tried do not either. What it does not show: that no chain
would. The steps were not reduced below 0.04, the minimizer ends each step unconverged, and no other start was tried.
Not run: steps below 0.04, a walk in D of a half-way orbit, starts from fields of other D.

*Consequence.* The scan as built has not been shown to find an unlabeled solution from its neighbors, so its negative
result at D = 4 (section 4) cannot be read as "there is none": it says that no zero was met on the branches followed and
on the few blends tried. At D = 4 the solutions are 1.8 to 2.1 apart in $`h`$ (0.24 at D = 12) and the steps were 0.1 to
0.4.

## 7. Timings and forecast scoring

Times from the CSVs (`seconds` column), on a 20-core machine with a load average of 25 to 30 from other jobs; 1 to 2
threads each.

| item | forecast | measured |
|---|---|---|
| one minimizer step at D = 4, 10 pieces, at $`h`$ = 1.8 | 75 to 140 s | 379 s (c10) at load 25 |
| one minimizer step, 20 pieces, solutions 1 to 4 | 100 to 200 s | 99 to 1663 s |
| one minimizer step, solutions 5 and 6 (step 0.4) | - | 1989 to 4940 s |
| the D = 4 sweep, 127 rows | 40 to 90 min | about 6 h of wall time (27 h of process time) |
| Newton solve of the period, F1 and F2 grids | - | 335 to 1500 s (F1), 233 to 1090 s (F2), from a 1-thread job |
| D = 12 walk, solution 2 (D = 4 to 12) and solution 4 (D = 8 to 12) | 1 to 2 h | 54 min of solves for solution 2 and 80 min for solution 4 after a restart (the first attempts ran at nice 19, see below) |

The first walks and confirm solves ran at nice 19, because the job's `nice -n 10` was applied on top of the parent's:
they got a fifth of a core and one point took 30 to 50 min. `walk_d.py` and `period_scan4.py` now add `nice -n 10` only
when the process is below nice 10 (`os.nice(0)`), and the later runs used 40 to 160 s per point at D = 4 to 8.

*Forecast score* (`out-scan4/forecast.md`, written 2027-01-01 16:34 UTC):

| forecast | outcome |
|---|---|
| zeros at the six known periods and at no other $`h`$ | met: the six zero rows pass `verify`; no row away from a solution is below 2.3e-6 |
| one maximum between neighbors | partly: one in three gaps of five, several in two (unconverged zigzag) |
| no zero below period 3.445, $`\mu`$ rising from solution 1 toward smaller $`h`$ | met: 13 points, rising monotonically from 2.1e-3 to 1.1e-1 |
| D = 12 reaches solution 3 (3.396246) from solutions 2 and 4 | **not met**, section 6 |
| total 5 h of the 8 h | used the 8 h |
| a seventh solution: $`\mu`$ below 1e-10 on two finer grids, solves from both sides agree to 1e-9 | no candidate arose, so the criteria were never applied; they were applied to the six known solutions in section 5 |

The confirm step differs from the forecast in two things: the half period was moved by 0.003 and not 0.001, and the
drift is the printed first-step change of the half period per unit residual, as defined in section 5, not multisolver's
`WeakPairs::drift`. The criterion "the field is not a known solution under the time shift or the sign flip" was not
needed.


## 8. Not done

- **D = 12 solution 3 was not found** (section 6). The scan cannot be shown to find a solution it does not start from.
- The fields of D = ∞ and of D = 5 to 7 brought to D = 4 as starts: not run. Blends: three at D = 4 and three at D = 12.
- Steps of $`h`$ below 0.1 at D = 4 and below 0.04 at D = 12; converged minimizers (statuses stay `maxit` and `flat`);
  the grids F1 and F2 in the scan itself (the scan is on the coarse grid `c20`; F1 and F2 were used for the solves of
  section 5 only).
- Any periods above 24, and D other than 4 and 12.
- Solutions 5 and 6 were scanned with steps of 0.4 in $`h`$ (3 to 4 points per branch): a narrow basin there is not
  excluded at all.
- The plot script's envelope uses log-linear interpolation between the branch points, so it has no meaning inside a
  step.
- The scan is a search over branches of local minimizers and not a proof that there is no seventh solution.

