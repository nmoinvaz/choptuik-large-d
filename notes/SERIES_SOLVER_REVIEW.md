# A second reading of the series solver at D = ∞ (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction.

## Verdict

Solutions 6 to 11 hold, as numerical evidence. A second program converges on each one from the solver's state and
finds the field equations satisfied, at D = ∞ and at D = 1000. No error was found in the solver's equations or in its
recursion. Three values of Δ in the table of the reviewed commit are less accurate than their digits suggest. Nothing
here is a proof, and nothing excludes a further solution between these.

| solution | Δ | verdict | the table of 47ee44188 |
|---|---|---|---|
| 6 | 1.16941764478512 | holds | agrees to 1×10⁻¹⁴ |
| 7 | 1.1192519034447 | holds | agrees to 1×10⁻¹³ |
| 8 | 1.07571925557 | holds | agrees to 4×10⁻¹¹ |
| 9 | 1.0374245032 | holds | off by 5×10⁻⁸ (M = 33) |
| 10 | 1.003357826 | holds | off by 3×10⁻⁷ (M = 33) |
| 11 | 0.97276694 | holds | off by 9×10⁻⁸ (M = 33) |

## What was reviewed, and by what

The solver is `solver/inner_conv/ladder_newton.cpp` (last in 645e0ec79) with its driver `ladder_climb.py`, on
`origin/wip/i1326-rule`. It reports echoing solutions 8 to 11 of the center series at D = ∞. The states here were made
with commit 47ee44188, and the review is of that commit. Main has since taken a later version of both files (read here
at 64a117205).

The second program is [series_state_check.py](../solver/inner_conv/series_state_check.py). It was written from
[proof/A_all.md](../proof/A_all.md) 1 and 2 and [CONVERGENT_SERIES.md](CONVERGENT_SERIES.md) 1 to 3. The author's
files were first opened after its commit 3258e1f8c (2026-12-25 19:39 UTC). Its later parts read the solver's state
files, so they share the file format and the variable v = u/(u + a) with it, and no code.

## What the second program does

It reads the coefficients of a state and forms everything else itself, in python-flint at 300 bits.

- **Residual.** Y and Z are the state's, cut at M harmonics and J powers. c and E are formed from their own
  equations up to 3M harmonics and 20 powers past J, and both equations are taken with every product in full. The
  part at powers up to J and harmonics up to M is what the solver meant to set to 0. The rest is what it dropped.
- **The solver's cut.** `as_cut` repeats the solver's truncation with the second program's own polynomials. It is
  zero up to rounding on a converged state.
- **Newton step.** Its own recursion in the power and its own elimination, at 900 bits, on a larger cut.
- **Fields.** Values of the fields at points away from the center, at finite D out past the light cone, and the field
  equations there
  by differences in space and time.

## Tests of the second program

- **Planted.** For a closed-form Y the program's defect of the first equation is compared with a quadrature that shares
  nothing with it. They differ by 5×10⁻²⁹ in u and 1×10⁻³⁰ in v. With one coefficient changed (`--mutate=coef`)
  they differ by 2×10⁻¹³ and the check fails (exit 1).
- **Solutions 1 and 2.** Its Newton step at M = 25 from the solver's M = 17 state gives Δ = 1.643893745125357513734
  for solution 1 and 1.49602278100773 for solution 2. These differ from the certified values by 1.1×10⁻²⁰ and
  7×10⁻¹⁵.
- **One coefficient changed by 10⁻⁹** in solution 6 at M = 33 raises the residual of the solver's cut from 2×10⁻²⁶ to
  6×10⁻⁸ (`residual --tol 1e-18 --mutate=coef`, exit 1; unchanged state, exit 0).
- **A wrong linearization** (`newton --mutate=jacobian`) makes the steps 3×10⁻¹³, 2×10⁻¹⁶ and 7×10⁻¹⁹, which do
  not square (exit 1).
- **A factor 2 in one product** (`fields --mutate=product`) gives defects of 0.02 to 0.5 at D = ∞ and of 1.2 in the
  momentum equation at D = 1000 (exit 1 both).

## The dropped part

[series_state_residual.csv](../solver/inner_conv/data/series_state_residual.csv) holds one row for each state. The
norm is Σ |r| ρ^j over the coefficients, divided by the same sum for Y, at ρ = 0.25 in v. Both equations are zero up
to rounding in the solver's own cut (`as_cut` at most 2×10⁻²⁰ on all 31 states).

The largest dropped part is in the harmonics above M. It is shown here for the first equation:

| solution | M = 17 | M = 21 | M = 25 | M = 29 | M = 33 | factor per 4 harmonics |
|---|---|---|---|---|---|---|
| 6 | 4.8e-5 | 3.5e-6 | 2.5e-7 | 1.8e-8 | 1.2e-9 | 13.5 to 14.4 |
| 7 | 6.0e-5 | 4.7e-6 | 3.5e-7 | 2.6e-8 | 1.9e-9 | 12.8 to 13.8 |
| 8 | 1.7e-4 | 1.7e-5 | 1.6e-6 | 1.4e-7 | 1.3e-8 | 10.3 to 11.1 |
| 9 | 2.0e-4 | 2.0e-5 | 1.9e-6 | 1.8e-7 | 1.7e-8 | 10.1 to 10.8 |
| 10 | 2.3e-4 | 2.3e-5 | 2.3e-6 | 2.2e-7 | 2.1e-8 | 9.8 to 10.6 |
| 11 | 2.5e-4 | 2.6e-5 | 2.6e-6 | 2.6e-7 | 2.5e-8 | 9.7 to 10.4 |

The factor grows with M in every row, and the second equation behaves the same way. The residual at harmonics up to M,
which the solver's projection is meant to remove, falls by 10 to 17 for each 4 harmonics. The powers above J are
10⁻⁵⁴ or smaller at ρ = 0.25.

This norm is much larger than the error of the fields at the points used below. At v = 0.25 on solution 6 at M = 33
the pointwise defect is a few times 10⁻¹⁶ of the largest term. The coefficients of the dropped harmonics alternate in
sign from power to power, so they cancel at positive v and add at negative v.

The effect of J is smaller than that of M. Raising J by 30 at M = 33 moves Δ by 1×10⁻¹⁴ for solution 6 and by
3×10⁻⁹ for solution 11 ([series_state_count.csv](../solver/inner_conv/data/series_state_count.csv)).

## The fields at D = ∞

The equations are checked in (ξ, θ) by central differences on 20 points, out to u = a v/(1 − v) with v = 0.25, 0.5
and 0.75. The last of these is past the radius of convergence in u, where only the series in v converges. All six
states at M = 33 pass. The worst defect, relative to the largest term, is 1.8×10⁻¹² for the two wave equations and
4.7×10⁻¹³ for c ([series_state_fields.csv](../solver/inner_conv/data/series_state_fields.csv)). The radius in v,
from a root test, is above 1 for all six: 1.045 for solution 6 down to 1.012 for solution 11. A radius above 1 covers
all u ≥ 0.

At D = ∞ the factor 1 − 2m/r is 1, and the past light cone, at u = x²/n with x near 1, falls on u = 0. So these
points test the fields, not the cone. The cone is tested at finite D.

## The cone, at D = 1000

The second program solves finite D in v as well. Its states at D = 1000 are at M = 17. Those of solutions 6 to 8 come
from the D = ∞ states. For 9 and 10 that start did not converge, so 9 to 11 went through D = 4000 and 2000.

The fields are formed with the metric, and all the field equations are taken by differences at points out to 1.05 times
the radius of the light cone ([series_state_fields_D1000.csv](../solver/inner_conv/data/series_state_fields_D1000.csv)).
The cone lies inside 0.09 of the radius in u. The ray that bounds it closes after a period to 2×10⁻¹⁰, and 1 − 2m/r is
at least 0.9999.

| solution | M | Δ | Hamiltonian | slicing | momentum, wave | cone / radius |
|---|---|---|---|---|---|---|
| 6 | 17 | 1.203959 | 1.9e-18 | 1.2e-15 | 4.8e-7 | 0.053 |
| 6 | 25 | 1.203863 | 1.3e-25 | 1.3e-22 | 5.5e-11 | 0.056 |
| 7 | 17 | 1.15716 | 5.4e-18 | 3.4e-15 | 7.4e-7 | 0.060 |
| 8 | 17 | 1.11662 | 1.3e-17 | 8.1e-15 | 1.0e-6 | 0.068 |
| 9 | 17 | 1.08105 | 2.5e-17 | 1.7e-14 | 1.4e-6 | 0.075 |
| 10 | 17 | 1.04958 | 4.5e-17 | 3.1e-14 | 1.8e-6 | 0.082 |
| 11 | 17 | 1.02165 | 7.5e-17 | 5.3e-14 | 2.2e-6 | 0.090 |

The momentum and wave defects are those of the cut: from M 17 to 25 they fall by a factor 9000 for solution 6. Its Δ
moves by 1×10⁻⁴ between the two, so the digits of Δ for the M = 17 states are not all correct.

Δ at D = 1000 is above its value at D = ∞ by 0.035 for solution 6 and by 0.049 for solution 11, and the difference
rises evenly between them. So each state is the continuation of its own D = ∞ solution.

## The independent value

One Newton step of the second program on M + 8 harmonics, from the solver's state at M and then from its own. The table
gives the change of Δ at each step ([series_state_newton.csv](../solver/inner_conv/data/series_state_newton.csv)).

| solution | M 25 → 33 | M 33 → 41 | M 41 → 49 | J + 30 at M 33 | Δ |
|---|---|---|---|---|---|
| 6 | 4.5e-7 | 2.6e-10 | 9.3e-14 | 1.3e-14 | 1.16941764478512 |
| 7 | 3.5e-7 | 1.0e-9 | 6.9e-13 | 1.3e-13 | 1.1192519034447 |
| 8 | 5.9e-6 | 2.5e-8 | 2.4e-11 | 7.4e-12 | 1.07571925557 |
| 9 | 4.7e-6 | 4.6e-8 | 1.4e-10 | 9.8e-12 | 1.0374245032 |
| 10 | 1.1e-5 | 3.5e-7 | 1.1e-9 | 3.1e-10 | 1.003357826 |
| 11 | 3.1e-5 | 8.7e-8 | 3.6e-9 | 3.1e-9 | 0.97276694 |

Δ is the value after the step to M = 49. Its digits are those that the last step and the J shift leave. These are
differences between cuts, not bounds: Δ does not approach its limit monotonically in M.

The table `data/ladder_law_states.csv` of 47ee44188 gives solutions 9, 10 and 11 at M = 33. Those values are off by
5×10⁻⁸, 3×10⁻⁷ and 9×10⁻⁸. The table now on main holds values at M = 41 for them, which differ from the M = 49 values
here by at most 5×10⁻⁹.

## Are 1 to 11 all different, and in order

They are all different: from each solution to the next Δ falls, and ω and |Y₀₁| rise
([series_state_count.csv](../solver/inner_conv/data/series_state_count.csv)).

The extrema of the scalar field at the center do not number them. All eleven have exactly one extremum over half a
period. The third harmonic over the first does order them, rising from 0.055 to 0.120, and the fifth from 0.0031 to
0.0161.

The step of ω from one solution to the next is 0.378, 0.336, 0.303, 0.277, 0.257, 0.241, 0.227, 0.216, 0.206 and 0.197.
It falls smoothly. A member of this sequence left out would show as one step about twice its neighbours, and none does.

Nothing here excludes a gap. A solution that does not belong to this smooth sequence would not be found, because the
driver starts from an extrapolation and refuses a far root. I did not search between neighbours and did not repeat
the winding count.
A later commit of the branch (f2ef77831) numbers each solution by the turns of a phase of the author's law; I did not
review it.

## The solver line by line

Line numbers are those of commit 47ee44188.

**The equations and the linear system.** The recursion, the products and the tangent products agree with A_all 1 at
e = 0 in the variable v. The angle grid has G = (3M + 5)/2 points on half a period (line 140), more than the
(3M + 3)/2 that a product of two cut fields needs, so no product is aliased. No error was found here.

**What can go wrong without a message.**

1. `add`, `mac` and `take` (lines 35 to 46) do not check for overflow. `take` drops the top limbs of a product. The
   only guard (line 155) looks at the last row, J + 1, of the homogeneous parts. The particular part and the earlier
   rows are not looked at.
2. A zero pivot in the elimination (lines 156 to 158) gives inf or NaN, which `mpfr_get_z` turns into 0. The system
   would have to be singular exactly.
3. The stop test (line 166) is on the step of Y only: max |dY| < 10⁻¹⁸, absolute. The step of Z, the step of ω and
   the residual are not tested. The residual printed (line 149) is divided by 1 + 2k and is used by nothing.
4. When the guard of line 155 or the step bound of line 166 ends the run, OUT is still written and looks like a state.
   The exit code 1 and the words "no convergence" are the only signs. The driver does test the exit code and keeps a
   file only on 0 (`ladder_climb.py`, lines 65 to 68).

A later commit (5049c4ce7) writes no file without convergence, which answers item 4, and requires the end residual to be
below 10⁻¹², which covers part of item 3. I read its diff and did not run it. It is not on main, where the solver still
writes OUT without convergence and stops on the step of Y alone. I did not review the other later changes of the solver.

**What the driver's own checks do not cover.**

1. `residual` (lines 191 to 195) calls `conv_v.py`, which solves the same cut system. It takes the residual only for
   powers up to J and harmonics up to M, divided by the diagonal factor. It cannot see what the cut drops.
2. `walk` starts solution n at a quadratic extrapolation from n − 3 to n − 1 and refuses a root farther than 0.2 of a
   step from it (line 120). By construction it does not find an unexpected root between two solutions.
3. The Broyden loop (lines 113 to 115) can end after 12 steps without converging and without a message. The free solve
   that follows has its own test.
4. `count` accepts a change of the argument of g of up to 3 rad after five bisections (lines 224 and 225). It prints
   the largest step, which the reader has to look at before trusting the winding number. It also counts only inside
   the strip of the chosen width.
5. `order` (lines 58 to 61) chooses J. Nothing chooses M.

**Earlier commits.** The driver before 47ee44188 could return a listed solution as a new one, with exit 0: the run
logged in `climb8.log` asked for solution 8 and ended at ω = 5.613164538768, which is solution 7. The newest driver
refuses that (lines 118 and 119).

**The tolerance that matters.** No tolerance in the solver hides an error of the cut system that was seen here. The
error of the cut itself, in M, is much larger than the solver's tolerance and is not measured by any of its tests.

## Not done

- No search for a solution between neighbours, and no winding count.
- The fields at D = ∞ were checked on the M = 33 states only.
- Finite D was checked at D = 1000 only, at M = 17 (M = 25 for solution 6).
- Solutions 12 and above were not checked.
- Changes to the solver after 47ee44188 were not reviewed.
