# A second reading of the series solver at D = ∞ (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction.

## What was reviewed, and by what

The solver is `solver/inner_conv/ladder_newton.cpp` with its driver `ladder_climb.py`, on `origin/wip/i1326-rule`.
It reports echoing solutions 8 to 11 of the center series at D = ∞. The states here were made with commit 47ee44188.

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
- **Fields.** Values of the fields at points between the center and the light cone, and the field equations there
  by differences in space and time.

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
