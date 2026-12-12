# QUADRATIC_FORMULA: a formula for Δ(D) from a quadratic equation

Written 2026-11-19 by a subagent of the coordinator on the Mac, branch `wip/quadratic-formula`. Scripts and their
outputs are in [`solver/quadform/`](../solver/quadform/). The question was Nathan's: look at new ways to find a formula
for Δ(D) "using quadratic base equations", and say whether that gets anything. Restated 2026-12-11 (#1271): the
experiments were made again on that day's table, and each result is quoted for both tables ("Two tables", below).

## Answer

**It gets a better formula at 11 constants, and no new structure. The 24-constant formula fitted on 18 November is not
within the points' errors on the table of 11 December.**

**Two tables.** Every result below was made on `hp/data/delta_all.csv` at commit 459180e6 (18 November, "the 18 November
table") and made again, with the same code, on main of 11 December after D 3.1, 3.1125 and 3.11875 entered at M 512, D
3.2 at M 384, and D 3.35, 3.4 and 3.425 at M 320 ("the 11 December table"). `data/cut_compare.json` is made again
with each new row, and its numbers here include D 3.04335, 3.125 and 3.15 at M 512 and D 3.475 and 3.5 at M 320 (12
December); the refits are of the 11 December table. Where a result is quoted for both, the 18
November one is dated and comes first. The 18 November files are in `solver/quadform/data/table_459180e6/` (`python3
summarize.py --dir=data/table_459180e6` prints them) and the 11 December files in `solver/quadform/data/` (`python3
summarize.py`); section 10 has the commands. The three stored formulas `data/formula_q11.json`,
`data/formula_q11_uniform.json` and `data/formula_q24.json` are the 18 November fits and are not refitted: the
`_refit_1211` files beside them are their refits on the 11 December table. Three things changed between the tables
(#1267, #1271):

- Two rows joined the fit, at D 3.04315 and D 6.875: it has 1237 points to D 67.77 where it had 1235.
- 62 continuation rows at D 26.9 to 39.9 (15 `unconverged`, 42 `check envelope` and 5 `check envelope extrapolated`)
  were given new err_kinds and new err. `algfit.py` read only the err_kinds `check`, `dM` and `dM neighbours`, so it
  dropped them without a message until e3954a30. They are in the fits of both tables.
- The points at D 3.04 to 6.0 were solved again at higher M, which moved their Δ and cut their err. The err of the
  points at D ≤ 6 (49 then, 50 now) was 1.0×10⁻¹⁵ to 5.2×10⁻⁹ on the 18 November table and
  is 1.0×10⁻¹⁵ to 9.1×10⁻¹³ on the 11 December one (σ is err floored at 10⁻¹⁵).

With Δ the root of a quadratic equation whose three coefficients are polynomials in ε = 1/(D − 2), the results are:

| What | Result | The number's kind |
|---|---|---|
| 11 constants, D 4 to 245.64 | 18 November table: every point within 1.8×10⁻⁹, against 5.1×10⁻⁸ for the best rational function with 11 constants on the same points. 11 December table, refitted (2275 points): within 1.9×10⁻⁹, against 5.1×10⁻⁸ | largest miss over the computed points, an interpolation error |
| 24 constants, D 3.04 to 67.77 | 18 November table: every one of 1235 points within 3.04σ (χ²/dof 0.18), where the cut-plane series needs 29. 11 December table, the same constants: 48 of the 50 points at D 3.04 to 6.0 are 11σ to 2.8×10⁴σ off (χ²/dof 1.3×10⁶ over 1237 points), and the 1187 points above D 6 are within 1.33σ | misfit in units of each point's err |
| the same 24 constants, on points they never saw | 18 November table: the 46 quad-double values at D 67.8–73 within 1.1×10⁻¹⁵, the chain to D 245.64 within 2.4×10⁻¹¹ (0.6 of its err). 11 December table: the 55 quad-double values within 1.8×10⁻¹⁵, the chain the same | largest miss on held-out points |
| Δ∞ | 1.64389374513, inside the README's and track C's bars | post hoc, largest planted miss 7×10⁻¹¹ (18 November table) and 3.3×10⁻¹¹ (11 December table), not a calibrated bar |
| a branch point at D = 3 | found from the points alone at D = 2.990 to 3.003 by all 18 forms (18 November table) and at D = 2.993 to 3.010 by all 18 forms (11 December table) | spread over forms |
| the negative D axis, cut or poles | not decided, the planted test failed | — |
| Δ at D = 3 | not determined, 1.40 to 2.03 (18 November table), 1.50 to 2.12 (11 December table) | spread over forms |

Of the three frozen experiments, on the 18 November table A (equal constants, held out) and C (a shorter all-D formula)
pass on the real points, and B (where the branch points are) is not decided. On the 11 December table A passes, C does
not (no form of either class to N = 28 is within 3.47σ on every point), and B is not decided. Three planted expectations
failed on the 18 November table, and section 3 says what that removes and what changed on the 11 December one. One
discrepancy in `hp/data/delta_all.csv` turned up on the way (section 3).

**The 24-constant quadratic is not within the points' errors on the 11 December table.**
Of its 50 points at D 3.04 to 6.0, 48 are beyond 5σ. They are 11σ to 2.8×10⁴σ from the formula,
which misses them by 1.1×10⁻¹⁴ to 1.1×10⁻¹⁰ against err of 1.0×10⁻¹⁵ to 9.1×10⁻¹³.
The largest miss over the 50 is 1.1×10⁻¹⁰ (at D 3.05625) and the largest in units of err is 2.8×10⁴σ (at D 3.06875).
The 1187 points above D 6 are within 1.33σ. Σ(miss/σ)² is 1.5×10⁹ at D ≤ 6 and 115 above it,
so the χ²/dof of 1.3×10⁶ is the points at D ≤ 6. The formula did not change; the points did (above):
its largest miss at D ≤ 6 was 6.9×10⁻¹⁰ (at D 3.72) on the 18 November table.
The 18 November table had 0 points beyond 5σ at D ≤ 6 (the worst was 1.23σ). The same (7, 7, 8) form refitted on the 11
December table (`data/formula_q24_refit_1211.json`) has χ²/dof 2.4×10³ and 428σ: it is not within the err either, and
neither is the cut-plane series refitted with 29 constants (χ²/dof 7.3×10⁴, 3.0×10³σ, section 5).

## 1. Which reading

Three readings were considered. The first two already exist in the repository, so the third was pursued.

1. **Quadratization, then Taylor recursions.** Done. The field equations are exactly quadratic in
   (b, c, G, s, p, m, ω) with two algebraic unknowns ([RT_FORMULATION.md](RT_FORMULATION.md) 5(1)), and Reiterer and
   Trubowitz's form is quadratic from the start. The Taylor recursion in D through the residual, the "quadratic
   recast" of the asymptotic numerical method, is `hp/anm_run.py` ([LARGE_D_LITERATURE.md](LARGE_D_LITERATURE.md)
   2(d)). It gives the chain's series in D at a base, not a formula.
2. **An expansion about the D = ∞ base problem.** Done to second order. [FIRST_ORDER.md](FIRST_ORDER.md) and
   [SECOND_ORDER.md](SECOND_ORDER.md) derive Δ₁ and Δ₂ from the inner problem at 1/n and 1/n², in the truncation to
   M harmonics (M = 5: Δ₁ = 10.402 against the fitted 10.3753, Δ₂ = −50.06 against −49.1685). SECOND_ORDER.md 5
   already tried Δ∞ with Δ₁ and Δ₂ held fixed, and the derived values are too far off to help. The next step there is
   an untruncated first order, which is not a small experiment.
3. **What a quadratic system implies for the form of Δ(D): pursued.** A quadratic system, discretized by a Galerkin
   truncation (RT's Fourier × Chebyshev coefficients), is a set of polynomial equations in the unknowns and in n. By
   elimination, the Δ of such a truncation is an algebraic function of D. Its singularities are poles and algebraic
   branch points, and the generic one on a solution branch is a fold, a square root. The chain's own fold near D 259.9
   is one, with exponent 1/2 to 8.9×10⁻¹⁵ ([LARGE_D_WALL.md](LARGE_D_WALL.md), `hp/fold_mirror.py`). The continuum
   Δ(D) need not be algebraic. The matched approximant class is still the algebraic one, whose first member past the
   rational functions is the quadratic approximant[^shafer] below.

```math
P(\varepsilon)\,\Delta^2 + Q(\varepsilon)\,\Delta + R(\varepsilon) = 0, \qquad \varepsilon = \frac{1}{D-2},
\qquad \Delta = \frac{2R}{-Q + \sqrt{Q^2 - 4PR}} .
```

P, Q and R are polynomials of degrees (p, q, r), with p + q + r + 2 free constants. The repository's formulas are a
rational function of ε (the case P = 0), power series, and a series in a variable with a fixed square-root cut
([FORMULA_FORMS.md](FORMULA_FORMS.md)). Quadratic approximants were used here for the fold (`hp/fold_mirror.py`, M2)
and for the amplitude series ([PADE_FAR_END.md](PADE_FAR_END.md)), not for Δ(D) over all D. A quadratic approximant
finds its own branch points, the zeros of Q² − 4PR, which bears on FORMULA_FORMS.md's open question, a cut or poles on
the negative D axis. It also joins the README's two forms in one: analytic in 1/D at D = ∞, with a square root at a
finite D, as the README's √(D − 3) formula has below D = 4.

## 2. Aim and pass criteria (frozen before any fit of the real points)

Committed before `algfit.py` read a Δ value of `hp/data/delta_all.csv`. The code was developed on the plants only.

**Points.** `hp/data/delta_all.csv`, D ≤ 245.64 (the comparison frontier): kind dd with err_kind check (less the points
`hp/dd_fits_mp.clean` drops on D ≥ 10), dM and dM neighbours, kind qd, kind pinned, and kind chain_fit with err_kind
`fits d10`, `fits d6` and their `interp` rows. σ is `err` floored at 10⁻¹⁵. A D listed twice keeps the row with the
smaller err. The err_kinds of the continuation rows were renamed after this was frozen (`unconverged`, `check envelope`,
`check envelope extrapolated`; every one was `check` on the 18 November table), and the loader has read them since
e3954a30, with the same drop set.

**One code path** for every class: an algebraic approximant Σₖ Aₖ(ε) Δᵏ = 0 of degree d in Δ, fitted by weighted least
squares in Δ (linearized iteration, then Gauss–Newton), in ball arithmetic at 1024 bits. d = 1 with A₁ = 1 is a
polynomial, d = 1 a rational function [L/M], d = 2 the quadratic approximant (p, q, r), the degrees of P, Q, R. N
counts the free constants: L + M + 1, and p + q + r + 2.

**Plants**, on the real D grid with noise N(0, σ), through the same path:

| plant | what it is | singularities |
|---|---|---|
| T_cut | the series of `hp/data/formula_cut.json` | square-root branch points at D = −7 and 3 |
| T_pow | Δ∞ + c (1 − ((D − 3)/(D + 7))^0.3), c set by the slope 10.375 | branch points at −7 and 3, exponent 0.3 |
| T_pole | the README's rational formula | poles at D = −3.2 and −11.0, no branch point |
| T_pole7 | Δ∞ + Σⱼ rⱼ ε/(1 − ε/εⱼ), poles at D = −2, −4, −6, −8, −10, −13, −17, residues 1, 1.5, 2, 2, 1.875, 1.25, 0.75 | seven poles, no branch point |

**A. Equal constants on the README formula's window.** Fit on 4 ≤ D ≤ 30.2, N = 9, 11, 13 (the README formula has
11), under two weightings, 1/σ and uniform. Forms: rational [L/M] with 1 ≤ M ≤ 4 and L ≥ M, quadratic (p, q, r) with
degrees within 3 of each other. Each class enters the form with the smallest in-sample sum of squares, so the
held-out points select nothing. The score is the largest |miss| on the held-out points 30.2 < D ≤ 245.64.

- *Pass A:* the quadratic's score is at most a tenth of the rational's at two or more of the three N, under both
  weightings.
- *Planted expectation:* T_cut passes A, T_pole and T_pole7 do not. T_pow is reported. If a pole plant passes, a pass
  on the real points means a better formula at equal constants and says nothing on cut against poles.

**B. Where the branch points are.** Fit all points 3.04 ≤ D ≤ 245.64 with quadratic forms whose degrees differ by at
most 1, N = 11 to 26. Accept a fit with χ²/dof ≤ 4 and no defect (Q² − 4PR > 0 at every D ≥ 3.04). If none is
accepted, B is not decided. The branch points are the real zeros of Q² − 4PR, mapped to D.

- *Pass B (planted):* on T_cut at least 80% of the accepted fits have a branch point within 0.05 of D = 3 and one
  within 1 of D = −7. On T_pole7, the control, fewer than half do.
- *Real points:* reported as located if the accepted fits' branch points have an interquartile range below 0.05 near
  D = 3 and below 1 on the negative axis.

**C. One short formula for every D.** On 3.04 ≤ D ≤ 67.77, the range of the cut-plane series (29 constants, every
point within 3.47σ), the smallest N at which a form puts every point within 3.47σ with no defect.

- *Pass C:* a quadratic form does it with N ≤ 24. The rational class goes through the same search for comparison.

**Controls that must fail.** `--mutate=root` evaluates the other root of the quadratic, and `--mutate=shift` moves the
held-out D by 0.01. Either must break A's scores (above 10⁻³ and above 10⁻⁵). `selftest` recovers an in-class plant
without noise to 10⁻²⁰, and fails with one planted coefficient scaled by 1 + 10⁻⁶.

**What counts as getting something.** A pass of A or C on the real points is a better formula. A located branch point
in B, with B's plants behaving, is new structure. Anything else is "nothing", reported with the numbers.

## 3. What did not go as frozen

Reported here before the results, because it limits what they mean.

**Amendment 1, the points (made after A's first run on the real points).** At N = 13 every form, rational or quadratic,
missed one held-out row by the same 8.4×10⁻⁸, the quad-double row at D 72.321. Its Δ equals the pinned row's at D
72.320955 to 2×10⁻¹⁶. Seven quad-double rows of `hp/data/delta_all.csv` carry a D rounded to four decimals, the D in
their state file's name, with the Δ of the unrounded D: 67.7422, 71.0622, 71.4622, 71.9482, 72.0619, 72.321 and 72.4303.
Six equal the pinned row beside them in Δ, at a D up to 4.5×10⁻⁵ away, which is up to 8.4×10⁻⁸ in Δ against a quoted err
of 2.4×10⁻²³. The seventh, 67.7422, sits 3×10⁻⁵ from a double-double row, and with it the best scores below D 67.77 stop
at 3.3×10⁻⁹ where they reach 6×10⁻¹¹ without it. The rule added to the loader drops a quad-double row that has another
row within 10⁻⁴ of its D (those seven, 2314 points left on the 18 November table; on the 11 December table it drops one
row, section 9, and 2316 points are left). Every run below, plants included, uses the amended points. The first run is
kept (`data/A_real_before_amendment.json`), and `algfit.py A --data=real --no_amend --table=<the 18 November table>`
repeats it (section 10). The table is not changed here: the rows need their D from the states, which is the
coordinator's to decide.

**Three planted expectations failed** (18 November table).

- *A does not tell a cut from poles.* T_cut was expected to pass and does not (ratios 7.6 and 8.5 under uniform
  weights, against the 10 required). T_pole7, seven poles and no branch point, was expected to fail and passes. So A's
  pass on the real points means a better formula at equal constants, as section 2 said it would in that case.
- *B's planted pass failed.* On T_cut one form of 18 is accepted, and its branch points are at D = 3.0008 and −2.28,
  not −7. So nothing is read from the real fits about the negative axis.
- *No plant passes C.* Their noise is the full quoted σ, so 3.47σ asks for a fit at the noise floor at every one of 1235
  points. The real points scatter by about a third of their σ (χ²/dof 0.12 to 0.18 for every form that fits). C's pass
  on the real points therefore compares two formulas on the same points and the same bar, and no more.

On the 11 December table all three differ:

- *A on T_cut now passes*, as expected (ratios 1.2, 11 and 20 at N = 9, 11 and 13, against the 10 required at two of the
  three). All 211 points of A's window have σ at the floor of 10⁻¹⁵, so the 1/σ and uniform weightings are the same fit
  and every row below has one line. T_pole7 still passes, so A still does not tell a cut from poles.
- *B accepts no form on the real points, T_cut or T_pow* (0 of 18 each; 1 on T_pole, 4 on T_pole7), so its planted pass
  fails again and nothing is read from the real fits about the negative axis.
- *A plant passes C, and the real points do not* (section 4). T_pole7's rational form passes (N = 14, [7/6], 3.38σ).
  T_pow's rational form, which passed at N = 26 on the 18 November table, no longer does at any N to 28, and T_cut never
  did. So "no plant passes C" no longer holds.

**Other discrepancies** (reported, not fixed).

- On the 18 November table 11 pinned rows at D 73.07 to 73.26 lay beyond 5 and up to 48 of their quoted err
  from the 24-constant formula, up to 5.3×10⁻¹³ (`data/table_459180e6/cut_compare.json`), and the quad-double rows up to
  D 73.0 agreed with it to 1.1×10⁻¹⁵. On the 11 December table
  9 pinned rows at D 73.07 to 73.26 lie beyond 5 and up to 44 of their err from it, up to 5.3×10⁻¹³
  (`data/cut_compare.json`), and its 55 quad-double rows up to D 73.0 agree with it to 1.8×10⁻¹⁵.
  Its 190 chain rows at D 75 to 245.64 are within their err on both tables (largest 0.6 of it).
- The stored `hp/data/formula_cut.json` had χ²/dof 543 on the 18 November table and has 4.9×10⁷ on the 11 December one.
  That is known: it was fitted to the tables of commit 437b82a5 (FORMULA_FORMS.md, #765). Refitted on the points with 29
  constants it had χ²/dof 0.18 on the 18 November table and has 7.3×10⁴ on the 11 December one.

## 4. Results of the frozen experiments

Every number is printed by `python3 summarize.py` from the files in `solver/quadform/data/` (the 11 December table) or
by `python3 summarize.py --dir=data/table_459180e6` from those of the 18 November table. The tables below are the 18
November table's, each followed by the 11 December table's.

**A. Equal constants, fitted on 4 ≤ D ≤ 30.2 (210 points on the 18 November table, 211 on the 11 December one), scored
on 30.2 < D ≤ 245.64 (2064 points on both).** The score is the largest miss on points the fit never saw.

| points | weights | N = 9: rational, quadratic, ratio | N = 11 | N = 13 | pass A |
|---|---|---|---|---|---|
| real | 1/σ | 8.7×10⁻⁶, 4.3×10⁻⁷, 20 | 1.1×10⁻⁶, 6.2×10⁻⁸, 17 | 6.5×10⁻⁹, 1.1×10⁻⁹, 6.0 |  |
| real | uniform | 3.2×10⁻⁶, 2.8×10⁻⁶, 1.1 | 3.1×10⁻⁶, 2.9×10⁻⁷, 11 | 7.6×10⁻⁷, 4.0×10⁻⁸, 19 | **yes** |
| T_cut | 1/σ | ratio 20 | 17 | 5.6 |  |
| T_cut | uniform | ratio 1.1 | 7.6 | 8.5 | no (expected yes) |
| T_pow | 1/σ | ratio 60 | 17 | 19 |  |
| T_pow | uniform | ratio 32 | 5.8 | 20 | yes |
| T_pole | 1/σ | ratio 1.8 | 5×10⁻⁵ | 2×10⁻⁴ |  |
| T_pole | uniform | ratio 1.1 | 0.032 | 1×10⁻⁴ | no (expected no) |
| T_pole7 | 1/σ | ratio 6.7 | 18 | 80 |  |
| T_pole7 | uniform | ratio 0.12 | 11 | 23 | yes (expected no) |

The controls fire: with the other root the quadratic scores are 2.0 to 2.8, and with the held-out D moved by 0.01
every score is 9.9×10⁻⁵. The selftest recovers its plant to 10⁻³⁰⁷ and fails at 1.8×10⁻⁷ with one coefficient scaled.

The same on the 11 December table (the 1/σ and uniform weightings are one fit, since every σ of the window is the
floor):

| points | weights | N = 9: rational, quadratic, ratio | N = 11 | N = 13 | pass A |
|---|---|---|---|---|---|
| real | both | 3.4×10⁻⁶, 2.9×10⁻⁶, 1.2 | 3.1×10⁻⁶, 2.9×10⁻⁷, 11 | 7.7×10⁻⁷, 3.8×10⁻⁸, 20 | **yes** |
| T_cut | both | 1.2 | 11 | 20 | yes (expected yes) |
| T_pow | both | 34 | 9.7 | 19 | yes |
| T_pole | both | 1.1 | 3×10⁻⁵ | 4×10⁻⁶ | no (expected no) |
| T_pole7 | both | 6.1 | 43 | 110 | yes (expected no) |

The controls fire on this table too: with the other root the quadratic scores are 2.3 to 2.8, and with the held-out D
moved by 0.01 every score is 9.9×10⁻⁵.

**B. Branch points, all 2314 points 3.04 ≤ D ≤ 245.64 (2316 on the 11 December table), 18 quadratic forms with N = 11 to
25.**

| points | accepted (χ²/dof ≤ 4, no defect) | frozen rule: branch points at 3 and −7 | post hoc: forms with a real branch point in 2.9 < D < 3.04 | where |
|---|---|---|---|---|
| real | 1 of 18, (7,7,7) | 0 | 18 of 18 | 2.9896 to 3.0032 |
| T_cut (truth 3) | 1 of 18 | 0 | 18 of 18 | 2.9892 to 3.0026 |
| T_pow (truth 3, exponent 0.3) | 0 of 18 | 0 | 18 of 18 | 3.0003 to 3.0054 |
| T_pole (no singularity at 3) | 2 of 18 | 0 | 0 of 18 |  |
| T_pole7 (no singularity at 3) | 4 of 18 | 0 | 0 of 18 |  |

On the 18 November table, by the frozen rule B is not decided: the planted pass failed, and one accepted form gives no
interquartile range. Read post hoc, the forms locate a singularity at D = 3 to about 0.01 whenever the truth has one and
report none otherwise, and the real points have one at 2.990 to 3.003. That agrees with what the equations say (at D = 3
the scalar decouples from gravity, README "Relation to published work") and with the README's √(D − 3) formula. It does
not give the exponent: T_pow's 0.3 is located the same way. Δ at that branch point is 1.40 to 2.03 over the 18 real
forms, so Δ(3) stays undetermined. The real branch points on the negative axis move with the form (−2.05 for the
accepted one, −16.3 and pairs near −8.2 in others).

The same on the 11 December table:

| points | accepted (χ²/dof ≤ 4, no defect) | frozen rule: branch points at 3 and −7 | post hoc: forms with a real branch point in 2.9 < D < 3.04 | where |
|---|---|---|---|---|
| real | 0 of 18 | 0 | 18 of 18 | 2.9934 to 3.0103 |
| T_cut (truth 3) | 0 of 18 | 0 | 18 of 18 | 2.9894 to 3.0122 |
| T_pow (truth 3, exponent 0.3) | 0 of 18 | 0 | 18 of 18 | 3.0001 to 3.0052 |
| T_pole (no singularity at 3) | 1 of 18 | 0 | 1 of 18 | 2.9086 |
| T_pole7 (no singularity at 3) | 4 of 18 | 0 | 0 of 18 |  |

By the frozen rule B is again not decided: no form is accepted on the real points or on T_cut, and the best real form,
(8,8,7) at N = 25, has χ²/dof 10.5. Read post hoc, the forms again locate a singularity near D = 3 whenever the truth
has one: the real points have one at 2.993 to 3.010, with Δ there at 1.50 to 2.12, over all 18 forms. But one of the 18
forms fitted to T_pole, which has no singularity at 3, reports a branch point at 2.9086 too, so "report none otherwise"
now has an exception. The real forms' χ²/dof is 10.5 to 8.1×10¹⁴, so none of them fits the points to their err.

**C. One formula for 3.04 ≤ D ≤ 67.77 (1235 points on the 18 November table, 1237 on the 11 December one), every point
within 3.47σ.**

| points | class | first N within 3.47σ | post hoc: first N with χ²/dof ≤ 4, no defect |
|---|---|---|---|
| real | quadratic | 24, (7,7,8) | 24, (7,7,8): 2.76σ, χ²/dof 0.116 |
| real | rational | none to 28 | 28, [21/6]: 10.5σ, χ²/dof 0.868 |
| T_cut | quadratic | none to 28 | 24, (7,7,8): 6.5σ, χ²/dof 1.35 |
| T_cut | rational | none to 28 | 28, [21/6]: 8.61σ, χ²/dof 1.63 |
| T_pow | quadratic | none to 28 | none to 28 |
| T_pow | rational | 26, [19/6] | 26, [19/6]: 3.46σ, χ²/dof 1.01 |
| T_pole7 | quadratic | none to 28 | 14, (4,4,4): 3.68σ, χ²/dof 0.973 |
| T_pole7 | rational | none to 28 | 14, [7/6]: 3.65σ, χ²/dof 0.971 |

On the 18 November table C passes on the real points: 24 constants where the cut-plane series has 29.
All three forms at N = 24 do it (2.76σ to 2.80σ). On T_cut, the real points' twin with full-σ noise, the same form
reaches χ²/dof 1.35 at N = 24 and the rational class needs 28.

The same on the 11 December table:

| points | class | first N within 3.47σ | post hoc: first N with χ²/dof ≤ 4, no defect |
|---|---|---|---|
| real | quadratic | none to 28 | none to 28 |
| real | rational | none to 28 | none to 28 |
| T_cut | quadratic | none to 28 | none to 28 |
| T_cut | rational | none to 28 | none to 28 |
| T_pow | quadratic | none to 28 | none to 28 |
| T_pow | rational | none to 28 | none to 28 |
| T_pole7 | quadratic | none to 28 | 14, (4,4,4): 4.02σ, χ²/dof 1.04 |
| T_pole7 | rational | 14, [7/6] | 14, [7/6]: 3.38σ, χ²/dof 1.08 |

On the 11 December table C does not pass on the real points: no quadratic form to N = 28 puts every point within 3.47σ,
and no rational form does. The (7,7,8) form at N = 24 is 428σ off (χ²/dof 2.4×10³). The three N = 28 quadratic forms
have χ²/dof 0.1 to 0.4 and are 4.6σ to 6.1σ off, and all three have a real-axis defect (Q² − 4PR is not positive at some
D ≥ 3.04). C's criterion was fixed before any fit and is not met, so the pass of section 2 belongs to the 18 November
table. This is a rerun of a frozen experiment on a table that changed after it.

## 5. The formulas (post hoc)

Not frozen experiments. Each was fitted once, by the same code, and its coefficients are in a file that
`formula.py check` evaluates in float64 (with a mutation that must fail).

**Eleven constants, 4 ≤ D ≤ 245.64** (`data/formula_q11_uniform.json`, the 18 November fit; uniform weights, 2274
points, form (2, 2, 5); the refit on the 11 December table has 2275 points and the same form, with other coefficients):

```math
P = -0.643873998937 - 2.93272993527\,\varepsilon - 4.86170957080\,\varepsilon^2, \qquad
Q = 1 + 8.87963443127\,\varepsilon + 17.7111053002\,\varepsilon^2,
```

```math
R = 0.0961027478146 + 4.91656912743\,\varepsilon + 6.32783375532\,\varepsilon^2 + 49.2309999662\,\varepsilon^3
- 70.2779720648\,\varepsilon^4 - 13.3348132752\,\varepsilon^5,
\qquad \Delta = \frac{2R}{-Q + \sqrt{Q^2 - 4PR}} .
```

The largest miss by range, each an interpolation error over the computed points, on the 18 November table. The points'
own err was up to 5×10⁻⁹ below D 8.25, at most 2×10⁻¹⁵ on 8.25–67.77 and up to 4×10⁻¹¹ above:

| D | README formula (11 constants, fitted on 4–30.2 on 2026-10-19) | best rational with 11 constants, [6/4] | quadratic (2, 2, 5) |
|---|---|---|---|
| 4–8.25 | 6.5×10⁻⁹ | 5.1×10⁻⁸ | 1.8×10⁻⁹ |
| 8.25–30.2 | 8.1×10⁻⁹ | 1.8×10⁻⁸ | 6.3×10⁻¹⁰ |
| 30.2–67.77 | 5.8×10⁻⁸ | 4.4×10⁻⁹ | 9.5×10⁻¹¹ |
| 67.77–130 | 6.2×10⁻⁷ | 7.8×10⁻⁹ | 1.6×10⁻¹⁰ |
| 130–245.64 | 1.6×10⁻⁶ | 9.0×10⁻⁹ | 1.8×10⁻¹⁰ |

The two refits saw every point and the README formula saw none above 30.2, so only the two middle columns compare like
with like: 28 times tighter at the worst range. The rational forms tried are [9/1] to [5/5]. With the printed 12 digits
the misses are the same to 1% (`formula.py check --file=data/formula_q11_uniform.json --digits=12`). Its branch point is
at D = 3.003, and it is not meant for D < 4 (2.3×10⁻² there). Its Δ∞, 1.6438937424, is 3×10⁻⁹ below the 24-constant
value: at 11 constants the formula is tighter than its own limit. With 1/σ weights (`data/formula_q11.json`) the same
form is at 3.5×10⁻¹¹ to 1.8×10⁻⁹ above D 8.25 and 7.5×10⁻⁷ below it, and the best rational, [5/5], is comparable above D
8.25 and at 9.2×10⁻⁶ below it.

The refit on the 11 December table (`data/formula_q11_uniform_refit_1211.json`, 2275 points, form (2, 2, 5) again, best
rational [6/4] again; the README formula is the same function on more points):

| D | README formula (11 constants, fitted on 4–30.2 on 2026-10-19) | best rational with 11 constants, [6/4] | quadratic (2, 2, 5) |
|---|---|---|---|
| 4–8.25 | 6.5×10⁻⁹ | 5.1×10⁻⁸ | 1.9×10⁻⁹ |
| 8.25–30.2 | 8.1×10⁻⁹ | 1.8×10⁻⁸ | 6.2×10⁻¹⁰ |
| 30.2–67.77 | 5.8×10⁻⁸ | 4.4×10⁻⁹ | 9.6×10⁻¹¹ |
| 67.77–130 | 6.2×10⁻⁷ | 7.8×10⁻⁹ | 1.6×10⁻¹⁰ |
| 130–245.64 | 1.6×10⁻⁶ | 9.1×10⁻⁹ | 1.8×10⁻¹⁰ |

The worst range is 4–8.25 again, where the quadratic is 27 times tighter than the rational
(the 18 November refit: 28 times). With 1/σ weights (`data/formula_q11_refit_1211.json`) the best quadratic is the form
(3, 2, 4) and the best rational [6/4], and
the quadratic misses by 2.5×10⁻¹⁰ to 2.0×10⁻⁸ from D 4 up and 1.2×10⁻² below it,
the rational by 3.6×10⁻⁹ to 2.7×10⁻⁷ from D 4 up and 7.6×10⁻² below it. On the 18 November table the 1/σ fit was another
form, (2, 2, 5), and the weights of the points at D 3.04 to 6.0 differ.

**Twenty-four constants, fitted on 3.04 ≤ D ≤ 67.77** (`data/formula_q24.json`, form (7, 7, 8), the coefficients there;
fitted on the 18 November table), beside the cut-plane series refitted on the same points (`cut_compare.py`), first on
the 18 November table (1235 points, `data/table_459180e6/cut_compare.json`):

| formula | constants | χ²/dof | largest miss/σ | unseen, D 67.77–130 | unseen, D 130–245.64 |
|---|---|---|---|---|---|
| cut-plane series, K = 23 | 24 | 101 | 117 | 4.8×10⁻¹² | 6.4×10⁻¹¹ |
| cut-plane series, K = 25 | 26 | 7.35 | 40.3 | 5.8×10⁻¹³ | 1.8×10⁻¹¹ |
| cut-plane series, K = 28 | 29 | 0.18 | 3.78 | 2.6×10⁻¹² | 4.0×10⁻¹¹ |
| quadratic (7, 7, 8), in float64 | 24 | 0.181 | 3.04 | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |

In ball arithmetic the quadratic had χ²/dof 0.116 and 2.76σ on the 18 November table (`data/formula_q24.json`; it has
not been evaluated in ball arithmetic on the 11 December table), and float64's rounding adds the rest. On the points
above D 67.77, which it never saw, it is within 1.1×10⁻¹⁵ of all 46 quad-double rows (D 67.8 to 73),
and within 0.6 of the err of all 190 chain rows up to D 245.64 (largest miss 2.4×10⁻¹¹, at D 245.64). Its misses inside
the fit were 6.9×10⁻¹⁰ below D 4, 7.8×10⁻¹¹ on 4–8.25, 5.4×10⁻¹⁶ on 8.25–30.2 and 5.5×10⁻¹⁵ on 30.2–67.77 (the ball
arithmetic's values, `data/formula_q24.json`; float64's are 6.9×10⁻¹⁰, 7.8×10⁻¹¹, 1.3×10⁻¹⁵ and 6.0×10⁻¹⁵).

On the 11 December table (1237 points, `data/cut_compare.json`) the same formula and the cut-plane series refitted on
the new points are:

| formula | constants | χ²/dof | largest miss/σ | unseen, D 67.77–130 | unseen, D 130–245.64 |
|---|---|---|---|---|---|
| cut-plane series, K = 23 | 24 | 2.0×10⁸ | 1.2×10⁵ | 5.8×10⁻⁹ | 2.9×10⁻⁸ |
| cut-plane series, K = 25 | 26 | 7.8×10⁶ | 2.7×10⁴ | 2.1×10⁻⁹ | 1.2×10⁻⁸ |
| cut-plane series, K = 28 | 29 | 7.3×10⁴ | 3.0×10³ | 5.0×10⁻¹⁰ | 3.5×10⁻⁹ |
| quadratic (7, 7, 8), in float64 | 24 | 1.3×10⁶ | 2.8×10⁴ | 6.8×10⁻¹³ | 2.4×10⁻¹¹ |

The cut-plane series refitted to the new points fits them better than the frozen quadratic does
(K = 28: χ²/dof 7.3×10⁴ against 1.3×10⁶) and is not within their err either. Above D 67.77, where neither saw a point,
it is worse, since the quadratic did not move. The quadratic is not within the err of the 48 points of D 3.04 to 6.0
that are beyond 5σ; it is within 1.33σ of the 1187 above D 6. On the points above D 67.77
it is within 1.8×10⁻¹⁵ of all 55 quad-double rows (D 67.8 to 73) and
within 0.6 of the err of all 190 chain rows (largest miss 2.4×10⁻¹¹, at D 245.64). Its misses inside the fit, in
float64, are 1.1×10⁻¹⁰ below D 4, 5.7×10⁻¹² on 4–8.25, 1.3×10⁻¹⁵ on 8.25–30.2 and 6.0×10⁻¹⁵ on 30.2–67.77.
`formula.py check` still passes on the 11 December table: it bounds the miss per range from above by the stored one, and
the misses below D 8.25 are smaller now, so it does not test the fit to the points' err. The misses near 10⁻¹⁵ are
differences of float64 numbers of size 1.6, which come in steps of 2.2×10⁻¹⁶,
so the largest quad-double miss, 1.8×10⁻¹⁵, is 8 steps and is good to about one.

**Δ∞ from the quadratic forms.**

| source | Δ∞ | the bar's kind |
|---|---|---|
| README (48 fits to D 61.03) | 1.643893746 ± 1.5×10⁻⁸ | fit spread, corrected by a planted test |
| track C (1/n series to D 245.64, `hp/data/delta_series.csv`) | 1.6438937452 ± 2.66×10⁻⁹ | series fits |
| quadratic (7,7,7), all points to D 245.64 | 1.643893745128 (18 November table), 1.643893745328 (11 December table) | none calibrated |
| quadratic (7,7,8), points to D 67.77 only | 1.643893745129 (18 November fit, `data/formula_q24.json`), 1.643893744804 (refit on the 11 December table) | none calibrated |
| the 7 quadratic forms with N ≥ 21, all points | 1.643893745012 to 1.643893745128 (18 November table), 1.643893745038 to 1.643893746790 (11 December table) | spread over forms |

On the plants, on the 18 November table, the 24 forms with χ²/dof ≤ 4 return the planted limit within 7.0×10⁻¹¹
(T_cut 7.0×10⁻¹¹ from one form, T_pole7 4.6×10⁻¹¹ from 13, T_pole 2.8×10⁻¹² from 3, T_pow 5×10⁻¹³ from 7). On the 11
December table the 20 such forms return it within 3.3×10⁻¹¹ (T_cut none, T_pole7 3.3×10⁻¹¹ from 14,
T_pole 1.0×10⁻¹³ from 2, T_pow 5.3×10⁻¹² from 4), and the real points have no form with χ²/dof ≤ 4. That is a largest
planted miss with one noise draw per plant, read after the runs, so it is not an error bar. The value assumes Δ analytic
in 1/D, as the README's does. It is *numerical evidence*.

## 6. Does it get anything

- **A better formula: yes at 11 constants, not shown at 24.** At 11 constants it is 28 times tighter than a rational
  function on the same points (27 times on the 11 December table). At 24 constants it did what the cut-plane series does
  with 29 on the 18 November table and predicted the chain to its err; on the 11 December table the 24 constants are not
  within the err of the points at D ≤ 6 (as the refitted cut-plane series is not), and they still predict the chain to
  its err. It evaluates in float64 with one square root.
- **A new exact relation: no.** The form is a fit. That a finite Galerkin truncation of a quadratic system has an
  algebraic Δ(D) motivates the class and proves nothing about the continuum Δ(D).
- **New structure: no.** The branch point at D = 3 was known from the equations and from the √(D − 3) formula. The
  negative axis is not decided, and Δ(3) is not determined.
- **A tighter Δ∞: possibly.** On the 18 November table the forms agreed to 1.2×10⁻¹⁰ and the plants came back within
  7×10⁻¹¹, against a quoted 1.5×10⁻⁸. On the 11 December table the real forms with N ≥ 21 agree to 1.8×10⁻⁹ and none has
  χ²/dof ≤ 4, and the plants came back within 3.3×10⁻¹¹. It needs the planted protocol of `hp/planted_dinf.py` before it
  is quoted (section 9).

## 7. Prior work (proposed entries for notes/LIT_REVIEW.md)

No novelty is claimed. Read for this note: abstracts and bibliographic records only, not the papers.

| Work | What it has | What it does not |
|---|---|---|
| R. E. Shafer, *On quadratic approximation*, SIAM J. Numer. Anal. 11(2), 447–460 (1974), doi:10.1137/0711037 | the quadratic approximant from a power series, "an attractive alternative to Padé approximation if convergence of the Padé approximation is not rapid" (abstract) | fits to points, this problem |
| P. G. Drazin, Y. Tourigny, *Numerical study of bifurcations by analytic continuation of a function defined by a power series*, SIAM J. Appl. Math. 56(1), 1–18 (1996), doi:10.1137/S0036139994272436 | algebraic (Hermite–Padé) approximants built from the series of one solution branch of a nonlinear problem in its parameter, which "reveal solution branches of the underlying problem in addition to the one represented by the original series" (abstract). The closest prior work to section 1's reading 3 | critical collapse, fits to points |
| C. K. Sanathanan, J. Koerner, *Transfer function synthesis as a ratio of two complex polynomials*, IEEE Trans. Autom. Control 8(1), 56–58 (1963) | the reweighted linear least squares for a rational fit, used in `algfit.py` step 1 | — |

In the repository, quadratic approximants already serve the fold (`hp/fold_mirror.py`, M2) and the amplitude series
(`solver/inner_amp/pade_chord_arc.py`).

## 8. Proposed text for the README (not applied)

For "The formula", after the cut-plane series:

> **A shorter form from a quadratic equation.** With Δ the root of P(ε)Δ² + Q(ε)Δ + R(ε) = 0, ε = 1/(D − 2), eleven
> constants reproduce every computed point from D = 4 to 245.64 within 1.9×10⁻⁹, against 5.1×10⁻⁸ for a rational
> function with eleven constants fitted to the same points. It is a fit, not a law
> ([notes/QUADRATIC_FORMULA.md](notes/QUADRATIC_FORMULA.md); quadratic approximants[^n]).

with the footnote Shafer 1974. The 24-constant claim of the earlier proposal (every point from D = 3.04 to 67.77 within
3.04 of its error, where the cut-plane series needs 29) is withdrawn: it held on the table of 18 November and does not
hold on the table of 11 December, where 48 points at D 3.04 to 6.0 are beyond 5σ (section 5). Nothing about the
24-constant form goes into the README until it is fitted to the points of the day. The numbers of the text above are
checked in `check_numbers.py` against `solver/quadform/data/formula_q11_uniform_refit_1211.json` (`quadform_tables`,
which also checks the tables of section 4 and the numbers of sections 3 to 6 that come from `algfit.py`'s and
`formula.py`'s files), and those that come from `cut_compare.json` against it and the 18 November file
(`quadform_cut_compare`).

## 9. Next steps

1. **Calibrate Δ∞.** Run `hp/planted_dinf.py`'s plants T1 to T5, with their junk points, through `algfit.py` with the
   criteria frozen first. If the 10⁻¹⁰ level holds, the README's bar on Δ∞ falls a hundredfold. Decision it informs:
   whether to quote Δ∞ to ten digits.
2. **Fix the seven rows.** Done in main 2a1f83f6: `hp/export_qd.py` rounded D to four places to group the records and
   wrote that key as the row's D. The rows now carry the record's own D (67.742203, ...), where they replace the pinned
   rows of the same D. The 18 November runs predate the fix and use the amendment. With the fixed table
   the loader's rule still drops one row, the quad-double row at D 67.742203, because the double-double row at D
   67.74217 is within 10⁻⁴ of it: the fit has 1237 points and would have 1238 without the rule, and a rerun without
   `--no_amend` does not give the amended results. The rule is no longer needed for that row (its D is now right) and is
   left as it is here.
3. **γ(D).** The same code fits λ = 1/γ. The README's γ formula is rational with 9 constants.
4. **What the 24-constant formula is.** On the 11 December table neither the stored formula nor its refit is within the
   points' errors at D ≤ 6. Whether to fit it again with more constants (C to N above 28, where the three forms at N =
   28 are within χ²/dof 0.4 and have a real-axis defect), or to give the points whose err is only a dM change a floor
   above 10⁻¹⁵ (the dM err is the change from the next lower M, and is the error left past M only if convergence is
   geometric), is not decided here (#1267).
5. **The chain's reference.** `hp/anm_run.py`'s "formula diff" uses the README formula, 1.6×10⁻⁶ off above D 130. The
   24-constant form is within the chain's err there.

## 10. Reproduction

From `solver/quadform`, with the repository's venv. Each command takes 1 to 6 minutes on one core.

```
python3 algfit.py selftest                      # and --mutate=coef, which must exit 1
python3 algfit.py A --data=real --out=data/A_real.json        # also T_cut, T_pow, T_pole, T_pole7
python3 algfit.py A --data=real --mutate=root   # and --mutate=shift: the controls
python3 algfit.py B --data=real --out=data/B_real.json
python3 algfit.py C --data=real --out=data/C_real.json
python3 formula.py fit --N=11 --dmin=4 --weights=uniform --Mmax=5 --out=data/formula_q11_uniform.json
python3 formula.py fit --N=24 --dmin=3.04 --dmax=67.77 --spread=1 --Mmax=0 --out=data/formula_q24.json
python3 formula.py check --file=data/formula_q24.json         # and --mutate=coef, which must exit 1
python3 cut_compare.py
python3 summarize.py
python3 summarize.py --dir=data/table_459180e6          # the tables of the 18 November table
```

The 11 December files are made by these commands, except that the refits of the three formulas go to
`data/formula_q11_uniform_refit_1211.json`, `data/formula_q11_refit_1211.json` and `data/formula_q24_refit_1211.json`
(the `formula.py fit` lines above with these `--out=`, and
`python3 formula.py fit --N=11 --dmin=4 --Mmax=5 --out=data/formula_q11_refit_1211.json` for the 1/σ one; the stored
`data/formula_q11.json` is the same command with `--out=data/formula_q11.json`); the stored `data/formula_q*.json` are
the 18 November fits and `cut_compare.py` and `formula.py check` read them. The 18 November files
(`data/table_459180e6/`) are made again on the table they were made on, which `--table=` reads from a folder (every
`algfit.py`, `formula.py` and `cut_compare.py` command takes it):

```
mkdir -p /tmp/t459180e6 && git show 459180e6:hp/data/delta_all.csv > /tmp/t459180e6/delta_all.csv
python3 algfit.py C --data=real --table=/tmp/t459180e6 --out=/tmp/C_real.json     # data/table_459180e6/C_real.json, but for the secs fields
python3 cut_compare.py --table=/tmp/t459180e6 --out=/tmp/cut_compare.json        # cmp with data/table_459180e6/cut_compare.json
```

`python3 check_numbers.py --full` runs `cut_compare.py` on both tables (the 18 November one from git, with `--table`)
and compares each whole file with the stored one. The 18 November files were made on the Mac and the 11 December files
on x86-64 Linux. Made again on the other platform, every file of the real points and of cut_compare.py gives the same
numbers, and so do the three formulas. The plants' fits of N ≥ 21 are ill-conditioned and move in the last digits, and
one of the plants' B runs differs in a count: on Linux the 18 November table's B on T_pole7 accepts one form fewer than
the Mac's file does (a real-axis defect appears in one fit). The 18 November files are the Mac's.

`algfit.py` reads `hp/data/delta_all.csv`, `hp/data/formula_cut.json` and `solver/data/formula_coefficients.json`, and
on its first run calls `hp/dd_fits_mp.clean` (cached in `data/cleaned_drop.json`). The plants' noise uses the fixed
seed 20261119. The fits and the checks share the loader of the points and nothing else: `formula.py check` and
`cut_compare.py` evaluate the written coefficients in float64 by their own few lines.

[^shafer]: R. E. Shafer, *On quadratic approximation*, SIAM J. Numer. Anal. 11(2), 447–460 (1974),
    doi:10.1137/0711037 (the record and abstract were checked, the paper was not read).
