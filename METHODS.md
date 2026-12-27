# Methods: how the points are computed and checked

The results are in the [README](README.md). This file holds how its points are computed and how the solver is
checked.

## The solvers in brief

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

Choptuik's solution is computed as a periodic boundary-value problem in self-similar variables. An f64
solver in [`solver/`](solver/), with a Rust kernel for its residual (this crate), covers D = 3.6–40. A separate
double-double (about 32-digit) solver in [`hp/`](hp/) reaches D = 67.77, and 73.27 with the pinned runs. Below the
sonic closing near D = 3.043 a tilted chart carries the family down to D = 3.02. From D = 74 the whole system is
solved at each D ([How the points are computed](#how-the-points-are-computed)).

## How the points are computed

The points are computed by [`hp/`](hp/) (crate `hpkernel`), in double-double and, where the large-D chain needs them, in quad- and octo-double. Its arithmetic comes from the crate [multidouble](https://github.com/nmoinvaz/multidouble). Its points are used in [The formula](README.md#the-formula) (agreement and Δ∞), [Values](README.md#values), the [candidate test](README.md#closed-forms-tested-and-excluded), the [analyticity tests](README.md#is-the-period-analytic-in-1d) and the large-D scaling ([How the solution scales with D](LARGE_D.md#how-the-solution-scales-with-d)).

[ALGORITHM.md](ALGORITHM.md) explains how the solver works, at a high level and down to its data types. Its first
figure puts the large-D computation in one picture: what is computed, why harmonics 5–13 of the centre field cannot be
solved past D 73, and how a fit of the full solutions stands in for them. It covers the unknowns and the residual,
Newton's method, the continuation in D with its predictor, re-seed and corrector, the double-, quad- and octo-double
number types, and why their precision has to grow with D.

![How far each solver reaches in D and what stops it, with the error of each row's Δ along D](hp/solver_limits.svg)

**How far each solver reaches** (`hp/plot_solver_limits.py`, from the rows of `hp/data/delta_all.csv`):

- **Double-double** reaches from D = 3.043 to 67.77, and the pinned runs to 73.27. At the low end the sonic gap
  min c − x closes near D = 3.0431, where the x integration meets x = c inside the domain
  ([notes/LOW_D.md](notes/LOW_D.md) 17). A tilted chart passes the closing and reaches D = 3.02
  ([Below D = 4](README.md#below-d--4-and-the-limit-d--3)).
- **The continuation in D** runs with a quad-double corrector from D 74 to 214.5. There the quad-double floor rises
  above 10⁻²⁸, and an octo-double corrector carries it to 259.899, below the fold of the discrete system at D* = 259.90.
- **Full solves** of the whole system at one D each run from D = 74 to 10⁵ ([Values](README.md#values)), and replace
  the continuation's rows except 31 at D = 166 to 215.13.
- **The error panel** shows each row's err: a change of resolution, a fit spread, a gap between pins or starts, or the
  weak pivot near the fold. Each is an estimate, not a bound, and the weak pivot's rises to 1.5 at the fold. The full
  system has no fold there (a full solve at D = 259.903, 3×10⁻⁴ below D*, is smooth; [findings](findings.csv) F458), and
  from D = 253.07 the table holds full solves and the ladder fit in place of the chain's weak rows.

## The points of the detailed figure

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

![Echo period Δ(D) and critical exponent γ(D) with one rational formula for all D ≥ 4, and the double-double points from D = 3.045 to 73.3](solver/delta.svg)

This figure shows the echo period Δ(D) and the critical exponent γ(D) with every point, its error and the fitted
formula. The README's first graph (`python3 hp/plot_first.py`) shows the same two curves without them.

- **Dots:** the f64 solver in [`solver/`](solver/), whose residual is the Rust kernel of
  [Software](REPRODUCE.md#software-the-rust-kernel). Its points are "step-converged". The integration-step error is
  extrapolated out, the solver's near-null directions are resolved, and low D gets enough Fourier modes in time. Hollow
  points are held out of the fit.
- **Dashed curves:** one rational formula in 1/(D−2) for every D ≥ 4 ([README](README.md#the-formula)), fitted on the
  f64 points 4 ≤ D ≤ 30.2.
- **Green diamonds:** the double-double solver in [`hp/`](hp/), from D = 3.045 to 67.77. Below D = 4 the formula does
  not apply, and above D = 30.2 it matches them to 5.8×10⁻⁸.
- **Amber diamonds:** the pinned double-double runs. T73 and T75 cover D = 67.74 to 73.27, with Δ after one full-system
  Newton step, and the formula matches them to 4.3×10⁻⁸. T85 continues past 73.27 in a layout with the last node moved
  toward the horizon, where Δ is known only to about 10⁻⁶ ([notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md), section 12.3).
- **Shading:** how well Δ is known in each range. It is the median of the range's error estimate, which is the change
  from the next resolution, the nearby checks, or the difference between two runs. Hover for the largest. The grey
  trace is that error at every point, on the log axis at the right.
- **Limits:** as D → ∞, γ → 1/2 (imposed in the γ fit) and Δ → Δ∞ if Δ is analytic in 1/D, from the double-double
  points. Both limits are discussed in the [README](README.md#the-formula).

Details of the points are in [Values](README.md#values) and [notes/SOLVER_HP.md](notes/SOLVER_HP.md). Regenerate with
`cd solver/data && python3 ../plot_delta.py --raw ../../../choptuik-large-d-raw`. The pinned runs are in the
[raw data](REPRODUCE.md#raw-data).

## The values and where they come from

Δ and γ from D = 4 to 1000, and at D = ∞. The full solves from D = 100 to 10⁵ are in the README
([Values](README.md#values)).

| D | Δ | γ |
|---|---|---|
| 4 | 3.445452402 | 0.37396072 |
| 5 | 3.2217019446 | 0.413126936 |
| 6 | 3.009483220493 | 0.430079481 |
| 7 | 2.84275320647 | 0.439991242 |
| 8 | 2.71179005444440 | 0.446716389 |
| 10 | 2.521078919562 | 0.4555879375 |
| 12 | 2.389188553641 | 0.4614055891 |
| 15 | 2.253098407194 | 0.4673655689 |
| 20 | 2.112080154580 | 0.4737106 |
| 30 | 1.964957899258 | 0.48079268 |
| 40 | 1.888568197910 | 0.484776464 |
| 50 | 1.841659503007 | 0.487364941 |
| 60 | 1.809889459975 | 0.4891910657 |
| 70 | 1.78693476494 | 0.490552 |
| 100 | 1.7450264844 | 0.493134 |
| 1000 | 1.654240854146 | 0.499250 |
| ∞ | 1.6438937454 ± 0.0000000030 | 1/2 (free fits: to about 3×10⁻²⁴) |
| ∞, full solves | 1.643893745125357513722869 ± 5.9×10⁻²⁴ | |

Where these values come from, and what their errors are:

- Δ for D = 10–60 is double-double, interpolated to 10⁻¹⁴ from the double-double rows of `hp/data/delta_all.csv` where
  D is not itself a computed point.
- Δ and γ for D = 5–8 are double-double, from the run T79 (M = 48, 22 points from D = 8.25 down to 4 in steps of
  0.25, records `hp/data/lowD_dd_t79.jsonl` and `hp/data/lowD_gamma_t79.jsonl`). The
  change from M = 48 to 64 is 8.7×10⁻¹² at D = 5, 3×10⁻¹⁴ at 6 and 10⁻²⁰ at 8. The values at D = 5–7 are now
  M = 96 values, 5.2×10⁻¹⁴ or less from M = 64's. γ is quoted to 10⁻⁹, its M = 48 value.
- D = 4 is from the low-D double-double runs (M = 192, [notes/LOW_D.md](notes/LOW_D.md)).
- γ for D = 10–60 is double-double, a computed point at D = 10, 12 and 15 and interpolated elsewhere, given to the
  digits the interpolation supports.
- γ(70), γ(100) and γ(1000) extrapolate the double-double λ = 1/γ with λ∞ = 2 fixed, to within 1.3×10⁻⁶ over fit
  choices (`cd hp && python3 values_table.py`).
- Δ(70) and Δ(100) are extrapolations that every model fitting the double-double points agrees on, to 10⁻¹¹ and
  2×10⁻⁸, the half-integer series included.
- Δ(1000) is a full solve (kind direct). γ(1000) and D = ∞ assume analyticity in 1/D. The half-integer
  series differ there by 3×10⁻⁶ and more. The second ∞ row is the full solves' limit
  ([The limit D → ∞](README.md#the-limit-d--)).
- Δ for D = 250–400 is the 1/n series fitted to the rows up to D = 245.64 (track C,
  `hp/track_c.py real`): 1.684955205947
  ± 8.70×10⁻¹¹ at D = 250, 1.678171015413 ± 1.45×10⁻¹⁰ at 300 and 1.669658064102 ± 2.86×10⁻¹⁰ at 400. Its limit,
  1.6438937452 ± 2.66×10⁻⁹, lies inside the Δ∞ above. Each bar is a spread over fit choices, calibrated on planted
  functions. It is not a bound, and it is conditional on Δ being analytic in 1/n below D = 245, up to exponentially
  small terms ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "Track C"). The full solves at D = 250, 300 and 400 lie
  inside these bars, and the full solves' Δ∞ inside the limit's.

## The kinds of rows in `hp/data/delta_all.csv`

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

The file holds Δ from D = 3.04315 to 10⁵, one row per D. Each row has Δ in up to four parts (their sum is the value),
the kind of computation, an error estimate and what that estimate is, a published value at that D where one exists (with
our Δ minus it), and the source run and state in the [raw data](REPRODUCE.md#raw-data).

Three other files go with it:

- [`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv): the tilted-chart rows below D = 3.04315.
- [`hp/data/delta_published_compare.csv`](hp/data/delta_published_compare.csv): every published value against ours,
  including Ecker, Ecker and Grumiller's table to D = 200 (arXiv:2611.07007).
- [`matter/published_compare.csv`](matter/published_compare.csv): the same for the other matter models
  ([other matter](LARGE_D.md#other-matter-at-large-d)). The published values are in
  [`matter/published_values.csv`](matter/published_values.csv), each with a link to its paper.

The kinds of computation are:

- the full system in double-double (D ≤ 67.77) or quad-double (67.74–73);
- the pinned double-double runs after one full-system step (67.77–73.27);
- the large-D chain from 74. The chain holds harmonics 5–13 of p1 on a fit of the full-system states (kind chain_fit).
  It agrees with the 1/D series of the double-double points to within the series' own spread, to D = 215, where that
  comparison ends. To D = 245.64 its error column is the spread over the fit's degree, where a rerun on the fits of
  degree 6 and 10 reached a D, directly or interpolated in 1/(D − 2) (`hp/export_delta_all.py`,
  [notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md), 13.25). Past 245.64 the chain leaves the 1/n series of the next bullet,
  by one smooth term of its discrete system that grows as the system's smallest LU pivot p_min falls. There the error
  column is 4.4×10⁻³⁷/p_min (err_kind "weak pivot"), an envelope of that departure, an estimate, not a bound
  ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "The chain past the comparison frontier"). From D = 216.13 to
  259.9 its 190 rows are replaced, by full solves at D = 216.13, 228.13, 245.64, 253.068, 255.055, 256.569, 258.068 and
  259.8994 and by the ladder fit's value at the other 182 (two bullets down); the chain's rows stay in
  `hp/data/delta_replaced.csv`. From D = 74 to 215 full solves (next bullet)
  replace all of its rows; at D = 166, 167, 170–172 and 176 the full solve is at M 64, since the one at M 48 missed its
  error target.
- full solves of the whole system at one D each (kind direct), from D = 74 to 10⁵, in quad- and octo-double, with
  the metric function set by the momentum constraint as in Gundlach's construction (PRD 55, 695 (1997); form S).
  Their error column is an error sum, a first-order estimate up to the released harmonics and an extrapolated tail
  past them, no bound (err_kind "ladder err_sum"), 4.7×10⁻²⁶ to 2.1×10⁻²⁵ on the 20 solves of the fit below,
  2.5×10⁻²⁵ at D = 3.2×10⁴ and 2.2×10⁻²⁵ at
  D = 5×10⁴, 9.9×10⁻²⁵ to 9.9×10⁻²⁰ on the 156 from D = 74 to 215, and
  3.6×10⁻²² to 2.4×10⁻²⁰ on the ten from D = 253.07 to 267 (2.6×10⁻²⁰ at D = 245.64, 5.6×10⁻²⁰ at D = 228.13 and
  5.3×10⁻²⁰ at D = 216.13). Four held the high harmonics instead
  (err_kind "held bias"); the ladder fit's value replaces three of them, at
  D = 400, 2828.43 and 5656.85, and the one at D = 1414 stays, the fit's coverage check failing there
  ([notes/LADDER_BAND.md](notes/LADDER_BAND.md));
- the ladder fit's value at the 34 rows of D = 217.13 to 245.14, at the 8 weak-pivot rows of D = 246.26 to 249.87,
  at the 7 of D = 250.17 to 252.61, at the other 133, D = 253.21 to 259.899, at the 12 series rows, D = 260 to 390, and
  at the three held-bias rows (kind ladder_fit): the central of 12 analytic fits in 1/D to the 23 full solves of D = 250
  to 3.2×10⁴ (`hp/i1087/predict.py`). Its error column is the fit's E, 7.0×10⁻²⁰ to 3.6×10⁻¹⁸ (err_kind "ladder fit"):
  the half range of the candidates times a factor calibrated on planted truths, an estimator conditional on Δ analytic
  in 1/D. The ten full solves from D = 253.07 to 267 differ from it by at most 1.9×10⁻²². The two at D = 253.068 and
  256.569 were held out, with the bar |direct − fit| ≤ E written before each run. The full solve at D = 245.64, below
  the fit's lowest record (D = 250), lies 1.6×10⁻²¹ from it (0.6% of E = 2.8×10⁻¹⁹), and the 15 rows from D = 246.26 to
  252.61 lay 0.04 to 0.50 of their own error from it. The full solves at D = 228.13 and 216.13 lie 4.4×10⁻²⁰ and
  2.1×10⁻¹⁹ from it (0.032 and 0.052 of E = 1.4×10⁻¹⁸ and 4.0×10⁻¹⁸), and the 34 rows between lay
  0.008 to 0.115 of their own error from it (their error was 2.9×10⁻¹¹ to 4.0×10⁻¹¹); the fit is not used below D =
  216.13. At D = 330, one of the 12 series rows, a full solve lies 1.6×10⁻²³ from the fit (0.077 of E = 2.1×10⁻²²). At
  the 12 series rows E is 1.3×10⁻²³ to 7.0×10⁻²⁰, where their error column is 9.75×10⁻¹¹ to 2.71×10⁻¹⁰, and they lie
  at most 0.08 of that error from the fit. The held-bias row at D = 5656.85 lies 1.06 of its own error from it (that
  error is 6% short), the one at D = 2828.43 0.88 of its own ([notes/LADDER_BAND.md](notes/LADDER_BAND.md));
- the 1/n series fitted to these rows up to D = 245.64 (track C), every 10 from D = 260 to 390 where no full solve was
  made (kind series). No row of that kind is left: the ladder fit's rows replace them, and
  `hp/data/delta_replaced.csv` keeps them.

How the held harmonics' bias was found, removed and measured is in [notes/BIAS.md](notes/BIAS.md).
The file is built from a pinned raw tree: the raw-data repository at a4f16c63 with the later folders the exports read
laid over it, which `bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned` makes (2.0 GB).
`cd hp && python3 export_delta_all.py ../../raw-pinned` rebuilds the file, and `--verify` checks every row against
its source.

## Checks of the solver (`hp/`)

<details>
<summary>Checks of the solver</summary>

| Check | Result |
|---|---|
| double-double $`+, \times, \div`$ against mpmath | 1.3–1.6×10⁻³² relative |
| horizon series against 40-digit mpmath | 2×10⁻³² |
| Jacobian against double-double differences | agrees to the difference truncation |
| Newton at D = 8 | quadratic, $`\lvert F\rvert = 5\times10^{-31}`$ in 4 steps |
| Δ(7), Δ(7.75) against the 39-mode references (±3×10⁻¹¹, the floor of their error estimate in `solver/data_all.py`) | +3.1×10⁻¹², −2.8×10⁻¹² |
| 32 / 48 / 64 collocation points in τ, D = 7–17 | Δ agrees to 10⁻¹⁶ |
| first node at x = 0.02 / 0.05 / 0.1, D = 16.75 | Δ identical to 10⁻¹⁶ |
| 32 / 48 collocation points in τ, D = 40 | Δ agrees to 9×10⁻²² |
| harmonics frozen above 13 / above 15, D = 40, 50, 60 | Δ differs by +1.5, −1.1, −1.2×10⁻¹⁵ |
| second machine (Windows, i7-1185G7, own build), D = 59.84–60.09 | 7.2×10⁻¹⁸ rms from the cloud points' interpolant (`hp/review/rv2_noise.py`) |
| the 94 points above D = 60.1 (32 of them at 60.95–61.026: 25 from the second machine, 7 from the cloud) against the 1/D fit on D ≤ 60.1 (degree 18) | agree to 2.6×10⁻¹⁵ |
| Newton's remaining correction to Δ with the horizon rows' residual in quad-double, the 319 points of run T48-up70 (D = 61.66–67.77; `dDelta_exact` in the CSV[^25]; control: a residual planted to move Δ by 10⁻¹⁴ is recovered to 4×10⁻¹³ relative and rejected) | at most 1.2×10⁻¹⁶, median 1.2×10⁻¹⁷, under the stated 2×10⁻¹⁵ |

</details>

- **How good the values are.** Δ is computed at 1199 points from D = 8.25 to 67.77. The 857 points up to D = 61.03 fit
  smooth curves to about 4×10⁻¹⁵ (degree 18–20 on D ≤ 60.1), not 10⁻²⁰, with an estimated error per point of 10⁻¹⁶ to a
  few 10⁻¹⁵. The 342 above them, from the continuation toward D = 70, carry up to 2×10⁻¹⁵ and enter only the 48 fits of
  Δ∞ ([below](README.md#is-the-period-analytic-in-1d)), not these smooth-curve fits.
  - Points between D = 27 and 35.2, solved before the freezing, carry up to 10⁻¹⁴ from the weak directions. About 25 of
    them sit visibly off their neighbours, and `hp/dd_fits_mp.py --clean` drops them (25 on today's file with
    `--dmax=60.1`). The cleaning leaves errors up to 5×10⁻¹⁵ there.
  - The frozen points carry the cut's smooth error, up to 5×10⁻¹⁵ from 35.35 to 37 and about 10⁻¹⁵ from 40 to 60. Their
    scatter about smooth local fits is only 3–7×10⁻¹⁸ at D = 45–60.1.
  - Below D = 27 the error is about 10⁻¹⁶.
  - The 94 points above 60.1, solved to the looser tolerance, carry up to about 3×10⁻¹⁵.
- **The f64 points.** Their distance from the double-double values is in the table. How well the rational formula holds
  against these points is in [The formula](README.md#the-formula).

| D | distance from the double-double value | quoted |
|---|---|---|
| 15.6–21 | within about 6×10⁻¹¹ | 3×10⁻¹¹ |
| 22–29.3 | typically 3.6×10⁻⁹ and at most 6.4×10⁻⁹ (D = 24.5) | 1.5–2×10⁻⁹ |
| 30.1 | 1.8×10⁻⁸ | |
| 34.2 | 7×10⁻⁸ | |
| 35–40.3 | 0.6–2.1×10⁻⁶ high | 1–3×10⁻⁶ |


[^25]: `dDelta_exact` comes from `hp/qdh_delta_check.py` (version 3) at the tag `archive/claude-qd-mac-on-main`,
    not on main; its record and how to run it are in [notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md) section 9.
