# Methods: how the points are computed and checked

The results are in the [README](README.md). This file holds how its points are computed and how the solver is
checked.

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
- **Full solves** of the whole system at one D each run from D = 74 to 5×10⁴ ([Values](README.md#values)), and replace the
  continuation's rows except 31 at D = 166 to 215.13.
- **The error panel** shows each row's err: a change of resolution, a fit spread, a gap between pins or starts, or
  the weak pivot near the fold. Each is an estimate, not a bound, and the weak pivot's rises to 1.5 at the fold. The full system has no fold there (a full
  solve at D = 259.903, 3×10⁻⁴ below D*, is smooth; [findings](findings.csv) F458), and from D = 253.07 the table holds
  full solves and the ladder fit in place of the chain's weak rows.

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
