# The formula's shorter forms by range, and the earlier power series

Moved verbatim from README.md (commit ea42b3e, lines 210–245, 414–445) on 2026-11-04, in the reorganization of
[README_PLAN.md](README_PLAN.md); the README keeps a pointer where each block stood. Links were made relative to this
folder.

<details>
<summary>Shorter forms for one range of D: plain series in 1/D with fewer terms, per range</summary>

On a narrower range a plain series Δ ≈ c₀ + c₁/D + c₂/D² + … with fewer terms does as well as the rational formula. The
table gives, per range, the fewest terms that reach each accuracy, the coefficients, and the error margin. Up to D = 61
the margin is the largest miss over the computed points in the range (an interpolation error, since the series is fitted
on those points). Above D = 61 there are no computed points: the series is fitted on the points from half the range's
lower end up, and the margin is the spread of its values across fits that differ in the lower cut and in one extra term,
plus the fit's own residual (`cd hp && python3 short_forms.py`; `--selftest` runs it on a planted analytic function with
controls). That is a fit spread, not a bound; it assumes Δ is analytic in 1/D
([Is the period analytic in 1/D?](../README.md#is-the-period-analytic-in-1d)), and `--selftest` shows it widens a
hundredfold when a non-analytic term is present. Coefficients are given to two digits past the margin.

| D | accuracy | terms | Δ ≈ | error margin |
|---|---|---|---|---|
| 10–20 | 10⁻⁴ | 4 | 1.651778 + 9.85735/D − 14.4024/D² + 27.6111/D³ | 2.0×10⁻⁵ |
| | 10⁻⁶ | 5 | 1.64636229 + 10.169508/D − 21.027033/D² + 88.933312/D³ − 208.97821/D⁴ | 6.3×10⁻⁷ |
| | 10⁻⁸ | 7 | 1.6443656219 + 10.3223902/D − 25.77585357/D² + 165.2685938/D³ − 875.4410611/D⁴ + 2973.759667/D⁵ − 5229.273842/D⁶ | 3.9×10⁻⁹ |
| 20–40 | 10⁻⁴ | 3 | 1.648396 + 9.94459/D − 13.442/D² | 5.7×10⁻⁵ |
| | 10⁻⁶ | 5 | 1.64418027 + 10.331218/D − 25.622295/D² + 148.39562/D³ − 504.78463/D⁴ | 1.4×10⁻⁷ |
| | 10⁻⁸ | 6 | 1.6439764681 + 10.36020445/D − 27.24883172/D² + 193.4099753/D³ − 1119.311266/D⁴ + 3311.999159/D⁵ | 6.7×10⁻⁹ |
| 40–61 | 10⁻⁴ | 3 | 1.6450284 + 10.19239/D − 18.04099/D² | 5.7×10⁻⁶ |
| | 10⁻⁶ | 4 | 1.644077767 + 10.3363896/D − 25.2423218/D² + 118.863223/D³ | 9.2×10⁻⁸ |
| | 10⁻⁸ | 5 | 1.6439252935 + 10.3670057/D − 27.53181976/D² + 194.4269583/D³ − 928.7010788/D⁴ | 1.8×10⁻⁹ |
| 70–100 (fit spread) | 10⁻⁴ | 4 | 1.644121 + 10.3299/D − 24.9162/D² + 113.486/D³ | 8.6×10⁻⁵ |
| | 10⁻⁶ | 7 | 1.64389549 + 10.37469/D − 28.330517/D² + 236.72558/D³ − 2104.6691/D⁴ + 15445.597/D⁵ − 63511.93/D⁶ | 2.8×10⁻⁷ |
| | 10⁻⁸ | 9 | 1.6438938283 + 10.37524957/D − 28.41118719/D² + 243.2171123/D³ − 2421.974291/D⁴ + 25011.26095/D⁵ − 234683.1799/D⁶ + 1615767.159/D⁷ − 5754580.832/D⁸ | 8.0×10⁻⁹ |
| 100–200 (fit spread) | 10⁻⁴ | 5 | 1.643914 + 10.3694/D − 27.7262/D² + 201.332/D³ − 1020.47/D⁴ | 4.4×10⁻⁵ |
| | 10⁻⁶ | 8 | 1.64389387 + 10.37523/D − 28.407016/D² + 242.7195/D³ − 2385.3469/D⁴ + 23303.804/D⁵ − 185367.37/D⁶ + 807821.97/D⁷ | 4.3×10⁻⁷ |
| | 10⁻⁸ | | not reached with 12 terms | |

Above D = 61 the series need more terms than below it, not fewer, because each fit is an extrapolation whose
uncertainty grows with the distance from the last computed point; the coefficients of the longer forms are not
physical constants (they are correlated, and shift with the range), only the function is.

</details>

<details>
<summary>Power series in 1/D for D ≥ 10 (the earlier form)</summary>

```math
\Delta(D) = \Delta_\infty + \sum_{k=1}^{10} \frac{c_k}{D^k},
\qquad
\gamma(D) = \frac{1}{2} + \sum_{k=1}^{10} \frac{g_k}{D^k},
\qquad
\Delta(D) \approx 1.64389 + \frac{10.37}{D} - \frac{28.4}{D^2} + \frac{239}{D^3} - \cdots
```

Fitted on 10 ≤ D ≤ 30.2 (`solver/formula.py`); it reproduces the points there to 1.6×10⁻⁸ (Δ) and 2.3×10⁻⁹ (γ; the γ
points themselves are good to about 10⁻⁷). The coefficients grow about ninefold per order with alternating signs: a
singularity near D ≈ −9 on the negative axis, which the rational form represents by the zero of its denominator at D =
−11.0. That singularity limits the series to $`D \gtrsim 10`$ and forbids cutting it short (five terms are off by 4×10⁻³
at D ≥ 20).

| k | $`c_k`$ (for Δ) | spread | $`g_k`$ (for γ) | spread |
|---|---|---|---|---|
| 0 | +1.6438931360 | 7.0 × 10⁻¹⁰ | +0.5 (fixed) | – |
| 1 | +1.0374963996 × 10¹ | 1.1 × 10⁻⁷ | −7.585419196 × 10⁻¹ | 4.4 × 10⁻¹¹ |
| 2 | −2.835534696 × 10¹ | 8.3 × 10⁻⁶ | +8.284346201 | 7.2 × 10⁻⁹ |
| 3 | +2.390082907 × 10² | 3.5 × 10⁻⁴ | −1.2603029677 × 10² | 5.1 × 10⁻⁷ |
| 4 | −2.244684632 × 10³ | 9.7 × 10⁻³ | +1.8446582199 × 10³ | 2.1 × 10⁻⁵ |
| 5 | +2.042444716 × 10⁴ | 1.8 × 10⁻¹ | −2.5165496327 × 10⁴ | 5.3 × 10⁻⁴ |
| 6 | −1.623065140 × 10⁵ | 2.4 | +2.8434887109 × 10⁵ | 8.9 × 10⁻³ |
| 7 | +1.003731479 × 10⁶ | 2.1 × 10¹ | −2.415779941 × 10⁶ | 9.8 × 10⁻² |
| 8 | −4.41277623 × 10⁶ | 1.2 × 10² | +1.404265860 × 10⁷ | 6.9 × 10⁻¹ |
| 9 | +1.2046317 × 10⁷ | 4.1 × 10² | −4.91287345 × 10⁷ | 2.8 |
| 10 | −1.526635 × 10⁷ | 6.3 × 10² | +7.7494022 × 10⁷ | 4.9 |

The printed values are the exact minimizer of the weighted least squares on the float64 inputs, each rounded to the unit
of its last digit, so that the printed series differs from the exact one by at most 1.45×10⁻⁹ (Δ) and 2.30×10⁻¹⁰ (γ) for
every D ≥ 10: a bound, by the triangle inequality, below a tenth of the fit's error quoted above. The measured
difference on the 61 fit points and a grid of 203 points on 10 ≤ D ≤ 30.2 is 3.5×10⁻¹⁰ (Δ) and 7.5×10⁻¹¹ (γ), a
cross-check of the bound. The spread is an estimator, not a bound, of how well that coefficient alone is determined (the
range of 20 exact fits, seeds 0 to 19, whose weighted design $`(A w, y w)`$ has every entry moved by one ulp with a
random sign; its second digit changes with the draws), and the printed digits go past it because the coefficients are
correlated. `cd solver/data && python3 ../formula.py` prints the table, the bound and the measured error, and
`python3 ../series_digits.py --check ../../notes/FORMULA_FORMS.md` checks the table against them.

</details>

## The rational formula: coefficients, fit and accuracy

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here. The formula itself is stated
there, in [The formula](../README.md#the-formula). Its coefficients:

| k | $`a_k`$ (Δ, numerator) | $`b_k`$ (Δ, denominator) | $`e_k`$ (γ, numerator) | $`f_k`$ (γ, denominator) |
|---|---|---|---|---|
| 0 | +1.6438975180 | 1 | +0.5 (fixed) | 1 |
| 1 | +4.0378045077 × 10¹ | +1.8251453626 × 10¹ | +1.8083629635 × 10¹ | +3.7683686025 × 10¹ |
| 2 | +2.5233285989 × 10² | +6.8182050167 × 10¹ | +1.5241588758 × 10² | +3.4245505235 × 10² |
| 3 | +2.0673502321 × 10² |  | −5.2341588541 × 10¹ |  |
| 4 | −3.5709850575 × 10² |  | +9.9259594505 |  |
| 5 | +3.1347320996 × 10² |  | −9.8386450353 × 10¹ |  |
| 6 | −4.1891374574 × 10² |  | +7.4529506074 × 10¹ |  |
| 7 | +3.2695252782 × 10² |  | −4.8272358903 × 10¹ |  |
| 8 | −1.6050467699 × 10² |  |  |  |

That is eleven numbers for Δ and nine for γ. Neither has a singularity at any physical D, since the denominators vanish
only at D = −3.2, −11.0 and D = −13.3, −20.4. They are fitted on every computed point 4 ≤ D ≤ 30.2
(`solver/formula_all.py`). `solver/rational_fit.py` searches the forms, and for Δ one numerator term beyond the smallest
adequate form makes the fit ten times tighter. They reproduce each point within its own precision:

| D | Δ: formula − computed | precision of the points | γ: formula − computed | precision of the points |
|---|---|---|---|---|
| 4 – 4.3 | 5×10⁻¹⁰ | 3×10⁻⁷ | 3.4×10⁻⁷ | 5×10⁻⁷ |
| 4.3 – 20 | ≤ 4.3×10⁻⁹ | 3×10⁻¹¹ – 4×10⁻⁹ (up to 4×10⁻¹⁰ at D ≈ 8–10) | ≤ 3.3×10⁻⁸ | ≤ 7×10⁻⁸ |
| 20 – 30 | ≤ 1×10⁻⁸ | ≤ 3×10⁻⁸ | ≤ 2.3×10⁻⁹ | ~ 10⁻⁷ (assigned 10⁻⁹, but the fits' $`\chi^2/\mathrm{dof}`$ is about 7000 against it) |
| 30.2 – 67.77, never seen by the fit | ≤ 5.8×10⁻⁸ | ≤ 10⁻¹⁴ (double-double) | ≤ 5×10⁻⁷ up to D = 35.8 | |

The coefficients are the fit of 2026-10-19, kept in `solver/data/formula_coefficients.json`, which every script here
evaluates (`solver/formula_all.py`). The weighted least squares has a flat valley, and the stored fit stops in it 12%
(Δ) and 1.3% (γ) above the minimum of the weighted sum of squares. The exact minimizer
(`python3 ../formula_all.py --exact` from `solver/data`; mpmath, the same on every machine)
differs from the stored Δ by 9.8×10⁻⁹ on the fitted range, 1.8×10⁻⁷ at D = 61 and 3.4×10⁻⁷ at D = 80, and from the
stored γ by 2.5×10⁻⁸ on the fitted range. A double-precision refit (`--refit`) stops elsewhere on the valley, at a point
that depends on the BLAS library. So the table, not a refit, is the formula, and that spread is the extrapolation's
own uncertainty.

An independent double-double computation ([METHODS.md](../METHODS.md#how-the-points-are-computed)) agrees with the
formula to 2.7×10⁻⁹ or better on 8.25 ≤ D ≤ 21, 7.5×10⁻⁹ up to D = 30, and 5.8×10⁻⁸ from there to D = 61, which the fit
never saw.

It also shows that the f64 points at D ≈ 8–10, which use 23 Fourier modes in time, sit up to 4×10⁻¹⁰ above the true
values. The excess is 1.3×10⁻¹¹ to 3.7×10⁻¹⁰ on 8.25–9.9, within 3×10⁻¹¹ on 10–15.2, and about 6×10⁻¹¹ on 15.6–21. So
their quoted 3×10⁻¹¹ was optimistic there. That is below the formula's tolerance and does not change it.

At D = 4 the formula gives Δ = 3.4454524 and γ = 0.3739610, the accepted four-dimensional values
([Relation to published work](../README.md#relation-to-published-work)).

Near D = 4 the points themselves set the limit. The solution needs many Fourier modes in time there, and Δ(4) moves by
−4.3×10⁻⁴, −3.4×10⁻⁵ and −2.8×10⁻⁶ from 23 to 31 to 39 to 47 modes. So the points below D = 5 are extrapolations in the
mode count.

Above D ≈ 36 the computed γ scatter by up to 6×10⁻⁵ around both this formula and the power series above, which agree
with each other. The growth-rate solve is not reliable there.

## Where the coefficients live (2026-11-04)

The eleven and nine coefficients of the table above are the fit of 2026-10-19 (commit 6cd88d1, the cloud machine),
stored as decimal strings in `solver/data/formula_coefficients.json`; `solver/formula_all.py`'s `delta` and `gamma`
evaluate them, and `hp/taylor_predict.py`, `reproduce.py`, `hp/compare/cmp_ecker.py`, `solver/plot_physics.py` and
`solver/inner_pert/first_order_fits.py` read the same file. Before that date `delta` refitted the points on every call,
and the fit is not reproducible to the printed digits across environments: on the Mac (numpy and scipy of 2026-11) the
same data give coefficients 0.7% away, values 9.5×10⁻¹⁰ (Δ) and 6×10⁻⁹ (γ) away on 4 ≤ D ≤ 30.2, and Δ 6×10⁻⁸ lower at D
= 61 and 1.1×10⁻⁷ lower at D = 80. The valley of the weighted least squares is that flat. The README's sentences on the
double-double agreement had followed the Mac refit (9.6×10⁻⁸ above D = 30.2) while its table and the paper kept the
stored fit (5.8×10⁻⁸); they are on the table's numbers again, `check_numbers.py` compares both tables to the file
(`formula_table`) and pins the exact minimizer's distance from the stored formula (`formula_refit`).
`python3 ../formula_all.py --refit` from `solver/data` prints the fresh fit and its distance. One more number followed:
the README's agreement of the formula with the pinned runs T73 and T75 (the amber diamonds, Δ after one full-system
Newton step, 1054 records above D = 67.77, the line `T73 and T75 ... against the formula` that
`python3 ../plot_delta.py --raw DIR` prints) read 7.4×10⁻⁸, the Mac refit's number (7.35×10⁻⁸); the stored formula gives
4.3×10⁻⁸ (median 2.6×10⁻⁸), which the README quotes now. (For a few hours on 2026-11-04 it read 1.3×10⁻⁷, a different
quantity, `plot_delta.full1_of`'s pinned Δ plus its linearised correction, taken for the same one.) The graph
`solver/delta.svg` was redrawn with the stored formula (its caption's double-double agreement 6×10⁻⁸ where it read
1×10⁻⁷, its formula limit 1.643898 where the refit's constant gave 1.643897).

## One formula for every D: a series on the cut plane, and its integral form (2026-11-04)

### The 57-term fit on the cut [−16.2, 3] (#1206)

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

**One formula for every D, and its integral form.** A single expression fits the computed points from D = 3.031 to 5×10⁴
and matches the six solves down to D = 3.02 that it was not fitted on. It is a Chebyshev series in a variable ζ that
maps the plane cut along [−16.2, 3] onto a disc, and equivalently a Cauchy integral over that cut:

```math
\Delta(D) \;=\; \sum_{k=0}^{56} c_k\,T_k(2\zeta - 1) \;=\; \Delta_\infty + \frac{1}{\pi}\int_{-16.2}^{3}\frac{\rho(D')\,dD'}{D' - D}
```

```math
\zeta = u - \sqrt{u^2 - 1}, \qquad u = \frac{D + 6.6}{9.6}, \qquad \rho(D') = \mathrm{Im}\,\Delta(D' + i0)
```

Series in a variable that maps a cut plane onto a disc were used by Ciulli and Fischer (Nucl. Phys. 24, 465 (1961)) and
by Frazer (Phys. Rev. 123, 2180 (1961)).

- **Coefficients.** Its 57 coefficients are in
  [`hp/data/formula_cut_refit_ns-18.2_K56_allrows.json`](../hp/data/formula_cut_refit_ns-18.2_K56_allrows.json), fitted
  at 256 bits by `hp/formula_cut_refit.py` (#1206). Evaluate it with the file's `n_s_exact`, the double nearest −18.2,
  not with the decimal. The 49-term fit beside it (`_K48_`) is the comparison fit.
- **Fit.** It reproduces all 1411 points within 1.15 times their errors and gives Δ∞ = 1.6438937451253575137. The cut's
  lower end, D = −16.2, is where the large-D series in 1/n puts Δ's nearest singularity (#1205). `hp/delta_end.py` reads
  it from the table's rows at the blob it pins, with each D at its exact decimal: `real` gives −15.86 to −15.76 over the
  two D_min levels of set A that fit, and `sens --set A --drop 7` −16.11 to −15.86 (spreads over D_min, not error
  bars).
  Its `controls` command fires all four of its controls (exit 0).
- **Accuracy.** With each of the 118 full solves from D = 74 to 215 left out in turn, the fit predicts it within
  1.5×10⁻²³. It matches the six newest solves below D = 3.031 within 0.18 of their errors. Below D = 3.02 it
  extrapolates: at the 58 walk points from D = 3.00915625 to 3.0109375 it lies 3.2×10⁻⁵ to 8.9×10⁻⁵ below the solves,
  within its own fit uncertainty there but far outside the solves' errors (#1206).
- **Its error bar.** The gap between the 49- and 57-term fits understates the leave-one-out error near D = 200, by 3.7
  in rms, so the formula failed its registered test (105 of 118 within three times that gap, against a 95% bar). It is
  used anyway, because the fit it replaced, made before most of those solves existed, misses them by far more than
  their errors (#1206). Take the leave-one-out misses as its error there.
- **What it is not.** It is a fit, not a law. ρ is the series' continuation onto the cut, which the series does not
  determine, and neither is Δ(3): the two fits give 1.47 and 1.99 there. The integral states the analytic structure the
  series assumes: Δ is analytic in D everywhere except on that cut, with a finite limit at D = ∞. Taylor discs along
  the real axis agree with that structure ([notes/TAYLOR_DISCS.md](TAYLOR_DISCS.md)). An independent computation
  of the jump across the cut would give Δ with no fit, and #1232 is building one.

### Form P refitted with the low-D rows (#1206, 2026-12-22)

**Verdict.** The same form holds them, with more terms. Form P (57 terms, cut end n_s −18.2) cannot hold the new rows:
fitted on them it misses one row by 10 σ, and left out, the ten lowest rows are off by 19.5 predictive σ. With 65 terms
(K 64) at the same cut end (K 72: 73 terms), or at any cut end from −8 to −24 in the table below, every one of 1596 rows
lies within 1.6 σ, and the held-out rows are predicted within 3.5 of their predictive σ. So the form is not wrong near D
= 3. It needs 8 to 16 more terms.

Three things the fit does not give:

- **The rows do not test the square-root end.** The form holds the plants with exponent 0.63 and with (D − 3) log(D − 3)
  as well as it holds a square-root end, from K 56 up (table below).
- **Δ(3) is not determined.** Over the 16 cells that hold every row it ranges from −44.1 to 2.32. The 16 agree to
  4.5×10⁻⁷ at D 3.005 and to 7.3×10⁻⁴ at D 3.0025 (1.6×10⁻⁷ and 5.8×10⁻⁵ without the one cell n_s −8, K 72). 13 of them
  dip to Δ = 1.917 to 1.918 at D 3.00125 and rise toward D = 3; the other three (Δ(3) = 1.19, 1.78 and −44.1) keep
  falling (`formula_cut_lowD_curves.csv`).
- **The exponent at D = 3 is not determined** by the rows, with the model used here (below).

Δ∞ stays within the ladder fit's error: the 16 cells are 0.004 to 0.106 E from it (E = 1.87×10⁻²⁴, the ladder fit's own
error), and the selected cell gives 1.643893745125357513722869 with a formal σ of 2.3×10⁻²⁵ (1.7 to 3.5×10⁻²⁵ over the
cells).

**Rows and the error each class carries.** 1596 rows: P's dd rows and direct rows read from main 972dbf4b's tables (1236
and 196, every direct row in, the seven #1205 flagged included), P's 11 tilted rows at D ≥ 3.031, and 153 new rows below
D 3.031. A row's error bar is a truncation estimate, not a bound. D is read as each solve read it: the decimal for
direct rows, the double for the others (dd rows after round(D, 6)).
`hp/delta_rows.py pair` shows why the seven rows misfit #1205's series: the pair D 259.9 and 259.903 meets the
37-row fit when D is read as the decimal (z −0.0005, median over K) and misses it at float64 (z 368);
`pair --mutate=d` moves one D by 10⁻⁴ and exits 1.

| class | rows | σ | what σ is |
|---|---|---|---|
| dd | 1236 | the table's err, at least 1×10⁻¹⁵ | the change from the lower M |
| direct | 196 | err, at least 1×10⁻²⁵ | the ladder's err_sum |
| tilt_a7 | 11 | P's σ | 3 × a fitted model of the M change, or the measured pair |
| tilt_dM | 6 | the M 320 → 384 change | measured; the row's own remaining error is smaller |
| floor | 3 | that change with the lower-M interpolation error | measured, on 22 nodes |
| tilt_law | 82 | 3 s(D) on M 320, s(D) on M 384 | an assumed law, s = 3.447×10⁻⁷ × 2^((3.0155 − D)/0.002) |
| str_e320 | 58 | the modeled change from M′ 320 to infinity | an estimator |
| str_M384 | 4 | the M′ 320 → 384 change | measured |

The factor 3 on tilt_law is checked against the two stretched M′ 384 values that sit at a tilted row's D (3.008844 and
3.009156): the uniform M 320 rows are off by 3.07 s and 2.84 s, so 3 s is not generous there. Scaling tilt_law by 1/3
moves the selected cell's worst held-out z from 1.47 to 3.04 and its max residual to 3.04 σ; by 3 or the stretched σ by
3 changes nothing that matters (`formula_cut_lowD.py final`).

Held out (fixed before any fit): the ten lowest D (ho10), every fourth row of the others below D 3.031 (ho4, 35 rows),
and P's nine direct rows D 263 to 20000 (hod). A held-out row's z is (fit − value) / (σ √(1 + v)), v the held-out fit's
own variance.

**The reader alone.** P's reader took every row's D as the decimal of its string. Refitting P's own 1411 rows at K 56
with D read as the solves read it (dd and tilted rows at the double) reproduces P's 57 coefficient strings first. Then
it changes Δ∞ by 8.8×10⁻²⁸ (0.0005 E), Δ(3) from 1.4662 to 1.4826, max residual from 1.1539 to 1.1503 σ, and no row's
fitted value by more than 0.07 σ. At the 153 new rows it moves P's value by at most 7.0×10⁻⁶, which is 0.058 of P's miss
there. It does not explain the misses (`formula_cut_lowD_reader.csv`).

**The scan.** Cut end n_s in −8 … −24 (the cut's end at D = n_s + 2) and K in 40 … 72, fitted at 1024 and at 384 bits
(all 40 cells agree). A cell passes when (a) ho10, (b) ho4 and (c) hod have max z ≤ 3.5, (d) Δ∞ is within E of the
ladder fit, (e) every row is within 3.5 σ, and (f) the 384-bit fit agrees. The smallest K that passes, per cut end
(`formula_cut_lowD_scan.csv`):

| n_s | smallest K that passes | z ho10 | max residual / σ | Δ∞ − ladder, in E | Δ(3) | the next smaller K |
|---|---|---|---|---|---|---|
| −8 | 56 | 0.59 | 1.45 | 0.057 | 2.19 | 48: z ho10 6.5 |
| −10 | 56 | 2.76 | 1.54 | 0.051 | 2.13 | 48: z ho10 28 |
| −12 | 64 | 0.31 | 1.45 | 0.011 | 2.23 | 56: z ho10 4.2 |
| −14 | 64 | 0.51 | 1.45 | 0.019 | 2.18 | 56: z ho10 5.2 |
| −16 | 64 | 1.59 | 1.48 | 0.021 | 2.16 | 56: z ho10 8.0 |
| −18.2 | 64 | 3.02 | 1.56 | 0.035 | 2.12 | 56: z ho10 19.5, max residual 10 σ |
| −20 | 72 | 0.29 | 1.45 | 0.094 | 2.23 | 64: z ho10 3.8 |
| −24 | 72 | 0.78 | 1.46 | 0.097 | 2.17 | 64: z ho10 5.2 |

The needed K grows with the distance of the cut end from D = 3. The ho4 z is 1.46 to 1.53 in the 16 cells, and the
largest residual, 1.44 to 1.56 σ, is the same row (D 3.00775, a stage 3 stretched row) in all of them, so the measure W
of the rules does not pick a cut end: it is 0.417 to 0.455 at 14 of the 16 (0.79 at n_s −10, K 56 and 0.86 at n_s −18.2,
K 64). The registered grid (−14 … −24) chose n_s −14, K 64; the grid extended to −12 … −8 after that choice (Amendment
2) chose n_s −12, K 64. The selected fit is `hp/data/formula_cut_lowD_ns-14_K64.json`. It does not replace form P.

**Planted truth.** Δₚ = 1.64389 + 0.8 z (1 + z/2) + 10 F(z), z = ζ(D) at n_s −18.2, on the same 1596 rows at the same σ
with noise, seeds 1 to 5; F = 1 − z (a square-root end at D = 3, which the form holds by construction), (1 − z)^1.26
(exponent 0.63) and (1 − z)² ln(1 − z). Seeds held, of 5:

| K | square root | exponent 0.63 | (D − 3) log(D − 3) |
|---|---|---|---|
| 40 | 5 | 0 | 0 |
| 48 | 5 | 0 | 4 |
| 56 | 5 | 5 | 5 |
| 64 | 5 | 5 | 5 |
| 72 | 5 | 5 | 5 |

Every plant is held from K 56, so holding the real rows at K 64 does not say which end the function has. A plant with
one coefficient moved by 10 formal σ fails on all 45 mutated formulas (coefficient rule by construction; the held-out
rules fire as well in all 45). On the real data the selected fit with c₁ or c₃₂ moved by 10 σ fails (a), (b) and (c),
and with c₆₄ moved fails (c) (`formula_cut_lowD_plants.csv`). Rule (e) is 4.5 σ on the plants, not 3.5 (Amendment 4):
the largest of 1596 Gaussian residuals is about 3.4.

**The exponent at D = 3.** Δ = a₀ + Σ aⱼ xʲ + x^β Σ bⱼ xʲ, x = (D − 3)/0.03, J = 2, 3, 4, β on a grid from 0.05 to 0.95,
the rows below D 3.031, 3.0145 and 3.0095 (`formula_cut_lowD_exponent.csv`; the interval is Δχ² ≤ 1 under the quoted σ,
a fit spread). The model holds the rows at J = 4 below D 3.031 (χ² 63.6 for 143) and at J = 3 below D 3.0145 and 3.0095;
there the profile is flat, with Δχ² between β = 1/2 and the best of 0.13 and 0.007, and the planted data are as flat. At
J = 4 below D 3.031 the best β is 0.05 ([0.05, 0.23]) with Δχ² = 5.6 against 1/2, where the square-root plant gives
0.28. At J = 2 the rows prefer β = 0.05, the grid's edge (a logarithm-like term), over 1/2 by Δχ² = 360 below D 3.0145
and 45 below D 3.0095, where the square-root plant gives β = 0.55 and 0.43; but J = 3 holds the same rows with a flat
profile, so that preference is the model's lack of terms. On the widest range J = 2 and 3 do not hold the rows (χ² 2×10⁶
and 599). On plants the estimator gives 0.49 for the square root, 0.74 for 0.63 and 0.60 for the logarithm at J = 3
below D 3.031, which is a bias of +0.11 for 0.63. So the rows neither show 1/2 nor exclude it. The fitted form itself
has the exponent 1/2 at D = 3 by its construction (the series is analytic in ζ and 1 − ζ ∼ √(D − 3)); its measured d
ln(Δ − Δ(3)) / d ln(D − 3) is 0.416 at D − 3 = 10⁻⁵ and 0.491 at 10⁻⁷.

**Predictions** (`formula_cut_lowD_predict.csv`) at D = 3.0069375 − 0.0000625 k, k = 0 … 24: the selected fit's Δ, the
spread over the 16 cells that hold every row (a spread over fit choices, not a bound), and its formal sd. The fit
follows the M′ 320 values of the stretched rows, so it predicts those:

| k | D | Δ | spread over cells | formal sd | form P |
|---|---|---|---|---|---|
| 0 | 3.0069375 | 2.01324323401 | 8.7×10⁻¹¹ | 4.3×10⁻¹¹ | 2.01293805 |
| 6 | 3.0065625 | 2.00660052302 | 1.1×10⁻⁹ | 3.7×10⁻¹⁰ | 2.00621317 |
| 12 | 3.0061875 | 1.99988173567 | 5.2×10⁻⁹ | 1.6×10⁻⁹ | 1.99938784 |
| 18 | 3.0058125 | 1.99308988267 | 2.1×10⁻⁸ | 5.3×10⁻⁹ | 1.99245696 |
| 24 | 3.0054375 | 1.98622986927 | 9.6×10⁻⁸ | 1.5×10⁻⁸ | 1.98541418 |

**Retrodiction** (`formula_cut_lowD_retro.csv`): the m lowest rows left out, every other row fitted, and the 16 cells
predict them.

| m left out | lowest D fitted | lowest D predicted | largest miss | largest spread over cells | largest z |
|---|---|---|---|---|---|
| 10 | 3.00728 | 3.00697 | 1.3×10⁻¹⁰ | 4.1×10⁻¹⁰ | 0.55 |
| 20 | 3.00759 | 3.00697 | 1.3×10⁻⁹ | 1.4×10⁻⁸ | 1.12 |
| 30 | 3.00791 | 3.00697 | 4.6×10⁻⁹ | 4.4×10⁻⁸ | 1.68 |
| 40 | 3.00822 | 3.00697 | 4.6×10⁻⁹ | 1.1×10⁻⁷ | 0.56 |

At every row the miss is at most 0.42, 0.84, 1.17 and 0.51 times the spread over cells (m = 10 to 40). The
predictions reach 1.5×10⁻³ below the lowest row.

**The predictions scored** (`formula_cut_lowD_score.py`, `formula_cut_lowD_score.csv`). The walk of #1302 solved twelve
of the predicted D after its last row used here (W126) and without the fit seeing them. The fit misses each by more than
the spread it quoted. The ratio grows to 1.96 at D 3.0065 and then falls:

| k | D | fit − walk | miss / quoted spread | walk's M′ error estimate | walk's own starting guess − walk |
|---|---|---|---|---|---|
| 0 | 3.0069375 | 9.3×10⁻¹¹ | 1.07 | 6.3×10⁻¹¹ | −5.6×10⁻¹⁰ |
| 1 | 3.006875 | 2.2×10⁻¹⁰ | 1.37 | 6.8×10⁻¹¹ | −2.5×10⁻⁹ |
| 2 | 3.0068125 | 4.0×10⁻¹⁰ | 1.57 | 7.3×10⁻¹¹ | −2.9×10⁻⁹ |
| 3 | 3.00675 | 6.7×10⁻¹⁰ | 1.70 | 7.9×10⁻¹¹ | −3.2×10⁻⁹ |
| 4 | 3.0066875 | 1.0×10⁻⁹ | 1.81 | 8.6×10⁻¹¹ | −3.7×10⁻⁹ |
| 5 | 3.006625 | 1.5×10⁻⁹ | 1.90 | 9.3×10⁻¹¹ | −4.1×10⁻⁹ |
| 6 | 3.0065625 | 2.2×10⁻⁹ | 1.96 | 1.0×10⁻¹⁰ | −4.6×10⁻⁹ |
| 7 | 3.0065 | 2.9×10⁻⁹ | 1.96 | 1.1×10⁻¹⁰ | −5.1×10⁻⁹ |
| 8 | 3.0064375 | 3.7×10⁻⁹ | 1.91 | 1.2×10⁻¹⁰ | −5.6×10⁻⁹ |
| 9 | 3.006375 | 4.6×10⁻⁹ | 1.83 | 1.3×10⁻¹⁰ | −6.2×10⁻⁹ |
| 10 | 3.0063125 | 5.7×10⁻⁹ | 1.75 | 1.4×10⁻¹⁰ | −6.7×10⁻⁹ |
| 11 | 3.00625 | 6.9×10⁻⁹ | 1.67 | 1.5×10⁻¹⁰ | −7.3×10⁻⁹ |

So the spread over cells is not an envelope of the miss, which the retrodiction had suggested: every cell shares the
form, and from k = 1 on all of them lie above the walk. The fit is still closer than the walk's own starting guess at
every point, by a factor 11 at k = 1 and 1.06 at k = 11, and form P misses by 3×10⁻⁴ to 5×10⁻⁴.

**What it is not.** A fit, with the choices above. The rows do not fix the cut end or K: 16 cells at eight cut ends hold
every row and the held-out sets. The 1.45 σ residual of one row and the flat W mean the scan cannot rank them. The rows
near D = 3 are one family of solves, the stretched M′ 320 rows, whose error is an estimator.

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw     # once, from the checkout's root
cd hp && python3 formula_cut_lowD.py step0                    # P's 57 coefficient strings, about 40 s, exit 0
cd hp && python3 formula_cut_lowD.py reader                   # about 1 minute
cd hp && python3 formula_cut_lowD.py final                    # scan, selected fit, predictions, retrodiction; about 6 minutes
cd hp && python3 formula_cut_lowD.py plants                   # about 2 minutes
cd hp && python3 formula_cut_lowD.py exponent                 # about 1 minute
cd hp && python3 formula_cut_lowD_score.py --walk=../../choptuik-large-d-raw/I1206-sprite/score/points.csv    # --mutate=shift: exit 1
cd hp && python3 plot_formula_cut_lowD.py                     # data/formula_cut_lowD.svg
cd hp && python3 formula_cut_lowD.py step0 --mutate=coef      # exit 1: P's c₀ moved by 1e-30
cd hp && python3 formula_cut_lowD.py scan --mutate=row20      # exit 1: one held-out row moved by 20 σ
```

The commands read `I1206-dh610/step1/tilted_points_a7.csv` of that clone (`--raw DIR` names another). The rules, five
amendments and the logs are in its folder `I1206-sprite/`. A timing run printed three cells' held-out z before the rules
were committed (Amendment 1); nothing was changed after it. The cut ends −12 … −8, the exponent ranges, the retrodiction
and the plants' bar for rule (e) were added after the first scan, plant and exponent runs (Amendments 2 to 5).
`formula_cut_score.py --verify` fails at 972dbf4b (178 rows rebuilt, 167 stored): the tilted table gained 11 rows
after the CSV was made.

### The refit with the walk's newest rows (#1206, 2026-12-22)

**Verdict (numerical evidence).** A 57-term fit (K 56, cut end n_s −10) holds all 1620 rows within 2.91 σ and predicts
the 12 lowest-D rows, held out, within 2.73 predictive σ. It replaces form P below D 3.0095, where P misses the walk by
up to 4.8×10⁻⁴; above D 10 the two agree. The choice is fragile: the 3 σ bar is met by 0.09 σ (W150's M′ 384 row), and
the rows do not fix K or the cut end. Published in `hp/data/delta_formula.json` (27 decimals), `hp/delta_formula.py`.

**Rules**, fixed before the scan (docstring of `formula_cut_i1206r.py`). Rows: the 1596 above plus W127 to W150 (D
3.0069375 to 3.00621875), W150 as its M′ 384 row: 1620. Cells: K 56, 64, 72, 80, 88 at n_s −8, −10, −12, −14, −16,
−18.2, −20, −24. A cell passes when its fit of all rows has max |r|/σ ≤ 3 and the fits without ho3 (every third row
below D 3.0095) and without new12 (the 12 lowest D) have max |z| ≤ 3.5, a NaN failing. Selected: smallest K, then
smallest W.

**Scan** (`formula_cut_i1206r_scan.csv`). 16 of 40 cells pass. K 56 at n_s −18.2, P's cell, fails (max |r| 12.3 σ).

| K | cells passing | Δ(3) | max \|r\|/σ |
|---|---|---|---|
| 56 | n_s −8, −10 (selected) | 2.0953, 2.1022 | 2.98, 2.91 |
| 64 | −14, −16, −18.2, −20 | 2.0954 to 2.1024 | 2.90 to 2.98 |
| 72 | −20, −24 | 2.0960, 2.0962 | 2.98 |
| 80, 88 | eight cells | 269 to 11642 | 1.4 to 2.5 (they interpolate W150; not used) |

Δ(3) is 2.095 to 2.102 over the sane cells (a spread over fit choices). The selected Δ∞ is 1.643893745125357513722869,
0.028 E from the ladder's (E its error). χ²/dof is 0.28: the quoted σ exceed the scatter.

**Accuracy** (`formula_cut_i1206r_accuracy.csv`), published digits. P is the README's formula.

| D | rows | new: max \|r\|/σ | new: rms | P: max \|r\|/σ | P: max \|r\| |
|---|---|---|---|---|---|
| 3 to 3.0095 | 105 | 2.91 | 1.02 | 8.0×10⁶ | 4.8×10⁻⁴ |
| 3.0095 to 3.0145 | 55 | 0.88 | 0.74 | 8.8 | 7.3×10⁻⁵ |
| 3.0145 to 3.031 | 17 | 0.36 | 0.19 | 9.2 | 4.3×10⁻⁶ |
| 3.031 to 3.1 | 25 | 0.38 | 0.17 | 32 | 8.1×10⁻¹⁰ |
| 3.1 to 4 | 27 | 0.10 | 0.05 | 49 | 4.9×10⁻¹⁴ |
| 4 to 10 | 30 | 0.07 | 0.03 | 1.4×10³ | 1.4×10⁻¹² |
| 10 to 30 | 178 | 0.72 | 0.07 | 0.70 | 7.0×10⁻¹⁶ |
| 30 to 68 | 987 | 1.15 | 0.54 | 1.15 | 6.2×10⁻¹⁵ |
| 68 to 216 | 156 | 1.00 | 0.14 | 1.00 | 5.1×10⁻²¹ |
| 216 to 10⁵ | 40 | 0.61 | 0.19 | 0.57 | 3.0×10⁻¹⁰ |

**Digits** (`formula_cut_i1206r_digits.csv`). Rounding the coefficients to d decimals moves the formula at a row by at
most 0.28 σ at d = 26 and 0.032 σ at d = 27, and on 256 points from D 3 + 10⁻⁸ to 3 + 10⁴·⁷⁵ by at most 0.033 σ (σ of
the nearest row in D − 3), so 27 decimals; the worst-case bound (K + 1)·0.5·10⁻ᵈ/σ_min is 0.29 there, so the test
decides. The decimal evaluator differs from arb by 1.3×10⁻⁴⁶.

**The forecast, scored** (`forecast.md`, written before any fit on the new rows). Wrong on K (K 56 passes; forecast 72),
the largest residual (2.9 σ; forecast 1.4 to 1.7) and Δ(3) (to 1.2×10⁴ over passing cells; forecast 1.5 to 2.4). The
five predicted Δ lay 1.1×10⁻⁹, 1.9×10⁻⁹, 3.1×10⁻⁹, 5.6×10⁻⁹ and 3.5×10⁻⁷ above the fit, 3.7 to 8.3 times the forecast's
spread. The fit's own spread over passing cells (`formula_cut_i1206r_predict.csv`, K 80 and 88 included) is 1.8×10⁻⁹ to
1.7×10⁻⁸ at the first four D and 1.1×10⁻⁵ at D 3.00471875.

**Against the walk's next points** (`delta_formula_score.py`, 2026-12-23). None of these D is in the fit. W152 was
solved 2 hours before the fit was made, the other five after it. Every miss lies inside the spread over the passing
cells, and they grow slowly: the solved Δ is above the formula each time. The solves have no error estimate until the M′
check at W198.

| point | D | solved − formula | spread over cells |
|---|---|---|---|
| W152 | 3.00615625 | 6.5×10⁻¹⁰ | 1.8×10⁻⁹ |
| W154 | 3.00609375 | 8.4×10⁻¹⁰ | 3.9×10⁻⁹ |
| W156 | 3.00603125 | 1.1×10⁻⁹ | 7.5×10⁻⁹ |
| W158 | 3.00596875 | 1.4×10⁻⁹ | 7.5×10⁻⁹ |
| W160 | 3.00590625 | 1.7×10⁻⁹ | 1.7×10⁻⁸ |
| W162 | 3.00584375 | 2.2×10⁻⁹ | 1.7×10⁻⁸ |

**Controls** (`python3 formula_cut_i1206r.py controls --mutate=NAME`, each exit 1): `row5` (the fit row of D 3.00803
moved by 5 σ: 5.67 σ); `k56` (P's K 56 fit on the new rows: 8×10⁶ σ); `digit` (the last kept digit of one coefficient
dropped, each in turn: 2 of 57 move a row past 0.1 σ, the largest 0.11 σ, a weak margin).

```
cd hp && python3 formula_cut_i1206r.py scan                       # 3 minutes; writes hp/data/formula_cut_i1206r_*
cd hp && python3 formula_cut_i1206r.py pub                        # 2 minutes; writes delta_formula.json and the digits, accuracy files
cd hp && python3 delta_formula.py 4                               # 3.4454524022278213504213440305813710272958999436529
cd hp && python3 delta_formula_score.py                           # exit 0; --mutate=point exits 1
```

### The earlier 29-term fit on the cut [−7, 3]

**The form.** With u = (D + 2)/5 and ζ = u − √(u² − 1), which maps the D-plane cut along [−7, 3] onto the unit disc
(ζ = 0 at D = ∞, ζ = 1 at D = 3),

```math
\Delta(D) = \sum_{k=0}^{28} c_k\,T_k(2\zeta - 1) = \Delta_\infty + \frac{1}{\pi}\int_{-7}^{3}\frac{\rho(D')\,dD'}{D' - D},
\qquad \rho(D') = \mathrm{Im}\,\Delta(D' + i0).
```

The 29 coefficients are fitted at 256 bits (python-flint) on all 1214 resolved double-double points from D = 3.04 to
67.77, less the 27 that the production cleaning drops (`hp/formula_cut_fit.py`, which writes
[`hp/data/formula_cut.json`](../hp/data/formula_cut.json)). `hp/formula_cut.py` evaluates both forms and checks them.
The file was fitted to the tables of commit 437b82a5, which it records as `data_commit`. `cd hp && python3
formula_cut_fit.py --data-commit 437b82a5 --verify` refits from those tables and exits 0 on a byte-for-byte match. On
main's later tables the refit differs (#765), which is that check's control.
Every fitted point lies within 3.47 times its error (χ²/dof 0.152). The largest misses by range are:

| D | points | largest miss |
|---|---|---|
| 3.04–3.1 | 11 | 2.2×10⁻¹⁰ |
| 3.1–4 | 28 | 6.9×10⁻¹⁰ |
| 4–8.3 | 4 | 8.9×10⁻¹² |
| 8.3–30 | 184 | 5.5×10⁻¹⁶ |
| 30–67.8 | 987 | 5.4×10⁻¹⁵ |

The integral equals the series to 10⁻⁵⁸ at D = 3.1–1000. With c₁₀ shifted by 10⁻¹², the first check fails at 1000
times the error (`--mutate`, the control). The series gives Δ∞ = 1.643893745, against the README's 1.6438937454 ±
3.0×10⁻⁹, and Δ(3) = 1.919.

**What it is not.** It is a fit. Its error between D 4 and 8.25, where only four resolved points lie, is not
established: the unresolved M 48 rows there differ from it by up to 5.3×10⁻⁹ (at D 4.25), inside their own
truncation error. Below D 3.04 it is an extrapolation, and Δ(3) ranges over 1.87–2.13 across the forms that fit
(raw-data repository, `formula-mac/v2/real.log`). The integral is the same function written by Cauchy's formula, not
new information. ρ is the series' continuation onto the cut, where no data lie: the data reach only ζ ≤ 0.88. It
reaches 3.6×10⁹ and changes sign 23 times, so it is not a spectral density. Two-sided Padé (Stieltjes) bounds do not
exist either, because a Stieltjes function would be monotone for D > 3, and Δ peaks near D 3.76.

**How it was found** (raw-data repository, `formula-mac/` at 0673055, the work of two coordinator subagents). No form
without a series reaches the points' precision (`v2/closed_part1.log`):

| form | parameters | largest miss, D ≥ 10 | largest miss, all D |
|---|---|---|---|
| two branch points, at D_s and D = 3, free exponents | 6 | 7.9×10⁻⁶ | 1.3×10⁻³ |
| rational [3/3] in 1/(D − 2) | 7 | 3.5×10⁻⁷ | |
| rational [2/2] in ζ | 6 | 4.3×10⁻⁷ | |

The planted tests had their criteria fixed in `v2/planted.py` before the real data were fitted. The ζ series
recovers the plant with the cut at −9 (P7), the plant with the cut misplaced at −6 (P8) and a ζ-series plant (Pz)
(`v2/planted_rest.log`). Over its fit choices (K = 25–33 and the cut's end n_s) it gives Δ∞ = 1.64389375218 ±
7.5×10⁻⁹, a spread over fit choices (`v2/real.log`).

Two questions stay open.
- Whether Δ(D) really has a cut ending near D −7 to −9, or poles there. The held-out gain of the cut variables over
  1/n is 12× on a pole-only plant, 9× on the cut plant and 6× on the real data, so it does not discriminate.
- Where the cut ends. The fit does not estimate it: on plants, a free n_s returns −7.5 for a true −11.

The first pass's low-D numbers (Δ(3) from 0.93 to 1.95) were float64 artifacts. The weighted design has condition
10¹¹–10¹⁴ (`v2/cond_probe.py`).
