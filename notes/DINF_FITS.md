# The fits for Delta at infinite D: analyticity, the f64 limit, the transseries test and the data range

The first two sections came from the README on 2026-12-21, when it became a list of results. The rest was moved verbatim
from README.md (commit ea42b3e, lines 1037–1051, 1088–1092) on 2026-11-04, in the reorganization of
[README_PLAN.md](README_PLAN.md); the README keeps a pointer where each block stood. Links were made relative to this
folder.

## Is the period analytic in 1/D?

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

Yes, as far as the points up to D = 61 can tell. Each model below is a polynomial in one variable, fitted at 60 digits
on the cleaned double-double points 10 ≤ D ≤ 45 (or ≤ 37.5) and compared with every point above, up to D = 60.1, which
it never saw. The table and the figure use the points up to D = 60.1, the data when they were made
(`hp/dd_fits_mp.py 10 45 --clean --dmax=60.1`, and `10 37.5 --clean --dmax=60.1` for the fourth column, on today's
file). The 94 points above 60.1, solved to a looser tolerance, are tested separately. They lie within 2.6×10⁻¹⁵ of the
degree-18 fit on D ≤ 60.1 (the checks table of [METHODS.md](../METHODS.md#checks-of-the-solver-hp)). The 342 points
above D = 61.03 are not held out: they enter the 48 fits of Δ∞ below.

![How well each model predicts double-double points it never saw](../hp/heldout.svg)

| Model | max residual on 10 ≤ D ≤ 45 | worst error on 45 < D ≤ 60.1 | fitted on D ≤ 37.5: worst error up to 60.1 | limit |
|---|---|---|---|---|
| 1/D, degree 16 | 4.1×10⁻¹⁵ | 5.6×10⁻¹³ | 4.2×10⁻¹¹ | 1.64389375 |
| 1/D, degree 18 | 4.1×10⁻¹⁵ | 1.6×10⁻¹² | 1.4×10⁻¹⁰ | 1.64389377 |
| 1/(D-2), degree 18 | 4.0×10⁻¹⁵ | 3.1×10⁻¹² | 7.7×10⁻¹¹ | 1.64389377 |
| $`(D-2)^{-1/2}`$, degree 20 | 4.0×10⁻¹⁵ | 1.3×10⁻¹¹ | 6.6×10⁻¹⁰ | 1.638 |
| $`D^{-1/2}`$, degree 20 | 3.9×10⁻¹⁵ | 1.4×10⁻¹⁰ | 5.3×10⁻⁹ | 1.556 |

Every model fits its range to the level of the points, so the fit alone decides nothing. The unseen points do.

- Fitted on D ≤ 45, the 1/D series predicts Δ fifteen units of D ahead to 6×10⁻¹³, about 100 times the noise of the
  points. The series in half-integer powers miss by 20 to 250 times more.
- Their limits also jump with the degree, from 1.644 to 1.677 for $`(D-2)^{-1/2}`$ and from 1.64 to 2.63 for
  $`D^{-1/2}`$ at degree 20–24 on the points to D = 60.1. So they give no usable Δ∞.
- Adding one non-analytic term ($`D^{-1/2}`$, $`D^{-3/2}`$, $`\ln D / D`$, $`\ln D / D^2`$ or $`e^{-D/4}`$) to the
  degree-16 series does not degrade the prediction (1.2–3.2×10⁻¹³ at D = 60) and keeps the limit within 1×10⁻⁸ of the
  quoted value (1.643893736 to 1.643893754; these fits end at D = 45, so they are not held to the bar of the fits to D =
  67.77). The term's coefficient is not determined, since $`D^{-1/2}`$ gets 3×10⁻⁵ at degree 14 and 6×10⁻⁷ at degree 16
  (`hp/dd_fits_mp.py 10 45 --clean --mixed --dmax=60.1`).

The transseries test and the data range of these fits are in [notes/DINF_FITS.md](DINF_FITS.md).

Fitted on all the cleaned points, the power series that fit to the noise are those in 1/D of degree 16–20 and in 1/(D-2)
of degree 18–20 (1/(D-2) at degree 16 leaves 4×10⁻¹³). They fit the points from D = 10 to 61.03 to 4.3×10⁻¹⁵ (8.6×10⁻¹⁵
for 1/D at degree 16, 1.5×10⁻¹⁴ for 1/(D-2) at degree 18). Their limits run from 1.643893744 to 1.643893753 on 10 ≤ D ≤
60.1 (`hp/dd_fits_mp.py 10 1e9 --clean --dmax=60.1`) and from 1.643893745 to 1.643893752 on all 823 cleaned points to D
= 61.03.

The quoted limit comes from 48 fit choices. They vary the model (1/D, 1/(D-2)), the degree (the two lowest that reach
the noise), the lower and upper fit ends (D ≥ 10, 12, 15; D ≤ 65.0, 67.77) and cleaning on or off. Over them the limit
ranges over 1.6438937450–1.6438937506 (`hp/dinf_budget.py`), centred on 1.6438937478. Fitting on D ≤ 45 alone pins it
only to 2.5×10⁻⁷. In synthetic data with a known limit (below) that centre comes out 1.7–2.6×10⁻⁹ too high, 2.4×10⁻⁹ on
average, so the quoted value is the centre less 2.4×10⁻⁹:

```math
\Delta_\infty = 1.6438937454 \pm 0.0000000030 .
```

The bar is an estimator range, not a calibrated error. It contains the planted limit in every graded case of both tests
and the 48-fit range except its top 2.2×10⁻⁹, which is one fit: 1/(D-2) at degree 18 on D ≥ 10, D ≤ 65.0, uncleaned,
the lower of the two degrees used, which the next degree moves by 4.6×10⁻⁹. Its size is set by the length of the fitted
window: the same kind of 24 fits spread 1.2×10⁻⁸ on D ≤ 61.03, 5.5×10⁻⁹ on D ≤ 65.0 and 2.3×10⁻⁹ on D ≤ 67.77. Other
reasonable rules for choosing the fits, or removing the 168 points the runs themselves flag, widened the bar of the fits
on D ≤ 61.03 to 0.7–1×10⁻⁷ ([notes/NUMERICS_REVIEW.md](NUMERICS_REVIEW.md) found it fragile); they have not been
run on the window to D = 67.77.

The analytic form is the natural default. The large-D expansion of the equations has no other scale, and the only
structure the data show is a singularity on the negative D axis, near D ≈ −9 to −11. Nothing in the points up to D = 61
asks for anything else.

But it is not proven. The period is selected by an exponentially small effect that the 1/D expansion never sees, and
Ecker, Ecker and Grumiller conjecture Δ → 0 ([LARGE_D.md](../LARGE_D.md#relation-to-ecker-ecker--grumiller)). A proof
needs the D → ∞ equations themselves.

A planted-truth test checks that bar ([`hp/planted_dinf_w67.py`](../hp/planted_dinf_w67.py), result in
[`hp/data/planted_dinf_w67.json`](../hp/data/planted_dinf_w67.json), notes in
[notes/DINF_WINDOW.md](DINF_WINDOW.md)). Synthetic Δ(D) with a known limit was put on the real D grid, the 1199
points, with noise and junk points like the real ones. Five extra structures were added, from a pole far away to a
complex pole pair and a log branch point near the data, plus one term outside the fitted model class. All six plants
(these five and a plain one) went through exactly the same 48-fit procedure, with the pass rules written before the
first run. One seed set the correction and the bar. In the five plants inside the model class the range's centre sits
1.7–2.6×10⁻⁹ above the planted limit, 2.4×10⁻⁹ on average, which is the correction applied above. The bar is the larger
of half the real range and the largest deviation from that average (7×10⁻¹⁰), rounded up to one figure. Two other seeds
were held out, ten graded runs. In all ten the planted limit lies inside the range and the corrected centre lies within
the bar of it, at most 8.6×10⁻¹⁰ away. The four controls fire: the same runs graded against a limit shifted by two bars
and against a tenth of the bar, a grid with one row more, and the plant outside the model class at 10⁻³, which the bar
does not cover.

A second test with a truth not made by the fitting code (the rational formula, with the real data's residual pattern,
with independent noise per band, and with a coherent 3×10⁻¹⁵ added above D = 60.1) puts the planted limit inside the
range in all three, with the centre 3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ above it
([`hp/review/rv2_planted.py`](../hp/review/rv2_planted.py) with `--window=67.767091`). The corrected value is within the
bar of the planted limit in all three, the farthest 2.6×10⁻⁹ from it. The margin is thin, and the offset depends on the
noise structure: the first plant would fall outside the bar without the correction. The bar is conditional on the points
above D = 60.1 being good to about 3×10⁻¹⁵, since a coherent error ten times larger puts the centre 1.8×10⁻⁸ below the
planted limit.

The junk criterion, which is not part of the pass rule, holds in one of the three seeds. The cleaning step misses the
one planted junk point placed at its 10⁻¹⁵ threshold in the other two. That is a limit of the cleaning, not of the bar.

These limits are the Δ∞ quoted in [The formula](../README.md#the-formula) and [Values](../README.md#values).

**The limit from the full solves.** Full solves of the whole system at one D each (kind direct in
[`hp/data/delta_all.csv`](../hp/data/delta_all.csv)) reach from D = 74 to 5×10⁴.
[`hp/ladder_fit.py`](../hp/ladder_fit.py) fits those from D = 250 up by a rule fixed on planted truths before any real
point was fitted: polynomials in 1/D, 1/(D − 1) and 1/(D − 2), the degree and the lowest point chosen by nested tests,
and the value the median of up to 12 candidate fits. On the 20 solves from D = 250 to 8000, if Δ is analytic in 1/D
([`hp/data/ladder_fit_real.json`](../hp/data/ladder_fit_real.json)),

```math
\Delta_\infty = 1.643893745125357513722869 \pm 5.9\times10^{-24} \qquad \text{(an estimator, not a bound)} .
```

- **The bar** is the larger of the candidates' half range and the central fit's propagated data error, times a factor
  F = 2.7 calibrated on planted truths: rational ones, a nearer complex pole pair, a branch point and exponentially
  small terms (run planted_X_s20 of [`hp/i1108/wfit.csv`](../hp/i1108/wfit.csv)). It is an estimator, not a bound. The
  value lies inside the bar of the D ≤ 67.77 fits. The fit's residual and leave-one-out checks do not test analyticity
  at the level of the bar: planted c n^(−1/2) and c ln n / n terms that move Δ∞ by up to 1.7×10⁻²¹ pass them
  ([notes/LADDER_BAND.md](LADDER_BAND.md), #1095).
- **The far points.** The solves at D = 10⁴, Δ = 1.644930989750304408592326 (error sum 4.4×10⁻²⁶), and at
  D = 2×10⁴, Δ = 1.644412438391850587614423 (1.8×10⁻²⁵), came after that fit. In the fit of all 22 solves
  ([`hp/data/ladder_fit_real22.json`](../hp/data/ladder_fit_real22.json)) each is compared with the prediction of the
  rule run without it. The difference over its spread (the point's error, the prediction's and its truncation) is
  +0.44 at D = 10⁴ and −0.35 at 2×10⁴, against an alarm at 10.
- **All 22 solves** give the same 25 digits, with a bar of 1.9×10⁻²⁴ (F = 3.21, calibrated on that ladder).
- **The solve at D = 5×10⁴**, Δ = 1.644101239472611795919200 (error sum 2.2×10⁻²⁵), is in neither fit.
- **The solve at D = 3.2×10⁴**, Δ = 1.644217945056575517198659 (error sum 2.5×10⁻²⁵), came after both fits and is in
  neither; the ladder band ([Values](../README.md#values)) takes it as its 23rd record. The error sums at D = 10⁴,
  2×10⁴, 3.2×10⁴ and 5×10⁴ are first-order estimates, not bounds, and have no cross-check term (horizon, M, machine,
  kernel): their records carry none.

## Before the double-double points: the f64 limit and the other forms

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

Δ∞ comes from fits of all the double-double points. The fits, their residuals and the error bar are in
[Is the period analytic in 1/D?](#is-the-period-analytic-in-1d). The f64 points gave 1.64395 ± 0.00008, the centre and
half-width, rounded up, of the range of the limit over fit choices (variable 1/D, 1/(D − 1) or 1/(D − 2), degree 8–11,
from D ≥ 10 or 12 to 30.2, χ²/dof ≤ 1). The formula's own limit is a₀ = 1.643898, 4×10⁻⁶ high, which its fitting range
could not see. The coefficients of one fit are correlated, so they are not physical constants. Only the function is.

**The limit rests on an assumption, which the double-double points now support.** This Δ∞ holds if Δ(D) is analytic
in 1/D at D = ∞. That means no half-integer powers $`n^{-1/2}`$, no $`\log n`$, and no new scale far beyond the
computed range.

The f64 data could not test that. Formulas with those features reproduce every f64 point from D = 4 to 40, fitted and
held out, just as well:

- A series in $`n^{-1/2}`$ gives limits from 1.607 to 1.691, depending on its degree.
- Adding one $`n^{-1/2}`$ or $`\log n / n`$ term to the 1/D series moves the limit to 1.6437–1.6448.
- The rational form with its limit forced to π²/6 or $`\sqrt e`$ fits too. It does so by placing a pole at D ≈ −440 or
  −5900, a slow bend that starts in the hundreds.

All of these agree with the rational formula to 10⁻⁵ up to D ≈ 60 and fan out above D ≈ 100. The double-double points up
to D = 61 test it and favour the analytic form strongly. The held-out tests, and why analyticity is still an assumption,
are in [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d).

![Formulas that fit the f64 points, extended to D = 100000; the double-double points rule out all but the analytic ones](../solver/extrapolation.svg)

`solver/plot_extrapolation.py` draws the graph. The faded curves are the ones the double-double points rule out.

## The transseries test and the data range

An exponentially small term, c εᵖ e^(−a/ε) with ε = 1/(D − 1), is the first non-perturbative piece if Δ is a
transseries in ε rather than a series (a = 1 for a one-instanton sector). It was added to the series at a = 0.5, 1, 1.5,
2 and p = 0, 1, with the same fit range and held-out points (`cd hp && python3 transseries_fit.py --planted`; logs in
[`hp/data/transseries/`](../hp/data/transseries/)):

- **Planted truth first.** On synthetic data at the same D (the degree-18 series fitted to every point, plus a planted
  term and noise), a planted c = 1 at a = 1, p = 0 makes the series alone miss the held-out points by about 10⁻¹⁰,
  against 5×10⁻¹² with the term. The fit recovers c to 4% at degree 14 and 11% at degree 18 at the points' own noise
  (3×10⁻¹⁵). The 10% criterion written before the runs holds at noise 10⁻¹⁷ and is missed at degree 18 at 3×10⁻¹⁵
  (`--noise=3e-15 --degs=16,18 --as=1 --ps=0`, which exits 1).
- **The real points.** The term changes nothing. At degree 16 the held-out error is 2.0×10⁻¹² without it and
  2.2×10⁻¹² with it (a = 1, p = 0). Its coefficient is −7×10⁻⁴ at degree 16 and 0.10 at degree 18, the scatter a
  planted c = 0 also gives (0.065 at degree 18), and Δ∞ moves by at most 1.3×10⁻⁷ over every (a, p) at degrees 14–18.
- **What it excludes.** A term that moved Δ∞ by 10⁻³ would need c of order 10³ at a = 1; a planted c = 100 already
  leaves the series alone missing the held-out points by 9×10⁻⁹. The test does not cover a < 0.5 or factors of ln ε.

Data range: the cloud runs reach D = 60.06 (and a few points at 60.96–60.97); the climb above that was done mostly on a
second machine (runs in [`hp/data/local/`](../hp/data/local/), coordinated through `comms.txt`), to D =
61.03. It was stopped there because the steps in D had shrunk to 0.0015–0.005 and further points add little to Δ∞; why
the steps shrink, and the solver options used (`hp/scan_hp.py --junk_hold`, `--junk_trend`, `--corrector dnp`), are in
[`solver/notes.md`](../solver/notes.md).

## Two checks without the planted offset (#906)

The quoted Δ∞ is the centre of 48 fits lowered by 0.8×10⁻⁸, the offset a planted-truth test found
([NUMERICS_REVIEW.md](NUMERICS_REVIEW.md) F3). `hp/dinf_check.py` tries two estimators that need no offset, each on
planted_dinf.py's plants T1–T5 before the real points, with the criteria frozen on #906 (rpi5, raw `I906-rpi5/`
75ef066a; the Mac reproduced the real lines).

**Bulirsch–Stoer extrapolation agrees with the quoted value.** It shares no code with the least-squares fits
[^bst]. It is the median of 54 tables, in h = 1/D and 1/(D − 2), Dmin 10, 15 and 20, with 8 to 16 points evenly
spaced in 1/D up to 61.03.
- On the plants it lands within 4.8×10⁻⁹ of the truth, against a bar of 1.5×10⁻⁸. With the wrong exponent
  (`--mutate omega2`) it misses all five by 0.032.
- On the real points it gives 1.64389374643, 4.3×10⁻¹⁰ from 1.643893746. The middle half of the tables spans ±1.2×10⁻⁸,
  an estimator spread.

**Akaike-weighted model averaging does not work on the real points.** It averages the 120 weighted fits of
dinf_budget.py's grid [^aic].
- On the plants it passes, within 2.3×10⁻¹⁰ with no offset, with the weight spread over many fits (largest 0.41 to
  0.55).
- On the real points one fit takes all the weight: degree 22 in 1/D, D 15–61.03, cleaned, limit 1.643896209. That is
  2.5×10⁻⁶ from the quoted value. With the noise estimated from the points (5.3×10⁻¹⁶ and 2.2×10⁻¹⁶ instead of the
  plants' 10⁻¹⁶ and 7×10⁻¹⁶, `--noise est`) the same fit wins, at 1.643896299.
- The criterion scores the fit inside the data, and on the real points the degree-22 1/D fit has the lowest χ² by 41
  against the next. Its limit lies at 1/D = 0, where the highest degrees are least constrained. dinf_budget.py's
  selection uses the two lowest degrees at the noise floor for that reason. So the average is not used, and the
  offset stays.

[^bst]: R. Bulirsch, J. Stoer, Numer. Math. 6, 413 (1964) *(unverified)*; the form of K. Krebs, M. Pfannmüller,
    H. Simon, B. Wehefritz, cond-mat/9402019, section 3.
[^aic]: W. I. Jay, E. T. Neil, Phys. Rev. D 103, 114502 (2021), arXiv:2008.01069.
