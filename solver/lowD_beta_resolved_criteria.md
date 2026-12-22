# Criteria: beta(D) toward D = 3, second registration (written before any fit to the new rows)

Issue: https://github.com/nmoinvaz/choptuik-large-d/issues/1273. The first registration is `I1273-mac-beta/criteria.md`.
Code: `solver/lowD_beta_resolved.py` of choptuik-large-d, committed with this file on branch wip/i1273-lowd-close.

## What was read before this file

- W56 (D 3.00915625) was read on both grids, to test the reader: beta/sqrt(e) is 0.165082 on the stretched grid at
  M' 320 and 384, 0.164124 and 0.164163 on the uniform one at M 320 (two charts), 0.165538 and 0.165531 at M 384.
- Of every other new state only differences between two M were printed (`mcheck.log`, `mcheck_triples.log`).
- The seven forms' fits to the table of 2026-12-17 and their values below D 3.0092 (`frozen_pred.log`). With W56 known,
  the frozen S1B (0.164935 +- 3.3e-5 there) already misses by -1.5e-4, so test A below is expected to fail for it.
- No walk row (W66 to W126), and none of the new uniform rows, has been looked at. `table` wrote them unprinted.

## Rows

y = beta/sqrt(e), e = float(D) - 3, beta the slope of -ln|F_k| over the odd k 21 to 63 of the centre slope.

- The stretched walk at M' 320: W56, W66 and W67 to W126, D 3.00915625 to 3.00696875 (62 rows).
- The uniform rows of D 3.0145 to 3.1: those of the table of 2026-12-17, and ten new states (D 3.0193, 3.0202, 3.0211
  and 3.022 at M 384, D 3.04315 to 3.045 at M 512) that the Delta tables cite and that table lacked.
- **A row is used only if the estimate of its M error in y is at most sigma = 1.713e-5.** That leaves 96 rows: the 62
  stretched ones and 34 uniform ones from D 3.0193 to 3.1. Dropped: every uniform row below D 3.0193.

## sigma, and how it is known

sigma = 1.713e-5 is kept from the first registration, as a tolerance: a form is asked to hold to 1e-4 of y. It is not
the rows' noise. The rows' own errors are measured by changing M, and are below it:

| rows | y error | from |
|---|---|---|
| stretched, M' 320 | 7.7e-7 | the largest abs(y(320) - y(384)) at W56, W66, W102 (two node sets) and W126 |
| uniform, M 512 | 4.2e-8 | the largest abs(y(384) - y(512)), D 3.04315 to 3.0475 |
| uniform, M 384 | exp(-64 beta) E(D) | E the envelope of abs(y(320) - y(384)), ten D from 3.0145 to 3.0425 and three above |
| uniform, M 320 | (1 + exp(-64 beta)) E(D) | the same |

Where a finer solve gives the M 384 error itself, it is 0.90 (W56), 1.03, 1.01 and 0.85 (D 3.04315, 3.045, 3.0475) of
that estimate. A row's unit is sqrt(sigma^2 + its error^2). These are estimates from differences, not enclosures.

## Forms

S1B, beta = b0 + c sqrt(e)(1 + a sqrt(e)), is the candidate named post hoc on 2026-12-17. Its competitors are the first
registration's six: S1, S2, LG, PW, PW1, LS. Weights: the trapezoid widths in ln e, at most 0.1 for one row (the gap
between D 3.0092 and 3.0193 would otherwise give its two end rows a quarter of the fit).

## Test A: the frozen predictions

Each form as fitted on 2026-12-17 (M >= 384 rows, D <= 3.1, the reading that named S1B; no refit) predicts W67 to W126.
P is the weighted rms of (prediction - row) in sqrt(sigma^2 + the prediction's noise std^2). A form passes if P <= 2.
Three rows of that fit, D 3.0155 to 3.017, are now known to carry M errors of 1.6 to 1.7 sigma.

## Test B: the rule on the usable rows

- Q: the weighted rms residual on D <= 3.1 in units. Z: the runs test of its residuals in bins of 0.1 in ln e.
- H: fits on e above 0.0135, 0.025 and 0.035 predict the rows below the cut, in sqrt(unit^2 + the prediction's std^2).
- S: the range of y(3.005) over the windows e <= 0.03, 0.05, 0.1 over its noise std from the smallest window.
- Admissible: p off its scan edge, and Q <= 1, or Q <= 2 with Z >= -2.
- No pick if no form is admissible or the best H is above 3. Else T is the admissible forms with H <= 1.5 times the best,
  and any admissible form with H <= 2 that a member of T nests. A form that nests another member of T is dropped. One
  left: the pick if S <= 3, else no pick (unstable). More: a tie.

## Verdict on the candidate

| test A | test B | verdict on S1B |
|---|---|---|
| passes | picks S1B | confirmed on D 3.00697 to 3.1 |
| fails | picks S1B | the form holds, with other coefficients than the post-hoc fit's |
| either | tie with S1B | not separated from the others named |
| either | picks another form, or no pick | not supported |

If no form is admissible the answer is "no form", and the rows are reported with what each form misses.

## The peak at D 3.0135 (`lowD_beta_resolved.py peak`)

The first table's y peaks at D 3.0135 on M 320 rows (0.165059). It is read from the usable rows alone, interpolated over
the gap D 3.0092 to 3.0193 by polynomials of degree 2, 3 and 4 in sqrt(e) through the usable rows of e <= 0.03 and
e <= 0.04, weighted as the forms are. A curve is used if its weighted rms is at most sigma. Its spread is a spread over
fits, not an error.

- **Truncation:** no curve used has an interior maximum within D 3.0125 to 3.0145.
- **Real:** every curve used has one there. **Between:** anything else.

A maximum elsewhere is reported with its D. The dropped uniform rows' errors are then row minus curve, and at D 3.0145
must have the size the M checks give (+6e-5 to +1.4e-4 for M 320).

Tested on planted rows only: S1B through the anchors with 1e-6 noise (maximum at D 3.01060) puts the maxima of the five
curves that hold their rows at D 3.0107 to 3.0108 and reads truncation. `--mutate=peak`, a parabola with its maximum at
D 3.0135, reads real. The degree-2 curves miss that plant by 2 to 4e-5 in y, which is why the rms bar was added.

## abs(F1)

The rule of 2026-12-11 (`lowD_endgame.py fit`), unchanged, on the new table (one row per D, the stretched row where there
is one). The M error of abs(F1) is at most 7.6e-6 relative on every row, so no row is dropped.

## Forecasts

| quantity | forecast |
|---|---|
| test A | S1B fails, P 2 to 6; S1, LG, PW and LS fail with P above 20 |
| test B | "no form", probability 0.5; S1B 0.25; PW1 0.1; a tie 0.15 |
| the peak | truncation 0.75, between 0.2, real 0.05; a maximum lies between D 3.009 and 3.012 (0.6), or none (0.25) |
| the rule for abs(F1) | undecided 0.6 (its log coefficient spreads by more than 2% over the windows), logarithm 0.4 |
| -d abs(F1)/d ln e at the lowest D | 52 to 58 (59.6 at D 3.0096) |

## Planted truth and controls (run before the real rows are scored)

`lowD_beta_resolved.py planted`: each form through y = 0.165082, 0.162372 and 0.159066 at D 3.00915625, 3.05 and 3.10
(two-parameter forms: the first and last), at the usable rows' D, 20 data sets each. Case `tol`: noise sigma on every row.
Case `real`: each row's own error, and one common offset of the stretched rows. Pass: the planted form alone in at least
18 of 20 and any other form alone in at most 1, in both cases. Controls, each must exit 1: `swap`, `design`, `sigma`, and
`truncated`, which lets in the dropped uniform rows with the M 320 error measured at W56 and D 3.017.

Two changes to the rule were made after planted runs only (`planted_pilot20.log`, `planted_pilot20b.log`): H takes the prediction's
own std into its unit, and a nested form that predicts within 2 units stands for its extension in T.

Result, 2026-12-22 03:17 UTC: every form picked in 20 of 20 in both cases (`planted/planted.log`, exit 0), and the four
controls exit 1, each by the check. `sigma` had first exited 1 from a crash in its own path; it was fixed and rerun.
