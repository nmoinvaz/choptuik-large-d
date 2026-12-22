# REPORT #1206r: refit of the one-formula Δ(D) with the walk's newest rows

Machine mac.lan (macbook-air-m3), one process, nice 19, venv-1274. Branch `wip/i1206-refit65`. Started 2026-12-22 20:38 UTC,
finished 21:11 UTC (`date -u`), well inside the 4 h cap.

## Verdict (numerical evidence)

A 57-term fit (K 56, cut end n_s −10, cut [−8, 3]) holds all 1620 rows within 2.91 σ and predicts the 12 lowest-D rows,
held out, within 2.73 predictive σ. Published as 27 decimals in `hp/data/delta_formula.json` with a 22-line decimal
evaluator `hp/delta_formula.py`. It replaces form P below D 3.0095 (P misses the walk by up to 4.8×10⁻⁴, 8×10⁶ σ there)
and agrees with P above D 10. The selection is fragile: the 3 σ bar is met by 0.09 σ, by one row (W150's M′ 384 row), and
K 64 and 72 cells at other cut ends hold by the same margin (2.90 to 2.98 σ). Δ(3) is 2.095 to 2.102 over the sane cells.
Do not read the selected cell as the one right fit; the formula's accuracy table is the claim.

## Commits (branch tip below; all pushed with `git push -f origin HEAD:refs/heads/wip/i1206-refit65`)

```
5bc0a7c7 hp: add formula_cut_i1206r.py, the refit rules for the walk's newest rows
e5e40a0c hp: add the scan, the decimal evaluator and the publish step for #1206
70aecb60 hp: publish the 27-decimal refit formula and its accuracy by D range
1ac543e0 notes: score the refit with the walk's newest rows in FORMULA_FORMS
```

(then `REPORT_1206r.md` in a last commit of its own, for t5 to drop.)

## Commands (exit code and decisive line)

| step | command | exit | decisive line |
|---|---|---|---|
| 1 | `repro.py` (old rows, n_s −14, K 64, 1024 bits) | 0 | 65 of 65 coefficient strings equal `hp/data/formula_cut_lowD_ns-14_K64.json`; Δ∞ 1.643893745125357513722869 equal |
| 2 | `forecast_old.py`, then `forecast.md` (20:43 UTC, before any new fit) | 0 | five forecast Δ with spreads |
| 3 | `formula_cut_i1206r.py scan --raw OUT/raw --out OUT` | 0 | 16 of 40 cells pass; selected n_s −10 K 56, W 0.971 |
| 3b | same scan rerun into `OUT/rerun` | 0 | 174 s; scan csv, cells json, predict csv `cmp` identical to the committed ones |
| 4 | `formula_cut_i1206r.py pub` (twice) | 0 | 27 decimals; second run left `git status` clean; evaluator vs arb 1.3×10⁻⁴⁶ |
| 5 | `controls --mutate=row5` | 1 | row of D 3.00803 moved 5 σ: max \|r\| 5.67 σ, rule (a) fails |
| 5 | `controls --mutate=k56` | 1 | P's K 56 fit on the new rows: 8×10⁶ σ; refitted at n_s −18.2: 12.3 σ, new12 z 14.5 |
| 5 | `controls --mutate=digit` | 1 | 2 of 57 single-digit drops move a row past 0.1 σ, the largest 0.11 σ (weak, see below) |
| end | `wrap_prose.py --since origin/main` | 0 | 0 of 155 files gained prose lines over 120 |
| end | `proof_status_lint.py` | 0 | 0 lines listed, 52 results |
| end | `check_links.py` | 0 | 1662 links checked, 0 broken |
| end | `make_doc_index.py check` | 0 | pass, after `make_doc_index.py write` (see below) |
| end | `solver/proof/check_la_sites.py` | 0 | 1613 sites, 0 left |

## Forecast scored

| forecast | result |
|---|---|
| smallest K 72, none at 56 | K 56 passes at n_s −8 and −10 (wrong) |
| 10 to 20 passing cells | 16 (right) |
| Δ(3) 1.5 to 2.4 | sane cells 2.095 to 2.102; K 80, 88 cells to 11642 (wrong for those) |
| max residual 1.4 to 1.7 σ | 2.91 σ (wrong) |
| new12 z below 2 | 2.73 (wrong) |
| five Δ within the forecast spread (1.6×10⁻¹⁰ to 9.6×10⁻⁸) | forecast above the fit by 1.1×10⁻⁹, 1.9×10⁻⁹, 3.1×10⁻⁹, 5.6×10⁻⁹, 3.5×10⁻⁷: 3.7 to 8.3 spreads (wrong) |

The five fitted values (selected cell; spread over passing cells, a fit-choice spread): D 3.00615625 1.99931847537
(1.8×10⁻⁹); 3.00609375 1.99819045592 (3.9×10⁻⁹); 3.00603125 1.99706043030 (7.5×10⁻⁹); 3.0059375 1.99536167571
(1.7×10⁻⁸); 3.00471875 1.97292142033 (1.1×10⁻⁵). File: `formula_cut_i1206r_predict.csv`. The forecast's extrapolated miss
of the old fit was the wrong model: the fit lies below it by 3.7 to 8.3 forecast spreads.

## What is not done, or weak

- The digit control is weak. Dropping the last kept digit of one coefficient moves a row by at most 0.11 σ against the
  0.1 σ bar, because most coefficients' last digit is small beside the rows' σ. Dropping the last digit of all of them
  (d = 26) moves a row by 0.28 σ, which the digits test does catch. Margin of d = 27: 0.032 σ against 0.1 σ.
- The worst-case bound (K + 1)·0.5·10⁻ᵈ/σ_min is 0.29 at d = 27, above 0.1. The test over rows and a 256-point grid decides.
- K 80 and 88 cells pass the rules but have Δ(3) up to 1.2×10⁴ and NaN predictive variances in hod (K 88) or ho3 (n_s −8,
  K 88); a NaN counts as a failure for ho3 and new12 and is only printed for hod. The rules did not exclude them; they do
  not decide the selection (smallest K first) but they enter the quoted spread over cells.
- The grid test of the digits uses the σ of the nearest row in log(D − 3), a proxy for local σ.
- The README's present formula is not edited. Proposed README text is below.
- K 56 fits at the 3 σ edge are due to one row; the all-row residual is a property of that M′ 384 row (σ is the M′ 320→384
  change). I did not look at whether another σ for that row changes the selection (that is a different rule).
- The raw clone `~/Source/choptuik-large-d-raw` was not pulled (8403 commits behind, local changes); the I1206 inputs came from
  `git archive` of origin/main into `OUT/raw`.

## Notes: anything wrong or stale

- `SOFTWARE.md`'s folder table counts `hp/` files; the two new hp files made `make_doc_index.py check` fail, so I ran
  `make_doc_index.py write` (one number, 401 to 403) and committed it with the notes. This is a file the task does not name.
- The task text says the stored fit is "K 64 at cut end n_s −18.2"; the stored `formula_cut_lowD_ns-14_K64.json` is n_s −14 and
  my reproduction matches it at −14. K 64 at −18.2 is also a passing cell here (max |r| 2.90).
- README's formula paragraph still says "fits all 1411 points" and "Below D = 3.02 it lies 3.2×10⁻⁵ to 8.9×10⁻⁵ below the solves";
  the first is stale against the 1596/1620 rows and the second is far from the walk's miss of 3×10⁻⁴ to 5×10⁻⁴ at D 3.006.
- χ²/dof of every low-K cell is 0.28: the rows' σ are larger than their scatter. Not looked into.

## Proposed README text (replaces the bullets of the "one Chebyshev series" block; math with u = (D + 2.5)/5.5)

```math
\Delta(D) \;=\; \sum_{k=0}^{56} c_k\,T_k(2\zeta - 1), \qquad \zeta = u - \sqrt{u^2 - 1}, \qquad u = \frac{D + 2.5}{5.5}
```

- Its 57 coefficients, 27 decimals each, are in [`hp/data/delta_formula.json`](hp/data/delta_formula.json), and
  `hp/delta_formula.py` evaluates them with Python's `decimal` (`python3 delta_formula.py 4` gives
  3.4454524022278213504213440305813710272958999436529). It is the plane cut along [−8, 3], fitted to 1620 rows (#1206).
- Its error (numerical evidence): within 3 σ of every row, 2.91 σ at most; the 12 lowest-D rows, left out, are predicted
  within 2.73 predictive σ. The table of the misfit by range of D, and the form P's on the same rows, is in
  [notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md#the-refit-with-the-walks-newest-rows-1206-2026-12-22).
- It does not fix Δ(3): the sane fits give 2.095 to 2.102. Δ∞ = 1.643893745125357513722869.

## Proposed findings row (≤400 chars)

`friction`: numerical evidence: BSD `sed -i` on macOS fails without `-i ''` (use gsed) and, in an `&&` chain, silently skipped the next file write; a 40-cell scan at 1024 bits took 3 minutes, not the 25 to 45 forecast, so scale a pilot cell's time (2 to 4 s) before writing a forecast.

## Proposed issue comment (t5 posts)

Refit of the one-formula Δ(D) with every row in main (1620 rows, W127 to W150 added), branch `wip/i1206-refit65` at the tip below.
The stored 65-term fit reproduces bit for bit (65 of 65 coefficients). The rules were fixed before any new fit; the scan of
K 56 to 88 at eight cut ends passes 16 of 40 cells, and the smallest K that passes is 56 at n_s −10, not 72 as forecast. The
selected fit holds all rows within 2.91 σ and predicts the 12 lowest-D rows within 2.73 predictive σ; the 3 σ bar is met by
0.09 σ, so the choice is fragile (K 64 and 72 cells hold by the same margin). The formula is published with 27 decimals
(`hp/data/delta_formula.json`, `hp/delta_formula.py`, 22 lines of `decimal`). On the same rows, form P misses by up to 4.8×10⁻⁴
below D 3.0095 (8×10⁶ σ) and agrees above D 10. The five forecast values were 3.7 to 8.3 forecast spreads off. Controls
(row moved 5 σ, old K 56 fit, a dropped digit) each exit 1; the digit control is weak (0.11 σ against 0.1 σ).
