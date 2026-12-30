# REPORT #1326 derrates (dh610), 2026-12-30

## Verdict

The growth rates are derived order by order in e = 1/(D − 2) from D = ∞ and resummed. Solution 1's γ meets the stored solves to 1.5e-13 or
better from D 10 up (1.2e-7 at D 4–5, 7.7e-6 at D 3.5–4) and is useless below D about 3.3. The meeting of the pair is found from the
equations alone within 0.014 of the solved value for solutions 2–5 (relative 1.5e-4 to 4.2e-4) and within 0.005 and 0.2 of the drawn curves
for 6 and 7. Solutions 8 and 9 are **not derived** (states exist at M 25 only, too coarse), and 10 and 11 cannot be (no states).
Status words: numerical evidence throughout.

Branch `wip/i1326-derrates`, tip 7cc525a62 before this report's commit. Raw: `I1326-derrates-dh610` in choptuik-large-d-raw2 (45779adf and the commit after).

## Results

| item | result |
|---|---|
| solution 1 singular point of the front series | n_s = −18.2912 (−18.2961 to −18.2851, range over fits), D = −16.2912, exponent 0.46; period series gives −18.2932 |
| γ against 179 stored points, terms 60 | D ≥ 100: 1.3e-20; 20–100: 1.5e-13 (the stored floor); 10–20: 1.4e-16; 6–10: 3.4e-12; 5–6: 2.8e-10; 4–5: 1.2e-7; 3.5–4: 7.7e-6; 3.3–3.5: 6.2e-5; 3–3.3: 1.5e-2 |
| meeting D, solution 2 / 3 / 4 / 5 | 19.2290 / 25.6973 / 32.2622 / 38.9941 vs solved 19.2351 / 25.7068 / 32.2759 / 39.0000 (task: 38.99) |
| meeting D, solution 6 / 7 | 45.8849 (spread 0.15) / 53.1339 (spread 0.9; ±0.2 from the choice of terms and n_s) vs drawn 45.88 / 52.93 |
| meeting D, solutions 8 / 9 | no stable meeting at M 25; not derived |
| (swing)² against swing | the swing's polynomial predicts the meeting 0.9–2.1 low in D; sq's within 0.9. Smoothness: held. Zero within 0.2: missed |
| collapse in s = k/(D − 2), k = 2..7 | s* = 0.11608, 0.12660, 0.13218, 0.13516, 0.13672, 0.13690; Aitken limits of the first three triples 0.13849, 0.13857, 0.13845. Differences between neighbours fall like k^−p, p = 1.1–1.6 at s ≤ 0.10: no single curve at finite k |
| solution 11 forecast | D 81.8 (81.3–82.4), a trend only, not derived, not scored. Solved rows not read |

Findings that were not in the task:
- T and P of the pair alone have complex singularities near e = 0.0357 ± 0.0175i (collision with the front rate λ = 2), so the block is taken with
  the front and its elementary symmetric functions are resummed.
- The front's order-0 value is exactly 2, so its error gauges the harmonic truncation M: 1.1e-9 (solution 3, M 21) up to 1e-4 (solution 9, M 21);
  M 21 is too coarse for solutions ≥ 5. Solutions 5, 6, 7 and 4 were rerun at M 25, 31, 31, 31. Solution 4's meeting moves 32.2611 → 32.2622 and its
  miss stays 0.0137, so the miss is not truncation (unexplained).
- The unscaled float64 LU of the bordered operator diverged; row scaling fixed it.

## Commits (all on GitHub)

```
7cc525a62 notes: fix the documented gamma test command and state paths
7cc525a62 notes: fix the documented gamma test command and state paths
3ee8c94ad notes: correct solution 4's miss in DERIVED_RATES scoring
850c3354c inner_conv: take solution 4's rates from the M 31 run
5438d2399 notes: add DERIVED_RATES, growth rates derived from D = infinity
adf57f3ee inner_conv: add rate coefficients, meetings and pictures for 1-9
5dc1917c7 inner_conv: record meetings that fail to appear and every three zeros
9d6179241 inner_conv: choose a derived block's terms by the spread of its fractions
9d4946175 inner_conv: add the curves command and the collapse of the pair curves
33f0b4ceb inner_conv: draw the gamma and meeting pictures of the derived rates
c3d74bf4a inner_conv: make the gamma test exit 1 when a stored point is missed
cb04ba9f3 inner_conv: find a pair's meeting from its block of rates
eb42fd6fb inner_conv: test the squared swing against the swing on stored rows
5ebf3e618 inner_conv: resum a block of rates through its symmetric functions
8d7a9bc9a inner_conv: resum the trace and determinant of a derived pair
3fbe616dc inner_conv: resum a derived rate and test it against the stored gamma
6a7e435c6 inner_conv: derive a growth rate's coefficients in 1/(D - 2)
```

## Commands and exit codes

| command (from solver/inner_conv unless noted) | exit | decisive line |
|---|---|---|
| `large_d_rates.py check n1.txt` | 0 | front a1 3.0324522 against dot_slope.csv 3.032452: miss 1.7e-07 ok |
| `… check n1.txt --mutate=dropx` (one order of X dropped) | 1 | lam = 0 rows: 5.8e+00 FAIL; FAIL: a rate disagrees |
| `… check n1.txt --mutate=nometric` (metric coupling dropped) | 1 | front a1 −0.2457783, miss 3.3e+00 FAIL |
| `… test front --terms=40/60/80 --write` | 0 | PASS: every stored point at D >= 10 is within 1e-9 |
| `… test front --terms=60 --mutate=drop` | 1 | 100 stored points miss by more than 1e-9, largest 2e-1 at D 10 |
| `… terms S pair front --write` (S = 2..9) | 0 | smallest spread: 51 (2), 51 (3), 51 (4), 46 (5), 21 (6), 21 (7), 26 (8); none for 9 |
| `… meet 2,3,4,5 pair front --write` | 0 | solution 5: meeting D 38.9941, solved 39.0, miss −0.0059 |
| `… meet 6,7 pair front --write --tol=0.5` | 0 | solution 7: meeting D 53.1339, curve 52.93, miss +0.2039 |
| `… meet 2 pair front --mutate=single` (pair as two single rates) | 1 | the squared swing never changes sign |
| `… meet 2 pair front --mutate=drop` | 1 | meeting 14.93, miss −4.30 |
| `… curves 2,3,4,5,6,7 pair front` | 0 | 294 rows |
| `large_d_rates_swing.py --check` / `--check --mutate=shift` | 0 / 1 | PASS reproduces / FAIL |
| `large_d_rates_collapse.py --check` / `--check --mutate=swap` | 0 / 1 | PASS reproduces / FAIL rows differ |
| `large_d_rates_plot.py --check` / `--check --mutate=shift` | 0 / 1 | 4 PASS lines, largest offset 0.05 px / FAIL markers 1.92 px |
| repo root: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py write` then `check`, `check_csv_makers.py`; `solver/proof/check_la_sites.py` | 0 each | 0 files gained prose lines; 0 broken links; check: pass; 0 left |

The three mutation controls (`meet --mutate=single`, `meet --mutate=drop`, `test front --mutate=drop`) were rerun on the final CSV at the end: each exit 1.

## Not done

- Solutions 8, 9: no derived meeting (M 25 states only). Solution 10: no state. Solution 11: forecast only.
- Solution 4's 0.014 miss and the growth of the miss from solution 2 to 4 are not explained by the truncation.
- Solution 7's meeting is good to about ±0.2, from the scatter over the number of terms and over the assumed n_s (−62, −67.7, −74). n_s of solutions 5–9 is extrapolated, not measured.
- Step 5: only a drift with k at fixed s and an extrapolated zero strength, 0.1385 (+0.4% from 0.138); no single curve shown.
- The coefficients of solutions 8 and 9 are in large_d_rates.csv as data only.

## Wrong in the notes

Nothing found in DERIVED_PERIOD.md (not edited). The task's 38.99 for solution 5 is 39.0000 in `dot_slope_meet.csv`.

## Proposed findings row

F511, numerical evidence: growth rates derived from D = ∞ in e = 1/(D − 2) and resummed. Solution 1's γ within 1.5e-13 from D 10, 7.7e-6 at D 3.5–4,
useful to D 3.3. Pair meetings from the equations: 19.2290, 25.6973, 32.2622, 38.9941 vs solved 19.2351, 25.7068, 32.2759, 39.0000; 45.88, 53.13 for 6, 7.
Zero strength limit 0.1385. Solutions 8–11 not derived. notes/DERIVED_RATES.md.

## Proposed issue comment

Derived the growth rates of solution 1 and the pairs of solutions 2–7 order by order in 1/(D − 2) from D = ∞, resummed (notes/DERIVED_RATES.md, branch
wip/i1326-derrates). γ of solution 1 meets the stored solves to 1.5e-13 or better for D ≥ 10 and to 7.7e-6 at D 3.5–4; the series is useful to D 3.3.
The pair's meeting from the equations alone: 19.2290, 25.6973, 32.2622, 38.9941 against solved 19.2351, 25.7068, 32.2759, 39.0000, and 45.88 and 53.13
for solutions 6 and 7 against the drawn 45.88 and 52.93. The strength k/(D − 2) at the meeting tends to 0.1385 by Aitken. Solutions 8 and 9 are
not derived (states at M 25 are too coarse: the front's λ₀ − 2 gauges it), and 10, 11 have no states.

| scenario | expected behavior |
|---|---|
| γ of solution 1, D ≥ 10 | within 1.5e-13 of the stored value |
| γ, D 3.3–4 | within 6e-5 to 8e-6, spread larger |
| γ, D < 3.3 | not useful |
| meeting of solutions 2–5 | within 0.014 in D |
| solutions 6, 7 | within 0.005 and 0.2 of the drawn curves |
| solutions 8–11 | not derived |
