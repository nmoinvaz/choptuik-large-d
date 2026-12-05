# The rational form for Δ refitted on the double-double rows (#1189 part 2)

README "The formula" gives Δ(D) = (a₀ + a₁ε + … + a₈ε⁸) / (1 + b₁ε + b₂ε²), ε = 1/(D − 2), with 11 constants fitted on
2026-10-19 to the f64 and early double-double points 4 ≤ D ≤ 30.2. Above D = 30.2 it was never fitted, and it misses the
double-double rows there by up to 5.8×10⁻⁸. This note refits the same 11 constants on the double-double rows of
`hp/data/delta_all.csv` (kind dd), through `la.lstsq`, and says what that does and does not give. The criteria and
controls were pushed before each fit ran (raw `I1189-win2/criteria_part2.md`, `a676ac03f` and addendum `6e6e6a938`;
`criteria_part2b.md`, `4cace5595`). The code is `hp/formula_refit.py`, results `hp/data/formula_refit_dlo4.json` and
`formula_refit_dlo10.json`.

    cd hp && python3 formula_refit.py --dlo=10 --out=data/formula_refit_dlo10.json     # about 3 minutes
    cd hp && python3 formula_refit.py --dlo=4 --out=data/formula_refit_dlo4.json
    cd hp && python3 formula_refit.py --selftest

**Fit.** Gauss–Newton from the stored constants, weights 1/max(err, 10⁻¹²) (err the row's own err), each step the
weighted Jacobian against the weighted residual (mpmath, 60 digits, rounded to float64) through `la.lstsq` (Householder
QR in double-double, rounded once). The constants are float64. The least squares has the flat valley README already
describes: the relative move of the constants stops falling at about 10⁻⁹ after 7 steps, so the 40-step cap is reached
and the constants are determined to about 10⁻⁹ relative. The planted fit shows that the procedure recovers a truth in
the form to 2×10⁻¹⁶ in the function whatever the valley does to the constants.

## Result 1: the window D 4 to 67.78 does not work (criteria A1, A2 fail; the run is void by a control)

1222 rows. The fit converges (10 steps) to max |formula − computed| = 1.5×10⁻⁹ over D 30.2–67.78 and 7.2×10⁻⁶ over D
4–30.2, against 5.8×10⁻⁸ and 8.1×10⁻⁹ for the stored constants. A1 (≤ 1×10⁻¹¹ above D 30.2) and A2 (every row of D ≤
30.2 within max(err, 10⁻¹¹)) fail; K3 (the held-out control) did not fire, because D's bar was 3 × 1.5×10⁻⁹, so the
verdict is void as written and a failure on A1 and A2 in any case. Eleven constants cannot follow the bend of Δ at D 4–8
and the rows at D ≥ 8.25 to 10⁻¹²: the fit gives up the low-D rows.

## Result 2: the window D 10 to 67.78, criteria of `criteria_part2b.md` (verdict FAIL on A2 by two rows)

1192 rows (1008 above D 30.2). Each criterion of part 2 at the same threshold:

| | result |
|---|---|
| A1 max error over D 30.2–67.78 ≤ 1×10⁻¹¹ | **1.72×10⁻¹²** (the stored constants: 5.84×10⁻⁸) |
| A2 every row of D 10–30.2 within max(err, 1×10⁻¹¹) | **fails at two rows**: the largest error is 1.53×10⁻¹¹ (D 10–20: 1.53×10⁻¹¹, D 20–30.2: 2.9×10⁻¹²). The stored constants: 8.1×10⁻⁹ at 10 ≤ D ≤ 30.2 |
| B constants printed to 14 significant digits | max error 1.73×10⁻¹² (+0.6%) |
| C planted fit (truth = the fitted form, noise 1e-16 / 7e-16, seeds 1–3) | max \|refit − truth\| 2.0×10⁻¹⁶, 2.1×10⁻¹⁶, 1.5×10⁻¹⁶: passes (≤ 1×10⁻¹²) |
| D one held-out D: the row nearest 49.0, D = 49.022384, left out | formula − computed = +1.11×10⁻¹², within 3 × 1.72×10⁻¹². The rows at 34.993, 42.044, 56.012, 63.003 left out one at a time: −8.7×10⁻¹³, −1.1×10⁻¹², +4.8×10⁻¹³, −7.6×10⁻¹³ |
| E `la.lstsq` against the 60-digit normal equations (one step from the constants moved by 10⁻³ relative) | the steps agree to 4×10⁻¹⁷ of the largest |
| controls | K1 without b₂: max error 1.4×10⁻¹⁰, fails A1. K2 a structure of 1×10⁻⁹ outside the form: the planted fit misses by 1.0×10⁻⁹, fails C. K3 the held-out row moved by +1×10⁻¹⁰: fails D. K4 a₄ moved by 10⁻⁶ on the independent side: the steps differ by 1.6×10⁻⁴, fails E |

**It is a formula for D ≥ 10, not for D ≥ 4.** Evaluated below its window the refit is useless: at D = 4 it gives 3.385
against 3.4454524, 6×10⁻² off, and its largest error on 4.3 ≤ D < 10 is 8×10⁻³ (the stored constants: 4.5×10⁻⁹ there).
Past the window it extrapolates to the chain and full solves worse than it fits: against the chain\_fit rows, +2.3×10⁻¹⁰
at D = 100, +1.4×10⁻⁹ at 150, +2.9×10⁻⁹ at 200; against the full solves, +4.4×10⁻⁹ at D = 250, +1.4×10⁻⁸ at 1000,
+1.9×10⁻⁸ at 8000 (the stored constants: +1.6×10⁻⁶ at 250, +3.7×10⁻⁶ at 8000). Its a₀ = 1.6438937645 is 1.9×10⁻⁸ above
Δ∞ (the stored a₀ is 3.8×10⁻⁶ above). Δ(70) = 1.78693476494, the README's Values-table figure to its last digit.

The constants (14 significant digits; `data/formula_refit_dlo10.json` holds the float64 values):

| k | aₖ | bₖ |
|---|---|---|
| 0 | +1.6438937645188 | 1 |
| 1 | +4.6801139674938×10¹ | +2.2158281432417×10¹ |
| 2 | +3.6130560135994×10² | +1.0984587975007×10² |
| 3 | +4.4929777303800×10² | |
| 4 | −9.2050226174089×10² | |
| 5 | +1.6553466374127×10³ | |
| 6 | −3.8004421581266×10³ | |
| 7 | +6.3781733678764×10³ | |
| 8 | −5.7158056671690×10³ | |

## What it would change in the README (proposed, none edited)

The refit does not replace the formula: it covers D ≥ 10 where the stored one covers D ≥ 4. Two options, the second the
smaller edit:

1. Replace the constants and say "for D ≥ 10". Then the "one formula for every D ≥ 4" (README 20, 94, 237, 240, 192,
   200) is false, and the D = 4 value (README 316, 631) needs another form. Not recommended.
2. Keep the stored formula as it is for 4 ≤ D ≤ 30.2 and add the D ≥ 10 form beside it. Lines that change, or get a
   sentence:

| README line | now | proposed |
|---|---|---|
| 237–262 | the coefficients table | keep; add the table above under "A form for D ≥ 10" |
| 266–275 | the tolerance table, last row "30.2 – 67.77, never seen by the fit: ≤ 5.8×10⁻⁸" | keep; add a column or a table for the D ≥ 10 form: 1.5×10⁻¹¹ (10–30.2), 1.7×10⁻¹² (30.2–67.78) |
| 277–283 | "stored fit stops in a flat valley…; the exact minimizer differs by 9.8×10⁻⁹ … 1.8×10⁻⁷ at D = 61" | add: the D ≥ 10 refit moves the constants by factors of 1.2 to 36 (a₁ 40.4 → 46.8, a₈ −160 → −5716) and reaches 1.7×10⁻¹² above 30.2; its constants are determined to about 10⁻⁹ relative |
| 308–314 | "agrees with the formula to 2.7×10⁻⁹ … 5.8×10⁻⁸ from there to D = 61, which the fit never saw" | unchanged for the stored form; for the new form: 1.1×10⁻¹² at the one held-out D = 49.02 |
| 366 | "This formula's own limit is a₀ = 1.643898, 4×10⁻⁶ high" | add: the D ≥ 10 form's a₀ is 1.6438937645, 1.9×10⁻⁸ high |
| 94 (Main results row) | "its misfit on points it never saw" | keep for the stored one |

Other files that read the stored constants and would change only if `solver/data/formula_coefficients.json` itself were
replaced (not proposed): `check_numbers.py` 516, `numbers_diff.py` 403–413, `hp/taylor_predict.py` 26,
`hp/compare/cmp_ecker.py` 9, `solver/formula_all.py`.

## Not done

The γ constants (9) are not refitted. The weights floor (10⁻¹²) and the window start (D = 10) are choices; a window from
D = 8.25, or other floors, were not tried. The refit uses only the dd rows, not the f64 points below D 10 that the
stored fit used.
