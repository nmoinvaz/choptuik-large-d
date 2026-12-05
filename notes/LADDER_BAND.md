# The ladder fit's rows in the band D 253 to 260 (#1177 step 3, option C)

The band D 253.07 to 259.9 held 138 chain_fit rows with err above 10⁻⁶ (a weak pivot's envelope, 3×10⁻⁶ to 1.5; the chain's states are fixed by the pinned system's weak pivot near a fold of the order-130 system, which the full system
does not have: [findings F458](../findings.csv), `I1177-win2`). Five of those D have a direct solve (D 255.055, 258.068 and 259.8994 of the pilot, `I1177-win2/pilot_records`, and D 253.068 and 256.569, the held-out checks below, `I1177-win2/pilot253` and `I1177-win2/check256_records`) and keep it. The other 133 take the ladder fit's value, kind
`ladder_fit`, err_kind `ladder fit`, err = E of the fit at that D (an estimator, calibrated on planted truths and checked against the direct solves below). The 138 chain_fit rows they replace are kept in
`hp/data/delta_replaced.csv` (the table's columns and `replaced_by`), which the exporter rebuilds from the chains and `--verify` compares; `check_numbers.py` and `hp/plot_solver_limits.py` read the chain's rows from both files.

## What the value and E are

`hp/i1087/predict.py` runs the rule of `hp/ladder_fit.py` on the 22 ladder records of `I1098-mac-a/ladder_records` (the full solves D 250 to 20000), evaluates its 12 candidates (a variable 1/D, 1/(D−1) or 1/(D−2), a D_min level and a degree K, each analytic in 1/n) at the target D,
takes the central one as the value, h the half range of the candidates, s the central fit's propagated data error, and E = F_t max(h, s) with F_t the largest |error| / max(h, s) of its planted truths (T1 to T3 analytic in 1/n, seeds 1 to 40), floored at 1.
`hp/i1087/ladder_band.py` writes `hp/data/ladder_fit_band.csv` from its output (143 targets in one run: the 133 rows and 10 checks, F_t 1.00 at every one, the rows' E from 7.1×10⁻²⁰ at D 259.899 to 1.36×10⁻¹⁹ at D 253.210, and 1.38×10⁻¹⁹ at D 253.068, a check); the exporter
reads that file. The run's coverage check (T1 to T3 at least 90%) passes, its control "E/10" fires and its control "D 300 moved by 10 E" is seen by the prediction. The file records a fingerprint of the ladder records; `--verify` fails if they change.

## Checked against the direct solves

The ten direct solves in and around the band, none of them among the fit's records (D 250 to 20000), against the fit's value at their D in the same file (`check_numbers.py ladder_fit_band`):

| D | direct − fit | E | err_sum of the solve |
|---|---|---|---|
| 253.068 | −1.21×10⁻²² | 1.38×10⁻¹⁹ | 1.5×10⁻²¹ |
| 255.055 | −1.65×10⁻²² | 1.14×10⁻¹⁹ | 1.4×10⁻²⁰ |
| 256.569 | −1.85×10⁻²² | 9.84×10⁻²⁰ | 3.6×10⁻²² |
| 258.068 | −1.96×10⁻²² | 8.50×10⁻²⁰ | 8.7×10⁻²¹ |
| 259.0 | −1.99×10⁻²² | 7.75×10⁻²⁰ | 2.9×10⁻²¹ |
| 259.8994 | −2.01×10⁻²² | 7.09×10⁻²⁰ | 6.3×10⁻²¹ |
| 259.903 | −2.01×10⁻²² | 7.09×10⁻²⁰ | 6.3×10⁻²¹ |
| 263 | −1.93×10⁻²² | 5.20×10⁻²⁰ | 1.2×10⁻²⁰ |
| 265.08 | −1.81×10⁻²² | 4.21×10⁻²⁰ | 9.2×10⁻²¹ |
| 267 | −1.68×10⁻²² | 3.45×10⁻²⁰ | 2.4×10⁻²⁰ |

The largest |direct − fit| is 2.0×10⁻²², 0.3% of E at its D and 0.5% at most. The difference has one sign and varies smoothly with D: the fit is a smooth 1 to 2×10⁻²² above the solves, which E, set by the spread of the candidates, does not describe.

## What it does not show

E bounds nothing: it is the fit's own spread and planted calibration, an estimator conditional on Δ analytic in 1/D between D 250 and 263. A non-analytic term the 12 candidates do not contain (the planted exponentially small terms T4 and T5 are
reported, not calibrated) would move all the rows together. The checks run from D 253.068 to 267. Two were held out, each with its value and the bar |direct − fit| ≤ E written before the run: D 253.068, the low end of the band
(`I1177-win2/step3/pilot253_criteria.md`, win2), which came 1.21×10⁻²² from the fit, 0.09% of E (`pilot253_result.md`); and D 256.569, the middle (`I1177-dh170/check256/criteria.md`, dh170),
which came 1.85×10⁻²² from it, 0.19% of E (`I1177-dh170/check256/D256.5686101485725/grade.txt`). Between D 250 (a record) and 253.068 there is no solve.

## Scripts that read the chain_fit rows of `delta_all.csv`

The table lost 138 chain_fit rows (D 253.07 to 259.9: 112 weak pivot, 26 fits extrapolated at D 258.996 to 259.715, err 0.03 to 0.14); the 205 that remain end at D 252.61.
`delta_replaced.csv` holds the 138. 31 tracked scripts name chain_fit. Output compared by running each on the tree before the band's rows and on this one,
the same raw tree (the figures' SVG byte for byte); "none" means the output does not change.

| script | what it makes | quoted or shown | the 138 rows change its output | action |
|---|---|---|---|---|
| `hp/track_c.py csv` | `data/delta_series.csv`, the 153 "chain" rows the exporter checks the weak pivot's err against | the err of `delta_replaced.csv`'s rows (README, `check_numbers`) | yes: 15 of the 153 rows would be written | fixed: `chain_rows` reads `delta_replaced.csv` too; `track_c.py chain_rows` checks the 153, `--mutate=old` (the old selection) exits 1 |
| `hp/update_delta.py` | the update's checks, every `--mutate` control of the exporter | none | its list lacked `ladder_fit`, `rank`, `replaced_file` | fixed: added |
| `hp/plot_big_picture.py` | `hp/big_picture.svg` | not in the README; the stored figure | yes: the 26 fits-extrapolated rows lie past its axis (front 245.64) but set the error panel's range: "to 1.4×10⁻¹" before, "to 4.0×10⁻¹¹" now, as the stored figure reads | none: the figure's own D range ends at 245.64 |
| `hp/plot_conditioning.py` | `hp/conditioning_vs_error.svg` | not quoted | yes: the point at D 259.705 (err 0.14) goes; "one decade per 37 in D" becomes 108 (stored: 90) | none, as above |
| `hp/frontier_audit.py held` | a printed table of the held fit's degree response | `notes/LARGE_D_WALL.md` 713 quotes D 150 to 231 only | yes: it ended in a TypeError on the last row (d6 empty) and now runs to D 252.6 | none |
| `hp/chain_front.py` | the front's D and state | the figures' rule `fits` is checked by `check_numbers` (`figure_front`) | rule `top`: 259.899 becomes 252.613; rule `fits` (the default) stays 245.64 | none (`top` is not used by a figure); reading `delta_replaced.csv` would restore it |
| `hp/lam_gauge.py table` | `hp/data/lam_gauge.csv` | its D, lam_g and mu (the frontier D 259.74) | its `named` flag and err columns for the 80 band rows: 138 named states leave `delta_all.csv` (all in `delta_replaced.csv`, same err), 6 direct states join; `errs` leaves them as they are | none quoted; the fix is `delta_replaced.csv` as a second `csv` source in `inventory` |
| `hp/i1087/chain_vs_ladder.py` | chain minus ladder prediction | none | sees 15 rows past D 245.64; give it `data/delta_replaced.csv` as a second file | none (no code change) |
| `plot_echo_harmonics`, `plot_fit_steps`, `plot_harmonics`, `plot_wave_family` | four figures at the front | README 1018 (wave family) | none: the front is D 245.64; the SVGs are identical | none |
| `plot_error_methods` | `error_methods.svg`, `error_sizes.svg` | `notes/BIAS.md` | none: its axis ends at D 220; identical | none |
| `plot_solver_limits` | `solver_limits.svg` | README | read `delta_replaced.csv` (the band branch) | done |
| `lam_frontier.py`, `chain_fit_shift.py`, `release_pairs.py`, `release_steps.py`, `track_c_direct.py`, `dd_parts.py`, `parts_diff.py`, `ladder_fit.py`, `chain_dM.py` | frontier at D 245.64; chain states D 79 to 200; raw logs and states; the D <= 245.64 grid; a docstring | various | none: D <= 245.64, raw files, or the name only | none |
| `sing_data.py` (and `sing_core`, `sing_noise`, `sing_types`, `sing_sigma_check`), `solver/quadform/algfit.py` | the singularity fits' data; the algebraic fit's data | `notes/` | none: they keep the err_kinds fits d6 / fits d10 and their interp rows, or "fits d" | none |
| `err_classes.py`, `export_delta_all.py`, `check_numbers.py` | the class check, the table, the numbers | the gates | `check_numbers` reads the chain rows through `chain_fit_rows()`; `export_delta_all --verify` rebuilds them | none |

## Regenerating

    cd hp
    python3 i1087/predict.py RAW/I1098-mac-a/ladder_records --targets=<the D of the file> --seeds=40 --out=PREFIX
    python3 i1087/ladder_band.py PREFIX.csv
    python3 export_delta_all.py RAW              # with the pinned raw tree of hp/pinned_raw.sh
