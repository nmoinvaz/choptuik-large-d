# The ladder fit's rows in the band D 253 to 260 (#1177 step 3, option C)

The band D 253.07 to 259.9 held 138 chain_fit rows with err above 10⁻⁶ (a weak pivot's envelope, 3×10⁻⁶ to 1.5; the chain's states are fixed by the pinned system's weak pivot near a fold of the order-130 system, which the full system
does not have: [findings F458](../findings.csv), `I1177-win2`). Four of those D have a direct solve (D 255.055, 258.068 and 259.8994 of the pilot, `I1177-win2/pilot_records`, and D 253.068, the held-out check below, `I1177-win2/pilot253`) and keep it. The other 134 take the ladder fit's value, kind
`ladder_fit`, err_kind `ladder fit`, err = E of the fit at that D (an estimator, calibrated on planted truths and checked against the direct solves below). The 138 chain_fit rows they replace are kept in
`hp/data/delta_replaced.csv` (the table's columns and `replaced_by`), which the exporter rebuilds from the chains and `--verify` compares; `check_numbers.py` and `hp/plot_solver_limits.py` read the chain's rows from both files.

## What the value and E are

`hp/i1087/predict.py` runs the rule of `hp/ladder_fit.py` on the 22 ladder records of `I1098-mac-a/ladder_records` (the full solves D 250 to 20000), evaluates its 12 candidates (a variable 1/D, 1/(D−1) or 1/(D−2), a D_min level and a degree K, each analytic in 1/n) at the target D,
takes the central one as the value, h the half range of the candidates, s the central fit's propagated data error, and E = F_t max(h, s) with F_t the largest |error| / max(h, s) of its planted truths (T1 to T3 analytic in 1/n, seeds 1 to 40), floored at 1.
`hp/i1087/ladder_band.py` writes `hp/data/ladder_fit_band.csv` from its output (143 targets in one run: the 134 rows and 9 checks, F_t 1.00 at every one, the rows' E from 7.1×10⁻²⁰ at D 259.899 to 1.36×10⁻¹⁹ at D 253.210, and 1.38×10⁻¹⁹ at D 253.068, a check); the exporter
reads that file. The run's coverage check (T1 to T3 at least 90%) passes, its control "E/10" fires and its control "D 300 moved by 10 E" is seen by the prediction. The file records a fingerprint of the ladder records; `--verify` fails if they change.

## Checked against the direct solves

The nine direct solves in and around the band, none of them among the fit's records (D 250 to 20000), against the fit's value at their D in the same file (`check_numbers.py ladder_fit_band`):

| D | direct − fit | E | err_sum of the solve |
|---|---|---|---|
| 253.068 | −1.21×10⁻²² | 1.38×10⁻¹⁹ | 1.5×10⁻²¹ |
| 255.055 | −1.65×10⁻²² | 1.14×10⁻¹⁹ | 1.4×10⁻²⁰ |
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
reported, not calibrated) would move all the rows together. The checks run from D 253.068 to 267. D 253.068, the low end of the band, was held out: its value and the bar |direct − fit| ≤ E were written before the run
(`I1177-win2/step3/pilot253_criteria.md`), and the solve (`pilot253_result.md`) came 1.21×10⁻²² from the fit, 0.09% of E. Between D 250 (a record) and 253.068 there is no solve.

## Regenerating

    cd hp
    python3 i1087/predict.py RAW/I1098-mac-a/ladder_records --targets=<the D of the file> --seeds=40 --out=PREFIX
    python3 i1087/ladder_band.py PREFIX.csv
    python3 export_delta_all.py RAW              # with the pinned raw tree of hp/pinned_raw.sh
