# hp/i1108: the ladder fit in a conformal variable (#1108)

`hp/ladder_fit.py` fits the ladder's Δ(D) in x = 1/(D−2), 1/(D−1), 1/D (variable set `e`, the record's) or in
w = (q−1)/(q+1), q = √(1 + x/r), which maps the cut x ≤ −r to |w| = 1 (variable set `w`; `e,w` offers both candidate
sets). `--vars=e` is the record's path bit for bit. The radius r of the cut is 0.055 unless `--r=` says otherwise.

| file | what it is |
|---|---|
| `rho.py` | geometry: where each singularity sits against the data's interval, and the map's check (`--mutate=sign` exits 1) |
| `predict.py`, `run_predict.sh` | the K* and bar-ratio prediction (no data) |
| `ladder_X.args`, `ladder_X22.args` | the D and rel of the 20 points and of the 22 points (adds D 10000 and 20000) |
| `run_planted.sh` | planted truths T1–T5, B@r, P@ep for `e`, `w`, `e,w` at r 0.055, and the r scan |
| `run_real.sh`, `run_real_s40.sh` | the real fits on the raw-data repository's ladder records |
| `collate_planted.py`, `collate_real.py` | tables from the JSONs |
| `compare_prediction.py` | the prediction against the measured planted runs |
| `criteria.py` | the posted pass criteria evaluated on the runs (exit 1 when one fails as posted) |
| `collate_csv.py`, `wfit.csv` | every number below in one CSV |

Truths: B@r a branch point at −r added to T1; P@ep a pole at +ep added to T1 (the positive-axis control). The raw
output (logs, JSONs) is in the raw-data repository, folder `I1108-mac/`.

`wfit.csv` columns: kind (planted or real), run, variable, r, ladder (X = 20 points, D 250 to 8000; X22 adds D 10000
and 20000), D range, points, seeds, truth, σ, degree K, D0, F, Δ∞ (real only), bar, h, s, errors, ratio_max, cover(val),
the two checks, notes. The bar is F × max(h, s): h is the spread over the 12 candidate fits, s the propagated data
error, F a factor calibrated on T1–T4 by `planted`. It is a spread over fit choices times a calibrated factor, not an
enclosure. The `seeds` column is the `--seeds` of the `planted` run (calibration on seeds 1 to S/2, validation on the
rest). An earlier 2-seed pilot of w is not in the CSV: two seeds are not a measurement.

Rerun, from `hp/i1108` (`PY` a Python with python-flint, mpmath, numpy and scipy, one process at nice 10):

    bash run_predict.sh OUT/predict
    bash run_planted.sh OUT/planted_X_s20                       # SEEDS=40 for the 40-seed calibration
    LADDER=ladder_X22.args bash run_planted.sh OUT/planted_X22  # the 22-point ladder
    bash run_real.sh OUT/real20 RAWCLONE FE FW FEW              # F of e, w, e+w from their planted runs
    DS="250 ... 20000" bash run_real.sh OUT/real22 RAWCLONE FE FW FEW
    bash run_real_s40.sh OUT/real20_F40 RAWCLONE FE40 FW40
    python3 collate_csv.py OUT > wfit.csv
