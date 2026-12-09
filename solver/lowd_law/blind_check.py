#!/usr/bin/env python3
"""Blind check of the #1200 report's predictions against rows solved after it (#1201), from stored files only.

    python3 blind_check.py --fits I1200-sprite/results/p2 --table TABLE_added.csv [--out blind.json]

--fits holds real_{R,C,S}.json (the report's fits, never refit here); --table is the extended Delta table (build_table.py, mode
added), whose below rows at D < 3.031 are the rows solved after the report.  For each family, window (0.05, 0.1) and error model
the report's best fit (LOO) is evaluated at each such D by part2.predict, and its difference from the measured Delta is given in
units of: the report's spread (max - min of that family's prediction at that D over R, C, S x windows 0.05, 0.1, as the report
tabulates it), the report's planted bias and estimator sd at D 3.02 (REPORT.md 4.5), and the row's sigma of each kind (R, C, S).
The report states predictions at D 3.02, 3.01 and 3 only; D 3.022 to 3.030 are evaluated here from the stored coefficients and
are marked post hoc (the fits are the report's, the evaluation point is ours).
`--mutate shift` adds 1e-4 to the measured values; the largest |z| must then grow (the check can fail).
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import part2  # noqa: E402

REPORT_BIAS = {0.05: -1.9e-5, 0.1: -1.3e-5}   # planted bias of F's prediction at D 3.02, REPORT.md 4.5
REPORT_SD = {0.05: 1.6e-7}                     # estimator sd at D 3.02, window 0.05
STATED = {3.02}
WINDOWS = ("0.05", "0.1")
MODELS = ("R", "C", "S")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fits", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--out")
    ap.add_argument("--mutate", choices=["none", "shift"], default="none")
    ap.add_argument("--dmax", type=float, default=3.0305)
    a = ap.parse_args()
    fits = {m: json.load(open(os.path.join(a.fits, f"real_{m}.json"))) for m in MODELS}
    rows = [r for r in csv.DictReader(open(a.table)) if r["side"] == "below" and float(r["D"]) <= a.dmax]
    out = []
    for r in rows:
        D = float(r["D"])
        meas = float(r["Delta"]) + (1e-4 if a.mutate == "shift" else 0.0)
        sig = {m: float(r[f"sigma_{m}"]) for m in MODELS}
        rec = dict(D=D, M=int(r["M"]), Delta=meas, sigma=sig, stated_in_report=D in STATED, fam={})
        for fam in ("F", "P", "Q", "L"):
            preds = {}
            for m in MODELS:
                for w in WINDOWS:
                    b = fits[m][w]["best"].get(fam)
                    if b is None:
                        continue
                    preds[f"{m}{w}"] = float(part2.predict(b, np.array([D - 3.0]), float(w))[0])
            v = np.array(list(preds.values()))
            spread = float(v.max() - v.min())
            c05 = preds["C0.05"]
            d = c05 - meas
            rec["fam"][fam] = dict(pred_C005=c05, diff=d, spread=spread, lo=float(v.min()), hi=float(v.max()),
                                   diff_over_spread=d / spread if spread > 0 else None,
                                   diff_over_sigma={m: d / sig[m] for m in MODELS},
                                   diff_all={k: p - meas for k, p in preds.items()},
                                   inside_spread=bool(v.min() <= meas <= v.max()))
        rec["fam"]["F"]["diff_over_bias_C005"] = rec["fam"]["F"]["diff"] / REPORT_BIAS[0.05] if D == 3.02 else None
        rec["fam"]["F"]["diff_over_estimator_sd_C005"] = rec["fam"]["F"]["diff"] / REPORT_SD[0.05] if D == 3.02 else None
        out.append(rec)
    for rec in out:
        tag = "stated" if rec["stated_in_report"] else "post hoc"
        print(f"D {rec['D']} (M {rec['M']}, {tag})  measured {rec['Delta']:.9f}  sigma R {rec['sigma']['R']:.2e} C {rec['sigma']['C']:.2e} "
              f"S {rec['sigma']['S']:.2e}")
        for fam, f in rec["fam"].items():
            zs = f["diff_over_spread"]
            print(f"   {fam}: pred(C,0.05) {f['pred_C005']:.9f}  diff {f['diff']:+.3e}  spread {f['spread']:.3e} "
                  f"[{f['lo']:.7f},{f['hi']:.7f}]  diff/spread {zs if zs is None else round(zs, 2)}  "
                  f"diff/sigma R {f['diff_over_sigma']['R']:+.3g} C {f['diff_over_sigma']['C']:+.3g} S {f['diff_over_sigma']['S']:+.3g}"
                  f"  measured inside spread: {f['inside_spread']}")
        if rec["stated_in_report"]:
            f = rec["fam"]["F"]
            print(f"   F at the stated D: diff/planted bias {f['diff_over_bias_C005']:.2f}, diff/estimator sd {f['diff_over_estimator_sd_C005']:.1f}")
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    zmax = max(abs(f["diff_over_sigma"]["C"]) for rec in out for f in rec["fam"].values())
    print(f"max |diff/sigma_C| over rows and families: {zmax:.4g}")


if __name__ == "__main__":
    main()
