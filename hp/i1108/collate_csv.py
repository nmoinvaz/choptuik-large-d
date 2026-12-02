#!/usr/bin/env python3
"""#1108: wfit.csv from the planted and real JSONs. python3 collate_csv.py ROOT > wfit.csv
ROOT holds the run folders listed in PLANTED and REAL (the raw-data folder I1108-mac). One row per run and planted
truth (kind planted) or per real fit (kind real).

Columns: kind, run, variable (e = 1/(D-s), w = the conformal variable, e+w = both candidate sets), r, ladder (X = the
20 points, X22 = those plus D 10000 and 20000), D_range, n_points, seeds (planted: calibration seeds 1..S/2,
validation S/2+1..S), truth (T1..T5, B@r a branch point at -r, P@ep a pole at +ep; real = the stored ladder), sigma
(planted per-point noise, 1e-25), degree_K (K* of the central fit; planted: median over seeds), D0, F, delta_inf (real
only, 1e-24 resolution as ladder_fit.py prints it), bar (F x max(h, s): a spread over fit choices times a safety factor
calibrated on T1-T4, not an enclosure; planted: median over seeds), h, s (real only), err_med and err_max (planted:
|fit - truth| over seeds), ratio_max (planted: largest |err| / max(h, s) over seeds), cover_val (planted: fraction of
validation seeds with |err| <= bar), resid_max and loo_max (real: checks 1 and 2, in sigma), notes.
"""
import csv
import glob
import json
import os
import sys

# (folder, ladder, seeds, note)
PLANTED = [
    ("planted_X_s20", "X", 20, ""),
    ("planted_X_s40", "X", 40, "F_w 2.32 here against 1.43 at 20 seeds: the 20-seed calibration of w is too small"),
    ("planted_X22_s20", "X22", 20, ""),
    ("planted_X22_s40", "X22", 40, ""),
]
# (folder, ladder, note)
REAL = [
    ("real20_F20", "X", "F from planted_X_s20"),
    ("real20_F40", "X", "F from planted_X_s40; e is unchanged (F 2.7154 at both)"),
    ("real22_Fx", "X22", "F of X (20 points); w at 3.26 would be its own"),
    ("real22_Fx22", "X22", "F from planted_X22_s20"),
    ("regress", "X", "regression: e must equal I1098-mac-a/fit20 (Delta_inf and bar)"),
]
COLS = ["kind", "run", "variable", "r", "ladder", "D_range", "n_points", "seeds", "truth", "sigma", "degree_K", "D0", "F",
        "delta_inf", "bar", "h", "s", "err_med", "err_max", "ratio_max", "cover_val", "resid_max", "loo_max", "notes"]


def varname(vars_, stem):
    if any(v.startswith("w") for v in vars_) and any(v.startswith("1/") for v in vars_):
        return "e+w"
    return "w" if vars_[0].startswith("w") else "e"


def g(x):
    return "" if x is None else (f"{x:.6g}" if isinstance(x, float) else str(x))


def main(root):
    out = csv.DictWriter(sys.stdout, fieldnames=COLS, lineterminator="\n")
    out.writeheader()
    for folder, lad, seeds, note in PLANTED:
        for f in sorted(glob.glob(os.path.join(root, folder, "planted_*.json"))):
            stem = os.path.basename(f)[8:-5]
            d = json.load(open(f))
            v = d["ladders"][list(d["ladders"])[0]]
            D = v["D"]
            for t, tv in v["truths"].items():
                for row in tv["rows"]:
                    if row["E_med"] != row["E_med"]:
                        continue
                    out.writerow(dict(
                        kind="planted", run=f"{folder}/{stem}", variable=varname(d["vars"], stem),
                        r=g(d["r"]) if varname(d["vars"], stem) != "e" else "", ladder=lad,
                        D_range=f"{D[0]:g}-{D[-1]:g}", n_points=len(D), seeds=seeds, truth=t, sigma=g(row["sigma"]),
                        degree_K=row["K_med"], D0=g(row["D0_med"]), F=g(v["F"]), bar=g(row["E_med"]),
                        err_med=g(row["err_med"]), err_max=g(row["err_max"]), ratio_max=g(row.get("ratio_max")),
                        cover_val=g(row["cover_val"]), notes=note))
    for folder, lad, note in REAL:
        for f in sorted(glob.glob(os.path.join(root, folder, "real*.json"))):
            stem = os.path.basename(f)[:-5]
            d = json.load(open(f))
            Ds = sorted(float(k) for k in d["points"])
            c = d["central"]
            loo = d["check_loo"]
            lm = max(abs(x) for x in (loo.values() if isinstance(loo, dict) else loo))
            vs = d.get("vars")
            tag = stem.split("_", 1)[1] if "_" in stem else stem
            variable = "e+w" if tag.startswith("ew") else ("w" if tag.startswith("w") else "e")
            nt = note + ("; F set to e's, not w's own" if tag.startswith("w_Fe") else "")
            out.writerow(dict(
                kind="real", run=f"{folder}/{stem}", variable=variable, r="0.055" if variable != "e" else "",
                ladder=lad, D_range=f"{Ds[0]:g}-{Ds[-1]:g}", n_points=len(Ds), truth="real", degree_K=c[2], D0=g(d["D0"]),
                F=g(d["F"]), delta_inf=d["Delta_inf"], bar=g(d["E"]), h=g(d["h"]), s=g(d["s"]),
                resid_max=g(d["check_max_resid"]), loo_max=g(lm), notes=f"{nt}; central {c[0]} level {c[1]}"))


if __name__ == "__main__":
    main(sys.argv[1])
