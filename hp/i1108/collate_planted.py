#!/usr/bin/env python3
"""#1108: one table from the planted runs. python3 collate_planted.py DIR   (DIR holds planted_<name>.json)
Per run (variable set, r) and truth: F (calibrated on T1-T4), K*, the quoted bar F*E (median over seeds), the raw
E = F*E / F, the median and max |err|, the largest |err| / max(h, s) over seeds (ratio_max, the column F bounds
for the calibration cases), cover(val), and, against run e, the ratios of the bar and of E.
"""
import glob
import json
import os
import sys

D = sys.argv[1]
runs = {}
for f in sorted(glob.glob(os.path.join(D, "planted_*.json"))):
    name = os.path.basename(f)[8:-5]
    d = json.load(open(f))
    L = d["ladders"]
    v = L[list(L)[0]]
    runs[name] = (d, v)
base = runs.get("e")
print(f"{'run':8} {'truth':9} {'F':>5} {'K*':>3} {'bar':>9} {'E':>9} {'err_med':>9} {'err_max':>9} {'ratio_max':>9} {'cover':>5}"
      f" {'bar/e':>6} {'E/e':>6}")
for name, (d, v) in runs.items():
    F = v["F"]
    for t, tv in v["truths"].items():
        for row in tv["rows"]:
            bar = row["E_med"]
            if bar != bar:
                print(f"{name:8} {t:9} {F:5.2f}   -   quoted {row['quoted']:.0%}")
                continue
            be = ee = None
            if base and t in base[1]["truths"]:
                b = base[1]["truths"][t]["rows"][0]
                if b["E_med"] == b["E_med"]:
                    be, ee = bar / b["E_med"], (bar / F) / (b["E_med"] / base[1]["F"])
            print(f"{name:8} {t:9} {F:5.2f} {row['K_med']:3} {bar:9.2e} {bar / F:9.2e} {row['err_med']:9.2e} {row['err_max']:9.2e}"
                  f" {row.get('ratio_max', float('nan')):9.2f} {row['cover_val']:5.0%}"
                  f" {be if be is None else round(be, 2)!s:>6} {ee if ee is None else round(ee, 2)!s:>6}")
