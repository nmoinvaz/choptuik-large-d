#!/usr/bin/env python3
"""Score the predictions of the low-D refit (data/formula_cut_lowD_predict.csv, #1206) at the walk points solved after it.
At each predicted D the walk has: fit - walk against the spread over cells the prediction quoted, form P's miss, and the
miss of the walk's own starting guess (a parabola through its last three points). Writes data/formula_cut_lowD_score.csv.

    cd hp && python3 formula_cut_lowD_score.py --walk=POINTS.csv [--mutate=shift]

POINTS.csv is a walk's points table with the columns W, D, Delta0, Delta, e320_estimate and verdict. Exit 1 if the fit
is farther from any walk value than the walk's own starting guess. --mutate=shift scores each point against the next
prediction and must exit 1."""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "formula_cut_lowD_score.csv")
COLS = ["k", "W", "D", "walk", "fit_minus_walk", "spread_cells", "miss_over_spread", "e320_estimate", "start_minus_walk",
        "P_minus_walk"]


def main():
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    mp.mp.dps = 40
    shift = {"shift": 1}.get(opts.get("mutate"), 0)
    pred = list(csv.DictReader(open(os.path.join(HERE, "data", "formula_cut_lowD_predict.csv"))))
    walk = {float(r["D"]): r for r in csv.DictReader(open(opts["walk"])) if r["verdict"] == "PASS"}
    rows = []
    for i, p in enumerate(pred[:len(pred) - shift]):
        w = walk.get(float(p["D"]))
        if w is None:
            continue
        q, v = pred[i + shift], mp.mpf(w["Delta"])
        miss, spread = mp.mpf(q["pred_selected"]) - v, mp.mpf(q["spread_cells"])
        rows.append(dict(zip(COLS, [p["k"], w["W"], p["D"], mp.nstr(v, 20)] + [mp.nstr(x, 4) for x in (
            miss, spread, abs(miss) / spread, mp.mpf(w["e320_estimate"]), mp.mpf(w["Delta0"]) - v,
            mp.mpf(q["pred_P_form"]) - v)])))
    if not rows:
        sys.exit("no predicted D in the walk table")
    print("| " + " | ".join(COLS) + " |\n|" + "---|" * len(COLS))
    for r in rows:
        print("| " + " | ".join(r[c] for c in COLS) + " |")
    worse = [r["k"] for r in rows if abs(float(r["fit_minus_walk"])) >= abs(float(r["start_minus_walk"]))]
    out = [r["k"] for r in rows if float(r["miss_over_spread"]) > 1]
    print(f"{len(rows)} points; outside the quoted spread: {len(out)}; farther than the walk's own start: {len(worse)}")
    if not shift:
        with open(OUT, "w", newline="") as f:
            t = csv.DictWriter(f, COLS, lineterminator="\n")
            t.writeheader()
            t.writerows(rows)
    return 1 if worse else 0


if __name__ == "__main__":
    sys.exit(main())
