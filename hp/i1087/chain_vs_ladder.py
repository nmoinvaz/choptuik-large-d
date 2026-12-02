#!/usr/bin/env python3
"""#1087: a held chain's Delta against the full system's, the ladder fit's prediction at the same D (i1087/predict.py's
CSV). Chain points come from delta_all.csv's chain_fit rows, from a chain's anm_run.jsonl records (each converged
step's accepted attempt: D_str, Delta), or from held_control.py's control_<arm>.csv (its converged rows). A point is
matched to a prediction when their D agree to 1e-6.

    cd hp && python3 i1087/chain_vs_ladder.py PRED.csv (data/delta_all.csv | LEG/anm_run.jsonl | control_M.csv ...)
        [--out OUT.csv] [--label NAME]

Prints and writes D, Delta_chain, Delta_pred, E (the prediction's bar), chain - pred and, for delta_all rows, the row's
own err.
"""
import csv
import json
import os
import sys

import mpmath as mp


def chain_points(paths):
    pts = []
    for p in paths:
        if p.endswith(".csv"):
            for r in csv.DictReader(open(p)):
                if "arm" in r:                          # held_control.py's control_<arm>.csv: converged rows
                    if r["converged"] == "1":
                        pts.append((r["D"], r["Delta"], "", f"{os.path.basename(p)} arm {r['arm']}"))
                elif r["kind"] == "chain_fit":
                    pts.append((r["D"], r["Delta"], r["err"], r["source"]))
        else:
            for line in open(p):
                rec = json.loads(line)
                if not rec.get("converged"):
                    continue
                for a in rec.get("attempts", []):
                    if a.get("accepted"):
                        pts.append((a["D_str"], a["Delta"], "", os.path.relpath(p)))
    return pts


def main(argv):
    out, label = "", ""
    if "--out" in argv:
        i = argv.index("--out")
        out = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if "--label" in argv:
        i = argv.index("--label")
        label = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    mp.mp.dps = 50
    pred = [(float(r["D"]), mp.mpf(r["Delta_pred"]), r["E"]) for r in csv.DictReader(open(argv[0]))]
    rows, used = [], set()
    for d, v, err, src in chain_points(argv[1:]):
        for k, (Dp, p, E) in enumerate(pred):
            if abs(Dp - float(d)) < 1e-6 and k not in used:
                used.add(k)
                rows.append(dict(chain=label, D=d, Delta_chain=v, Delta_pred=mp.nstr(p, 40), E=E,
                                 diff=mp.nstr(mp.mpf(v) - p, 6), err_row=err, source=src))
    rows.sort(key=lambda r: float(r["D"]))
    print(f"{'D':>12} {'chain - pred':>13} {'E':>8} {'row err':>8}")
    for r in rows:
        print(f"{float(r['D']):12.6f} {r['diff']:>13} {float(r['E']):8.1e} {r['err_row']:>8}")
    if out:
        new = not os.path.exists(out)
        with open(out, "a", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            if new:
                wr.writeheader()
            wr.writerows(rows)
    return 0 if rows else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
