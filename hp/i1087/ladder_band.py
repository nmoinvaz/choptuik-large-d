#!/usr/bin/env python3
"""data/ladder_fit_band.csv: the ladder fit's Delta and E at the D of the band D 253-260's weak rows (#1177 step 3, option C).

    cd hp && python3 i1087/predict.py RAW/I1098-mac-a/ladder_records --targets=D1,D2,... --seeds=40 --out=PREFIX
    cd hp && python3 i1087/ladder_band.py PREFIX.csv [--out=data/ladder_fit_band.csv]

predict.py (the ladder fit's rule on the 22 ladder records, its value at each target, E = F_t max(h, s) with F_t calibrated on planted truths,
its coverage check and its two controls) is run once for every D wanted. This script turns its csv into the file export_delta_all.py reads:
D as written, Delta, E, F, h, s, the central candidate, and "use": "check" for the D that hold a direct solve (the solves the fit is checked
against: #1177's D 253.068, 255.055, 256.569, 258.068, 259.0, 259.8994 and 259.903, #1087's D 263, 265.08 and 267), "row" for every other D, a weak row of the
band that takes the fit's value. "input" is the fingerprint of the ladder records the prediction was made from (export_delta_all.ladder_input
of the table's rows); --verify of the exporter compares it with the table's.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)

CHECK_D = (253.06821491606533, 255.05502977642467, 256.5686101485725, 258.06797467813294, 259.89943950473935, 259.0, 259.903, 263.0, 265.08, 267.0)
COLS = ["D", "Delta", "E", "F", "h", "s", "central", "n_cands", "n_records", "use", "input"]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--out=")), os.path.join(HP, "data", "ladder_fit_band.csv"))
    if not args:
        raise SystemExit(__doc__)
    import export_delta_all as X
    table = list(csv.DictReader(open(X.OUT)))
    fp = X.ladder_input(table)
    rows = []
    for f in args:
        rows += list(csv.DictReader(open(f)))
    seen = set()
    for r in rows:
        if r["D_str"] in seen:
            raise SystemExit(f"D {r['D_str']} twice")
        seen.add(r["D_str"])
    rows.sort(key=lambda r: float(r["D_str"]))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        for r in rows:
            use = "check" if any(abs(float(r["D_str"]) - d) < 1e-9 for d in CHECK_D) else "row"
            w.writerow(dict(D=r["D_str"], Delta=r["Delta_pred"], E=r["E"], F=r["F"], h=r["h"], s=r["s"], central=r["central"],
                            n_cands=r["n_cands"], n_records=r["n_records"], use=use, input=fp))
    n = {u: sum(1 for r in rows if (("check" if any(abs(float(r["D_str"]) - d) < 1e-9 for d in CHECK_D) else "row") == u)) for u in ("row", "check")}
    print(f"{len(rows)} rows -> {out}: {n['row']} row, {n['check']} check; input {fp}")


if __name__ == "__main__":
    main()
