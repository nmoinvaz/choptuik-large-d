#!/usr/bin/env python3
"""data/ladder_fit_band.csv: the ladder fit's Delta and E at the D of the band D 253-260's weak rows (#1177 step 3, option C).

    cd hp && python3 i1087/predict.py RAW/I1098-mac-a/ladder_records --targets=D1,D2,... --seeds=40 --out=PREFIX
    cd hp && python3 i1087/ladder_band.py PREFIX.csv [--out=data/ladder_fit_band.csv]

predict.py (the ladder fit's rule on the 22 ladder records, its value at each target, E = F_t max(h, s) with F_t calibrated on planted truths,
its coverage check and its two controls) is run once for every D wanted. This script turns its csv into the file export_delta_all.py reads:
D as written, Delta, E, F, h, s, the central candidate, and "use": "check" for the D that hold a direct solve (the solves the fit is checked
against: mm5's D 216.131, 228.131 and 245.637 (below the fit's lowest record, D 250), #1177's D 253.068, 255.055, 256.569, 258.068, 259.0, 259.8994, 259.903 and 330, #1087's D 263, 265.08 and 267), "open" for D 1414, where the
fit's coverage check fails and the held-bias row stays (its value is kept here, not in the table), "row" for every other D, a row of the table that
takes the fit's value (the band's weak rows, the series rows of D 260 to 390, the held-bias rows of D 400, 2828.43 and 5656.85). "input" is the fingerprint of the ladder records the prediction was made from (export_delta_all.ladder_input
of the table's rows); --verify of the exporter compares it with the table's.
Each Delta is the fit's value at the exact decimal of its D string, which --verify re-evaluates (band_check.py) on the check D and the held-bias rows.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)

CHECK_D = (216.13125, 228.13125, 245.6366177558899, 253.06821491606533, 330.0, 255.05502977642467, 256.5686101485725, 258.06797467813294, 259.89943950473935, 259.0, 259.903, 263.0, 265.08, 267.0)
OPEN_D = (1414.0,)
COLS = ["D", "Delta", "E", "F", "h", "s", "central", "n_cands", "n_records", "use", "input"]


def use_of(D):
    """"check" for a D with a direct solve the fit is checked against, "open" for D 1414, "row" for the rest"""
    d = float(D)
    return "check" if any(abs(d - c) < 1e-9 for c in CHECK_D) else "open" if any(abs(d - c) < 1e-9 for c in OPEN_D) else "row"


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
            w.writerow(dict(D=r["D_str"], Delta=r["Delta_pred"], E=r["E"], F=r["F"], h=r["h"], s=r["s"], central=r["central"],
                            n_cands=r["n_cands"], n_records=r["n_records"], use=use_of(r["D_str"]), input=fp))
    n = {u: sum(1 for r in rows if use_of(r["D_str"]) == u) for u in ("row", "check", "open")}
    print(f"{len(rows)} rows -> {out}: {n['row']} row, {n['check']} check, {n['open']} open; input {fp}")


if __name__ == "__main__":
    main()
