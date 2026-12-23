#!/usr/bin/env python3
"""The low-frequency zero x2 of the D = infinity problem by the number of harmonics M (#1326, notes/HARMONY.md).

    python3 solver/inner_stokes/x2_zero_by_M.py RAW/I1326-macm3 solver/inner_stokes/data/x2_zero_by_M.csv     (from the root)

M = 3 and 5 come from hp/i1080/zeros.csv, M = 7 from m7_zero_mp.py's record m7x2/n12.json in the raw folder. The columns are
the ratios of neighboring harmonics' amplitudes and the distance in (A, omega/omega_inf) from the zero two harmonics below.
"""
import csv
import json
import os
import sys
from math import hypot

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REC = "m7x2/n12.json"


def main(raw, out):
    zeros = {r["M"]: r for r in csv.DictReader(open(os.path.join(ROOT, "hp/i1080/zeros.csv"))) if r["zero"] == "x2"}
    recs = []
    for M, method in ((3, "certified zero, Theorem A(M = 3) box"), (5, "hier_nb.py walk, iteration 7")):
        r = zeros[str(M)]
        recs.append(([r["A"], r["wf"]] + [r[f"{c}{n}"] for n in range(3, M + 1, 2) for c in "BC"], method, "hp/i1080/zeros.csv"))
    d = json.load(open(os.path.join(raw, REC)))
    recs.append((d["zero"], f"m7_zero_mp.py Newton, radius {d['path'][2]}, iteration {d['zero_it']}", f"I1326-macm3/{REC}"))
    rows, prev = [], None
    for strs, method, source in recs:
        p = [float(x) for x in strs]
        M = len(p) - 1
        F = [p[0]] + [hypot(p[k], p[k + 1]) for k in range(2, M + 1, 2)]
        ratio = [f"{b / a:.4f}" for a, b in zip(F, F[1:])] + ["", ""]
        rows.append({"zero": "x2", "M": M, "A": f"{p[0]:.9f}", "w_over_winf": f"{p[1]:.9f}", "F3_over_F1": ratio[0], "F5_over_F3": ratio[1],
                     "F7_over_F5": ratio[2], "shift_from_M_minus_2": f"{hypot(p[0] - prev[0], p[1] - prev[1]):.4f}" if prev else "",
                     "method": method, "source": source})
        prev = p
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
