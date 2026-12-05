#!/usr/bin/env python3
"""Graph of #1163 stage A from f_table.py's CSV: max |F| of the h13 target system per equation block, at the stored tail's
start (T), the predicted state (P) and the released state (R), D 20000 and D 50000.

    python3 -I graph_F.py STAGE_F.csv OUT.svg
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, SERIES, Svg, axes, caption, footnote, host_specs, legend, marker  # noqa: E402

BLOCKS = ["centre", "seg1", "seg2", "seg3", "seg4", "horizon", "phase"]
COLOR = {"T": SERIES[0], "P": SERIES[1], "R": SERIES[-1]}
SHAPE = {"T": "circle", "P": "diamond", "R": "square"}
OFF = {"T": -0.2, "P": 0.0, "R": 0.2}


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    rows = list(csv.DictReader(open(sys.argv[1])))
    lg = math.log10
    W, L, R = 760, 70, 28
    pw, ph = W - L - R, 200
    svg = Svg(W)
    y0 = caption(svg, 16, 26, "Residual F of the h13 target system, per equation block",
                 "T: the stored tail's start, P: the predicted state, R: the released state. Phase is the last row.") + 16
    print(f"{'state':>7} " + " ".join(f"{b:>9}" for b in BLOCKS))
    for k, D in enumerate(("20000", "50000")):
        top = y0 + k * (ph + 80)
        svg.text(16, top - 14, f"D {D}", size=12, fill=INK)
        xm, ym = axes(svg, L, top, pw, ph, (0.5, 7.5), (-92, -9), "equation block", "log10 max |F|",
                      xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
        for i, b in enumerate(BLOCKS):
            svg.text(xm(i + 1), top + ph + 15, b, size=11, anchor="middle")
        for r in rows:
            if float(r["D"]) != float(D):
                continue
            t = r["state"][0]
            print(f"{r['state']:>7} " + " ".join(f"{float(r[b]):9.2e}" for b in BLOCKS))
            for i, b in enumerate(BLOCKS):
                v = float(r[b])
                marker(svg, SHAPE[t], xm(i + 1 + OFF[t]), ym(lg(v)), COLOR[t], f"{r['state']} {b}: {v:.3e}")
        if k == 0:
            legend(svg, L + pw, top - 14, [("T", COLOR["T"]), ("P", COLOR["P"]), ("R", COLOR["R"])])
    body = y0 + 2 * (ph + 80) - 10
    h = footnote(svg, ["hp/i1163/far_eval.py", "hp/i1163/f_table.py"], host_specs(), [], body,
                 repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(sys.argv[2], "w").write(svg.finish(h))
    print("wrote", sys.argv[2])


if __name__ == "__main__":
    main()
