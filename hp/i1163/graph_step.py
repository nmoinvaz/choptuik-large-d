#!/usr/bin/env python3
"""Graph of #1163 stages B and C from step_table.py's CSVs: the size of the one Newton step per harmonic of p1 and for
dDelta, at the stored tail's start (T), the predicted state (P) and the released state (R), one panel per D.

    python3 -I graph_step.py OUT.svg STAGE_steps.csv [STAGE_steps.csv ...]
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, SERIES, Svg, axes, caption, footnote, host_specs, legend, marker  # noqa: E402

COLOR = {"T": SERIES[0], "P": SERIES[1], "R": SERIES[-1]}
SHAPE = {"T": "circle", "P": "diamond", "R": "square"}
OFF = {"T": -0.2, "P": 0.0, "R": 0.2}


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    rows = [r for p in sys.argv[2:] for r in csv.DictReader(open(p))]
    harms = [k[1:] for k in rows[0] if k[0] == "h" and k[1:].isdigit()]
    cols = [f"h{k}" for k in harms] + ["dDelta"]
    lg = math.log10
    Ds = sorted({int(float(r["D"])) for r in rows})
    ylo = 5 * math.floor((min(lg(abs(float(r[c]))) for r in rows for c in cols) - 1) / 5)
    W, L, R = 760, 70, 28
    pw, ph = W - L - R, 200
    svg = Svg(W)
    y0 = caption(svg, 16, 26, "Size of the one Newton step: p1's harmonics and dDelta",
                 "T: the stored tail's start, P: the predicted state, R: the released state. Step of the h13 target system, "
                 "taken once.") + 16
    print(f"{'D':>6} {'state':>6} " + " ".join(f"{c:>9}" for c in cols))
    for k, D in enumerate(Ds):
        top = y0 + k * (ph + 80)
        svg.text(16, top - 14, f"D {D}", size=12, fill=INK)
        xm, ym = axes(svg, L, top, pw, ph, (0.5, len(cols) + 0.5), (ylo, -7), "unknown", "log10 |step|",
                      xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
        for i, c in enumerate(cols):
            svg.text(xm(i + 1), top + ph + 15, c if c != "dDelta" else "Delta", size=11, anchor="middle")
        for r in rows:
            if int(float(r["D"])) != D:
                continue
            t = r["state"][0]
            vals = [abs(float(r[c])) for c in cols]
            print(f"{D:>6} {r['state']:>6} " + " ".join(f"{v:9.2e}" for v in vals))
            for i, (c, v) in enumerate(zip(cols, vals)):
                marker(svg, SHAPE[t], xm(i + 1 + OFF[t]), ym(lg(v)), COLOR[t], f"{r['state']} {c}: {v:.3e}")
        if k == 0:
            legend(svg, L + pw, top - 14, [("T", COLOR["T"]), ("P", COLOR["P"]), ("R", COLOR["R"])])
    body = y0 + len(Ds) * (ph + 80) - 10
    h = footnote(svg, ["hp/i1163/far_eval.py", "hp/i1163/step_table.py"], host_specs(), [], body,
                 repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(sys.argv[1], "w").write(svg.finish(h))
    print("wrote", sys.argv[1])


if __name__ == "__main__":
    main()
