#!/usr/bin/env python3
"""#1162 step 3's graph: each block's relative error at D 50000, from heldout.csv.

    python3 -I heldout_graph.py heldout.csv OUT.svg

One marker per block and fit: the error of the block's prediction, relative to the block's largest value, against the solved
D 50000 state. The dashed line is the aim, 1e-8. A spread over fit choices is not drawn; it equals the error to under 1%.
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote, legend, marker  # noqa: E402

FITS = [("issue", 2, "circle", "issue set, degree 2"), ("issue", 1, "square", "issue set, degree 1"),
        ("ladder", 2, "diamond", "all D below, degree 2"), ("ladder", 1, "triangle", "all D below, degree 1"),
        ("ladder", 0, "cross", "nearest D as is")]


def main():
    src, out = sys.argv[1:3]
    rows = [r for r in csv.DictReader(open(src)) if r["target"] == "50000.0" and r["err_rel"]]
    blocks = []
    for r in rows:
        if r["block"] not in blocks:
            blocks.append(r["block"])
    val = {(r["set"], int(r["deg"]), r["block"]): float(r["err_rel"]) for r in rows}
    lo = 10 ** math.floor(math.log10(min(val.values())))
    hi = 10 ** math.ceil(math.log10(max(val.values())))
    W, H = 1100, 470
    svg = Svg(W)
    svg.text(16, 24, "D 50000 predicted from smaller D, error of each block against the solved state", size=15,
             fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "released form-S states, M 48; error relative to the block's largest value; p1 is the worst of "
             "its harmonics k ≤ 13", size=11)
    x0, top, pw, ph = 90, 80, 960, 290
    legend(svg, W - 16, 64, [(lab, SERIES[i]) for i, (_, _, _, lab) in enumerate(FITS)])
    xl, yl = axes(svg, x0, top, pw, ph, (-0.5, len(blocks) - 0.5), (lo, hi, "log"), "block", "relative error",
                  xfmt=lambda v: "", yfmt=lambda v: f"{v:.0e}")
    svg.add(f'<path d="M{x0},{yl(1e-8):.1f} L{x0 + pw},{yl(1e-8):.1f}" fill="none" stroke="{INK_SOFT}" stroke-width="1" '
            f'stroke-dasharray="4 4"/>')
    svg.text(x0 + pw - 4, yl(1e-8) - 6, "aim 1e-8", size=10, fill=INK_SOFT, anchor="end")
    for j, b in enumerate(blocks):
        svg.text(xl(j), top + ph + 15, b, size=10, anchor="middle")
        for i, (variant, deg, shape, lab) in enumerate(FITS):
            v = val.get((variant, deg, b))
            if v is not None:
                marker(svg, shape, xl(j) + (i - 2) * 10, yl(v), SERIES[i], f"{lab}, {b}: {v:.3g}")
    h = footnote(svg, ["I1098-mac-a/ladder_records (D 622-20000), I1098-dh610 D 32000 and I1098-mm5 D 50000 tails",
                       "hp/i1162/heldout.py"], None,
                 ["issue set, degree 2: p1 k = 15, 17 have no prediction (D 32000 released h13); its p1 point covers k ≤ 13"],
                 top + ph + 50, "github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(max(H, h)))


if __name__ == "__main__":
    main()
