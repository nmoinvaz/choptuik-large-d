#!/usr/bin/env python3
"""#1162 step 1's graph: the x of the one node that moves with D (node 4), from layout_nodes.csv.

    python3 -I layout_graph.py layout_nodes.csv OUT.svg

Left: node 4's x against D, the dashed line 1/sqrt(2). Right: n (1/sqrt(2) - x) against D, flat where x follows one smooth
function of 1/n (D 10000 and up) and jumping where the last node was moved by hand or by the relayout rule below that.
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote, marker  # noqa: E402

R2 = 1 / math.sqrt(2)


def main():
    src, out = sys.argv[1:3]
    rows = [r for r in csv.DictReader(open(src)) if r["node"] == "4"]
    seen = {}
    for r in rows:  # one point per D (D 50000 has three states with the same x)
        seen[float(r["D"])] = (float(r["n"]), float(r["x"]))
    pts = sorted((D, n, x) for D, (n, x) in seen.items())
    W, H = 1100, 420
    svg = Svg(W)
    svg.text(16, 24, "The last node's x against D (the only node of the five that moves)", size=15, fill=INK_SOFT,
             weight="bold")
    svg.text(16, 42, "released form-S states, M 48; nodes 0-3 stay at 0.3, 0.4, 0.5, 0.6", size=11)
    pw, ph, top = 420, 280, 70
    xl, yl = axes(svg, 80, top, pw, ph, (pts[0][0] * 0.8, pts[-1][0] * 1.25, "log"), (0.699, 0.7075), "D", "node 4's x",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.4f}")
    svg.add(f'<path d="M80,{yl(R2):.1f} L{80 + pw},{yl(R2):.1f}" fill="none" stroke="{INK_SOFT}" stroke-width="1" '
            f'stroke-dasharray="4 4"/>')
    svg.text(80 + pw - 4, yl(R2) + 14, "1/√2", size=10, fill=INK_SOFT, anchor="end")
    for D, n, x in pts:
        marker(svg, "circle", xl(D), yl(x), SERIES[0] if D >= 10000 else SERIES[1], f"D {D:g}: x = {x!r}")
    x0 = 80 + pw + 110
    xr, yr = axes(svg, x0, top, pw, ph, (pts[0][0] * 0.8, pts[-1][0] * 1.25, "log"), (3.0, 16.0), "D",
                  "n (1/√2 − x)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<path d="M{x0},{yr(10 * R2):.1f} L{x0 + pw},{yr(10 * R2):.1f}" fill="none" stroke="{INK_SOFT}" '
            f'stroke-width="1" stroke-dasharray="4 4"/>')
    svg.text(x0 + 6, yr(10 * R2) - 6, "10/√2 = 7.071", size=10, fill=INK_SOFT)
    for D, n, x in pts:
        marker(svg, "circle", xr(D), yr(n * (R2 - x)), SERIES[0] if D >= 10000 else SERIES[1],
               f"D {D:g}: n (1/sqrt(2) - x) = {n * (R2 - x):.5f}")
    svg.text(80 + pw / 2, top + ph + 52, "blue: D at least 10000, x on one smooth function of 1/n; orange: below", size=10,
             anchor="middle")
    h = footnote(svg, ["I1098-mac-a/ladder_records (D 622-20000), I1098-dh610 D 32000 and I1098-mm5 D 50000 tails",
                       "hp/i1162/layout.py"], None, [], top + ph + 70, "github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(max(H, h)))


if __name__ == "__main__":
    main()
