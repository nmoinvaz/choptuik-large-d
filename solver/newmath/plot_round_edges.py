#!/usr/bin/env python3
"""plot_round_edges.py [--check]: solver/newmath/round_edges.svg, the D where the l-lobed shape of solution 1 starts to
grow, against l, beside the light ring's end (round_edges_summary.csv, round_edges_first_zeros.csv,
ring_end_waves_ends.csv; notes/OUT_OF_ROUND_EDGES.md).  Prints the plotted numbers.  --check compares the file with the
one this would write."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

DEND = 3.46266
FORECAST = {5: 3.573, 10: 3.524}                             # written before l = 5 and 10 were solved


def read(name):
    with open(os.path.join(HERE, name), newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def main():
    second = {int(r["l"]): float(r["D"]) for r in read("round_edges_summary.csv")}
    first = {int(r["l"]): float(r["D"]) for r in read("round_edges_first_zeros.csv")}
    waves = {int(r["l"]): float(r["D_zero_table"]) for r in read("ring_end_waves_ends.csv")}
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "More lobes start to grow only at lower D, closer to where the closed light ray ends",
                  "Solution 1. Below its D a shape with l lobes grows. Left: D against l. Right: the distance to the ray's end at 3.4627, "
                  "beside the ends of test-field waves (both scales logarithmic).")
    col2, col1, colw = G.SERIES[0], G.SERIES[2], G.SERIES[1]
    top, height = y + 40, 380
    X, Y = G.axes(svg, 70, top, 380, height, (1, 11), (3.4, 4.0), "l, the number of lobes", "D where the shape starts to grow",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
    svg.line(X(1), Y(DEND), X(11), Y(DEND), G.INK_SOFT, 1.2)
    svg.text(X(10.9), Y(DEND) + 15, "light ring's end, 3.4627", size=11, fill=G.INK, anchor="end")
    for l, D in sorted(first.items()):
        G.marker(svg, "square", X(l), Y(D), col1, f"first program, l {l}: D {D:.3f}")
    for l, D in sorted(second.items()):
        G.marker(svg, "circle", X(l), Y(D), col2, f"second program, l {l}: D {D:.4f}")
    for l, D in FORECAST.items():
        G.marker(svg, "cross", X(l) + 12, Y(D), colw, f"forecast before solving, l {l}: D {D:.3f}")
    for l, D in sorted(second.items()):
        svg.text(X(l) + 8, Y(D) - 9, f"{D:.3f}", size=11, fill=G.INK)
    for i, (shape, col, text) in enumerate((("circle", col2, "second program (light-cone solve)"), ("square", col1, "first program (time stepping)"),
                                            ("cross", colw, "forecast written before solving"))):
        G.marker(svg, shape, X(5.2), Y(3.96) + 18 * i, col, text)
        svg.text(X(5.2) + 11, Y(3.96) + 18 * i + 4, text, size=11, fill=G.INK)
    X2, Y2 = G.axes(svg, 565, top, 400, height, (1.7, 150, "log"), (0.008, 0.8, "log"), "l (log scale)", "D − 3.4627 (log scale)",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for data, col, shape, name in ((waves, colw, "diamond", "test-field wave"), (second, col2, "circle", "shape")):
        pts = sorted(data.items())
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{X2(l):.1f},{Y2(D - DEND):.1f}" for l, D in pts) + '"/>')
        for l, D in pts:
            G.marker(svg, shape, X2(l), Y2(D - DEND), col, f"{name}, l {l}: D − 3.4627 = {D - DEND:.4f}")
    svg.text(X2(2.6), Y2(0.42), "shapes (metric and field)", size=12, fill=col2)
    svg.text(X2(14), Y2(0.085), "ends of test-field waves", size=12, fill=colw)
    print("l, D second, D first, D forecast")
    for l in sorted(set(second) | set(first)):
        print(l, f"{second[l]:.5f}" if l in second else "-", first.get(l, "-"), FORECAST.get(l, "-"))
    print("l, l', power of D - 3.4627 between them (shapes; waves)")
    for data in (second, waves):
        ls = sorted(data)
        for a, b in zip(ls, ls[1:]):
            print(a, b, f"{math.log((data[a] - DEND) / (data[b] - DEND)) / math.log(b / a):.3f}")
    h = G.footnote(svg, ["solver/newmath/round_edges_summary.csv", "round_edges_first_zeros.csv", "ring_end_waves_ends.csv"], None,
                   ["numerical evidence"], top + height + 46, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "round_edges.svg")
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as f:
            same = f.read() == text
        print("round_edges.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
