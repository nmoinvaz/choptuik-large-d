#!/usr/bin/env python3
"""plot_round_edges.py [--check]: solver/newmath/round_edges.svg, the D where the l-lobed shape of solution 1 starts to
grow, against l, beside the light ring's end (round_edges_summary.csv, round_edges_first_zeros.csv,
ring_end_waves_ends.csv; notes/OUT_OF_ROUND_EDGES.md).  Also round_edges_list.csv: for the shapes and for the ends of
the test-field waves, the power of D - 3.4627 between neighbouring l, and the limit, factor and power of D = limit +
A / l^p through three neighbouring l.  The waves' limit is known (the ray's end), which tests that fit.  --check compares
both files with the ones this would write."""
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


def through(pts):
    """(limit, p) of D = limit + A / l^p through three (l, D), or (nan, nan) if no p between 0.02 and 20 does"""
    (a, Da), (b, Db), (c, Dc) = pts
    f = lambda p: (a ** -p - b ** -p) / (b ** -p - c ** -p) - (Da - Db) / (Db - Dc)
    lo, hi = 0.02, 20.0
    if f(lo) * f(hi) > 0:
        return float("nan"), float("nan")
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(lo) * f(mid) > 0 else (lo, mid)
    A = (Da - Db) / (a ** -lo - b ** -lo)
    return Dc - A * c ** -lo, lo


def table(families):
    rows = ["family,l,D,D_minus_end,power_from_previous,fit_limit,fit_power"]
    for name, data in families:
        ls = sorted(data)
        for i, l in enumerate(ls):
            power = "" if not i else f"{math.log((data[ls[i - 1]] - DEND) / (data[l] - DEND)) / math.log(l / ls[i - 1]):.3f}"
            limit = p = ""
            if i >= 2:
                z, q = through([(v, data[v]) for v in ls[i - 2:i + 1]])
                limit, p = f"{z:.4f}", f"{q:.3f}"
            rows.append(f"{name},{l},{data[l]:.5f},{data[l] - DEND:.5f},{power},{limit},{p}")
    return "\n".join(rows) + "\n"


def emit(name, text):
    out = os.path.join(HERE, name)
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as f:
            same = f.read() == text
        print(name, "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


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
        G.marker(svg, "square", X(l) - 10, Y(D), col1, f"first program, l {l}: D {D:.3f}")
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
    listed = table((("shape", second), ("wave", waves)))
    print(listed, end="")
    h = G.footnote(svg, ["solver/newmath/round_edges_summary.csv", "round_edges_first_zeros.csv", "ring_end_waves_ends.csv"], None,
                   ["numerical evidence"], top + height + 46, "https://github.com/nmoinvaz/choptuik-large-d")
    return emit("round_edges.svg", svg.finish(h)) | emit("round_edges_list.csv", listed)


if __name__ == "__main__":
    sys.exit(main())
