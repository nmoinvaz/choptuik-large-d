#!/usr/bin/env python3
"""plot_ring_end.py [--check]: solver/newmath/ring_end.svg, the two closed light rays of solution 1 coming together and how long a ray stays above the end
(ring_end_rings.csv, ring_end_rays.csv; notes/RING_END.md).  Prints the plotted numbers.  --check compares the file with the one this would write."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
from ring_end import FORECAST  # noqa: E402

DEND = 3.46266


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def main():
    rings = [r for r in read("ring_end_rings.csv") if r["sampling"] == "nq160"]
    rays = {}
    for r in read("ring_end_rays.csv"):
        rays[float(r["D"])] = (float(r["half_echoes_0.1_low"]), float(r["half_echoes_0.1_high"]))
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Two closed rays come together at D 3.4627, and a ray started on the last one leaves slowly",
                  "Solution 1. A ray that returns to its start every half echo is a closed ray. Left and middle: the two closed rays. Right: a ray started on the stable one, above the end.")
    top, height, w, gap = y + 30, 360, 245, 75
    stable = [(float(r["D"]), float(r["x"]), float(r["trace"]), float(r["turns"])) for r in rings if r["kind"] == "stable"]
    unstable = [(float(r["D"]), float(r["x"]), float(r["trace"]), float(r["turns"])) for r in rings if r["kind"] == "unstable"]
    col_s, col_u = G.SERIES[0], G.SERIES[2]
    X, Y = G.axes(svg, 70, top, w, height, (3.39, 3.47), (0.29, 0.44), "D", "radius x of the ray at the start of a half echo", xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:.2f}")
    svg.line(X(DEND), top, X(DEND), top + height, G.INK_SOFT, 1.2)
    svg.text(X(DEND) - 5, top + 14, "end 3.4627", size=11, fill=G.INK, anchor="end")
    for pts, col, name in ((stable, col_s, "stable ray"), (unstable, col_u, "unstable ray")):
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{X(d):.1f},{Y(x):.1f}" for d, x, _, _ in pts) + '"/>')
        for d, x, t, _ in pts:
            svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(x):.1f}" r="3.6" fill="{col}"><title>{name}, D {d:.5f}: x {x:.5f}, trace {t:.4f}</title></circle>')
    svg.text(X(3.424), Y(0.303), "stable ray", size=12, fill=col_s)
    svg.text(X(3.415), Y(0.4275), "unstable ray", size=12, fill=col_u)
    X2, Y2 = G.axes(svg, 70 + w + gap, top, w, height, (3.39, 3.47), (-2.2, 10.0), "D", "trace of the half-echo return map", xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    svg.line(X2(3.39), Y2(2), X2(3.47), Y2(2), G.INK_SOFT, 1.2)
    svg.line(X2(DEND), top, X2(DEND), top + height, G.INK_SOFT, 1.2)
    svg.text(X2(3.395), Y2(2) - 6, "trace 2: the two rays merge", size=11, fill=G.INK)
    for pts, col in ((stable, col_s), (unstable, col_u)):
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{X2(d):.1f},{Y2(t):.1f}" for d, _, t, _ in pts) + '"/>')
        for d, _, t, _ in pts:
            svg.add(f'<circle cx="{X2(d):.1f}" cy="{Y2(t):.1f}" r="3.6" fill="{col}"><title>D {d:.5f}: trace {t:.4f}</title></circle>')
    px = 70 + 2 * (w + gap)
    Ds = sorted(rays)
    X3, Y3 = G.axes(svg, px, top, w, height, (0.00007, 0.2, "log"), (0.2, 12, "log"), "D − 3.4627 (log scale)", "half echoes until the ray is 0.1 away (log scale)", xfmt=lambda v: f"{v:g}" if v in (0.0001, 0.001, 0.01, 0.1) else "", yfmt=lambda v: f"{v:g}")
    pts = [(d - DEND, rays[d]) for d in Ds]
    for e, (lo, hi) in pts:
        if lo > 0:
            svg.add(f'<circle cx="{X3(e):.1f}" cy="{Y3(lo):.1f}" r="4" fill="{col_s}"><title>D − 3.4627 = {e:.5f}: {lo:.3f} to {hi:.3f} half echoes</title></circle>')
            if hi > lo:
                svg.line(X3(e), Y3(lo), X3(e), Y3(hi), col_s, 2)
    fx = sorted(FORECAST)
    svg.add(f'<polyline fill="none" stroke="{G.SERIES[1]}" stroke-width="1.6" stroke-dasharray="5 3" points="' + " ".join(f"{X3(d - DEND):.1f},{Y3(FORECAST[d][1]):.1f}" for d in fx) + '"/>')
    svg.add(f'<polyline fill="none" stroke="{G.INK}" stroke-width="1.6" points="' + " ".join(f"{X3(d - DEND):.1f},{Y3(FORECAST[d][0]):.1f}" for d in fx) + '"/>')
    e0, t0 = 0.0013, 4.4
    svg.line(X3(e0), Y3(t0), X3(0.1), Y3(t0 * (0.1 / e0) ** -0.25), G.INK_SOFT, 1.2)
    svg.text(X3(0.012), Y3(2.75), "slope −1/4", size=11, fill=G.INK)
    svg.text(X3(0.0001), Y3(0.62), "solid line: forecast of the map", size=11, fill=G.INK)
    svg.text(X3(0.0001), Y3(0.47), "dashed: forecast of the flow", size=11, fill=G.INK)
    print("D, x stable, x unstable, trace stable, trace unstable")
    for (d, xs, ts, _), (_, xu, tu, _) in zip(stable, unstable):
        print(f"{d:.5f} {xs:.5f} {xu:.5f} {ts:+.4f} {tu:+.4f}")
    print("D, half echoes (low, high)")
    for d in Ds:
        print(f"{d:.6f} {rays[d][0]:.3f} {rays[d][1]:.3f}")
    h = G.footnote(svg, ["solver/newmath/ring_end_rings.csv (rings, nodes 160)", "solver/newmath/ring_end_rays.csv (rays)"], None, ["numerical evidence"], top + height + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "ring_end.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("ring_end.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
