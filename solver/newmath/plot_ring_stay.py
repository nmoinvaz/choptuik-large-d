#!/usr/bin/env python3
"""plot_ring_stay.py [--check]: solver/newmath/ring_stay.svg, how long a ray stays above the end of the light rings and what the first half echo of it does
(ring_stay_exponent.csv, ring_stay_score.csv, ring_stay_frame.csv; notes/RING_STAY.md).  Prints the plotted numbers.  --check compares the file with the one this would write."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

DEND = 3.462678


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def main():
    ex = [r for r in read("ring_stay_exponent.csv")]
    score = [r for r in read("ring_stay_score.csv") if r["config"] == "N1600_nq160"]
    frame = read("ring_stay_frame.csv")
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "How long light stays just above the end of the light rings, and why the first forecast fell short",
                  "Solution 1. Left: half echoes until a ray started on the last ring is 0.1 away. Right: how far it moves in its first half echo, as a share of the full push.")
    top, height, w = y + 30, 380, 380
    cols = G.SERIES
    X, Y = G.axes(svg, 80, top, w, height, (0.00007, 0.03, "log"), (0.5, 10, "log"), "D − 3.462678 (log scale)", "half echoes until 0.1 away (log scale)",
                  xfmt=lambda v: f"{v:g}" if v in (0.0001, 0.001, 0.01) else "", yfmt=lambda v: f"{v:g}")
    series = (("old_quad", cols[2], "old map (V = 0 start)", "5 3"), ("map", cols[0], "return map extended in D", None))
    for name, col, _, dash in series:
        pts = [(float(r["D_minus_end"]), float(r[name])) for r in ex if float(r[name]) > 0] + [(float(r["D_minus_end"]), float(r["old" if name == "old_quad" else "map"])) for r in score if r["sol"] == "1"]
        pts.sort()
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2"' + (f' stroke-dasharray="{dash}"' if dash else "") + ' points="' + " ".join(f"{X(e):.1f},{Y(t):.1f}" for e, t in pts) + '"/>')
    for r in ex:
        if r["ray_low"] != "nan":
            e, t = float(r["D_minus_end"]), float(r["ray_low"])
            svg.add(f'<circle cx="{X(e):.1f}" cy="{Y(t):.1f}" r="4" fill="{cols[0]}"><title>D − D_end {e:.5f}: ray {t:.3f} half echoes</title></circle>')
    for r in score:
        if r["sol"] == "1":
            e, t, f = float(r["D_minus_end"]), float(r["ray"]), float(r["map"])
            svg.add(f'<rect x="{X(e) - 4:.1f}" y="{Y(t) - 4:.1f}" width="8" height="8" fill="{G.SURFACE}" stroke="{cols[1]}" stroke-width="2"><title>blind forecast {f:.3f}, ray {t:.3f} at D − D_end {e:.5f}</title></rect>')
    svg.text(X(0.00009), Y(0.75), "dots: rays. squares: rays run after the forecast was stored.", size=11, fill=G.INK)
    svg.text(X(0.00009), Y(0.62), "solid: the new forecast. dashed: the old one.", size=11, fill=G.INK)
    px = 80 + w + 110
    X2, Y2 = G.axes(svg, px, top, w, height, (0.0001, 0.2, "log"), (0, 1.1), "D − 3.462678 (log scale)", "first step ÷ full push", xfmt=lambda v: f"{v:g}" if v in (0.0001, 0.001, 0.01, 0.1) else "",
                    yfmt=lambda v: f"{v:g}")
    for yy, lab in ((1.0, "the old forecast assumed 1"), (0.5, "half a push: 1/2")):
        svg.line(X2(0.0001), Y2(yy), X2(0.2), Y2(yy), G.INK_SOFT, 1.2)
        svg.text(X2(0.00013), Y2(yy) - 6, lab, size=11, fill=G.INK)
    for key, col in (("ratio_ray", cols[0]), ("ratio_first_order", cols[1])):
        pts = [(float(r["D_minus_end"]), float(r[key])) for r in frame]
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{X2(e):.1f},{Y2(v):.1f}" for e, v in pts) + '"/>')
        for e, v in pts:
            svg.add(f'<circle cx="{X2(e):.1f}" cy="{Y2(v):.1f}" r="3.6" fill="{col}"><title>D − D_end {e:.5f}: {v:.4f}</title></circle>')
    svg.text(X2(0.00013), Y2(0.2), "blue: the ray. orange: derived from the rings alone", size=11, fill=G.INK)
    print("D - D_end, ray count, old, map")
    for r in ex:
        print(f"{float(r['D_minus_end']):.6f} {r['ray_low']} {float(r['old_quad']):.3f} {float(r['map']):.3f}")
    print("D - D_end, ray first step / push, first order / push")
    for r in frame:
        print(f"{float(r['D_minus_end']):.6f} {float(r['ratio_ray']):.4f} {float(r['ratio_first_order']):.4f}")
    h = G.footnote(svg, ["solver/newmath/ring_stay_exponent.csv", "solver/newmath/ring_stay_score.csv", "solver/newmath/ring_stay_frame.csv"], None, ["numerical evidence"], top + height + 60,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "ring_stay.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("ring_stay.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
