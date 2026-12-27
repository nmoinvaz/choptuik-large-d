#!/usr/bin/env python3
"""plot_first.py: the README's first two graphs, the echo period and the critical exponent by dimension, readable on a phone.

    python3 hp/plot_first.py [FOLDER]          first_period.svg and first_exponent.svg (default hp/data)

Curves join the solved points of solution 1: hp/data/solutions_all_D.csv (solution 1, best = 1) and hp/data/gamma_all.csv (the row with most harmonics at each D).
The axis is logarithmic in D - 2.  Prints the numbers it labels.  Standard library only."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import GRID, INK, INK_SOFT, SERIES, SURFACE, Svg  # noqa: E402
from small_svg import curve  # noqa: E402

W, LEFT, RIGHT, HIGH = 480, 62, 28, 214
TICKS = (3, 4, 6, 10, 30, 100, 1000)
TOP = 1000


def points():
    with open(os.path.join(HERE, "data", "solutions_all_D.csv")) as f:
        period = sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f) if r["solution"] == "1" and r["best"] == "1" and r["D"] != "inf")
    best = {}
    with open(os.path.join(HERE, "data", "gamma_all.csv")) as f:
        for r in csv.DictReader(f):
            d, m = float(r["D"]), int(r["M"])
            if d not in best or m > best[d][0]:
                best[d] = (m, float(r["gamma"]))
    return period, sorted((d, g) for d, (_, g) in best.items())


def panel(svg, y, title, pts, lo, hi, ticks, fmt, limit, limit_text, color, marks, note=()):
    """one panel with its top at y; limit_text: (text, x, anchor); marks: (D, value, text, dx, dy); note: (text, value) lines beside the left end"""
    x1, y0, y1 = W - RIGHT, y + 40, y + 40 + HIGH
    X = lambda d: LEFT + 10 + (x1 - LEFT - 10) * math.log(d - 2) / math.log(TOP - 2)  # noqa: E731
    Y = lambda v: y1 - (y1 - y0) * (v - lo) / (hi - lo)  # noqa: E731
    svg.text(LEFT - 48, y + 20, title, size=20, fill=INK, weight="bold")
    for v in ticks:
        svg.line(LEFT, Y(v), x1, Y(v), GRID, 1)
        svg.text(LEFT - 9, Y(v) + 6, fmt(v), size=17, anchor="end")
    for d in TICKS:
        svg.line(X(d), y1, X(d), y1 + 6, INK_SOFT, 1.5)
        svg.text(X(d), y1 + 25, str(d), size=17, anchor="middle")
    svg.line(LEFT, y1, x1, y1, INK_SOFT, 1.5)
    svg.add(f'<line x1="{LEFT}" y1="{Y(limit):.1f}" x2="{x1}" y2="{Y(limit):.1f}" stroke="{INK_SOFT}" stroke-width="2" stroke-dasharray="7 6"/>')
    svg.text(limit_text[1], Y(limit) - 8, limit_text[0], size=17, anchor=limit_text[2])
    for text, v in note:
        svg.text(LEFT + 28, Y(v), text, size=17)
    at = [(X(d), Y(v)) for d, v in pts if d <= TOP]
    path = curve("M" + " L".join(f"{a:.1f},{b:.1f}" for a, b in at))
    svg.add(f'<path d="{path}" fill="none" stroke="{color}" stroke-width="4" stroke-linejoin="round" stroke-linecap="round"/>')
    for d, v, text, dx, dy in marks:
        svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="7" fill="{color}" stroke="{SURFACE}" stroke-width="2.5"><title>D = {d:g}: {v}</title></circle>')
        svg.text(X(d) + dx, Y(v) + dy, text, size=18, fill=INK, weight="bold")
    svg.text((LEFT + x1) / 2, y1 + 52, "spacetime dimension D", size=18, anchor="middle", fill=INK)
    return y1 + 67


def main():
    out = next((a for a in sys.argv[1:] if not a.startswith("-")), os.path.join(HERE, "data"))
    period, gamma = points()
    at = lambda pts, d: min(pts, key=lambda p: abs(p[0] - d))  # noqa: E731
    p4, g4, top = at(period, 4), at(gamma, 4), max(period, key=lambda p: p[1])
    assert p4[0] == g4[0] == 4
    one, two = Svg(W), Svg(W)
    y = panel(one, 8, "Echo period Δ", period, 1.5, 3.75, (1.5, 2, 2.5, 3, 3.5), lambda v: f"{v:g}", 1.6438937451253575, ("limit 1.6439", LEFT + 28, "start"), SERIES[0],
              [(4, p4[1], f"D = 4: {p4[1]:.3f}", 14, 2)], [("rises again", 2.29), ("close to D = 3", 2.1)])
    panel(two, 8, "Critical exponent γ", gamma, 0.1, 0.54, (0.1, 0.2, 0.3, 0.4, 0.5), lambda v: f"{v:g}", 0.5, ("limit 1/2", W - RIGHT, "end"), SERIES[1],
              [(4, g4[1], f"D = 4: {g4[1]:.3f}", 14, 16)])
    for name, svg in (("first_period.svg", one), ("first_exponent.svg", two)):
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as f:
            f.write(svg.finish(y))
    gaps = lambda pts: max((math.log((b[0] - 2) / (a[0] - 2)), a[0], b[0]) for a, b in zip(pts, pts[1:]) if b[0] <= TOP)  # noqa: E731
    print(f"period: {len(period)} points, D {period[0][0]} to {period[-1][0]:g}; Delta(4) {p4[1]}; largest {top[1]:.4f} at D {top[0]}; widest gap {gaps(period)}")
    print(f"exponent: {len(gamma)} points, D {gamma[0][0]} to {gamma[-1][0]:g}; gamma(4) {g4[1]}; widest gap {gaps(gamma)}")


if __name__ == "__main__":
    main()
