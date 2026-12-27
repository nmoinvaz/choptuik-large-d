#!/usr/bin/env python3
"""data/cauchy_horizon.svg from data/cauchy_horizon.csv: the exponent at the Cauchy horizon and the wave that reaches it, against D.
A filled dot was solved on two grids in time whose waves agree to 1e-3; a hollow one on one grid so far."""
import collections
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import GRID, INK, INK_SOFT, SERIES, SURFACE, Svg, caption, footnote, marker  # noqa: E402

grids = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(HERE, "data", "cauchy_horizon.csv"))):
    grids[r["solution"], float(r["D"])].append((int(r["M"]), float(r["eps"]), math.sqrt(float(r["two_p2"])), float(r["constraint"])))
sols = collections.defaultdict(list)
for (sol, D), v in sorted(grids.items()):
    M, eps, wave, left = max(v)
    if left < 1e-6:
        sols[sol].append((D, eps, wave, len(v) > 1 and max(abs(q[2] / wave - 1) for q in v) < 1e-3))
COLOR = {"1": SERIES[0], "2": SERIES[1], "3": SERIES[2], "4": SERIES[6]}


def dot(x, y, sol, done, tip):
    marker(svg, "circle", x, y, COLOR[sol], tip)
    if not done:
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{SURFACE}"/>')


W, x0, w = 860, 84, 720
svg = Svg(W)
y, h = 74, 300
caption(svg, 16, 28, "How the scalar field meets the Cauchy horizon", "Its slope along rays that cross the horizon goes like (distance to the horizon) to the power ε.")
X = lambda D: x0 + w * (D - 3) / 7.4  # noqa: E731
Y = lambda e: y + h * (3.4 - e) / 4.1  # noqa: E731
svg.add(f'<rect x="{x0}" y="{Y(0):.1f}" width="{w}" height="{y + h - Y(0):.1f}" fill="{GRID}" fill-opacity="0.55"/>')
for D in range(3, 11):
    svg.line(X(D), y, X(D), y + h, GRID)
    svg.text(X(D), y + h + 17, str(D), size=11, anchor="middle", tabular=True)
for e in (0, 1, 2, 3):
    svg.line(x0, Y(e), x0 + w, Y(e), INK_SOFT if e == 0 else GRID)
    svg.text(x0 - 8, Y(e) + 4, str(e), size=11, anchor="end", tabular=True)
svg.add(f'<path d="M{X(3):.1f} {Y(-0.5):.1f}L{X(10.3):.1f} {Y(3.15):.1f}" stroke="{SERIES[9]}" stroke-width="1.5" stroke-dasharray="5 4" fill="none"/>')
for D, e, _, _ in sols["2"]:
    if D <= 10:
        svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(e):.1f}" r="8.5" fill="none" stroke="{COLOR["2"]}" stroke-width="2.5"/>')
for D, e, _, _ in sols["1"]:
    if D <= 10:
        marker(svg, "circle", X(D), Y(e), COLOR["1"], f"solution 1, D {D:g}: {e:.12f}")
svg.text(X(5.1), Y(2.85), "solution 1", size=12, fill=COLOR["1"], anchor="end", weight=700)
svg.text(X(5.1), Y(2.85) + 17, "solution 2, rings", size=12, fill=COLOR["2"], anchor="end", weight=700)
svg.text(X(5.1), Y(2.85) + 34, "3 and 4 stay on the line, beyond D 10", size=11, fill=INK_SOFT, anchor="end")
svg.text(X(6.15), Y(0.62), "D ≥ 4: the slope stays finite", size=12, fill=INK)
svg.text(X(4.6), Y(-0.38), "D < 4: the slope grows without bound at the horizon", size=12, fill=INK)
svg.text(X(8.15), Y(1.62), "line: (D − 4)/2", size=12, fill=INK_SOFT)
svg.line(X(4), Y(0) - 9, X(4.02), Y(1.42) + 6, INK_SOFT)
svg.text(X(3.12), Y(1.75), "D = 4: 1.47104 × 10⁻⁶", size=12, fill=INK, weight=700)
svg.text(X(3.12), Y(1.75) + 16, "as Martín-García and Gundlach found in 2003", size=11, fill=INK_SOFT)
svg.text(x0 + w / 2, y + h + 38, "dimension of spacetime D", fill=INK, anchor="middle")
svg.add(f'<text x="30" y="{y + h / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y + h / 2:.0f})">exponent ε</text>')
y2 = y + h + 100
caption(svg, 16, y2 - 26, "The wave that runs along the horizon", "The size of the field's slope along the horizon itself, for solutions 1 to 4.")
y2 += 18
lo, hi = math.log10(1e-5), math.log10(6e-3)
X2 = lambda D: x0 + w * math.log((D - 2) / 1.05) / math.log(230 / 1.05)  # noqa: E731
Y2 = lambda v: y2 + h * (hi - math.log10(v)) / (hi - lo)  # noqa: E731
for D in (3.1, 3.5, 4, 5, 6, 8, 10, 20, 50, 100, 200):
    svg.line(X2(D), y2, X2(D), y2 + h, GRID)
    svg.text(X2(D), y2 + h + 17, f"{D:g}", size=11, anchor="middle", tabular=True)
for k, lab in ((1e-5, "10⁻⁵"), (3e-5, "3×10⁻⁵"), (1e-4, "10⁻⁴"), (3e-4, "3×10⁻⁴"), (1e-3, "10⁻³"), (3e-3, "3×10⁻³")):
    svg.line(x0, Y2(k), x0 + w, Y2(k), GRID)
    svg.text(x0 - 8, Y2(k) + 4, lab, size=11, anchor="end")
END = {"1": (-1, 14, 4, "start"), "2": (0, -14, 4, "end"), "3": (-1, 14, 4, "start"), "4": (-1, 0, -12, "middle")}
for sol, v in sols.items():
    svg.add('<path d="M' + "L".join(f"{X2(p[0]):.1f} {Y2(p[2]):.1f}" for p in v) + f'" stroke="{COLOR[sol]}" stroke-width="1.5" fill="none"/>')
for sol, v in sorted(sols.items(), reverse=True):
    for D, _, a, done in v:
        dot(X2(D), Y2(a), sol, done, f"solution {sol}, D {D:g}: {a:.4e}")
    k, dx, dy, side = END[sol]
    svg.text(X2(v[k][0]) + dx, Y2(v[k][2]) + dy, sol, size=15, fill=COLOR[sol], anchor=side, weight=700)
svg.text(x0 + w - 6, y2 + 20, "numbers: which solution", size=11, fill=INK_SOFT, anchor="end")
svg.text(x0 + w - 6, y2 + 36, "filled: two grids agree", size=11, fill=INK_SOFT, anchor="end")
svg.text(x0 + w - 6, y2 + 52, "hollow: one grid so far", size=11, fill=INK_SOFT, anchor="end")
svg.text(x0 + w / 2, y2 + h + 38, "dimension of spacetime D", fill=INK, anchor="middle")
svg.add(f'<text x="30" y="{y2 + h / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y2 + h / 2:.0f})">size of the wave</text>')
end = footnote(svg, ["solver/cauchy/data/cauchy_horizon.csv: " + ", ".join(f"solution {k} at {len(v)}" for k, v in sols.items()) + " dimensions"], None, [], y2 + h + 62, "https://github.com/nmoinvaz/choptuik-large-d")
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "cauchy_horizon.svg")
open(out, "w").write(svg.finish(end))
for sol, v in sols.items():
    for D, e, a, done in v:
        print(f"solution {sol}  D {D:<9g} eps {e:.10f}  wave {a:.4e}  {'two grids' if done else 'one grid'}")
