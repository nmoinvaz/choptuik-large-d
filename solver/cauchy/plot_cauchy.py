#!/usr/bin/env python3
"""data/cauchy_horizon.svg from data/cauchy_horizon.csv: the exponent at the Cauchy horizon and the wave that reaches it, against D."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import GRID, INK, INK_SOFT, SERIES, Svg, caption, footnote, marker  # noqa: E402

best = {}
for r in csv.DictReader(open(os.path.join(HERE, "data", "cauchy_horizon.csv"))):
    if float(r["constraint"]) < 1e-6 and (r["D"] not in best or int(r["M"]) > int(best[r["D"]]["M"])):
        best[r["D"]] = r
pts = sorted((float(D), float(r["eps"]), math.sqrt(float(r["two_p2"])), float(r["Delta"])) for D, r in best.items())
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
near = [p for p in pts if p[0] <= 10]
svg.add(f'<path d="M{X(3):.1f} {Y(-0.5):.1f}L{X(10.3):.1f} {Y(3.15):.1f}" stroke="{SERIES[9]}" stroke-width="1.5" stroke-dasharray="5 4" fill="none"/>')
for D, e, _, _ in near:
    marker(svg, "circle", X(D), Y(e), SERIES[0], f"D {D:g}: {e:.12f}")
svg.text(X(6.15), Y(0.62), "D ≥ 4: the slope stays finite", size=12, fill=INK)
svg.text(X(4.6), Y(-0.38), "D < 4: the slope grows without bound at the horizon", size=12, fill=INK)
svg.text(X(8.15), Y(1.62), "line: (D − 4)/2", size=12, fill=INK_SOFT)
svg.line(X(4), Y(0) - 9, X(4.02), Y(1.42) + 6, INK_SOFT)
svg.text(X(3.12), Y(1.75), "D = 4: 1.47104 × 10⁻⁶", size=12, fill=INK, weight=700)
svg.text(X(3.12), Y(1.75) + 16, "as Martín-García and Gundlach found in 2003", size=11, fill=INK_SOFT)
svg.text(x0 + w / 2, y + h + 38, "dimension of spacetime D", fill=INK, anchor="middle")
svg.add(f'<text x="30" y="{y + h / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y + h / 2:.0f})">exponent ε</text>')
y2 = y + h + 100
caption(svg, 16, y2 - 26, "The wave that runs along the horizon", "The size of the field's slope along the horizon itself. It is a nearly pure tone in the logarithm of the radius.")
y2 += 18
lo, hi = math.log10(1e-5), math.log10(3e-3)
X2 = lambda D: x0 + w * math.log((D - 2) / 1.05) / math.log(230 / 1.05)  # noqa: E731
Y2 = lambda v: y2 + h * (hi - math.log10(v)) / (hi - lo)  # noqa: E731
for D in (3.1, 3.5, 4, 5, 6, 8, 10, 20, 50, 100, 200):
    svg.line(X2(D), y2, X2(D), y2 + h, GRID)
    svg.text(X2(D), y2 + h + 17, f"{D:g}", size=11, anchor="middle", tabular=True)
for k, lab in ((1e-5, "10⁻⁵"), (3e-5, "3×10⁻⁵"), (1e-4, "10⁻⁴"), (3e-4, "3×10⁻⁴"), (1e-3, "10⁻³"), (3e-3, "3×10⁻³")):
    svg.line(x0, Y2(k), x0 + w, Y2(k), GRID)
    svg.text(x0 - 8, Y2(k) + 4, lab, size=11, anchor="end")
svg.add('<path d="M' + "L".join(f"{X2(D):.1f} {Y2(a):.1f}" for D, _, a, _ in pts) + f'" stroke="{INK_SOFT}" stroke-width="1" fill="none"/>')
for D, _, a, _ in pts:
    marker(svg, "circle", X2(D), Y2(a), SERIES[0], f"D {D:g}: {a:.4e}")
svg.text(x0 + w / 2, y2 + h + 38, "dimension of spacetime D", fill=INK, anchor="middle")
svg.add(f'<text x="30" y="{y2 + h / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y2 + h / 2:.0f})">size of the wave</text>')
end = footnote(svg, [f"solver/cauchy/data/cauchy_horizon.csv: {len(pts)} dimensions, solution 1"], None, [], y2 + h + 62, "https://github.com/nmoinvaz/choptuik-large-d")
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "cauchy_horizon.svg")
open(out, "w").write(svg.finish(end))
for D, e, a, d in pts:
    print(f"D {D:<9g} eps {e:.10f}  wave {a:.4e}  ratio to exp(-2 pi^2/Delta) {a / math.exp(-2 * math.pi ** 2 / d):.2f}")
