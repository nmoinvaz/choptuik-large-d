#!/usr/bin/env python3
"""crossover.csv as crossover.svg: how much larger the late harmonics are in the solver's time than in proper time at the center.

    python3 solver/newmath/plot_crossover.py

Left: the ratio against x = nu omega/sqrt(D - 2), with the forecast cosh x. Right: h sqrt(n)/omega against nu, which the forecast puts at 1 as D grows.
Harmonics from the state's highest solved one up are left out. Standard library; primitives from hp/data_graphs.py. Prints the plotted numbers."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, SERIES, SHAPES, Svg, axes, caption, footnote, legend, marker  # noqa: E402

rows = [r for r in csv.DictReader(open(os.path.join(HERE, "crossover.csv"))) if int(r["nu"]) < int(r["top_solved"])]
names = {}
for r in rows: names.setdefault(r["state"], f"solution {['first', 'second', 'third', 'fourth'].index(r['state'].split('_')[0]) + 1}, D {float(r['D']):g}")
svg = Svg(960); y0 = 34
svg.text(16, y0 - 10, "Late harmonics of the scalar at the center: solver time against proper time", size=15, fill=INK, weight="bold")
legend(svg, 944, y0 + 12, [(v, SERIES[i]) for i, v in enumerate(names.values())])
top = caption(svg, 16, y0 + 32, "Size in solver time over size in proper time", "the line is the forecast cosh x, in the limit of large D")
caption(svg, 516, y0 + 32, "The rate read from that ratio, over the forecast rate", "the forecast is 1 at infinite D; what is missing shrinks like 1/√D")
xl, yl = axes(svg, 76, top, 370, 280, (0, 5), (1, 100, "log"), "x = ν ω/√(D − 2)", "ratio of sizes (log scale)", yfmt=lambda v: f"{v:g}")
xr, yr = axes(svg, 576, top, 360, 280, (4, 22), (0.82, 1.0), "harmonic ν (odd only)", "measured rate/forecast rate", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2f}")
pts = [(5 * k / 200, math.cosh(5 * k / 200)) for k in range(201)]
svg.add('<path d="M' + " L".join(f"{xl(a):.1f},{yl(b):.1f}" for a, b in pts) + f'" fill="none" stroke="{INK}" stroke-width="1.5"/>')
svg.line(xr(4), yr(1.0), xr(22), yr(1.0), INK, 1.5)
print(f"{'state':18} {'nu':>3} {'x':>7} {'ratio':>9} {'cosh x':>9} {'rate/forecast':>13}")
for r in rows:
    i = list(names).index(r["state"]); x = int(r["nu"]) * float(r["omega"]) / math.sqrt(float(r["D"]) - 2); q, h = float(r["ratio"]), float(r["h_sqrt_n_over_omega"])
    tip = f"{names[r['state']]}, ν {r['nu']}: ratio {q:.4f}, cosh x {float(r['forecast']):.4f}, rate {h:.4f}"
    marker(svg, SHAPES[i], xl(x), yl(q), SERIES[i], tip); marker(svg, SHAPES[i], xr(int(r["nu"])), yr(h), SERIES[i], tip)
    print(f"{r['state']:18} {r['nu']:>3} {x:7.4f} {q:9.4f} {float(r['forecast']):9.4f} {h:13.4f}")
h = footnote(svg, ["data: solver/newmath/crossover.csv, from the stored states named there", "harmonics below each state's highest solved one"], None, [], top + 280 + 40)
open(os.path.join(HERE, "crossover.svg"), "w").write(svg.finish(h))
