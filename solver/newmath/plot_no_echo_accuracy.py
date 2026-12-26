#!/usr/bin/env python3
"""plot_no_echo_accuracy.py: no_echo_accuracy.svg, how many digits of the rate r_j the formulas for the solutions without an echo at D = infinity get right, from no_echo_phase.csv (no_echo_phase.py list)."""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "hp"))
import data_graphs as G

rows = [(int(v["number"]), v) for v in csv.DictReader(open(HERE / "no_echo_phase.csv", newline=""))]
kinds = [("seven_numbers", "seven fitted numbers", "circle"), ("four_numbers", "four", "square"), ("one_number", "one", "triangle"), ("first_rule", "the first formula", "diamond")]
SHOWN = {2, 3, 4, 5, 7, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000}
svg = G.Svg(860)
y = G.caption(svg, 16, 26, "How accurate the formula for the echo-free solutions is", "At infinite dimension. The formula's drift rate against the solved one, for solutions 2 to 100,000. More fitted numbers, more digits.")
xm, ym = G.axes(svg, 70, y + 26, 760, 420, (1.7, 130000, "log"), (0, 50), "number of the solution (log scale)", "digits of the drift rate that are right", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:g}")
for (key, name, shape), color in zip(kinds, G.SERIES):
    pts = [(j, -math.log10(abs(float(v[key])))) for j, v in rows if j > 1 and float(v[key])]
    svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="1.5" points="' + " ".join(f"{xm(j):.1f},{ym(d):.1f}" for j, d in pts) + '"/>')
    for j, d in pts:
        if j in SHOWN: G.marker(svg, shape, xm(j), ym(d), color, f"solution {j:,}, {name}: r off by {10**-d:.1e} of its value")
    print(f"{name}: " + ", ".join(f"{j}: {d:.1f}" for j, d in pts if j in (2, 3, 10, 100, 1000, 10000, 100000)))
G.legend(svg, 830, y + 8, [(n, c) for (_, n, _), c in zip(kinds, G.SERIES)])
h = G.footnote(svg, ["solver/newmath/no_echo_phase.csv"], None, ["Below number 40 the solved rates come from the power series, from 40 up from the angle at the light cone"], y + 26 + 420 + 40, "https://github.com/nmoinvaz/choptuik-large-d")
(HERE / "no_echo_accuracy.svg").write_text(svg.finish(h), encoding="utf-8")
