#!/usr/bin/env python3
"""plot_no_echo_list.py: no_echo_list.svg, the solutions without an echo: the first 100 at D = infinity, the first eight against D, and the field at the center beside an echoing one. Prints the points.

Reads no_echo_list_infinity.csv and no_echo_list_by_D.csv (no_echo_list.py) and the center of echoing solution 1, solver/inner_conv/data/ladder_inf_center.csv. Both kinds are in the scaling c_s = (d phi/d ln|t|)^2 c at t = -1."""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "hp"))
import data_graphs as G


def read(p):
    return list(csv.DictReader(open(p, newline="")))


top = [(int(v["number"]), float(v["r"])) for v in read(HERE / "no_echo_list_infinity.csv")]
low = [(float(v["D"]), int(v["number"]), float(v["r"])) for v in read(HERE / "no_echo_list_by_D.csv")]
X, W = 70, 700
svg = G.Svg(860)


def line(points, color, width=2):
    svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in points) + '"/>')


y = G.caption(svg, 16, 26, "The echo-free solutions at infinite dimension", "The first 100. They have no echo period, so each is labeled by how fast its field drifts. The line is the rule r² = 2j − 5/2.")
xm, ym = G.axes(svg, X, y, W, 300, (0, 104), (0, 15), "number of the solution", "drift rate r at D = ∞", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for j, r in top:
    G.marker(svg, "circle", xm(j), ym(r), G.SERIES[0], f"number {j}: r = {r:.6f}")
line([(xm(j), ym(math.sqrt(2 * j - 2.5))) for j in [2 + i / 4 for i in range(393)]], G.SERIES[1], 1.5)
G.legend(svg, X + W, y - 14, [("solved", G.SERIES[0]), ("rule", G.SERIES[1])])
G.callout(svg, xm(100), ym(top[99][1]), f"number 100: {top[99][1]:.4f}", -80, 60)

y = G.caption(svg, 16, y + 300 + 74, "The first eight by dimension", "Solved at 21 dimensions from D 3.1 to 502; lines join the points. Number 1 is the flat cosmology, known in closed form.")
XI = X + W + 34
G.nice_log_ticks = lambda lo, hi: [3, 4, 6, 10, 30, 100, 300]
xm, ym = G.axes(svg, X, y, W, 300, (3, 600, "log"), (0.6, 4.0), "dimension D (log scale)", "drift rate r", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
svg.line(XI, y, XI, y + 300, G.GRID)
svg.text(XI, y + 318, "∞", 14, G.INK_SOFT, "middle")
for j in range(1, 9):
    c = [(xm(D), ym(r)) for D, k, r in low if k == j]
    line(c, G.SERIES[0], 1.5)
    for D, k, r in low:
        if k == j:
            G.marker(svg, "circle", xm(D), ym(r), G.SERIES[0], f"number {j}, D = {D:g}: r = {r:.6f}")
    G.marker(svg, "circle", XI, ym(top[j - 1][1]), G.SERIES[0], f"number {j}, D = ∞: r = {top[j - 1][1]:.6f}")
    svg.text(XI + 12, ym(top[j - 1][1]) + 4, str(j), 12, G.INK)

y = G.caption(svg, 16, y + 300 + 74, "What the two kinds look like at the center, at infinite dimension", "An echoing field swings back and repeats every 1.64. An echo-free field only drifts, in a straight line. Time runs right, to the collapse.")
span = 4.0
xm, ym = G.axes(svg, X, y, W, 260, (0, span), (-2, 8), "log time before the collapse, −ln|t|", "scaled scalar field φ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
H = [(float(v["omega"]), int(v["harmonic"]), complex(float(v["re"]), float(v["im"]))) for v in read(HERE.parent / "inner_conv/data/ladder_inf_center.csv") if v["solution"] == "1"]
line([(xm(s), ym(sum((c * complex(math.cos(h * o * s), math.sin(h * o * s))).imag / h for o, h, c in H))) for s in [span * i / 800 for i in range(801)]], G.SERIES[1])
for j in (1, 2, 3):
    r = top[j - 1][1]
    e = min(span, 8 / r)
    line([(xm(0), ym(0)), (xm(e), ym(r * e))], G.SERIES[0])
    svg.text(xm(e) + 8 if e == span else xm(e) + 8, ym(r * e) + (4 if e == span else 14), f"number {j}", 12, G.INK)
G.legend(svg, X + W, y - 14, [("echo-free", G.SERIES[0]), ("echoing solution 1", G.SERIES[1])])
h = G.footnote(svg, ["solver/newmath/no_echo_list_infinity.csv, no_echo_list_by_D.csv; solver/inner_conv/data/ladder_inf_center.csv"], None,
               ["That there are infinitely many is proved at every D above 3; that none is missing between these is not"], y + 260 + 40, "https://github.com/nmoinvaz/choptuik-large-d")
(HERE / "no_echo_list.svg").write_text(svg.finish(h), encoding="utf-8")
for j, r in top:
    if j < 9 or j % 10 == 0:
        print(f"D infinity  number {j:3d}  r {r:.6f}  rule {math.sqrt(2 * j - 2.5) if j > 1 else math.nan:.6f}")
for j in range(1, 9):
    print(f"number {j}: " + "  ".join(f"D {D:g} {r:.4f}" for D, k, r in low if k == j))
