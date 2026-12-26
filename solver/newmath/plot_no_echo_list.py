#!/usr/bin/env python3
"""plot_no_echo_list.py: no_echo_list.svg, the solutions without an echo: the first 100 at D = infinity, the first eight against D, and the field at the center beside an echoing one. Prints the points and how far
the rule of notes/NEW_MATH.md (Large r, conjecture (b)) is from them; exits 1 when it is off by 1 % or more anywhere.
--mutate=phase puts 1/4 for 3/4 in the rule, writes no graph and must exit 1.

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


def rule(j, D):
    """r of solution j: 1/r^2 = 1/n + 1/s, s = 2j - 5/2 + 2b(1 - r^2/(2n))/r, n = D - 2, b = 0.91026; number 1 is exact, s = 1"""
    e, s = (0.0 if D == math.inf else 1 / (D - 2)), 2 * j - (3.5 if "--mutate=phase" in sys.argv else 2.5)
    if j == 1:
        return 1 / math.sqrt(1 + e)
    x = 1 / math.sqrt(e + 1 / s)
    for _ in range(200):
        x = (x + 1 / math.sqrt(e + 1 / (s + 1.82052 * (1 - x * x * e / 2) / x))) / 2
    return x


def line(points, color, width=2):
    svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in points) + '"/>')


y = G.caption(svg, 16, 26, "The echo-free solutions at infinite dimension", "The first 100, counted from the slowest drift. They have no echo period to plot, so the height is how fast the field drifts.")
xm, ym = G.axes(svg, X, y, W, 300, (0, 104), (0, 15), "number of the solution", "drift rate r at D = ∞", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for j, r in top:
    G.marker(svg, "circle", xm(j), ym(r), G.SERIES[0], f"echo-free solution {j}: r = {r:.6f}")
line([(xm(j), ym(rule(j, math.inf))) for j in [2 + i / 4 for i in range(393)]], G.SERIES[1], 1.5)
G.legend(svg, X + W, y - 14, [("solved", G.SERIES[0]), ("formula", G.SERIES[1])])
G.callout(svg, xm(100), ym(top[99][1]), f"solution 100: {top[99][1]:.4f}", -80, 60)

y = G.caption(svg, 16, y + 300 + 74, "Echo-free solutions 1 to 8 by dimension", "Dots are solved, at 21 dimensions from D 3.1 to 502. Lines are the formula, within 1 % of every dot; for solution 1 it is exact.")
XI = X + W + 34
G.nice_log_ticks = lambda lo, hi: [3, 4, 6, 10, 30, 100, 300]
xm, ym = G.axes(svg, X, y, W, 300, (3, 600, "log"), (0.6, 4.0), "dimension D (log scale)", "drift rate r", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
svg.line(XI, y, XI, y + 300, G.GRID)
svg.text(XI, y + 318, "∞", 14, G.INK_SOFT, "middle")
svg.text(XI + 40, y - 14, "solution", 12, G.INK_SOFT, "end")
for j in range(1, 9):
    line([(xm(D), ym(rule(j, D))) for D in [3.02 * (600 / 3.02) ** (i / 300) for i in range(301)]], G.SERIES[1], 1.5)
    for D, k, r in low:
        if k == j:
            G.marker(svg, "circle", xm(D), ym(r), G.SERIES[0], f"echo-free solution {j}, D = {D:g}: r = {r:.6f}")
    G.marker(svg, "circle", XI, ym(top[j - 1][1]), G.SERIES[0], f"echo-free solution {j}, D = ∞: r = {top[j - 1][1]:.6f}")
    svg.text(XI + 12, ym(top[j - 1][1]) + 4, str(j), 12, G.INK)

y = G.caption(svg, 16, y + 300 + 74, "What the two kinds look like at the center, at infinite dimension", "An echoing field swings and repeats every 1.64. An echo-free field only drifts: here solutions 1, 2 and 3 of the panels above.")
span = 4.0
xm, ym = G.axes(svg, X, y, W, 260, (0, span), (-2, 8), "log time, running to the collapse, −ln|t|", "scaled scalar field φ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
H = [(float(v["omega"]), int(v["harmonic"]), complex(float(v["re"]), float(v["im"]))) for v in read(HERE.parent / "inner_conv/data/ladder_inf_center.csv") if v["solution"] == "1"]
line([(xm(s), ym(sum((c * complex(math.cos(h * o * s), math.sin(h * o * s))).imag / h for o, h, c in H))) for s in [span * i / 800 for i in range(801)]], G.SERIES[1])
for j in (1, 2, 3):
    r = top[j - 1][1]
    e = min(span, 8 / r)
    line([(xm(0), ym(0)), (xm(e), ym(r * e))], G.SERIES[0])
    svg.text(xm(e) + 8 if e == span else xm(e) + 8, ym(r * e) + (4 if e == span else 14), f"echo-free {j}", 12, G.INK)
G.legend(svg, X + W, y - 14, [("echo-free", G.SERIES[0]), ("echoing solution 1", G.SERIES[1])])
h = G.footnote(svg, ["solver/newmath/no_echo_list_infinity.csv, no_echo_list_by_D.csv; solver/inner_conv/data/ladder_inf_center.csv"], None,
               ["That there are infinitely many is proved at every D above 3; that none is missing between these is not"], y + 260 + 40, "https://github.com/nmoinvaz/choptuik-large-d")
if "--mutate=phase" not in sys.argv:
    (HERE / "no_echo_list.svg").write_text(svg.finish(h), encoding="utf-8")
for j, r in top:
    if j < 9 or j % 10 == 0:
        print(f"D infinity  number {j:3d}  r {r:.6f}  rule {rule(j, math.inf):.6f}")
for j in range(1, 9):
    print(f"number {j}: " + "  ".join(f"D {D:g} {r:.4f}" for D, k, r in low if k == j))
off = [(abs(rule(j, D) / r - 1), D, j) for D, j, r in low + [(math.inf, j, r) for j, r in top]]
worst = max(off)
print(f"the rule is off by at most {100 * worst[0]:.2f} % (D {worst[1]:g}, number {worst[2]}) over {len(off)} solutions; number 1 by {max(v for v, D, j in off if j == 1):.1e}")
sys.exit(not worst[0] < 0.01)
