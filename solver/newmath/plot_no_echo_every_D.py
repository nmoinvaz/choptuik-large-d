#!/usr/bin/env python3
"""plot_no_echo_every_D.py: no_echo_every_D_formula.svg, the drift rates of the solutions without an echo over the dimension: solved points (no_echo_list_by_D.csv) on the
lines of the one formula of notes/NO_ECHO_FORMULA.md, "Every D" (no_echo_gamma_poly.csv, terms to 1/r^7).  Solution 1 is r^2 = n/(n + 1), n = D - 2."""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "hp"))
import data_graphs as G

C = {}
for v in csv.DictReader(open(HERE / "no_echo_gamma_poly.csv", newline="")): C.setdefault(int(v["order"]), []).append(float(v["coefficient"]))
SOLVED = [(float(v["D"]), int(v["number"]), float(v["r"])) for v in csv.DictReader(open(HERE / "no_echo_list_by_D.csv", newline="")) if v["D"].strip()]
FIRST = 3                                                                             # the formula's first number: it is off by percents at 2


def rate(D, j):
    """the root r of the formula, by bisection in N"""
    n = D - 2

    def g(N):
        q = n / (2 * N); r = math.sqrt(n * (1 - q)); R = math.sqrt(2 * N - n); t = (math.sqrt(R * R + 8) - R) / 2
        return 4 / t**2 + t**2 / 2 - 1.5 - 2 * j - sum(sum(a * q**k for k, a in enumerate(C[o])) / r**o for o in (1, 3, 5, 7))
    lo, hi = n / 2 + j - 1.3, n / 2 + j + 1.0
    for _ in range(60):
        m = (lo + hi) / 2
        if g(m) > 0: hi = m
        else: lo = m
    return math.sqrt(n * (1 - n / (lo + hi)))


svg = G.Svg(860)
y = G.caption(svg, 16, 26, "One formula for the continuously self-similar solutions in every dimension", "Drift rate of solutions 1 to 8. Points: solved. Lines: the formula, with the same 20 numbers everywhere.")
xm, ym = G.axes(svg, 70, y + 26, 700, 460, (1, 600, "log"), (0.6, 4.0), "D \u2212 2 (log scale)", "drift rate r", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
grid = [1.05 * (560 / 1.05)**(i / 160) for i in range(161)]; worst = {}
for j in range(1, 9):
    color = G.SERIES[(j - 1) % 2]; line = [(n, math.sqrt(n / (n + 1)) if j == 1 else rate(n + 2, j)) for n in grid] if j == 1 or j >= FIRST else []
    if line: svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="1.5" points="' + " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in line) + '"/>')
    pts = [(D, r) for D, k, r in SOLVED if k == j]
    for D, r in pts:
        G.marker(svg, "circle", xm(D - 2), ym(r), color, f"solution {j}, D = {D:g}: r = {r:.6f}")
        if j >= FIRST: worst[j] = max(worst.get(j, 0), abs(rate(D, j) / r - 1))
    svg.text(xm(560) + 8, ym(pts[-1][1]) + 4, str(j), 13, color)
print("largest error of r over D 3.1 to 502: " + ", ".join(f"{j}: {e:.1e}" for j, e in worst.items()))
h = G.footnote(svg, ["solver/newmath/no_echo_list_by_D.csv, no_echo_gamma_poly.csv"], None, ["Solution 1 has the exact rate r\u00b2 = (D \u2212 2)/(D \u2212 1). No line for solution 2: the formula misses it by up to 17%, and has no root near it at five D"], y + 26 + 460 + 44, "https://github.com/nmoinvaz/choptuik-large-d")
(HERE / "no_echo_every_D_formula.svg").write_text(svg.finish(h), encoding="utf-8")
