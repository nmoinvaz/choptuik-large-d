#!/usr/bin/env python3
"""members.svg: k^2 N = N - (D - 2)/2 of the first smooth members against D, from solver/newmath/no_echo_plane.csv, no_echo_large_D_review.csv (D = 42) and no_echo_modes.csv (D = infinity),
with the rule m + 3/4 + 0.91026 (1 - k^2/2)/(k sqrt n). Prints the points.   python3 plot_members.py [OUT.svg]"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path.insert(0, str(ROOT / "hp"))
import data_graphs as G

T = ROOT / "solver/newmath"; B = 0.91026; pts = []
read = lambda f: list(csv.DictReader(open(T / f, newline="")))
for v in read("no_echo_plane.csv"): pts.append((float(v["D"]), float(v["N"]) - (float(v["D"]) - 2) / 2))
for v in read("no_echo_large_D_review.csv"):
    if v["part"] == "members" and v["case"].startswith("D=42 j=") and v["quantity"] == "N": pts.append((42.0, float(v["value"]) - 20))
for D in sorted({p[0] for p in pts}): pts.append((D, 0.5))
pts = sorted({(D, round(L, 7)) for D, L in pts if L < 5.6}); inf = [float(v["r"]) ** 2 / 2 for v in read("no_echo_modes.csv") if v["D"] == "inf"]


def rule(n, m):
    """the solution L of L = m + 3/4 + b (1 - k^2/2)/(k sqrt n), k^2 = 2L/(n + 2L)"""
    L = m + 0.75
    for _ in range(200): q = 2 * L / (n + 2 * L); L = m + 0.75 + B * (1 - q / 2) / math.sqrt(n * q)
    return L


svg = G.Svg(860, surface="#ffffff"); W, H, X, Y = 640, 380, 74, 74; XI = X + W + 52
G.caption(svg, 24, 30, "Seen in the variable k²N the smooth members hardly move with the dimension", "every dot is one solution")
xm, ym = G.axes(svg, X, Y, W, H, (3.6, 60, "log"), (0, 5.6), "D, number of spacetime dimensions (log scale)", "k²N = N − (D − 2)/2", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for m in range(0, 5):
    g = [3.6 * (60 / 3.6) ** (i / 120) for i in range(121)]; c = [(D, rule(D - 2, m)) for D in g]; c = [p for p in c if p[1] < 5.6]
    for (a, u), (b, v) in zip(c, c[1:]): svg.line(xm(a), ym(u), xm(b), ym(v), G.SERIES[1], 1.5)
svg.line(XI, Y, XI, Y + H, G.GRID); svg.text(XI, Y + H + 18, "∞", 17, anchor="middle")
for D, L in pts: G.marker(svg, "circle", xm(D), ym(L), G.SERIES[0], f"D = {D:g}, k²N = {L:.6f}")
for L in inf:
    if L < 5.6: G.marker(svg, "circle", XI, ym(L), G.SERIES[0], f"D = infinity, k²N = {L:.6f}")
svg.text(xm(9.1), ym(0.5) + 20, "flat cosmology, ½ in every dimension", 11, G.INK)
LX = X + W - 215; G.marker(svg, "circle", LX, 56, G.SERIES[0], "computed"); svg.text(LX + 10, 60, "computed", 11)
svg.line(LX + 80, 56, LX + 104, 56, G.SERIES[1], 1.8); svg.text(LX + 110, 60, "rule, m = 0 to 4", 11)
h = G.footnote(svg, ["solver/newmath: no_echo_plane.csv, no_echo_large_D_review.csv, no_echo_modes.csv"], None, [], 500)
Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "members.svg").write_text(svg.finish(h), encoding="utf-8")
for D, L in pts:
    m = min(range(-1, 9), key=lambda m: abs(rule(D - 2, m) - L) if m >= 0 else abs(0.5 - L)); print(f"D {D:g}  k^2N {L:.6f}  " + (f"rule {rule(D - 2, m):.6f}" if m >= 0 else "flat cosmology"))
print("largest distance of a dot above the lowest row to the rule:", f"{max(min(abs(rule(D - 2, m) - L) for m in range(5)) for D, L in pts if L > 0.6):.4f}")
