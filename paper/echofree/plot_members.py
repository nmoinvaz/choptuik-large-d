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


svg = G.Svg(360, surface="#ffffff"); X, Y, W, H = 40, 12, 268, 236; XI = X + W + 32
G.nice_log_ticks = lambda lo, hi: [4, 7, 12, 22, 42]
xm, ym = G.axes(svg, X, Y, W, H, (3.6, 48, "log"), (0, 5.6), "dimension D (log scale)", "k²N = N − (D − 2)/2", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for m in range(0, 5):
    g = [3.6 * (48 / 3.6) ** (i / 120) for i in range(121)]; c = [(xm(D), ym(L)) for D in g if (L := rule(D - 2, m)) < 5.6]
    svg.add(f'<polyline fill="none" stroke="{G.SERIES[1]}" stroke-width="1.4" points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in c) + '"/>')
svg.line(XI, Y, XI, Y + H, G.GRID); svg.text(XI, Y + H + 18, "∞", 14, anchor="middle")
dot = lambda x, y, tip: svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{G.SERIES[0]}"><title>{tip}</title></circle>')
for D, L in pts: dot(xm(D), ym(L), f"D = {D:g}, k²N = {L:.6f}")
for L in inf:
    if L < 5.6: dot(XI, ym(L), f"D = infinity, k²N = {L:.6f}")
svg.text(xm(8.6), ym(0.5) + 18, "flat cosmology", 11, G.INK); [svg.text(xm(8.6), ym(rule(6.6, m)) - 7, f"m = {m}", 11, G.SERIES[1]) for m in range(5)]
Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "members.svg").write_text(svg.finish(Y + H + 44), encoding="utf-8")
for D, L in pts:
    m = min(range(-1, 9), key=lambda m: abs(rule(D - 2, m) - L) if m >= 0 else abs(0.5 - L)); print(f"D {D:g}  k^2N {L:.6f}  " + (f"rule {rule(D - 2, m):.6f}" if m >= 0 else "flat cosmology"))
print("largest distance of a dot above the lowest row to the rule:", f"{max(min(abs(rule(D - 2, m) - L) for m in range(5)) for D, L in pts if L > 0.6):.4f}")
