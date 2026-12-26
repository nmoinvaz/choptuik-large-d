#!/usr/bin/env python3
"""formula.svg: r = k sqrt(n) of the members with m = -1 (the flat cosmology) to 6 against n = D - 2, from solver/newmath/no_echo_list_by_D.csv (D 3.1 to 502), on the lines of the
expansion (3L + sqrt(L^2 + 4L))/2 = 2m + 5/2 + g_1(q)/r + ... + g_7(q)/r^7 (no_echo_gamma_poly.csv). Prints the largest error for each m.   python3 plot_formula.py [OUT.svg]"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path.insert(0, str(ROOT / "hp"))
import data_graphs as G

T = ROOT / "solver/newmath"; C = {}
for v in csv.DictReader(open(T / "no_echo_gamma_poly.csv", newline="")): C.setdefault(int(v["order"]), []).append(float(v["coefficient"]))
pts = [(float(v["D"]) - 2, int(v["number"]) - 2, float(v["r"])) for v in csv.DictReader(open(T / "no_echo_list_by_D.csv", newline="")) if v["D"].strip()]


def rate(n, m, top=7):
    """the root r of the expansion with the terms to g_top, by bisection in L"""
    def miss(L):
        q = n / (n + 2 * L); r = math.sqrt(2 * L * q)
        return (3 * L + math.sqrt(L * L + 4 * L)) / 2 - 2 * m - 2.5 - sum(sum(a * q ** i for i, a in enumerate(C[o])) / r ** o for o in (1, 3, 5, 7) if o <= top)
    lo, hi = m + 0.7, m + 3.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if miss(mid) > 0: hi = mid
        else: lo = mid
    return math.sqrt(2 * lo * n / (n + 2 * lo))


def main(out):
    svg = G.Svg(360, surface="#ffffff"); X, Y, W, H = 40, 12, 296, 176
    G.nice_log_ticks = lambda lo, hi: [1, 3, 10, 30, 100, 300]
    xm, ym = G.axes(svg, X, Y, W, H, (1, 600, "log"), (0.6, 4.0), "D − 2 (log scale)", "r = k√(D − 2)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    grid = [1.05 * (560 / 1.05) ** (i / 160) for i in range(161)]; worst = {}
    for m in range(1, 7): svg.add(f'<polyline fill="none" stroke="{G.SERIES[1]}" stroke-width="1.4" points="' + " ".join(f"{xm(n):.2f},{ym(rate(n, m)):.2f}" for n in grid) + '"/>')
    for n, m, r in pts:
        if m > 6: continue
        svg.add(f'<circle cx="{xm(n):.1f}" cy="{ym(r):.1f}" r="2.4" fill="{G.SERIES[0]}"><title>D = {n + 2:g}, r = {r:.6f}</title></circle>')
        if m >= 1: worst[m] = max(worst.get(m, 0), abs(rate(n, m) / r - 1))
    for m in range(1, 7): svg.text(xm(560) + 6, ym(rate(500, m)) + 4, str(m), 11, G.SERIES[1])
    svg.text(xm(560) + 6, ym(rate(500, 6)) - 12, "m", 11, G.SERIES[1]); svg.text(xm(30), ym(1.0) + 16, "flat cosmology", 11, G.INK)
    out.write_text(svg.finish(Y + H + 44), encoding="utf-8")
    print("largest error of r: " + ", ".join(f"m = {m}: {e:.1e}" for m, e in worst.items()))


if __name__ == "__main__": main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "formula.svg")
