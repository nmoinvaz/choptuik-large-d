#!/usr/bin/env python3
"""The figure of the paper, as SVG at column width (360 px print at 3.4 in):
  delta_gamma.svg  Delta and gamma of the critical solution against D - 3, with published values
Data: hp/data/solutions_all_D.csv (rows marked best), gamma_all.csv, solutions_by_method.csv and gamma_published_compare.csv (published values); solver/rt/data/rt_modes.csv (gamma at D < 3.06).   python3 plot_figures.py [OUTDIR]"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path.insert(0, str(ROOT / "hp"))
import data_graphs as G

out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / "hp/data" / f, newline="", encoding="utf-8") if x[0] != "#"))
sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
p10 = lambda v: "1" if v == 1 else "10" + str(round(__import__("math").log10(v))).translate(sup)
allrows = [r for r in rows("solutions_all_D.csv") if r["best"] == "1" and r["grade"] != "not resolved" and (r["solution"], r["D"]) != ("2", "6.5")]; NAMES = sorted({r["solution"] for r in allrows}, key=int)
sol = {s: sorted((float(r["D"]), float(r["Delta"])) for r in allrows if r["solution"] == s and r["D"] != "inf") for s in NAMES}
inf = {r["solution"]: float(r["Delta"]) for r in allrows if r["D"] == "inf"}
BLUE, INK = G.SERIES[0], G.INK


G.nice_log_ticks = lambda lo, hi: [10.0 ** k for k in (-5, -3, -1, 1, 3, 5)]


def thin(pts):
    """the points at least half a pixel apart, and the last one"""
    keep = pts[:1]
    for q in pts[1:]:
        if abs(q[0] - keep[-1][0]) + abs(q[1] - keep[-1][1]) >= 0.5: keep.append(q)
    return keep if keep[-1] == pts[-1] else keep + pts[-1:]


def line(svg, pts, c, w=1.8, dash=""):
    pts = thin(pts)
    svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in pts) + '"/>')


def ring(svg, x, y, c, r=3.0): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="none" stroke="{c}" stroke-width="1.1"/>')


svg = G.Svg(360, surface="#ffffff"); X, W, H = 50, 298, 150; span = (3e-6, 2e5, "log"); Y1, Y2 = 12, 212
xm, ym = G.axes(svg, X, Y1, W, H, span, (1.5, 3.6), "D − 3", "echoing period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
line(svg, [(xm(d - 3), ym(v)) for d, v in sol["1"]], BLUE)
line(svg, [(X + W * 0.86, ym(inf["1"])), (X + W, ym(inf["1"]))], INK, 1, ' stroke-dasharray="3 3"'); svg.text(X + W - 3, ym(inf["1"]) - 6, "limit 1.6439", 10.5, INK, anchor="end")
pub = [(float(r["D"]), float(r["published"]), r["paper"]) for r in rows("solutions_by_method.csv") if r["solution"] == "1" and r["published"]]
gp = [(float(r["D"]), float(r["published_lo"]), float(r["published_hi"])) for r in rows("gamma_published_compare.csv") if r["quantity"] == "gamma" and r["published_lo"]]
gp += [(float(r["D"]), float(r["value"]), float(r["value"])) for r in rows("published_lowD_table.csv") if r["quantity"] == "gamma" and "two digits" not in r["note"]]
dp = [(float(r["D"]), float(r["published_lo"])) for r in rows("gamma_published_compare.csv") if r["quantity"] == "Delta" and r["published_lo"]]
dp += [(float(r["D"]), float(r["Delta"])) for r in rows("published_table3_eegj.csv") if float(r["D"]) > 4]
last = None
for d, v in sorted([(d, v) for d, v, _ in pub] + dp):
    q = (xm(d - 3), ym(v))
    if last and abs(q[0] - last[0]) < 2 and abs(q[1] - last[1]) < 2: continue
    ring(svg, *q, G.SERIES[1]); last = q
top = max(sol["1"], key=lambda t: t[1]); low = min((t for t in sol["1"] if t[0] < 4), key=lambda t: t[1])
svg.text(xm(top[0] - 3) - 6, ym(top[1]) - 1, "3.4668 at D = 3.756", 10.5, INK, anchor="end"); svg.text(xm(low[0] - 3), ym(low[1]) + 17, "1.917 at D = 3.00115", 10.5, INK, anchor="middle")
g = {}
for r in rows("gamma_all.csv"): g[float(r["D"])] = float(r["gamma"])
for r in csv.DictReader(open(ROOT / "solver/rt/data/rt_modes.csv", newline="")):
    if r["solution"] == "1" and r["kind"] == "physical" and float(r["D"]) < 3.06: g[float(r["D"])] = float(r["gamma"])
g = sorted(g.items())
xm, ym = G.axes(svg, X, Y2, W, 112, span, (0.05, 0.55), "D − 3", "critical exponent γ", xfmt=p10, yfmt=lambda v: f"{v:g}")
line(svg, [(X, ym(0.5)), (X + W, ym(0.5))], INK, 1, ' stroke-dasharray="3 3"'); svg.text(X + 6, ym(0.5) - 5, "limit 1/2", 10.5, INK)
line(svg, [(xm(d - 3), ym(v)) for d, v in g], BLUE); last = None
for d, lo, hi in sorted(gp):
    q = (xm(d - 3), ym((lo + hi) / 2))
    if last and abs(q[0] - last[0]) < 2 and abs(q[1] - last[1]) < 2: continue
    ring(svg, *q, G.SERIES[1]); last = q
line(svg, [(X + 8, ym(0.40)), (X + 24, ym(0.40))], BLUE); svg.text(X + 29, ym(0.40) + 4, "this work", 10.5, INK); ring(svg, X + 16, ym(0.33), G.SERIES[1]); svg.text(X + 29, ym(0.33) + 4, "published", 10.5, INK)
(out / "delta_gamma.svg").write_text(svg.finish(Y2 + 112 + 42), encoding="utf-8")

print(len(sol["1"]), "points;", len(g), "dimensions with gamma;", "highest", top, "lowest", low)
