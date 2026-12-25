#!/usr/bin/env python3
"""The three figures of the paper, as SVG at column width (360 px print at 3.4 in) or page width (742 px at 7 in):
  delta_gamma.svg  Delta and gamma of the critical solution against D - 3, with published values
  near_three.svg   Delta between D = 3.0000055 and 3.0000075
  solutions.svg    the echo periods of the eight solutions, against D - 3 and against 1/(D - 2)
Data: hp/data/solutions_all_D.csv (rows marked best), gamma_all.csv, solutions_by_method.csv and gamma_published_compare.csv (published values).   python3 plot_figures.py [OUTDIR]"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path.insert(0, str(ROOT / "hp"))
import data_graphs as G

out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
rows = lambda f: list(csv.DictReader(open(ROOT / "hp/data" / f, newline="", encoding="utf-8")))
sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
p10 = lambda v: "1" if v == 1 else "10" + str(round(__import__("math").log10(v))).translate(sup)
allrows = [r for r in rows("solutions_all_D.csv") if r["best"] == "1"]
sol = {s: sorted((float(r["D"]), float(r["Delta"])) for r in allrows if r["solution"] == s and r["D"] != "inf") for s in "12345678"}
inf = {r["solution"]: float(r["Delta"]) for r in allrows if r["D"] == "inf"}
BLUE, INK = G.SERIES[0], G.INK
COL = dict(zip("12345678", [BLUE, G.SERIES[1], G.SERIES[2], "#b07700", "#8a4fc8", "#c2387a", "#5b6b7a", INK]))


def line(svg, pts, c, w=1.8, dash=""):
    svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in pts) + '"/>')


def ring(svg, x, y, c, r=3.0): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="none" stroke="{c}" stroke-width="1.1"/>')


def dot(svg, x, y, c, r=2.6): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}"/>')


# Figure 1
svg = G.Svg(360, surface="#ffffff"); X, W, H = 50, 298, 168; span = (3e-6, 2e5, "log"); Y1, Y2 = 12, 232
xm, ym = G.axes(svg, X, Y1, W, H, span, (1.5, 3.6), "D − 3", "echo period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
line(svg, [(xm(d - 3), ym(v)) for d, v in sol["1"]], BLUE)
line(svg, [(X + W * 0.86, ym(inf["1"])), (X + W, ym(inf["1"]))], INK, 1, ' stroke-dasharray="3 3"'); svg.text(X + W - 3, ym(inf["1"]) + 14, "limit 1.6439", 10.5, INK, anchor="end")
pub = [(float(r["D"]), float(r["published"]), r["paper"]) for r in rows("solutions_by_method.csv") if r["solution"] == "1" and r["published"]]
gp = [(float(r["D"]), float(r["published_lo"]), float(r["published_hi"])) for r in rows("gamma_published_compare.csv") if r["quantity"] == "gamma" and r["published_lo"]]
dp = [(float(r["D"]), float(r["published_lo"])) for r in rows("gamma_published_compare.csv") if r["quantity"] == "Delta" and r["published_lo"]]
last = None
for d, v in sorted([(d, v) for d, v, _ in pub] + dp):
    q = (xm(d - 3), ym(v))
    if last and abs(q[0] - last[0]) < 2 and abs(q[1] - last[1]) < 2: continue
    ring(svg, *q, G.SERIES[1]); last = q
top = max(sol["1"], key=lambda t: t[1]); low = min(sol["1"], key=lambda t: t[1])
svg.text(xm(top[0] - 3) - 6, ym(top[1]) - 1, "3.4668 at D = 3.756", 10.5, INK, anchor="end"); svg.text(xm(low[0] - 3), ym(low[1]) + 16, "1.917 at D = 3.0011", 10.5, INK, anchor="middle")
g = {}
for r in rows("gamma_all.csv"): g[float(r["D"])] = float(r["gamma"])
g = sorted(g.items())
xm, ym = G.axes(svg, X, Y2, W, 130, span, (0.05, 0.55), "D − 3", "exponent γ", xfmt=p10, yfmt=lambda v: f"{v:g}")
line(svg, [(X, ym(0.5)), (X + W, ym(0.5))], INK, 1, ' stroke-dasharray="3 3"'); svg.text(X + 6, ym(0.5) - 5, "limit 1/2", 10.5, INK)
line(svg, [(xm(d - 3), ym(v)) for d, v in g], BLUE); last = None
for d, lo, hi in sorted(gp):
    q = (xm(d - 3), ym((lo + hi) / 2))
    if last and abs(q[0] - last[0]) < 2 and abs(q[1] - last[1]) < 2: continue
    ring(svg, *q, G.SERIES[1]); last = q
line(svg, [(X + 8, ym(0.40)), (X + 24, ym(0.40))], BLUE); svg.text(X + 29, ym(0.40) + 4, "this work", 10.5, INK); ring(svg, X + 16, ym(0.33), G.SERIES[1]); svg.text(X + 29, ym(0.33) + 4, "published", 10.5, INK)
(out / "delta_gamma.svg").write_text(svg.finish(Y2 + 130 + 42), encoding="utf-8")

# Figure 2
svg = G.Svg(360, surface="#ffffff"); near = [(1e6 * (d - 3), v) for d, v in sol["1"] if 5.5e-6 < d - 3 < 7.5e-6]
xm, ym = G.axes(svg, X, 12, W, 170, (5.4, 7.4), (2.2, 3.0), "10⁶ (D − 3)", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
line(svg, [(xm(d), ym(v)) for d, v in near], BLUE)
for d, v in near: dot(svg, xm(d), ym(v), BLUE)
svg.text(xm(near[0][0]) + 9, ym(near[0][1]) + 4, f"last solved point: Δ = {near[0][1]:.4f}", 10.5, INK); m = min(near, key=lambda t: abs(t[1] - 2.7259))
svg.text(xm(m[0]) + 10, ym(2.7259) + 4, "steepest near Δ = 2.73", 10.5, INK)
(out / "near_three.svg").write_text(svg.finish(12 + 170 + 42), encoding="utf-8")

# Figure 3
svg = G.Svg(742, surface="#ffffff"); Hh = 232
xm, ym = G.axes(svg, 50, 14, 290, Hh, span, (1, 9.5), "D − 3", "echo period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
for s in "7654321": line(svg, [(xm(d - 3), ym(v)) for d, v in sol[s]], COL[s])
pk = max(sol["2"], key=lambda t: t[1]); svg.text(xm(pk[0] - 3) + 8, ym(pk[1]) + 6, "9.122 at D = 3.193", 10.5, INK); svg.text(xm(1e-3), ym(7.85), "second", 11, COL["2"], anchor="end"); svg.text(xm(1e-3), ym(2.3), "first", 11, COL["1"], anchor="end")
A, B = 418, 270
xm, ym = G.axes(svg, A, 14, B, Hh, (0, 0.03), (1.1, 2.1), "1/(D − 2)", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for s in "87654321":
    p = ([(0, inf[s])] if s in inf else []) + sorted((1 / (d - 2), v) for d, v in sol[s] if 1 / (d - 2) <= 0.03)
    if s in "7":
        line(svg, [(xm(u), ym(v)) for u, v in p], COL[s], 1.4, ' stroke-dasharray="4 3"')
    elif len(p) > 1: line(svg, [(xm(u), ym(v)) for u, v in p], COL[s])
    else: dot(svg, xm(p[0][0]), ym(p[0][1]), COL[s], 3.2); svg.text(xm(p[0][0]) + 6, ym(p[0][1]) + 14, "8", 11, COL[s])
    if s in inf: dot(svg, xm(0), ym(inf[s]), COL[s])
for s, y in ((s, ym(inf[s])) for s in inf): svg.text(xm(0) + 7, y + (-6 if s == "1" else 13 if s == "7" else 12), s, 11, COL[s])
(out / "solutions.svg").write_text(svg.finish(14 + Hh + 42), encoding="utf-8")
print({s: len(v) for s, v in sol.items()}, "points;", len(g), "dimensions with gamma;", "highest", top, "lowest", low, "second highest", pk)
