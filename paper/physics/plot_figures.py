#!/usr/bin/env python3
"""The three figures of the paper, as SVG at column width (360 px print at 3.4 in) or page width (742 px at 7 in):
  delta_gamma.svg  Delta and gamma of the critical solution against D - 3, with published values
  near_three.svg   Delta between D = 3.0000055 and 3.0000075 (solver/rt/rt_low_end.csv, 192 points)
  solutions.svg    the echo periods of all solutions (dashed: preliminary at every finite D), against D - 3 and against 1/(D - 2)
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
firm = {r["solution"] for r in allrows if r["grade"] == "solved" and r["D"] != "inf"}; VAL = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([\d.]+)\}", (HERE / "values.tex").read_text(encoding="utf-8")))
sol = {s: sorted((float(r["D"]), float(r["Delta"])) for r in allrows if r["solution"] == s and r["D"] != "inf") for s in NAMES}
inf = {r["solution"]: float(r["Delta"]) for r in allrows if r["D"] == "inf"}
BLUE, INK = G.SERIES[0], G.INK
COL = dict(zip(NAMES, [BLUE, G.SERIES[1], G.SERIES[2], "#b07700", "#8a4fc8", "#c2387a", "#5b6b7a", INK, "#007a87", "#8c564b", "#3f51b5"]))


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


def dot(svg, x, y, c, r=2.6): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}"/>')


# Figure 1
svg = G.Svg(360, surface="#ffffff"); X, W, H = 50, 298, 150; span = (3e-6, 2e5, "log"); Y1, Y2 = 12, 212
xm, ym = G.axes(svg, X, Y1, W, H, span, (1.5, 3.6), "D − 3", "echo period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
line(svg, [(xm(d - 3), ym(v)) for d, v in sol["1"]], BLUE)
line(svg, [(X + W * 0.86, ym(inf["1"])), (X + W, ym(inf["1"]))], INK, 1, ' stroke-dasharray="3 3"'); svg.text(X + W - 3, ym(inf["1"]) - 6, "limit 1.6439", 10.5, INK, anchor="end")
pub = [(float(r["D"]), float(r["published"]), r["paper"]) for r in rows("solutions_by_method.csv") if r["solution"] == "1" and r["published"]]
gp = [(float(r["D"]), float(r["published_lo"]), float(r["published_hi"])) for r in rows("gamma_published_compare.csv") if r["quantity"] == "gamma" and r["published_lo"]]
dp = [(float(r["D"]), float(r["published_lo"])) for r in rows("gamma_published_compare.csv") if r["quantity"] == "Delta" and r["published_lo"]]
dp += [(float(r["D"]), float(r["Delta"])) for r in rows("published_table3_eegj.csv") if float(r["D"]) > 4]
last = None
for d, v in sorted([(d, v) for d, v, _ in pub] + dp):
    q = (xm(d - 3), ym(v))
    if last and abs(q[0] - last[0]) < 2 and abs(q[1] - last[1]) < 2: continue
    ring(svg, *q, G.SERIES[1]); last = q
top = max(sol["1"], key=lambda t: t[1]); low = min((t for t in sol["1"] if t[0] < 4), key=lambda t: t[1])
svg.text(xm(top[0] - 3) - 6, ym(top[1]) - 1, "3.4668 at D = 3.756", 10.5, INK, anchor="end"); svg.text(xm(low[0] - 3), ym(low[1]) + 17, "1.917 at D = 3.0011", 10.5, INK, anchor="middle")
g = {}
for r in rows("gamma_all.csv"): g[float(r["D"])] = float(r["gamma"])
for r in csv.DictReader(open(ROOT / "solver/rt/data/rt_modes.csv", newline="")):
    if r["solution"] == "1" and r["kind"] == "physical" and float(r["D"]) < 3.06: g[float(r["D"])] = float(r["gamma"])
g = sorted(g.items())
xm, ym = G.axes(svg, X, Y2, W, 112, span, (0.05, 0.55), "D − 3", "exponent γ", xfmt=p10, yfmt=lambda v: f"{v:g}")
line(svg, [(X, ym(0.5)), (X + W, ym(0.5))], INK, 1, ' stroke-dasharray="3 3"'); svg.text(X + 6, ym(0.5) - 5, "limit 1/2", 10.5, INK)
line(svg, [(xm(d - 3), ym(v)) for d, v in g], BLUE); last = None
for d, lo, hi in sorted(gp):
    q = (xm(d - 3), ym((lo + hi) / 2))
    if last and abs(q[0] - last[0]) < 2 and abs(q[1] - last[1]) < 2: continue
    ring(svg, *q, G.SERIES[1]); last = q
line(svg, [(X + 8, ym(0.40)), (X + 24, ym(0.40))], BLUE); svg.text(X + 29, ym(0.40) + 4, "this work", 10.5, INK); ring(svg, X + 16, ym(0.33), G.SERIES[1]); svg.text(X + 29, ym(0.33) + 4, "published", 10.5, INK)
(out / "delta_gamma.svg").write_text(svg.finish(Y2 + 112 + 42), encoding="utf-8")

# Figure 2
svg = G.Svg(360, surface="#ffffff"); near = sorted((1e6 * float(r["eps"]) ** 2, float(r["Delta"])) for r in csv.DictReader(open(ROOT / "solver/rt/rt_low_end.csv", newline="")) if r["M"] == "192" and float(r["eps"]) ** 2 < 7.3e-6)
xm, ym = G.axes(svg, X, 12, W, 140, (5.4, 7.4), (2.2, 3.0), "10⁶ (D − 3)", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
line(svg, [(xm(d), ym(v)) for d, v in near], BLUE)
for d, v in near: dot(svg, xm(d), ym(v), BLUE)
svg.text(xm(near[0][0]) + 9, ym(near[0][1]) + 4, f"last solved point: Δ = {near[0][1]:.4f}", 10.5, INK); m = min(near, key=lambda t: abs(t[1] - 2.7259))
svg.text(xm(m[0]) + 10, ym(2.7259) + 4, "steepest at Δ = 2.73", 10.5, INK)
(out / "near_three.svg").write_text(svg.finish(12 + 140 + 42), encoding="utf-8")

# Figure 3
svg = G.Svg(742, surface="#ffffff"); Hh = 205
xm, ym = G.axes(svg, 50, 14, 290, Hh, span, (1, 16), "D − 3", "echo period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
for s in reversed([s for s in NAMES if len(sol[s]) > 1]): line(svg, [(xm(d - 3), ym(v)) for d, v in sol[s]], COL[s])
pk = max(sol["2"], key=lambda t: t[1]); svg.text(xm(0.05), ym(pk[1]) - 6, f"{VAL['Deltapeak']} at D = {VAL['Dpeak']}", 10.5, INK, anchor="end"); svg.text(xm(0.006), ym(14.2), "third", 11, COL["3"], anchor="end"); svg.text(xm(1e-3), ym(6.2), "second", 11, COL["2"], anchor="end"); svg.text(xm(1e-3), ym(2.3), "first", 11, COL["1"], anchor="end")
A, B = 418, 270
xm, ym = G.axes(svg, A, 14, B, Hh, (-0.003, 0.03), (0.9, 2.4), "1/(D − 2)", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
assert max(v for s in NAMES for d, v in sol[s] if 1 / (d - 2) <= 0.03) < 2.4, "the right panel ends below a point"
for s in reversed(NAMES):
    if s in inf: dot(svg, xm(0), ym(inf[s]), COL[s])
    if not sol[s]: continue
    p = ([(0, inf[s])] if s in inf and len(sol[s]) > 1 else []) + sorted((1 / (d - 2), v) for d, v in sol[s] if 1 / (d - 2) <= 0.03)
    if s not in firm and len(p) > 1:
        line(svg, [(xm(u), ym(v)) for u, v in p], COL[s], 1.4, ' stroke-dasharray="4 3"')
    elif len(p) > 1: line(svg, [(xm(u), ym(v)) for u, v in p], COL[s])
    else: dot(svg, xm(p[0][0]), ym(p[0][1]), COL[s], 3.2); svg.text(xm(p[0][0]) + 7, ym(p[0][1]) + 12, s, 11, COL[s])
for s, y in ((s, ym(inf[s])) for s in inf): svg.text(xm(0) + (6 if s in ("8", "10") else -6), y + 4, s, 11, COL[s], anchor="start" if s in ("8", "10") else "end")
(out / "solutions.svg").write_text(svg.finish(14 + Hh + 42), encoding="utf-8")
print({s: len(v) for s, v in sol.items()}, "points;", len(g), "dimensions with gamma;", "highest", top, "lowest", low, "second highest", pk)
