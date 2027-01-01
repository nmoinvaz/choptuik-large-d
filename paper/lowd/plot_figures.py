#!/usr/bin/env python3
"""The six figures of the paper, as SVG at column width (360 px print at 3.4 in). Colors: one per solution, hp/solution_colors.py.
  whole.svg   echo period and critical exponent of Choptuik's solution against D - 3 up to D = 4, with published values    hp/data/solutions_all_D.csv, gamma_all.csv, solver/rt/data/rt_modes.csv, hp/data/published_table3_eegj.csv, published_lowD_table.csv, solutions_by_method.csv
  field.svg   the field along the light cone over one period at four D, on one scale                                       solver/newmath/cone_waves.csv
  turn.svg    the period around its minimum, and at the lowest dimensions                                                  solutions_all_D.csv, solver/rt/rt_low_end.csv
  three.svg   the periods of solutions 1 to 3 against D - 3                                                                solutions_all_D.csv
  shape.svg   the field's rate along the light cone over half a period at four D, and the distance of the pole at the center from real time   solver/newmath/cone_waves.csv, center_pole.csv
  toward.svg  W on the light cone and the largest central derivative, against D - 3                                         solver/rt/data/rt_d3_profile.csv

    python3 plot_figures.py [OUTDIR] [--check]     --check draws into a temporary folder and compares"""
import csv
import math
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path[:0] = [str(ROOT / "hp")]
import data_graphs as G
from solution_colors import ramp

CHECK = "--check" in sys.argv; args = [a for a in sys.argv[1:] if not a.startswith("--")]
out = Path(tempfile.mkdtemp()) if CHECK else Path(args[0]) if args else HERE
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
COL = ramp(list(range(1, 12))); INK = G.INK; PUB = G.SERIES[1]
sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"); p10 = lambda v: {0: "1", 1: "10"}.get(round(math.log10(v)), "10" + str(round(math.log10(v))).translate(sup)) if abs(math.log10(v) - round(math.log10(v))) < 1e-9 else ""
sol = {}
for r in rows("hp/data/solutions_all_D.csv"):
    if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit": sol.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
for v in sol.values(): v.sort()
low = sorted((float(r["eps"]) ** 2, float(r["Delta"])) for r in rows("solver/rt/rt_low_end.csv") if r["M"] == "192")
g = {round(float(r["D"]), 9): float(r["gamma"]) for r in rows("hp/data/gamma_all.csv")}
g[3.1] = float(next(r["reference"] for r in rows("hp/data/gamma_cut_refit.csv") if r["item"] == "gamma(3.1)" and r["part"] == "score"))
for r in sorted(rows("solver/rt/data/rt_modes.csv"), key=lambda r: int(r["M"])):
    if r["solution"] == "1" and r["kind"] == "physical" and float(r["lambda"]) > 0 and abs(float(r["lambda_im"])) < 1e-9: g[round(float(r["D"]), 9)] = float(r["gamma"])


def line(svg, pts, c, w=1.4, dash=""):
    keep = pts[:1]
    for q in pts[1:]:
        if math.hypot(q[0] - keep[-1][0], q[1] - keep[-1][1]) >= 0.5: keep.append(q)
    svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in keep) + '"/>')


def dots(svg, pts, c, r=2.4, apart=5):
    last = None
    for x, y in pts:
        if last is None or math.hypot(x - last[0], y - last[1]) >= apart or (x, y) == pts[-1]: svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}" stroke="#ffffff" stroke-width="0.6"/>'); last = (x, y)


def rings(svg, pts, apart=6):
    last = None
    for x, y in pts:
        if last is None or math.hypot(x - last[0], y - last[1]) >= apart: svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="none" stroke="{PUB}" stroke-width="1.2"/>'); last = (x, y)


G.nice_log_ticks = lambda lo, hi: [10.0 ** k for k in range(-9, 9) if lo <= 10.0 ** k <= hi]
X, W, B = 54, 294, COL[1]; span = (3e-6, 1.3, "log")
one = [(d - 3, v) for d, v in sol[1] if d <= 4]
pub = sorted([(float(r["D"]) - 3, float(r["Delta"])) for r in rows("hp/data/published_table3_eegj.csv") if float(r["D"]) <= 4] + [(float(r["D"]) - 3, float(r["published"])) for r in rows("hp/data/solutions_by_method.csv") if r["solution"] == "1" and r["published"] and float(r["D"]) <= 4])
svg = G.Svg(360, surface="#ffffff")
xm, ym = G.axes(svg, X, 12, W, 170, span, (0.5, 3.7), "D − 3", "echoing period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
p = [(xm(10 ** (-5.4 + 5.4 * i / 99)), ym(3.88 * 10 ** (0.15 * (-5.4 + 5.4 * i / 99)))) for i in range(100)]; line(svg, [q for q in p if q[1] >= 12], G.INK_SOFT, 1.2, ' stroke-dasharray="4 3"'); svg.text(xm(4e-5), ym(0.62), "conjectured power law", 11, G.INK_SOFT)
rings(svg, [(xm(d), ym(v)) for d, v in pub]); line(svg, [(xm(d), ym(v)) for d, v in one], B, 1); dots(svg, [(xm(d), ym(v)) for d, v in one], B)
svg.text(xm(8e-6), ym(2.82), "still rising", 11, INK); svg.text(xm(4e-4), ym(1.917) - 10, "minimum", 11, INK, anchor="middle"); svg.text(xm(0.16), ym(3.4668) + 6, "maximum", 11, INK, anchor="end"); svg.line(xm(0.17), ym(3.4668) + 2, xm(0.62), ym(3.4668), G.INK_SOFT, 0.8)
xm, ym = G.axes(svg, X, 238, W, 130, span, (0, 0.42), "D − 3", "critical exponent γ", xfmt=p10, yfmt=lambda v: f"{v:g}")
gp = [(float(r["D"]) - 3, float(r["published_lo"])) for r in rows("hp/data/gamma_published_compare.csv") if r["quantity"] == "gamma" and r["published_lo"] and float(r["D"]) < 4] + [(float(r["D"]) - 3, float(r["value"])) for r in rows("hp/data/published_lowD_table.csv") if r["quantity"] == "gamma" and "two digits" not in r["note"]]; rings(svg, [(xm(d), ym(v)) for d, v in sorted(gp)])
pts = [(xm(d - 3), ym(v)) for d, v in sorted(g.items()) if d <= 4]; line(svg, pts, B, 1); dots(svg, pts, B); svg.text(xm(1.1e-5), ym(0.0681) - 10, "lowest, 0.0681", 11, INK)
dots(svg, [(X + 14, 256)], B); svg.text(X + 24, 260, "this work", 11, INK); rings(svg, [(X + 14, 272)]); svg.text(X + 24, 276, "published", 11, INK)
(out / "whole.svg").write_text(svg.finish(238 + 130 + 42), encoding="utf-8")

svg = G.Svg(360, surface="#ffffff"); G.nice_log_ticks = lambda lo, hi: [v for v in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2) if lo <= v <= hi]
xm, ym = G.axes(svg, X, 12, W, 130, (8e-5, 1.2e-2, "log"), (1.9, 2.1), "D − 3", "echoing period Δ", xfmt=lambda v: {1e-4: "0.0001", 3e-4: "0.0003", 1e-3: "0.001", 3e-3: "0.003", 1e-2: "0.01"}[v], yfmt=lambda v: f"{v:.2f}")
p = [(xm(d), ym(v)) for d, v in one if 8e-5 <= d <= 1.2e-2 and v <= 2.1]; line(svg, p, B, 1); dots(svg, p, B, 2.6)
xm, ym = G.axes(svg, X, 200, W, 150, (5.4, 7.4), (2.2, 3.0), "10⁶ (D − 3)", "echoing period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
p = [(xm(d * 1e6), ym(v)) for d, v in low if d <= 7.4e-6]; line(svg, p, B, 1); dots(svg, p, B, 2.8, 0); svg.text(p[0][0] + 10, p[0][1] + 4, "lowest D", 11, INK); m = min(low, key=lambda t: abs(t[1] - 2.7259)); svg.text(xm(m[0] * 1e6) + 10, ym(m[1]) + 4, "steepest", 11, INK)
(out / "turn.svg").write_text(svg.finish(200 + 150 + 42), encoding="utf-8")

G.nice_log_ticks = lambda lo, hi: [10.0 ** k for k in range(-9, 9) if lo <= 10.0 ** k <= hi]
svg = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(svg, X, 12, W, 210, (3e-6, 5, "log"), (0, 16), "D − 3", "echoing period Δ", xfmt=p10, yfmt=lambda v: f"{v:g}")
for k in (3, 2, 1):
    p = [(xm(d - 3), ym(v)) for d, v in sol[k] if d <= 8]; line(svg, p, COL[k], 1); dots(svg, p, COL[k])
for k, x, dy in ((1, 2e-4, -10), (2, 2e-4, -12), (3, 8e-3, -12)): v = min(sol[k], key=lambda t: abs(math.log(t[0] - 3) - math.log(x))); svg.text(xm(x), ym(v[1]) + dy, {1: "Choptuik's solution", 2: "second solution", 3: "third solution"}[k], 11, COL[k], anchor="middle" if k < 3 else "end")
svg.line(xm(1), 12, xm(1), 222, G.INK_SOFT, 0.8); svg.text(xm(1) + 4, 214, "D = 4", 11, G.INK_SOFT)
(out / "three.svg").write_text(svg.finish(12 + 210 + 42), encoding="utf-8")
# the field itself at four dimensions, and how close its pole comes to real time
wave = {}
for r in rows("solver/newmath/cone_waves.csv"):
    if r["solution"] == "1": wave.setdefault(float(r["D"]), (float(r["half_period"]), []))[1].append((float(r["s"]), float(r["rate"])))
SHADE = {4.0: G.SERIES[0], 3.05: G.SERIES[2], 3.00125: G.SERIES[3], 3.0000065: G.SERIES[1]}; svg = G.Svg(360, surface="#ffffff"); X, W = 54, 294
xm, ym = G.axes(svg, X, 12, W, 150, (0, 1), (-0.05, 1.12), "part of half a period", "dϕ/d ln r on the light cone", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for D, c, t, at, y in ((4.0, SHADE[4.0], "D = 4", 0.5, 0.86), (3.05, SHADE[3.05], "3.05", 0.5, 0.545), (3.00125, SHADE[3.00125], "3.00125", 0.5, 0.24), (3.0000065, SHADE[3.0000065], "3.0000065", 0.46, 0.05)):
    h, p = wave[min(wave, key=lambda d: abs(d - D))]; line(svg, [(xm(a / h), ym(v * math.sqrt(2))) for a, v in p + [(h, 0.0)]], c, 1.8)  # the paper's field is sqrt2 times the table's
    svg.text(xm(at), ym(y), t, 11, c, anchor="middle")
near = sorted((float(r["D"]) - 3, float(r["delta"])) for r in rows("solver/newmath/center_pole.csv") if r["solution"] == "1" and r["delta"] and float(r["D"]) <= 4)
xm, ym = G.axes(svg, X, 222, W, 130, (4e-6, 1.3, "log"), (1.5e-4, 0.4, "log"), "D − 3", "pole's distance from real time", xfmt=p10, yfmt=p10)
line(svg, [(xm(d), ym(0.134 * math.sqrt(d))) for d in (2e-4, 0.01)], INK, 1.1, ' stroke-dasharray="5 3"'); dots(svg, [(xm(d), ym(v)) for d, v in near], COL[1]); svg.text(xm(2.2e-3), ym(1.7e-3), "0.134 √(D − 3)", 11, INK)
(out / "shape.svg").write_text(svg.finish(222 + 130 + 42), encoding="utf-8")
# the field over one period
svg = G.Svg(360, surface="#ffffff"); nice, G.nice_ticks = G.nice_ticks, lambda lo, hi, *a, **k: [0, 1, 2, 3] if hi < 5 and lo > -1 else []; xm, ym = G.axes(svg, 34, 12, 314, 220, (-0.1, 3.75), (-3.55, 0.75), "−ln r along the light cone", "field ϕ, each D shifted", xfmt=lambda v: f"{v:g}", yfmt=lambda v: ""); G.nice_ticks = nice
for i, (D, t) in enumerate(((4.0, "D = 4"), (3.05, "D = 3.05"), (3.00125, "D = 3.00125"), (3.0000065, "D = 3.0000065"))):
    h, p = wave[min(wave, key=lambda d: abs(d - D))]; p = p + [(a + h, -v) for a, v in p] + [(2 * h, p[0][1])]; f, F = 0.0, [(0.0, 0.0)]
    for (a, u), (b, v) in zip(p, p[1:]): f += math.sqrt(2) * (u + v) / 2 * (b - a); F.append((b, f))
    top = max(v for _, v in F); y0 = -[0, 1.15, 2.1, 2.95][i]; line(svg, [(xm(a), ym(y0 + v - top / 2)) for a, v in F], SHADE[D], 2.2); svg.add(f'<circle cx="{xm(2 * h):.1f}" cy="{ym(y0 + F[-1][1] - top / 2):.1f}" r="3" fill="{SHADE[D]}"/>')
    svg.text(xm(3.7), ym(y0 + F[-1][1] - top / 2) + 17, f"{t}, period {2 * h:.2f}", 11, SHADE[D], anchor="end")
(out / "field.svg").write_text(svg.finish(12 + 220 + 42), encoding="utf-8")

prof = {}
for r in sorted(rows("solver/rt/data/rt_d3_profile.csv"), key=lambda r: int(r["M"])): prof[float(r["eps"]) ** 2] = r
prof = sorted(prof.items()); span = (5e-6, 5e-3, "log"); svg = G.Svg(360, surface="#ffffff")
xm, ym = G.axes(svg, X, 12, W, 130, span, (0, 0.7), "D − 3", "W on the light cone", xfmt=p10, yfmt=lambda v: f"{v:g}")
for c, t, at, dy in (("W1_max", "largest value during a period", 1.2e-4, -14), ("W1_min", "lowest value during a period", 1.2e-4, 20)):
    p = [(xm(d), ym(float(r[c]))) for d, r in prof]; line(svg, p, B, 1); dots(svg, p, B); q = min(prof, key=lambda t: abs(math.log(t[0] / at))); svg.text(xm(at), ym(float(q[1][c])) + dy, t, 11, INK)
xm, ym = G.axes(svg, X, 200, W, 130, span, (0, 12), "D − 3", "max |ω₃⁺ − ω₃⁻|", xfmt=p10, yfmt=lambda v: f"{v:g}")
p = [(xm(d), ym(float(r["d3max"]))) for d, r in prof]; line(svg, p, B, 1); dots(svg, p, B)
(out / "toward.svg").write_text(svg.finish(200 + 130 + 42), encoding="utf-8")
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")), len(one), "points", len(gp), "published exponents")
