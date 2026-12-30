#!/usr/bin/env python3
"""The seven figures of the paper, as SVG at column width (360 px print at 3.4 in) or page width (742 px at 7 in). Colors: one per solution, hp/solution_colors.py.
  family.svg    the echo period of solutions 1 to 11 against D - 2, and at D = infinity             hp/data/solutions_all_D.csv, ladder_law_solutions.csv
  infinity.svg  every solution solved at D = infinity: its period, and the step of omega^2           ladder_law_solutions.csv, ladder_inf_high.csv
  waves.svg     the wave on the light cone during one echo, solutions 1 to 3 near D = 4                solver/cauchy/data/cone_data.csv
  law.svg       period times sqrt(D - 2) against number/(D - 2), and the calculated curve            solutions_all_D.csv, limit_walk_points.csv, limit_curve.csv
  derived.svg   the period derived at D = infinity against the solved one, and the difference        large_d_series.csv (through large_d_period.py), large_d_period_test.csv
  modes.svg     the growing rates of solutions 1 to 11 at D = infinity                               mode_field.csv
  horizon.svg   the size of the wave along the inner horizon against the echo period                 solver/cauchy/data/cauchy_horizon.csv

    python3 plot_figures.py [OUTDIR] [--check]     --check draws into a temporary folder and compares"""
import csv
import math
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; IC = ROOT / "solver/inner_conv"; sys.path[:0] = [str(ROOT / "hp")]
import data_graphs as G
from solution_colors import ramp

CHECK = "--check" in sys.argv; args = [a for a in sys.argv[1:] if not a.startswith("--")]
out = Path(tempfile.mkdtemp()) if CHECK else Path(args[0]) if args else HERE
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
COL = ramp(list(range(1, 12))); INK = G.INK
sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"); p10 = lambda v: {0: "1", 1: "10"}.get(round(math.log10(v)), "10" + str(round(math.log10(v))).translate(sup))
sol = {}
for r in rows("hp/data/solutions_all_D.csv"):
    if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit": sol.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
for v in sol.values(): v.sort()
inf = {int(r["solution"]): (float(r["Delta"]), float(r["omega"])) for f in ("ladder_law_solutions.csv", "ladder_inf_high.csv") for r in rows(f"solver/inner_conv/data/{f}")}


def line(svg, pts, c, w=1.4, dash=""):
    keep = pts[:1]
    for q in pts[1:]:
        if abs(q[0] - keep[-1][0]) + abs(q[1] - keep[-1][1]) >= 0.5: keep.append(q)
    svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in keep) + '"/>')


def dot(svg, x, y, c, r=2.4, edge=0.6): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}" stroke="#ffffff" stroke-width="{edge}"/>')


def dots(svg, pts, c, r=2.4, apart=5):
    last = None
    for x, y in pts:
        if last is None or math.hypot(x - last[0], y - last[1]) >= apart: dot(svg, x, y, c, r); last = (x, y)
    if pts and last != pts[-1]: dot(svg, *pts[-1], c, r)


# 1: the family
svg = G.Svg(742, surface="#ffffff"); X, Y, W, H = 52, 12, 560, 268
xm, ym = G.axes(svg, X, Y, W, H, (0.95, 1100, "log"), (0.9, 17, "log"), "D − 2", "echoing period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for k in sorted(sol, reverse=True):
    p = [(xm(d - 2), ym(v)) for d, v in sol[k] if d <= 1002]; line(svg, p, COL[k], 1.2); dots(svg, p, COL[k])
for k in sol: dot(svg, X + W + 26, ym(inf[k][0]), COL[k], 3)
svg.text(X + W + 26, Y + H + 16, "∞", 13, INK, anchor="middle")
for i, k in enumerate(sol): y = Y + H - 6 - (10 - i) * 13; svg.line(X + W + 31, ym(inf[k][0]), X + W + 52, y, G.GRID, 0.8); svg.text(X + W + 56, y + 4, str(k), 11.5, COL[k])
svg.text(X + W + 60, Y + H - 6 - 10 * 13 - 14, "solution", 11, INK, anchor="middle")
for k in sol:
    d, v = sol[k][0]
    if 3 < k < 9: svg.text(xm(d - 2) + 3, ym(v) - 7, str(k), 11.5, COL[k])
svg.text(xm(16.5), ym(sol[10][0][1]) - 9, "9 to 11", 11.5, COL[10])
for k, d in ((1, 3.3), (2, 3.15), (3, 3.15)): v = min(sol[k], key=lambda t: abs(t[0] - d))[1]; svg.text(xm(d - 2), ym(v) - 8, str(k), 11.5, COL[k], anchor="middle")
svg.line(xm(2), Y, xm(2), Y + H, G.INK_SOFT, 0.8); svg.text(xm(2) + 5, Y + H - 8, "four dimensions", 11, G.INK_SOFT)
(out / "family.svg").write_text(svg.finish(Y + H + 42), encoding="utf-8")

# 2: D = infinity
svg = G.Svg(360, surface="#ffffff"); X, W = 50, 298; ks = sorted(inf)
xm, ym = G.axes(svg, X, 12, W, 150, (0, 130), (0.2, 1.8), "number of the solution", "echoing period Δ at D = ∞", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
dots(svg, [(xm(k), ym(inf[k][0])) for k in ks], G.SERIES[0], 2.6, 0)
svg.text(xm(1) + 9, ym(inf[1][0]) + 4, "Choptuik's solution", 11, INK); svg.text(X + W - 2, ym(inf[ks[-1]][0]) - 10, f"number {ks[-1]}", 11, INK, anchor="end")
xm, ym = G.axes(svg, X, 216, W, 110, (0, 130), (1.5, 3.5), "number of the solution", "step of ω² per solution", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
line(svg, [(X, ym(1.89506)), (X + W, ym(1.89506))], INK, 1.2, ' stroke-dasharray="4 3"'); svg.text(X + W - 4, ym(1.89506) + 14, "calculated limit 1.895", 11, INK, anchor="end")
dots(svg, [(xm((a + b) / 2), ym((inf[b][1] ** 2 - inf[a][1] ** 2) / (b - a))) for a, b in zip(ks, ks[1:])], G.SERIES[0], 2.6, 0)
(out / "infinity.svg").write_text(svg.finish(216 + 110 + 42), encoding="utf-8")

# 3: the law
argv = sys.argv; sys.argv = ["limit_next.py"]; sys.path.insert(0, str(IC)); import limit_next as LN; import large_d_period as LP; sys.argv = argv
svg = G.Svg(360, surface="#ffffff"); x0, x1, y0, y1 = 0.018, 1.2, 10, 40; SHOW = {3: 0.8, 5: 0.8, 11: 0.8, 15: 0.3, 30: 0.3, 50: 0.3}; LCOL = {3: COL[3], 5: COL[5], 11: COL[11], 15: G.SERIES[1], 30: G.SERIES[8], 50: G.SERIES[9]}
xm, ym = G.axes(svg, 50, 12, 298, 236, (x0, x1, "log"), (y0, y1), "number / (D − 2)", "Δ × √(D − 2)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
walk = {}
for r in rows("solver/inner_conv/data/limit_walk_points.csv"): walk.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
P = LN.L.spline(LN.L.curve()); F = [(a, float(P(a))) for a in (0.025 * (1.1 / 0.025) ** (i / 120) for i in range(121))]; line(svg, [(xm(a), ym(b)) for a, b in F if x0 <= a <= x1 and y0 <= b <= y1], INK, 2.8)
for i, (k, end) in enumerate(SHOW.items()):
    xs = [x0 * (end / x0) ** (j / 60) for j in range(61)]; L = [(k / (d - 2), v * math.sqrt(d - 2)) for d, v in LN.periods(k, [k / a + 2 for a in xs]).items()]; line(svg, [(xm(a), ym(b)) for a, b in sorted(L) if y0 <= b <= y1], LCOL[k], 1.1)
    p = [(xm(k / (d - 2)), ym(v * math.sqrt(d - 2))) for d, v in sorted((sol if k < 12 else walk)[k]) if x0 <= k / (d - 2) <= end + 0.02 and y0 <= v * math.sqrt(d - 2) <= y1]; dots(svg, p, LCOL[k], 2.6, 9)
    yy = 24 + 14 * i; svg.line(205, yy, 223, yy, LCOL[k], 1.1); dot(svg, 214, yy, LCOL[k], 2.6); svg.text(229, yy + 4, f"solution {k}", 11, INK)
yy = 24 + 14 * 6; svg.line(205, yy, 223, yy, INK, 2.8); svg.text(229, yy + 4, "limit, high numbers", 11, INK)
(out / "law.svg").write_text(svg.finish(12 + 236 + 42), encoding="utf-8")

# 4: the derived function
series = rows("solver/inner_conv/data/large_d_series.csv"); who = sorted({int(r["solution"]) for r in series}); test = {}; fitted = {(r["solution"], r["D"]) for r in rows("hp/data/solutions_all_D.csv") if r["method"] == "fit"}
for r in rows("solver/inner_conv/data/large_d_period_test.csv"):
    if (r["solution"], r["D"]) not in fitted: test.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["solved"]), float(r["off"])))
svg = G.Svg(360, surface="#ffffff"); span = (3, 21, "log"); X = 58; W = 290; tick = lambda v: f"{v:g}"
xm, ym = G.axes(svg, X, 12, W, 170, span, (1.4, 12, "log"), "dimension D", "echoing period Δ", xfmt=tick, yfmt=tick); bottom = {}
for k in who:
    P = LP.Period(k, series); p = []
    for i in range(140):
        d = 3.02 * (21 / 3.02) ** (i / 139); v, sp = P(d)
        if float(sp) < 0.01 and 1.4 <= float(v) <= 12: p.append((xm(d), ym(float(v))))
    line(svg, p, COL[k], 1.6); q = [(xm(d), ym(v)) for d, v, _ in sorted(test[k]) if d <= 21 and v <= 12]; dots(svg, q, COL[k], 2.4, 9); svg.text(p[0][0] + 7, p[0][1] + 5, str(k), 11.5, COL[k]) if k in (5, 7) else svg.text(q[0][0] + (8 if k == 1 else -6), q[0][1] + (14 if k == 1 else -4), str(k), 11.5, COL[k], anchor="end" if k != 1 else "start")
xm, ym = G.axes(svg, X, 236, W, 130, span, (-26, 0), "dimension D", "relative difference", xfmt=tick, yfmt=lambda v: "1" if v == 0 else "10" + f"{v:g}".translate(sup))
for k in reversed(who): dots(svg, [(xm(d), ym(math.log10(o))) for d, _, o in sorted(test[k]) if d <= 21 and o > 1e-26], COL[k], 2.2, 4)
(out / "derived.svg").write_text(svg.finish(236 + 130 + 42), encoding="utf-8")

# 5: the growing rates
svg = G.Svg(360, surface="#ffffff"); m = {}
for r in rows("solver/inner_conv/data/mode_field.csv"):
    a, b = float(r["rate_re"]), float(r["rate_im"])
    if r["role"] == "spherical" and a > 1e-3 and abs(complex(a, b) - 1) > 1e-3 and b > -1e-5: m.setdefault(int(r["solution"]), []).append((a, b))
xm, ym = G.axes(svg, 50, 12, 298, 230, (1.6, 7.6), (-0.6, 11.5), "growth rate Re λ", "frequency Im λ", xfmt=tick, yfmt=tick)
for k in m:  # the turning is fixed up to twice omega: each pair is drawn on the branch that goes on from the pair before
    p, w = [(2.0, 0.0)], inf[k][1]
    for a, b in sorted(m[k])[1:]: p.append((a, min((b, 2 * w - b), key=lambda q: abs(q - p[-1][1] - 1.05))))
    m[k] = p
for k in sorted(m, reverse=True):
    p = m[k]; line(svg, [(xm(a), ym(b)) for a, b in p], COL[k], 1)
    for a, b in p: dot(svg, xm(a), ym(b), COL[k], 3)
svg.text(xm(2) + 9, ym(0) + 4, "rate 2, in every solution", 11, INK)
for k in range(2, 12): a, b = m[k][-1]; svg.text(xm(a) + 7, ym(b) + 9, str(k), 11.5, COL[k])
(out / "modes.svg").write_text(svg.finish(12 + 230 + 42), encoding="utf-8")

# 6: the wave along the inner horizon
svg = G.Svg(360, surface="#ffffff"); w = {}
for r in rows("solver/cauchy/data/cauchy_horizon.csv"): w[int(r["solution"]), round(float(r["D"]), 6)] = (float(r["Delta"]), math.sqrt(float(r["two_p2"])))
xm, ym = G.axes(svg, 58, 12, 290, 220, (1.5, 16, "log"), (-5.2, -0.5), "echoing period Δ", "size of the wave", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "10" + f"{v:g}".translate(sup))
law = [(d, math.log10(0.437 * math.exp(-2 * math.pi ** 2 / d))) for d in (2.5 + 0.1 * i for i in range(126))]; line(svg, [(xm(d), ym(v)) for d, v in law], INK, 1.6)
for k in range(11, 0, -1): dots(svg, [(xm(d), ym(math.log10(a))) for (s, _), (d, a) in sorted(w.items()) if s == k], COL[k], 2.7, 0)
svg.text(xm(6.6), ym(-1.95), "0.437 exp(−2π²/Δ)", 11.5, INK); svg.text(xm(3.6), ym(-3.6), "solution 1 below four dimensions", 11, COL[1])
(out / "horizon.svg").write_text(svg.finish(12 + 220 + 42), encoding="utf-8")
svg = G.Svg(360, surface="#ffffff"); q = math.sqrt(0.5); half = 5.9; X, W = 60, 288
for i, (k, D, M, name) in enumerate((("1", "4", "192", "Choptuik's solution"), ("2", "4.13125", "64", "second solution"), ("3", "4", "96", "third solution"))):
    r = sorted((int(x["k"]), float(x["m"]), float(x["Delta"])) for x in csv.DictReader((ROOT / "solver/cauchy/data/cone_data.csv").open(encoding="utf-8")) if (x["solution"], x["D"], x["M"]) == (k, D, M)); n = len(r); m = [v for _, v, _ in r]; w = m + [-v for v in m]; T = r[0][2]
    up = next(j for j in range(2 * n) if w[j - 1] <= 0 < w[j]); at = up - w[up] / (w[up] - w[up - 1]); y = 26 + 136 * i  # the echo is centered where the wave rises through zero
    xm, ym = G.axes(svg, X, y, W, 70, (-half, half), (-0.8, 0.8), "−ln r along the light cone", "wave", xfmt=lambda v: f"{v:g}".replace("-", "−"), yfmt=lambda v: f"{v:g}".replace("-", "−"))
    for s in (q, -q): svg.add(f'<line x1="{X}" x2="{X + W}" y1="{ym(s):.1f}" y2="{ym(s):.1f}" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 3"/>')
    p = [((j - at) * T / (2 * n), w[j % (2 * n)]) for j in range(-2 * n, 4 * n)]; ends = [b[1] + (s * T / 2 - b[0]) * (c[1] - b[1]) / (c[0] - b[0]) for s in (-1, 1) for b, c in zip(p, p[1:]) if b[0] <= s * T / 2 < c[0]]
    line(svg, [(xm(a), ym(v)) for a, v in [(-T / 2, ends[0])] + [z for z in p if abs(z[0]) < T / 2] + [(T / 2, ends[1])]], COL[int(k)], 1.8); svg.text(X, y - 7, f"{name}, D = {float(D):.3g}", 11, COL[int(k)])
(out / "waves.svg").write_text(svg.finish(26 + 136 * 2 + 70 + 42), encoding="utf-8")
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")), {k: len(v) for k, v in sol.items()})
