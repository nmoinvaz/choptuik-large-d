#!/usr/bin/env python3
"""The ten figures of the paper, as SVG at column width (360 px print at 3.4 in) or page width (742 px at 7 in). Colors: one per solution, hp/solution_colors.py.
  family.svg    the echoing period of solutions 1 to 11 against D - 2, and at D = infinity             hp/data/solutions_all_D.csv, ladder_law_solutions.csv
  infinity.svg  every solution solved at D = infinity: its period, and the step of omega^2           ladder_law_solutions.csv, ladder_inf_high.csv
  select.svg    the center series for the right period and two wrong ones; the phase of the smoothness condition over omega and A   center_coefs.csv, miss_map.csv
  six.svg       the field on the light cone over one period, solutions 1 to 6 at D = 4                    solver/newmath/cone_waves.csv
  four.svg      the growing rates of solutions 1 to 6 at D = 4, with the forecast for solution 6          solver/newmath/growth_flow.csv, growth_flow_forecast.csv
  waves.svg     the wave on the light cone over one period, solutions 1 to 6 at D = 4                     solver/newmath/cone_waves.csv
  law.svg       period times sqrt(D - 2) against k/(D - 2), and the scaling law               solutions_all_D.csv, limit_walk_points.csv, limit_curve.csv
  derived.svg   the period derived at D = infinity against the solved one, and the difference        large_d_series.csv (through large_d_period.py), large_d_period_test.csv
  modes.svg     the real part of the growing rates of solutions 1 to 11 at D = infinity              mode_field.csv
  rates.svg     the three growing rates of solution 2 against D - 2                                  chain_finite_rates.csv, chain_finite_modes_new.csv, mode_finite.csv,
                                                                                                     rt_modes.csv, growth_low_d.csv, mode_tones_finite_table.csv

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
xm, ym = G.axes(svg, X, Y, W, H, (0.95, 1100, "log"), (0.9, 25, "log"), "D − 2", "echoing period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
svg.line(xm(2), Y, xm(2), Y + H, G.INK_SOFT, 0.8); svg.text(xm(2) + 5, Y + H - 8, "four dimensions", 11, G.INK_SOFT)
for k in sorted(sol, reverse=True):
    p = [(xm(d - 2), ym(v)) for d, v in sol[k] if d <= 1002]; line(svg, p, COL[k], 1.2); dots(svg, p, COL[k])
for k in sol: dot(svg, X + W + 26, ym(inf[k][0]), COL[k], 3)
svg.text(X + W + 26, Y + H + 16, "∞", 13, INK, anchor="middle")
for i, k in enumerate(sol): y = Y + H - 6 - (10 - i) * 13; svg.line(X + W + 31, ym(inf[k][0]), X + W + 52, y, G.GRID, 0.8); svg.text(X + W + 70, y + 4, str(k), 11.5, COL[k], anchor="end", tabular=True); svg.text(X + W + 82, y + 4, f"{inf[k][0]:.4f}", 11.5, COL[k], tabular=True)
y = Y + H - 6 - 10 * 13 - 14; svg.text(X + W + 70, y, "k", 11.5, INK, anchor="end"); svg.text(X + W + 82, y, "Δ(∞)", 11.5, INK)
for k in sol:
    d, v = sol[k][0]
    if 3 < k < 9: svg.text(xm(d - 2) + (-12 if k == 4 else 3), ym(v) - (-2 if k == 4 else 7), str(k), 11.5, COL[k])
svg.text(xm(16.5), ym(sol[10][0][1]) - 9, "9 to 11", 11.5, COL[10])
for k, d in ((1, 3.3), (2, 3.15), (3, 3.15)): v = min(sol[k], key=lambda t: abs(t[0] - d))[1]; svg.text(xm(d - 2), ym(v) - 8, str(k), 11.5, COL[k], anchor="middle")
(out / "family.svg").write_text(svg.finish(Y + H + 42), encoding="utf-8")

# 2: D = infinity
svg = G.Svg(360, surface="#ffffff"); X, W = 50, 298; ks = sorted(inf)
xm, ym = G.axes(svg, X, 12, W, 150, (0, 130), (0.2, 1.8), "number k of the solution", "echoing period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
dots(svg, [(xm(k), ym(inf[k][0])) for k in ks], G.SERIES[0], 2.6, 0)
svg.text(xm(1) + 9, ym(inf[1][0]) + 4, "k = 1, Choptuik's solution", 11, INK); svg.text(X + W - 2, ym(inf[ks[-1]][0]) - 10, f"k = {ks[-1]}", 11, INK, anchor="end")
xm, ym = G.axes(svg, X, 216, W, 110, (0, 130), (1.5, 3.5), "number k of the solution", "step of ω² per solution", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
line(svg, [(X, ym(1.89506)), (X + W, ym(1.89506))], INK, 1.2, ' stroke-dasharray="4 3"'); svg.text(X + W - 4, ym(1.89506) + 14, "calculated limit 1.895", 11, INK, anchor="end")
dots(svg, [(xm((a + b) / 2), ym((inf[b][1] ** 2 - inf[a][1] ** 2) / (b - a))) for a, b in zip(ks, ks[1:])], G.SERIES[0], 2.6, 0)
(out / "infinity.svg").write_text(svg.finish(216 + 110 + 42), encoding="utf-8")

# 3: the law
argv = sys.argv; sys.argv = ["limit_next.py"]; sys.path.insert(0, str(IC)); import limit_next as LN; import large_d_period as LP; sys.argv = argv
svg = G.Svg(360, surface="#ffffff"); x0, x1, y0, y1 = 0.018, 1.2, 10, 40; SHOW = {3: 0.8, 5: 0.8, 11: 0.8, 15: 0.3, 30: 0.3, 50: 0.3}; LCOL = {3: COL[3], 5: COL[5], 11: COL[11], 15: G.SERIES[1], 30: G.SERIES[8], 50: G.SERIES[9]}
xm, ym = G.axes(svg, 50, 12, 298, 236, (x0, x1, "log"), (y0, y1), "k/(D − 2)", "Δ × √(D − 2)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
walk = {}
for r in rows("solver/inner_conv/data/limit_walk_points.csv"): walk.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
P = LN.L.spline(LN.L.curve()); F = [(a, float(P(a))) for a in (0.025 * (1.1 / 0.025) ** (i / 120) for i in range(121))]; line(svg, [(xm(a), ym(b)) for a, b in F if x0 <= a <= x1 and y0 <= b <= y1], INK, 2.8)
for i, (k, end) in enumerate(SHOW.items()):
    xs = [x0 * (end / x0) ** (j / 60) for j in range(61)]; L = [(k / (d - 2), v * math.sqrt(d - 2)) for d, v in LN.periods(k, [k / a + 2 for a in xs]).items()]; line(svg, [(xm(a), ym(b)) for a, b in sorted(L) if y0 <= b <= y1], LCOL[k], 1.1)
    p = [(xm(k / (d - 2)), ym(v * math.sqrt(d - 2))) for d, v in sorted((sol if k < 12 else walk)[k]) if x0 <= k / (d - 2) <= end + 0.02 and y0 <= v * math.sqrt(d - 2) <= y1]; dots(svg, p, LCOL[k], 2.6, 9)
    yy = 24 + 14 * i; svg.line(205, yy, 223, yy, LCOL[k], 1.1); dot(svg, 214, yy, LCOL[k], 2.6); svg.text(229, yy + 4, f"solution {k}", 11, INK)
yy = 24 + 14 * 6; svg.line(205, yy, 223, yy, INK, 2.8); svg.text(229, yy + 4, "leading order, F", 11, INK)
low = min(F, key=lambda q: q[1]); svg.add(f'<circle cx="{xm(low[0]):.1f}" cy="{ym(low[1]):.1f}" r="4.5" fill="none" stroke="{INK}" stroke-width="1.4"/>'); svg.text(xm(low[0]), ym(low[1]) - 10, "minimum", 11, INK, anchor="middle"); svg.text(54, 244, "large D", 11, G.INK_SOFT); svg.text(344, 244, "low D", 11, G.INK_SOFT, anchor="end")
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
    line(svg, p, COL[k], 1.6); q = [(xm(d), ym(v)) for d, v, _ in sorted(test[k]) if d <= 21 and v <= 12]; dots(svg, q, COL[k], 2.4, 9); svg.text(p[0][0] + (12 if k == 5 else 7), p[0][1] + (3 if k == 5 else 5), str(k), 11.5, COL[k]) if k in (5, 7) else svg.text(q[0][0] + (8 if k == 1 else -6), q[0][1] + (14 if k == 1 else -4), str(k), 11.5, COL[k], anchor="end" if k != 1 else "start")
xm, ym = G.axes(svg, X, 236, W, 130, span, (-26, 0), "dimension D", "relative difference", xfmt=tick, yfmt=lambda v: "1" if v == 0 else "10" + f"{v:g}".translate(sup))
for k in reversed(who): dots(svg, [(xm(d), ym(math.log10(o))) for d, _, o in sorted(test[k]) if d <= 21 and o > 1e-26], COL[k], 2.2, 4)
(out / "derived.svg").write_text(svg.finish(236 + 130 + 42), encoding="utf-8")

# 5: the growing rates, one row for each solution
svg = G.Svg(360, surface="#ffffff"); m = {}
for r in rows("solver/inner_conv/data/mode_field.csv"):
    a, b = float(r["rate_re"]), abs(float(r["rate_im"])); of = m.setdefault(int(r["solution"]), [])
    if r["role"] == "spherical" and a > 1e-3 and abs(complex(a, b) - 1) > 1e-3 and all(abs(a - v) > 1e-3 for v, _ in of): of.append((a, b))
xm, ym = G.axes(svg, 34, 12, 314, 188, (1.3, 7.5), (0.3, 11.7), "Re λ (growth rate)", "number k of the solution", xfmt=tick, yfmt=lambda v: "")
for k in range(1, 12):
    svg.text(xm(1.3) + 22, ym(k) + 4, str(k), 11, COL[k], anchor="end", tabular=True)
    for a, b in m[k]:
        if b < 1e-6: dot(svg, xm(a), ym(k), COL[k], 3.4)
        else: svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(k):.1f}" r="3.4" fill="#ffffff" stroke="{COL[k]}" stroke-width="1.5"/>')
    svg.text(xm(max(a for a, _ in m[k])) + 9, ym(k) + 4, str(sum(1 if b < 1e-6 else 2 for _, b in m[k])), 11, INK, tabular=True)
(out / "modes.svg").write_text(svg.finish(12 + 188 + 42), encoding="utf-8")

# 7: the three growing rates of solution 2
got = set(); put = lambda d, a, b: got.add((round(float(d), 2), round(float(a), 4), round(abs(float(b)), 4)))
for r in rows("solver/newmath/chain_finite_rates.csv"):
    if r["solution"] == "2" and r["keep"] == "1" and r["D"] != "inf": put(r["D"], r["Re"], r["Im"])
for r in rows("solver/inner_conv/data/mode_finite.csv") + rows("solver/newmath/chain_finite_modes_new.csv"):
    if r["solution"] == "2" and r["role"] == "growing" and r["D"] != "inf": put(r["D"], r["rate_re"], r["rate_im"])
for r in rows("solver/rt/data/rt_modes.csv"):
    if r["solution"] == "2" and r["kind"] == "physical" and float(r["D"]) > 4: put(r["D"], r["lambda"], 0)
for r in rows("solver/newmath/growth_low_d.csv"):
    if r["solution"] == "2" and r["grid"] == "c" and int(r["rank"]) <= 3 and float(r["D"]) != 6: put(r["D"], r["rate"], 0)
alone = sorted((float(r["D"]), math.sqrt(float(r["sq_stack"]))) for r in rows("solver/newmath/mode_tones_finite_table.csv") if r["solution"] == "2"); split = 19.229
svg = G.Svg(360, surface="#ffffff"); X, W = 50, 298; ring = lambda x, y: svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#ffffff" stroke="{COL[2]}" stroke-width="1.5"/>')
xm, ym = G.axes(svg, X, 12, W, 114, (1.2, 1800, "log"), (0.9, 3.5), "D − 2", "Re λ", xfmt=tick, yfmt=tick); svg.line(xm(split - 2), 12, xm(split - 2), 126, G.INK_SOFT, 0.9); svg.text(xm(split - 2) + 5, 22, f"D = {split:.2f}", 11, G.INK_SOFT)
for d, a, b in sorted(got): dot(svg, xm(d - 2), ym(a), COL[2], 3.2) if b == 0 else ring(xm(d - 2), ym(a))
dot(svg, 232, 103, COL[2], 3.2); svg.text(241, 107, "real rate", 11, INK); ring(232, 117); svg.text(241, 121, "complex pair", 11, INK)
xm, ym = G.axes(svg, X, 178, W, 86, (1.2, 1800, "log"), (0, 1.4), "D − 2", "Im λ", xfmt=tick, yfmt=tick); svg.line(xm(split - 2), 178, xm(split - 2), 264, G.INK_SOFT, 0.9)
line(svg, [(xm(d - 2), ym(v)) for d, v in alone if d - 2 <= 1800], G.INK_SOFT, 1.4, ' stroke-dasharray="5 3"')
for d, a, b in sorted(got):
    if b > 0: ring(xm(d - 2), ym(b))
svg.line(226, 238, 244, 238, G.INK_SOFT, 1.4); svg.parts[-1] = svg.parts[-1].replace("/>", ' stroke-dasharray="5 3"/>'); svg.text(249, 242, "no backreaction", 11, INK); ring(235, 252); svg.text(249, 256, "solution 2", 11, INK)
(out / "rates.svg").write_text(svg.finish(178 + 86 + 42), encoding="utf-8")

# 8: what selects the solutions
size = {}
for r in rows("solver/inner_conv/data/center_coefs.csv"): size[r["case"], int(r["power"])] = max(size.get((r["case"], int(r["power"])), 0), float(r["size"]))
svg = G.Svg(360, surface="#ffffff"); X, W = 58, 290
xm, ym = G.axes(svg, X, 12, W, 108, (0, 41), (-8, 14), "power of u", "size of the term", xfmt=tick, yfmt=lambda v: p10(10 ** v))
for case, c, shape, name in (("solved", COL[1], "circle", "period of solution 1"), ("1e-6", G.SERIES[1], "square", "longer by 10⁻⁶"), ("1e-3", G.SERIES[5], "triangle", "longer by 10⁻³")):
    p = [(xm(j), ym(math.log10(size[case, j]))) for j in range(0, 41, 2) if size.get((case, j), 0) > 0 and math.log10(size[case, j]) <= 14]; line(svg, p, c, 1.3); i = ("solved", "1e-6", "1e-3").index(case)
    for x, y in p + [(230, 42 + 13 * i)]:
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.5" fill="{c}"/>' if shape == "circle" else f'<rect x="{x - 2.3:.1f}" y="{y - 2.3:.1f}" width="4.6" height="4.6" fill="{c}"/>' if shape == "square" else f'<polygon points="{x:.1f},{y - 3:.1f} {x + 3:.1f},{y + 2.4:.1f} {x - 3:.1f},{y + 2.4:.1f}" fill="{c}"/>')
    svg.text(238, 46 + 13 * i, name, 11, INK)
grid = {(float(r["ln_size"]), float(r["number"])): (float(r["omega"]), float(r["A"]), complex(float(r["g_re"]), float(r["g_im"]))) for r in rows("solver/inner_conv/data/miss_map.csv")}
ys, xs = (sorted({k[i] for k in grid}) for i in (0, 1)); N = 3; six = [G.SERIES[0], G.SERIES[6], G.SERIES[4], G.SERIES[1], G.SERIES[3], G.SERIES[2]]
xm, ym = G.axes(svg, X, 172, W, 178, (2.7, 5.6), (1.6, 5.8), "frequency ω", "amplitude A", xfmt=tick, yfmt=tick)


def at(i, j):
    """omega, A and the unit phase at the fractional place (i, j) of the grid, bilinear"""
    a, b = min(int(i), len(ys) - 2), min(int(j), len(xs) - 2); u, v = i - a, j - b; c = [(grid[ys[a + p], xs[b + q]], (u if p else 1 - u) * (v if q else 1 - v)) for p in (0, 1) for q in (0, 1)]
    return sum(g[0] * w for g, w in c), sum(g[1] * w for g, w in c), sum(g[2] / abs(g[2]) * w for g, w in c)


for a in range(N * (len(ys) - 1)):                       # strips between neighboring rows, cut where the color changes
    run = None
    for b in range(N * (len(xs) - 1) + 1):
        c = int((math.atan2((z := at((a + 0.5) / N, min(b + 0.5, N * (len(xs) - 1)) / N)[2]).imag, z.real) / 2 / math.pi % 1) * 6) if b < N * (len(xs) - 1) else None
        if run is None: run = (c, b)
        elif c != run[0]:
            cut = list(range(run[1], b, 9)) + [b]; edge = [at(a / N, s / N) for s in cut] + [at((a + 1) / N, s / N) for s in reversed(cut)]
            svg.add(f'<polygon fill="{six[run[0]]}" stroke="{six[run[0]]}" stroke-width="0.6" points="' + " ".join(f"{xm(w):.1f},{ym(v):.1f}" for w, v, _ in edge) + '"/>'); run = (c, b)
for r in rows("solver/inner_conv/data/ladder_law_solutions.csv"):
    k = int(r["solution"])
    if k <= 5: x, y = xm(float(r["omega"])), ym(float(r["A"])); svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="#ffffff" stroke="{INK}" stroke-width="1.4"/>'); svg.add(f'<circle cx="{x + 13:.1f}" cy="{y + 9:.1f}" r="7" fill="#ffffff" fill-opacity="0.85"/>'); svg.text(x + 13, y + 13, str(k), 11.5, INK, anchor="middle", weight="bold")
(out / "select.svg").write_text(svg.finish(172 + 178 + 42), encoding="utf-8")

# 6: the wave on the light cone, solutions 1 to 6 at D = 4, one period each, their rising flanks on top of each other
svg = G.Svg(360, surface="#ffffff"); q = math.sqrt(0.5); X, W = 54, 294; wave = {}
for r in csv.DictReader((ROOT / "solver/newmath/cone_waves.csv").open(encoding="utf-8")):
    if r["source"] == "flow": wave.setdefault(int(r["solution"]), (float(r["half_period"]), []))[1].append((float(r["s"]), float(r["rate"])))
xm, ym = G.axes(svg, X, 14, W, 190, (-12, 12), (-0.85, 0.85), "−ln r along the light cone", "dϕ/d ln r", xfmt=lambda v: f"{v:g}".replace("-", "−"), yfmt=lambda v: f"{v:g}".replace("-", "−"))
for s in (q, -q): svg.add(f'<line x1="{X}" x2="{X + W}" y1="{ym(s):.1f}" y2="{ym(s):.1f}" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 3"/>')
for k in sorted(wave, reverse=True):
    h, p = wave[k]; p = [(a - h, -v) for a, v in p] + p + [(h, 0.0)]; line(svg, [(xm(a), ym(v)) for a, v in p], COL[k], 1.9); svg.text(xm(h) + 4, ym(0) - 5, str(k), 11.5, COL[k], weight=600)
(out / "waves.svg").write_text(svg.finish(14 + 190 + 42), encoding="utf-8")

# the field itself over one period, one above the other on one scale
svg = G.Svg(360, surface="#ffffff"); nice, G.nice_ticks = G.nice_ticks, lambda lo, hi, *a, **k: [0, 5, 10, 15, 20] if hi > 20 and lo < 0 else []; xm, ym = G.axes(svg, 34, 12, 314, 300, (-0.6, 23.4), (-35, 3.4), "−ln r along the light cone", "field ϕ, each solution shifted", xfmt=lambda v: f"{v:g}", yfmt=lambda v: ""); G.nice_ticks = nice
for k in sorted(wave):
    h, p = wave[k]; p = p + [(a + h, -v) for a, v in p] + [(2 * h, p[0][1])]; f, F = 0.0, [(0.0, 0.0)]
    for (a, u), (b, v) in zip(p, p[1:]): f += (u + v) / 2 * (b - a); F.append((b, f))
    top = max(v for _, v in F); y0 = -[0.6, 5.0, 10.3, 16.6, 23.8, 31.6][k - 1] + 0.4; line(svg, [(xm(a), ym(y0 + v - top / 2)) for a, v in F], COL[k], 2)
    svg.add(f'<circle cx="{xm(2 * h):.1f}" cy="{ym(y0 + F[-1][1] - top / 2):.1f}" r="3" fill="{COL[k]}"/>'); svg.text(xm(h) if k > 1 else 36, ym(y0 + top / 2) - 7, f"solution {k}, period {2 * h:.2f}", 11, COL[k], anchor="middle" if k > 1 else "start")
(out / "six.svg").write_text(svg.finish(12 + 300 + 42), encoding="utf-8")

# the growing modes at D = 4
svg = G.Svg(360, surface="#ffffff"); nice, G.nice_ticks = G.nice_ticks, lambda lo, hi, *a, **k: [1, 2, 3, 4, 5, 6] if hi > 6 else [0, 1, 2, 3]; xm, ym = G.axes(svg, X, 12, W, 200, (0.5, 6.6), (0, 3.95), "number k of the solution", "growth rate λ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}"); G.nice_ticks = nice
for r in rows("solver/newmath/growth_flow_forecast.csv"):
    if r["solution"] == "6" and float(r["D"]) == 4: svg.line(xm(6) - 13, ym(float(r["forecast"])), xm(6) + 13, ym(float(r["forecast"])), INK, 1.2)
MO = {}
for r in rows("solver/newmath/growth_flow.csv"):
    if float(r["D"]) == 4 and int(r["rank"]) < 2 * int(r["solution"]): MO.setdefault(int(r["solution"]), {})[int(r["rank"])] = float(r["rate"])
for k in range(1, 7):
    for v in MO[k].values(): svg.add(f'<circle cx="{xm(k):.1f}" cy="{ym(v):.1f}" r="4" fill="{COL[k]}" stroke="#ffffff" stroke-width="0.8"/>')
    svg.text(xm(k), ym(3.66), str(len(MO[k])), 13, INK, anchor="middle", weight=600)
(out / "four.svg").write_text(svg.finish(12 + 200 + 42), encoding="utf-8")
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")), {k: len(v) for k, v in sol.items()})
