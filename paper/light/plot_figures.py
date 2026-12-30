#!/usr/bin/env python3
"""The four figures of the paper, as SVG at column width (360 px print at 3.4 in). Colors: one per kind of disturbance, and one per solution (hp/solution_colors.py).
  rates.svg   growth rate of the scalar type with 2 to 8 lobes on Choptuik's solution against D      solver/newmath/scalar_waves_rates.csv
  rings.svg   turns of the rings of light of solutions 1 to 3 against D                              ring_map_branches.csv
  ends.svg    the D at which each kind of disturbance starts to grow, against its lobes              scalar_waves_cross.csv, vector_waves_ends.csv, ring_map_growth.csv, ring_map_merger.csv
  turns.svg   turns of light in collapses that just miss a black hole                                ring_threshold_angles_*.csv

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
out = Path(tempfile.mkdtemp()) if CHECK else Path(args[0]) if args else HERE; NEW = "solver/newmath/"
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
COL = ramp(list(range(1, 12))); INK = G.INK; ROUND, SPIN, TEST = G.SERIES[1], G.SERIES[2], G.SERIES[0]; X, W = 54, 294; tick = lambda v: f"{v:g}".replace("-", "−")
line = lambda s, p, c, w=1.6, dash="": s.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in p) + '"/>')
def dots(s, p, c, r=2.8, hollow=False):
    for x, y in p: s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{"#ffffff" if hollow else c}" stroke="{c if hollow else "#ffffff"}" stroke-width="{1.3 if hollow else 0.6}"/>')


R = {}
for r in rows(NEW + "scalar_waves_rates.csv"):
    if r["physical"] in ("1", "True"):
        k = int(r["l"]), float(r["D"]); R[k] = max(R.get(k, -9), float(r["re"]))
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 210, (3.38, 4.04), (-0.5, 0.6), "dimension D", "growth rate per unit of −ln(−t)", xfmt=tick, yfmt=tick)
s.line(X, ym(0), X + W, ym(0), INK, 1); s.text(X + 6, ym(-0.42), "dies out below the line", 11, G.INK_SOFT)
for l, dash in ((2, ""), (3, ""), (4, ""), (6, ""), (8, "")):
    p = sorted((d, v) for (k, d), v in R.items() if k == l and d <= 4 and v >= -0.5); q = [(xm(d), ym(v)) for d, v in p]; c = ROUND if l == 2 else G.INK_SOFT; line(s, q, c, 1.8 if l == 2 else 1.1); dots(s, q, c, 3 if l == 2 else 2.2)
    x, y = q[1] if l == 2 else q[-1]; s.text(x + (6 if l == 2 else 4), y + (-7 if l == 2 else 3), "2 lobes" if l == 2 else str(l), 11, c)
(out / "rates.svg").write_text(s.finish(12 + 210 + 42), encoding="utf-8")

B = {}
for r in rows(NEW + "ring_map_branches.csv"): B.setdefault((int(r["solution"]), r["pair"]), {}).setdefault(r["ray"], []).append((float(r["D"]), float(r["turns"])))
G.nice_log_ticks = lambda lo, hi: [v for v in (1, 2, 3, 4, 5) if lo <= v <= hi]
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 220, (3.02, 4.04), (0.9, 6.2, "log"), "dimension D", "turns around the center in half an echo", xfmt=tick, yfmt=tick)
for (k, pair), v in sorted(B.items()):
    for ray, p in v.items(): q = [(xm(d), ym(t)) for d, t in sorted(p) if t <= 6.2]; line(s, q, COL[k], 1.4); dots(s, q, COL[k], 2.3, ray == "more turns")
s.line(xm(4), 12, xm(4), 232, G.INK_SOFT, 0.8); s.text(xm(4) - 4, 24, "D = 4", 11, G.INK_SOFT, anchor="end")
for t, d, v, k in (("Choptuik's solution", 3.47, 0.965, 1), ("second", 3.755, 1.5, 2), ("third", 3.885, 2.0, 3)): s.text(xm(d) + 4, ym(v) + 4, t, 11, COL[k])
(out / "rings.svg").write_text(s.finish(12 + 220 + 42), encoding="utf-8")

E = {"round": {}, "spin": {}, "test": {}}
for r in rows(NEW + "scalar_waves_cross.csv"):
    z = r["D_zero_cubic"] or r["D_zero_quadratic"] or r["D_zero_linear"]
    if r["grid"] == "base" and r["set"] == "m1" and z: E["round"][int(r["l"])] = float(z)
for r in rows(NEW + "vector_waves_ends.csv"): E["spin" if r["type"] == "vector" else "test"][int(r["l"])] = float(r["D_end_linear"])
for r in rows(NEW + "ring_map_growth.csv"):
    if r["D_end_solved"]: E["test"][int(r["l"])] = float(r["D_end_solved"])
ring = next(float(r["D_meet"]) for r in rows(NEW + "ring_map_merger.csv") if r["solution"] == "1")
G.nice_log_ticks = lambda lo, hi: [v for v in (2, 4, 8, 16, 32, 64, 128) if lo <= v <= hi]
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 220, (1.7, 160, "log"), (3.4, 4.02), "number of lobes", "growth starts below this D", xfmt=tick, yfmt=lambda v: f"{v:.1f}")
s.add(f'<line x1="{X}" x2="{X + W}" y1="{ym(ring):.1f}" y2="{ym(ring):.1f}" stroke="{INK}" stroke-width="1.2" stroke-dasharray="4 3"/>'); s.text(X + W - 2, ym(ring) + 14, "rings of light below this line", 11, INK, anchor="end")
for k, c, t, l, dy in (("test", TEST, "test field", 40, -10), ("spin", SPIN, "", 0, 0), ("round", ROUND, "field and metric together", 2, 0)):
    q = [(xm(a), ym(b)) for a, b in sorted(E[k].items())]; line(s, q, c, 1.4); dots(s, q, c, 3)
    if k == "round": s.text(q[0][0] + 9, q[0][1] + 4, t, 11, c)
    if k == "test": s.text(xm(l), ym(E[k][32]) + dy, t, 11, c)
s.text(xm(2.05), ym(3.425), "rotation of the metric", 11, SPIN)
(out / "ends.svg").write_text(s.finish(12 + 220 + 42), encoding="utf-8")

A = lambda f: sorted((int(r["k"]), float(r["max_angle_over_pi"]) / 2) for r in rows(NEW + f"ring_threshold_angles_{f}.csv")); sup = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 210, (0.6, 9.4), (0, 3.6), "closeness to the threshold, one part in …", "turns of light", xfmt=lambda v: "10" + str(round(v)).translate(sup) if abs(v - round(v)) < 1e-9 and v > 0 else "", yfmt=tick)
for f, c, t, x, y, fine in (("gauss_1.4", ROUND, "D = 3.4", 3.6, 2.5, 5), ("gauss_2", TEST, "D = 4", 9.2, 1.04, 9), ("gauss_3", SPIN, "D = 5", 9.2, 0.5, 9)):
    p = A(f); q = [(xm(a), ym(b)) for a, b in p if a <= fine]; line(s, q, c, 1.6); dots(s, q, c, 3); dots(s, [(xm(a), ym(b)) for a, b in p if a > fine], c, 3, True); s.text(xm(x), ym(y), t, 11, c, anchor="end")
(out / "turns.svg").write_text(s.finish(12 + 210 + 42), encoding="utf-8")
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")), {k: len(v) for k, v in E.items()})
