#!/usr/bin/env python3
"""The six figures of the paper, as SVG at column width (360 px print at 3.4 in). Colors: one per type of perturbation, and one per solution (hp/solution_colors.py).
  rates.svg   growth rate of the scalar type with l = 2 to 8 on Choptuik's solution against D      solver/newmath/scalar_waves_rates.csv
  rings.svg   the two light rings of Choptuik's solution as paths, and where they merge              light_movie_pair_one.csv, ring_end_rings.csv
  pairs.svg   the D at which each pair of light rings of solutions 1 to 4 ends, against its whole number m      core_rings_ends.csv, ring_resonance_low_ends.csv
  origin.svg  the function V whose extrema are light rings, in steady collapse of a scalar field and of a fluid   core_rings_curve.csv, fluid_rings_curves.csv
  ends.svg    the D at which each type of perturbation starts to grow, against l                     scalar_waves_cross.csv, vector_waves_ends.csv, ring_map_growth.csv, ring_map_merger.csv
  turns.svg   turns of light rays in collapses just below the threshold                                ring_threshold_angles_*.csv

    python3 plot_figures.py [OUTDIR] [--check]     --check draws into a temporary folder and compares"""
import csv
import math
import re
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path[:0] = [str(HERE), str(ROOT / "hp")]
import data_graphs as G
import ends
from solution_colors import ramp

CHECK = "--check" in sys.argv; args = [a for a in sys.argv[1:] if not a.startswith("--")]
out = Path(tempfile.mkdtemp()) if CHECK else Path(args[0]) if args else HERE; NEW = "solver/newmath/"
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
COL = ramp([1, 2, 3]); INK = G.INK; ROUND, SPIN, TEST = G.SERIES[1], G.SERIES[2], G.SERIES[0]; X, W = 54, 294; tick = lambda v: f"{v:g}".replace("-", "−")
line = lambda s, p, c, w=1.6, dash="": s.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in p) + '"/>')
def dots(s, p, c, r=2.8, hollow=False):
    for x, y in p: s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{"#ffffff" if hollow else c}" stroke="{c if hollow else "#ffffff"}" stroke-width="{1.3 if hollow else 0.6}"/>')


R = {}
for r in rows(NEW + "scalar_waves_rates.csv"):
    if r["physical"] in ("1", "True"):
        k = int(r["l"]), float(r["D"]); R[k] = max(R.get(k, -9), float(r["re"]))
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 188, (3.38, 4.04), (-0.5, 0.6), "dimension D", "growth rate Re λ", xfmt=tick, yfmt=tick)
s.line(X, ym(0), X + W, ym(0), INK, 1); s.text(X + 6, ym(-0.42), "decays below the line", 11, G.INK_SOFT)
for l, dash in ((2, ""), (3, ""), (4, ""), (6, ""), (8, "")):
    p = sorted((d, v) for (k, d), v in R.items() if k == l and d <= 4 and v >= -0.5); q = [(xm(d), ym(v)) for d, v in p]; c = ROUND if l == 2 else G.INK_SOFT; line(s, q, c, 1.8 if l == 2 else 1.1); dots(s, q, c, 3 if l == 2 else 2.2)
    x, y = q[1] if l == 2 else q[-1]; s.text(x + (6 if l == 2 else 4), y + (-7 if l == 2 else 3), "ℓ = 2" if l == 2 else str(l), 11, c)
(out / "rates.svg").write_text(s.finish(12 + 188 + 42), encoding="utf-8")

def arrow(s, P, f, c, size=4.6):
    """an arrowhead on the path P at the fraction f of its length, pointing the way the ray moves"""
    L = [0.0]
    for a, b in zip(P, P[1:]): L.append(L[-1] + math.dist(a, b))
    i = next(k for k in range(1, len(P)) if L[k] >= f * L[-1]); (x0, y0), (x1, y1) = P[i - 1], P[i]; w = math.atan2(y1 - y0, x1 - x0); u = (f * L[-1] - L[i - 1]) / (L[i] - L[i - 1]); x, y = x0 + u * (x1 - x0), y0 + u * (y1 - y0)
    tri = [(x + size * math.cos(w), y + size * math.sin(w))] + [(x + size * math.cos(w + v), y + size * math.sin(w + v)) for v in (2.45, -2.45)]
    s.add(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in tri)}" fill="{c}"/>')


# the two light rings of Choptuik's solution as paths, the rays above their end, and where the two merge
STABLE, UNSTABLE = G.SERIES[0], G.SERIES[1]; path = {}
for r in rows(NEW + "light_movie_pair_one.csv"): path.setdefault((float(r["D"]), r["ring"]), []).append((float(r["x"]), 2 * math.pi * float(r["turns"])))
where = {}
for r in rows(NEW + "ring_end_rings.csv"):
    if r["x"] and r["kind"] in ("stable", "unstable") and r["gauge"] == "rt": where.setdefault(r["kind"], {})[round(float(r["D"]), 6)] = float(r["x"])
for ring, kind in (("inner", "stable"), ("outer", "unstable")): where[kind][3.3] = path[3.3, ring][0][0]
near = next(d for d, ring in path if 3.45 < d < 3.47)
s = G.Svg(760, surface="#ffffff"); plain = G.nice_ticks; side = 138
for q, (D, x0, word) in enumerate(((3.3, 44, "two light rings"), (near, 228, "almost one"), (3.5, 412, "the rays leave"))):
    G.nice_ticks = lambda *a, **k: [-1, 0, 1]
    xm, ym = G.axes(s, x0, 24, side, side, (-1.12, 1.12), (-1.12, 1.12), "ξ cos φ", "ξ sin φ", xfmt=tick, yfmt=tick)
    s.text(x0 + side / 2, 15, f"D = {D:.3g}: {word}", 11, INK, anchor="middle")
    R = xm(1) - xm(0); s.add(f'<circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="{R:.1f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 3"/><circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="1.8" fill="{INK}"/>')
    for ring, c, at in (("inner", STABLE, (0.97,) if q == 2 else (0.34, 0.84)), ("outer", UNSTABLE, (0.22, 0.70, 0.93) if q == 2 else (0.10, 0.60))):
        P = [(xm(x * math.cos(a)), ym(x * math.sin(a))) for x, a in path[D, ring]]; line(s, P, c, 1.6); s.add(f'<circle cx="{P[0][0]:.1f}" cy="{P[0][1]:.1f}" r="2.6" fill="{c}" stroke="#ffffff" stroke-width="0.6"/>')
        for f in at: arrow(s, P, f, c)
G.nice_ticks = lambda lo, hi, *a, **k: [3.3, 3.4] if lo > 3 else [0.2, 0.3, 0.4, 0.5]; xm, ym = G.axes(s, 606, 24, side, side, (3.28, 3.49), (0.2, 0.5), "dimension D", "ξ of the ring", xfmt=tick, yfmt=tick); G.nice_ticks = plain
for kind, c, tx, ty in (("stable", STABLE, 3.315, 0.222), ("unstable", UNSTABLE, 3.315, 0.463)):
    q = [(xm(d), ym(v)) for d, v in sorted(where[kind].items())]; line(s, q, c, 1.6); dots(s, q, c, 2.8); s.text(xm(tx), ym(ty), f"{kind} ring", 11, c)
s.text(675, 15, "the two rings merge", 11, INK, anchor="middle")
(out / "rings.svg").write_text(s.finish(24 + side + 42), encoding="utf-8")

# where every pair of rings of solutions 1 to 4 ends
FOUR = ramp([1, 2, 3, 4, 5]); pair = {(int(r["solution"]), int(r["pair"])): float(r["D"]) for r in rows(NEW + "core_rings_ends.csv")}
pair[1, 1] = next(float(r["D_end"]) for r in rows(NEW + "ring_resonance_low_ends.csv") if r["solution"] == "1" and r["end"] == "upper")
s = G.Svg(360, surface="#ffffff"); G.nice_ticks = lambda lo, hi, *a, **k: [0, 1, 2, 3] if lo < 0 else [3, 3.25, 3.5, 3.75, 4]
xm, ym = G.axes(s, X, 12, W, 170, (2.97, 4.06), (-0.55, 3.45), "D where the pair ends", "whole number m of the pair", xfmt=tick, yfmt=tick); G.nice_ticks = plain
s.line(xm(4), 12, xm(4), 182, INK, 1)
for k in (1, 2, 3, 4):
    q = [(xm(d), ym(m)) for (a, m), d in sorted(pair.items()) if a == k]; line(s, q, FOUR[k], 1); dots(s, q, FOUR[k], 4); s.text(q[0][0], q[0][1] + 17, str(k), 11, FOUR[k], anchor="middle")
(out / "pairs.svg").write_text(s.finish(12 + 170 + 42), encoding="utf-8")

# V in steady collapse: a scalar field (kappa 2) and a radiation fluid, D = 4
C = rows(NEW + "core_rings_curve.csv"); fluid = [(float(r["x"]), float(r["V"])) for r in rows(NEW + "fluid_rings_curves.csv") if abs(float(r["k"]) - 1 / 3) < 1e-5]
s = G.Svg(360, surface="#ffffff"); G.nice_log_ticks = lambda lo, hi: [v for v in ((1, 10, 100) if hi > 100 else (0.3, 1, 3)) if lo <= v <= hi]
both = lambda v: math.copysign(math.log10(1 + abs(v) / 1e-6), v); G.nice_ticks = lambda *a, **k: [both(v) for v in (-1e-1, -1e-3, 0, 1e-3, 1e-1)]; name = dict(zip(G.nice_ticks(), ("−10⁻¹", "−10⁻³", "0", "10⁻³", "10⁻¹")))
xm, ym = G.axes(s, X + 14, 24, W - 14, 120, (0.25, float([r for r in C if r["kind"] == "curve"][-1]["x"]), "log"), (both(-3), both(3)), "r / T", "V / V∞ − 1", xfmt=tick, yfmt=lambda v: name.get(v, "")); G.nice_ticks = plain; s.text(X, 16, "scalar field, κ = 2", 11, INK)
up = lambda r: float(r["V"]) / float(r["far"]) - 1; s.line(X + 14, ym(0), X + W, ym(0), G.INK_SOFT, 1); line(s, [(xm(float(r["x"])), ym(both(up(r)))) for r in C if r["kind"] == "curve" and up(r) < 3], INK, 1.6)
for r in C:
    if r["kind"] != "curve": dots(s, [(xm(float(r["x"])), ym(both(up(r))))], STABLE if r["kind"] == "stable" else UNSTABLE, 4)
s.add(f'<circle cx="{X + 168}" cy="12" r="4" fill="{STABLE}"/><circle cx="{X + 226}" cy="12" r="4" fill="{UNSTABLE}"/>'); s.text(X + 176, 16, "stable", 11, INK); s.text(X + 234, 16, "unstable ring", 11, INK)
Y2 = 24 + 120 + 62; xm, ym = G.axes(s, X, Y2, W, 120, (0.25, 4.2, "log"), (0, 14), "r / (−t)", "V", xfmt=tick, yfmt=tick); s.text(X, Y2 - 8, "radiation fluid", 11, INK)
line(s, [(xm(a), ym(b)) for a, b in fluid if 0.25 <= a and b <= 14], G.SERIES[1], 1.8); dots(s, [(xm(fluid[-1][0]), ym(0))], G.SERIES[1], 4); s.text(xm(fluid[-1][0]) + 6, ym(0) - 14, "light cone", 11, INK, anchor="middle")
(out / "origin.svg").write_text(s.finish(Y2 + 120 + 42), encoding="utf-8")

E = {"round": ends.round_type(), "spin": ends.rotation(), "test": ends.test_field()}; ring = ends.ring_end()
G.nice_log_ticks = lambda lo, hi: [v for v in (0.01, 0.03, 0.1, 0.3, 2, 4, 8, 16, 32, 64, 128) if lo <= v <= hi]
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 196, (1.7, 160, "log"), (0.009, 0.75, "log"), "angular number ℓ", "D at onset of growth − 3.4627", xfmt=tick, yfmt=tick)
for k, c, t, x, y in (("test", TEST, "test field", 45, 0.034), ("spin", SPIN, "vector type", 2.3, 0.0135), ("round", ROUND, "scalar type", 2.5, 0.42)):
    q = [(xm(a), ym(b - ring)) for a, b in sorted(E[k].items())]; line(s, q, c, 1.4); dots(s, q, c, 3); s.text(xm(x), ym(y), t, 11, c)
q = [(xm(int(r["l"])), ym(float(r["D_end_ring"]) - ring)) for r in rows(NEW + "ring_map_growth.csv") if int(r["l"]) <= 128]; line(s, q, INK, 1.1, ' stroke-dasharray="5 3"'); s.text(xm(19), ym(0.052), "from light rays", 11, INK)
(out / "ends.svg").write_text(s.finish(12 + 196 + 42), encoding="utf-8")

A = lambda f: sorted((int(r["k"]), float(r["max_angle_over_pi"]) / 2) for r in rows(NEW + f"ring_threshold_angles_{f}.csv")); sup = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 188, (0.6, 9.4), (0, 3.6), "p*/(p* − p)", "largest number of turns", xfmt=lambda v: "10" + str(round(v)).translate(sup) if abs(v - round(v)) < 1e-9 and v > 0 else "", yfmt=tick)
for f, c, t, x, y, fine in (("gauss_1.4", ROUND, "D = 3.4", 3.6, 2.5, 5), ("gauss_2", TEST, "D = 4", 9.2, 1.04, 9), ("gauss_3", SPIN, "D = 5", 9.2, 0.5, 9)):
    p = A(f); q = [(xm(a), ym(b)) for a, b in p if a <= fine]; line(s, q, c, 1.6); dots(s, q, c, 3); dots(s, [(xm(a), ym(b)) for a, b in p if a > fine], c, 3, True); s.text(xm(x), ym(y), t, 11, c, anchor="end")
step = float(re.search(r"\\TurnStepRing\}\{([\d.]+)", (HERE / "values.tex").read_text(encoding="utf-8"))[1]); k0, v0 = A("gauss_1.4")[0]; line(s, [(xm(k0), ym(v0)), (xm(k0 + 5.6), ym(v0 + 5.6 * step))], INK, 1.1, ' stroke-dasharray="5 3"'); s.text(xm(4.7), ym(v0 + 3.7 * step - 0.42), "slope from the ring", 11, INK)
(out / "turns.svg").write_text(s.finish(12 + 188 + 42), encoding="utf-8")
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")), {k: len(v) for k, v in E.items()})
