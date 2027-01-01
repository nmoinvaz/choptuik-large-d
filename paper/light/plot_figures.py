#!/usr/bin/env python3
"""The thirteen figures of the paper, as SVG at column width (360 px print at 3.4 in) or page width (760 px). Colors: stable ring blue, unstable ring orange, one color per type of perturbation, and one per
solution (hp/solution_colors.py).
  echo.svg    the field on the light cone of Choptuik's solution at D = 4 against the radius                solver/newmath/cone_waves.csv
  ring.svg    a light ring: of a static black hole, of a shrinking solution in true size, and in units of the solution's size      light_ring_size.csv
  rings.svg   the two light rings of Choptuik's solution as paths, and where they merge              light_movie_pair_one.csv, ring_end_rings.csv
  origin.svg  the function V whose extrema are light rings: a static black hole (by formula), steady collapse of a scalar field and of a fluid   core_rings_curve.csv, fluid_rings_curves.csv
  wave.svg    a test wave with l = 16 trapped on a light ring, and one that runs out                   light_and_waves_profile.csv, light_movie_pair_one.csv
  shapes.svg  shapes of angular number l = 2 to 16                                                     by formula (Legendre polynomials)
  rates.svg   the growth rate of the scalar type with l = 2 to 8 on Choptuik's solution against D      solver/newmath/scalar_waves_rates.csv
  ends.svg    the D at which each type of perturbation starts to grow, against l                     scalar_waves_cross.csv, vector_waves_ends.csv, ring_map_growth.csv, ring_map_merger.csv
  turns.svg   turns of light rays in collapses just below the threshold                                ring_threshold_angles_*.csv
  pairs.svg   the D at which each pair of light rings of solutions 1 to 4 ends, against its whole number m      core_rings_ends.csv, ring_resonance_low_ends.csv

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
COL = ramp([1, 2, 3]); INK = G.INK; ROUND, SPIN, TEST = G.SERIES[8], G.SERIES[3], G.SERIES[5]; X, W = 54, 294; tick = lambda v: f"{v:g}".replace("-", "−")
line = lambda s, p, c, w=1.6, dash="": s.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in p) + '"/>')
def dots(s, p, c, r=2.8, hollow=False):
    for x, y in p: s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{"#ffffff" if hollow else c}" stroke="{c if hollow else "#ffffff"}" stroke-width="{1.3 if hollow else 0.6}"/>')


STABLE, UNSTABLE, NICE = G.SERIES[0], G.SERIES[1], G.nice_ticks; R = {}
for r in rows(NEW + "scalar_waves_rates.csv"):
    if r["physical"] in ("1", "True"):
        k = int(r["l"]), float(r["D"]); R[k] = max(R.get(k, -9), float(r["re"]))
def legendre(l, x):
    a, b = 1.0, x
    for k in range(1, l): a, b = b, ((2 * k + 1) * x * b - k * a) / (k + 1)
    return b


s = G.Svg(360, surface="#ffffff"); ON = ends.test_field(); END = ends.ring_end()
for i, l in enumerate((2, 4, 8, 16)):
    cx, cy, q = 46 + 89 * i, 42, 27
    for sign, c in ((1, TEST), (-1, "#b9b7b0")):
        for k in range(2 * l):                                                 # one patch for each half wave of cos(l a)
            a0, n = (k - 0.5) * math.pi / l, 12
            if (k % 2 == 0) != (sign > 0): continue
            A = [a0 + math.pi / l * m / n for m in range(n + 1)]; out_ = [(q * (1 + 0.36 * math.cos(l * a)), a) for a in A]; back = [(q, a) for a in reversed(A)]
            s.add(f'<polygon points="{" ".join(f"{cx + d * math.sin(a):.1f},{cy - d * math.cos(a):.1f}" for d, a in out_ + back)}" fill="{c}"/>')
    s.add(f'<circle cx="{cx}" cy="{cy}" r="{q}" fill="none" stroke="{INK}" stroke-width="0.8" stroke-dasharray="3 2"/>'); s.text(cx, 96, f"ℓ = {l}", 12, INK, anchor="middle")
at = lambda d: 24 + (d - 3.455) / (3.56 - 3.455) * 318; s.line(24, 150, 344, 150, INK, 1); s.text(24, 122, "grows below this D:", 11, TEST)
for d in (3.46, 3.48, 3.5, 3.52, 3.54, 3.56): s.line(at(d), 150, at(d), 154, INK, 1); s.text(at(d), 167, f"{d:g}", 11, INK, anchor="middle", tabular=True)
for l in (2, 4, 8, 16, 32, 64, 128): dots(s, [(at(ON[l]), 150)], TEST, 4); s.text(at(ON[l]), 141, str(l), 11, TEST, anchor="middle")
s.line(at(END), 128, at(END), 158, STABLE, 1.6); s.text(at(END) - 2, 182, "light rings end", 11, STABLE); s.text(200, 186, "dimension D", 12, INK, anchor="middle")
(out / "shapes.svg").write_text(s.finish(194), encoding="utf-8")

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


# the field on the light cone against the radius: one period makes it smaller by exp(Delta)
E1 = [(float(r["s"]), float(r["rate"]), float(r["half_period"])) for r in rows(NEW + "cone_waves.csv") if r["solution"] == "1" and r["D"] == "4"]; HALF = E1[0][2]; F = [0.0]
pts = [(a, b) for a, b, _ in E1] + [(HALF, -E1[0][1])]
for (a, b), (c, d) in zip(pts, pts[1:]): F.append(F[-1] + (b + d) / 2 * (c - a))
mid = F[-1] / 2; wave = [(a + HALF * k, (v - mid) * (-1) ** k) for k in range(5) for (a, _), v in zip(pts, F)]; top = max(abs(v) for _, v in wave)
s = G.Svg(360, surface="#ffffff"); G.nice_ticks = lambda lo, hi, *a, **k: [0, 2 * HALF, 4 * HALF] if hi > 2 else [-1, 0, 1]
xm, ym = G.axes(s, X, 34, W, 120, (0, 4.55 * HALF), (-1.25, 1.25), "radius r, in units of its start", "field φ / its maximum", xfmt=lambda v: "1" if v == 0 else f"1/{math.exp(v):.0f}", yfmt=tick); G.nice_ticks = plain = NICE
s.line(X, ym(0), X + W, ym(0), G.INK_SOFT, 1); line(s, [(xm(a), ym(v / top)) for a, v in wave if a <= 4.55 * HALF], COL[1], 2)
for a, b, y, t in ((0, 2 * HALF, 24, f"one period: {math.exp(2 * HALF):.0f} times smaller"), (3 * HALF, 4 * HALF, 24, "½ period")):
    s.line(xm(a) + 2, y, xm(b) - 2, y, INK, 1); [s.line(xm(v) + d, y - 3, xm(v) + d, y + 3, INK, 1) for v, d in ((a, 2), (b, -2))]; s.text((xm(a) + xm(b)) / 2, y - 7, t, 11, INK, anchor="middle")
(out / "echo.svg").write_text(s.finish(34 + 120 + 42), encoding="utf-8")

# the two light rings of Choptuik's solution as paths, the rays above their end, and where the two merge
path = {}
for r in rows(NEW + "light_movie_pair_one.csv"): path.setdefault((float(r["D"]), r["ring"]), []).append((float(r["x"]), 2 * math.pi * float(r["turns"])))
where = {}
for r in rows(NEW + "ring_end_rings.csv"):
    if r["x"] and r["kind"] in ("stable", "unstable") and r["gauge"] == "rt": where.setdefault(r["kind"], {})[round(float(r["D"]), 6)] = float(r["x"])
for ring, kind in (("inner", "stable"), ("outer", "unstable")): where[kind][3.3] = path[3.3, ring][0][0]
near = next(d for d, ring in path if 3.45 < d < 3.47)
FOURRAY = [(float(r["xi"]), 2 * math.pi * float(r["turns"])) for r in rows(NEW + "light_ray_four.csv")]
s = G.Svg(760, surface="#ffffff"); plain = G.nice_ticks; side = 102
for q, (D, x0, word) in enumerate(((4, 42, "one loop"), (3.5, 192, "lingers"), (near, 342, "almost trapped"), (3.3, 492, "trapped"))):
    G.nice_ticks = lambda *a, **k: [-1, 0, 1]
    xm, ym = G.axes(s, x0, 24, side, side, (-1.12, 1.12), (-1.12, 1.12), "ξ cos φ", "ξ sin φ", xfmt=tick, yfmt=tick)
    s.text(x0 + side / 2, 15, f"D = {D:.3g}: {word}", 11, INK, anchor="middle")
    R = xm(1) - xm(0); s.add(f'<circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="{R:.1f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 3"/><circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="1.6" fill="{INK}"/>')
    for ring, c, at in ((("ray", INK, (0.16, 0.5, 0.9)),) if q == 0 else (("inner", STABLE, (0.97,) if q == 1 else (0.34, 0.84)), ("outer", UNSTABLE, (0.22, 0.70, 0.93) if q == 1 else (0.10, 0.60)))):
        P = [(xm(x * math.cos(a)), ym(x * math.sin(a))) for x, a in (FOURRAY if q == 0 else path[D, ring])]; line(s, P, c, 1.5); s.add(f'<circle cx="{P[0][0]:.1f}" cy="{P[0][1]:.1f}" r="2.4" fill="{c}" stroke="#ffffff" stroke-width="0.6"/>')
        for f in at: arrow(s, P, f, c, 4)
G.nice_ticks = lambda lo, hi, *a, **k: [3.3, 3.4] if lo > 3 else [0.2, 0.3, 0.4, 0.5]; xm, ym = G.axes(s, 652, 24, side, side, (3.28, 3.49), (0.2, 0.5), "dimension D", "ξ of the ring", xfmt=tick, yfmt=tick); G.nice_ticks = plain
for kind, c, tx, ty in (("stable", STABLE, 3.31, 0.222), ("unstable", UNSTABLE, 3.31, 0.468)):
    q = [(xm(d), ym(v)) for d, v in sorted(where[kind].items())]; line(s, q, c, 1.4); dots(s, q, c, 2.5); s.text(xm(tx), ym(ty), kind, 11, c)
s.text(652 + side / 2, 15, "the two rings meet", 11, INK, anchor="middle")
(out / "rings.svg").write_text(s.finish(24 + side + 42), encoding="utf-8")

# a light ring: a static black hole, a shrinking solution in its true size, and the same ray in units of the solution's size
Z = {}
for r in rows(NEW + "light_ring_size.csv"): Z.setdefault(r["ring"], []).append((float(r["turns"]), float(r["xi"]), float(r["radius"])))
def smooth(P, m=5):
    """more points on a path, by a cubic through each four of its points"""
    out = []
    for i in range(len(P) - 1):
        a, b, c, d = P[max(i - 1, 0)], P[i], P[i + 1], P[min(i + 2, len(P) - 1)]
        for k in range(m): u = k / m; out.append(tuple(q + u / 2 * (r - p + u * (2 * p - 5 * q + 4 * r - v + u * (3 * (q - r) + v - p))) for p, q, r, v in zip(a, b, c, d)))
    return out + [P[-1]]
def repeat(P, halves, true):
    """the ray over several half periods: the same path again, turned on and, in true size, smaller each time"""
    n, f = P[-1][0], P[-1][2]; return [[((z * f ** k if true else x), 2 * math.pi * (t + n * k)) for t, x, z in P] for k in range(halves)]
def escape(u, turns, h=0.002):
    """a null geodesic of the static black hole of mass 1 that starts at rest in r: u'' = 3 u^2 - u, u = 1/r"""
    v, a, P = 0.0, 0.0, [(1 / u, 0.0)]; g = lambda u: 3 * u * u - u
    while a < 2 * math.pi * turns and 1 / u < 6.9:
        k1, l1 = v, g(u); k2, l2 = v + h / 2 * l1, g(u + h / 2 * k1); k3, l3 = v + h / 2 * l2, g(u + h / 2 * k2); k4, l4 = v + h * l3, g(u + h * k3); u += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); v += h / 6 * (l1 + 2 * l2 + 2 * l3 + l4); a += h; P.append((1 / u, a))
    return P[::12]
s = G.Svg(760, surface="#ffffff"); side = 196; BOXES = ((46, 7, "r cos φ / M", "r sin φ / M", [-6, -3, 0, 3, 6], "a black hole that stays the same"), (300, 1.18, "r cos φ / start", "r sin φ / start", [-1, 0, 1], "a solution that shrinks, true size"), (554, 0.43, "ξ cos φ", "ξ sin φ", [-0.3, 0, 0.3], "the same ray, relative to the solution"))
for q, (x0, lim, xl, yl, tk, word) in enumerate(BOXES):
    G.nice_ticks = lambda *a, **k: tk
    xm, ym = G.axes(s, x0, 26, side, side, (-lim, lim), (-lim, lim), xl, yl, xfmt=tick, yfmt=tick); G.nice_ticks = plain; s.text(x0 + side / 2, 15, word, 12, INK, anchor="middle"); at = lambda d, a: (xm(d * math.cos(a)), ym(d * math.sin(a)))
    if q == 0:
        s.add(f'<circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="{xm(2) - xm(0):.1f}" fill="{INK}"/>'); P = [at(3, a) for a in (2 * math.pi * k / 120 for k in range(121))]; line(s, P, UNSTABLE, 1.8); [arrow(s, P, f, UNSTABLE) for f in (0.12, 0.62)]
        P = [at(*v) for v in escape(1 / 3.02, 3)]; line(s, P, G.INK_SOFT, 1); arrow(s, P, 0.97, G.INK_SOFT); s.text(xm(0), ym(4.9), "light ring", 11, UNSTABLE, anchor="middle"); s.text(xm(-6.7), ym(-6.4), "a ray beside it leaves", 11, G.INK_SOFT)
    else:
        parts = repeat(smooth(Z["inner"]), 3, q == 1); P = [at(*v) for p in parts for v in p]; line(s, P, STABLE, 1.8); [arrow(s, P, f, STABLE) for f in ((0.16, 0.5) if q == 1 else (0.1, 0.24))]; s.add(f'<circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="1.6" fill="{INK}"/>')
        for k, p in enumerate(parts):
            x, y = at(*p[0]); s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{STABLE}" stroke="#ffffff" stroke-width="0.8"/>')
            if q == 2: s.text(x + (8, 2, -2)[k], y + (4, -9, -9)[k], ("start", "½ period", "1 period")[k], 11, INK, anchor=("start", "start", "end")[k])
        if q == 1:
            s.text(xm(0.93), ym(-0.03) + 12, "start", 11, INK, anchor="end"); s.text(xm(-0.1), ym(0.5), f"after ½ period:", 11, INK, anchor="middle"); s.text(xm(-0.1), ym(0.5) + 14, f"{1 / Z['inner'][-1][2]:.0f} times smaller", 11, INK, anchor="middle")
(out / "ring.svg").write_text(s.finish(26 + side + 42), encoding="utf-8")

# the solution at the threshold and two copies of it
TC = {}
for r in rows(NEW + "threshold_copies.csv"): TC.setdefault(r["copy"], []).append((float(r["tau"]), float(r["gravity"])))
s = G.Svg(360, surface="#ffffff"); G.nice_ticks = lambda lo, hi, *a, **k: [0, 0.5, 1] if hi < 2 else [0, 2, 4, 6]; xm, ym = G.axes(s, X, 14, W, 140, (0, 6.2), (0, 1.12), "time τ", "strongest gravity", xfmt=tick, yfmt=tick); G.nice_ticks = plain
line(s, [(X, ym(1)), (X + W, ym(1))], INK, 1, ' stroke-dasharray="5 3"'); s.text(X + 5, ym(1) + 13, "black hole", 11, INK)
for c, k, w in ((COL[1], "solution", 2.6), (G.INK_SOFT, "less", 1.3), (INK, "more", 1.3)): line(s, [(xm(a), ym(b)) for a, b in TC[k] if a <= 6.2], c, w, ' stroke-dasharray="4 2"' if k == "less" else "")
dots(s, [(xm(TC["more"][-1][0]), ym(TC["more"][-1][1]))], INK, 3); s.text(xm(4.72), ym(0.86), "a little more field", 11, INK, anchor="end"); s.text(xm(4.75), ym(0.08), "a little less", 11, G.INK_SOFT); s.text(xm(1.9), ym(0.68), "critical solution", 11, COL[1], anchor="middle")
(out / "threshold.svg").write_text(s.finish(14 + 140 + 42), encoding="utf-8")

# up to which D each solution has light rings
LOWD = {k: min(float(r["D"]) for r in rows(NEW + "ring_map_branches.csv") if r["solution"] == str(k)) for k in (1, 2, 3)}; LOWD[4] = min(float(r["D"]) for r in rows(NEW + "core_rings_place.csv") if r["solution"] == "4")
LASTEND = {int(r["solution"]): float(r["D"]) for r in rows(NEW + "core_rings_ends.csv") if r["pair"] == "0"}; C4 = ramp([1, 2, 3, 4, 5])
s = G.Svg(360, surface="#ffffff"); G.nice_ticks = lambda lo, hi, *a, **k: [3, 3.25, 3.5, 3.75, 4] if lo > 2 else [1, 2, 3, 4]; xm, ym = G.axes(s, X, 12, W, 116, (2.97, 4.06), (0.4, 4.6), "dimension D", "solution", xfmt=tick, yfmt=tick); G.nice_ticks = plain
s.line(xm(4), 12, xm(4), 128, INK, 1)
for k in (1, 2, 3, 4):
    s.add(f'<rect x="{xm(LOWD[k]):.1f}" y="{ym(k) - 5:.1f}" width="{xm(LASTEND[k]) - xm(LOWD[k]):.1f}" height="10" fill="{C4[k]}" opacity="0.45"/>'); dots(s, [(xm(LASTEND[k]), ym(k))], C4[k], 5)
(out / "last.svg").write_text(s.finish(12 + 116 + 42), encoding="utf-8")

# growth rate against l at five D
RT = {}
for f in ("ring_waves_rates.csv", "ring_waves_cause_rates.csv", "at_ring_end_rates.csv"):
    for r in rows(NEW + f):
        if r.get("rank", "1") == "1" and r.get("converged", "1") in ("1", "") and not r.get("mutate") and r.get("resolved", "yes") == "yes": RT.setdefault(round(float(r["D"]), 4), {}).setdefault(int(r["l"]), float(r.get("re") or r["re_fine"]))
s = G.Svg(360, surface="#ffffff"); G.nice_log_ticks = lambda lo, hi: [v for v in (2, 4, 8, 16, 32, 64, 128) if lo <= v <= hi]; G.nice_ticks = lambda *a, **k: [-0.5, 0, 0.5]
xm, ym = G.axes(s, X, 12, W, 176, (1.8, 420, "log"), (-0.7, 0.8), "angular number ℓ", "growth rate Re λ", xfmt=tick, yfmt=tick); G.nice_ticks = plain; s.line(X, ym(0), X + W, ym(0), INK, 1)
for D, c, lx, ly in ((3.4, TEST, 3.1, 0.62), (3.45, TEST, 140, 0.70), (3.475, G.INK_SOFT, 140, 0.07), (3.5, G.INK_SOFT, 50, -0.34), (3.55, G.INK_SOFT, 18, -0.52)):
    q = [(xm(l), ym(v)) for l, v in sorted(RT[D].items()) if l <= 128 and v > -0.7]; line(s, q, c, 1.5); dots(s, q, c, 2.6); s.text(xm(lx), ym(ly), f"D = {D:g}", 11, c)
(out / "every.svg").write_text(s.finish(12 + 176 + 42), encoding="utf-8")

# a wave with l = 16 on the ring, and one without a ring
WV = {}
for r in rows(NEW + "light_and_waves_profile.csv"): WV.setdefault((r["D"], r["l"]), []).append((float(r["xi"]), float(r["size"]), float(r["factor"])))
s = G.Svg(360, surface="#ffffff")
for q, (D, lim, tk, word) in enumerate((("3.3", 8.6, [0, 2, 4, 6, 8], "D = 3.3: trapped on the light ring, the wave grows"), ("3.625", 1.1, [0, 0.5, 1], "D = 3.625: no ring, the wave runs out and decays"))):
    y0 = 24 + q * 168; G.nice_ticks = lambda lo, hi, *a, **k: tk if lo == 0 and hi == lim else [0, 0.25, 0.5, 0.75, 1]; xm, ym = G.axes(s, X, y0, W, 104, (0, 1.0001), (0, lim), "distance ξ from the center", "size of the wave", xfmt=tick, yfmt=tick); G.nice_ticks = plain; s.text(X, y0 - 9, word, 11, INK); s.text(X + W - 4, y0 + (11, 52)[q], "light cone", 11, G.INK_SOFT, anchor="end")
    if q == 0:
        a, b = (sum(x for _, x, _ in Z[k]) / len(Z[k]) for k in ("inner", "outer")); [(line(s, [(xm(v), y0), (xm(v), y0 + 104)], c, 1.2, ' stroke-dasharray="4 3"'), s.text(xm(v) + d, y0 + 11, t, 11, c, anchor=h)) for v, c, t, d, h in ((a, STABLE, "stable ring", -5, "end"), (b, UNSTABLE, "unstable ring", 5, "start"))]
    P, f = WV[D, "16"], WV[D, "16"][0][2]
    for k, t in enumerate(("start", "after ½ period", "after 1 period")[:3 - q]):
        line(s, [(xm(x), ym(v * f ** k)) for x, v, _ in P], TEST, (1.0, 1.6, 2.3)[k]); top = max(P, key=lambda w: w[1]); x, y = xm(top[0]), ym(top[1] * f ** k)
        if q == 0: s.text(xm(0.56), ym((0.75, 2.5, 6.4)[k]), t, 11, TEST)
        else: s.text(xm(0.28), ym(0.62), t, 11, TEST, anchor="middle") if k == 0 else s.text(xm(0.56), ym(0.25), t, 11, TEST)
(out / "wave.svg").write_text(s.finish(24 + 168 + 104 + 42), encoding="utf-8")

# where every pair of rings of solutions 1 to 4 ends
FOUR = ramp([1, 2, 3, 4, 5]); pair = {(int(r["solution"]), int(r["pair"])): float(r["D"]) for r in rows(NEW + "core_rings_ends.csv")}
pair[1, 1] = next(float(r["D_end"]) for r in rows(NEW + "ring_resonance_low_ends.csv") if r["solution"] == "1" and r["end"] == "upper")
s = G.Svg(360, surface="#ffffff"); G.nice_ticks = lambda lo, hi, *a, **k: [0, 1, 2, 3] if lo < 0 else [3, 3.25, 3.5, 3.75, 4]
xm, ym = G.axes(s, X, 12, W, 170, (2.97, 4.06), (-0.55, 3.45), "D where the pair ends", "whole number m of the pair", xfmt=tick, yfmt=tick); G.nice_ticks = plain
s.line(xm(4), 12, xm(4), 182, INK, 1)
for k in (1, 2, 3, 4):
    q = [(xm(d), ym(m)) for (a, m), d in sorted(pair.items()) if a == k]; line(s, q, FOUR[k], 1); dots(s, q, FOUR[k], 4); s.text(q[0][0], q[0][1] + 17, str(k), 11, FOUR[k], anchor="middle")
(out / "pairs.svg").write_text(s.finish(12 + 170 + 42), encoding="utf-8")

# V, whose level places are light rings: a static black hole, steady collapse of a radiation fluid and of a scalar field (kappa 2), D = 4
C = rows(NEW + "core_rings_curve.csv"); fluid = [(float(r["x"]), float(r["V"])) for r in rows(NEW + "fluid_rings_curves.csv") if abs(float(r["k"]) - 1 / 3) < 1e-5]
s = G.Svg(760, surface="#ffffff"); H0, W3 = 150, 190; hole = lambda r: 27 * (1 - 2 / r) / r ** 2; G.nice_ticks = lambda lo, hi, *a, **k: [2, 4, 6, 8, 10] if lo > 1 else [0, 0.5, 1]
xm, ym = G.axes(s, 54, 26, W3, H0, (2, 10), (0, 1.15), "r / M", "V / its maximum", xfmt=tick, yfmt=tick); s.text(54, 15, "black hole at rest: one light ring", 12, INK); line(s, [(xm(2 + k / 25), ym(hole(2 + k / 25))) for k in range(201)], INK, 1.6)
dots(s, [(xm(3), ym(1))], UNSTABLE, 4); s.text(xm(3) + 9, ym(1) - 4, "unstable ring", 11, UNSTABLE)
G.nice_log_ticks = lambda lo, hi: [v for v in ((1, 10, 100) if hi > 100 else (0.3, 1, 3)) if lo <= v <= hi]; G.nice_ticks = lambda *a, **k: [0, 5, 10]
xm, ym = G.axes(s, 292, 26, W3, H0, (0.25, 4.2, "log"), (0, 14), "r / (−t)", "V", xfmt=tick, yfmt=tick); s.text(292, 15, "collapsing radiation: none", 12, INK)
line(s, [(xm(a), ym(b)) for a, b in fluid if 0.25 <= a and b <= 14], INK, 1.6); s.line(xm(fluid[-1][0]), 26, xm(fluid[-1][0]), 26 + H0, G.INK_SOFT, 1); s.text(xm(fluid[-1][0]) - 5, 40, "light cone", 11, G.INK_SOFT, anchor="end")
both = lambda v: math.copysign(math.log10(1 + abs(v) / 1e-6), v); G.nice_ticks = lambda *a, **k: [both(v) for v in (-1e-1, -1e-3, 0, 1e-3, 1e-1)]; name = dict(zip(G.nice_ticks(), ("−10⁻¹", "−10⁻³", "0", "10⁻³", "10⁻¹")))
xm, ym = G.axes(s, 556, 26, W3, H0, (0.25, float([r for r in C if r["kind"] == "curve"][-1]["x"]), "log"), (both(-3), both(3)), "r / T", "V / V∞ − 1", xfmt=tick, yfmt=lambda v: name.get(v, "")); G.nice_ticks = plain; s.text(556, 15, "collapsing scalar field: no end", 12, INK)
up = lambda r: float(r["V"]) / float(r["far"]) - 1; s.line(556, ym(0), 556 + W3, ym(0), G.INK_SOFT, 1); line(s, [(xm(float(r["x"])), ym(both(up(r)))) for r in C if r["kind"] == "curve" and up(r) < 3], INK, 1.6)
for r in C:
    if r["kind"] != "curve": dots(s, [(xm(float(r["x"])), ym(both(up(r))))], STABLE if r["kind"] == "stable" else UNSTABLE, 4)
s.text(556 + W3 - 4, 41, "unstable", 11, UNSTABLE, anchor="end"); s.text(556 + W3 - 4, 26 + H0 - 8, "stable", 11, STABLE, anchor="end")
(out / "origin.svg").write_text(s.finish(26 + H0 + 42), encoding="utf-8")

E = {"round": ends.round_type(), "spin": ends.rotation(), "test": ends.test_field()}; ring = ends.ring_end()
G.nice_log_ticks = lambda lo, hi: [v for v in (0.01, 0.03, 0.1, 0.3, 2, 4, 8, 16, 32, 64, 128) if lo <= v <= hi]
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 196, (1.7, 160, "log"), (0.009, 0.75, "log"), "angular number ℓ", "D at onset of growth − 3.4627", xfmt=tick, yfmt=tick)
for k, c, t, x, y in (("test", TEST, "test field", 45, 0.034), ("spin", SPIN, "vector type", 2.3, 0.0135), ("round", ROUND, "scalar type", 2.5, 0.42)):
    q = [(xm(a), ym(b - ring)) for a, b in sorted(E[k].items())]; line(s, q, c, 1.4); dots(s, q, c, 3); s.text(xm(x), ym(y), t, 11, c)
q = [(xm(int(r["l"])), ym(float(r["D_end_ring"]) - ring)) for r in rows(NEW + "ring_map_growth.csv") if int(r["l"]) <= 128]; line(s, q, INK, 1.1, ' stroke-dasharray="5 3"'); s.text(xm(19), ym(0.052), "from light rays", 11, INK)
(out / "ends.svg").write_text(s.finish(12 + 196 + 42), encoding="utf-8")

A = lambda f: sorted((int(r["k"]), float(r["max_angle_over_pi"]) / 2) for r in rows(NEW + f"ring_threshold_angles_{f}.csv")); sup = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
s = G.Svg(360, surface="#ffffff"); xm, ym = G.axes(s, X, 12, W, 188, (0.6, 9.4), (0, 3.6), "p*/(p* − p)", "largest number of turns", xfmt=lambda v: "10" + str(round(v)).translate(sup) if abs(v - round(v)) < 1e-9 and v > 0 else "", yfmt=tick)
for f, c, t, x, y, fine in (("gauss_1.4", INK, "D = 3.4", 3.6, 2.5, 5), ("gauss_2", G.INK_SOFT, "D = 4", 9.2, 1.04, 9), ("gauss_3", G.SERIES[9], "D = 5", 9.2, 0.5, 9)):
    p = A(f); q = [(xm(a), ym(b)) for a, b in p if a <= fine]; line(s, q, c, 1.6); dots(s, q, c, 3); dots(s, [(xm(a), ym(b)) for a, b in p if a > fine], c, 3, True); s.text(xm(x), ym(y), t, 11, c, anchor="end")
step = float(re.search(r"\\TurnStepRing\}\{([\d.]+)", (HERE / "values.tex").read_text(encoding="utf-8"))[1]); k0, v0 = A("gauss_1.4")[0]; line(s, [(xm(k0), ym(v0)), (xm(k0 + 5.6), ym(v0 + 5.6 * step))], INK, 1.1, ' stroke-dasharray="5 3"'); s.text(xm(4.7), ym(v0 + 3.7 * step - 0.42), "slope from the ring", 11, INK)
(out / "turns.svg").write_text(s.finish(12 + 188 + 42), encoding="utf-8")
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")), {k: len(v) for k, v in E.items()})
