#!/usr/bin/env python3
"""The figures of the paper, as SVG, with the helpers, the sizes and the solution colors of paper/family/plot_figures.py.  The exact reversal is black.
  periods.svg   the periods of solutions 1 to 6 against D, and one period of each at D = 4 as a ring               hp/data/solutions_all_D.csv, flow_period.csv, flow_period_walk6.csv, cone_waves.csv
  rest.svg      the field of solution 4 on the past light cone at D = 4, and its rate; shaded: |g| > 0.9          solver/newmath/cone_waves.csv
  same.svg      the rate of solutions 1 to 6 at D = 4, one reversal of each over half a period; shaded: rests   cone_waves.csv
  path.svg      the minimum of 2m/r outside the core, solutions 3 to 6 at D = 4, and the exact path             flip_shell.csv
  plane.svg     the rate at the center beside a reversal, for real and for complex time                           reversal_plane_curve.csv, reversal_plane.csv
  residue.svg   the residue against D                                                                             center_pole.csv, center_pole_sixth.csv
  growth.svg    1 - |g| from one reversal to the next, solutions 2 to 6 at D = 4, and the part that grows         cone_waves.csv

    python3 plot_figures.py [OUTDIR] [--check]     --check draws into a temporary folder and compares"""
import base64
import contextlib
import csv
import importlib.util
import io
import math
import re
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; NEW = ROOT / "solver/newmath"; sys.path[:0] = [str(ROOT / "hp")]
rows = lambda f: list(csv.DictReader(x for x in open(NEW / f, newline="", encoding="utf-8") if x[0] != "#"))


def _family():
    """the helpers and the colors of the first paper's figures, so that both papers look alike"""
    keep = sys.argv; sys.argv = ["plot_figures.py", "--only=none"]; spec = importlib.util.spec_from_file_location("family_figures", ROOT / "paper/family/plot_figures.py"); m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    sys.argv = keep; return m


P = _family(); INK, SOFT = P.INK, P.SOFT; SQ3 = math.sqrt(3); REST = 0.9; SHADE = "#ece8dd"

# the rate g on the light cone over one and more half periods: it repeats with the opposite sign
WAVE = {}
for r in rows("cone_waves.csv"):
    if r["D"] == "4": WAVE.setdefault(int(r["solution"]), []).append((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])))      # stored: dphi/dln r
def rate(k, lo, hi):
    """g of solution k on [lo, hi], zero at 0 and rising through it"""
    q = WAVE[k]; h = q[0][2]; p = [(a, b) for a, b, _ in q]; full = [(a + h * m, b * (-1) ** m) for m in range(-8, 9) for a, b in p]; i = next(i for i in range(len(full) - 1) if full[i][1] < 0 <= full[i + 1][1] or (full[i][1] <= 1e-6 < full[i + 1][1] and full[i][1] > -1e-6 and full[max(i - 3, 0)][1] < 0))
    z = full[i][0] - full[i][1] * (full[i + 1][0] - full[i][0]) / (full[i + 1][1] - full[i][1]); full = [(a - z, b) for a, b in full]; c = round(-(lo + hi) / 2 / (2 * h)) * 0
    while full[0][0] > lo: full = [(a - 2 * h, b) for a, b in full if a - 2 * h < full[0][0]] + full
    while full[-1][0] < hi: full = full + [(a + 2 * h, b) for a, b in full if a + 2 * h > full[-1][0]]
    return [(a, b) for a, b in full if lo <= a <= hi], h
def exact(n):
    """g of the exact reversal against the time along a light ray, 0 at 0"""
    s, p = math.sqrt(n + 1), []
    for i in range(2401): c = -16 + i * 32 / 2400; T = math.tanh(c); p.append((-((c - 0) * s + math.log(math.cosh(c))) / n, -(1 + s * T) / (s + T)))      # tau = -ln r along theta = chi
    p.sort(); i = next(i for i in range(len(p) - 1) if p[i][1] < 0 <= p[i + 1][1]); z = p[i][0] - p[i][1] * (p[i + 1][0] - p[i][0]) / (p[i + 1][1] - p[i][1]); return [(a - z, b) for a, b in p]


def crossings(p, v):
    """where a curve takes the value v"""
    return [a + (v - b) / (d - b) * (c - a) for (a, b), (c, d) in zip(p, p[1:]) if (b - v) * (d - v) < 0 or b == v]


def periods():
    """left: one period of each solution at D = 4 as a ring, clockwise, its radius the period on the scale of the graph; right: the echoing periods against D, from 4 to 10, a length along any ring is a time on one scale; colored: |g| < 0.9"""
    d = {}
    for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv", encoding="utf-8")):
        if r["grade"] == "solved" and r["best"] == "1" and r["D"] != "inf" and int(r["solution"]) <= 6: d.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r["Delta"])
    for r in rows("flow_period.csv") + rows("flow_period_walk6.csv"):
        if int(r["solution"]) <= 6: d[int(r["solution"])].setdefault(float(r["D"]), float(r["period"]))
    svg = P.sheet(P.COLUMN); u, thick = 4.2, 6; x, y, w, h = 218, 6, 68, 24 * u; X, Y = P.span(4, 10, x, x + w), P.span(0, 24, y + h, y); cx, cy = 99, y + h
    for v in (0, 8, 16, 24): svg.line(x, Y(v), x + w, Y(v), "#eceae5"); P.text(svg, x + w + 21, Y(v) + 4, str(v), P.SOFT, "end", 11.5)
    for v in (4, 6, 8, 10): svg.line(X(v), y + h, X(v), y + h + 4, P.PALE); P.text(svg, X(v), y + h + 17, str(v), P.SOFT, "middle", 11.5)
    svg.line(x, y + h, x + w, y + h, P.PALE); P.text(svg, x + w / 2, y + h + 34, "dimension D", INK, "middle"); P.text(svg, 321, y + h / 2, "echoing period Δ", INK, "middle", turn=-90); svg.line(x, y, x, y + h, INK, 1.2); P.text(svg, x + 9, y + 10, "D = 4")
    for k in range(6, 0, -1): P.line(svg, [(X(4), Y(2 * WAVE[k][0][2])), (cx, Y(2 * WAVE[k][0][2]))], P.COL[k], 1, "1.5 3")
    for k in range(1, 7):
        c = P.COL[k]; P.line(svg, [(X(a), Y(b)) for a, b in sorted(d[k].items()) if 4 <= a <= 10], c, 1.3); total = 2 * WAVE[k][0][2]; R = u * total; P.dot(svg, X(4), Y(total), c, 3.2)
        g, _ = rate(k, -total / 4, total / 4); g = [(t, abs(v)) for t, v in g]; turn = crossings(g, REST); svg.add(f'<circle cx="{cx}" cy="{cy:.1f}" r="{R:.2f}" fill="none" stroke="{SHADE if turn else c}" stroke-width="{thick}"/>')
        for noon in (-math.pi / 2, math.pi / 2) if turn else ():      # the two zeros of the rate stand at the top and at the bottom
            a, b = (noon + 2 * math.pi * t / total for t in (max(v for v in turn if v < 0), min(v for v in turn if v > 0))); svg.add(f'<path d="M{cx + R * math.cos(a):.2f} {cy + R * math.sin(a):.2f}A{R:.2f} {R:.2f} 0 0 1 {cx + R * math.cos(b):.2f} {cy + R * math.sin(b):.2f}" fill="none" stroke="{c}" stroke-width="{thick}"/>')
        if not turn:      # no rest: a thin cut where |g| is largest, where its two reversals meet
            a = -math.pi / 2 + 2 * math.pi * max((q for q in g if q[0] > 0), key=lambda q: q[1])[0] / total
            for o in (a, a + math.pi): P.line(svg, [(cx + r * math.cos(o), cy + r * math.sin(o)) for r in (R - thick, R + thick)], "#ffffff", 0.7)
        if k > 1: svg.add(f'<circle cx="{cx + R:.1f}" cy="{cy:.1f}" r="7" fill="#ffffff"/>')
        P.text(svg, cx + (R if k > 1 else 0), cy + 4.3, str(k), c, "middle", 12)
    for k in range(1, 7): v = Y(2 * WAVE[k][0][2]); svg.add(f'<circle cx="207" cy="{v:.1f}" r="6" fill="#ffffff"/>'); P.text(svg, 207, v + 4.2, str(k), P.COL[k], "middle", 12)
    for low, c, t in ((52, P.COL[4], "a reversal"), (68, SHADE, "a rest"), (84, P.COL[1], "1: no rest, its")): P.text(svg, 241, cy + low, t, INK if c != P.COL[1] else c); svg.add(f'<rect x="217" y="{cy + low - 7:.1f}" width="18" height="{thick}" fill="{c}"/>')
    svg.line(226, cy + 76, 226, cy + 84, "#ffffff", 0.7); P.text(svg, 241, cy + 97, "reversals meet", P.COL[1])      # the cut of ring 1 in the key too
    return svg, round(cy + u * 2 * WAVE[6][0][2] + thick / 2 + 3)


def rest():
    """solution 4 on the light cone; shaded where |g| > 0.9"""
    lo, hi = -2.6, 17.2; p, h = rate(4, lo, hi); f, F = 0.0, [(p[0][0], 0.0)]
    for (a, b), (c, d) in zip(p, p[1:]): f -= (b + d) / 2 * (c - a); F.append((c, f))      # g = -d(sqrt 2 phi)/d tau
    m = (max(v for _, v in F) + min(v for _, v in F)) / 2; ends = sorted([lo] * (abs(p[0][1]) > REST) + crossings(p, REST) + crossings(p, -REST) + [hi] * (abs(p[-1][1]) > REST)); rests = [(a, b) for a, b in zip(ends, ends[1:]) if abs(next(v for t, v in p if t > (a + b) / 2)) > REST]
    svg = P.sheet(P.COLUMN); x, w, hh = 44, 274, 78; X = P.span(lo, hi, x, x + w)
    for y, lim, name, ticks, pts in ((18, 4.6, "field √2 φ", (-3, 0, 3), [(a, b - m) for a, b in F]), (18 + hh + 54, 1.2, "its rate g", (-1, 0, 1), p)):
        Y = P.span(-lim, lim, y + hh, y)
        for a, b in rests: svg.add(f'<rect x="{X(a):.1f}" y="{y}" width="{X(b) - X(a):.1f}" height="{hh}" fill="{SHADE}"/>')
        P.light(svg, x, y, w, hh, X, Y, "time τ along the light cone", name, (0, 5, 10, 15), ticks); P.line(svg, [(X(a), Y(b)) for a, b in pts], P.COL[4], 2.2)
        for a, b in rests:
            if b - a > 4: P.text(svg, X((a + b) / 2), y + hh / 2 + 4 if y > 50 else y + hh - 7, "rest", INK, "middle")
    for k in range(3): P.text(svg, X(k * h), 12, "reversal", INK, "middle")
    P.arrow(svg, X(0), X(2 * h), 23.5); P.text(svg, X(h), 38, "one period", INK, "middle")
    return svg, 18 + 2 * hh + 54 + 40


def same():
    """one reversal of each solution, over half a period; shaded: |g| > 0.9 on the exact curve, and the time between"""
    svg = P.sheet(P.COLUMN); x, y, w, h = 44, 10, 274, 190; X, Y = P.span(-5.9, 5.9, x, x + w), P.span(-1.24, 1.24, y + h, y); q = exact(2); lo, hi = crossings(q, -REST)[0], crossings(q, REST)[0]
    for a, b, t, v in ((-5.9, lo, -REST, -1.24), (hi, 5.9, 1.24, REST)): svg.add(f'<rect x="{X(a):.1f}" y="{Y(t):.1f}" width="{X(b) - X(a):.1f}" height="{Y(v) - Y(t):.1f}" fill="{SHADE}"/>')
    P.light(svg, x, y, w, h, X, Y, "time τ from the reversal", "rate g", (-4, -2, 0, 2, 4), (-1, 0, 1))
    for k in (6, 5, 4, 3, 2, 1):
        half = WAVE[k][0][2] / 2; p, _ = rate(k, -half - 0.1, half + 0.1); ends = [next(b + (t - a) / (c - a) * (d - b) for (a, b), (c, d) in zip(p, p[1:]) if a <= t < c) for t in (-half, half)]; p = [(X(a), Y(b)) for a, b in [(-half, ends[0])] + [q for q in p if -half < q[0] < half] + [(half, ends[1])]]; P.line(svg, p, P.COL[k], 2.4); [P.dot(svg, *e, P.COL[k], 3.4) for e in (p[0], p[-1])]; P.text(svg, p[-1][0], p[-1][1] + (-9 if k > 2 else 19), str(k), P.COL[k], "middle", 14); P.text(svg, p[0][0] - 5 * (k == 1), p[0][1] - 10, str(k), P.COL[k], "middle", 14)
    P.line(svg, [(X(a), Y(b)) for a, b in q if -2.2 <= a <= 2.2], INK, 1.3, "5 3"); P.text(svg, X(-3.6), Y(-0.5), "rest: |g| > 0.9", INK, "middle"); P.text(svg, X(3.9), Y(0.5), "rest: |g| > 0.9", INK, "middle"); P.text(svg, X(1), Y(-0.3), "dashed: exact"); P.arrow(svg, X(lo), X(hi), Y(1.02)); P.text(svg, (X(lo) + X(hi)) / 2 - 4, Y(1.02) + 17, f"{hi - lo:.2f}", INK, "middle"); return svg, y + h + 40


def exact_path(n):
    """the shell chi = 0 inside the light cone: time since the crossing and r/R (notes/REVERSAL_FORMULA.md, section 5)"""
    s, ln = math.sqrt(n + 1), lambda d: math.log(math.cosh(d / 2)) / n; return [(s * d / (2 * n) - ln(d), math.exp(-s * d / (2 * n) - ln(d))) for d in (i / 50 for i in range(700))]


def path():
    """D = 4.  Left, a map of the exact reversal, theta to the right and the time -chi upward: the light cone theta = chi, the minimum of 2m/r at chi = 0, one ray outward.  Right: where the rays meet the two, dots as solved, line exact"""
    svg = P.sheet(P.COLUMN); y, h = 30, 176
    x, w = 8, 104; u = 15.5; cx, cy = x + w - 32, y + h / 2 + 18; A = lambda th, t: (cx + u * th, cy - u * t); P.line(svg, [A(-4.1, 4.1), A(1.9, -1.9)], INK, 2); P.line(svg, [A(0, 0), A(-4.4, 0)], "#c2541b", 2.4); P.line(svg, [A(-4.4, -1.4), A(-1.5, 1.5), A(1.4, 4.4)], "#6f6b63", 1.3)
    for (th, t), fill in (((-3, 0), INK), ((-1.5, 1.5), "#ffffff")): a, b = A(th, t); svg.add(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="4" fill="{fill}" stroke="{INK}" stroke-width="1.5"/>')
    a, b = A(-4.1, 4.1); P.text(svg, a + 12, b + 2, "light cone"); a, b = A(-4.4, 0); P.line(svg, [(x, b + 46), (x + 13, b + 46)], "#c2541b", 2.4); P.text(svg, x + 17, b + 50, "minimum of 2m/r", "#c2541b"); a, b = A(0, 0); P.text(svg, a + 7, b - 2, "τ = 0"); P.dot(svg, a, b, "#c2541b", 3.6, 1); P.line(svg, [(x, b + 60), (x + 13, b + 60)], "#6f6b63", 1.3); P.text(svg, x + 17, b + 64, "light ray", "#6f6b63"); svg.line(x + w + 12, y + h - 14, x + w + 12, y + h - 44, SOFT, 1.2); svg.add(f'<polygon fill="{SOFT}" points="{x + w + 12},{y + h - 50} {x + w + 9},{y + h - 43} {x + w + 15},{y + h - 43}"/>'); P.text(svg, x + w + 12, y + h, "time", SOFT, "middle")
    x, w = 176, 142; d = {}
    for r in rows("flip_shell.csv"):
        if r["solution"] in "3456": d.setdefault(int(r["solution"]), []).append((float(r["X"]), float(r["clock"])))
    X, Y = P.span(0.0011, 1.35, x, x + w, True), P.span(-0.05, 2.15, y + h, y); P.light(svg, x, y, w, h, X, Y, "radius at ● over radius at ○", "time τ read at ○", (0.01, 0.1, 1), (0, 0.5, 1, 1.5, 2), left=32); P.line(svg, [(X(b), Y(a)) for a, b in exact_path(2) if a <= 2.1], INK, 1.5); at = {k: [(X(a), Y(b)) for a, b in sorted(v, key=lambda q: q[1])] for k, v in d.items()}
    for k, p in sorted(at.items()):
        far = [0.0]
        for a, b in zip(p, p[1:]): far.append(far[-1] + math.dist(a, b))
        for j in range(40):
            goal = 7.5 * (k - 3) + 30 * j; i = min(range(len(p)), key=lambda m: abs(far[m] - goal))
            if abs(far[i] - goal) < 4 and all(math.dist(p[i], e[-1]) >= 9 for e in at.values()): P.dot(svg, *p[i], P.COL[k], 3.1)
    for k, p in at.items(): P.dot(svg, *p[-1], P.COL[k], 4.4, 1); P.text(svg, p[-1][0] - 9, p[-1][1] + 4, str(k), P.COL[k], "end", 14)
    P.text(svg, 8, 12, "one reversal,"); P.text(svg, 8, 26, "seen on rays ever farther inside"); P.text(svg, x + w, y + 6, "line: the exact path", INK, "end"); [P.text(svg, x + 4, Y(0.5) + 15 + 14 * i, t) for i, t in enumerate(("large dots: at 1.5", "radii of the core"))]; return svg, y + h + 40


WARM = ((0.0, (0xff, 0xfd, 0xf7)), (0.3, (0xfb, 0xe3, 0xb8)), (0.55, (0xf2, 0xa9, 0x6b)), (0.8, (0xd6, 0x50, 0x4a)), (1.0, (0x8c, 0x1c, 0x4b)))


def plane():
    """the rate at the center of solution 4 at D = 4, for real time and for complex -ln T (x of the two files is -ln T: the larger rate comes after the reversal, as in center_pole.csv), both directions on one scale; from |Im| = 0.21 on the values belong to the row of poles that replaces the cut (reversal_plane.py)"""
    import numpy as np
    curve = [(float(r["x"]), float(r["rate"])) for r in rows("reversal_plane_curve.csv")]; cells = {(float(r["x"]), float(r["y"])): float(r["log10_rate"]) for r in rows("reversal_plane.csv")}; xs, ys = (sorted({c[i] for c in cells}) for i in (0, 1)); Z = np.array([[cells[a, b] for a in xs] for b in ys])
    svg = P.sheet(P.COLUMN); x, w = 48, 228; X = P.span(-0.6, 0.6, x, x + w); y, h = 10, 78; Y = P.span(-5.6, 5.6, y + h, y); P.light(svg, x, y, w, h, X, Y, "time −ln T", "rate F", (-0.5, 0, 0.5), (-4, 0, 4)); P.line(svg, [(X(a), Y(b)) for a, b in curve if abs(a) <= 0.6], "#e07f4f", 2.6); P.dot(svg, X(0), Y(0), INK, 3.8, 1)
    top = 0.21; y, h = 142, 80; Y = P.span(-top, top, y + h, y); lo, hi = 0.25, 1.5; gx, gy = np.meshgrid(-0.6 + (np.arange(3 * w) + 0.5) / (3 * w) * 1.2, top - (np.arange(3 * h) + 0.5) / (3 * h) * 2 * top); i, j = np.clip((gy + 0.3) / 0.01, 0, 59.999), np.clip((gx + 0.6) / 0.015, 0, 79.999); a, b = i.astype(int), j.astype(int); u, v = i - a, j - b
    z = np.clip(((1 - u) * (1 - v) * Z[a, b] + u * (1 - v) * Z[a + 1, b] + (1 - u) * v * Z[a, b + 1] + u * v * Z[a + 1, b + 1] - lo) / (hi - lo), 0, 1); tone = lambda t: np.stack([np.interp(t, [q for q, _ in WARM], [c[m] for _, c in WARM]) for m in range(3)], -1).round().astype("uint8")
    image = lambda A, x, y, w, h: svg.add(f'<image x="{x}" y="{y}" width="{w}" height="{h}" preserveAspectRatio="none" href="data:image/png;base64,{base64.b64encode(P.png(A)).decode()}"/>')
    image(tone(z), x, y, w, h); P.light(svg, x, y, w, h, X, Y, "real part of −ln T", "imaginary part", (-0.5, 0, 0.5), ()); [P.text(svg, x - 7, Y(t) + 4, P.plain(t), SOFT, "end", 11.5) for t in (-0.2, 0, 0.2)]; delta = next(float(r["delta"]) for r in rows("center_pole.csv") if r["solution"] == "4" and float(r["D"]) == 4)
    svg.line(x, Y(0), x + w, Y(0), INK, 1.4); P.dot(svg, X(0), Y(0), INK, 3.8, 1); P.text(svg, x + 6, Y(0) - 6, "real time"); P.text(svg, X(0.07), Y(delta) + 4, "the rate is infinite"); P.text(svg, X(0.07), Y(-delta) + 4, "its mirror image")
    bar = x + w + 12; image(tone(np.linspace(1, 0, 3 * h)[:, None] * np.ones((1, 12))), bar, y, 9, h); P.text(svg, bar + 14, y - 10, "size of F", INK, "middle")
    for t in (3, 10, 30): v_ = y + h * (1 - (math.log10(t) - lo) / (hi - lo)); svg.line(bar + 9, v_, bar + 12, v_, P.PALE); P.text(svg, bar + 15, v_ + 4, str(t), SOFT, size=11.5)
    return svg, y + h + 40


def residue():
    """the residue against D at every state that can be read"""
    d = {}
    for r in rows("center_pole.csv") + rows("center_pole_sixth.csv"):
        if float(r["reach"]) >= 14 and float(r["strength_error"]) < 0.01: d.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["strength"]) / math.sqrt(float(r["D"]) - 1)))
    svg = P.sheet(P.COLUMN); x, y, w, h = 48, 10, 270, 170; X, Y = P.span(2.85, 11.3, x, x + w), P.span(0.28, 0.75, y + h, y); P.light(svg, x, y, w, h, X, Y, "dimension D of spacetime", "size of the residue", (3, 5, 7, 9, 11), (0.3, 0.5, 0.7)); P.line(svg, [(X(3 + i / 20), Y(1 / math.sqrt(2 + i / 20))) for i in range(164)], INK, 1.5)
    near = [(X(a), Y(b), k) for k in d for a, b in d[k]]; worst = [(X(a), Y(b), k) for k in d for a, b in [max(d[k], key=lambda q: abs(q[1] * math.sqrt(q[0] - 1) - 1))]]; shown = []
    for q in worst + sorted(near):      # the largest miss of each solution, then the solutions in turn where a place is free
        if q in worst[:6] and len(shown) < 6: shown.append(q); continue
        free = [p for p in near if abs(p[0] - q[0]) < 1.5 and abs(p[1] - q[1]) < 3]; p = min(free, key=lambda p: sum(u[2] == p[2] for u in shown))
        if all(math.dist(p[:2], u[:2]) >= 7.5 for u in shown): shown.append(p)
    for a, b, k in sorted(shown): P.dot(svg, a, b, P.COL[k], 3.4)
    P.text(svg, X(6.1), Y(0.45) - 4, "line: 1/√(D − 1)"); P.text(svg, x + w - 112, y + 14, "solution", SOFT)
    for k in range(1, 7): a, b = x + w - 106 + 19 * (k - 1), y + 30; P.dot(svg, a, b, P.COL[k], 3.6); P.text(svg, a, b + 17, str(k), P.COL[k], "middle", 13)
    return svg, y + h + 40


GROW, LEAST = 2 * (SQ3 - 1), 4e-6      # D = 4


def resting(k):
    """time after a reversal and 1 - |g| up to the next one"""
    h = WAVE[k][0][2]; p, _ = rate(k, 0, h); return h, [(t, 1 - abs(g)) for t, g in p if 0 < t < h]


def ahead(d):
    """time that the exact reversal needs from 1 - |g| = d to its zero on the slow side, D = 4"""
    clock = lambda g: math.log(1 + g) / (2 * (SQ3 - 1)) - math.log(1 - g) / (2 * (SQ3 + 1)) - math.log(SQ3 + g) / 2; return clock(0) - clock(d - 1)


def growing(k):
    """size at tau = 0 of the part that grows like e^(2 (sqrt 3 - 1) tau): the median over the solved 1 - |g| from 0.05 to 0.3, each carried back after the bend of the exact curve is taken out"""
    _, p = resting(k); low = min(p, key=lambda q: q[1])[0]; front = 1e-9 * math.exp(GROW * ahead(1e-9)); q = sorted(front * math.exp(-GROW * (t + ahead(d))) for t, d in p if 0.05 < d < 0.3 and t > low); return q[len(q) // 2]


def growth():
    """how far the rate is from a rest, D = 4, from one reversal to the next; dashed: the growing part carried back to the last reversal"""
    svg = P.sheet(P.COLUMN); x, y, w, h = 50, 34, 268, 150; X, Y = P.span(-0.15, 11.6, x, x + w), P.span(2e-8, 1, y + h, y, True); svg.add(f'<rect x="{x}" y="{Y(1 - REST):.1f}" width="{w}" height="{y + h - Y(1 - REST):.1f}" fill="{SHADE}"/>'); P.light(svg, x, y, w, h, X, Y, "time τ after the last reversal", "1 − |g|", (0, 2, 4, 6, 8, 10), (1, 1e-2, 1e-4, 1e-6), yfmt=lambda v: {1: "1", 1e-2: "10⁻²", 1e-4: "10⁻⁴", 1e-6: "10⁻⁶"}[v], left=38)
    for k in (2, 3, 4, 5, 6):
        half, p = resting(k); c = P.COL[k]; size = growing(k); P.line(svg, [(X(0), Y(size)), (X(half - 1.3), Y(size * math.exp(GROW * (half - 1.3))))], c, 1.5, "2 3"); part = []
        for t, d in p + [(half, 1)]:
            if d >= LEAST: part.append((X(t), Y(d)))
            elif part: P.line(svg, part, c, 2.4); part = []
        P.line(svg, part, c, 2.4); P.dot(svg, X(0), Y(size), c, 4.2, 1); P.text(svg, X(half), y - 7, str(k), c, "middle", 14)
    P.text(svg, x, 12, "next reversal of solution"); P.text(svg, x + w - 5, Y(1.1e-5), "rest: |g| > 0.9", INK, "end"); P.text(svg, x + w - 5, y + h - 20, "dots: size of the growing part", INK, "end"); P.text(svg, x + w - 5, y + h - 6, "at the last reversal", INK, "end"); return svg, y + h + 40


if __name__ == "__main__":
    CHECK = "--check" in sys.argv; args = [a for a in sys.argv[1:] if not a.startswith("--")]; out = Path(tempfile.mkdtemp()) if CHECK else Path(args[0]) if args else HERE; DRAW = dict(periods=periods, rest=rest, same=same, path=path, plane=plane, residue=residue, growth=growth)
    for name, draw in DRAW.items(): svg, high = draw(); (out / f"{name}.svg").write_text(re.sub(r"<style>.*?</style>\n?", "", svg.finish(high), flags=re.S), encoding="utf-8")      # without the rules for a dark browser, which know only some of the colors
    if CHECK:
        bad = [n for n in DRAW if not (HERE / f"{n}.svg").exists() or not P.same((out / f"{n}.svg").read_text(encoding="utf-8"), (HERE / f"{n}.svg").read_text(encoding="utf-8"))]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
    print("wrote", *DRAW)
