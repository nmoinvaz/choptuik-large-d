#!/usr/bin/env python3
"""The figures of the paper, as SVG at column width (360 px print at 3.4 in) or page width (760 px).  Colors: one per solution (hp/solution_colors.py); the exact reversal is black.
  rest.svg      the field of solution 4 on the past light cone at D = 4, and its rate: rests and reversals       solver/newmath/cone_waves.csv
  same.svg      the rate of solutions 1 to 6 at D = 4, one reversal of each on top of the other                  cone_waves.csv
  exact.svg     the exact reversal as a spacetime, and the rate along a light ray in it                          by formula
  speed.svg     how fast the rate changes against the rate itself, D = 4                                         cone_waves.csv
  area.svg      the area of one reversal against D, and its miss against the number of the solution              reversal.csv, center_pole_sixth.csv
  plane.svg     the rate at the center beside a reversal, for real and for complex time                          reversal_plane_curve.csv, reversal_plane.csv
  residue.svg   the residue against D                                                                            center_pole.csv, center_pole_sixth.csv
  scaled.svg    the reversal at the center for solutions 1 to 4, as solved and in units of the distance          center_pole_shape.csv, center_pole.csv
  peaks.svg     the distance times the two largest rates against D                                               center_pole.csv, center_pole_sixth.csv

    python3 plot_figures.py [OUTDIR] [--check]     --check draws into a temporary folder and compares"""
import csv
import math
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path[:0] = [str(ROOT / "hp")]
import data_graphs as G
from solution_colors import ramp

CHECK = "--check" in sys.argv; args = [a for a in sys.argv[1:] if not a.startswith("--")]; out = Path(tempfile.mkdtemp()) if CHECK else Path(args[0]) if args else HERE; NEW = "solver/newmath/"
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / NEW / f, newline="", encoding="utf-8") if x[0] != "#"))
COL = ramp([1, 2, 3, 4, 5]) | {6: G.SERIES[4]}; INK, SOFT = G.INK, G.INK_SOFT; X, W = 54, 294; tick = lambda v: f"{v:g}".replace("-", "−"); NICE, NICELOG = G.nice_ticks, G.nice_log_ticks
new = lambda w=360: G.Svg(w, surface="#ffffff")
line = lambda s, p, c, w=1.6, dash="": s.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"{dash} points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in p) + '"/>')
DASH = ' stroke-dasharray="5 3"'
def dots(s, p, c, r=2.8, hollow=False):
    for x, y in p: s.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{"#ffffff" if hollow else c}" stroke="{c if hollow else "#ffffff"}" stroke-width="{1.3 if hollow else 0.6}"/>')
def axes(s, x0, y0, w, h, xs, ys, xl, yl, xt=None, yt=None, **k):
    """the shared axes with the ticks given"""
    a = [xt, yt]; G.nice_ticks = lambda lo, hi, *q, **z: (xt if (lo, hi) == tuple(xs[:2]) and xt else yt if (lo, hi) == tuple(ys[:2]) and yt else NICE(lo, hi)); G.nice_log_ticks = lambda lo, hi: (xt if (lo, hi) == tuple(xs[:2]) and xt else yt if (lo, hi) == tuple(ys[:2]) and yt else NICELOG(lo, hi))
    r = G.axes(s, x0, y0, w, h, xs, ys, xl, yl, **({"xfmt": tick, "yfmt": tick} | k)); G.nice_ticks, G.nice_log_ticks = NICE, NICELOG; return r
def save(s, name, h): (out / name).write_text(s.finish(h), encoding="utf-8")
def arrow(s, p, q, c, size=5):
    w = math.atan2(q[1] - p[1], q[0] - p[0]); t = [(q[0] + size * math.cos(w + v), q[1] + size * math.sin(w + v)) for v in (0, 2.5, -2.5)]; s.add(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in t)}" fill="{c}"/>')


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

# 1 rests and reversals
p, h = rate(4, -3.2, 17); f, F = 0.0, []
for (a, b), (c, d) in zip(p, p[1:]): F.append((a, f)); f += (b + d) / 2 * (c - a)
m = (max(v for _, v in F) + min(v for _, v in F)) / 2; s = new(); xm, ym = axes(s, X, 20, W, 92, (-3.2, 17), (-5, 5), "time τ along the light cone", "field √2 φ", [0, 5, 10, 15], [-4, 0, 4])
line(s, [(xm(a), ym(b - m)) for a, b in F], COL[4], 2); Y2 = 20 + 92 + 58; xg, yg = axes(s, X, Y2, W, 92, (-3.2, 17), (-1.25, 1.25), "time τ along the light cone", "its rate g", [0, 5, 10, 15], [-1, 0, 1])
for k in range(-1, 3):
    a, b = max(-3.2, k * h + 1.3), min(17, (k + 1) * h - 1.3)
    if b > a: s.add(f'<rect x="{xg(a):.1f}" y="{Y2}" width="{xg(b) - xg(a):.1f}" height="92" fill="#e9e7e1"/>')
    if 0.9 * h < k * h < 17 or k == 0: [line(s, [(xm(k * h), u), (xm(k * h), v)], SOFT, 0.8, DASH) for u, v in ((20, 112), (Y2, Y2 + 92))]; s.text(xm(k * h), 14, "reversal", 11, INK, anchor="middle")
line(s, [(xg(a), yg(b)) for a, b in p], COL[4], 2); [s.text(xg((k + 0.5) * h), yg(0) + 4, "rest", 11, INK, anchor="middle") for k in (0, 1)]; save(s, "rest.svg", Y2 + 92 + 42)

# 2 one reversal of each solution
s = new(); xm, ym = axes(s, X, 12, W, 176, (-4, 4), (-1.15, 1.45), "time τ from the reversal", "rate g", [-4, -2, 0, 2, 4], [-1, 0, 1])
for k in (1, 2, 3, 4, 5, 6): q, _ = rate(k, -4, 4); line(s, [(xm(a), ym(b)) for a, b in q], COL[k], 1.6 if k < 6 else 4)
line(s, [(xm(a), ym(b)) for a, b in exact(2) if -4 <= a <= 4], INK, 1.2, DASH)
for k, x, y in ((1, 2.25, -0.62), (2, 2.75, 0.62)): s.text(xm(x), ym(y), f"solution {k}", 11, COL[k], anchor="middle")
s.text(xm(-3.9), ym(1.25), "solutions 3 to 6 lie on the exact curve (dashed)", 11, INK); save(s, "same.svg", 12 + 176 + 42)

# 3 the exact reversal
n, sq = 2, math.sqrt(3); s = new(760); w3, h3 = 300, 190; xm, ym = axes(s, 54, 26, w3, h3, (-3, 3), (-3, 3), "χ (outward to the right)", "time −θ", [-3, 0, 3], [-3, 0, 3]); s.text(54, 15, "the spacetime", 12, INK)
mix = lambda t: "#" + "".join(f"{round(a + (b - a) * t):02x}" for a, b in zip((0xf3, 0xd9, 0xc9), (0xc9, 0xdc, 0xf3)))
for i in range(60): c = -3 + (i + 0.5) / 10; g = -(1 + sq * math.tanh(c)) / (sq + math.tanh(c)); s.add(f'<rect x="{xm(c - 0.05):.1f}" y="26" width="{w3 / 60 + 0.4:.2f}" height="{h3}" fill="{mix((g + 1) / 2)}"/>')
for v in range(-9, 10):
    q = [(xm(-3 + i / 20), ym(-(v * 1.0 - math.log(math.cosh(-3 + i / 20))) / sq)) for i in range(121) if -3 <= -(v * 1.0 - math.log(math.cosh(-3 + i / 20))) / sq <= 3]
    if len(q) > 1: line(s, q, "#8d8a82", 0.8)
line(s, [(xm(2.9), ym(-2.9)), (xm(-2.7), ym(2.7))], INK, 2); arrow(s, (xm(-2.6), ym(2.6)), (xm(-2.8), ym(2.8)), INK, 7); s.text(xm(0.3), ym(0.55), "light falling in", 11, INK); s.text(xm(2.9), ym(2.6), "at rest, g = −1", 11, INK, anchor="end"); s.text(xm(-2.9), ym(-2.85), "at rest, g = +1", 11, INK)
xm, ym = axes(s, 440, 26, w3, h3, (-3, 3), (-1.15, 1.15), "time τ along the ray", "rate g", [-3, 0, 3], [-1, 0, 1]); s.text(440, 15, "what the ray meets", 12, INK); line(s, [(xm(a), ym(b)) for a, b in exact(2) if -3 <= a <= 3], INK, 2); save(s, "exact.svg", 26 + h3 + 42)

# 4 speed against rate
s = new(); xm, ym = axes(s, X, 12, W, 176, (-1.05, 1.05), (-0.15, 2.9), "rate g", "its change dg/dτ", [-1, 0, 1], [0, 1, 2])
line(s, [(xm(-1 + i / 100), ym((1 - (-1 + i / 100) ** 2) * (sq - 1 + i / 100))) for i in range(201)], INK, 1.6)
for k in (1, 2, 3, 4, 6):
    q, h = rate(k, -min(2.5, 0.49 * WAVE[k][0][2]), min(2.5, 0.49 * WAVE[k][0][2])); sp = [(b, (d - a_) / (c - a)) for (a, a_), (_, b), (c, d) in zip(q, q[1:], q[2:])]; keep, last = [], (9, 9)
    for b, v in sp:
        if math.hypot((b - last[0]) * 140, (v - last[1]) * 73) > (9 if k < 6 else 13) and v > -0.1: keep.append((xm(b), ym(v))); last = (b, v)
    dots(s, keep, COL[k], 2.6 if k < 6 else 3.2)
for i, k in enumerate((1, 2, 3, 4, 6)): dots(s, [(X + 12 + 92 * (i % 3), 26 + 15 * (i // 3))], COL[k], 3.2); s.text(X + 20 + 92 * (i % 3), 30 + 15 * (i // 3), f"solution {k}", 11, INK)
line(s, [(X + 190, 41), (X + 206, 41)], INK, 1.6); s.text(X + 212, 45, "exact", 11, INK); save(s, "speed.svg", 12 + 176 + 42)

# 5 area
area = lambda D: 2 * math.atanh(1 / math.sqrt(D - 1)); AR = {}
for r in rows("reversal.csv"):
    if r["kind"] == "rt" and r["w"] and r["solution"] != "1": AR[int(r["solution"]), round(float(r["D"]), 4)] = float(r["w"])
for r in rows("center_pole_sixth.csv"): AR[int(r["solution"]), round(float(r["D"]), 4)] = float(r["area"])
s = new(); xm, ym = axes(s, X, 12, W, 150, (3, 8.2), (0.7, 2.1), "dimension D", "area w of one reversal", [3, 4, 5, 6, 7, 8], [1, 1.5, 2]); line(s, [(xm(3.06 + i / 50), ym(area(3.06 + i / 50))) for i in range(258) if area(3.06 + i / 50) < 2.1], INK, 1.4)
for k in (2, 3, 4, 5, 6): dots(s, [(xm(D), ym(v)) for (a, D), v in sorted(AR.items()) if a == k and D <= 8.2 and v < 2.1], COL[k], 3)
for i, k in enumerate((2, 3, 4, 5, 6)): dots(s, [(X + W - 74, 24 + 15 * i)], COL[k], 3.2); s.text(X + W - 66, 28 + 15 * i, f"solution {k}", 11, INK)
Y2 = 12 + 150 + 58; xm, ym = axes(s, X, Y2, W, 120, (1.6, 6.4), (2e-6, 4e-2, "log"), "number k of the solution", "distance from the exact area", [2, 3, 4, 5, 6], [1e-5, 1e-4, 1e-3, 1e-2], yfmt=lambda v: {1e-5: "10⁻⁵", 1e-4: "10⁻⁴", 1e-3: "10⁻³", 1e-2: "10⁻²"}.get(v, ""))
q = [(k, abs(AR[k, 4.0] - area(4))) for k in (2, 3, 4, 5, 6)]; line(s, [(xm(a), ym(b)) for a, b in q], SOFT, 1); [dots(s, [(xm(a), ym(b))], COL[a], 4) for a, b in q]; s.text(xm(4.3), ym(6e-3), "D = 4", 11, INK); save(s, "area.svg", Y2 + 120 + 42)

# 6 complex time
C = [(float(r["x"]), float(r["rate"])) for r in rows("reversal_plane_curve.csv")]; s = new(); xm, ym = axes(s, X, 12, W, 88, (-0.6, 0.6), (-5.5, 5.5), "real time, ln T", "rate F", [-0.5, 0, 0.5], [-4, 0, 4]); s.line(X, ym(0), X + W, ym(0), SOFT, 0.8); line(s, [(xm(a), ym(b)) for a, b in C if abs(a) <= 0.6], COL[4], 2); dots(s, [(xm(0), ym(0))], INK, 3.4)
Y2 = 12 + 88 + 56; xm, ym = axes(s, X, Y2, W, 147, (-0.6, 0.6), (-0.3, 0.3), "real part of ln T", "imaginary part", [-0.5, 0, 0.5], [-0.2, 0, 0.2]); stops = ((0.0, (0x24, 0x1f, 0x4d)), (0.35, (0x7b, 0x2f, 0x6e)), (0.65, (0xd9, 0x5f, 0x45)), (0.85, (0xf3, 0xb1, 0x5a)), (1.0, (0xfd, 0xf3, 0xc8)))
def heat(v):
    v = min(max((v + 0.4) / 2.0, 0), 1); (a, p0), (b, p1) = next((u, w) for u, w in zip(stops, stops[1:]) if v <= w[0]); t = (v - a) / (b - a); return "#" + "".join(f"{round(i + (j - i) * t):02x}" for i, j in zip(p0, p1))
for r in rows("reversal_plane.csv"):
    a, b = float(r["x"]), float(r["y"]); x0, x1, y0, y1 = max(xm(a - 0.0075), X), min(xm(a + 0.0075), X + W), max(ym(b + 0.005), Y2), min(ym(b - 0.005), Y2 + 147); s.add(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{x1 - x0 + 0.7:.1f}" height="{y1 - y0 + 0.7:.1f}" fill="{heat(float(r["log10_rate"]))}"/>')
s.line(X, ym(0), X + W, ym(0), "#ffffff", 1.4); dots(s, [(xm(0), ym(0))], INK, 3.4); s.text(X + 6, ym(0) - 5, "real time", 11, "#ffffff"); s.text(xm(0.07), ym(0.165) + 4, "singularity", 11, "#ffffff"); s.text(xm(0.07), ym(-0.165) + 4, "its mirror image", 11, "#ffffff"); save(s, "plane.svg", Y2 + 147 + 42)

# 7 residue, 8 shapes, 9 peaks
PO = [(int(r["solution"]), float(r["D"]), float(r["strength"]), float(r["K_s"]), float(r["delta"]), float(r["reach"]) if float(r["strength_error"]) < 0.01 else 0.0) for r in rows("center_pole.csv") + rows("center_pole_sixth.csv")]
s = new(); xm, ym = axes(s, X, 12, W, 160, (3, 11.3), (0.28, 0.74), "dimension D", "residue of the rate F", [3, 5, 7, 9, 11], [0.3, 0.5, 0.7]); line(s, [(xm(3 + i / 20), ym(1 / math.sqrt(2 + i / 20))) for i in range(167)], INK, 1.4)
for k in (1, 2, 3, 4, 5, 6): dots(s, [(xm(D), ym(v / math.sqrt(D - 1))) for a, D, v, _, _, t in PO if a == k and t >= 14], COL[k], 3)
for i, k in enumerate((1, 2, 3, 4, 5, 6)): dots(s, [(X + W - 74, 24 + 15 * i)], COL[k], 3.2); s.text(X + W - 66, 28 + 15 * i, f"solution {k}", 11, INK)
s.text(xm(3.2), ym(0.33), "line: 1/√(D − 1), derived", 11, INK); save(s, "residue.svg", 12 + 160 + 42)
SH = {}
for r in rows("center_pole_shape.csv"):
    if r["kind"] == "scaled" and r["D"] == "4.0": SH.setdefault(int(r["solution"]), []).append((float(r["x"]), float(r["y"])))
DE = {a: d for a, D, _, _, d, _ in PO if D == 4 and a < 5}; s = new(); Wh = 124
xm, ym = axes(s, X, 24, Wh, 150, (-0.8, 0.8), (-5.2, 5.2), "ln T", "rate F", [-0.5, 0, 0.5], [-4, 0, 4]); s.text(X + Wh / 2, 15, "as solved", 11, INK, anchor="middle")
for k in (1, 2, 3, 4): line(s, [(xm(a * DE[k]), ym(b / DE[k] / math.sqrt(3))) for a, b in SH[k] if abs(a * DE[k]) <= 0.8], COL[k], 1.5)
xm, ym = axes(s, X + Wh + 46, 24, Wh, 150, (-5, 5), (-1.6, 1.6), "ln T / δ", "√(D − 1) δ F", [-4, 0, 4], [-1, 0, 1]); s.text(X + Wh + 46 + Wh / 2, 15, "in units of δ", 11, INK, anchor="middle")
for k in (1, 2, 3, 4): line(s, [(xm(a), ym(b)) for a, b in SH[k] if abs(a) <= 5], COL[k], 1.5)
save(s, "scaled.svg", 24 + 150 + 42)
s = new(); xm, ym = axes(s, X, 12, W, 150, (3, 10.3), (0.95, 1.4), "dimension D", "√(D − 1) δ √(F₊F₋)", [3, 4, 6, 8, 10], [1, 1.2, 1.4])
for k in (1, 2, 3, 4, 5, 6): dots(s, [(xm(D), ym(v)) for a, D, _, v, _, t in PO if a == k and D <= 10.3], COL[k], 3)
for i, k in enumerate((1, 2, 3, 4, 5, 6)): dots(s, [(X + W - 74, 70 + 15 * i)], COL[k], 3.2); s.text(X + W - 66, 74 + 15 * i, f"solution {k}", 11, INK)
save(s, "peaks.svg", 12 + 150 + 42)
if CHECK:
    bad = [f.name for f in out.glob("*.svg") if f.read_text(encoding="utf-8") != (HERE / f.name).read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *sorted(f.name for f in out.glob("*.svg")))
