#!/usr/bin/env python3
"""curve.svg: Choptuik's solution at D = infinity as a curve in the plane dX^2 - dT^2, from the harmonics of its field at the center
(solver/inner_conv/data/ladder_inf_center.csv).  The field is the rapidity of the tangent, the proper time left is the length to the end
point.  Left: one period and the rest.  Right: the box, enlarged by e^Delta.  Column width: 360 px print at 3.4 in.

    python3 plot_curve.py [OUT.svg] [--check] [--mutate=scale]     --check exits 1 when curve.svg is not current or the enlarged curve is not the first"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "hp"))
import data_graphs as G
from solution_colors import ramp

args = [a for a in sys.argv[1:] if not a.startswith("--")]
rows = [r for r in csv.DictReader(open(ROOT / "solver/inner_conv/data/ladder_inf_center.csv")) if r["solution"] == "1"]
omega = float(rows[0]["omega"])
wave = [(int(r["harmonic"]), complex(float(r["re"]), float(r["im"]))) for r in rows]
period = 2 * math.pi / omega
STEPS, LAST = 400, 9                                                # steps in a period, periods followed


def phi(tau):
    return sum((z * complex(math.cos(k * omega * tau), math.sin(k * omega * tau))).real for k, z in wave)


step = period / STEPS
one = [phi(-0.27 + j * step) for j in range(STEPS)]
X, T, curve = 0.0, 0.0, [(0.0, 0.0)]
for j in range(LAST * STEPS, 0, -1):                                # from the end point outward, trapezoids in tau
    a, b = ((math.cosh(one[i % STEPS]) * math.exp(0.27 - i * step), math.sinh(one[i % STEPS]) * math.exp(0.27 - i * step)) for i in (j, j - 1))
    X, T = X - (a[0] + b[0]) / 2 * step, T - (a[1] + b[1]) / 2 * step
    curve.append((X, T))
curve.reverse()
scale = math.exp(period) * (1.01 if "--mutate=scale" in sys.argv else 1)
miss = max(max(abs(scale * p[0] - q[0]), abs(scale * p[1] - q[1])) for p, q in zip(curve[STEPS:], curve))
svg = G.Svg(360, surface="#ffffff")
plain = G.nice_ticks
for x0, s, word in ((54, 1.0, "the curve"), (238, math.exp(period), "the box, enlarged")):
    G.nice_ticks = lambda lo, hi, *a, **k: [-1.5 / s, -1 / s, -0.5 / s, 0] if hi < 0.3 / s else [-0.3 / s, 0, 0.3 / s]
    name = lambda v: f"{v * s:.1f}".replace("-", "−").replace("0.0", "0")
    xm, ym = G.axes(svg, x0, 24, 116, 120, (-1.78 / s, 0.12 / s), (-0.4 / s, 0.4 / s), "X" if s == 1 else "5.18 X", "T" if s == 1 else "5.18 T", xfmt=name, yfmt=name)
    svg.text(x0 + 58, 15, word, 11, G.INK, anchor="middle")
    svg.add(f'<polyline fill="none" stroke="{ramp([1, 2, 3])[1]}" stroke-width="1.7" points="' + " ".join(f"{xm(a):.2f},{ym(b):.2f}" for a, b in curve if a >= -1.78 / s) + '"/>')
    if s == 1:
        a, b, t = xm(-1.78 / scale), xm(0.12 / scale), 0.4 / scale
        svg.add(f'<rect x="{a:.1f}" y="{ym(t):.1f}" width="{b - a:.1f}" height="{ym(-t) - ym(t):.1f}" fill="none" stroke="{G.INK}" stroke-width="0.9"/>')
    svg.add(f'<circle cx="{xm(0):.1f}" cy="{ym(0):.1f}" r="2.8" fill="{G.SERIES[1]}"/>')
G.nice_ticks = plain
text = svg.finish(24 + 120 + 42)
print(f"period {period:.12f}, enlarged by {scale:.6f} the curve meets itself within {miss:.1e}")
if "--check" in sys.argv or "--mutate=scale" in sys.argv:
    ok = miss < 1e-4 and (HERE / "curve.svg").read_text(encoding="utf-8") == text
    print("PASS" if ok else "FAIL")
    sys.exit(not ok)
Path(args[0] if args else HERE / "curve.svg").write_text(text, encoding="utf-8")
