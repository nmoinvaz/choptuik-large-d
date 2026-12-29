#!/usr/bin/env python3
"""data/cauchy_horizon.svg from data/cauchy_horizon.csv: the exponent at the Cauchy horizon and the wave that runs along it, against D, for every solution.
The waves of a filled dot's two finest grids in time agree to 1e-3; a hollow one has one grid so far. A run counts only if the equation it leaves out holds to 1e-9 and its
highest harmonics stay below 1e-5 of the first: too few digits show up there first. The run magnifies what the start's highest harmonics lack, more so at larger D, and two
grids from one start share that error: above D = 50 a dimension of solutions 4 and up counts only when starts with two numbers of harmonics agree to 1e-3. `table` prints the note's table and writes nothing; `--mutate=noise` lets every run count."""
import collections
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import GRID, INK, INK_SOFT, SERIES, SURFACE, Svg, caption, footnote, marker  # noqa: E402

NOISE = "--mutate=noise" in sys.argv
grids = collections.defaultdict(dict)
for r in csv.DictReader(open(os.path.join(HERE, "data", "cauchy_horizon.csv"))):
    if NOISE or float(r["constraint"]) < 1e-9 and float(r["p_tail"]) < 1e-5 * float(r["p1"]):
        at = grids[int(r["solution"]), float(r["D"])]
        k = int(r["harmonics"] or 0), int(r["M"])
        if k not in at or int(r["bits"]) > at[k][0]:
            at[k] = int(r["bits"]), 1 + float(r["eps"]), math.sqrt(float(r["two_p2"])), float(r["Delta"])


def agree(v, last=2):
    """the waves of the last finest runs, 0 for all runs"""
    return max(abs(v[k][2] / v[max(v)][2] - 1) for k in sorted(v)[-last:]) < 1e-3


grids = {k: v for k, v in grids.items() if NOISE or k[0] < 4 or k[1] < 50 or len({h for h, _ in v if h}) > 1 and agree(v, 0)}
sols = collections.defaultdict(list)
for (sol, D), v in sorted(grids.items()):
    _, power, wave, echo = v[max(v)]
    sols[sol].append((D, power, wave, len(v) > 1 and agree(v), echo))
COLOR = [*SERIES, INK]
CUT = 2.5  # the wave over exp(-2 pi^2/echo) is steady for longer echoes, solution 1 below D 4 left out
ratio = sorted(wave / math.exp(-2 * math.pi ** 2 / echo) for sol, v in sols.items() for D, _, wave, _, echo in v if echo > CUT and (sol > 1 or D >= 4))
FACTOR = ratio[len(ratio) // 2]
if "table" in sys.argv:
    print(f"wave / exp(-2 pi^2/echo) for echoes above {CUT}: median {FACTOR:.3f}, {ratio[0]:.3f} to {ratio[-1]:.3f}, {len(ratio)} dimensions\n")
    print("| solution | D | dimensions | two runs agree | smallest wave, at D | largest wave, at D |\n|---|---|---|---|---|---|")
    for sol, v in sorted(sols.items()):
        small, large = min(v, key=lambda q: q[2]), max(v, key=lambda q: q[2])
        print(f"| {sol} | {v[0][0]:g} to {v[-1][0]:g} | {len(v)} | {sum(q[3] for q in v)} | {small[2]:.3g}, {small[0]:g} | {large[2]:.3g}, {large[0]:g} |")
    sys.exit(0)

W, x0, w = 860, 84, 720
svg = Svg(W)
lo, hi = math.log(1.0), math.log(168.0)
X = lambda D: x0 + w * (math.log(D - 2) - lo) / (hi - lo)  # noqa: E731


def frame(y, h, ylab, ticks, Y):
    for D in (3, 3.5, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 150):
        svg.line(X(D), y, X(D), y + h, GRID)
        svg.text(X(D), y + h + 17, f"{D:g}", size=11, anchor="middle", tabular=True)
    for v, lab in ticks:
        svg.line(x0, Y(v), x0 + w, Y(v), GRID)
        svg.text(x0 - 8, Y(v) + 4, lab, size=11, anchor="end", tabular=True)
    svg.text(x0 + w / 2, y + h + 38, "dimension of spacetime D", fill=INK, anchor="middle")
    svg.add(f'<text x="26" y="{y + h / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 26 {y + h / 2:.0f})">{ylab}</text>')


y, h = 74, 290
caption(svg, 16, 28, "How smooth the scalar field is at the Cauchy horizon", "The field there is a smooth part plus a part that goes like (distance to the horizon) to the power 1 + ε.")
Y = lambda v: y + h * (math.log(110) - math.log(v)) / (math.log(110) - math.log(0.42))  # noqa: E731
svg.add(f'<rect x="{x0}" y="{Y(1):.1f}" width="{w}" height="{y + h - Y(1):.1f}" fill="{GRID}" fill-opacity="0.55"/>')
frame(y, h, "power 1 + ε", [(0.5, "0.5"), (1, "1"), (2, "2"), (5, "5"), (10, "10"), (20, "20"), (50, "50"), (100, "100")], Y)
svg.line(x0, Y(1), x0 + w, Y(1), INK_SOFT)
svg.line(X(3), Y(0.5), X(168), Y(83), SERIES[9])
for sol, v in sorted(sols.items(), reverse=True):
    for D, power, *_ in v:
        marker(svg, "circle", X(D), Y(power), COLOR[sol - 1], f"solution {sol}, D {D:g}: 1 + ε = {power:.10f}")
svg.text(X(3.12), Y(48), "1 + ε = (D − 2) / (2 (1 − x))", size=17, fill=INK, weight=700)
svg.text(X(3.12), Y(48) + 19, "x: the mean over an echo of the squared wave on the horizon (below)", size=12, fill=INK_SOFT)
n = sum(len(v) for v in sols.values())
svg.text(X(3.12), Y(48) + 36, f"dots: this formula at the x of {n} solves, solutions {min(sols)} to {max(sols)}; line: x = 0", size=12, fill=INK_SOFT)
svg.text(X(9), Y(0.74), "D < 4: the slope across the horizon grows without bound", size=12, fill=INK)
svg.text(X(9), Y(1.32), "D ≥ 4: the slope stays finite", size=12, fill=INK)

y2, h2 = y + h + 118, 430
caption(svg, 16, y2 - 44, "The wave that runs along the horizon", "The square root of x: the size of the field's slope along the horizon itself. Numbers name the solutions.")
top, bot = math.log10(0.2), math.log10(6e-6)
Y2 = lambda v: y2 + h2 * (top - math.log10(v)) / (top - bot)  # noqa: E731
frame(y2, h2, "size of the wave", [(1e-5, "10⁻⁵"), (1e-4, "10⁻⁴"), (1e-3, "10⁻³"), (1e-2, "10⁻²"), (1e-1, "10⁻¹")], Y2)
for sol, v in sols.items():
    svg.add('<path d="M' + "L".join(f"{X(p[0]):.1f} {Y2(p[2]):.1f}" for p in v) + f'" stroke="{COLOR[sol - 1]}" stroke-width="1.5" fill="none"/>')
for sol, v in sorted(sols.items(), reverse=True):
    for D, _, a, done, _ in v:
        marker(svg, "circle", X(D), Y2(a), COLOR[sol - 1], f"solution {sol}, D {D:g}: {a:.4e}, {'two runs agree' if done else 'one run'}")
        if not done:
            svg.add(f'<circle cx="{X(D):.1f}" cy="{Y2(a):.1f}" r="2.6" fill="{SURFACE}"/>')
taken = [(X(D) - 6, Y2(a) - 6, X(D) + 6, Y2(a) + 6) for v in sols.values() for D, _, a, *_ in v]
for v in sols.values():
    for (D, _, a, *_), (E, _, b, *_) in zip(v, v[1:]):
        for i in range(1, 12):
            px, py = X(D) + (X(E) - X(D)) * i / 12, Y2(a) + (Y2(b) - Y2(a)) * i / 12
            taken.append((px - 2, py - 2, px + 2, py + 2))
taken.append((0, y2, x0 + 2, y2 + h2))
for sol, v in sorted(sols.items()):
    D, _, a, *_ = v[0]
    wide = 9 * len(str(sol))
    boxes = [(X(D) + dx - wide / 2, Y2(a) + dy - 7, X(D) + dx + wide / 2, Y2(a) + dy + 7) for dx, dy in ((-14, -10), (-14, 12), (0, -17), (14, -12), (16, 2), (0, 19), (14, 14), (22, -16), (26, 0), (30, -24), (-24, 0))]
    b = min(boxes, key=lambda q: sum(max(0, min(q[2], k[2]) - max(q[0], k[0])) * max(0, min(q[3], k[3]) - max(q[1], k[1])) for k in taken))
    taken.append(b)
    svg.text((b[0] + b[2]) / 2, b[3] - 2, str(sol), size=15, fill=COLOR[sol - 1], anchor="middle", weight=700)
svg.text(x0 + w - 8, y2 + 20, "filled: two runs agree", size=12, fill=INK_SOFT, anchor="end")
svg.text(x0 + w - 8, y2 + 37, "hollow: one run so far", size=12, fill=INK_SOFT, anchor="end")

y3, h3 = y2 + h2 + 118, 360
caption(svg, 16, y3 - 44, "The same waves against the length of the echo", f"The longer the echo, the larger the wave. Above an echo of {CUT} all solutions follow one curve; only solution 1 leaves it, near D = 3.")
Y3 = lambda v: y3 + h3 * (top - math.log10(v)) / (top - bot)  # noqa: E731
E0, E1 = math.log(1.55), math.log(16)
X3 = lambda d: x0 + w * (math.log(d) - E0) / (E1 - E0)  # noqa: E731
law = lambda d: FACTOR * math.exp(-2 * math.pi ** 2 / d)  # noqa: E731
for d in (2, 3, 4, 5, 6, 8, 10, 15):
    svg.line(X3(d), y3, X3(d), y3 + h3, GRID)
    svg.text(X3(d), y3 + h3 + 17, f"{d:g}", size=11, anchor="middle", tabular=True)
for q, lab in [(1e-5, "10⁻⁵"), (1e-4, "10⁻⁴"), (1e-3, "10⁻³"), (1e-2, "10⁻²"), (1e-1, "10⁻¹")]:
    svg.line(x0, Y3(q), x0 + w, Y3(q), GRID)
    svg.text(x0 - 8, Y3(q) + 4, lab, size=11, anchor="end", tabular=True)
svg.text(x0 + w / 2, y3 + h3 + 38, "length of the echo Δ", fill=INK, anchor="middle")
svg.add(f'<text x="26" y="{y3 + h3 / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 26 {y3 + h3 / 2:.0f})">size of the wave</text>')
span = [1.77 * (15.4 / 1.77) ** (i / 60) for i in range(61)]
svg.add('<path d="M' + "L".join(f"{X3(d):.1f} {Y3(law(d)):.1f}" for d in span) + f'" stroke="{INK_SOFT}" stroke-width="1.5" fill="none"/>')
for sol, v in sorted(sols.items(), reverse=True):
    svg.add('<path d="M' + "L".join(f"{X3(p[4]):.1f} {Y3(p[2]):.1f}" for p in v) + f'" stroke="{COLOR[sol - 1]}" stroke-width="1" stroke-opacity="0.5" fill="none"/>')
for sol, v in sorted(sols.items(), reverse=True):
    for D, _, a, done, d in v:
        marker(svg, "circle", X3(d), Y3(a), COLOR[sol - 1], f"solution {sol}, D {D:g}, echo {d:.4f}: {a:.4e}, {a / law(d):.2f} of the line")
        if not done:
            svg.add(f'<circle cx="{X3(d):.1f}" cy="{Y3(a):.1f}" r="2.6" fill="{SURFACE}"/>')
svg.text(X3(5.2), Y3(1.1e-3), f"line: {FACTOR:.2f} exp(−2π² / echo), a fit with one number", size=12, fill=INK_SOFT)
svg.text(X3(5.2), Y3(1.1e-3) + 17, f"{len(ratio)} dots lie within {ratio[0] / FACTOR - 1:+.0%} and {ratio[-1] / FACTOR - 1:+.0%} of it".replace("-", "−"), size=12, fill=INK_SOFT)
svg.text(X3(2.86), Y3(6.5e-5), "solution 1 below D = 3.8", size=12, fill=COLOR[0])
svg.text(X3(1.6), Y3(2.3e-4), "D above about 30", size=12, fill=INK_SOFT)
at = X3(5.2)
svg.text(at, Y3(1.7e-4), "solutions", size=12, fill=INK)
at += 64
for sol in sorted(sols):
    svg.text(at, Y3(1.7e-4), str(sol), size=14, fill=COLOR[sol - 1], weight=700)
    at += 13 + 9 * len(str(sol))
end = footnote(svg, ["solver/cauchy/data/cauchy_horizon.csv; dimensions solved for solutions 1, 2, …: " + ", ".join(str(len(v)) for _, v in sorted(sols.items()))], None, [], y3 + h3 + 62, "https://github.com/nmoinvaz/choptuik-large-d")
out = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else os.path.join(HERE, "data", "cauchy_horizon.svg")
open(out, "w").write(svg.finish(end))
for sol, v in sorted(sols.items()):
    print(f"solution {sol}: {len(v)} dimensions, {sum(p[3] for p in v)} with two runs that agree, D {v[0][0]:g} to {v[-1][0]:g}, wave {min(p[2] for p in v):.2e} to {max(p[2] for p in v):.2e}")
