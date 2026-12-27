#!/usr/bin/env python3
"""The first solution in every dimension solved: the README's first graph.

    python3 hp/plot_whole_range.py [--out=hp/data/whole_range.svg]

Panels over one axis, log(D - 3): the echo period, the critical exponent, the error of each period, and the ranges of the solvers, fits and proofs.
Below them the distances of both quantities from their limits, on logarithmic axes from D = 10 up.
Reads solutions_all_D.csv (solution 1, best = 1) and gamma_all.csv (the row with most harmonics at each D).  A point of rt_values.csv without an
error gets the change of its period between its two finest grids in time.  Dots of one color on the same half pixel are drawn once.
Prints the numbers it labels.  Standard library only."""
import csv
import math
import os
import sys
from decimal import Decimal

HP = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HP)
from data_graphs import GRID, INK, INK_SOFT, SERIES, SURFACE, Svg, caption, esc, footnote  # noqa: E402

COLOR = {"Choptuik": SERIES[0], "Gundlach": SERIES[1], "RT": SERIES[2]}
NAME = {"Choptuik": "Choptuik's equations", "Gundlach": "Gundlach's equations", "RT": "Reiterer and Trubowitz's equations"}
FIT = SERIES[3]
PROOF = SERIES[6]
TICKS = [(3.00001, "3.00001"), (3.0001, "3.0001"), (3.001, "3.001"), (3.01, "3.01"), (3.1, "3.1"), (4, "4"), (6, "6"), (10, "10"), (30, "30"),
         (100, "100"), (1000, "1,000"), (10000, "10,000"), (100000, "100,000")]
AREAS = [("close to D = 3", 3.0000040, 3.01), ("the peak", 3.01, 10), ("the fall", 10, 100), ("large D", 100, 160000)]
W, X0, WIDE = 900, 78, 724
LO, HI = math.log10(4e-6), math.log10(1.6e5)
INF = X0 + WIDE + 40
LIMIT = {"Delta": 1.6438937451253575, "gamma": 0.5}
# leading terms at large n = D - 2, README "The formula"
SLOPE = {"Delta": 10.37, "gamma": 0.758}


def X(d): return INF if d == math.inf else X0 + WIDE * (math.log10(d - 3) - LO) / (HI - LO)


def grid_steps():
    """D as printed in the table: the change of the period between the two finest grids of the Reiterer-Trubowitz solver"""
    runs = {}
    with open(os.path.join(HP, "..", "solver", "rt", "data", "rt_values.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["solution"] == "1": runs.setdefault(float(r["D"]), {})[int(r["M"])] = Decimal(r["Delta"])
    return {d: float(abs(v[max(v)] - v[sorted(v)[-2]])) for d, v in runs.items() if len(v) > 1}


def read():
    steps = grid_steps()
    with open(os.path.join(HP, "data", "solutions_all_D.csv"), encoding="utf-8") as f: rows = [r for r in csv.DictReader(f) if r["solution"] == "1" and r["best"] == "1"]
    period = []
    for r in rows:
        if r["D"] == "inf" or r["method"] == "fit": continue
        period.append((float(r["D"]), float(r["Delta"]), r["method"].split()[0], float(r["error"]) if r["error"] else steps.get(float(r["D"])), r["grade"] == "solved"))
    best = {}
    with open(os.path.join(HP, "data", "gamma_all.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            d, m = float(r["D"]), int(r["M"])
            if d not in best or m > best[d][0]: best[d] = (m, float(r["gamma"]))
    return sorted(period), sorted((d, g) for d, (_, g) in best.items())


DRAWN = set()


def dot(svg, x, y, color, tip, solid=True, r=2.6):
    x, y = round(2 * x) / 2, round(2 * y) / 2
    if (x, y, color, solid) in DRAWN: return
    DRAWN.add((x, y, color, solid))
    svg.add(f'<circle cx="{x:g}" cy="{y:g}" r="{r}" fill="{color if solid else SURFACE}" stroke="{color}" stroke-width="{0.2 if solid else 1.1}"><title>{esc(tip)}</title></circle>')


def dashed(svg, x1, y1, x2, y2, color=INK_SOFT): svg.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="1.2" stroke-dasharray="5 4"/>')


def upright(svg, y, text): svg.add(f'<text x="18" y="{y:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 18 {y:.0f})">{text}</text>')


def shade(svg, top, bottom, names):
    for i, (name, a, b) in enumerate(AREAS):
        if i % 2 == 0: svg.add(f'<rect x="{X(a):.1f}" y="{top}" width="{X(b) - X(a):.1f}" height="{bottom - top}" fill="{INK_SOFT}" fill-opacity="0.09"/>')
        if names: svg.text((X(a) + X(b)) / 2, top - 7, name, size=12, fill=INK, anchor="middle", weight="bold")


def frame(svg, top, bottom, ticks, Y, fmt, labels):
    for d, lab in TICKS:
        svg.line(X(d), top, X(d), bottom, GRID)
        if labels: svg.text(X(d), bottom + 16, lab, size=11, anchor="middle", tabular=True)
    for v in ticks: svg.line(X0, Y(v), INF, Y(v), GRID); svg.text(X0 - 8, Y(v) + 4, fmt(v), size=11, anchor="end", tabular=True)
    svg.line(X0, top, X0, bottom, INK_SOFT); svg.line(X0, bottom, INF, bottom, INK_SOFT)
    if labels: svg.text(INF, bottom + 17, "∞", size=14, anchor="middle"); svg.text(X0 + WIDE / 2, bottom + 36, "spacetime dimension D", size=12, fill=INK, anchor="middle")


def far(svg, x, y, w, h, pts, key, title, ylab, lo):
    """distance from the limit against D, both logarithmic, with the leading term as a dashed line"""
    x_of = lambda d: x + w * (math.log10(d) - 1) / 4; top = 0  # noqa: E731
    Y = lambda v: y + h * (top - math.log10(v)) / (top - lo)  # noqa: E731
    svg.text(x - 40, y - 14, title, size=13, fill=INK, weight="bold")
    for k in range(5): svg.line(x_of(10 ** (k + 1)), y, x_of(10 ** (k + 1)), y + h, GRID); svg.text(x_of(10 ** (k + 1)), y + h + 16, f"{10 ** (k + 1):,}", size=11, anchor="middle", tabular=True)
    for k in range(lo, 1): svg.line(x, Y(10.0 ** k), x + w, Y(10.0 ** k), GRID); svg.text(x - 7, Y(10.0 ** k) + 4, f"{10.0 ** k:g}" if k > -5 else "0.00001", size=11, anchor="end", tabular=True)
    svg.line(x, y, x, y + h, INK_SOFT); svg.line(x, y + h, x + w, y + h, INK_SOFT)
    dashed(svg, x_of(10), Y(SLOPE[key] / 8), x_of(1e5), Y(SLOPE[key] / 99998))
    for d, v, m in pts:
        if d >= 10: dot(svg, x_of(d), Y(abs(v - LIMIT[key])), COLOR[m], f"D {d:g}: {abs(v - LIMIT[key]):.4g} from the limit")
    svg.text(x_of(700), Y(SLOPE[key] / 700) - 16, ylab, size=12, fill=INK)
    svg.text(x + w / 2, y + h + 34, "spacetime dimension D", size=12, fill=INK, anchor="middle")
    return y + h + 40


def main(argv):
    out = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), os.path.join(HP, "data", "whole_range.svg"))
    period, gamma = read(); svg = Svg(W); solved = [p for p in period if p[4]]; assert period[-1][0] == 100000
    y = caption(svg, 16, 26, f"Choptuik's solution, solved from D = {period[0][0]:.7f} to 100,000",
                "The echo period, the critical exponent and what is known where. The scale stretches the range near D = 3 and squeezes large D.")
    cx = 24
    for m in ("RT", "Choptuik", "Gundlach"):
        svg.add(f'<circle cx="{cx}" cy="{y + 2}" r="5" fill="{COLOR[m]}"/>'); label = f"{NAME[m]}: {sum(p[2] == m for p in period):,}"; svg.text(cx + 10, y + 6, label, size=12, fill=INK); cx += 34 + 6.3 * len(label)
    svg.add(f'<circle cx="{cx}" cy="{y + 2}" r="4" fill="{SURFACE}" stroke="{INK_SOFT}" stroke-width="1.3"/>'); svg.text(cx + 10, y + 6, "not final", size=12, fill=INK)

    top, h = y + 46, 220; Y = lambda v: top + h * (3.75 - v) / (3.75 - 1.5)  # noqa: E731
    shade(svg, top, top + h, True); frame(svg, top, top + h, (1.5, 2, 2.5, 3, 3.5), Y, lambda v: f"{v:g}", False); upright(svg, top + h / 2, "echo period Δ")
    dashed(svg, X(80), Y(LIMIT["Delta"]), INF, Y(LIMIT["Delta"]))
    for d, v, m, e, ok in sorted(period, key=lambda p: (p[2] == "RT", p[0])): dot(svg, X(d), Y(v), COLOR[m], f"D {d:.10g}: {v:.10g}" + ("" if ok else " (not final)"), ok)
    dot(svg, INF, Y(LIMIT["Delta"]), PROOF, "D = ∞: 1.643893745125357514 (proved)", True, 4)
    small = min((p for p in period if p[0] < 3.1), key=lambda p: p[1]); high = max(period, key=lambda p: p[1]); assert abs(small[1] - 1.917) < 1e-3 and abs(small[0] - 3.0011) < 3e-4; four = next(p for p in period if p[0] == 4)
    svg.text(X(high[0]) - 8, Y(high[1]) - 8, f"highest: {high[1]:.3f} at D = {high[0]:.2f}", size=12, fill=INK, anchor="end"); svg.text(X(four[0]) + 12, Y(four[1]) + 4, f"D = 4: {four[1]:.4f}", size=12, fill=INK, weight="bold")
    svg.text(X(small[0]), Y(small[1]) + 22, "1.917 near D = 3.0011", size=12, fill=INK, anchor="middle"); svg.text(INF, Y(LIMIT["Delta"]) - 14, "limit 1.6439", size=12, fill=INK, anchor="end")
    svg.text(X(period[0][0]) + 12, Y(period[0][1]) + 4, f"{period[0][1]:.3f}", size=12, fill=INK)

    top, h = top + h + 22, 150; G = lambda v: top + h * (0.55 - v) / 0.5  # noqa: E731
    shade(svg, top, top + h, False); frame(svg, top, top + h, (0.1, 0.2, 0.3, 0.4, 0.5), G, lambda v: f"{v:g}", False); upright(svg, top + h / 2, "critical exponent γ"); dashed(svg, X(80), G(0.5), INF, G(0.5))
    methods = lambda d: "Gundlach" if d >= 74 else "Choptuik"  # noqa: E731
    for d, v in gamma: dot(svg, X(d), G(v), COLOR[methods(d)], f"D {d:.10g}: {v:.8g}")
    dot(svg, INF, G(0.5), PROOF, "D = ∞: 1/2", True, 4); g4 = next(v for d, v in gamma if d == 4); svg.text(X(4) + 12, G(g4) + 6, f"D = 4: {g4:.4f}", size=12, fill=INK, weight="bold"); svg.text(INF, G(0.5) + 19, "limit 1/2", size=12, fill=INK, anchor="end")
    svg.text(X(gamma[0][0]) - 10, G(gamma[0][1]) - 4, f"{gamma[0][1]:.3f} at D = {gamma[0][0]:.4f}", size=12, fill=INK, anchor="end")

    top, h = top + h + 22, 130; E = lambda v: top + h * (-8 - max(math.log10(v), -28)) / 20  # noqa: E731
    shade(svg, top, top + h, False); frame(svg, top, top + h, [10.0 ** k for k in (-10, -15, -20, -25)], E, lambda v: "10" + str(round(math.log10(v))).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")), True); upright(svg, top + h / 2, "error of Δ (±)")
    for d, v, m, e, ok in solved:
        if e: dot(svg, X(d), E(e), COLOR[m], f"D {d:.10g}: ± {e:.1e}", True, 1.9)

    top += h + 62; svg.text(16, top, "What covers which dimensions", size=13, fill=INK, weight="bold"); top += 14; rows = [
        ("solved by", [(p0, p1, COLOR[m], t) for p0, p1, m, t in ((3.0000055853, 3.0061, "RT", "Reiterer–Trubowitz"), (3.0062, 73.27, "Choptuik", "Choptuik"), (74, 100000, "Gundlach", "Gundlach"))]),
        ("fitted by", [(4, 67.77, FIT, "11 constants"), ]), ("", [(3.031, 50000, FIT, "57 constants")]),
        ("proved", [(175, math.inf, PROOF, "exists")]), ("", [(772, math.inf, PROOF, "one growing mode")])]
    shade(svg, top, top + 26 * len(rows), False)
    for i, (name, bars) in enumerate(rows):
        yy = top + 26 * i; svg.text(X0 - 8, yy + 17, name, size=11, anchor="end")
        for a, b, color, text in bars:
            svg.add(f'<rect x="{X(a):.1f}" y="{yy + 4}" width="{X(b) - X(a):.1f}" height="18" rx="3" fill="{color}" fill-opacity="0.85"><title>{esc(text)}: D {a:g} to {b:g}</title></rect>')
            svg.text((X(a) + X(b)) / 2, yy + 17, text, size=11, fill="#ffffff", anchor="middle", weight="bold")
    bottom = top + 26 * len(rows); svg.line(X0, bottom, INF, bottom, INK_SOFT)
    for d, lab in TICKS: svg.text(X(d), bottom + 16, lab, size=11, anchor="middle", tabular=True)
    svg.text(INF, bottom + 17, "∞", size=14, anchor="middle")

    top = bottom + 72; pts = [(d, v, m) for d, v, m, e, ok in solved]
    far(svg, 70, top, 340, 190, pts, "Delta", "Large D: how far Δ is from 1.6439", "10.37/(D − 2)", -4); end = far(svg, 520, top, 340, 190, [(d, v, methods(d)) for d, v in gamma], "gamma", "Large D: how far γ is from 1/2", "0.758/(D − 2)", -5)
    svg.text(16, end + 14, "Dashed lines: the leading terms at large D. Errors are the solvers' estimates, not proved bounds. The 11-constant formula is fitted to D = 30.2 and checked to 67.8.", size=11)
    height = footnote(svg, ["solutions_all_D.csv", "gamma_all.csv"], None, [], end + 14, "https://github.com/nmoinvaz/choptuik-large-d")
    with open(out, "w", encoding="utf-8", newline="\n") as f: f.write(svg.finish(height))
    last = period[-1]; print(f"period: {len(period)} points, D {period[0][0]} to {last[0]:g}; lowest {small[1]:.5f} at D {small[0]}, highest {high[1]:.5f} at D {high[0]}; at D = 100,000 {last[1]:.10f}, times (D - 2) from the limit {(last[1] - LIMIT['Delta']) * (last[0] - 2):.4f}")
    print(f"exponent: {len(gamma)} points, D {gamma[0][0]} to {gamma[-1][0]:g}; at the last {gamma[-1][1]:.9f}, times (D - 2) from the limit {(0.5 - gamma[-1][1]) * (gamma[-1][0] - 2):.4f}")
    err = [p for p in solved if p[3]]; print("largest error", max(p[3] for p in err), "at D", max(err, key=lambda p: p[3])[0], "smallest", min(p[3] for p in err), "at D", min(err, key=lambda p: p[3])[0])


if __name__ == "__main__": main(sys.argv[1:])
