#!/usr/bin/env python3
"""Every point of every discretely self-similar solution by dimension, colored by the method that made it.

    python3 plot_methods.py [--table=data/solutions_all_D.csv] [--extra=FILE.csv ...] [--out=data/solutions_by_method.svg]

Reads solution, D, Delta, method and grade; an extra file has the same columns (points not in the table yet).
Marks that would fall on the same half pixel are drawn once."""
import csv
import math
import os
import sys
from collections import Counter

HP = os.path.dirname(os.path.abspath(__file__))
from data_graphs import GRID, INK, INK_SOFT, SERIES, SURFACE, Svg, caption, esc, footnote  # noqa: E402

METHODS = [("Choptuik", "Choptuik's equations on a grid"), ("Gundlach", "Gundlach's equations on a grid"),
           ("RT", "Reiterer and Trubowitz's equations"), ("series", "power series from the center"),
           ("pieces", "grid on a log radius"), ("flow", "flow on light rays"), ("fit", "fitted between solved points")]
COLOR = dict(zip([m for m, _ in METHODS], [SERIES[0], SERIES[1], SERIES[2], SERIES[3], SERIES[8], SERIES[7], SERIES[-1]]))
TICKS = [(3.00001, "3.00001"), (3.0001, "3.0001"), (3.001, "3.001"), (3.01, "3.01"), (3.1, "3.1"), (4, "4"), (6, "6"), (10, "10"), (20, "20"), (50, "50"),
         (100, "100"), (1000, "1,000"), (10000, "10,000"), (100000, "100,000")]
LO, HI = math.log10(4e-6), math.log10(1.6e5)
ZOOM = (5, 115)


def read(path):
    out = []
    for r in csv.DictReader(open(path, encoding="utf-8")):
        m = {"Choptuik tilted": "Choptuik", "inner": "series"}.get(r["method"], r["method"])
        if r["grade"] == "not resolved": continue
        out.append((int(r["solution"]), math.inf if r["D"] == "inf" else float(r["D"]), float(r["Delta"]), m, r["grade"] in ("solved",)))
    return out


def dot(svg, x, y, color, solid, tip, r=2.6):
    fill, edge = (color, SURFACE) if solid else (SURFACE, color)
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{edge}" stroke-width="{0.5 if solid else 1.1}"><title>{esc(tip)}</title></circle>')


def main(argv):
    opt = lambda k, d: next((v.split("=", 1)[1] for v in argv if v.startswith(k + "=")), d)
    pts = read(opt("--table", os.path.join(HP, "data", "solutions_all_D.csv")))
    for v in argv:
        if v.startswith("--extra="): pts += read(v[8:])
    pts = list({(s, D, m): (s, D, v, m, ok) for s, D, v, m, ok in pts}.values()); top = max(p[0] for p in pts)
    svg = Svg(1000); x0, w = 92, 790; xinf = x0 + w + 34
    X = lambda D: xinf if D == math.inf else x0 + w * (math.log10(D - 3) - LO) / (HI - LO)
    rank = {m: i for i, (m, _) in enumerate(METHODS)}; above = lambda p: (p[4], (rank[p[3]] + 1) % len(METHODS)); order = sorted(pts, key=above)
    count = Counter(p[3] for p in pts)

    y = caption(svg, 16, 26, "Every point of every discretely self-similar solution, by the method that made it",
                "The echoing period by dimension. The scale stretches the range near D = 3. Numbers name the solutions. A ring is a point that is not final, and gray points are fitted between solved points.")
    y += 4
    for i, (m, label) in enumerate([q for q in METHODS if count[q[0]]]):
        cx = 24 + 326 * (i % 3); cy = y + 20 * (i // 3); svg.add(f'<circle cx="{cx}" cy="{cy}" r="5" fill="{COLOR[m]}"/>'); svg.text(cx + 11, cy + 4, f"{label}: {count[m]:,}", size=12, fill=INK)
    y += 8 + 20 * math.ceil(len([q for q in METHODS if count[q[0]]]) / 3); h = 470; ylo, yhi = math.log(0.92), math.log(1.08 * max(p[2] for p in pts)); Y = lambda v: y + h * (1 - (math.log(v) - ylo) / (yhi - ylo))

    def frame(top_, bottom):
        for D, lab in TICKS: svg.line(X(D), top_, X(D), bottom, GRID); svg.text(X(D), bottom + 16, lab, size=11, fill=INK_SOFT, anchor="middle", tabular=True)
        svg.line(xinf, top_, xinf, bottom, GRID); svg.text(xinf, bottom + 17, "∞", size=14, fill=INK_SOFT, anchor="middle"); svg.line(x0, bottom, x0 + w, bottom, INK_SOFT)

    svg.add(f'<rect x="{X(ZOOM[0]):.1f}" y="{y:.1f}" width="{X(ZOOM[1]) - X(ZOOM[0]):.1f}" height="{h}" fill="{GRID}" fill-opacity="0.55"/>'); frame(y, y + h)
    for v in (1, 1.5, 2, 3, 4, 5, 7, 10, 15): svg.line(x0, Y(v), x0 + w, Y(v), GRID); svg.text(x0 - 8, Y(v) + 4, f"{v:g}", size=11, fill=INK_SOFT, anchor="end", tabular=True)
    svg.line(x0, y, x0, y + h, INK_SOFT); svg.add(f'<text x="30" y="{y + h / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y + h / 2:.0f})">echoing period Δ</text>')
    svg.text(x0 + w / 2, y + h + 38, "dimension of spacetime D", size=12, fill=INK, anchor="middle")

    def thread(xm, ym, lo, hi):
        for s in range(1, top + 1):
            own = sorted({p[1]: p[1:3] for p in order if p[0] == s and lo <= p[1] <= hi}.values()); last = None; keep = []
            for D, v in own:
                if last is None or abs(xm(D) - last) >= 1.5 or D == own[-1][0]: keep.append(f"{xm(D):.1f},{ym(v):.1f}"); last = xm(D)
            if len(keep) > 1: svg.add(f'<path d="M{" L".join(keep)}" fill="none" stroke="{INK_SOFT}" stroke-width="1" stroke-opacity="0.45"/>')

    thread(X, Y, 3, 1e6); drawn = {}
    for p in order: s, D, v, m, ok = p; drawn[(round(2 * X(D)), round(2 * Y(v)), m, ok)] = p
    for s, D, v, m, ok in sorted(drawn.values(), key=above):
        dot(svg, X(D), Y(v), COLOR[m], ok, f"solution {s}, D {D:g}: {v:.6f}, {m}" + ("" if ok else ", not final"))
    low = {s: min((p for p in pts if p[0] == s and p[3] != "fit"), key=lambda p: p[1]) for s in range(1, top + 1)}
    for s in (1, 2, 3, 4): svg.text(X(low[s][1]) - (0 if s == 1 else 9), Y(low[s][2]) + (-9 if s == 1 else 4), str(s), size=13, fill=INK, anchor="middle" if s == 1 else "end", weight=700)
    svg.text((X(ZOOM[0]) + X(ZOOM[1])) / 2, y + 14, "below", size=10, fill=INK_SOFT, anchor="middle")

    y = caption(svg, 16, y + h + 78, "The shaded part, stretched sideways", f"D from {ZOOM[0]:g} to {ZOOM[1]:g}, with the same vertical scale. All the solutions change order between D = 44 and 93."); y += 4
    zlo, zhi = 1.25, 1.08 * max(p[2] for p in pts if ZOOM[0] <= p[1] <= ZOOM[1]); hz = h * math.log(zhi / zlo) / (yhi - ylo); zx = lambda D: x0 + (w + 34) * math.log((D - 3) / (ZOOM[0] - 3)) / math.log((ZOOM[1] - 3) / (ZOOM[0] - 3)); zy = lambda v: y + hz * (1 - math.log(v / zlo) / math.log(zhi / zlo))
    for D in (6, 7, 8, 9, 10, 12, 15, 20, 30, 40, 50, 60, 80, 100): svg.line(zx(D), y, zx(D), y + hz, GRID); svg.text(zx(D), y + hz + 16, str(D), size=11, fill=INK_SOFT, anchor="middle", tabular=True)
    for v in (1.5, 2, 3, 4, 5, 7, 10): svg.line(x0, zy(v), x0 + w + 34, zy(v), GRID); svg.text(x0 - 8, zy(v) + 4, f"{v:g}", size=11, fill=INK_SOFT, anchor="end", tabular=True)
    svg.line(x0, y, x0, y + hz, INK_SOFT); svg.line(x0, y + hz, x0 + w + 34, y + hz, INK_SOFT); svg.add(f'<text x="30" y="{y + hz / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y + hz / 2:.0f})">echoing period Δ</text>'); part = {}; thread(zx, zy, *ZOOM)
    for p in order:
        s, D, v, m, ok = p
        if ZOOM[0] <= D <= ZOOM[1] and zlo <= v <= zhi: part[(round(2 * zx(D)), round(2 * zy(v)), m, ok)] = p
    for s, D, v, m, ok in sorted(part.values(), key=above): dot(svg, zx(D), zy(v), COLOR[m], ok, f"solution {s}, D {D:g}: {v:.6f}, {m}" + ("" if ok else ", not final"))
    for s in range(1, top + 1):
        D, v = low[s][1:3] if low[s][1] > ZOOM[0] else min((p for p in pts if p[0] == s and p[1] >= ZOOM[0]), key=lambda p: p[1])[1:3]
        svg.text(zx(D) + (9 if low[s][1] <= ZOOM[0] else 0) + {8: -6, 9: -9, 10: -1, 11: 3}.get(s, 0), zy(v) + {8: 15, 9: 13}.get(s, -9), str(s), size=13, fill=INK, anchor="middle", weight=700)
    svg.text(x0 + w / 2, y + hz + 38, "dimension of spacetime D", size=12, fill=INK, anchor="middle"); h = hz

    y = caption(svg, 16, y + h + 78, "Which dimensions each method solved", "One lane for each solution, and inside it one line for each method, in the order of the legend. Where marks touch, the points are closer than a mark is wide."); y += 10
    lane = 46; H = lane * top; frame(y, y + H)
    for s in range(1, top + 1):
        a = y + lane * (s - 1); svg.line(x0, a, xinf + 8, a, INK_SOFT if s == 1 else GRID); svg.text(x0 - 14, a + lane / 2 + 5, str(s), size=14, fill=INK, anchor="end", weight=700)
    svg.add(f'<text x="30" y="{y + H / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 30 {y + H / 2:.0f})">solution</text>'); lanes = {}
    for p in order: s, D, v, m, ok = p; lanes[(s, m, round(2 * X(D)), ok)] = p
    for s, D, v, m, ok in sorted(lanes.values(), key=lambda p: p[4]): dot(svg, X(D), y + lane * (s - 1) + 8 + 6.1 * rank[m], COLOR[m], ok, f"solution {s}, D {D:g}: {v:.6f}, {m}" + ("" if ok else ", not final"), 2.4)
    svg.text(x0 + w / 2, y + H + 38, "dimension of spacetime D", size=12, fill=INK, anchor="middle"); y += H
    hollow = sum(not p[4] for p in pts)
    end = footnote(svg, ["hp/data/solutions_all_D.csv" + (" and points not merged yet" if any(v.startswith("--extra=") for v in argv) else "")], None,
                   [f"{len(pts):,} points, {hollow} of them not final; a D solved by two methods counts twice", "points at D = ∞ stand apart on the right"], y + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    dest = opt("--out", os.path.join(HP, "data", "solutions_by_method.svg")); open(dest, "w", encoding="utf-8").write(svg.finish(round(end)))
    print("| solution | " + " | ".join(m for m, _ in METHODS) + " | lowest D solved |\n|" + "---|" * (len(METHODS) + 2))
    for s in range(1, top + 1):
        own = [p for p in pts if p[0] == s]; c = Counter(p[3] for p in own); low = min((p for p in own if p[4] and p[3] != "fit"), key=lambda p: p[1]); print(f"| {s} | " + " | ".join(str(c[m]) for m, _ in METHODS) + f" | {low[1]:.10g} ({low[3]}) |")
    print(len(pts), "points,", hollow, "not final")


if __name__ == "__main__": main(sys.argv[1:])
