#!/usr/bin/env python3
"""plot_miss_branch.py [--check] [--mutate=drop]: data/miss_branch.svg from the tables of miss_branch.py.

--check compares the stored picture with a new one, exit 1 when they differ (--mutate=drop leaves one point of the map out).
Standard library only; no extended precision."""

import csv
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

OUT = f"{HERE}/data/miss_branch.svg"
PLACES = (("3.0", "0.0"), ("1.5", "1.2"), ("4.5", "-1.2"))
SOURCES = ["Infinite D: miss_branch.py; miss_branch.csv, miss_branch_planted.csv"]


def table(name):
    with open(f"{HERE}/data/{name}") as f:
        return list(csv.DictReader(f))


def figure(drop):
    points, planted = table("miss_branch.csv"), table("miss_branch_planted.csv")
    if drop:
        points = points[1:]
    sizes = [float(k[len("back_size_") :]) for k in points[0] if k.startswith("back_size_")]
    counts = sorted({int(p["distinct_solutions"]) for p in points})
    total = sum(int(p["starts"]) for p in points)

    svg, x, w = G.Svg(860), 70, 760
    y = (
        G.caption(
            svg,
            16,
            26,
            "Is there a second choice of the higher harmonics? None found",
            f"Circle: a point of the misfit map, with the number of distinct solutions found there ({total} starts in all). White dot: a solution, where the misfit is zero.",
        )
        + 22
    )
    h = 320
    xm, ym = G.axes(svg, x, y, w, h, (0, 6), (-3, 3), "timing of the wave, in solution numbers", "ln size of the wave, over the solutions'", lambda v: f"{v:g}", lambda v: f"{v:g}")
    svg.add(
        f'<rect x="{xm(0.5):.1f}" y="{ym(2.4):.1f}" width="{xm(5.5) - xm(0.5):.1f}" height="{ym(-2.4) - ym(2.4):.1f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 3"/>'
    )
    svg.text(xm(1), ym(2.4) - 6, "edge of the map", size=10, anchor="middle")
    for n in range(1, 6):
        svg.add(f'<circle cx="{xm(n):.1f}" cy="{ym(0):.1f}" r="5" fill="#ffffff" stroke="#000000" stroke-width="1.5"><title>solution {n}</title></circle>')
    for p in points:
        cx, cy = xm(float(p["number"])), ym(float(p["ln_size"]))
        n = int(p["distinct_solutions"])
        color = G.SERIES[0] if n == 1 else G.SERIES[1]
        tip = f'number {float(p["number"]):g}, ln size {float(p["ln_size"]):g}: {n} distinct, {p["stored"]} of {p["starts"]} starts return to the stored one'
        svg.add(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="11" fill="{color}"><title>{tip}</title></circle>')
        svg.add(f'<text x="{cx:.1f}" y="{cy + 4.5:.1f}" font-size="13" font-weight="bold" fill="#ffffff" text-anchor="middle">{n}</text>')
    y += h + 70

    half = (w - 90) / 2
    h = 230
    y = G.caption(svg, 16, y, "The search sees a second solution when there is one", "One built into the equations, at three points. Farther from the stored one, fewer starts reach it.") + 12
    far = [float(q["distance"]) for q in planted]
    share = {}
    for q in planted:
        key = (q["number"], q["ln_size"], q["plant"], float(q["distance"]))
        t = share.setdefault(key, [0, 0])
        t[0] += int(q["planted"])
        t[1] += int(q["starts"])
    top = max(10 * math.ceil(100 * a / b / 10) for a, b in share.values())
    xm, ym = G.axes(svg, x, y, half, h, (min(far) / 1.3, max(far) * 1.3, "log"), (0, top), "distance of the planted solution", "starts that reach it (%)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    for i, place in enumerate(PLACES):
        for key, (a, b) in share.items():
            if key[:2] == place:
                G.marker(svg, G.SHAPES[i], xm(key[3]), ym(100 * a / b), G.SERIES[i], f"{key[2]}: distance {key[3]:g}, {a} of {b} starts")
    for i, (a, b) in enumerate(PLACES):
        G.marker(svg, G.SHAPES[i], x + half - 118, y + 12 + 16 * i, G.SERIES[i], "legend")
        svg.text(x + half - 108, y + 16 + 16 * i, f"at {float(a):g}, {float(b):g}", size=11)
    svg.text(x, y + h + 52, "distance: change of the higher harmonics over their size", size=10)

    right = x + half + 90
    xm, ym = G.axes(svg, right, y, half, h, (sizes[0] / 1.5, sizes[-1] * 1.5, "log"), (0, 100), "size of the random change at the start", "starts back at the stored one (%)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    rows = []
    for R in sizes:
        got = [p[f"back_size_{R:g}"].split("/") for p in points]
        part = [100 * int(a) / int(b) for a, b in got]
        rows.append((R, min(part), statistics.median(part), max(part)))
    for i, name in enumerate(("best point", "median", "worst point")):
        column = 3 - i
        for a, b in zip(rows, rows[1:]):
            svg.line(xm(a[0]), ym(a[column]), xm(b[0]), ym(b[column]), G.SERIES[i], 2)
        for r in rows:
            G.marker(svg, G.SHAPES[i], xm(r[0]), ym(r[column]), G.SERIES[i], f"{name}, size {r[0]:g}: {r[column]:.0f}%")
        G.marker(svg, G.SHAPES[i], right + 16, y + h - 44 + 16 * i, G.SERIES[i], "legend")
        svg.text(right + 26, y + h - 40 + 16 * i, name, size=11)

    body = y + h + 62
    k = G.footnote(svg, SOURCES, None, [], body, "https://github.com/nmoinvaz/choptuik-large-d")
    for R, lo, mid, hi in rows:
        print(f"random start size {R:>4g}: back at the stored one {lo:.0f}% to {hi:.0f}%, median {mid:.0f}%")
    print(f"{len(points)} points, {total} starts, distinct solutions per point: {counts}")
    return svg.finish(k)


def main():
    mutate = "--mutate=drop" in sys.argv
    new = figure(mutate)
    if "--check" in sys.argv or mutate:
        with open(OUT) as f:
            same = f.read() == new
        print("the stored picture matches" if same else "FAIL: the stored picture differs")
        return int(not same)
    with open(OUT, "w") as f:
        f.write(new)
    return 0


if __name__ == "__main__":
    sys.exit(main())
