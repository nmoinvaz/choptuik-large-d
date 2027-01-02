#!/usr/bin/env python3
"""plot_aim_tune_d4.py [--check] [--mutate=drop]: data/aim_tune_d4.svg from the CSV files of aim_tune_d4.py table
(notes/AIM_TUNE_D4.md, #1331).  For every start next to solution 2, on the zeros both ends of its border share: the ratio of one gap
between zeros to the last, the distance of each zero's state to solutions 1 and 2, and the difference of the two ends.  --check compares
the stored picture with a new one and exits 1 when they differ (--mutate=drop leaves one point out).  Stdlib only."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G     # noqa: E402
import solution_colors      # noqa: E402

DATA = os.path.join(HERE, "data")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
HALF = {1: 3.4454524022278213 / 2, 2: 7.696308522514158 / 2}
GROW = math.exp(2.674078 * HALF[1])


def read(stem):
    with open(os.path.join(DATA, f"aim_tune_d4_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def path(svg, pts, color, width=1.5, dash=""):
    d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f} {y:.1f}" for i, (x, y) in enumerate(pts))
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def mark(svg, i, x, y, color, title):
    """the start with no mode (i = 0) is a ring, the others the six filled shapes"""
    if i:
        G.marker(svg, G.SHAPES[i - 1], x, y, color, title)
    else:
        svg.add(f'<g><circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{G.SURFACE}" stroke="{color}" stroke-width="2"/>'
                f"<title>{G.esc(title)}</title></g>")


def label(name):
    sign, mode, j = name.split("_")
    grid = "" if j == "J160" else f", J {j[1:]}"
    if mode == "e0":
        return "no mode added" + grid
    k, size = {"m2e3": ("2", "1e-3"), "m2": ("2", "1e-5"), "m3": ("3", "1e-4")}[mode]
    return f"mode {k}, ε {'+' if sign == 'p' else '−'}{size}{grid}"


def draw(drop=False):
    zeros, runs = read("zeros"), read("runs")
    colors = solution_colors.ramp([1, 2, 3, 4, 5])
    one, two = colors[1], colors[2]
    best = {}                           # each start's J = 160 run, or its finest grid where there is none
    for r in sorted(runs, key=lambda r: r["run"]):
        name = r["run"]
        if name.startswith(("n_", "p_")) and name.count("_") == 2 and r["zeros_shared"] and not r["superseded_by"]:
            start = name.rsplit("_", 1)[0]
            if start not in best or not best[start]["run"].endswith("_J160"):
                best[start] = r
    shared = {r["run"]: int(r["zeros_shared"]) for r in best.values()}
    names = sorted(shared, key=lambda n: (n.split("_")[1] != "e0", n))
    assert names[0].startswith("n_e0_") and len(names) <= 7
    rows = {n: [r for r in zeros if r["run"] == n and r["end"] == "lo"][:shared[n]] for n in names}
    if drop:
        rows[names[0]].pop(len(rows[names[0]]) // 2)
    nmax = max(shared.values())
    svg = G.Svg(900)
    count = 0

    def series(X, Y, key, color, i, name, floor, text):
        seq = [(int(r["zero"]), float(r[key])) for r in rows[name] if r[key] not in ("", "nan")]
        seq = [(n, v) for n, v in seq if v >= floor]
        path(svg, [(X(n), Y(v)) for n, v in seq], color, 1)
        for n, v in seq:
            mark(svg, i, X(n), Y(v), color, f"{label(name)}, zero {n}: {text} {v:.3g}")
        return len(seq)

    y0 = G.caption(svg, 60, 30, "A collapse started next to solution 2 at D = 4, its strength tuned to the border",
                   "Time between two zeros of dφ/dr at the center over the time between the two before. Dashed: the ratio of solution 1 "
                   "(0.1786) and of solution 2 (0.0213).")
    X, Ylog = G.axes(svg, 90, y0, 780, 240, (2, nmax), (-2, 0.5), "number of the zero", "gap ratio",
                     xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{10.0 ** v:.2g}")

    def Y(v):
        return Ylog(max(-2, min(0.5, math.log10(v))))
    for k, color in ((1, one), (2, two)):
        path(svg, [(X(2), Y(math.exp(-HALF[k]))), (X(nmax), Y(math.exp(-HALF[k])))], color, 1.5, "6 4")
    for i, name in enumerate(names):
        count += series(X, Y, "gap_ratio", G.INK_SOFT, i, name, 1e-9, "gap ratio")
    G.legend(svg, 870, y0 - 6, [("solution 1", one), ("solution 2", two)])

    y1 = G.caption(svg, 60, y0 + 300, "Distance of each zero's state to the two solutions",
                   "Largest difference inside the past light cone over the solution's largest φ, same frame, nothing fitted.")
    X, Ylog1 = G.axes(svg, 90, y1, 780, 240, (1, nmax), (-4, 0), "number of the zero", "distance",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{10.0 ** v:.0e}")

    def Y1(v):
        return Ylog1(max(-4, min(0, math.log10(v))))
    for i, name in enumerate(names):
        for key, color, k in (("dist_solution1", one, 1), ("dist_solution2", two, 2)):
            count += series(X, Y1, key, color, i, name, 1e-9, f"distance from solution {k}")

    y2 = G.caption(svg, 60, y1 + 300, "Difference between the two ends of each border",
                   f"Largest difference of the two states at the same zero. Dashed: growth by {GROW:.1f} per half period, solution 1's "
                   "one growing mode.")
    X, Ylog2 = G.axes(svg, 90, y2, 780, 220, (1, nmax), (-20, 0), "number of the zero", "difference of the ends",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{10.0 ** v:.0e}")

    def Y2(v):
        return Ylog2(max(-20, min(0, math.log10(v))))
    anchor = None
    for i, name in enumerate(names):
        count += series(X, Y2, "lo_hi_difference", G.INK_SOFT, i, name, 1e-19, "the ends differ by")
        anchor = anchor or next(((int(r["zero"]), float(r["lo_hi_difference"])) for r in rows[name]
                                 if r["lo_hi_difference"] != "nan" and float(r["lo_hi_difference"]) > 1e-12), None)
    n0, v0 = anchor
    n1 = n0 + math.log(1e-2 / v0) / math.log(GROW)
    path(svg, [(X(n0), Y2(v0 * 100)), (X(n1), Y2(1.0))], "#7a7668", 1.5, "5 4")

    lx, ly = 100, y2 + 270
    for i, name in enumerate(names):
        text = label(name)
        if lx + 10 + G.text_width(text, 11) > 870:
            lx, ly = 100, ly + 18
        mark(svg, i, lx, ly, G.INK_SOFT, text)
        svg.text(lx + 10, ly + 4, text, size=11, fill=G.INK)
        lx += 10 + G.text_width(text, 11) + 28
    h = G.footnote(svg, ["solver/matter/aim_tune_d4.py, double-double · solver/matter/data/aim_tune_d4_*.csv",
                         "J = 160 unless the legend says otherwise"], "", [], ly + 16, REPO)
    return svg.finish(h), count


if __name__ == "__main__":
    out = os.path.join(DATA, "aim_tune_d4.svg")
    text, count = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        with open(out, encoding="utf-8", newline="") as h:
            ok = h.read() == text
        print(("PASS" if ok else "FAIL") + f": {count} points, the stored picture is {'the same' if ok else 'another one'}")
        sys.exit(int(not ok))
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        h.write(text)
    print(f"{out}: {count} points")
