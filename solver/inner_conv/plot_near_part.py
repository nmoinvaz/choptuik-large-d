#!/usr/bin/env python3
"""plot_near_part.py [--check] [--mutate=drop]: data/near_part.svg from data/near_part_controls.csv, near_part_forecast.csv,
near_part_K.csv and near_part_solutions.csv (notes/NEAR_PART.md; near_part.py writes the tables).  --check compares the
stored picture with a new one, exit 1 when they differ; --mutate=drop leaves the last solution out.  Standard library
only."""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
W, LEFT, WIDE, HIGH = 960, 90, 620, 220
OMEGAS = {3.0: 0, 3.5: 1, 4.0: 2, 4.5356: 3, 5.8409: 4, 7.9626: 6}
POWER = 2.67


def table(name):
    with open(os.path.join(DATA, name + ".csv")) as f:
        return [{k: float(v) if v else math.nan for k, v in r.items()} for r in csv.DictReader(f)]


def line(s, points, color, dash=""):
    d = " ".join(f"{'L' if i else 'M'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(points))
    s.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="1.6"' + (f' stroke-dasharray="{dash}"' if dash else "") + "/>")


def key(s, y, items):
    for i, (color, text) in enumerate(items):
        G.marker(s, "circle", LEFT + WIDE + 30, y + 20 * i - 4, color, text)
        s.text(LEFT + WIDE + 42, y + 20 * i, text, size=12, fill=G.INK)


def draw(drop=False):
    misses, committed, K, solved = (table("near_part_" + n) for n in ("controls", "forecast", "K", "solutions"))
    if drop:
        misses = misses[:-1]
    s = G.Svg(W)
    y = G.caption(s, 60, 34, "Solutions at D = infinity from the near part K and the far part tau, read away from any solution",
                  "Miss of the calculated frequency, in units of the distance to the next solution. Blue: both parts as read.")  # fmt: skip
    X, Y = G.axes(s, LEFT, y + 14, WIDE, HIGH, (5, 34), (-0.15, 0.15), "number of the solution", "miss (steps)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    names = (("true", G.SERIES[0], "as read"), ("flat", G.SERIES[1], "K of frequency alone"), ("far", G.SERIES[3], "tau of one shape"))
    for name, color, text in reversed(names):
        line(s, [(X(r["number"]), Y(r[name])) for r in misses], color)
        for r in misses:
            G.marker(s, "circle", X(r["number"]), Y(r[name]), color, f"solution {r['number']:g}, {text}: miss {r[name]:+.4f} of a step")
    key(s, y + 40, [(c, t) for _, c, t in names])
    panels = (
        (f"The size of K depends on the shape as well: ln(|K|/omega^{POWER})", "Lines: held solves of one frequency. Diamonds: solutions 8 to 100.",
         lambda r: r["ln_K"] - POWER * math.log(r["omega"]), (-1.75, -1.25), f"ln(|K|/omega^{POWER})"),
        ("The angle of K passes -1/4 of a turn", "The same solves. Dashed: -1/4 turn. A larger l is a shape farther above the solution.",
         lambda r: r["turns_K"], (-0.35, -0.22), "angle (turns)"),
    )  # fmt: skip
    for title, sub, value, span, label in panels:
        y = G.caption(s, 60, y + HIGH + 80, title, sub)
        X, Y = G.axes(s, LEFT, y + 14, WIDE, HIGH, (4.4, 7.0), span, "shape l = ln(2 omega / artanh k)", label, xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        if span[1] < 0 and span[0] > -1:
            line(s, [(X(4.4), Y(-0.25)), (X(7.0), Y(-0.25))], G.INK_SOFT, "5 4")
        items = []
        for w, i in OMEGAS.items():
            rows = [r for r in K if abs(r["omega"] - w) < 0.01]
            line(s, [(X(r["l"]), Y(value(r))) for r in sorted(rows, key=lambda r: r["l"])], G.SERIES[i])
            for r in rows:
                G.marker(s, "circle", X(r["l"]), Y(value(r)), G.SERIES[i], f"omega {w:g}, l {r['l']:.3f}: ln|K| {r['ln_K']:.4f}, {r['turns_K']:.4f} turns")
            items.append((G.SERIES[i], f"omega {w:.2f}"))
        for r in solved:
            G.marker(s, "diamond", X(r["l"]), Y(value(r)), G.INK, f"solution {r['solution']:g}: ln|K| {r['ln_K']:.4f}, {r['turns_K']:.4f} turns")
        key(s, y + 40, items + [(G.INK, "solutions 8 to 100")])
    h = G.footnote(s, ["near_part.py controls, forms and solutions: near_part_controls, near_part_K and near_part_solutions.csv"],
                   "series solver in fixed point, readings in float64", ["numerical evidence; scatter of a reading about 0.01 in ln and 0.002 turns"], y + HIGH + 70, REPO)  # fmt: skip
    return s.finish(h), len(misses), len(committed)


if __name__ == "__main__":
    out = os.path.join(DATA, "near_part.svg")
    text, n, all_ = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print(f"{'pass' if same else 'FAIL'}: {n} of {all_} forecast solutions drawn")
        sys.exit(int(not same))
    with open(out, "w") as f:
        f.write(text)
    print(f"{out}: {n} solutions")
