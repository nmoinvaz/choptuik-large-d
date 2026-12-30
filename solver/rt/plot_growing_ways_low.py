#!/usr/bin/env python3
"""The growing rates of solutions 1 to 3 against D - 3 (notes/GROWING_WAYS_LOW_D.md).

One panel per solution, drawn from solver/rt/data/rt_growing_ways_low.csv (rt_count_low.py plot): each marker is one zero
of det M that is no gauge vector and keeps its constraint as M grows, at the largest M of its D, as lambda = 4 pi rate / Delta
per unit of our tau. A panel's rows are counted by winding where rt_boxes.csv has a box, and found where it has none.

    python3 solver/rt/plot_growing_ways_low.py [-o solver/rt/growing_ways_low.svg] [--check] [--mutate=drop]

--check compares the CSV with the points the modes table gives now and prints each panel's counts; it exits 1 on a difference.
--mutate=drop leaves one point out of the CSV's side of the comparison, and must fail.
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
sys.path.insert(0, HERE)
import rt_count_low  # noqa: E402
from data_graphs import INK, SERIES, Svg, axes, footnote, host_specs, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
CSV = os.path.join(HERE, "data", "rt_growing_ways_low.csv")
NAMES = {"1": "solution 1", "2": "solution 2", "3": "solution 3"}


def load(path):
    return [(r["solution"], float(r["D"]), int(r["M"]), float(r["rate"]), float(r["lambda"]), r["basis"])
            for r in csv.DictReader(open(path))]


def counts(pts):
    c = {}
    for sol, D, *_ in pts:
        c.setdefault(sol, {}).setdefault(D, 0)
        c[sol][D] += 1
    return c


def check(path, mutate):
    have = load(path)
    if mutate == "drop":
        have = have[1:]
    now = [(s, D, M, a, la, b) for s, D, M, a, la, b in rt_count_low.growing(rt_count_low.MODES)]
    ok = len(have) == len(now) and all(
        x[:3] == y[:3] and x[5] == y[5] and abs(x[3] / y[3] - 1) < 1e-12 and abs(x[4] / y[4] - 1) < 1e-12
        for x, y in zip(have, now))
    print("| solution | D values | most growing rates at one D |")
    print("|---|---|---|")
    for sol, c in sorted(counts(have).items()):
        print(f"| {sol} | {len(c)} | {max(c.values())} |")
    print(f"{len(have)} points in the CSV, {len(now)} in the table: {'ok' if ok else 'FAIL'}")
    return 0 if ok else 1


def panel(svg, pts, sol, x, y, w, h, color):
    mine = [p for p in pts if p[0] == sol]
    xs = [p[1] - 3 for p in mine]
    ls = [p[4] for p in mine]
    lo = 10 ** math.floor(math.log10(min(xs)))
    hi = max(10 ** math.ceil(math.log10(max(xs))), 10 * lo)
    top = max(ls) * 1.1
    xm, ym = axes(svg, x, y, w, h, (lo, hi, "log"), (0, top), f"D − 3 for {NAMES[sol]} (log scale)",
                  "growing rate λ (per our τ)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for _, D, M, a, la, b in mine:
        marker(svg, "circle", xm(D - 3), ym(la), color, f"{NAMES[sol]}, D {D:.10g}, M {M}: λ {la:.8f} ({b})")
    return xm, ym, mine


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(HERE, "growing_ways_low.svg"))
    ap.add_argument("--csv", default=CSV)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--mutate")
    a = ap.parse_args(argv)
    if a.check:
        return check(a.csv, a.mutate)
    pts = load(a.csv)
    print("| solution | D | M | rate | λ | basis |")
    print("|---|---|---|---|---|---|")
    for sol, D, M, r, la, b in pts:
        print(f"| {sol} | {D:.10g} | {M} | {r:.8f} | {la:.8f} | {b} |")

    W, x, w, h = 980, 96, 800, 190
    svg = Svg(W)
    svg.text(16, 24, "Growing rates of solutions 1 to 3 near three dimensions", size=14, fill=INK, weight="bold")
    svg.text(16, 42, "Each marker is a zero of det M that no gauge vector explains and whose constraint falls with M, at the "
             "largest M solved at its D.", size=11)
    y = 76
    for sol, color in zip("123", SERIES[:3]):
        xm, ym, mine = panel(svg, pts, sol, x, y, w, h, color)
        per = counts(mine)[sol]
        svg.text(x + w - 4, y + 16, f"{NAMES[sol]}: {max(per.values())} growing at the most at one D", size=11,
                 anchor="end", fill=color)
        y += h + 70
    hgt = footnote(svg, ["solver/rt/rt_count_low.py plot over solver/rt/data/rt_modes.csv",
                         "rtshoot modes (solver/rt/shoot)"], host_specs(), [], y - 10, REPO)
    open(a.o, "w").write(svg.finish(hgt))
    print(f"wrote {a.o}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
