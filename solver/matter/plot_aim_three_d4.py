#!/usr/bin/env python3
"""plot_aim_three_d4.py [--check] [--mutate=drop]: data/aim_three_d4.svg from aim_three_d4.py table's CSV files (notes/AIM_THREE_D4.md,
#1331): one panel per start, the distance of every zero's state to solutions 1, 2 and 3 on the lower end of its border.  --check compares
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
NEAR = 0.05          # a zero is on solution 1 within this
FLOOR, TOP = 1e-4, 2


def read(stem):
    with open(os.path.join(DATA, f"aim_three_d4_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def path(svg, pts, color, width=1.5, dash=""):
    d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f} {y:.1f}" for i, (x, y) in enumerate(pts))
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def label(run):
    sol, mode, eps = int(run["sol"]), int(run["mode"]), float(run["eps"])
    where = f"on solution {sol}" if eps == 0 else f"on solution {sol} {'plus' if eps > 0 else 'minus'} {abs(eps):g} of its mode {mode}"
    return f"Start {where}: p* = {float(run['p_lo']):.4g}, J = {run['J']}, {'double-double' if run['dd'] == '1' else 'float64'}"


def chosen(runs, grow):
    """each start's border: one that passes the border test before one that does not, then double-double, the finer grid and the
    larger margin.  The start on solution 3 itself has no border on solution 1: the one with the most zeros"""
    best = {}
    for r in runs:
        if r["aim"] or not r["zeros_shared"] or r["parted"] != "1" or int(r["sol"]) != 3:
            continue
        key = (int(r["mode"]) if float(r["eps"]) else 0, -float(r["eps"]))
        passes = int(r["held"]) >= 2 and abs(float(r["parting"]) / grow - 1) < 0.05
        most = 0 if float(r["eps"]) else int(r["zeros_shared"])
        rank = (passes, int(r["dd"]), most, int(r["J"]), float(r["margin"]), float(r["cut"]))
        if key not in best or rank > best[key][0]:
            best[key] = (rank, r)
    return [best[k][1] for k in sorted(best)]


def draw(drop=False):
    zeros, runs = read("zeros"), read("runs")
    mode = next(r for r in read("refs") if r["solution"] == "1")
    picked = chosen(runs, math.hypot(float(mode["factor_re"]), float(mode["factor_im"])))
    colors = solution_colors.ramp([1, 2, 3, 4, 5])
    svg = G.Svg(900)
    y = G.caption(svg, 60, 30, "Where a collapse goes that starts next to solution 3, D = 4",
                  "Distance of the state at each zero of dφ/du at the center to solutions 1, 2 and 3 (largest difference inside the "
                  f"past light cone over the solution's largest φ). Dashed: {NEAR:g}, on a solution.")
    nmax = max(int(r["zeros_shared"]) for r in picked)
    G.legend(svg, 870, y - 4, [(f"solution {k}", colors[k]) for k in (1, 2, 3)])
    y += 16
    count = 0
    for run in picked:
        svg.text(90, y + 4, label(run), size=12, fill=G.INK)
        X, Y = G.axes(svg, 90, y + 14, 780, 140, (1, max(nmax, 2)), (FLOOR, TOP, "log"), "zero of dφ/du at the center",
                      "distance, relative", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        path(svg, [(X(1), Y(NEAR)), (X(max(nmax, 2)), Y(NEAR))], "#7a7668", 1, "5 4")
        seq = [r for r in zeros if r["run"] == run["run"] and r["end"] == "lo" and int(r["zero"]) <= int(run["zeros_shared"])]
        for i, k in enumerate((1, 2, 3)):
            pts = [(int(r["zero"]), min(max(float(r[f"dist_solution{k}"]), FLOOR), TOP)) for r in seq
                   if not math.isnan(float(r[f"dist_solution{k}"]))]
            if drop and run is picked[0] and k == 1:
                pts.pop(len(pts) // 2)
            if not pts:
                continue
            path(svg, [(X(n), Y(v)) for n, v in pts], colors[k], 1.2)
            for n, v in pts:
                G.marker(svg, G.SHAPES[i], X(n), Y(v), colors[k], f"{run['run']}, zero {n}: {v:.2e} from solution {k}")
                count += 1
        y += 225
    h = G.footnote(svg, ["aim_three_d4.py: lower end of each border, over the zeros both ends share",
                         "data/aim_three_d4_*.csv; values off the axis at its ends"], "", [], y + 4, REPO)
    return svg.finish(h), count


if __name__ == "__main__":
    out = os.path.join(DATA, "aim_three_d4.svg")
    text, count = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        with open(out, encoding="utf-8") as h:
            ok = h.read() == text
        print(("PASS" if ok else "FAIL") + f": {count} points, the stored picture is {'the same' if ok else 'another one'}")
        sys.exit(int(not ok))
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        h.write(text)
    print(f"{out}: {count} points")
