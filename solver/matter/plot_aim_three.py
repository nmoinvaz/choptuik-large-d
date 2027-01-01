#!/usr/bin/env python3
"""plot_aim_three.py [--check] [--mutate=drop]: data/aim_three.svg from aim_three.py table's CSV files (notes/AIM_THREE.md, #1331):
one panel per start, the distance of every zero's state to solutions 1, 2 and 3 on the lower end of its border, and a last panel for
the run with a second tuned number that passes solution 2 closest.  --check compares the
stored picture with a new one and exits 1 when they differ (--mutate=drop leaves one point out).  Stdlib only."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G     # noqa: E402
import solution_colors      # noqa: E402

DATA = os.path.join(HERE, "data")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
NEAR = 0.1
FLOOR, TOP = 1e-3, 2


def read(stem):
    with open(os.path.join(DATA, f"aim_three_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def path(svg, pts, color, width=1.5, dash=""):
    d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f} {y:.1f}" for i, (x, y) in enumerate(pts))
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def label(run):
    mode, eps = float(run["mode"]), float(run["eps"])
    where = "on solution 3" if eps == 0 else f"on solution 3 {'plus' if eps > 0 else 'minus'} {abs(eps):g} of its mode {mode:.0f}"
    return f"Start {where}: p* = {float(run['p_lo']):.4g}, J = {run['J']}"


def chosen(runs):
    """the double-double runs from solution 3 at the margin of 1.4, each start on its finest grid"""
    best = {}
    for r in runs:
        if r["sol"] != "3" or r["dd"] != "1" or float(r["margin"]) != 1.4 or r["aim"] or not r["zeros_shared"]:
            continue
        key = (float(r["eps"]) != 0, int(r["mode"]) if float(r["eps"]) else 0, -float(r["eps"]))
        if key not in best or int(r["J"]) > int(best[key]["J"]):
            best[key] = r
    return [best[k] for k in sorted(best)]


def closest(runs, zeros):
    """the float64 run with a second number (a small share of mode 2) that comes closest to solution 2 before it reaches solution 1"""
    def pass_(run):
        best = float("inf")
        for r in zeros:
            if r["run"] != run["run"] or r["end"] != "lo":
                continue
            if float(r["dist_solution1"]) < NEAR:
                break
            if r["dist_solution2"] != "nan":
                best = min(best, float(r["dist_solution2"]))
        return best
    return min((r for r in runs if r["sol"] == "3" and r["dd"] == "0" and r["mode"] == "2" and r["J"] == "60" and float(r["margin"]) == 1.4
                and not r["aim"] and r["zeros_shared"] and 0 < abs(float(r["eps"])) < 1e-3), key=pass_)


def draw(drop=False):
    zeros, runs = read("zeros"), read("runs")
    colors = solution_colors.ramp([1, 2, 3, 4, 5])
    svg = G.Svg(900)
    y = G.caption(svg, 60, 30, "Where a collapse goes that starts next to solution 3, D = 12",
                  "Distance of the state at each zero of dφ/du at the center to solutions 1, 2 and 3 (largest difference inside the "
                  f"past light cone over the solution's largest φ). Dashed: {NEAR:g}.")
    picked = chosen(runs) + [closest(runs, zeros)]
    nmax = max(int(r["zeros_shared"]) for r in picked)
    G.legend(svg, 870, y - 4, [(f"solution {k}", colors[k]) for k in (1, 2, 3)])
    y += 16
    count = 0
    for run in picked:
        title = label(run) + ("" if run["dd"] == "1" else ", float64: both numbers tuned to pass solution 2")
        svg.text(90, y + 4, title, size=12, fill=G.INK)
        X, Y = G.axes(svg, 90, y + 14, 780, 140, (1, nmax), (FLOOR, TOP, "log"), "zero of dφ/du at the center", "distance, relative",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        path(svg, [(X(1), Y(NEAR)), (X(nmax), Y(NEAR))], "#7a7668", 1, "5 4")
        seq = [r for r in zeros if r["run"] == run["run"] and r["end"] == "lo" and int(r["zero"]) <= int(run["zeros_shared"])]
        for i, k in enumerate((1, 2, 3)):
            pts = [(int(r["zero"]), min(max(float(r[f"dist_solution{k}"]), FLOOR), TOP)) for r in seq
                   if r[f"dist_solution{k}"] != "nan"]
            if drop and run is picked[0] and k == 1:
                pts.pop(len(pts) // 2)
            if not pts:
                continue
            path(svg, [(X(n), Y(v)) for n, v in pts], colors[k], 1.2)
            for n, v in pts:
                G.marker(svg, G.SHAPES[i], X(n), Y(v), colors[k], f"{run['run']}, zero {n}: {v:.2e} from solution {k}")
                count += 1
        y += 225
    h = G.footnote(svg, ["aim_three.py: double-double (last panel float64), C .45, margin 1.4",
                         "data/aim_three_*.csv; values off the axis at its ends"], "", [], y + 4, REPO)
    return svg.finish(h), count


if __name__ == "__main__":
    out = os.path.join(DATA, "aim_three.svg")
    text, count = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        with open(out, encoding="utf-8") as h:
            ok = h.read() == text
        print(("PASS" if ok else "FAIL") + f": {count} points, the stored picture is {'the same' if ok else 'another one'}")
        sys.exit(int(not ok))
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        h.write(text)
    print(f"{out}: {count} points")
