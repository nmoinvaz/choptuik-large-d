#!/usr/bin/env python3
"""plot_aim_tune.py [--check] [--mutate=drop]: data/aim_tune.svg from aim_tune.py table's CSV files (notes/AIM_TUNE.md, #1331).
Top: the field at the center, (T - u) d phi/du, against ln(T - u) on one end of one border.  Bottom: the distance of every zero's
state to solutions 1 and 2, and the difference of the two ends of each border.  --check compares the stored picture with a new one
and exits 1 when they differ (--mutate=drop leaves one point out).  Stdlib only."""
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
SHOWN = "s2_m2_e1e-3_J80"   # the run of the top panel
NEUTRAL = "#7a7668"


def read(stem):
    with open(os.path.join(DATA, f"aim_tune_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def path(svg, pts, color, width=1.5, dash=""):
    d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f} {y:.1f}" for i, (x, y) in enumerate(pts))
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def draw(drop=False):
    zeros, field, refs, runs = read("zeros"), read("field"), read("refs"), read("runs")
    colors = solution_colors.ramp([1, 2, 3, 4, 5])
    one, two = colors[1], colors[2]
    amp = {k: float(next(r["amp_center"] for r in refs if r["solution"] == k)) for k in ("1", "2")}
    hom = 1 / math.sqrt(22)
    svg = G.Svg(900)

    y0 = G.caption(svg, 60, 30, "The field at the center on the border between collapse and dispersal, D = 12",
                   f"(T − u) dφ/du at r = 0 against the time left, run {SHOWN}. Dashed: the largest value on solution 1, on solution 2 "
                   "and on the homogeneous collapse.")
    pts = [(-math.log(float(r["T_minus_u"])), float(r["T_minus_u_dphidu"])) for r in field
           if r["run"] == SHOWN and r["end"] == "lo" and 1e-10 < float(r["T_minus_u"])]
    if drop:
        pts.pop(len(pts) // 2)
    lo, hi = math.floor(min(p[0] for p in pts)), math.ceil(max(p[0] for p in pts))
    X, Y = G.axes(svg, 90, y0, 780, 260, (lo, hi), (-1.5, 1.5), "−ln(T − u), later to the right", "(T − u) dφ/du at the center",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for level, color in ((amp["1"], one), (amp["2"], two), (hom, NEUTRAL)):
        for sign in (1, -1):
            path(svg, [(X(lo), Y(sign * level)), (X(hi), Y(sign * level))], color, 1.5, "6 4")
    path(svg, [(X(x), Y(max(-1.5, min(1.5, y)))) for x, y in pts], G.INK, 1.2)
    G.legend(svg, 870, y0 - 6, [("solution 1", one), ("solution 2", two), ("homogeneous collapse", NEUTRAL)])

    names = [r["run"] for r in runs if r["run"].startswith("s2_m") and r["run"].endswith("_J80") and float(r["eps"]) >= 1e-3]
    y1 = G.caption(svg, 60, y0 + 320, "Distance of each zero's state to the two solutions",
                   "Largest difference inside the past light cone over the solution's largest φ, same frame, nothing fitted. "
                   "Lower end of each border.")
    nmax = max(int(r["zero"]) for r in zeros if r["run"] in names and r["end"] == "lo")
    X, Y = G.axes(svg, 90, y1, 780, 250, (1, nmax), (1e-5, 2, "log"), "number of the zero of dφ/du at the center",
                  "distance", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    count = 0
    for i, name in enumerate(names):
        for key, color, k in (("dist_solution1", one, 1), ("dist_solution2", two, 2)):
            seq = [(int(r["zero"]), float(r[key])) for r in zeros if r["run"] == name and r["end"] == "lo" and r[key] != "nan"]
            path(svg, [(X(n), Y(max(v, 1e-5))) for n, v in seq], color, 1)
            for n, v in seq:
                G.marker(svg, G.SHAPES[i], X(n), Y(max(v, 1e-5)), color, f"{name}, zero {n}: {v:.2e} from solution {k}")
                count += 1

    y2 = G.caption(svg, 60, y1 + 310, "Difference between the two ends of each border",
                   "Largest difference of the two states at the same zero. Dashed: growth by 13.3 per half echo, solution 1's one "
                   "growing mode.")
    X, Ylog = G.axes(svg, 90, y2, 780, 220, (1, nmax), (-16, 0), "number of the zero of dφ/du at the center",
                     "difference of the ends", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{10.0 ** v:.0e}")

    def Y(v):
        return Ylog(math.log10(v))
    anchor = None
    for i, name in enumerate(names):
        seq = [(int(r["zero"]), float(r["lo_hi_difference"])) for r in zeros
               if r["run"] == name and r["end"] == "lo" and r["lo_hi_difference"] != "nan" and float(r["lo_hi_difference"]) > 1e-16]
        path(svg, [(X(n), Y(v)) for n, v in seq], G.INK_SOFT, 1)
        for n, v in seq:
            G.marker(svg, G.SHAPES[i], X(n), Y(v), G.INK_SOFT, f"{name}, zero {n}: the ends differ by {v:.2e}")
            count += 1
        if name == SHOWN:
            anchor = next((n, v) for n, v in seq if 1e-10 < v)
    n0, v0 = anchor
    n1 = n0 + math.log(1e-2 / v0) / math.log(13.3)
    path(svg, [(X(n0), Y(v0 * 30)), (X(n1), Y(0.3))], NEUTRAL, 1.5, "5 4")
    lx = 100
    for i, name in enumerate(names):
        _, mode, eps, _ = name.split("_")
        label = f"mode {mode[1:]}, ε {eps[1:]}"
        G.marker(svg, G.SHAPES[i], lx, y2 + 270, G.INK_SOFT, label)
        svg.text(lx + 10, y2 + 274, label, size=11, fill=G.INK)
        lx += 10 + G.text_width(label, 11) + 28
    h = G.footnote(svg, ["solver/matter/aim_tune.py: J 80, double-double field, C .45, margin 1.6",
                         "solver/matter/data/aim_tune_*.csv"], "", [], y2 + 286, REPO)
    return svg.finish(h), count


if __name__ == "__main__":
    out = os.path.join(DATA, "aim_tune.svg")
    text, count = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        with open(out, encoding="utf-8", newline="") as h:
            ok = h.read() == text
        print(("PASS" if ok else "FAIL") + f": {count} points, the stored picture is {'the same' if ok else 'another one'}")
        sys.exit(int(not ok))
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        h.write(text)
    print(f"{out}: {count} points")
