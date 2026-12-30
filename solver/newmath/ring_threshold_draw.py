#!/usr/bin/env python3
"""ring_threshold_draw.py: the picture of notes/RING_THRESHOLD.md, ring_threshold.svg.  Float64 only; needs the standard library and hp/data_graphs.py.

    ring_threshold_draw.py                        draw ring_threshold.svg from the tables beside it and print them
    ring_threshold_draw.py --check [--mutate=point|unit]
        re-reads the tables, works out where every mark of ring_threshold.svg must lie, and compares with the marks drawn (1 px).
        --mutate=point draws one value 5 % too high, --mutate=unit draws the turning angles in radians instead of units of pi; each must exit 1.

Left panel: the largest ring indicator M over a half echo of the stored solutions, held still (ring_threshold_held.csv, ring_threshold_held_s2.csv), against D.
A ring exists at some moment where M reaches 1.  Right panel: the largest angle a light ray turned before it left, for runs just below the threshold p*, against the
distance 1 - p/p* from it (ring_threshold_angles_gauss_2.csv, ring_threshold_angles_shell_2.csv, ring_threshold_angles_gauss_3.csv and
ring_threshold_angles_gauss_1.4.csv).  Solution 2 is a lower bound: its largest M sits at the edge x = 0.95 of the scan.
"""
import csv
import math
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import (INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, legend, marker)  # noqa: E402

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
SVG = os.path.join(HERE, "ring_threshold.svg")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH = 1080
LEFT = (80, 400)          # x, width of the left plot box
RIGHT = (600, 430)
DRANGE, MRANGE = (3.0, 80.0), (0.1, 100.0)
KRANGE, ARANGE = (1e-10, 0.3), (0.0, 7.0)
ANGLES = [("gauss D = 4", "ring_threshold_angles_gauss_2.csv"), ("shell D = 4", "ring_threshold_angles_shell_2.csv"),
          ("gauss D = 5", "ring_threshold_angles_gauss_3.csv"), ("gauss D = 3.4 (N 320)", "ring_threshold_angles_gauss_1.4.csv")]
PLOT_H, TOP = 300, 110


def held(path, shift):
    """D -> largest indicator, from the finest sample of each D"""
    best = {}
    for r in csv.DictReader(open(os.path.join(HERE, path))):
        if float(r["s"]) != shift:
            continue
        nq = int(re.search(r"_nq(\d+)", r["file"]).group(1))
        D = round(float(r["D"]), 4)
        if D not in best or nq > best[D][0]:
            best[D] = (nq, float(r["max_indicator"]))
    return {D: v[1] for D, v in best.items()}


def angles(path):
    """(1 - p/p*, largest angle in units of pi)"""
    rows = list(csv.DictReader(open(os.path.join(HERE, path))))
    return [(10.0 ** -int(r["k"]), float(r["max_angle_over_pi"])) for r in rows]


def data():
    d = {"s1_s0": held("ring_threshold_held.csv", 0.0), "s1_s1": held("ring_threshold_held.csv", 1.0),
         "s2_s0": held("ring_threshold_held_s2.csv", 0.0)}
    d["angles"] = [(name, angles(f)) for name, f in ANGLES if os.path.exists(os.path.join(HERE, f))]
    return d


def mapped(vals, rng, lo_px, hi_px, log):
    f = math.log10 if log else float
    return lo_px + (f(vals) - f(rng[0])) / (f(rng[1]) - f(rng[0])) * (hi_px - lo_px)


def marks(d):
    """every mark as (series label, x px, y px, title): the drawing and the check both start from this"""
    out = []
    x0, w = LEFT
    for label, key in (("solution 1, s = 0", "s1_s0"), ("solution 1, s = 1", "s1_s1"), ("solution 2, s = 0", "s2_s0")):
        for D, m in sorted(d[key].items()):
            if m >= MRANGE[0]:
                out.append((label, mapped(D, DRANGE, x0, x0 + w, True), mapped(m, MRANGE, TOP + PLOT_H, TOP, True), "%s: D = %g, largest M = %.4g" % (label, D, m)))
    x0, w = RIGHT
    for name, rows in d["angles"]:
        for k, a in rows:
            out.append((name, mapped(k, KRANGE, x0, x0 + w, True), mapped(a, ARANGE, TOP + PLOT_H, TOP, False), "%s: 1 - p/p* = %.0e, angle = %.4g pi" % (name, k, a)))
    return out


def corrupt(d, mutate):
    if mutate == "point":
        key = "s1_s0"
        D = sorted(d[key])[3]
        d[key][D] *= 1.05
    if mutate == "unit":
        d["angles"] = [(n, [(k, a * math.pi) for k, a in rows]) for n, rows in d["angles"]]
    return d


def fmt_k(v):
    return "1e%d" % round(math.log10(v))


def draw(d):
    svg = Svg(WIDTH)
    svg.text(16, 28, "Light rings: held still, and in the collapse of a scalar field", size=15, fill=INK, weight="bold")
    left = [("sol. 1, s = 0", SERIES[0], "circle"), ("sol. 1, s = 1", SERIES[1], "diamond"), ("sol. 2, s = 0 (lower bound)", SERIES[2], "square")]
    legend(svg, LEFT[0] + LEFT[1], 62, [(n, c) for n, c, _ in left])
    y = caption(svg, LEFT[0], 84, "Largest ring indicator over a half echo", "a ring exists at a moment where M reaches 1")
    xm, ym = axes(svg, LEFT[0], TOP, LEFT[1], PLOT_H, DRANGE + ("log",), MRANGE + ("log",), "dimension D", "largest M over the echo (log scale)",
                  xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    ym1 = ym(1.0)
    svg.line(LEFT[0], ym1, LEFT[0] + LEFT[1], ym1, INK, 1.5)
    svg.text(LEFT[0] + LEFT[1] - 4, ym1 - 5, "M = 1", size=11, fill=INK, anchor="end", weight="bold")
    legend(svg, RIGHT[0] + RIGHT[1], 62, [(n, SERIES[i]) for i, (n, _) in enumerate(d["angles"])])
    caption(svg, RIGHT[0], 84, "Largest angle a light ray turned, just below p*", "in units of pi; 2 is one full turn")
    xm2, ym2 = axes(svg, RIGHT[0], TOP, RIGHT[1], PLOT_H, KRANGE + ("log",), ARANGE, "distance from the threshold, 1 - p/p*", "largest turning angle (pi)",
                    xfmt=lambda v: fmt_k(v) if abs(math.log10(v) - round(math.log10(v))) < 1e-9 else "", yfmt=lambda v: "%g" % v)
    svg.line(RIGHT[0], ym2(2.0), RIGHT[0] + RIGHT[1], ym2(2.0), INK, 1.5)
    shapes = {"solution 1, s = 0": "circle", "solution 1, s = 1": "diamond", "solution 2, s = 0": "square"}
    colors = {"solution 1, s = 0": SERIES[0], "solution 1, s = 1": SERIES[1], "solution 2, s = 0": SERIES[2]}
    for i, (name, _) in enumerate(d["angles"]):
        colors[name], shapes[name] = SERIES[i], "circle"
    for label, x, yy, title in marks(d):
        marker(svg, shapes[label], x, yy, colors[label], title)
    return svg, ym1


def build(mutate=None):
    d = corrupt(data(), mutate)
    svg, _ = draw(d)
    stamp = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    srcs = ["tables: ring_threshold_held.csv, ring_threshold_held_s2.csv, ring_threshold_angles_*.csv, built at choptuik-large-d " + stamp]
    height = footnote(svg, srcs, "", ["largest M of solution 2 sits at the scan edge x = 0.95; points with M below 0.1 (solution 1 at D above 10) are not drawn"], TOP + PLOT_H + 50, REPO)
    return svg.finish(height), d


def parse_marks(text):
    root = ET.fromstring(text)
    out = []
    for g in root.iter("{http://www.w3.org/2000/svg}g"):
        title = g.find("{http://www.w3.org/2000/svg}title")
        shape = [e for e in g if not e.tag.endswith("title")][0]
        tag = shape.tag.split("}")[1]
        if tag == "circle":
            cx, cy = float(shape.get("cx")), float(shape.get("cy"))
        elif tag == "rect":
            cx, cy = float(shape.get("x")) + float(shape.get("width")) / 2, float(shape.get("y")) + float(shape.get("height")) / 2
        else:
            pts = [tuple(map(float, p.split(","))) for p in shape.get("points").split()]
            xs, ys = [p[0] for p in pts], [p[1] for p in pts]
            cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        out.append((title.text, cx, cy))
    return out


def check(mutate):
    drawn = parse_marks(build(mutate)[0])
    want = marks(data())
    bad = []
    if len(drawn) != len(want):
        bad.append("%d marks drawn, %d expected" % (len(drawn), len(want)))
    for (t, x, yy), (_, wx, wy, wt) in zip(drawn, want):
        if abs(x - wx) > 1.0 or abs(yy - wy) > 1.0:
            bad.append("%s: drawn (%.1f, %.1f), expected (%.1f, %.1f)" % (wt, x, yy, wx, wy))
    print("%d marks against the tables" % len(want))
    for b in bad:
        print("FAIL " + b)
    print("all checks passed" if not bad else "CHECK FAILED")
    sys.exit(1 if bad else 0)


def main():
    if "check" in KW:
        check(KW.get("mutate"))
    text, d = build()
    with open(SVG, "w") as f:
        f.write(text)
    print("%-22s %s" % ("series", "points"))
    for label, key in (("solution 1, s = 0", "s1_s0"), ("solution 1, s = 1", "s1_s1"), ("solution 2, s = 0", "s2_s0")):
        print("%-22s %s" % (label, " ".join("D%g:%.3f" % (D, m) for D, m in sorted(d[key].items()))))
    for name, rows in d["angles"]:
        print("%-22s %s" % (name, " ".join("%s:%.4f" % (fmt_k(k), a) for k, a in rows)))
    print("wrote", SVG)


if __name__ == "__main__":
    main()
