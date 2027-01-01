#!/usr/bin/env python3
"""What a reduction to polynomials of degree m leaves out of the linearized light-ray flow, solutions 1 and 2 at D = 4.

    python3 solver/rt/plot_exist2.py [--check]

Reads solver/rt/data/exist2_majorant.csv (cone_majorant.py --csv) and draws solver/rt/data/exist2_tail.svg: the bound of the
part of degree above m after half an echo, against m, one line per solution, two resolutions each. The test needs it
far below 1. Diamonds: the same with every rounding upward, from solver/rt/data/exist2_tail.csv (cone_tail.py --csv), kind
certified, solution 2. The ring is the published bound for solution 1, 1.5e-9 for all degrees above 300 (Hernanz, technical report, 22
December 2026, end of his section 5.3). Numerical evidence in float64, not a proof. With --check the file on disk is
compared with the drawing and the exit code says whether it is current.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
import solution_colors  # noqa: E402

SRC = os.path.join(HERE, "data", "exist2_majorant.csv")
CERT = os.path.join(HERE, "data", "exist2_tail.csv")
OUT = os.path.join(HERE, "data", "exist2_tail.svg")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def main():
    rows = [(int(r["solution"]), int(r["n"]), int(r["m"]), float(r["edge_end"])) for r in csv.DictReader(open(SRC))]
    col = solution_colors.ramp([1, 2, 3, 4])
    svg = G.Svg(760)
    svg.text(16, 24, "Can the proof stop at a finite degree? At D = 4 it can, for solution 2 as for solution 1", size=14, fill=G.INK,
             weight="bold")
    svg.text(16, 42, "Each dot bounds what all polynomials above a degree still add after half an echo.", size=11)
    svg.text(16, 57, "Below the line at 1 the finite part decides. Solution 1 is below it from degree 200 on, solution 2 from degree 300 on.", size=11)
    x, y, w, h = 90, 84, 640, 360
    xm, ym = G.axes(svg, x, y, w, h, (150, 650), (-30, 10), "degree at which the polynomials are cut",
                    "bound of the part that is left out", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "1" if v == 0 else f"1e{v:g}")
    ya = ym
    ym = lambda v: ya(math.log10(v))
    svg.line(x, ym(1.0), x + w, ym(1.0), G.INK, 1.5)
    svg.text(x + w - 4, ym(1.0) - 6, "1: the cut must lie below", size=11, fill=G.INK, anchor="end", weight="bold")
    print("| solution | degree | coarse | fine |\n|---|---|---|---|")
    for s, name in ((1, "solution 1 (Choptuik's)"), (2, "solution 2")):
        pts = {}
        for so, n, m, e in rows:
            if so == s:
                pts.setdefault(m, {})[n] = e
        ms = sorted(pts)
        big = [max(pts[m].values()) for m in ms]
        svg.add(f'<polyline points="{" ".join(f"{xm(m):.1f},{ym(v):.1f}" for m, v in zip(ms, big))}" fill="none" stroke="{col[s]}" stroke-width="2"/>')
        for m in ms:
            for n, v in sorted(pts[m].items()):
                G.marker(svg, "circle", xm(m), ym(v), col[s], f"{name}, degree {m}, orbit of degree {n}: {v:.2e}")
            print(f"| {s} | {m} | " + " | ".join(f"{v:.3e}" for _, v in sorted(pts[m].items())) + " |")
        k = 3
        svg.text(xm(ms[k]) + (-12 if s == 1 else 12), ym(big[k]) + (16 if s == 1 else -22), name, size=12, fill=col[s],
                 anchor="end" if s == 1 else "start", weight="bold")
    for r in csv.DictReader(open(CERT)):
        if r["kind"] == "certified":
            G.marker(svg, "diamond", xm(int(r["m"])), ym(float(r["bound"])), G.INK, f"certified, solution 2, degree {r['m']}: {float(r['bound']):.1e}")
            print(f"| 2, certified | {r['m']} | {float(r['bound']):.3e} | |")
    svg.text(xm(450) + 12, ym(2.2e-9) - 4, "diamonds: certified for solution 2", size=11, fill=G.INK)
    svg.add(f'<circle cx="{xm(300):.1f}" cy="{ym(1.5e-9):.1f}" r="8" fill="none" stroke="{G.INK}" stroke-width="1.8"><title>published, solution 1: 1.5e-9</title></circle>')
    svg.text(xm(300) - 14, ym(1.5e-9) + 5, "ring: published, solution 1", size=11, fill=G.INK, anchor="end")
    hgt = G.footnote(svg, ["solver/rt/data/exist2_majorant.csv (solver/rt/cone_majorant.py)"], None,
                     ["dots: numerical evidence in float64, two resolutions that cover each other"], y + h + 52, REPO)
    text = svg.finish(hgt)
    if "--check" in sys.argv:
        same = os.path.exists(OUT) and open(OUT).read() == text
        print("current" if same else "STALE: run plot_exist2.py")
        return 0 if same else 1
    with open(OUT, "w") as f:
        f.write(text)
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
