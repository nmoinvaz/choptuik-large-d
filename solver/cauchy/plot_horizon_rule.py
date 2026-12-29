#!/usr/bin/env python3
"""plot_horizon_rule.py [--check]: data/horizon_rule.svg, the first-harmonic part A of the wave at the inner horizon against omega with the rule's
curves (data/horizon_rule_ab.csv, horizon_rule_fit2.csv), and p1 against D, solved and by rule R2 (data/horizon_rule_p12.csv). With --check the file on disk is compared
with what the data give and the exit code is 0 when they agree, 1 when they differ."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

DATA = os.path.join(HERE, "data")
SHOW = (3, 4, 6, 8, 10)
FIT_SOLS = (1, 3, 5)


def read(name):
    with open(os.path.join(DATA, name)) as h:
        return list(csv.DictReader(h))


def main():
    ab = [r for r in read("horizon_rule_ab.csv") if float(r["D"]) >= 15]
    fit = {r["name"]: float(r["value"]) for r in read("horizon_rule_fit2.csv")}
    p1 = [r for r in read("horizon_rule_p12.csv") if 17 <= float(r["D"]) <= 80]
    col = {s: G.SERIES[i % len(G.SERIES)] for i, s in enumerate(sorted({int(r["solution"]) for r in ab} | set(SHOW)))}
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The first-harmonic wave follows exp(-pi omega) until it reaches a floor",
                  "|A| / |m1| of each replayed case against omega. Dashed: 2 exp(-pi omega), the free wave's size at large omega. Solid: rule R2's fit. Circles: solutions 1, 3, 5 (fitted); squares: the others.")
    top, height = y + 14, 300
    X, Y = G.axes(svg, 90, top, 880, height, (1.7, 3.8), (1e-5, 1e-2, "log"), "omega = 2 pi / echo period", "|A| / |m1|", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: f"{v:g}")
    grid = [1.7 + 0.01 * i for i in range(211)]
    svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="1.5" stroke-dasharray="6 4" points="'
            + " ".join(f"{X(w):.1f},{Y(2 * math.exp(-math.pi * w)):.1f}" for w in grid) + '"/>')
    svg.add(f'<polyline fill="none" stroke="{G.INK}" stroke-width="2" points="'
            + " ".join(f"{X(w):.1f},{Y(math.hypot(math.exp(-math.pi * (w + fit['d'])), fit['k'])):.1f}" for w in grid) + '"/>')
    for r in ab:
        s, w, a = int(r["solution"]), float(r["omega"]), float(r["abs_A"]) / float(r["abs_m1"])
        if 1.7 <= w <= 3.8 and 1e-5 <= a <= 1e-2:
            G.marker(svg, "circle" if s in FIT_SOLS else "square", X(w), Y(a), col[s], f"solution {s}, D {float(r['D']):g}: {a:.3g}")
    G.legend(svg, 970, top + 14, [(f"solution {s}", col[s]) for s in sorted(col) if any(int(r["solution"]) == s for r in ab)])
    top2 = top + height + 90
    y2 = G.caption(svg, 16, top2 - 30, "The wave that is left along the horizon, solved and by rule R2",
                   "p1 against D. Lines: solved. Dots: rule R2 with its constants fitted on solutions 1, 3 and 5 only.")
    X2, Y2 = G.axes(svg, 90, y2 + 4, 880, height, (17, 80), (1e-5, 3e-3, "log"), "D", "p1", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for s in SHOW:
        rows = sorted((float(r["D"]), float(r["p1"]), float(r["pred"])) for r in p1 if int(r["solution"]) == s)
        svg.add(f'<polyline fill="none" stroke="{col[s]}" stroke-width="2" points="' + " ".join(f"{X2(d):.1f},{Y2(o):.1f}" for d, o, _ in rows) + '"/>')
        for d, _, q in rows:
            svg.add(f'<circle cx="{X2(d):.1f}" cy="{Y2(q):.1f}" r="3" fill="{col[s]}" fill-opacity="0.55"/>')
    G.legend(svg, 970, y2 + 18, [(f"solution {s}", col[s]) for s in SHOW])
    h = G.footnote(svg, ["solver/cauchy/data/horizon_rule_ab.csv, horizon_rule_fit2.csv, horizon_rule_p12.csv"], None, ["numerical evidence"],
                   y2 + 4 + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(DATA, "horizon_rule.svg")
    if "--check" in sys.argv:
        same = os.path.exists(out) and open(out).read() == text
        print("horizon_rule.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
