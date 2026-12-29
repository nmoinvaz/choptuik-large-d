#!/usr/bin/env python3
"""plot_mode_reaction.py [--check]: solver/newmath/mode_reaction.svg, how far the two lowest growth rates of solution 2 swing (the imaginary part) against D: a weak extra field alone,
the same with the geometry's response but without its part lop, and the solved rates (mode_reaction_pairs.csv, chain_finite_pairs.csv)"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402


def rows(name):
    with open(os.path.join(HERE, name), newline="") as f:
        return list(csv.DictReader(f))


def main():
    pairs, solved = rows("mode_reaction_pairs.csv"), {}
    for r in rows("chain_finite_pairs.csv"):
        if r["solution"] == "2" and r["block"] == "A" and float(r["D"]) < 30:
            solved[float(r["D"])] = float(r["sq"])
    pick = lambda off, scale: sorted((float(r["D"]), abs(float(r["rate_Im"]))) for r in pairs if r["harm"] == "-1" and r["off"] == off and not r["mutate"] and float(r["scale"]) == scale)
    series = [("light alone: a weak extra field, the geometry held fixed", G.SERIES[0], pick("", 0)),
              ("the geometry responds, but not the part that adds up outward from the center", G.SERIES[1], pick("lop", 1)),
              ("everything: the solved rates", G.SERIES[2], sorted((d, max(s, 0) ** .5) for d, s in solved.items()))]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "One part of the geometry's response pulls the two lowest dots of solution 2 together",
                  "At swing 0 the two dots sit on the axis: they have met. Leave that part out and they stay apart.")
    top, H = y + 18, 420
    X, Y = G.axes(svg, 90, top, 870, H, (17, 30), (0, 1.1), "dimension D", "swing of the two lowest dots (imaginary part of the rate)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "0" if abs(v) < 1e-9 else f"{v:.1f}")
    print("| | " + " | ".join(f"D {d:g}" for d, _ in series[2][2]) + " |\n|---|" + "---|" * len(series[2][2]))
    (d0, s0), (d1, s1) = sorted(solved.items())[:2]
    meet = d0 - s0 * (d1 - d0) / (s1 - s0)
    for name, c, pts in series:
        line = pts
        if c == G.SERIES[2]:   # straight in the square of the swing between two solved D
            line = [pts[0], (meet, 0)] + [(meet + (d1 - meet) * i / 20, (s1 * i / 20) ** .5) for i in range(1, 21)] + pts[2:]
        svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="2.4" points="' + " ".join(f"{X(d):.1f},{Y(v):.1f}" for d, v in line) + '"/>')
        for d, v in pts:
            svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="6" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.2"><title>D {d:g}: {v:.4f}</title></circle>')
        have = dict(pts)
        print(f"| {name} | " + " | ".join(f"{have[d]:.4f}" if d in have else "" for d, _ in series[2][2]) + " |")
    for (name, c, pts), (d, v, dy) in zip(series, ((18.06, 1.02, 0), (20.6, .62, 0), (24.0, .25, 0))):
        svg.text(X(d), Y(v) + dy, name, size=14, fill=c, weight=600)
    svg.add(f'<line x1="{X(meet):.1f}" y1="{Y(.09):.1f}" x2="{X(meet):.1f}" y2="{Y(.012):.1f}" stroke="{G.INK_SOFT}" stroke-width="1.4"/>')
    svg.text(X(meet) + 8, Y(.105), f"they meet at D {meet:.1f}", size=13, fill=G.INK, anchor="end")
    print(f"the swing reaches zero at D {meet:.2f}, a straight line in its square between D {d0:g} and {d1:g}")
    h = G.footnote(svg, ["mode_reaction_pairs.csv and chain_finite_pairs.csv in solver/newmath"], None, ["numerical evidence, solution 2 only"], top + H + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "mode_reaction.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("mode_reaction.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
