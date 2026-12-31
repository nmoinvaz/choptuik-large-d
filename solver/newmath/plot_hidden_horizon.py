#!/usr/bin/env python3
"""plot_hidden_horizon.py: where the light rings end, and where the horizon at complex distance ends (notes/HIDDEN_HORIZON.md)

    plot_hidden_horizon.py [--out=hidden_horizon.svg]     draws hidden_horizon_omega.csv, hidden_horizon_pole.csv and hidden_horizon_rings.csv
    plot_hidden_horizon.py --check [--mutate=drop]        reads the SVG back: one dot for every point of the tables that belongs in it and no
                                                          other; exit 1 when not (--mutate=drop checks a drawing with one dot left out: exit 1)
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G
import solution_colors

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
OUT = KW.get("out", os.path.join(HERE, "hidden_horizon.svg"))
C = solution_colors.ramp([1, 2, 3, 4, 5])
END = {1: 3.46268, 2: 3.7412, 3: 3.87042, 4: 3.92747}      # RING_MAP.md, RING_END.md, RING_MAP.md, `hidden_horizon.py rings --solution=4`
LOW, HIGH, LEFT, RIGHT = -2.0, 1.0, 3.2, 4.25


def rows(name):
    with open(os.path.join(HERE, f"hidden_horizon_{name}.csv")) as f:
        return list(csv.DictReader(f))


def points():
    a = [(int(r["solution"]), float(r["D"]), float(r["estimate"])) for r in rows("omega")]
    b = [(int(r["solution"]), float(r["share"]), float(r["r_over_T"]), float(r["derived_r_over_T"])) for r in rows("pole") if float(r["D"]) == 4]
    return [q for q in a if LOW <= q[2] <= HIGH and LEFT <= q[1] <= RIGHT], b


def draw(drop=False):
    a, b = points()
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Where the light rings end, and where the hidden horizon ends",
                  "Four discretely self-similar solutions, one color each. Dots: computed from solved states.")
    x = 22
    for k in (1, 2, 3, 4):
        svg.add(f'<circle cx="{x + 6}" cy="{y + 18}" r="7" fill="{C[k]}"/>')
        svg.text(x + 19, y + 23, "Choptuik's solution" if k == 1 else f"solution {k}", size=14, fill=G.INK)
        x += 180 if k == 1 else 116

    top = y + 72
    svg.text(76, top - 14, "1. A solution has light rings only while its dots lie below the white line", size=16, fill=G.INK, weight=700)
    X, Y = G.axes(svg, 76, top, 880, 380, (LEFT, RIGHT), (LOW, HIGH), "spacetime dimension D", "least boost around the center, from the curvature alone",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(X(LEFT), Y(0), X(RIGHT), Y(0), G.INK, 2.6)
    for k in (1, 2, 3, 4):
        q = sorted((D, v) for s, D, v in a if s == k)
        svg.add(f'<polyline fill="none" stroke="{C[k]}" stroke-width="2.2" points="{" ".join(f"{X(D):.1f},{Y(v):.1f}" for D, v in q)}"/>')
        for D, v in q[1 if drop and k == 1 else 0:]:
            svg.add(f'<circle class="p1" cx="{X(D):.1f}" cy="{Y(v):.1f}" r="5" fill="{C[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {D:g}: {v:.4f}</title></circle>')
        u, w, r = X(END[k]), Y(0), 9
        svg.add(f'<polygon points="{u:.1f},{w - r:.1f} {u + r:.1f},{w:.1f} {u:.1f},{w + r:.1f} {u - r:.1f},{w:.1f}" fill="{C[k]}" stroke="{G.INK}" stroke-width="2.2"><title>the rings of solution {k} end at D {END[k]}</title></polygon>')
    svg.text(X(3.22), Y(0.62), "above the line: no light ring at a real distance", size=14, fill=G.INK)
    svg.text(X(3.72), Y(-1.72), "below the line: a pair of light rings", size=14, fill=G.INK)
    svg.text(X(3.22), Y(0.16), "diamonds: where the rings really end, found by following light", size=14, fill=G.INK)

    top += 380 + 118
    svg.text(76, top - 14, "2. Going from real time to complex time, the hidden horizon shrinks onto the center (D = 4)", size=16, fill=G.INK, weight=700)
    high = 1.05 * max(max(q[2], 0) for q in b)
    X, Y = G.axes(svg, 76, top, 880, 300, (0, 1), (0, high), "share of the way from the reversal (real time, 0) to the singular complex time of the center (1)",
                  "distance of the horizon from the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2g}")
    for k in (1, 2, 3, 4):
        q = sorted((s, r, d) for m, s, r, d in b if m == k)
        svg.add(f'<polyline fill="none" stroke="{C[k]}" stroke-width="2.2" points="{" ".join(f"{X(s):.1f},{Y(r):.1f}" for s, r, _ in q)}"/>')
        near = [(s, d) for s, r, d in q if d <= high and s >= 0.7]
        svg.add(f'<polyline fill="none" stroke="{G.INK}" stroke-width="2" stroke-dasharray="6 5" points="{" ".join(f"{X(s):.1f},{Y(d):.1f}" for s, d in near + [(1, 0)])}"/>')
        for s, r, _ in q:
            svg.add(f'<circle class="p2" cx="{X(s):.1f}" cy="{Y(r):.1f}" r="5.5" fill="{C[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}: {r:.4f} at {s:g} of the way</title></circle>')
    svg.text(X(0.62), Y(0.9 * high), "dashed: derived, (D - 1) times the time to the singularity", size=14, fill=G.INK)
    svg.text(X(0.03), Y(0.1 * high), "distance in shares of the time left at the reversal; light covers 1", size=14, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/hidden_horizon_omega.csv, hidden_horizon_pole.csv; raw I1335-lightpage, I1335-hidring-macm3, I1335-waves2-surface, I1326-quiet-mm5, #1335"], None,
                   ["numerical evidence; the dashed lines are derived for a homogeneous singularity"], top + 300 + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def check():
    a, b = points()
    text = draw(True) if KW.get("mutate") == "drop" else open(OUT).read()
    one, two = len(re.findall('class="p1"', text)), len(re.findall('class="p2"', text))
    values = [f"solution {k}, D {D:g}: {v:.4f}" in text for k, D, v in a] + [f"solution {k}: {r:.4f} at {s:g} of the way" in text for k, s, r, _ in b]
    ok = one == len(a) and two == len(b) and all(values)
    print(f"{'PASS' if ok else 'FAIL'} {one} of {len(a)} and {two} of {len(b)} dots, {sum(values)} of {len(values)} values found in the picture")
    return 0 if ok else 1


if __name__ == "__main__":
    if "check" in KW or "mutate" in KW:
        sys.exit(check())
    with open(OUT, "w") as f:
        f.write(draw())
    print(OUT)
