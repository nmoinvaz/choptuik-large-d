#!/usr/bin/env python3
"""plot_chain_meetings.py: where the first two growing rates of solutions 2 to 4 meet (#1326; notes/CHAIN_FINITE_D.md section 3).

    python3 solver/newmath/plot_chain_meetings.py [OUT.svg]     chain_meetings.svg: left, half the distance between the two rates against D (below zero: two real rates), from
                                                                chain_finite_pairs.csv (the block nearest the known modes) and chain_finite_rates.csv; right, the median meeting of
                                                                chain_finite_meetings.csv against the solution number, with the line through the three carried to solution 5 (a forecast)
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp"), os.path.join(HERE, "..", "proof")]
import data_graphs as G
import la
from solution_colors import ramp

KS = (2, 3, 4)


def rows(name):
    return csv.DictReader(open(os.path.join(HERE, name)))


def points():
    """{solution: [(D, signed square of the half-distance)]}, by D"""
    best = {}
    for r in rows("chain_finite_pairs.csv"):
        key = int(r["solution"]), float(r["D"]); off = float(r["known_modes_off_by"])
        if key not in best or off < best[key][0]: best[key] = off, float(r["sq"])
    for r in rows("chain_finite_rates.csv"):
        k = int(r["solution"])
        if k in KS and r["m"] == "1" and r["D"] != "inf" and r["keep"] == "1": best.setdefault((k, float(r["D"])), (0.0, float(r["Im"]) ** 2))
    return {k: sorted((d, s) for (j, d), (_, s) in best.items() if j == k) for k in KS}


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "chain_meetings.svg")
    pts = points(); med = {k: float(np.median([float(r["meeting_D"]) for r in rows("chain_finite_meetings.csv") if int(r["solution"]) == k])) for k in KS}
    b, a = la.polyfit(list(KS), [med[k] for k in KS], 1); five = a + 5 * b; col = ramp([2, 3, 4, 5])
    half = lambda s: np.sign(s) * abs(s) ** 0.5
    for k in KS: print(f"solution {k}: meeting at D {med[k]:.3f};", ", ".join(f"D {d:g} {half(s):+.4f}" for d, s in pts[k] if d <= 50))
    print(f"steps {med[3] - med[2]:.2f}, {med[4] - med[3]:.2f}; line D = {a:.2f} + {b:.2f} k, solution 5 at {five:.1f} (forecast)")
    svg = G.Svg(1000, surface="#ffffff")
    top = G.caption(svg, 16, 26, "The first two growth dots meet at evenly spaced dimensions",
                    "Going to lower D (leftward), the two dots close in, meet on the zero line, and split into one fast and one slow steady rate.") + 34
    high = 400; svg.text(300, top - 16, "How far apart the two dots are", size=15, fill=G.INK, anchor="middle", weight=700)
    X, Y = G.axes(svg, 70, top, 470, high, (14, 50), (-0.25, 0.75), "dimension D", "half the distance between the dots", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: "" if v < 0 and abs(v) > 0.21 else f"{abs(v):g}")
    svg.line(70, Y(0), 540, Y(0), G.INK_SOFT, 1.5)
    svg.text(532, Y(0) - 8, "above the line: still swinging", size=12.5, fill=G.INK_SOFT, anchor="end")
    svg.text(532, Y(0) + 18, "below: two steady rates", size=12.5, fill=G.INK_SOFT, anchor="end")
    for k in KS:
        q = [p for p in pts[k] if p[0] < 50.5]; near = pts[k][:6]; x = lambda d: np.log(np.asarray(d) - 2)
        c = la.polyfit(x([d for d, _ in near]), [s for _, s in near], len(near) - 1); ds = np.linspace(q[0][0], min(q[-1][0], 49.9), 240)
        svg.add(f'<polyline fill="none" stroke="{col[k]}" stroke-width="2.5" points="' + " ".join(f"{X(d):.1f},{Y(half(np.polyval(c, x(d)))):.1f}" for d in ds) + '"/>')
        for d, s in q:
            if d <= 50:
                svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(half(s)):.1f}" r="5" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="1.2"><title>solution {k}, D {d:g}: {half(s):.4f}</title></circle>')
        svg.add(f'<path d="M{X(med[k]):.1f} {Y(0) - 9:.1f}V{Y(0) + 9:.1f}" stroke="{G.INK}" stroke-width="2.5"/>')
        d, s = [p for p in q if p[0] < 48][-1]; svg.text(X(d) - 10, Y(half(s)) - 10, f"solution {k}", size=13.5, fill=col[k], anchor="end", weight=700)
    svg.text(800, top - 16, "Where they meet", size=15, fill=G.INK, anchor="middle", weight=700)
    X, Y = G.axes(svg, 640, top, 320, high, (1.5, 5.5), (10, 45), "solution number", "dimension D of the meeting", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "",
                  yfmt=lambda v: f"{v:g}")
    svg.line(X(2), Y(a + 2 * b), X(4), Y(a + 4 * b), G.INK_SOFT, 2)
    for k in KS:
        svg.add(f'<circle cx="{X(k):.1f}" cy="{Y(med[k]):.1f}" r="7.5" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
        svg.text(X(k) + 14, Y(med[k]) + 16, f"{med[k]:.1f}", size=14, fill=G.INK, weight=700)
    svg.add(f'<circle cx="{X(5):.1f}" cy="{Y(five):.1f}" r="7.5" fill="none" stroke="{col[5]}" stroke-width="2.5"/>')
    svg.text(X(5) - 14, Y(five) - 10, f"forecast {five:.1f}, not solved yet", size=13, fill=G.INK, anchor="end")
    for k in KS[:2]: svg.text(X(k + 0.5) - 10, Y((med[k] + med[k + 1]) / 2) - 8, f"+{med[k + 1] - med[k]:.1f}", size=13, fill=G.INK_SOFT, anchor="end")
    h = G.footnote(svg, ["mode_finite.py on accurate states; the vertical marks are fitted meetings"], None, [], top + high + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h)); print("wrote", out, int(h))


if __name__ == "__main__":
    main()
