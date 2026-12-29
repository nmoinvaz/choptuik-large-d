#!/usr/bin/env python3
"""plot_dot_slope.py [--check]: solver/newmath/dot_slope.svg, the paths of solution 7's growth rates worked out from D = infinity (L0 + a1 e + a2 e^2, dot_slope_second.csv) and the solved rates
(dot_slope_blind_solves.csv).  Prints the distance of every solved rate from its path."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

DS = [682.33, 314.917, 186.746, 127.92]


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def main():
    table = [r for r in read("dot_slope_second.csv") if (r["solution"], r["block"]) == ("7", "B")]
    solved = {D: [complex(float(s["L_re"]), float(s["L_im"])) for s in read("dot_slope_blind_solves.csv") if s["solution"] == "7" and float(s["D"]) == D] for D in DS}
    col, line = ramp([5, 6, 7, 8])[7], G.SERIES[9]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Infinite dimension already knows where every dot goes first",
                  "Solution 7. Gray lines: paths worked out from infinite D alone. Colored dots: solved at finite D, never used for the lines.")
    top, height = y + 30, 520
    X, Y = G.axes(svg, 90, top, 880, height, (1.6, 5.1), (-.35, 5.9), "growth rate", "swing (how fast the growing wave turns)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    print("| rate | " + " | ".join(f"D {D:g}" for D in DS) + " |\n|---|" + "---|" * len(DS))
    for r in table:
        L0, a1, a2 = (complex(float(r[f"{n}_re"]), float(r[f"{n}_im"])) for n in ("L0", "a1", "a2"))
        path = lambda e: L0 + a1 * e + a2 * e * e
        pts = [path(i / 40 / (DS[-1] - 2)) for i in range(41)]
        svg.add(f'<polyline fill="none" stroke="{line}" stroke-width="2.5" points="' + " ".join(f"{X(z.real):.1f},{Y(z.imag):.1f}" for z in pts) + '"/>')
        rest, off, top_dot = 0, [], r["m"] == "6"
        for D in DS:
            e = 1 / (D - 2)
            z = min(solved[D], key=lambda z: abs(z - path(e) - rest * e ** 3))
            rest = (z - path(e)) / e ** 3
            off.append(abs(z - path(e)))
            svg.add(f'<circle cx="{X(z.real):.1f}" cy="{Y(z.imag):.1f}" r="4.6" fill="{col}" stroke="{G.SURFACE}" stroke-width="1"><title>D {D:g}: {z.real:.3f}, {z.imag:.3f}</title></circle>')
            if top_dot:
                svg.text(X(z.real) - 11, Y(z.imag) + 4, f"D {D:.0f}", size=12, fill=G.INK, anchor="end")
        print(f"| {r['m']} | " + " | ".join(f"{v:.4f}" for v in off) + " |")
        svg.add(f'<circle cx="{X(L0.real):.1f}" cy="{Y(L0.imag):.1f}" r="6" fill="{G.SURFACE}" stroke="{col}" stroke-width="2.2"/>')
        if top_dot:
            svg.text(X(L0.real) - 11, Y(L0.imag) - 6, "infinite D", size=12, fill=G.INK, anchor="end")
    svg.line(90, Y(0), 970, Y(0), G.INK_SOFT, 1.2)
    lx, ly = X(1.68), top + 24
    svg.add(f'<circle cx="{lx}" cy="{ly}" r="6" fill="{G.SURFACE}" stroke="{col}" stroke-width="2.2"/>')
    svg.text(lx + 16, ly + 4, "dot at infinite D", size=13, fill=G.INK)
    svg.add(f'<circle cx="{lx}" cy="{ly + 22}" r="4.6" fill="{col}"/>')
    svg.text(lx + 16, ly + 26, "solved dot", size=13, fill=G.INK)
    svg.line(lx - 9, ly + 44, lx + 9, ly + 44, line, 2.5)
    svg.text(lx + 16, ly + 48, "predicted path", size=13, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/dot_slope_second.csv (paths), dot_slope_blind_solves.csv (solved dots)"], None, ["numerical evidence"], top + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "dot_slope.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("dot_slope.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
