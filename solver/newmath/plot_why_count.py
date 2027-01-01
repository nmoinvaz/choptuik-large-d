#!/usr/bin/env python3
"""plot_why_count.py [--check]: the picture of notes/WHY_2K_MINUS_1.md, from why_count_lines.csv, why_count_curves.csv and why_count_toy.csv, as
why_count.svg. --check exits 1 when the picture differs from the file."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

SVG = os.path.join(HERE, "why_count.svg")


def rows(name):
    with open(os.path.join(HERE, name), newline="") as f:
        return list(csv.DictReader(f))


def draw():
    R = [float(q["r"]) for q in rows("no_echo_phase.csv")][:8]
    color = ramp(list(range(6)))
    svg = G.Svg(1240)
    y0 = G.caption(svg, 16, 26, "A further solution exists where one more mode starts to grow: a single one if its rate is real, two if the mode oscillates",
                   "Modes of a weak scalar field on regular spacetimes, D = \u221e. Big dots: the self-similar solutions, where the solution\u2019s own field is the mode that neither grows nor decays.")
    x = 22
    for m in range(6):
        svg.add(f'<circle cx="{x + 6}" cy="{y0 + 18}" r="7" fill="{color[m]}"/>')
        svg.text(x + 19, y0 + 23, f"mode and solution {m + 1}", size=13, fill=G.INK)
        x += 156
    t, H = y0 + 78, 500
    svg.text(66, t - 16, "Without an echo: the passing rate is real, one mode at a time", size=15, fill=G.INK, weight=700)
    svg.text(716, t - 16, "With a frequency: the passing mode oscillates, two at a time", size=15, fill=G.INK, weight=700)
    X, Y = G.axes(svg, 66, t, 560, H, (0.8, 3.3), (-0.8, 2.6), "strength of the field (drift rate r)", "growth rate of the mode (above 0: it grows)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}".replace("-", "\u2212"))
    svg.line(X(0.8), Y(0), X(3.3), Y(0), G.INK, 1.6)
    for q in rows("why_count_lines.csv"):
        r, v = float(q["r"]), float(q["rate"])
        m = min(range(8), key=lambda i: abs(R[i] * (r - R[i]) - v))
        if 0.82 < r < 3.28 and -0.78 < v < 2.58 and m < 6:
            svg.add(f'<circle cx="{X(r):.1f}" cy="{Y(v):.1f}" r="2.2" fill="{color[m]}"/>')
    for m, (a, b) in enumerate(zip([0.8] + R[:6], R[:6] + [3.3])):
        svg.text((X(a) + X(min(b, 3.3))) / 2, Y(2.6) + 20, str(m), size=17, fill=G.INK, anchor="middle", weight=700)
        if m < 6 and a > 0.8:
            svg.line(X(a), Y(2.6), X(a), Y(0), G.GRID, 1)
    svg.text(X(0.86), Y(2.6) + 40, "growing modes", size=12.5, fill=G.INK)
    for m in range(6):
        svg.add(f'<circle cx="{X(R[m]):.1f}" cy="{Y(0):.1f}" r="8" fill="{color[m]}" stroke="{G.SURFACE}" stroke-width="1.5"><title>solution {m + 1}: r = {R[m]:.4f}, {m} growing weak modes</title></circle>')
    U, W = G.axes(svg, 716, t, 490, H, (0.6, 1.16), (2.8, 6.4), "strength of the field at the center", "frequency of the field", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    C = {}
    for q in rows("why_count_curves.csv"):
        C.setdefault(int(q["index"]), []).append((float(q["strength"]), float(q["frequency"])))
    for m, v in sorted(C.items()):
        pts = [(a, w) for a, w in v if 0.6 <= a <= 1.16 and 2.8 <= w <= 6.4]
        svg.add(f'<polyline fill="none" stroke="{color[m]}" stroke-width="2.6" points="' + " ".join(f"{U(a):.1f},{W(w):.1f}" for a, w in pts) + '"/>')
    sol = [(float(q["strength"]), float(q["frequency"])) for q in rows("why_count_toy.csv") if q["place"] == "at"]
    for m, (a, w) in enumerate(sol[:6]):
        svg.add(f'<circle cx="{U(a):.1f}" cy="{W(w):.1f}" r="8" fill="{color[m]}" stroke="{G.SURFACE}" stroke-width="1.5"><title>solution {m + 1}: strength {a:.5f}, frequency {w:.5f}, {2 * m} growing weak modes</title></circle>')
    for text, a, w in REGIONS:
        svg.text(U(a), W(w), text, size=17, fill=G.INK, anchor="middle", weight=700)
    svg.text(U(0.612), W(4.05) + 18, "growing modes", size=12.5, fill=G.INK)
    svg.text(U(0.612), W(4.05) + 34, "left of the first curve", size=12.5, fill=G.INK)
    end = G.footnote(svg, ["solver/newmath/why_count_lines.csv, why_count_curves.csv, why_count_toy.csv, #1326"], None,
                     ["On a curve at the right one oscillating mode neither grows nor decays; at its dot that mode has the field\u2019s own frequency. Two modes that come close at the left may leave the real line: gaps."], t + H + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(end)


REGIONS = [("0", 0.64, 4.05), ("2", 0.79, 4.9), ("4", 0.872, 5.15), ("6", 0.925, 5.45), ("8", 0.97, 5.7), ("10", 1.06, 5.95)]

if __name__ == "__main__":
    text = draw()
    if "--check" in sys.argv:
        with open(SVG) as f:
            same = f.read() == text
        print("why_count.svg matches the CSVs" if same else "why_count.svg is out of date")
        sys.exit(0 if same else 1)
    with open(SVG, "w") as f:
        f.write(text)
