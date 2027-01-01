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
    y0 = G.caption(svg, 16, 26, "Each further solution sits where the next mode starts to grow. Without an echo that adds one growing mode, with an oscillating field two",
                   "Modes of a weak scalar field on spacetimes of rising strength, D = \u221e. Big dots: the self-similar solutions. The solution\u2019s own field is the mode that neither grows nor decays there.")
    x = 22
    for m in range(6):
        svg.add(f'<circle cx="{x + 6}" cy="{y0 + 18}" r="7" fill="{color[m]}"/>')
        svg.text(x + 19, y0 + 23, f"mode and solution {m + 1}", size=13, fill=G.INK)
        x += 156
    t, H = y0 + 78, 500
    svg.text(66, t - 16, "No echo: a real rate passes zero, one mode at a time", size=15, fill=G.INK, weight=700)
    svg.text(716, t - 16, "Oscillating field: a mode and its mirror pass, two at a time", size=15, fill=G.INK, weight=700)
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
    U, W = G.axes(svg, 716, t, 490, H, (0.6, 1.2), (2.9, 6.6), "strength of the field at the center", "frequency of the field", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    C = {}
    for q in rows("why_count_curves.csv"):
        a, w = float(q["strength"]), float(q["frequency"])
        if q["strength_240"] and abs(a - float(q["strength_240"])) < 0.005 and abs(w - float(q["frequency_240"])) < 0.02 and float(q["ratio"]) > 0.77:
            C.setdefault(int(q["index"]), []).append((a, w))
    for m, v in sorted(C.items()):
        pts = [(a, w) for a, w in v if 0.6 <= a <= 1.2 and 2.9 <= w <= 6.6]
        svg.add(f'<polyline fill="none" stroke="{color[m]}" stroke-width="2.6" points="' + " ".join(f"{U(a):.1f},{W(w):.1f}" for a, w in pts) + '"/>')
    sol = [(float(q["strength"]), float(q["frequency"])) for q in rows("why_count_toy.csv") if q["place"] == "at"]
    for m, (a, w) in enumerate(sol[:6]):
        svg.add(f'<circle cx="{U(a):.1f}" cy="{W(w):.1f}" r="8" fill="{color[m]}" stroke="{G.SURFACE}" stroke-width="1.5"><title>solution {m + 1}: strength {a:.5f}, frequency {w:.5f}, {2 * m} growing weak modes</title></circle>')
    at = lambda m, w: min((abs(q - w), a) for a, q in C[m])[1]  # the strength on curve m at the frequency w
    for m in range(7):
        w = 6.3 if m == 6 else sol[m][1] - 0.02
        left, right = at(m - 1, w) if m else 0.62, at(m, w) if m < 6 else 1.16
        svg.text(U((left + right) / 2), W(w) + 6, str(2 * m), size=17, fill=G.INK, anchor="middle", weight=700)
    svg.text(U(0.665), W(3.8), "growing", size=12.5, fill=G.INK, anchor="middle")
    svg.text(U(0.665), W(3.8) + 16, "modes", size=12.5, fill=G.INK, anchor="middle")
    svg.text(U(1.02), W(3.25), "on a curve one oscillating mode is marginal,", size=12.5, fill=G.INK, anchor="middle")
    svg.text(U(1.02), W(3.25) + 17, "at its dot it is the solution\u2019s own field", size=12.5, fill=G.INK, anchor="middle")
    end = G.footnote(svg, ["solver/newmath/why_count_lines.csv, why_count_curves.csv, why_count_toy.csv, #1326"], None,
                     ["numerical evidence; each dot at the left is a computed rate; gaps are places where two modes meet and have complex rates"], t + H + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(end)



if __name__ == "__main__":
    text = draw()
    if "--check" in sys.argv:
        with open(SVG) as f:
            same = f.read() == text
        print("why_count.svg matches the CSVs" if same else "why_count.svg is out of date")
        sys.exit(0 if same else 1)
    with open(SVG, "w") as f:
        f.write(text)
