#!/usr/bin/env python3
"""two_centers.svg: the two ways the field behaves at the center, without and with an echo, at D = infinity.

Top: a sketch in radius and time. Each stripe leaves the center and goes out to the light cone at 45 degrees; its color is the field at the center when it left, from the
solved solution 1 of each family. Bottom: that field against log time, and J/2, the turns of the wave at the light cone, for solutions 1 to 11 (cone_law_J.csv, and
J = r2/2 of no_echo_list_infinity.csv). The field is sqrt(2n) phi, n = D - 2: without an echo it climbs by r per unit of log time."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

rows = lambda *p: csv.DictReader(open(os.path.join(HERE, *p)))
H = [(float(r["omega"]), int(r["harmonic"]), complex(float(r["re"]), float(r["im"]))) for r in rows("..", "inner_conv", "data", "ladder_inf_center.csv") if r["solution"] == "1"]
R2 = {int(r["number"]): float(r["r2"]) for r in rows("no_echo_list_infinity.csv")}
JE = {int(r["solution"]): float(r["J"]) for r in rows("cone_law_J.csv") if r["D"] == "inf"}
ECHO = 2 * math.pi / H[0][0]
UP, DOWN = G.SERIES[1], G.SERIES[0]
swing = lambda s: sum((c * complex(math.cos(h * o * s), math.sin(h * o * s))).imag / h for o, h, c in H)
climb = lambda s: math.sqrt(R2[1]) * s


def picture(svg, x, y, side, field, top, title, sub, slices):
    """time up, radius right; the collapse at (x, y), the start of the picture side below it"""
    svg.text(x, y - 44, title, size=14, fill=G.INK, weight="bold")
    svg.text(x, y - 27, sub, size=12)
    end = 6.0
    for i in range(slices):
        a, b = end * i / slices, end * (i + 1) / slices
        v = field((a + b) / 2)
        ta, tb = side * math.exp(-a), side * math.exp(-b)
        pts = [(x, y + ta), (x + ta / 2, y + ta / 2), (x + tb / 2, y + tb / 2), (x, y + tb)]
        svg.add(
            f'<polygon points="{" ".join(f"{p:.1f},{q:.1f}" for p, q in pts)}" fill="{UP if v > 0 else DOWN}" '
            f'fill-opacity="{0.05 + 0.9 * min(1, abs(v) / top):.2f}" shape-rendering="crispEdges"/>'
        )
    svg.line(x, y, x, y + side, G.INK, 3)
    svg.line(x, y, x + side / 2 + 14, y + side / 2 + 14, G.INK, 2)
    svg.add(f'<circle cx="{x}" cy="{y}" r="5" fill="{G.INK}"/>')
    svg.text(x + 12, y + 2, "collapse", size=12, fill=G.INK)
    svg.text(x + side / 2 + 20, y + side / 2 + 18, "light cone", size=12, fill=G.INK)
    mid = y + side * 0.62
    svg.add(f'<text x="{x - 10}" y="{mid:.0f}" font-size="12" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 {x - 10} {mid:.0f})">center, time runs up</text>')
    svg.text(x + 4, y + side + 18, "radius →", size=12)
    q = side * 0.30
    svg.add(f'<polyline points="{x + q + 22:.0f},{y + side - q + 34:.0f} {x + q + 62:.0f},{y + side - q - 6:.0f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1.5"/>')
    svg.add(f'<polygon points="{x + q + 66:.0f},{y + side - q - 10:.0f} {x + q + 55:.0f},{y + side - q - 6:.0f} {x + q + 62:.0f},{y + side - q + 1:.0f}" fill="{G.INK_SOFT}"/>')
    svg.text(x + q + 56, y + side - q + 22, "waves go out", size=12)


def draw(path):
    svg = G.Svg(860)
    y = G.caption(svg, 16, 26, "Two kinds of collapse, seen from the center", "A sketch: each stripe is a wave that leaves the center. Its color is the field at the center at that moment.")
    top = y + 62
    picture(svg, 60, top, 330, climb, 3.0, "Without an echo", "The field climbs and never turns back.", 220)
    picture(svg, 490, top, 330, swing, 1.0, "With an echo", "The field swings up and down, faster and faster.", 220)
    k = top + 330 + 42
    for i, (c, t) in enumerate(((UP, "field above zero"), (DOWN, "field below zero"))):
        svg.add(f'<rect x="{60 + 150 * i}" y="{k - 10}" width="12" height="12" fill="{c}"/>')
        svg.text(78 + 150 * i, k, t, size=12, fill=G.INK)
    svg.text(364, k, "Stronger color: further from zero.", size=12)

    y = G.caption(svg, 16, k + 44, "The same field against log time", "One unit to the right is 2.7 times closer to the collapse.")
    y += 14
    span = 3 * ECHO
    xm, ym = G.axes(svg, 66, y, 430, 270, (0, span), (-1.5, 5), "log time before the collapse, −ln|t|", "field at the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for f, c in ((climb, G.SERIES[2]), (swing, G.SERIES[6])):
        svg.add('<polyline points="' + " ".join(f"{xm(span * i / 400):.1f},{ym(f(span * i / 400)):.1f}" for i in range(401)) + f'" fill="none" stroke="{c}" stroke-width="2.5"/>')
    svg.text(xm(2.35), ym(3.3), "without an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    svg.text(xm(span) - 4, ym(-1.32), "with an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    a, b, h = xm(ECHO * 0.25), xm(ECHO * 1.25), ym(1.45)
    svg.line(a, h, b, h, G.INK)
    for p in (a, b):
        svg.line(p, h - 4, p, h + 4, G.INK)
    svg.text(a, h - 7, f"one echo, {ECHO:.2f}", size=12, fill=G.INK)

    G.caption(svg, 560, y - 32, "Turns of the wave at the light cone", "Each next solution adds about")
    svg.text(560, y - 1, "½ turn without; 1.5 falling toward 1 with.", size=11)
    N = range(1, 12)
    xn, yn = G.axes(svg, 604, y + 14, 226, 256, (0, 12), (0, 16), "number of the solution", "turns", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for c, v in ((G.SERIES[2], {n: R2[n] / 4 for n in N}), (G.SERIES[6], {n: JE[n] / 2 for n in N})):
        for n in N:
            svg.add(f'<circle cx="{xn(n):.1f}" cy="{yn(v[n]):.1f}" r="4.5" fill="{c}"><title>solution {n}: {v[n]:.2f} turns</title></circle>')
    svg.text(xn(8.2), yn(13.2), "with an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    svg.text(xn(11.8), yn(1.0), "without an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    for n in (1, 2, 10, 11, 90, 100):
        if n > 11:
            print(f"solution {n}: turns with an echo {JE[n] / 2:.3f}")
            continue
        print(f"solution {n:2d}: turns without an echo {R2[n] / 4:.3f}, with {JE[n] / 2:.3f}")
    print(f"field with an echo: {min(swing(span * i / 999) for i in range(999)):.3f} to {max(swing(span * i / 999) for i in range(999)):.3f}, echo {ECHO:.6f}")
    h = G.footnote(svg, ["Solved solutions at infinite D; top, bottom left: solution 1 of each kind"], None, [], y + 270 + 40, "https://github.com/nmoinvaz/choptuik-large-d")
    open(path, "w").write(svg.finish(h))


if __name__ == "__main__":
    draw(os.path.join(HERE, "two_centers.svg"))
