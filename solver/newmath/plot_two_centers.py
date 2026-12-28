#!/usr/bin/env python3
"""two_centers.svg: the two ways the field behaves at the center, without and with an echo, at D = infinity.

Top: a sketch in radius and time. Each stripe leaves the center and goes out to the light cone at 45 degrees; its color is the field at the center when it left, from the
solved solution 1 of each family. Bottom: that field against log time, and J/2, the turns of the wave at the light cone, for solutions 1 to 11 (cone_law_J.csv, and
J = r2/2 of no_echo_list_infinity.csv). The field is sqrt(2n) phi, n = D - 2: without an echo it climbs by r per unit of log time.
The curves through the dots: without an echo the four-number formula of notes/NO_ECHO_FORMULA.md, with an echo a fit to solutions 1 to 100."""
import csv
import math
import os
import sys

import numpy as np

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
short = lambda s: 1.006 * math.sin(H[0][0] * s) - 0.018 * math.sin(3 * H[0][0] * s)
BETA = 0.91027216933946508, 0.10132344774462013, -0.011363736889742824, 0.000183351989  # notes/NO_ECHO_FORMULA.md
SHAPE = lambda k: np.stack([np.sqrt(k) * np.log(k), np.sqrt(k), np.ones_like(k)], 1)


def turns_climb(j):
    """r^2/4 of number j: 4/t^2 + t^2/2 = 2j + 3/2 + BETA in odd powers of t, r = 2/t - t"""
    lo, hi = 1e-6, 1.01
    for _ in range(100):
        t = (lo + hi) / 2
        up = 4 / t**2 + t**2 / 2 > 2 * j + 1.5 + sum(b * t ** (2 * i + 1) for i, b in enumerate(BETA))
        lo, hi = (t, hi) if up else (lo, t)
    return (2 / t - t) ** 2 / 4


def fit(top):
    """J/2 - k = a sqrt(k) ln k + b sqrt(k) + c by least squares over the echoing solutions up to top"""
    k = np.array(sorted(n for n in JE if n <= top), float)
    return np.linalg.lstsq(SHAPE(k), np.array([JE[int(n)] / 2 for n in k]) - k, rcond=None)[0]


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
    xm, ym = G.axes(svg, 66, y, 430, 270, (0, span), (-2.9, 5), "log time before the collapse, s = −ln|t|", "field at the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for f, c in ((climb, G.SERIES[2]), (swing, G.SERIES[6])):
        svg.add('<polyline points="' + " ".join(f"{xm(span * i / 400):.1f},{ym(f(span * i / 400)):.1f}" for i in range(401)) + f'" fill="none" stroke="{c}" stroke-width="2.5"/>')
    svg.text(xm(2.55), ym(3.75), "without an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    svg.text(xm(2.55), ym(3.75) + 17, "field = s", size=12, fill=G.INK, anchor="end")
    svg.text(xm(span) - 4, ym(-1.62), "with an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    svg.text(xm(span) - 4, ym(-1.62) + 17, "field ≈ 1.006 sin(3.822 s) − 0.018 sin(3 · 3.822 s)", size=12, fill=G.INK, anchor="end")
    a, b, h = xm(ECHO * 0.25), xm(ECHO * 1.25), ym(1.45)
    svg.line(a, h, b, h, G.INK)
    for p in (a, b):
        svg.line(p, h - 4, p, h + 4, G.INK)
    svg.text(a, h - 7, f"one echo, {ECHO:.2f}", size=12, fill=G.INK)

    G.caption(svg, 560, y - 32, "Turns of the wave at the light cone", "Each next solution adds about")
    svg.text(560, y - 1, "½ turn without; 1.5 falling toward 1 with.", size=11)
    N = range(1, 12)
    xn, yn = G.axes(svg, 604, y + 14, 226, 256, (0, 12), (0, 20), "number of the solution, k", "turns", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    c3 = fit(100)
    law = lambda k: k + float(SHAPE(np.array([float(k)]))[0] @ c3)
    for c, f in ((G.SERIES[2], turns_climb), (G.SERIES[6], law)):
        svg.add('<polyline points="' + " ".join(f"{xn(1 + i / 10):.1f},{yn(f(1 + i / 10)):.1f}" for i in range(101)) + f'" fill="none" stroke="{c}" stroke-width="1.5"/>')
    for c, v in ((G.SERIES[2], {n: R2[n] / 4 for n in N}), (G.SERIES[6], {n: JE[n] / 2 for n in N})):
        for n in N:
            svg.add(f'<circle cx="{xn(n):.1f}" cy="{yn(v[n]):.1f}" r="4.5" fill="{c}"><title>solution {n}: {v[n]:.2f} turns</title></circle>')
    svg.text(xn(0.3), yn(18.6), "with an echo", size=12, fill=G.INK, weight="bold")
    svg.text(xn(0.3), yn(18.6) + 17, "≈ k + √k (0.976 + 0.098 ln k) − 0.07", size=12, fill=G.INK)
    svg.text(xn(11.8), yn(1.75), "without an echo", size=12, fill=G.INK, anchor="end", weight="bold")
    svg.text(xn(11.8), yn(1.75) + 15, "≈ k/2 − 5/8 + 0.4/√k", size=12, fill=G.INK, anchor="end")
    for n in (1, 2, 10, 11, 90, 100):
        if n > 11:
            print(f"solution {n}: turns with an echo {JE[n] / 2:.3f}")
            continue
        print(f"solution {n:2d}: turns without an echo {R2[n] / 4:.3f}, with {JE[n] / 2:.3f}")
    print(f"field with an echo: {min(swing(span * i / 999) for i in range(999)):.3f} to {max(swing(span * i / 999) for i in range(999)):.3f}, echo {ECHO:.6f}")
    k = np.array(sorted(JE), float)
    off = lambda c: abs(k + SHAPE(k) @ c - np.array([JE[int(n)] / 2 for n in k]))
    print(f"with an echo, turns = k + {c3[0]:.4f} sqrt(k) ln k + {c3[1]:.4f} sqrt(k) {c3[2]:+.4f}: off by at most {off(c3).max():.3f}; fitted to 1-50 only: {off(fit(50))[k > 50].max():.3f} up to 100")
    print("without an echo, four-number formula: off by at most", f"{max(abs(turns_climb(n) - R2[n] / 4) for n in R2):.1e};", "k/2 - 5/8 + 0.4/sqrt(k):", f"{max(abs(n / 2 - 0.625 + 0.4 / math.sqrt(n) - R2[n] / 4) for n in N):.3f} up to solution 11")
    short_law = max(abs(n + math.sqrt(n) * (0.976 + 0.098 * math.log(n)) - 0.07 - JE[n] / 2) for n in N)
    print(f"as printed on the graph: field {max(abs(short(span * i / 999) - swing(span * i / 999)) for i in range(999)):.4f}, turns {short_law:.3f} up to solution 11")
    h = G.footnote(svg, ["Solved solutions at infinite D; top, bottom left: solution 1 of each kind"], None, [], y + 270 + 40, "https://github.com/nmoinvaz/choptuik-large-d")
    open(path, "w").write(svg.finish(h))


if __name__ == "__main__":
    draw(os.path.join(HERE, "two_centers.svg"))
