#!/usr/bin/env python3
"""Formula 3 of notes/CORE_FORMULAS.md on a solved solution: center, light cone and reversals of solution 4 at D = 4 on the map of size and field (#1326).

    python3 solver/newmath/core_formulas_plane.py [--check] [--plain=FILE] [--mutate=slope]    from the repository's root

Writes core_formulas_plane.svg beside this file. --check compares it and tests the slope of the reversals: the center must turn back where the line of slope sqrt(D - 1) from the light cone
says, by the same distance for solutions 3 to 6. Exit 1 on a miss. --plain=FILE writes the same picture with the words flip and wait. slope: 1 % off sqrt(3)"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import data_graphs as G  # noqa: E402

PICTURE = os.path.join(HERE, "core_formulas_plane.svg")
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
S3 = math.sqrt(3) * (1.03 if OPT.get("mutate") == "slope" else 1)
CENTER, CONE, TURN = "#eb6834", "#2a78d6", "#1baf7a"


def read(k):
    """half the period; functions of s = -ln(time left at the center): sqrt2 phi at the center, sqrt2 phi on the light cone, -ln of the size there"""
    R = [r for r in csv.DictReader(v for v in open(os.path.join(HERE, "solution_harmonics.csv"), encoding="utf-8") if v[0] != "#") if r["solution"] == str(k)]
    P = float(R[0]["period"])

    def sum_of(name):
        q = np.array([(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in R if r["function"] == name]).T
        return lambda s: (q[1] @ np.cos(np.outer(q[0], 2 * math.pi * s / P)) + q[2] @ np.sin(np.outer(q[0], 2 * math.pi * s / P)))
    center, cone, radius = (sum_of(v) for v in ("center", "cone", "radius"))
    return P / 2, lambda s: math.sqrt(2) * center(s), lambda s: math.sqrt(2) * cone(s), lambda s: s - np.log(radius(s))


def turns(k):
    """for the half period in which the field rises: where the line of the reversal leaves the light cone (sigma, -ln size), where the center turns back, and how far the line misses it"""
    h, center, cone, depth = read(k)
    s = np.linspace(-h / 2, 3 * h / 2, 40001)
    u, f, c = depth(s), cone(s), center(s)
    i = int(np.argmax(c * (abs(s - h / 2) < h / 2)))                       # the center's largest field
    best = S3 * f - u                                                      # constant along a line dsigma/d(-ln size) = 1/sqrt(3)
    j = int(np.argmax(np.where((u < s[i]) & (u > s[i] - 1.6 * h), best, -np.inf)))
    return (f[j], u[j]), (c[i], s[i]), S3 * c[i] - s[i] - best[j], h


def draw():
    h, center, cone, depth = read(4)
    (f0, u0), (c1, s1), _, _ = turns(4)
    plain = "plain" in OPT
    flip, wait = ("flip", "wait") if plain else ("reversal", "rest")
    svg, W, left, top, wide, tall = G.Svg(1120), 1120, 84, 122, 1000, 520
    lo, hi = s1 - 1.55 * h, s1 + 1.15 * h
    X, Y = (lambda v: left + wide * (v - lo) / (hi - lo)), (lambda v: top + tall * (8.6 - v) / 17.2)
    svg.text(left, 32, f"One collapse on the map of size and field: the {flip} is a straight line, the center bends", size=20, fill=G.INK, weight="bold")
    svg.text(left, 56, "Solution 4 in our four dimensions, solved. To the right everything gets smaller. Up and down: the field.", size=14)
    svg.text(left, 77, f"A {flip} starts on the light cone and runs in to the center along a straight line. Then the center turns back. The center slows down during a {wait}.", size=14)
    for v in (-8, -4, 0, 4, 8):
        svg.line(left, Y(v), left + wide, Y(v), G.GRID, 1)
        svg.text(left - 10, Y(v) + 5, f"{v:g}".replace("-", "−"), size=14, anchor="end")
    for j in range(math.ceil((lo - s1) / math.log(1000)), math.floor((hi - s1) / math.log(1000)) + 1):
        v = s1 + j * math.log(1000)
        svg.line(X(v), top, X(v), top + tall, G.GRID, 1)
        svg.text(X(v), top + tall + 22, "1" if j == 0 else f"{'1000' if j == -1 else '1/1000' if j == 1 else '1/10⁶' if j == 2 else '10⁶'}", size=14, anchor="middle")
    svg.text(left + wide / 2, top + tall + 48, "size, and at the center the time left (logarithmic)", size=15, fill=G.INK, anchor="middle")
    svg.text(left, top - 8, "field √2 φ", size=15, fill=G.INK)
    svg.add(f'<clipPath id="box"><rect x="{left}" y="{top}" width="{wide}" height="{tall}"/></clipPath><g clip-path="url(#box)">')
    for j in range(-2, 3):                                                 # the lines of the reversals, half a period apart
        a = (-1)**j
        u = np.array([u0, s1 + 1.2]) + j * h
        f = a * (f0 + (u - u0 - j * h) / S3)
        svg.add(f'<line x1="{X(u[0]):.1f}" y1="{Y(f[0]):.1f}" x2="{X(u[1]):.1f}" y2="{Y(f[1]):.1f}" stroke="{TURN}" stroke-width="3" stroke-dasharray="9 6"/>')
    s = np.linspace(lo - 4, hi + 4, 3000)
    for x, f, color in ((s, center(s), CENTER), (depth(s), cone(s), CONE)):
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="3.5" points="' + " ".join(f"{X(p):.1f},{Y(q):.1f}" for p, q in zip(x, f) if lo - 1 < p < hi + 1) + '"/>')
    svg.add("</g>")
    svg.text(X(s1 - 0.72 * h), Y(-3.4), "bent: the center slows down.", size=15, fill=CENTER, weight="bold")
    svg.text(X(s1 - 0.72 * h), Y(-4.5), "No formula yet.", size=15, fill=CENTER, weight="bold")
    y = top + tall + 82
    for color, dash, name, speed in ((CENTER, "", "center", "slope F, from 3 down to 1.4: c = 1/F"), (CONE, "", "light cone", f"slope 1 during a {wait}: light"), (TURN, ' stroke-dasharray="9 6"', f"{flip}, the exact line", "slope 1/√3, not fitted: c = √3")):
        svg.add(f'<line x1="{left}" y1="{y - 5}" x2="{left + 44}" y2="{y - 5}" stroke="{color}" stroke-width="3.5"{dash}/>')
        svg.text(left + 56, y, name, size=15, fill=color, weight="bold")
        svg.text(left + 250, y, speed, size=15)
        y += 25
    svg.text(left + 600, top + tall + 82, f"E = E(ln r + c σ): {flip} and steady center are one shape", size=15, fill=G.INK)
    svg.text(left + 600, top + tall + 107, "of one equation. Only the speed c differs.", size=15, fill=G.INK)
    low = G.footnote(svg, ["solver/newmath/solution_harmonics.csv, notes/CORE_FORMULAS.md"], None, [], y + 8)
    return svg.finish(low)


def check():
    off = [turns(k)[2] for k in (3, 4, 5, 6)]
    ok = max(off) - min(off) < 0.15
    print(("PASS " if ok else "FAIL ") + "the center turns back beside the line of the reversal by the same distance in solutions 3 to 6: " + " ".join(f"{v:.3f}" for v in off))
    same = open(PICTURE, encoding="utf-8").read() == draw() if "mutate" not in OPT else True
    print(("PASS " if same else "FAIL ") + "the picture is that of the script")
    return ok and same


if __name__ == "__main__":
    if "check" in OPT or "mutate" in OPT:
        sys.exit(0 if check() else 1)
    open(OPT.get("plain") or PICTURE, "w", encoding="utf-8").write(draw())
