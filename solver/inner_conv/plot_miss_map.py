#!/usr/bin/env python3
"""miss_map.svg: one setting against two, or how the wave misses at the light cone at D = infinity (miss_map.py).

Top: without an echo the miss is one number, whose sign is that of sin(pi j), j(r) of notes/NO_ECHO_FORMULA.md; it changes at each
solved r of no_echo_list_infinity.csv.  Below: with an echo the miss is a complex number; the color is its angle, from
data/miss_map.csv, drawn between the solves by straight interpolation."""

import base64
import csv
import math
import os
import struct
import sys
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

WHEEL = [G.SERIES[i] for i in (1, 3, 2, 0, 6, 4)]
BETA = 0.91027216933946508, 0.10132344774462013, -0.011363736889742824, 0.000183351989


def number(r):
    t = (math.sqrt(r * r + 8) - r) / 2
    return (4 / t**2 + t**2 / 2 - 1.5 - sum(b * t ** (2 * i + 1) for i, b in enumerate(BETA))) / 2


def picture(W, H):
    """the map as an indexed PNG, one of six colors for the angle of the miss"""
    rows = [tuple(map(float, r.values())) for r in csv.DictReader(open(f"{HERE}/data/miss_map.csv"))]
    xs, rs = (np.array(sorted({r[i] for r in rows})) for i in (0, 1))
    g = np.zeros((len(rs), len(xs)), complex)
    for r in rows:
        g[np.searchsorted(rs, r[1]), np.searchsorted(xs, r[0])] = complex(r[4], r[5])
    X, R = np.linspace(xs[0], xs[-1], W), np.linspace(rs[-1], rs[0], H)
    i, k = (np.clip(np.searchsorted(a, v, "right") - 1, 0, len(a) - 2) for a, v in ((rs, R), (xs, X)))
    u, v = ((R - rs[i]) / (rs[i + 1] - rs[i]))[:, None], ((X - xs[k]) / (xs[k + 1] - xs[k]))[None]
    at = lambda a, b: g[np.ix_(i + a, k + b)]
    m = (1 - u) * ((1 - v) * at(0, 0) + v * at(0, 1)) + u * ((1 - v) * at(1, 0) + v * at(1, 1))
    c = (np.floor(np.angle(m) / (2 * np.pi) * 6) % 6).astype(np.uint8)
    part = lambda t, d: struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d))
    pal = b"".join(bytes.fromhex(q[1:]) for q in WHEEL)
    raw = b"".join(b"\0" + row.tobytes() for row in c)
    return (xs, rs), b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">IIBBBBB", W, H, 8, 3, 0, 0, 0)) + part(b"PLTE", pal) + part(b"IDAT", zlib.compress(raw, 9)) + part(b"IEND", b"")


def dot(svg, x, y, n):
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="11" fill="#ffffff" stroke="#000000" stroke-width="2"/>')
    svg.add(f'<text x="{x:.1f}" y="{y + 4.5:.1f}" font-size="13" font-weight="bold" fill="#000000" text-anchor="middle">{n}</text>')


def main():
    r = {int(q["number"]): float(q["r"]) for q in csv.DictReader(open(f"{HERE}/../newmath/no_echo_list_infinity.csv"))}
    svg, x, w = G.Svg(860), 66, 770
    y = G.caption(svg, 16, 26, "Without an echo: one setting to find", "Color: which way the wave misses at the light cone. It hits only where the color changes. Those are the solutions.") + 16
    lo, hi = 0.6, 3.0
    xm = G.Axis(lo, hi, x, x + w)
    s = np.linspace(lo, hi, 4001)
    side = [math.floor(number(v)) % 2 for v in s]
    cuts = [0] + [i for i in range(1, len(s)) if side[i] != side[i - 1]] + [len(s) - 1]
    for a, b in zip(cuts, cuts[1:]):
        svg.add(f'<rect x="{xm(s[a]):.1f}" y="{y}" width="{xm(s[b]) - xm(s[a]):.1f}" height="70" fill="{WHEEL[0 if side[a] else 3]}"/>')
    for n in range(1, 6):
        dot(svg, xm(r[n]), y + 35, n)
    for v in (1, 1.5, 2, 2.5):
        svg.text(xm(v), y + 87, f"{v:g}", size=11, anchor="middle")
    svg.text(x + w / 2, y + 106, "how fast the field climbs", size=12, fill=G.INK, anchor="middle")
    worst = max(abs(s[c] - r[n]) for n, c in enumerate(cuts[1:-1], 1))
    print(f"without an echo: {len(cuts) - 2} color changes, at most {worst:.4f} from the solved values")

    y = G.caption(svg, 16, y + 150, "With an echo: two settings to find at once", "Six colors for the direction of the miss, like a clock. The wave hits only at the white dots, where all six colors meet.") + 16
    h = 380
    (xs, rs), png = picture(1000, 500)
    ax, ay = G.Axis(xs[0], xs[-1], x, x + w), G.Axis(rs[0], rs[-1], y + h, y)
    svg.add(f'<image x="{x}" y="{y}" width="{w}" height="{h}" preserveAspectRatio="none" href="data:image/png;base64,{base64.b64encode(png).decode()}"/>')
    for n in range(1, 6):
        svg.add(f'<circle cx="{ax(n):.1f}" cy="{ay(0):.1f}" r="4" fill="#ffffff" stroke="#000000" stroke-width="1.5"/>')
        dot(svg, ax(n) - 21, ay(0) + 15, n)
        svg.text(ax(n), y + h + 17, str(n), size=11, anchor="middle")
    svg.text(x + w / 2, y + h + 36, "timing of the wave, in solution numbers", size=12, fill=G.INK, anchor="middle")
    for t, at in (("too strong", y + 60), ("just right", ay(0)), ("too weak", y + h - 60)):
        svg.add(f'<text x="{x - 12}" y="{at:.0f}" font-size="12" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 {x - 12} {at:.0f})">{t}</text>')
    svg.add(f'<text x="{x - 34}" y="{y + h / 2:.0f}" font-size="12" fill="{G.INK_SOFT}" text-anchor="middle" transform="rotate(-90 {x - 34} {y + h / 2:.0f})">size of the wave</text>')
    k = G.footnote(svg, ["Infinite D: no_echo_list_infinity.csv; miss_map.csv, 4,949 solves"], None, [], y + h + 46, "https://github.com/nmoinvaz/choptuik-large-d")
    open(f"{HERE}/data/miss_map.svg", "w").write(svg.finish(k))
    print(f"with an echo: map of {len(xs)} x {len(rs)} solves, image {len(png)} bytes")


main()
