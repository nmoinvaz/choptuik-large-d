#!/usr/bin/env python3
"""plot_locked_pairs.py [--check]: locked_pairs.svg from locked_pairs.csv: Q against D at four locks of the l = 2 modes of solution 1, with the cubic through the points outside each lock.
--check exits 1 when the picture differs from the file."""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

VIEW = {"second mode near D 4.86": ((4.72, 5.03), (-30, 6)), "slowest mode near D 6": ((5.72, 6.28), (-26, 6)), "second mode from D 11.7": ((8.6, 15.4), (-150, 90)), "slowest mode from D 32": ((24.5, 41), (-120, 90))}


def draw():
    by = {}
    for r in csv.DictReader(open(os.path.join(HERE, "locked_pairs.csv"))): by.setdefault(r["spot"], []).append((float(r["D"]), 1000 * float(r["Q"])))
    A, B = G.SERIES[1], G.SERIES[0]; svg = G.Svg(1080, surface="#ffffff")
    y0 = G.caption(svg, 16, 26, "Two ℓ = 2 modes of Choptuik's solution lock to the echoing period, and Q passes zero smoothly", "The rates of a pair are m ± √Q. Q > 0: two real rates. Q < 0: one oscillating pair.")

    def dot(x, y, c, tip): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.5"><title>{G.esc(tip)}</title></circle>')
    lx = 22
    for c, t in ((A, "locked: two real rates"), (B, "one oscillating pair")): dot(lx, y0 + 16, c, t); svg.text(lx + 12, y0 + 20, t, size=13, fill=G.INK); lx += 44 + 7 * len(t)
    svg.line(lx, y0 + 16, lx + 26, y0 + 16, G.INK_SOFT, 2); svg.text(lx + 34, y0 + 20, "cubic through the blue points only", size=13, fill=G.INK)
    top, W, H, gx, gy = y0 + 76, 420, 260, 120, 100
    for n, (s, (xr, yr)) in enumerate(VIEW.items()):
        x, y, p = 84 + (n % 2) * (W + gx), top + (n // 2) * (H + gy), by[s]
        X, Y = G.axes(svg, x, y, W, H, xr, yr, "spacetime dimension D", "Q (thousandths)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(x, y - 12, s[0].upper() + s[1:].replace("D ", "D = "), size=14, fill=G.INK, weight=600); svg.line(x, Y(0), x + W, Y(0), G.INK, 1.6)
        o = [v for v in p if v[1] < 0]
        if len(o) > 4:
            m = np.mean([v[0] for v in o]); c = np.polyfit([v[0] - m for v in o], [v[1] for v in o], 3); u = [(t, float(np.polyval(c, t - m))) for t in np.linspace(max(xr[0], min(v[0] for v in p)), min(xr[1], max(v[0] for v in p)), 160)]
            svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="2" points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in u if yr[0] <= b <= yr[1]) + '"/>')
        else: svg.text(x + W - 6, y + H - 10, "three points outside: no curve", size=12, fill=G.INK_SOFT, anchor="end")
        for a, b in p:
            if xr[0] <= a <= xr[1] and yr[0] <= b <= yr[1]: dot(X(a), Y(b), A if b > 0 else B, f"D {a:g}: Q {b / 1000:+.6f}")
    h = G.footnote(svg, ["locked_pairs.csv in solver/newmath, #1335"], None, ["numerical evidence, the rates are not reviewed"], top + 2 * H + gy + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


if __name__ == "__main__":
    text, out = draw(), os.path.join(HERE, "locked_pairs.svg")
    if "--check" in sys.argv: same = open(out, encoding="utf-8").read() == text; print("locked_pairs.svg", "is current" if same else "DIFFERS"); sys.exit(not same)
    open(out, "w", encoding="utf-8", newline="\n").write(text)
