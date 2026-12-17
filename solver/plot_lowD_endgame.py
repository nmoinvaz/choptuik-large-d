#!/usr/bin/env python3
"""The centre-slope spectrum toward D = 3 (notes/LOW_D.md section 21): |F_1| against D - 3 with the logarithm fitted
on D <= 3.1 and Ecker et al.'s power law (D - 3)^-1.09 put through our D 3.7 point, and beta / sqrt(D - 3) against
sqrt(D - 3) with its line on D <= 3.1.

    python3 solver/plot_lowD_endgame.py [-o hp/data/f1_beta_lowD.svg]

Data: hp/data/f1_beta_lowD.csv (solver/lowD_endgame.py table). Prints the plotted ends and the two fits.
"""
import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "hp"))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402,E501
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402
from lowD_endgame import CSV, lin, load  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
D_SONIC = 3.04312  # the sonic closing (notes/LOW_D.md section 17)
Q_ECKER = 1.09  # Ecker et al.'s |F_1| ~ (D - 3)^-q between 3.7 and 3.046 (notes/LOW_D.md section 6)
GRAY = SERIES[-1]


def polyline(svg, pts, color, width=2, dash=None):
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add('<polyline points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) +
            f'" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def vline(svg, xm, x, y, h, text, at=14):
    svg.add(f'<line x1="{xm(x):.1f}" y1="{y}" x2="{xm(x):.1f}" y2="{y + h}" stroke="{INK_SOFT}" stroke-width="1" '
            f'stroke-dasharray="3 3"/>')
    svg.text(xm(x) + 5, y + at, text, size=10, anchor="start")


def thinned(pts, gap=3.0):
    """the indices of pts (screen x, y, in order of D) to mark: each at least gap px from the last one marked, so that a
    run of close rows (the walk's, 3.125e-5 apart in D) does not hide under its markers' rings"""
    keep, last = [], None
    for i, (x, y) in enumerate(pts):
        if last is None or math.hypot(x - last[0], y - last[1]) >= gap:
            keep.append(i)
            last = (x, y)
    return keep


def draw(stamp):
    e, F, beta = load(CSV)
    m = e <= 0.1
    xl, _ = lin(np.c_[np.ones(m.sum()), -np.log(e[m])], F[m])
    xb, _ = lin(np.c_[np.ones(m.sum()), np.sqrt(e[m])], beta[m] / np.sqrt(e[m]))
    i37 = int(np.argmin(abs(e - 0.7)))
    ecker = lambda v: F[i37] * (v / e[i37]) ** -Q_ECKER  # noqa: E731
    lo = int(np.argmin(e))
    q_lo = -math.log(F[lo + 2] / F[lo]) / math.log(e[lo + 2] / e[lo])
    print(f"{len(e)} rows, D {3 + e.min():.5f}-{3 + e.max():.3f}; |F1| {F[lo]:.2f} at the lowest D, power law there "
          f"{ecker(e[lo]):.1f}")
    print(f"logarithm on D <= 3.1: |F1| = {xl[0]:.2f} - {xl[1]:.3f} ln(D - 3); local exponent at the lowest D {q_lo:.3f}")
    print(f"beta/sqrt(D - 3) = {xb[0]:.4f} {xb[1]:+.4f} sqrt(D - 3) on D <= 3.1")

    svg = Svg(1000)
    svg.text(16, 24, "Low D: the centre-slope spectrum toward D = 3", size=14, fill=INK, weight="bold")
    X, W, H = 90, 800, 280
    y = caption(svg, 16, 52, "a. The first harmonic |F₁| of the centre slope",
                f"Its growth slows as D falls: the local exponent −dln|F₁|/dln(D − 3) drops from 0.94 at D 3.6 to "
                f"{q_lo:.2f} at D {3 + e[lo]:.4f}. A power law is a straight line here.")
    xm, ym = axes(svg, X, y, W, H, (0.005, 1.0, "log"), (10, 1000, "log"), "D − 3 (log scale)", "|F₁| (log scale)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    vline(svg, xm, D_SONIC - 3, y, H, "sonic closing D* 3.04312", at=0.66 * H)
    v_top = e[i37] * (1000 / F[i37]) ** (-1 / Q_ECKER)  # where the power law leaves the frame
    grid = np.exp(np.linspace(math.log(max(e.min(), v_top)), math.log(0.7), 80))
    polyline(svg, [(xm(v), ym(ecker(v))) for v in grid], GRAY, 1.5, dash="6 4")
    gl = np.exp(np.linspace(math.log(e.min()), math.log(0.3), 60))
    polyline(svg, [(xm(v), ym(xl[0] - xl[1] * math.log(v))) for v in gl], SERIES[1], 1.5, dash="2 3")
    for i in thinned([(xm(v), ym(f)) for v, f in zip(e, F)]):
        marker(svg, "circle", xm(e[i]), ym(F[i]), SERIES[0], f"D {3 + e[i]:.9g}: |F1| {F[i]:.4f}, beta {beta[i]:.5f}")
    callout(svg, xm(e[lo]), ym(F[lo]), f"stored states, highest M per D; lowest D {3 + e[lo]:.9g}, |F₁| {F[lo]:.1f}",
            dx=250, dy=-62)
    sign = "−" if xl[0] < 0 else "+"
    legend(svg, X + W - 40, ym(13), [(f"{xl[1]:.1f} ln(1/(D − 3)) {sign} {abs(xl[0]):.1f}, on D ≤ 3.1", SERIES[1]),
                                     ("Ecker et al.'s (D − 3)^−1.09", GRAY)])
    better_hint(svg, X, y, W, H, where="axis", label="toward D = 3", reverse=True)

    y2 = caption(svg, 16, y + H + 62, "b. The decay rate β of the harmonics, divided by √(D − 3)",
                 f"β is the distance of the nearest singularity from the real τ axis. It closes like "
                 f"{xb[0]:.3f}√(D − 3), with no change at D*.")
    s = np.sqrt(e)
    xm2, ym2 = axes(svg, X, y2, W, H, (0.0, 1.0), (0.14, 0.175), "√(D − 3)", "β / √(D − 3)",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.3f}")
    vline(svg, xm2, math.sqrt(D_SONIC - 3), y2, H, "D*")
    polyline(svg, [(xm2(v), ym2(xb[0] + xb[1] * v)) for v in (0.0, math.sqrt(0.1))], SERIES[1], 1.5, dash="2 3")
    for i in thinned([(xm2(v), ym2(b / v)) for v, b in zip(s, beta)]):
        marker(svg, "circle", xm2(s[i]), ym2(beta[i] / s[i]), SERIES[0],
               f"D {3 + e[i]:.9g}: beta/sqrt(D - 3) {beta[i] / s[i]:.5f}")
    callout(svg, xm2(0.0), ym2(xb[0]), f"{xb[0]:.4f} at D = 3 (line on D ≤ 3.1)", dx=40, dy=-20)
    legend(svg, X + W - 10, y2 + 18, [("stored states", SERIES[0]), ("line fitted on D ≤ 3.1", SERIES[1])])
    better_hint(svg, X, y2, W, H, where="axis", label="toward D = 3", reverse=True)
    sources = [f"hp/data/f1_beta_lowD.csv at choptuik-large-d {stamp} (solver/lowD_spectrum.py, k 21-63; "
               f"{len(e)} rows, markers at least 3 px apart)"]
    height = footnote(svg, sources, "states solved on the runners; spectra read on an Apple M5 Mac", [],
                      y2 + H + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(ROOT, "hp", "data", "f1_beta_lowD.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(CSV)
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
