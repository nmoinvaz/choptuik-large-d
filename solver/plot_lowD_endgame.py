#!/usr/bin/env python3
"""The centre-slope spectrum toward D = 3 (notes/LOW_D.md section 21): (a) |F_1| against D - 3 with the logarithm fitted
on D <= 3.1 and Ecker et al.'s power law (D - 3)^-1.09 put through our D 3.7 point, (b) beta / sqrt(D - 3) against
sqrt(D - 3) with its line on D <= 3.1, and (c) the walk's range, D 3.009-3.0135, every row, against the same two fits
made on the first table's rows only (D >= 3.011).

    python3 solver/plot_lowD_endgame.py [-o hp/data/f1_beta_lowD.svg]

Data: hp/data/f1_beta_lowD.csv (solver/lowD_endgame.py table). Prints the plotted ends and the fits.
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
from data_graphs import GRID, INK, INK_SOFT, SERIES, SURFACE, Axis, Svg, better_hint, callout, caption, footnote, marker  # noqa: E402,E501
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402
from lowD_endgame import TOL, CSV, lin, load  # noqa: E402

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


def thinned(pts, gap=11.0):
    """the indices of pts (screen x, y, in order of D) to mark: each at least gap px (a marker's diameter) from every one
    marked before it, so that a run of close rows (the walk's, 3.125e-5 apart in D) does not draw as a smear"""
    keep = []
    for i, (x, y) in enumerate(pts):
        if all(math.hypot(x - pts[j][0], y - pts[j][1]) >= gap for j in keep):
            keep.append(i)
    return keep


def em(s, size=11):
    """the width of s in system-ui at size px: data_graphs.text_width's 0.58 em per character runs about 28% wide on
    these labels"""
    return len(s) * size * 0.45


def frame(svg, x, y, w, h, xaxis, yaxis, xticks, yticks, xlabel, ylabel, xfmt, yfmt):
    """data_graphs.axes with the ticks given, so the data range can be padded inside the frame without losing round
    ticks; xlabel None leaves out the x title (a panel stacked above another)"""
    xm = Axis(xaxis[0], xaxis[1], x, x + w, log=xaxis[2:] == ("log",))
    ym = Axis(yaxis[0], yaxis[1], y + h, y, log=yaxis[2:] == ("log",))
    for v in xticks:
        svg.line(xm(v), y, xm(v), y + h, GRID)
        svg.text(xm(v), y + h + 15, xfmt(v), size=11, anchor="middle", tabular=True)
    for v in yticks:
        svg.line(x, ym(v), x + w, ym(v), GRID)
        svg.text(x - 6, ym(v) + 4, yfmt(v), size=11, anchor="end", tabular=True)
    widest = max(em(yfmt(v)) for v in yticks)
    svg.line(x, y + h, x + w, y + h, INK_SOFT)
    svg.line(x, y, x, y + h, INK_SOFT)
    if xlabel:
        svg.text(x + w / 2, y + h + 34, xlabel, size=12, fill=INK, anchor="middle")
    lx, cy = x - widest - 18, y + h / 2
    svg.add(f'<text x="{lx:.1f}" y="{cy:.1f}" font-size="12" fill="{INK}" text-anchor="middle" '
            f'transform="rotate(-90 {lx:.1f} {cy:.1f})">{ylabel}</text>')
    return xm, ym


def key(svg, x, y, items):
    """a legend row above a plot, left to right from x: each item's swatch drawn left of its own label. items are
    (label, kind, color) with kind "dot", "ring" (an open marker) or a stroke-dasharray for a line ("" for solid)"""
    for label, kind, color in items:
        if kind == "dot":
            svg.add(f'<circle cx="{x + 5:.1f}" cy="{y - 4}" r="4" fill="{color}"/>')
            x += 14
        elif kind == "ring":
            svg.add(f'<circle cx="{x + 5:.1f}" cy="{y - 4}" r="3.5" fill="{SURFACE}" stroke="{color}" stroke-width="1.5"/>')
            x += 14
        else:
            polyline(svg, [(x, y - 4), (x + 22, y - 4)], color, 1.5, dash=kind or None)
            x += 28
        svg.text(x, y, label, size=11, fill=INK)
        x += em(label) + 18


def dot(svg, x, y, color, title, ring=False):
    """a 5 px dot for panel c, where every row is drawn (the walk's rows 5.6 px apart); ring draws it open"""
    fill = SURFACE if ring else color
    svg.add(f'<g><circle cx="{x:.1f}" cy="{y:.1f}" r="1.9" fill="{fill}" stroke="{color}" stroke-width="1.2"/>'
            f'<title>{title}</title></g>')


def sci(v):
    """v as 1.4×10⁻³"""
    m, x = f"{v:.1e}".split("e")
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m}×10{str(int(x)).translate(sup)}"


def fit_lines(e, F, beta, m):
    """the logarithm |F_1| = a - b ln e and the line beta/sqrt(e) = c + d sqrt(e) on the rows m (la.lstsq)"""
    xl, _ = lin(np.c_[np.ones(m.sum()), -np.log(e[m])], F[m])
    xb, _ = lin(np.c_[np.ones(m.sum()), np.sqrt(e[m])], beta[m] / np.sqrt(e[m]))
    return xl, xb


def draw(stamp):
    e, F, beta = load(CSV)
    s = np.sqrt(e)
    bs = beta / s
    xl, xb = fit_lines(e, F, beta, e <= 0.1 + TOL)
    E0 = 0.011  # the first table's lowest D - 3; the walk lies below it
    ol, ob = fit_lines(e, F, beta, (e <= 0.1 + TOL) & (e >= E0 - TOL))
    i37 = int(np.argmin(abs(e - 0.7)))
    ecker = lambda v: F[i37] * (v / e[i37]) ** -Q_ECKER  # noqa: E731
    lo = int(np.argmin(e))
    q_lo = -math.log(F[lo + 2] / F[lo]) / math.log(e[lo + 2] / e[lo])
    logf = lambda c, v: c[0] - c[1] * math.log(v)  # noqa: E731
    walk = e <= 0.0135 + 1e-12
    print(f"{len(e)} rows, D {3 + e.min():.5f}-{3 + e.max():.3f}; |F1| {F[lo]:.2f} at the lowest D, power law there "
          f"{ecker(e[lo]):.1f}")
    print(f"logarithm on D <= 3.1: |F1| = {xl[0]:.2f} - {xl[1]:.3f} ln(D - 3); local exponent at the lowest D {q_lo:.3f}")
    print(f"beta/sqrt(D - 3) = {xb[0]:.4f} {xb[1]:+.4f} sqrt(D - 3) on D <= 3.1")
    # how the line meets its own rows: its rms, its misses at the rows' two ends, and where the rows peak
    mb = e <= 0.1
    fb = lambda v: xb[0] + xb[1] * v  # noqa: E731
    rms_b = float(np.sqrt(np.mean((bs[mb] - fb(s[mb])) ** 2)))
    ihi = int(np.flatnonzero(mb)[np.argmax(e[mb])])
    ipk = int(np.flatnonzero(mb)[np.argmax(bs[mb])])
    miss_hi, miss_lo = bs[ihi] - fb(s[ihi]), bs[lo] - fb(s[lo])
    print(f"its {mb.sum()} rows: rms {rms_b:.2e}; at D {3 + e[ihi]:.5f} {miss_hi:+.2e} ({miss_hi / rms_b:+.1f} rms), at "
          f"D {3 + e[lo]:.8f} {miss_lo:+.2e} ({miss_lo / rms_b:+.1f} rms); rows peak at {bs[ipk]:.5f}, D {3 + e[ipk]:.6g}")
    # beta's local exponent d ln beta / d ln e between rows at least 0.0009 apart in D (the |F1| rule's spacing)
    loc = []
    for i in range(len(e)):
        j = np.flatnonzero(e - e[i] >= 0.0009 - 1e-12)
        if len(j):
            loc.append((math.sqrt(e[i] * e[j[0]]), math.log(beta[j[0]] / beta[i]) / math.log(e[j[0]] / e[i])))
    near = lambda v: min(loc, key=lambda t: abs(t[0] - v))  # noqa: E731
    walk_p = [p for v, p in loc if v < 0.0135]
    print("beta's local exponent: " + ", ".join(f"{near(v)[1]:.3f} at D {3 + near(v)[0]:.4f}" for v in (0.19, 0.014))
          + f"; in the walk's range (D < 3.0135) {min(walk_p):.3f} to {max(walk_p):.3f}")
    print(f"first table's rows (D 3.011-3.1): |F1| = {ol[0]:.2f} - {ol[1]:.3f} ln(D - 3), at the lowest D "
          f"{logf(ol, e[lo]):.3f} against {F[lo]:.3f}; beta/sqrt(D - 3) = {ob[0]:.4f} {ob[1]:+.4f} sqrt(D - 3), at the "
          f"lowest D {ob[0] + ob[1] * s[lo]:.5f} against {bs[lo]:.5f}")

    svg = Svg(1000)
    svg.text(16, 24, "Low D: the centre-slope spectrum toward D = 3", size=14, fill=INK, weight="bold")
    X, W, H = 90, 800, 280
    sign = lambda v: "−" if v < 0 else "+"  # noqa: E731

    # a. |F1| on log axes; markers at least a diameter apart
    y = caption(svg, 16, 52, "a. The first harmonic |F₁| of the centre slope",
                f"Its growth slows as D falls: the local exponent −dln|F₁|/dln(D − 3) drops from 0.94 at D 3.6 to "
                f"{q_lo:.2f} at D {3 + e[lo]:.4f}. A power law is a straight line here.")
    xm, ym = frame(svg, X, y, W, H, (0.005, 1.3, "log"), (10, 1000, "log"), [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1],
                   [10, 20, 50, 100, 200, 500, 1000], "D − 3 (log scale)", "|F₁| (log scale)",
                   lambda v: f"{v:g}", lambda v: f"{v:g}")
    vline(svg, xm, D_SONIC - 3, y, H, "sonic closing D* 3.04312", at=H - 8)
    v_top = e[i37] * (1000 / F[i37]) ** (-1 / Q_ECKER)  # where the power law leaves the frame
    grid = np.exp(np.linspace(math.log(max(e.min(), v_top)), math.log(0.7), 80))
    polyline(svg, [(xm(v), ym(ecker(v))) for v in grid], GRAY, 1.5, dash="6 4")
    lab = "Ecker et al.'s (D − 3)^−1.09"
    svg.text(xm(v_top) - 8, y + 14, lab, size=11, fill=INK, anchor="end")
    gl = np.exp(np.linspace(math.log(e.min()), math.log(0.1), 60))  # its fit window, D <= 3.1
    polyline(svg, [(xm(v), ym(logf(xl, v))) for v in gl], SERIES[1], 1.5, dash="2 3")
    keep = thinned([(xm(v), ym(f)) for v, f in zip(e, F)])
    for i in keep:
        marker(svg, "circle", xm(e[i]), ym(F[i]), SERIES[0], f"D {3 + e[i]:.9g}: |F1| {F[i]:.4f}, beta {beta[i]:.5f}")
    # the logarithm's label hangs below its right end, under the data
    x1, y1 = xm(0.1), ym(logf(xl, 0.1))
    svg.line(x1, y1 + 9, x1, ym(15) - 12, SERIES[1], 1)
    svg.text(x1 + 4, ym(15), f"{xl[1]:.1f} ln(1/(D − 3)) {sign(xl[0])} {abs(xl[0]):.1f}, fitted on D ≤ 3.1", size=11,
             fill=INK)
    span = xm(e[walk].max()) - xm(e[lo])
    callout(svg, xm(e[lo]), ym(F[lo]), f"lowest D {3 + e[lo]:.9g}, |F₁| {F[lo]:.1f}; {walk.sum()} rows at D ≤ 3.0135 "
            f"within {span:.0f} px, all drawn in c", dx=230, dy=-48)
    key(svg, X + W - 300, y - 8, [(f"stored states, one per D ({len(keep)} of {len(e)} marked)", "dot", SERIES[0])])
    better_hint(svg, X, y, W, H, where="axis", label="toward D = 3", reverse=True)

    # b. beta / sqrt(D - 3) against sqrt(D - 3); the line drawn over the markers
    y2 = caption(svg, 16, y + H + 62, "b. The decay rate β of the harmonics, divided by √(D − 3)",
                 f"β is the distance of the nearest singularity from the real τ axis. β/√(D − 3) peaks near "
                 f"D {3 + e[ipk]:.4f}, then falls; the line fitted on D ≤ 3.1 fits neither end.")
    xm2, ym2 = frame(svg, X, y2, W, H, (-0.02, 1.04), (0.144, 0.170), [0, 0.2, 0.4, 0.6, 0.8, 1.0],
                     [0.145, 0.150, 0.155, 0.160, 0.165, 0.170], "√(D − 3)", "β / √(D − 3)",
                     lambda v: f"{v:g}", lambda v: f"{v:.3f}")
    vline(svg, xm2, math.sqrt(D_SONIC - 3), y2, H, "D*", at=H - 8)
    keep2 = thinned([(xm2(v), ym2(b)) for v, b in zip(s, bs)])
    for i in keep2:
        marker(svg, "circle", xm2(s[i]), ym2(bs[i]), SERIES[0], f"D {3 + e[i]:.9g}: beta/sqrt(D - 3) {bs[i]:.5f}")
    # the line over its rows only: its value at D = 3 lies past every row and is not drawn
    polyline(svg, [(xm2(v), ym2(fb(v))) for v in (s[lo], s[ihi])], SERIES[1], 1.2)
    x1, y1 = xm2(s[ihi]), ym2(fb(s[ihi]))
    svg.line(x1 + 3, y1 - 3, x1 + 40, y1 - 40, SERIES[1], 1)
    svg.text(x1 + 44, y1 - 40, f"{xb[0]:.4f} {sign(xb[1])} {abs(xb[1]):.4f} √(D − 3), fitted on D ≤ 3.1 (rms "
             f"{sci(rms_b)}); {sci(miss_hi)} at D {3 + e[ihi]:.4f}", size=11, fill=INK)
    callout(svg, xm2(s[lo]), ym2(bs[lo]), f"D {3 + e[lo]:.4f}: {bs[lo]:.4f}, {sci(miss_lo)} off the line; peak "
            f"{bs[ipk]:.4f} at D {3 + e[ipk]:.4f}", dx=40, dy=-58)
    key(svg, X + W - 300, y2 - 8, [(f"stored states, one per D ({len(keep2)} of {len(e)} marked)", "dot", SERIES[0])])
    better_hint(svg, X, y2, W, H, where="axis", label="toward D = 3", reverse=True)

    # c. the walk's range, every row, on linear axes, against the first table's fits
    Hc = 170
    gap = (ob[0] + ob[1] * s[lo]) - bs[lo]
    y3 = caption(svg, 16, y2 + H + 62, "c. The walk's range, D 3.009 to 3.0135, every row",
                 f"Below the first table's lowest D, 3.011, |F₁| falls under that table's logarithm (by "
                 f"{logf(ol, e[lo]) - F[lo]:.1f} at D {3 + e[lo]:.5f}) and β/√(D − 3) turns down, {sci(gap)} under its line.")
    xr = (0.00885, 0.01365)
    xt = [0.009, 0.010, 0.011, 0.012, 0.013]
    xm3, ym3 = frame(svg, X, y3, W, Hc, xr, (245, 280), xt, [250, 260, 270, 280], None, "|F₁|",
                     lambda v: f"{v:g}", lambda v: f"{v:g}")
    gw = np.linspace(xr[0] + 0.0001, xr[1] - 0.0001, 60)
    polyline(svg, [(xm3(v), ym3(logf(ol, v))) for v in gw], GRAY, 1.5, dash="6 4")
    polyline(svg, [(xm3(v), ym3(logf(xl, v))) for v in gw], SERIES[1], 1.5, dash="2 3")
    for i in np.flatnonzero(walk):
        dot(svg, xm3(e[i]), ym3(F[i]), SERIES[0], f"D {3 + e[i]:.9g}: |F1| {F[i]:.4f}", ring=e[i] >= E0 - 1e-12)
    key(svg, X, y3 - 8, [("22-node walk", "dot", SERIES[0]), ("first table's rows", "ring", SERIES[0]),
                         ("old fit, the first table's rows (D 3.011–3.1)", "6 4", GRAY),
                         ("fit on all rows to D 3.1", "2 3", SERIES[1])])
    y4 = y3 + Hc + 30
    xm4, ym4 = frame(svg, X, y4, W, Hc, xr, (0.1636, 0.1666), xt, [0.164, 0.165, 0.166], "D − 3", "β / √(D − 3)",
                     lambda v: f"{v:g}", lambda v: f"{v:.3f}")
    polyline(svg, [(xm4(v), ym4(ob[0] + ob[1] * math.sqrt(v))) for v in gw], GRAY, 1.5, dash="6 4")
    polyline(svg, [(xm4(v), ym4(xb[0] + xb[1] * math.sqrt(v))) for v in gw], SERIES[1], 1.5, dash="2 3")
    for i in np.flatnonzero(walk):
        dot(svg, xm4(e[i]), ym4(bs[i]), SERIES[0], f"D {3 + e[i]:.9g}: beta/sqrt(D - 3) {bs[i]:.6f}",
            ring=e[i] >= E0 - 1e-12)
    better_hint(svg, X, y4, W, Hc, where="axis", label="toward D = 3", reverse=True)
    sources = [f"hp/data/f1_beta_lowD.csv at choptuik-large-d {stamp} (solver/lowD_spectrum.py, k 21-63; "
               f"{len(e)} rows)"]
    height = footnote(svg, sources, "states solved on the runners; spectra read on an Apple M5 Mac", [],
                      y4 + Hc + 50, REPO)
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
