#!/usr/bin/env python3
"""Is the low-D march hitting a wall? The change of Delta between successive tau resolutions M at each D, against D
below 3.08 (#1153).

Reads data/delta_dd_lowD.csv (the untilted double-double rows, D >= 3.04315) and data/delta_tilted_lowD.csv (the tilted
chart's rows below it). A row's change_from_lower_M is Delta at its M minus Delta at the next lower M stored at that D
and chart. The dashed line is a straight-line fit of log10 |change| against D over the re-noded march's M 320 -> 384
points (D 3.022-3.028; la.polyfit, double-double), extended down to D 3.008: an extrapolation, not a measurement. The two Newton stalls are
marked from their raw records: I1153-macm3/rn (D 3.020, M 384, from the resampled M 320 state) and I1153-dh610/m318
(D 3.018, M 320, two calls, the second a damped step).

    cd hp && python3 plot_lowD_wall.py [-o lowD_wall.svg]

Prints the plotted numbers as a table.
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "solver", "proof"))
import la  # noqa: E402
from data_graphs import (GRID, INK, INK_SOFT, SERIES, SHAPES, Svg, axes, callout, caption, footnote,  # noqa: E402
                         legend, marker)

DMAX = 3.08
STALLS = [(3.020, "M 384 stalls at 3.020"), (3.018, "M 320 stalls at 3.018")]
NEED = 1e-6      # #1201: one point good to 1e-6 at its next decisive D
RESOLVED = 1e-8  # export_lowD.RESOLVED: a point is resolved when its two largest M agree to this


def decade(v):
    """a tick label at each power of ten, none between"""
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 else ""


def read(name):
    return list(csv.DictReader(open(os.path.join(HERE, "data", name))))


def changes():
    """[(D, M_lo, M_hi, |change|, chart, seconds)] for every row with a change from a lower M, D below DMAX"""
    out = []
    for name, chart, sec in (("delta_dd_lowD.csv", "untilted", "seconds"), ("delta_tilted_lowD.csv", "tilted", "wall_s")):
        rows = [r for r in read(name) if float(r["D"]) < DMAX]
        by = {}
        for r in rows:
            by.setdefault((float(r["D"]), r.get("chart", chart)), []).append(r)
        for (D, _), rs in by.items():
            ms = sorted(int(r["M"]) for r in rs)
            for r in rs:
                c = r["change_from_lower_M"]
                if c:
                    M = int(r["M"])
                    lo = max(m for m in ms if m < M)
                    s = r.get(sec) or ""
                    out.append((D, lo, M, abs(float(c)), chart, float(s) if s else None))
    return sorted(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(HERE, "lowD_wall.svg"))
    args = ap.parse_args()
    pts = changes()

    groups = [("M 256 → 320", lambda p: (p[1], p[2]) == (256, 320)),
              ("M 320 → 384, untilted", lambda p: (p[1], p[2]) == (320, 384) and p[4] == "untilted"),
              ("M 320 → 384, tilted", lambda p: (p[1], p[2]) == (320, 384) and p[4] == "tilted"),
              ("M 384 → 512", lambda p: (p[1], p[2]) == (384, 512))]
    tilt = [p for p in pts if groups[2][1](p) and p[0] < 3.035]
    ratios = [tilt[i][3] / tilt[i + 1][3] for i in range(len(tilt) - 1)]  # each step down in D
    x = np.array([p[0] for p in tilt]) - 3.025
    coef = la.polyfit(x, np.log10([p[3] for p in tilt]), 1)
    slope, icpt = float(coef[0]), float(coef[1])
    fit = lambda D: 10 ** (icpt + slope * (D - 3.025))
    d_need = 3.025 + (math.log10(NEED) - icpt) / slope

    W = 900
    svg = Svg(W)
    x0, pw, ph = 96, 760, 340
    y0 = caption(svg, 16, 22, "Is the low-D march hitting a wall?",
                 "Change of Δ between successive resolutions M at each D. Below D 3.03 the M 320 → 384 change grows "
                 f"{min(ratios):.2f}–{max(ratios):.2f}x per 0.002 in D, faster at each step.")
    xmap, ymap = axes(svg, x0, y0, pw, ph, (3.005, DMAX), (1e-14, 1e-4, "log"),
                      "spacetime dimension D", "|Δ(M) − Δ(lower M)|",
                      xfmt=lambda v: f"{v:.2f}", yfmt=decade)
    for val, label in ((NEED, "1e-6: what #1201 needs at D 3.0125"), (RESOLVED, "1e-8: 'resolved'")):
        py = ymap(val)
        svg.add(f'<line x1="{x0}" y1="{py:.1f}" x2="{x0 + pw}" y2="{py:.1f}" stroke="{INK_SOFT}" '
                f'stroke-width="1" stroke-dasharray="2 3"/>')
        svg.text(x0 + pw - 4, py - 5, label, size=10, anchor="end")
    path = " ".join(f"{'M' if i == 0 else 'L'}{xmap(D):.1f},{ymap(fit(D)):.1f}"
                    for i, D in enumerate(np.linspace(3.008, 3.028, 40)))
    svg.add(f'<path d="{path}" fill="none" stroke="{SERIES[2]}" stroke-width="1.5" stroke-dasharray="6 4"/>')
    for i, (label, sel) in enumerate(groups):
        for p in pts:
            if sel(p):
                marker(svg, SHAPES[i], xmap(p[0]), ymap(p[3]), SERIES[i],
                       f"D {p[0]:g}: {label}, {p[3]:.3g}")
    for D, label in STALLS:
        px = xmap(D)
        svg.add(f'<line x1="{px:.1f}" y1="{y0}" x2="{px:.1f}" y2="{y0 + ph}" stroke="{SERIES[1]}" '
                f'stroke-width="1" stroke-dasharray="3 3"/>')
    svg.text(xmap(3.020) + 6, y0 + 14, "Newton stalls: 3.018 at M 320,", size=10, fill=INK)
    svg.text(xmap(3.020) + 6, y0 + 27, "3.020 at M 384 (from the resampled start)", size=10, fill=INK)
    callout(svg, xmap(d_need), ymap(NEED), f"extrapolated 1e-6 at D ≈ {d_need:.4f}", dx=56, dy=-26)
    legend(svg, x0 + pw, y0 + ph + 52, [(g[0], SERIES[i]) for i, g in enumerate(groups)] +
           [("fit, extended", SERIES[2])])

    bottom = y0 + ph + 64
    h = footnote(svg, ["hp/data/delta_dd_lowD.csv and delta_tilted_lowD.csv", "fit: la.polyfit on D 3.022-3.028",
                       "stalls: raw I1153-macm3/rn, I1153-dh610/m318"],
                 None, ["the dashed line is an extrapolation; the measured growth speeds up, so it is optimistic"], bottom,
                 repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(args.o, "w").write(svg.finish(h))

    print("| D | M | chart | change |")
    print("|---|---|---|---|")
    for p in pts:
        print(f"| {p[0]:g} | {p[1]} → {p[2]} | {p[4]} | {p[3]:.3g} |")
    print("ratios per 0.002 below 3.03: " + ", ".join(f"{r:.2f}" for r in ratios))
    print(f"fit: x{10 ** (-slope * 0.002):.2f} per 0.002 in D; 1e-6 reached at D {d_need:.4f} (extrapolated)")
    print(f"wrote {args.o}")


if __name__ == "__main__":
    main()
