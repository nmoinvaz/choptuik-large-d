#!/usr/bin/env python3
"""Does the second solution's oscillating growing pair at finite D tend to the pair counted at D = infinity? (#1326)

The finite-D pair (hp/data/second_solution_low_modes.csv, zeros of det M of the full equations by second_low.py locate) is
taken to 1/(D - 2) = 0 by the quadratics through every three of its D that include D 65 or 80, and by the cubic through all
four. The D = infinity pair (solver/inner_pert/data/growth_count.csv) comes from the perturbations of the inner problem at the
second echoing zero, a separate equation set and code. The two agree when the spread of the finite-D limits, widened by the
D = infinity pair's own change from M = 5 to M = 7, holds the M = 7 pair.

    python3 second_modes_limit.py [--svg data/second_modes_limit.svg] [--mutate m3]

Exit 1 when they disagree. --mutate=m3 compares with the pair of the rule cut at three harmonics and must fail.
"""
import argparse
import csv
import itertools
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def finite():
    """[(D, Re, Im)] of the pair, from the table's text"""
    out = []
    for r in csv.DictReader(open(os.path.join(HERE, "data", "second_solution_low_modes.csv"))):
        m = re.match(r"([\d.]+) \+- ([\d.]+)i", r["complex_rates"])
        out.append((mp.mpf(r["D"]), mp.mpf(m[1]), mp.mpf(m[2])))
    return sorted(out)


def infinite():
    """{M: (Re, Im)} of the second zero's pair at D = infinity (its rows are the ones whose source names z2 and pair)"""
    out = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "solver", "inner_pert", "data", "growth_count.csv"))):
        if r["what"] == "root" and "z2" in r["source"] and "pair" in r["source"] and r["xi1"] == "0.2":
            out.setdefault(int(r["M"]), (mp.mpf(r["lam_re"]), mp.mpf(r["lam_im"])))
    return out


def at_zero(pts, i):
    """the polynomial through pts in 1/(D - 2), at 0"""
    x = [1 / (p[0] - 2) for p in pts]
    return mp.fsum(p[i] * mp.fprod(x[k] / (x[k] - x[j]) for k in range(len(x)) if k != j) for j, p in enumerate(pts))


def value(pts, i, u):
    """the same polynomial at u"""
    x = [1 / (p[0] - 2) for p in pts]
    return mp.fsum(p[i] * mp.fprod((u - x[k]) / (x[j] - x[k]) for k in range(len(x)) if k != j) for j, p in enumerate(pts))


def draw(path, pts, inf, limits):
    sys.path.insert(0, HERE)
    from data_graphs import INK_SOFT, SERIES, Svg, axes, caption, footnote, legend, marker
    svg = Svg(1000)
    X, W, H, GAP = 80, 370, 300, 130
    top = caption(svg, 24, 28, "Second solution: its oscillating growing pair, from finite D to D = ∞",
                  "Left end: the pair counted at D = ∞ by other equations and code. Bar: spread of the finite-D limits.")
    legend(svg, 976, 28, [("finite D", SERIES[0]), ("D = ∞, 7 harmonics", SERIES[1]), ("D = ∞, 5 harmonics", SERIES[2])])
    for i, (nm, lo, hi) in enumerate((("real part of the rate", 2.17, 2.25), ("imaginary part of the rate", 0.7, 1.25)), 1):
        x0 = X + (i - 1) * (W + GAP)
        xm, ym = axes(svg, x0, top + 20, W, H, (0, 0.022), (lo, hi), "1/(D − 2)", nm, "{:g}".format, "{:g}".format)
        us = [mp.mpf(k) / 60 * mp.mpf("0.0209") for k in range(61)]
        line = " ".join(f"{xm(float(u)):.1f},{ym(float(value(pts[-3:], i, u))):.1f}" for u in us)
        svg.add(f'<polyline points="{line}" fill="none" stroke="{SERIES[0]}" stroke-width="1.5"/>')
        a, b = float(min(limits[i])), float(max(limits[i]))
        svg.add(f'<rect x="{xm(0) - 4:.1f}" y="{ym(b):.1f}" width="8" height="{ym(a) - ym(b):.1f}" fill="{SERIES[0]}" opacity="0.35"/>')
        for D, *v in pts:
            px, py = xm(float(1 / (D - 2))), ym(float(v[i - 1]))
            marker(svg, "circle", px, py, SERIES[0], f"D {int(D)}: {mp.nstr(v[i - 1], 8)}")
            svg.text(px, py - 12, f"D {int(D)}", size=11, fill=INK_SOFT, anchor="middle")
        for M, c in ((5, SERIES[2]), (7, SERIES[1])):
            marker(svg, "square", xm(0), ym(float(inf[M][i - 1])), c, f"D = infinity, M = {M}: {mp.nstr(inf[M][i - 1], 8)}")
    h = footnote(svg, ["hp/data/second_solution_low_modes.csv", "solver/inner_pert/data/growth_count.csv"], "", [],
                 top + 20 + H + 40, "https://github.com/nmoinvaz/choptuik-large-d")
    open(path, "w").write(svg.finish(h))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--svg", default="")
    ap.add_argument("--mutate", default="none", choices=["none", "m3"])
    a = ap.parse_args()
    mp.mp.dps = 30
    pts, inf = finite(), infinite()
    sets = [c for c in itertools.combinations(pts, 3) if c[-1][0] >= 65] + [tuple(pts)]
    limits, bad = {}, 0
    print("D of the fit".ljust(18), "Re".ljust(10), "Im")
    for c in sets:
        v = [at_zero(c, i) for i in (1, 2)]
        for i in (1, 2):
            limits.setdefault(i, []).append(v[i - 1])
        print(" ".join(mp.nstr(p[0], 4) for p in c).ljust(18), mp.nstr(v[0], 6).ljust(10), mp.nstr(v[1], 6))
    target = inf[3] if a.mutate == "m3" else inf[7]
    for i, nm in ((1, "Re"), (2, "Im")):
        wide = abs(inf[7][i - 1] - inf[5][i - 1])
        lo, hi = min(limits[i]) - wide, max(limits[i]) + wide
        ok = lo <= target[i - 1] <= hi
        bad += not ok
        print(f"{nm}: finite-D limits {mp.nstr(min(limits[i]), 6)} to {mp.nstr(max(limits[i]), 6)}, widened by {mp.nstr(wide, 3)}; "
              f"D = infinity {mp.nstr(target[i - 1], 8)}: {'inside' if ok else 'OUTSIDE'}")
    if a.svg:
        draw(a.svg, pts, inf, limits)
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
