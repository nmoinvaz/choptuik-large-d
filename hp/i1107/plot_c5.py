#!/usr/bin/env python3
"""C5 of #1107 (notes/NEG_N.md 2.9): where each Newton solve of the mixed problem ended, |Delta - #1098's series| and
max|F| against n, with C5's bars, the series' own error (last term + coefficient band) and the max|F| bar 1e-22.
Reads negn_c5.csv beside this file; prints the same numbers as a table.
    python3 plot_c5.py [negn_c5.csv] [-o c5.svg]
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from data_graphs import (INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend,  # noqa: E402
                         marker)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
F_BAR = 1e-22
PINNED = 1e-20  # |Delta - series| of a start pinned to the series (amendment 15's seeds)


def num(v):
    return float(v) if v not in (None, "", "None", "-") else None


def load(path):
    out = []
    for r in csv.DictReader(open(path)):
        out.append(dict(r, n=float(r["n"]), ms=num(r["minus_series"]), F=num(r["maxF"]), bar=num(r["bar"]),
                        err=(num(r["series_last"]) or 0) + (num(r["series_band"]) or 0)))
    return out


def lg(v):
    return math.log10(max(abs(v), 1e-300))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="?", default=os.path.join(HERE, "negn_c5.csv"))
    ap.add_argument("-o", default="c5.svg")
    a = ap.parse_args()
    rows = load(a.csv)
    new = [r for r in rows if r["amend"] == "15"]
    old = [r for r in rows if r["amend"] != "15"]
    n_lo, n_hi = math.floor(min(r["n"] for r in rows) / 5) * 5 - 2, math.ceil(max(r["n"] for r in rows) / 5) * 5 + 2
    W, X, PW, PH = 780, 86, 560, 220
    svg = Svg(W)
    y0 = caption(svg, 16, 22, "C5: where the mixed solver's Newton runs ended at n < 0",
                 "top: |Δ − #1098's series| with C5's bars and the series' own error; bottom: max|F| with its bar")
    groups = (("ended, amendment 15 (seeds near n −40)", SERIES[0], "circle", new),
              ("ended, amendments 12–14 (double-double family states)", SERIES[1], "square", old))
    ys = [lg(r["ms"]) for r in rows if r["ms"] is not None and abs(r["ms"]) > PINNED]
    ys += [lg(r["bar"]) for r in rows if r["bar"]]
    ys += [lg(r["err"]) for r in rows if r["err"]]
    y_lo, y_hi = math.floor(min(ys)) - 1, math.ceil(max(ys)) + 1
    xm, ym = axes(svg, X, y0 + 10, PW, PH, (n_lo, n_hi), (y_lo, y_hi), "n = D − 2 (negative)",
                  "|Δ − series| (log₁₀)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{int(v)}")
    for r in rows:
        if r["bar"]:
            marker(svg, "triangle", xm(r["n"]) + 9, ym(lg(r["bar"])), INK_SOFT,
                   f"C5's bar at n {r['n']:.2f}: {r['bar']:.1e} (amendment {r['amend']})")
        if r["err"]:
            marker(svg, "diamond", xm(r["n"]) - 9, ym(lg(r["err"])), SERIES[2],
                   f"series' own error at n {r['n']:.2f}: last term + band {r['err']:.1e}")
    for name, col, shape, pts in groups:
        for r in pts:
            if r["ms"] is not None and abs(r["ms"]) > PINNED:  # a pinned start that took no step says nothing here
                marker(svg, shape, xm(r["n"]), ym(lg(r["ms"])), col,
                       f"{r['run']}: n {r['n']:.2f}, |Δ − series| {abs(r['ms']):.2e}, max|F| {r['F']:.1e}, "
                       f"exit {r['exit']} (code {r['code']})")
    for r in new:
        if r["ms"] is not None and abs(r["ms"]) > PINNED:
            callout(svg, xm(r["n"]), ym(lg(r["ms"])), f"{r['run']}: {abs(r['ms']):.1e}", dx=-30, dy=-26)
            break
    if old:
        r = min(old, key=lambda q: abs(q["ms"] or 1))
        callout(svg, xm(r["n"]), ym(lg(r["ms"])), "earlier ends: 8e-4 to 2e-3", dx=30, dy=26)
    legend(svg, X + PW, y0 + 2, [(g[0], g[1]) for g in groups])
    better_hint(svg, X, y0 + 10, PW, PH, where="right", label="closer", reverse=True)

    y1 = y0 + 10 + PH + 60
    fs = [lg(r["F"]) for r in rows if r["F"]] + [lg(F_BAR)]
    f_lo, f_hi = math.floor(min(fs)) - 2, math.ceil(max(fs)) + 2
    xm2, fm = axes(svg, X, y1, PW, PH * 0.7, (n_lo, n_hi), (f_lo, f_hi), "n = D − 2 (negative)",
                   "max|F| (log₁₀)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{int(v)}")
    svg.add(f'<line x1="{X:.1f}" y1="{fm(lg(F_BAR)):.1f}" x2="{X + PW:.1f}" y2="{fm(lg(F_BAR)):.1f}" '
            f'stroke="{INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
    svg.text(X + 4, fm(lg(F_BAR)) - 5, "bar 1e-22", size=10, fill=INK_SOFT)
    for name, col, shape, pts in groups:
        for r in pts:
            if r["F"] is not None:
                marker(svg, shape, xm2(r["n"]), fm(lg(r["F"])), col,
                       f"{r['run']}: n {r['n']:.2f}, max|F| {r['F']:.2e}, exit {r['exit']}")
    better_hint(svg, X, y1, PW, PH * 0.7, where="right", label="better", reverse=True)
    legend(svg, X + PW, y1 + PH * 0.7 + 52, [("C5's bar", INK_SOFT), ("series' own error", SERIES[2])])
    codes = sorted({r["code"] for r in rows})
    srcs = ["hp/i1107/negn_c5.csv", "negn_qd.py " + ", ".join(codes), "hp/i1107/plot_c5.py"]
    height = footnote(svg, srcs, "dh610 (i7-12700)", [], y1 + PH * 0.7 + 66, REPO)
    open(a.o, "w").write(svg.finish(round(height)))
    print("wrote", a.o)
    print("| run | amendment | n | Delta - series | bar | series' error | max\\|F\\| | exit | control exit |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        ms = f"{r['ms']:.2e}" if r["ms"] is not None else "-"
        bar = f"{r['bar']:.1e}" if r["bar"] else "-"
        print(f"| {r['run']} | {r['amend']} | {r['n']:.2f} | {ms} | {bar} | {r['err']:.1e} | {r['F']:.1e} | "
              f"{r['exit']} | {r['control_exit'] or '-'} |")


if __name__ == "__main__":
    main()
