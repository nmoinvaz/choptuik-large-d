#!/usr/bin/env python3
"""Delta's gain on the residual (rDF) and max|F| along the pinned marches at n < 0 (#1107, notes/NEG_N.md 2.7: from
n = -61.2 on the pinned states are roots of the ks-200 truncation only, so the rise measures the truncation), from
the raw folder's CSVs: jP 11's point at n = -61.2 (checks3.csv, tau 4e-6) and its march pinc, and jP 9's march pind
(from the series' member of the family at n = -72.3). Accepted points only, with x_m^(1-n) (x_m = 0.21875), the size
of the centre's excluded solution at the matching point, unscaled, for its slope. Prints the table.
    python3 plot_pin.py RAW/I1107-dh610/step3/pin [-o pin_rdf.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from data_graphs import INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
BAR = 1e-12
XM = 0.21875


def rows(path, tag, n_lo=None, n_hi=None):
    out = []
    if not os.path.exists(path):
        return out
    for r in csv.DictReader(open(path)):
        if r["tag"] != tag or r["accepted"] != "1":
            continue
        n = float(r["n"])
        if (n_lo is not None and n < n_lo) or (n_hi is not None and n > n_hi):
            continue
        out.append(dict(n=n, rDF=float(r["rDF"]), F=float(r["maxF"]), Delta=r["Delta_in"], code=r["code"]))
    return sorted(out, key=lambda r: r["n"])


def main():
    d = sys.argv[1]
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else "pin_rdf.svg"
    j11 = rows(os.path.join(d, "checks3.csv"), "check3", -62, -60) + rows(os.path.join(d, "pin16j11", "pinc.csv"), "pinc")
    j9 = rows(os.path.join(d, "pin16j9", "pind.csv"), "pind")
    W, X, Y, PW, PH = 780, 86, 70, 560, 300
    svg = Svg(W)
    y0 = caption(svg, 16, 22, "The pinned marches' rise of rDF and max|F| is the horizon truncation's (from n −61)",
                 "Δ held at #1098's series; circles jP 11, squares jP 9; rDF = max|F(Δ+δ) − F(Δ−δ)|/2δ, δ = 1e-8")
    xm, ym = axes(svg, X, y0 + 10, PW, PH, (-75, -35), (-52, -8), "n = D − 2", "rDF and max|F| (log₁₀)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{int(v)}")
    yb = ym(math.log10(BAR))
    svg.add(f'<line x1="{xm(-75):.1f}" y1="{yb:.1f}" x2="{xm(-35):.1f}" y2="{yb:.1f}" stroke="{INK_SOFT}" '
            f'stroke-width="1.5" stroke-dasharray="6 4"/>')
    svg.text(xm(-74.5), yb - 6, "visibility bar 1e-12", size=10, fill=INK_SOFT)
    curve = " ".join(f"{xm(n):.1f},{ym((1 - n) * math.log10(XM)):.1f}" for n in (-75 + 0.5 * k for k in range(81)))
    svg.add(f'<polyline points="{curve}" fill="none" stroke="{SERIES[2]}" stroke-width="2" stroke-dasharray="3 3"/>')
    for pts, shape, lab in ((j11, "circle", "jP 11"), (j9, "square", "jP 9")):
        for key, col, name in (("rDF", SERIES[0], "rDF"), ("F", SERIES[1], "max|F|")):
            line = " ".join(f"{xm(r['n']):.1f},{ym(math.log10(r[key])):.1f}" for r in pts)
            if len(pts) > 1:
                svg.add(f'<polyline points="{line}" fill="none" stroke="{col}" stroke-width="1.5" opacity="0.6"/>')
            for r in pts:
                marker(svg, shape, xm(r["n"]), ym(math.log10(r[key])), col,
                       f"{lab} n {r['n']:.2f}: {name} {r[key]:.2e} (code {r['code']})")
    vis = [r for r in j11 if r["rDF"] >= BAR]
    if vis:
        v = vis[0]
        callout(svg, xm(v["n"]), ym(math.log10(v["rDF"])), f"rDF {v['rDF']:.1e} at n {v['n']:.2f}: a ks-200 root",
                dx=-110, dy=10)
    legend(svg, X + PW, y0 + 2, [("rDF, Δ's gain", SERIES[0]), ("max|F|, Δ pinned", SERIES[1]),
                                  ("x_m^(1−n), x_m = 0.21875", SERIES[2])])
    better_hint(svg, X, y0 + 10, PW, PH, where="axis", label="march")
    codes = sorted({r["code"] for r in j11 + j9})
    srcs = ["raw I1107-dh610/step3/pin: checks3.csv, pin16j11/pinc.csv, pin16j9/pind.csv",
            "negn_pin.py " + ", ".join(codes), "hp/i1107/plot_pin.py"]
    height = footnote(svg, srcs, "computed on dh610 (i7-12700, Fedora)", [], y0 + 10 + PH + 50, REPO)
    open(out, "w").write(svg.finish(height))
    print("wrote", out)
    print("| jP | n | rDF | max\\|F\\| | x_m^(1-n) | pinned Delta |")
    print("|---|---|---|---|---|---|")
    for lab, pts in (("11", j11), ("9", j9)):
        for r in pts:
            print(f"| {lab} | {r['n']:.2f} | {r['rDF']:.2e} | {r['F']:.2e} | {XM ** (1 - r['n']):.1e} | {r['Delta']} |")


if __name__ == "__main__":
    main()
