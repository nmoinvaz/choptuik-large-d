#!/usr/bin/env python3
"""#1162 step 4's two graphs, from work_vs_fit.csv, hindcast.csv, hindcast_law.csv and hindcast_d100000.csv.

    python3 -I step4_graph.py [--dir=.] [--out=step4]

<out>_blocks.svg: each block's distance of the M 32-resampled tail start from its released state at D 50000, beside the error
of the extrapolated start (degree 2 and degree 1 from the issue's D) and the estimated error at D 100000.
<out>_law.svg: the extrapolation's error against D for four blocks, with c3 |omega| (c3 = median over D 2000-32000).
The estimate is c3 |omega| with c3 from the hindcast; a spread over targets is under 30% and is not drawn.
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote, legend, marker  # noqa: E402

SKIP_START = ("p1_k13", "p1_k15", "p1_k17", "x4")
LAW_BLOCKS = ["p1_k13", "p1_k9", "c0", "Delta"]


def decade(v):
    return f"1e{round(math.log10(v)):+03d}".replace("+0", "").replace("-0", "-") if abs(math.log10(v) - round(math.log10(v))) < 1e-9 else ""


def opt(name, default):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def blocks_graph(d, out):
    vs = {(r["set"], int(r["deg"]), r["block"]): r for r in csv.DictReader(open(os.path.join(d, "work_vs_fit.csv")))
          if r["target"] == "50000"}
    order = [r["block"] for r in csv.DictReader(open(os.path.join(d, "work_vs_fit.csv")))
             if r["target"] == "50000" and r["set"] == "issue" and r["deg"] == "2"]
    order = [b for b in order if b != "x4"]
    est = {r["block"]: float(r["est_err_rel"]) for r in csv.DictReader(open(os.path.join(d, "hindcast_d100000.csv")))}
    series = [("tail start (M 32 resampled), D 50000", "circle"), ("extrapolated, degree 2, D 50000", "square"),
              ("extrapolated, degree 1, D 50000", "diamond"), ("estimate at D 100000, degree 2", "triangle")]
    pts = {}
    for b in order:
        r2, r1 = vs.get(("issue", 2, b)), vs.get(("issue", 1, b))
        if b not in SKIP_START and r2 and r2["start_rel"]:
            pts[(0, b)] = float(r2["start_rel"])
        if r2 and r2["fit_rel"]:
            pts[(1, b)] = float(r2["fit_rel"])
        if r1 and r1["fit_rel"]:
            pts[(2, b)] = float(r1["fit_rel"])
        if b in est:
            pts[(3, b)] = est[b]
    vals = list(pts.values())
    lo = 10 ** math.floor(math.log10(min(vals)))
    hi = 10 ** math.ceil(math.log10(max(vals)))
    W, H = 1100, 470
    svg = Svg(W)
    svg.text(16, 24, "D 50000: the tail's start against an extrapolated start, error of each block", size=15,
             fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "released form-S states, M 48; error relative to the block's largest value; p1 is one point per "
             "harmonic k, odd, up to 17", size=11)
    x0, top, pw, ph = 90, 80, 960, 290
    legend(svg, W - 16, 64, [(lab, SERIES[i]) for i, (lab, _) in enumerate(series)])
    xl, yl = axes(svg, x0, top, pw, ph, (-0.5, len(order) - 0.5), (lo, hi, "log"), "block", "relative error",
                  xfmt=lambda v: "", yfmt=decade)
    svg.add(f'<path d="M{x0},{yl(1e-8):.1f} L{x0 + pw},{yl(1e-8):.1f}" fill="none" stroke="{INK_SOFT}" stroke-width="1" '
            f'stroke-dasharray="4 4"/>')
    svg.text(x0 + pw - 4, yl(1e-8) - 6, "aim 1e-8", size=10, fill=INK_SOFT, anchor="end")
    for j, b in enumerate(order):
        svg.text(xl(j), top + ph + 15, b.replace("p1_k", "k"), size=9, anchor="middle")
        for i, (lab, shape) in enumerate(series):
            v = pts.get((i, b))
            if v is not None:
                marker(svg, shape, xl(j) + (i - 1.5) * 9, yl(v), SERIES[i], f"{lab}, {b}: {v:.3g}")
    h = footnote(svg, ["I1098-mac-a/ladder_records (D 622-20000), I1162-mac/states D 32000 and D 50000 tails",
                       "hp/i1162/work.py, hindcast.py"], None,
                 ["tail start: p1 k = 13, 15, 17 not shown (the stored start is unpatched, M 32's values)",
                  "extrapolated, degree 2: no prediction for p1 k = 15, 17; k = 13 is the worst (1.3e-7)",
                  "k, odd harmonics of p1; n<i>p, n<i>m, n<i>c: node i's p, m, c; mh: m_h"],
                 top + ph + 50, "github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(max(H, h)))


def law_graph(d, out):
    rows = [r for r in csv.DictReader(open(os.path.join(d, "hindcast.csv")))]
    law = {r["block"]: float(r["c3_median"]) for r in csv.DictReader(open(os.path.join(d, "hindcast_law.csv")))}
    est = {r["block"]: (float(r["est_err_rel"]), float(r["omega"]))
           for r in csv.DictReader(open(os.path.join(d, "hindcast_d100000.csv")))}
    series = {b: [(float(r["target"]), float(r["err_rel"]), float(r["omega"])) for r in rows if r["block"] == b]
              for b in LAW_BLOCKS}
    allv = [v for s in series.values() for _, v, _ in s] + [est[b][0] for b in LAW_BLOCKS]
    lo = 10 ** math.floor(math.log10(min(allv)))
    hi = 10 ** math.ceil(math.log10(max(allv)))
    W, H = 1100, 470
    svg = Svg(W)
    svg.text(16, 24, "The extrapolation's error against D, degree 2 through the three nearest smaller D", size=15,
             fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "dots: error against the solved state; line: c3 |omega|, c3 the median over D 2000-32000; "
             "D 50000 is held out of c3", size=11)
    x0, top, pw, ph = 90, 80, 960, 290
    legend(svg, W - 16, 64, [(b, SERIES[i]) for i, b in enumerate(LAW_BLOCKS)])
    xl, yl = axes(svg, x0, top, pw, ph, (800, 130000, "log"), (lo, hi, "log"), "target D", "relative error",
                  xfmt=lambda v: f"{v:g}", yfmt=decade)
    svg.add(f'<path d="M{x0},{yl(1e-8):.1f} L{x0 + pw},{yl(1e-8):.1f}" fill="none" stroke="{INK_SOFT}" stroke-width="1" '
            f'stroke-dasharray="4 4"/>')
    svg.text(x0 + pw - 4, yl(1e-8) - 6, "aim 1e-8", size=10, fill=INK_SOFT, anchor="end")
    for i, b in enumerate(LAW_BLOCKS):
        s = series[b]
        path = [(xl(D), yl(law[b] * w)) for D, _, w in s] + [(xl(100000), yl(est[b][0]))]
        svg.add('<path d="M' + " L".join(f"{x:.1f},{y:.1f}" for x, y in path) +
                f'" fill="none" stroke="{SERIES[i]}" stroke-width="1.5" stroke-dasharray="5 3"/>')
        for D, v, _ in s:
            marker(svg, "triangle" if D == 50000 else "circle", xl(D), yl(v), SERIES[i], f"{b}, D {D:g}: {v:.3g}")
        marker(svg, "cross", xl(100000), yl(est[b][0]), SERIES[i], f"{b}, D 100000 estimate: {est[b][0]:.3g}")
    h = footnote(svg, ["I1098-mac-a/ladder_records (D 250-20000), I1162-mac/states D 32000 and D 50000 tails",
                       "hp/i1162/hindcast.py"], None,
                 ["triangle: D 50000, from D 10000, 20000, 32000, not used for c3; cross: D 100000 estimate from D 20000, "
                  "32000, 50000 (c3 |omega|, not a bound)"],
                 top + ph + 50, "github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(max(H, h)))


def main():
    d = opt("dir", ".")
    out = opt("out", "step4")
    blocks_graph(d, f"{out}_blocks.svg")
    law_graph(d, f"{out}_law.svg")


if __name__ == "__main__":
    main()
