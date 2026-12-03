#!/usr/bin/env python3
"""The mixed solver's march at n < 0 (#1107, notes/NEG_N.md 2.9): |Delta - series|, max|F| and the outward steps'
tail against e, from OUT/<tag>.csv of `negn_qd.py march`, with amendment 11's bars on |Delta - series| (2.4e-6 at
e = -0.030, 1.8e-5 at e = -0.035) and the ratio test's fold interval e* in [-0.0555, -0.0543]. Prints the table.
    python3 plot_march_qd.py RAW/I1107-dh610/step3/qd/march [--tag march] [-o march_qd.svg]
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from data_graphs import INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
BARS = ((-0.030, 2.4e-6), (-0.035, 1.8e-5))
FOLD = (-0.0555, -0.0543)


def load(path, tag):
    out = []
    for r in csv.DictReader(open(path)):
        if r["tag"] != tag:
            continue
        ms = r.get("minus_series")
        out.append(dict(e=float(r["e"]), n=float(r["n"]), Delta=r["Delta"], F=float(r["maxF"]),
                        tail_o=float(r["tail_o"]), ms=float(ms) if ms not in (None, "", "None") else None,
                        code=r["code"]))
    return sorted(out, key=lambda r: -r["e"])


def lg(v):
    return math.log10(max(abs(v), 1e-300))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--tag", default="march")
    ap.add_argument("-o", default="march_qd.svg")
    a = ap.parse_args()
    pts = load(os.path.join(a.out, a.tag + ".csv"), a.tag)
    if not pts:
        sys.exit("no points")
    e_lo = min(-0.06, min(r["e"] for r in pts) - 0.002)
    e_hi = max(r["e"] for r in pts) + 0.002
    ys = [lg(r[k]) for r in pts for k in ("F", "tail_o")] + [lg(r["ms"]) for r in pts if r["ms"]]
    y_lo, y_hi = math.floor(min(ys + [-30])) - 1, math.ceil(max(ys + [-4])) + 1
    W, X, Y, PW, PH = 780, 86, 70, 560, 300
    svg = Svg(W)
    y0 = caption(svg, 16, 22, "The quad-double march toward the fold at n < 0",
                 "|Δ − #1098's series|, max|F| and the outward steps' tail at each accepted point (fixed e)")
    xm, ym = axes(svg, X, y0 + 10, PW, PH, (e_lo, e_hi), (y_lo, y_hi), "e = 1/(D − 2)", "each quantity (log₁₀)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{int(v)}")
    x0, x1 = xm(FOLD[0]), xm(FOLD[1])
    svg.add(f'<rect x="{min(x0, x1):.1f}" y="{ym(y_hi):.1f}" width="{abs(x1 - x0):.1f}" height="{ym(y_lo) - ym(y_hi):.1f}" '
            f'fill="{SERIES[3]}" opacity="0.18"/>')
    svg.text(min(x0, x1) + 3, ym(y_hi) + 12, "ratio test's e*", size=10, fill=INK_SOFT)
    for e_b, bar in BARS:
        marker(svg, "triangle", xm(e_b), ym(lg(bar)), INK_SOFT, f"bar on |Δ − series| at e {e_b}: {bar:.1e}")
    series = (("ms", SERIES[0], "circle", "|Δ − series|"), ("F", SERIES[1], "square", "max|F|"),
              ("tail_o", SERIES[2], "diamond", "outward tail"))
    for key, col, shape, name in series:
        p = [r for r in pts if r[key] is not None]
        if len(p) > 1:
            line = " ".join(f"{xm(r['e']):.1f},{ym(lg(r[key])):.1f}" for r in p)
            svg.add(f'<polyline points="{line}" fill="none" stroke="{col}" stroke-width="1.5" opacity="0.6"/>')
        for r in p:
            marker(svg, shape, xm(r["e"]), ym(lg(r[key])), col,
                   f"e {r['e']:.5f} (n {r['n']:.2f}): {name} {r[key]:.2e} (code {r['code']})")
    last = pts[-1]
    callout(svg, xm(last["e"]), ym(lg(last["F"])), f"last point e {last['e']:.4f}, n {last['n']:.1f}", dx=40, dy=-30)
    legend(svg, X + PW, y0 + 2, [(name, col) for _, col, _, name in series] + [("bars, amendment 11", INK_SOFT)])
    better_hint(svg, X, y0 + 10, PW, PH, where="axis", label="march", reverse=True)
    codes = sorted({r["code"] for r in pts})
    srcs = [f"raw I1107-dh610 qd/{os.path.basename(os.path.normpath(a.out))}/{a.tag}.csv",
            "negn_qd.py " + ", ".join(codes), "hp/i1107/plot_march_qd.py"]
    height = footnote(svg, srcs, "dh610 (i7-12700)", [], y0 + 10 + PH + 50, REPO)
    open(a.o, "w").write(svg.finish(height))
    print("wrote", a.o)
    print("| e | n | Delta | Delta - series | max\\|F\\| | outward tail |")
    print("|---|---|---|---|---|---|")
    for r in pts:
        ms = f"{r['ms']:.2e}" if r["ms"] is not None else "-"
        print(f"| {r['e']:.5f} | {r['n']:.2f} | {r['Delta']} | {ms} | {r['F']:.2e} | {r['tail_o']:.1e} |")


if __name__ == "__main__":
    main()
