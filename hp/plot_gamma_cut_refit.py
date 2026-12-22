#!/usr/bin/env python3
"""gamma on the cut formula's variable (#1207), from data/gamma_cut_inputs.csv and data/gamma_cut_refit.csv
(hp/gamma_cut_refit.py). Top: gamma below D 4 against sqrt(D - 3), the refit's values carried below the lowest computed D, and
gamma(3) as the refit reads it beside what the same fits read on two planted truths that are 0 there. Bottom: every
prediction made without its reading, its spread over fit choices and its miss. Prints the table.
    cd hp && python3 plot_gamma_cut_refit.py [-o data/gamma_cut_refit.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, host_specs, marker  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def rows(name):
    return list(csv.DictReader(open(os.path.join(HERE, "data", name))))


def dim(item):
    return float(item[item.index("(") + 1:item.index(")")])


def decade(v):
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 else ""


def line(svg, pts, color, dash=None, width=1.5):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts)}" fill="none" stroke="{color}" stroke-width="{width}"{d}/>')


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "data", "gamma_cut_refit.svg")
    data = [(float(r["D"]), float(r["gamma"])) for r in rows("gamma_cut_inputs.csv")]
    R = rows("gamma_cut_refit.csv")
    real = {r["item"]: r for r in R if r["part"] == "real"}
    zero = [r for r in R if r["part"] == "plants" and "gamma(3.0)" in r["item"] and r["verdict"] == "NOT recovered"]
    W, X, PW, PH = 860, 96, 600, 270
    svg = Svg(W)
    g3 = real["gamma(3.0)"]
    y0 = caption(svg, 16, 22, f"γ below D 4 and at D = 3: the fits read γ(3) = {float(g3['value']):.3f} ± {float(g3['half']):.3f}, "
                 "and a value above 0 even for truths that are 0",
                 "γ against √(D − 3); ± is half the range over 24 fit choices, not an error bar")
    xm, ym = axes(svg, X, y0 + 14, PW, PH, (-0.06, 1), (0, 0.4), "√(D − 3)", "critical exponent γ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    low = [(d, g) for d, g in data if d <= 4]
    line(svg, [(xm(math.sqrt(d - 3)), ym(g)) for d, g in low], SERIES[0], width=1)
    last = None
    for d, g in low:
        x, y = xm(math.sqrt(d - 3)), ym(g)
        if last is None or math.hypot(x - last[0], y - last[1]) >= 9:
            marker(svg, SHAPES[0], x, y, SERIES[0], f"D {d}: γ {g:.12g}")
            last = (x, y)
    ext = sorted((dim(k), float(r["value"])) for k, r in real.items() if "n_s" not in k and dim(k) < low[0][0])
    line(svg, [(xm(math.sqrt(d - 3)), ym(g)) for d, g in ext + low[:1]], SERIES[1], "4 3")
    marker(svg, SHAPES[1], xm(0), ym(float(g3["value"])), SERIES[1], f"γ(3) from the refit: {g3['value']} ± {g3['half']}")
    for r in zero:
        marker(svg, SHAPES[2], xm(-0.03), ym(float(r["value"])), SERIES[2], f"{r['note']}: read {r['value']} ± {r['half']}, truth 0")
    svg.text(xm(math.sqrt(low[len(low) // 2][0] - 3)) + 30, ym(low[len(low) // 2][1]) + 22, "computed γ", size=11, fill=SERIES[0])
    svg.text(xm(0.02) + 14, ym(0.052), f"dashed: the refit below the lowest fitted D, γ(3) = {float(g3['value']):.3f} (square)", size=11, fill=SERIES[1])
    named = "; ".join(f"{float(r['value']):.4f} ({r['note'].split()[0]})" for r in zero)
    callout(svg, xm(-0.03), ym(float(zero[0]["value"])), f"diamonds: read on planted truths with γ(3) = 0: {named}", dx=50, dy=-4)

    y1 = y0 + 14 + PH + 74
    kinds = [("posted 2026-12-05 (fits of D 3.044 to 61)", "score", lambda r: r["reference"] and "second" not in r["item"], 0),
             ("held out below D 3.02", "heldout", lambda r: r["item"].startswith("gamma") and dim(r["item"]) < 4, 1),
             ("below the lowest computed D", "frontier-score", lambda r: True, 2)]
    pred = [(i, label, [r for r in R if r["part"] == part and keep(r)]) for label, part, keep, i in kinds]
    every = [r for _i, _l, rs in pred for r in rs]
    inside = sum(1 for r in every if r["verdict"] == "inside")
    worst = max(abs(float(r["miss_over_half"])) for r in every)
    y1 = caption(svg, 16, y1, f"Predictions made without their reading: {inside} of {len(every)} inside their spread, the largest miss {worst:.2g} of it",
                 "mark: |predicted − measured|; the bar above it: the ± quoted with the prediction (half the range over fit choices)")
    xm2, ym2 = axes(svg, X, y1 + 14, PW, PH, (0.006, 0.4, "log"), (1e-10, 1e-2, "log"), "dimension D (log of D − 3)", "size in γ (smaller is better)",
                    xfmt=lambda v: f"{3 + v:g}", yfmt=decade)
    for i, label, rs in pred:
        rs = sorted(rs, key=lambda r: dim(r["item"]))
        up = [(xm2(dim(r["item"]) - 3), ym2(float(r["half"]))) for r in rs]
        dn = [(xm2(dim(r["item"]) - 3), ym2(abs(float(r["miss"])))) for r in rs]
        for (x, y), (_x, z) in zip(up, dn):
            svg.line(x, y, x, z, SERIES[i])
            svg.line(x - 5, y, x + 5, y, SERIES[i], 2)
        for (x, z), r in zip(dn, rs):
            marker(svg, SHAPES[i], x, z, SERIES[i], f"D {dim(r['item'])}: predicted {r['value']} ± {r['half']}, measured {r['reference']}, miss {r['miss']}")
    svg.text(xm2(0.4) - 4, ym2(3e-3), pred[0][1], size=11, fill=SERIES[0], anchor="end")
    svg.text(xm2(0.0165), ym2(2e-6), pred[1][1], size=11, fill=SERIES[1])
    f = pred[2][2][0]
    callout(svg, xm2(dim(f["item"]) - 3), ym2(abs(float(f["miss"]))), f"D {dim(f['item'])}: miss {float(f['miss']):.1e}, ± {float(f['half']):.1e}", dx=70, dy=14)
    better_hint(svg, X, y1 + 14, PW, PH, where="right", label="smaller", reverse=True)
    svg.line(X, ym2(2e-9), X + PW, ym2(2e-9), INK_SOFT)
    svg.text(X + PW - 4, ym2(2e-9) - 5, "2e-9, the lowest readings' own error", size=10, anchor="end")
    stamp = data_stamp("data/gamma_cut_refit.csv", "data/gamma_cut_inputs.csv")
    machine = "fitted at 640 bits (python-flint) on " + (host_specs() or "a Mac")
    height = footnote(svg, [f"hp/data/gamma_cut_refit.csv and gamma_cut_inputs.csv at choptuik-large-d {stamp} (hp/gamma_cut_refit.py)"],
                      machine, [], y1 + 14 + PH + 50, REPO)
    text = keep_old_stamp(out, svg.finish(height), stamp)
    open(out, "w").write(text)
    print("wrote", out)
    print("| D | predicted | ± | measured | miss | miss / ± |")
    print("|---|---|---|---|---|---|")
    for r in every:
        print(f"| {dim(r['item'])} | {r['value']} | {r['half']} | {r['reference']} | {r['miss']} | {r['miss_over_half']} |")


if __name__ == "__main__":
    main()
