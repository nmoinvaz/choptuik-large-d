#!/usr/bin/env python3
"""The cut formula refitted with the low-D rows (hp/formula_cut_lowD.py), from its CSVs, in four panels. 1: at every row
below D 3.031 the selected fit's miss |fit - Delta| against the row's sigma, and form P's miss. 2: Delta(3) of every cell
of the scan against K, one line per cut end n_s; a filled mark is a cell that holds every row and the held-out z rules.
3: the fits that hold them on D 3 to 3.0148, with form P, the data rows and the predictions. 4: the predictions at the
walk points solved after them (formula_cut_lowD_score.py). Prints the scan's table.
    cd hp && python3 plot_formula_cut_lowD.py [-o data/formula_cut_lowD.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import SERIES, SHAPES, Svg, axes, better_hint, caption, esc, footnote, marker  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402
from plot_formula_cut_score import decade, end_labels, neg, polyline  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
DATA = os.path.join(HERE, "data")
TOP = 3.031


def read(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def dot(svg, x, y, color, title):
    svg.add(f'<g><circle cx="{x:.1f}" cy="{y:.1f}" r="2.4" fill="{color}"/><title>{esc(title)}</title></g>')


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(DATA, "formula_cut_lowD.svg")
    rows = [r for r in read("formula_cut_lowD_rows.csv") if float(r["D"]) < TOP]
    scan = read("formula_cut_lowD_scan.csv")
    curves = read("formula_cut_lowD_curves.csv")
    pred = read("formula_cut_lowD_predict.csv")
    score = read("formula_cut_lowD_score.csv")
    sel = (float(pred[0]["selected_n_s"]), int(pred[0]["selected_K"]))
    fit_name = f"n_s {sel[0]:g} K {sel[1]}"
    cv = {}
    for r in curves:
        cv.setdefault(r["fit"], []).append((float(r["D"]), float(r["Delta"])))
    for r in rows:
        r["d"] = float(r["D"])
        r["sig"] = float(r["sigma"])
    for r in rows:
        r["pmiss"] = abs(float(r["miss_P"]))
        r["fmiss"] = abs(float(r["miss_selected"]))
    W, X, PW, PH = 900, 92, 640, 250
    svg = Svg(W)
    y0 = caption(svg, 16, 22, f"The cut formula with the low-D rows in: every row below D {TOP} within "
                 f"{max(r['fmiss'] / r['sig'] for r in rows):.2f} σ at {fit_name}",
                 "each row's miss |fit − Δ|, its σ, and form P's miss; green: the ten lowest rows")
    xr = (0.006, 0.032, "log")
    yr = (1e-13, 1e-2, "log")
    xm, ym = axes(svg, X, y0 + 14, PW, PH, xr, yr, "D − 3 (log scale)", "size in Δ (smaller is better)", xfmt=lambda v: f"{v:g}", yfmt=decade)
    srt = sorted(rows, key=lambda r: r["d"])
    clip = lambda v: min(max(v, yr[0]), yr[1])  # noqa: E731
    polyline(svg, [(xm(r["d"] - 3), ym(clip(r["sig"]))) for r in srt], SERIES[1], 1.2)
    polyline(svg, [(xm(r["d"] - 3), ym(clip(r["pmiss"]))) for r in srt], SERIES[3], 1.2, "4 3")
    for r in srt:
        dot(svg, xm(r["d"] - 3), ym(clip(r["fmiss"])), SERIES[0], f"D {r['D']} ({r['class']}): |fit − Δ| {r['fmiss']:.3g}, σ {r['sig']:.3g}, {r['role']}")
    for r in srt:
        if r["role"] == "ho10":
            dot(svg, xm(r["d"] - 3), ym(clip(r["fmiss"])), SERIES[2], f"D {r['D']}: one of the ten lowest, miss {r['fmiss']:.3g}")
    last = srt[-1]
    end_labels(svg, xm(xr[1]) + 6, [(ym(clip(last["fmiss"])), "|fit − Δ|", SERIES[0]), (ym(clip(last["sig"])), "σ of the row", SERIES[1]),
                                    (ym(clip(last["pmiss"])), "form P's miss", SERIES[3])])
    better_hint(svg, X, y0 + 14, PW, PH, where="right", label="smaller", reverse=True)

    y1 = y0 + 14 + PH + 70
    ks = sorted({int(r["K"]) for r in scan})
    nss = sorted({float(r["n_s"]) for r in scan})
    yr2 = (1.0, 2.5)                               # cells outside it sit on the edge, their value in the mark's tooltip and the caption
    outside = [r for r in scan if not yr2[0] <= float(r["Delta_3"]) <= yr2[1]]
    y1 = caption(svg, 16, y1, "Δ(3) from each cell of the scan: it does not settle with K or the cut's end",
                 "a filled mark: the cell holds every row and the held-out z rules; the nearest data value is Δ = 2.014 at D 3.00697"
                 + "; off the axis: " + ", ".join(f"n_s {r['n_s']} K {r['K']}: {neg(r['Delta_3'][:7])}" for r in outside))
    xm2, ym2 = axes(svg, X, y1 + 14, PW, PH, (ks[0] - 4, ks[-1] + 10), yr2, "K (terms − 1)", "Δ(3) of the fit", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2f}")
    items = []
    for i, ns in enumerate(nss):
        pts = [(xm2(int(r["K"])), ym2(min(max(float(r["Delta_3"]), yr2[0]), yr2[1])), r) for r in scan if float(r["n_s"]) == ns]
        pts.sort(key=lambda t: t[2]["K"] and int(t[2]["K"]))
        polyline(svg, [(a, b) for a, b, _ in pts], SERIES[i % 9], 1)
        for a, b, r in pts:
            good = r["a"] == "1" and r["b"] == "1" and r["c"] == "1" and r["e"] == "1"
            marker(svg, SHAPES[0] if good else SHAPES[1], a, b, SERIES[i % 9], f"n_s {ns:g} K {r['K']}: Δ(3) {r['Delta_3']}, PASS {r['PASS']}, a-e {r['a']}{r['b']}{r['c']}{r['d']}{r['e']}")
        items.append((pts[-1][1], f"n_s {ns:g}", SERIES[i % 9]))
    end_labels(svg, xm2(ks[-1] + 10) + 4, items, 12)

    y2 = y1 + 14 + PH + 70
    names = [n for n in cv if n != "P"]
    yr3 = (1.7, 2.4)
    inside = lambda pts: [(xm3(d), ym3(v)) for d, v in pts if yr3[0] <= v <= yr3[1]]  # noqa: E731
    y2 = caption(svg, 16, y2, "The fits that hold every row, on D = 3 to 3.0148, against the data and the predictions below D 3.007",
                 "gray: each cell that holds the rows (two leave the axis below D 3.001); blue: the selected one; dashed: form P")
    xm3, ym3 = axes(svg, X, y2 + 14, PW, PH, (2.9995, 3.0148), yr3, "dimension D", "Δ", xfmt=lambda v: f"{v:.4f}", yfmt=lambda v: f"{v:.2f}")
    for n in sorted(names, key=lambda n: n == fit_name):
        polyline(svg, inside(cv[n]), SERIES[0] if n == fit_name else SERIES[-1], 1.8 if n == fit_name else 0.8)
    polyline(svg, inside(cv["P"]), SERIES[3], 1.2, "4 3")
    for r in rows[::3]:
        if r["d"] < 3.0148:
            dot(svg, xm3(r["d"]), ym3(float(r["Delta"])), SERIES[2], f"D {r['D']} ({r['class']}): Δ {r['Delta'][:12]}")
    for r in pred:
        d = float(r["D"])
        dot(svg, xm3(d), ym3(float(r["pred_selected"])), SERIES[1], f"k {r['k']} D {r['D']}: {r['pred_selected']}, spread over cells {r['spread_cells']}")
    end_labels(svg, xm3(3.0148) + 6, [(ym3(cv[fit_name][-1][1]), "selected fit", SERIES[0]), (ym3(cv["P"][-1][1]), "form P", SERIES[3])], 13)
    svg.text(xm3(3.0054), ym3(float(pred[-1]["pred_selected"])) + 24, "predictions", size=11, fill=SERIES[1])
    svg.text(xm3(3.0100), ym3(2.04) - 14, "rows", size=11, fill=SERIES[2])

    y3 = y2 + 14 + PH + 70
    ratio = [float(r["miss_over_spread"]) for r in score]
    y3 = caption(svg, 16, y3, f"The predictions scored: {len(score)} walk points solved after the fit, missed by {min(ratio):.1f} to {max(ratio):.1f} times the quoted spread",
                 "each predicted D the walk has reached; the walk's own starting guess is a parabola through its last three points")
    xm4, ym4 = axes(svg, X, y3 + 14, PW, PH, (3.0065, 3.0070), (1e-11, 1e-2, "log"), "dimension D", "size in Δ (smaller is better)",
                    xfmt=lambda v: f"{v:.4f}", yfmt=decade)
    items = []
    for name, key, color in (("form P", "P_minus_walk", SERIES[3]), ("walk's own start", "start_minus_walk", SERIES[-1]),
                             ("selected fit", "fit_minus_walk", SERIES[0]), ("quoted spread", "spread_cells", SERIES[1])):
        pts = sorted((xm4(float(r["D"])), ym4(abs(float(r[key]))), r) for r in score)
        polyline(svg, [(a, b) for a, b, _ in pts], color, 1.2, "4 3" if key == "spread_cells" else None)
        for a, b, r in pts:
            dot(svg, a, b, color, f"D {r['D']}: {name} {r[key]}")
        items.append((pts[-1][1], name, color))
    end_labels(svg, xm4(3.0070) + 6, items)
    stamp = data_stamp("data/formula_cut_lowD_rows.csv", "data/formula_cut_lowD_scan.csv", "data/formula_cut_lowD_predict.csv",
                       "data/formula_cut_lowD_score.csv")
    srcs = [f"hp/data/formula_cut_lowD_*.csv at choptuik-large-d {stamp}"]
    machine = "x86-64 Linux, python-flint"
    height = footnote(svg, srcs, machine, [], y3 + 14 + PH + 50, REPO)
    text = keep_old_stamp(out, svg.finish(height), stamp)
    open(out, "w").write(text)
    print("wrote", out)
    print("| n_s | K | Δ(3) | z ho10 | z ho4 | z hod | max |r|/σ | Δ∞ − ladder / E | a b c d e |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in scan:
        print(f"| {r['n_s']} | {r['K']} | {r['Delta_3']} | {r['z_ho10']} | {r['z_ho4']} | {r['z_hod']} | {r['max_r_over_sigma']} | {r['Delta_inf_over_E']} | {r['a']}{r['b']}{r['c']}{r['d']}{r['e']} |")


if __name__ == "__main__":
    main()
