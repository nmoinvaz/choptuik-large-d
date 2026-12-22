#!/usr/bin/env python3
"""The cut formula refitted with the low-D rows (hp/formula_cut_lowD.py), from its CSVs. Top: at every row below D 3.031 the
selected fit's miss |fit - Delta| against the row's sigma, and form P's miss. Middle: Delta(3) of every cell of the scan against K,
one line per cut end n_s; a filled mark is a cell that holds every row and the held-out z rules. Bottom: the fits that hold them
on D 3 to 3.0148, with form P, the data rows, and the predictions of the walk below D 3.007 with their spread over cells. Prints
the tables. Each series is labeled in its own color at its line's end.
    cd hp && python3 plot_formula_cut_lowD.py [-o data/formula_cut_lowD.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import GRID, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, host_specs, marker, nice_ticks  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402
from plot_formula_cut_score import decade, end_labels, neg, polyline  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
DATA = os.path.join(HERE, "data")
TOP = 3.031


def read(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(DATA, "formula_cut_lowD.svg")
    rows = [r for r in read("formula_cut_lowD_rows.csv") if float(r["D"]) < TOP]
    scan = read("formula_cut_lowD_scan.csv")
    curves = read("formula_cut_lowD_curves.csv")
    pred = read("formula_cut_lowD_predict.csv")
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
    classes = sorted({r["class"] for r in rows})
    y0 = caption(svg, 16, 22, f"The cut formula with the low-D rows in: every row below D {TOP} within "
                 f"{max(float(r['miss_selected']) / float(r['sigma']) if False else abs(float(r['miss_selected'])) / float(r['sigma']) for r in rows):.2f} σ at {fit_name}",
                 "top: |fit − Δ| and the row's σ, with form P's miss; middle: Δ(3) of each cell; bottom: the fits that hold the rows, to D = 3")
    xr = (3.0065, 3.0315)
    yr = (1e-13, 1e-2, "log")
    xm, ym = axes(svg, X, y0 + 14, PW, PH, xr, yr, "dimension D", "size in Δ (smaller is better)", xfmt=lambda v: f"{v:.3f}", yfmt=decade)
    srt = sorted(rows, key=lambda r: r["d"])
    clip = lambda v: min(max(v, yr[0]), yr[1])  # noqa: E731
    polyline(svg, [(xm(r["d"]), ym(clip(r["sig"]))) for r in srt], SERIES[1], 1.2)
    polyline(svg, [(xm(r["d"]), ym(clip(r["pmiss"]))) for r in srt], SERIES[3], 1.2, "4 3")
    for r in srt[::2]:
        marker(svg, SHAPES[0], xm(r["d"]), ym(clip(r["fmiss"])), SERIES[0], f"D {r['D']} ({r['class']}): |fit − Δ| {r['fmiss']:.3g}, σ {r['sig']:.3g}, {r['role']}")
    for r in srt:
        if r["role"] == "ho10":
            marker(svg, SHAPES[2], xm(r["d"]), ym(clip(r["fmiss"])), SERIES[2], f"D {r['D']}: held-out (ten lowest) fit's miss {r['fmiss']:.3g}")
    last = srt[-1]
    end_labels(svg, xm(xr[1]) + 6, [(ym(clip(last["fmiss"])), "|fit − Δ|", SERIES[0]), (ym(clip(last["sig"])), "σ of the row", SERIES[1]),
                                    (ym(clip(last["pmiss"])), "form P's miss", SERIES[3])])
    better_hint(svg, X, y0 + 14, PW, PH, where="right", label="smaller", reverse=True)

    y1 = y0 + 14 + PH + 70
    ks = sorted({int(r["K"]) for r in scan})
    nss = sorted({float(r["n_s"]) for r in scan})
    d3 = [float(r["Delta_3"]) for r in scan]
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
    better_hint(svg, X, y1 + 14, PW, PH, where="right", label="", reverse=True) if False else None

    y2 = y1 + 14 + PH + 70
    names = [n for n in cv if n != "P"]
    ds = [d for d, _ in cv["P"]]
    allv = [v for n in cv for _, v in cv[n]]
    yr3 = (min(allv + [2.0]) - 0.02, max(allv) + 0.02)
    y2 = caption(svg, 16, y2, "The fits that hold every row, on D = 3 to 3.0148, against the data and the predictions below D 3.007",
                 "lines: each held cell, the selected one in the first color, form P dashed; marks: the stretched and tilted rows; bars: the predictions' spread over cells")
    xm3, ym3 = axes(svg, X, y2 + 14, PW, PH, (2.9995, 3.0148), yr3, "dimension D", "Δ", xfmt=lambda v: f"{v:.4f}", yfmt=lambda v: f"{v:.2f}")
    polyline(svg, [(xm3(d), ym3(v)) for d, v in cv["P"]], SERIES[3], 1.2, "4 3")
    for i, n in enumerate(names):
        polyline(svg, [(xm3(d), ym3(v)) for d, v in cv[n]], SERIES[0] if n == fit_name else SERIES[7], 1.6 if n == fit_name else 0.8)
    for r in rows[::3]:
        if r["d"] < 3.0148:
            marker(svg, SHAPES[2], xm3(r["d"]), ym3(float(r["Delta"])), SERIES[2], f"D {r['D']} ({r['class']}): Δ {r['Delta'][:12]}")
    for r in pred:
        d = float(r["D"])
        svg.line(xm3(d), ym3(float(r["pred_max_cells"])), xm3(d), ym3(float(r["pred_min_cells"])), SERIES[1])
        marker(svg, SHAPES[3], xm3(d), ym3(float(r["pred_selected"])), SERIES[1], f"k {r['k']} D {r['D']}: {r['pred_selected']}, spread over cells {r['spread_cells']}")
    end_labels(svg, xm3(3.0148) + 6, [(ym3(cv[fit_name][-1][1]), "selected fit", SERIES[0]), (ym3(cv["P"][-1][1]), "form P", SERIES[3])], 13)
    svg.text(xm3(3.0054), ym3(float(pred[-1]["pred_selected"])) + 24, "predictions", size=11, fill=SERIES[1])
    stamp = data_stamp("data/formula_cut_lowD_rows.csv", "data/formula_cut_lowD_scan.csv", "data/formula_cut_lowD_predict.csv")
    srcs = [f"hp/data/formula_cut_lowD_*.csv at choptuik-large-d {stamp} (hp/formula_cut_lowD.py; form P = the _K56_allrows fit)",
            f"top: every second row marked; {len(rows)} rows below D {TOP}, {len(scan)} cells; bottom: {len(names)} fits"]
    machine = "fitted at 1024 bits (python-flint) on " + (host_specs() or "a Fly sprite")
    height = footnote(svg, srcs, machine, [], y2 + 14 + PH + 50, REPO)
    text = keep_old_stamp(out, svg.finish(height), stamp)
    open(out, "w").write(text)
    print("wrote", out)
    print("| n_s | K | Δ(3) | z ho10 | z ho4 | z hod | max |r|/σ | Δ∞ − ladder / E | a b c d e |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in scan:
        print(f"| {r['n_s']} | {r['K']} | {r['Delta_3']} | {r['z_ho10']} | {r['z_ho4']} | {r['z_hod']} | {r['max_r_over_sigma']} | {r['Delta_inf_over_E']} | {r['a']}{r['b']}{r['c']}{r['d']}{r['e']} |")


if __name__ == "__main__":
    main()
