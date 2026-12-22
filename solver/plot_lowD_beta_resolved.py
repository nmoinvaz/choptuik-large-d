#!/usr/bin/env python3
"""beta toward D = 3 on the rows whose M error is measured (notes/LOW_D.md section 21): (a) beta/sqrt(D - 3) of the
stretched and the uniform rows on D 3.0068-3.04, with the form the second rule picked and the first table's peak; (b)
the usable rows on D 3.007-3.1 against that form, S1B, and against the next best, PW1.

    python3 solver/plot_lowD_beta_resolved.py [-o hp/data/beta_resolved_lowD.svg]

Data: hp/data/f1_beta_resolved_lowD.csv (the rows) and hp/data/beta_forms_resolved_lowD.csv (the forms' coefficients,
from solver/lowD_beta_resolved.py score). Prints what it marks.
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "hp"))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, callout, caption, footnote, marker  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402
from lowD_beta_resolved import OUT, TABLE  # noqa: E402
from plot_lowD_beta_forms import form_y  # noqa: E402
from plot_lowD_endgame import REPO, frame, polyline, thinned  # noqa: E402

GRAY = SERIES[-1]


def ring(svg, x, y, color, title):
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{SURFACE}" stroke="{color}" stroke-width="1.6">'
            f'<title>{title}</title></circle>')


def draw(stamp):
    with open(TABLE, newline="") as f:
        rows = [dict(e=float(r["D"]) - 3, D=r["D"], y=float(r["beta_over_sqrt_e"]), M=int(r["M"]), grid=r["grid"],
                     use=r["usable"] == "1", err=float(r["y_err"] or 0)) for r in csv.DictReader(f)
                if float(r["D"]) <= 3.1 + 1e-9]
    with open(OUT, newline="") as f:
        forms = {r["form"]: r for r in csv.DictReader(f)}
    s1b, pw1 = forms["S1B"], forms["PW1"]
    sigma = float(s1b["sigma"])
    picked = s1b["verdict"] == "pick S1B"
    if not picked and s1b["verdict"] != "no pick (unstable S1B)":
        sys.exit(f"the rule's verdict on S1B is {s1b['verdict']}: this graph has no text for it")
    low_e = min(r["e"] for r in rows)
    n_walk = sum(r["grid"] == "stretched" for r in rows)
    svg = Svg(1000)
    svg.text(16, 24, "Low D: β toward D = 3 on the rows resolved in M", size=14, fill=INK, weight="bold")
    X, W, H = 96, 820, 300

    y0 = caption(svg, 16, 52, "a. β/√(D − 3): the peak at D 3.0135 and the fall below it were the M 320 grid's truncation",
                 "The rows kept have a measured or estimated M error below 1.7×10⁻⁵, less than a marker. They turn over near "
                 "D 3.010, between the two groups of rows.")
    xr, xt = (0.0058, 0.042), [0.006, 0.007, 0.01, 0.015, 0.02, 0.03, 0.04]
    xm, ym = frame(svg, X, y0, W, H, (*xr, "log"), (0.16285, 0.16535), xt, [0.163, 0.1635, 0.164, 0.1645, 0.165],
                   "D − 3 (log scale)", "β / √(D − 3)", lambda v: f"{v:g}", lambda v: f"{v:.4f}")
    grid = [math.exp(math.log(low_e) + k * (math.log(0.042) - math.log(low_e)) / 200) for k in range(201)]
    curve = [(form_y(s1b, v), v) for v in grid]
    polyline(svg, [(xm(v), ym(q)) for q, v in curve], SERIES[2], 1.8)
    inside = [r for r in rows if r["e"] <= xr[1]]
    for keep, col, shape in ((lambda r: not r["use"], GRAY, None), (lambda r: r["use"] and r["grid"] == "uniform", SERIES[1], "square"),
                             (lambda r: r["grid"] == "stretched", SERIES[0], "circle")):
        rs = [r for r in inside if keep(r) and r["y"] > 0.16285]
        for i in thinned([(xm(r["e"]), ym(r["y"])) for r in rs], 11.0 if shape else 8.0):
            r = rs[i]
            tip = f"D {r['D']}, {r['grid']} M {r['M']}: beta/sqrt(D - 3) {r['y']:.6f}"
            if shape:
                marker(svg, shape, xm(r["e"]), ym(r["y"]), col, tip)
            else:
                ring(svg, xm(r["e"]), ym(r["y"]), col, tip)
    old = next(r for r in rows if r["D"] == "3.0135")
    callout(svg, xm(old["e"]), ym(old["y"]), "the first table's peak, 0.1651", 40, -16)
    top, at = max(curve)
    low = min((r for r in rows if r["grid"] == "stretched"), key=lambda r: r["e"])
    drop = min((r for r in rows if not r["use"] and r["e"] < 0.012), key=lambda r: r["y"])
    print(f"form's maximum {top:.6f} at D {3 + at:.5f}; lowest row D {low['D']} at {low['y']:.6f}; dropped rows down to {drop['y']:.6f}")
    kx, ky = X + 20, y0 + H - 76
    marker(svg, "circle", kx, ky - 4, SERIES[0], "stretched")
    svg.text(kx + 12, ky, f"stretched θ grid, M′ 320 (the walk: {n_walk} rows, thinned here)", size=11, fill=INK)
    marker(svg, "square", kx, ky + 14, SERIES[1], "uniform")
    svg.text(kx + 12, ky + 18, "uniform grid, M 320–512, D ≥ 3.0193", size=11, fill=INK)
    ring(svg, kx, ky + 32, GRAY, "not used")
    svg.text(kx + 12, ky + 36, "uniform grid, not used: M error above the bar or not measured", size=11, fill=INK)
    polyline(svg, [(kx - 8, ky + 50), (kx + 8, ky + 50)], SERIES[2], 1.8)
    svg.text(kx + 12, ky + 54, "S1B, β₀ + c√e(1 + a√e) with e = D − 3, " + ("the rule's pick" if picked else "not picked: unstable over the windows"), size=11, fill=INK)

    use = [r for r in rows if r["use"]]
    res = {f: [(r, (r["y"] - form_y(forms[f], r["e"])) / math.hypot(sigma, r["err"])) for r in use] for f in ("S1B", "PW1")}
    for f in res:
        v = [q for _, q in res[f]]
        print(f"{f}: residuals {min(v):+.2f} to {max(v):+.2f} units; at the lowest D {min(res[f], key=lambda t: t[0]['e'])[1]:+.2f}")
    hb = 210
    worst = min(res["S1B"], key=lambda t: t[0]["e"])[1]
    y1 = caption(svg, 16, y0 + H + 62, f"b. The usable rows on D {3 + low_e:.3f}–3.1 against S1B, and against the next best form, PW1",
                 f"In units of the tolerance σ = 1.7×10⁻⁵ with the row's own error. S1B's misses are smooth and reach {worst:+.1f} at "
                 "the lowest D, so it interpolates the rows and is not shown to be the law.")
    lim = 4.0
    xt2 = [0.006, 0.01, 0.02, 0.03, 0.05, 0.1]
    xm2, ym2 = frame(svg, X, y1, W, hb, (0.0058, 0.107, "log"), (-lim, lim), xt2, [-4, -2, 0, 2, 4], "D − 3 (log scale)",
                     "(row − form) / unit", lambda v: f"{v:g}", lambda v: f"{v:g}")
    svg.add(f'<rect x="{X}" y="{ym2(1):.1f}" width="{W}" height="{ym2(-1) - ym2(1):.1f}" fill="{INK_SOFT}" opacity="0.12"/>')
    svg.text(X + W - 6, ym2(1) - 5, "±1 unit", size=10, anchor="end")
    for f, col, shape in (("PW1", SERIES[3], "triangle"), ("S1B", SERIES[2], "circle")):
        pts = sorted(((xm2(r["e"]), ym2(q), r, q) for r, q in res[f]), key=lambda t: t[2]["e"])
        polyline(svg, [(a, b) for a, b, _, _ in pts], col, 1.2)
        for i in thinned([(a, b) for a, b, _, _ in pts]):
            a, b, r, q = pts[i]
            marker(svg, shape, a, b, col, f"D {r['D']}: row - {f} {q:+.2f} units")
    mx = X + 300
    for f, col, shape in (("S1B", SERIES[2], "circle"), ("PW1", SERIES[3], "triangle")):
        marker(svg, shape, mx, y1 + 14, col, f)
        svg.text(mx + 11, y1 + 18, {"S1B": ("S1B, the pick" if picked else "S1B, unstable") + f": Q {float(s1b['Q']):.2f}, H {float(s1b['H']):.1f}",
                                     "PW1": f"PW1, c·e^p(1 + a√e): Q {float(pw1['Q']):.2f}, H {float(pw1['H']):.1f}, "
                                            "not admissible"}[f], size=11, fill=INK)
        mx += 190
    sources = [f"hp/data/f1_beta_resolved_lowD.csv (k 21–63) and beta_forms_resolved_lowD.csv at choptuik-large-d {stamp} "
               "(solver/lowD_beta_resolved.py)"]
    height = footnote(svg, sources, "fits on an Apple M5 Mac", [], y1 + hb + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(ROOT, "hp", "data", "beta_resolved_lowD.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(TABLE, OUT)
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
