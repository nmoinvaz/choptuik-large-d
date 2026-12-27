#!/usr/bin/env python3
"""lambda = 1/gamma at large D (data/gamma_form_s.csv): how fast gamma nears 1/2, with the double-double points below
D 61 in gray (data/gamma_all.csv), and how far each reading fell from the value registered before it ran
(data/gamma_form_s_forecast.csv). Prints the table.

    cd hp && python3 plot_gamma_form_s.py [-o gamma_form_s.svg]
"""
import csv
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
MACHINE = "readings by hp/form_s_gamma.py on desktop-pc (Windows, 20 cores), quad-double determinants"


def rd(name):
    with open(os.path.join(HERE, "data", name), newline="") as fh:
        return list(csv.DictReader(fh))


def decade(v):
    e = round(math.log10(v))
    return f"1e{e}" if abs(math.log10(v) - e) < 1e-9 else ""


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "gamma_form_s.svg")
    mp.mp.dps = 40
    rows, fc = rd("gamma_form_s.csv"), {r["D"]: r for r in rd("gamma_form_s_forecast.csv")}
    a1 = float(next(r for r in rd("gamma_form_s_fit.csv") if r["points"] == "all" and r["constant"] == "2")["a1"])
    dd = [r for r in rd("gamma_all.csv") if r["kind"] == "dd"]
    half = mp.mpf(1) / 2
    gap = {r["D"]: float(half - mp.mpf(r["gamma"])) for r in rows + dd}
    gray = SERIES[-1]
    W, X, PW, PH = 860, 96, 640, 240
    svg = Svg(W)
    y0 = caption(svg, 16, 22, f"γ(D) nears 1/2 as 1/n, D {rows[0]['D']} to {rows[-1]['D']}",
                 "n = D − 2; the dashed line is the fit's first term alone")
    xr = (8, 5e4, "log")
    xm, ym = axes(svg, X, y0 + 10, PW, PH, xr, (1e-6, 1, "log"), "dimension D", "1/2 − γ", xfmt=decade, yfmt=decade)
    pts = [(D, a1 / (4 * (D - 2))) for D in (8, 12, 20, 50, 200, 1000, 5e4)]
    svg.add(f'<path d="M' + " L".join(f"{xm(D):.1f},{ym(v):.1f}" for D, v in pts)
            + f'" fill="none" stroke="{gray}" stroke-width="1.5" stroke-dasharray="6 4"/>')
    for r in dd:
        marker(svg, "circle", xm(float(r["D"])), ym(gap[r["D"]]), gray, f"D {r['D']}: 1/2 − γ {gap[r['D']]:.4e} (double-double)")
    for r in rows:
        marker(svg, "circle", xm(float(r["D"])), ym(gap[r["D"]]), SERIES[0], f"D {r['D']}: λ {r['lam'][:24]}, γ {r['gamma'][:24]}")
    legend(svg, X + PW, y0 + 2, [("form S's states", SERIES[0]), ("double-double, D ≤ 61", gray)])
    hi = rows[-1]
    callout(svg, xm(float(hi["D"])), ym(gap[hi["D"]]), f"D {hi['D']}: γ {hi['gamma'][:14]}", dx=-190, dy=26)

    y1 = y0 + 10 + PH + 76
    xm2, ym2 = axes(svg, X, y1, PW, PH, (100, 5e4, "log"), (1e-4, 10, "log"), "dimension D", "|λ − forecast| / its bar",
                    xfmt=lambda v: decade(v) or (f"{v:g}" if v in (200, 500, 2000, 5000, 20000) else ""),
                    yfmt=decade)
    svg.add(f'<path d="M{X},{ym2(1):.1f} L{X + PW},{ym2(1):.1f}" stroke="{SERIES[1]}" stroke-width="2"/>')
    seen = [r for r in rows if r["D"] in fc]
    for r in seen:
        miss, bar = abs(float(r["delta_forecast"])), float(fc[r["D"]]["bar"])
        x = xm2(float(r["D"]))
        if miss > bar:
            callout(svg, x, ym2(miss / bar), f"D {r['D']}: missed, {miss:.1e} against {bar:.0e}", dx=-190, dy=-8)
        marker(svg, "circle", x, ym2(miss / bar), SERIES[0], f"D {r['D']}: miss {miss:.1e}, bar {bar:.1e}")
    legend(svg, X + PW, y1 - 8, [("miss over bar", SERIES[0]), ("the bar set before the run", SERIES[1])])
    better_hint(svg, X, y1, PW, PH, where="right", label="smaller", reverse=True)
    srcs = ["hp/data/gamma_form_s.csv (hp/export_gamma_form_s.py)", "hp/data/gamma_form_s_forecast.csv, the last forecast made before each run",
            "hp/data/gamma_all.csv (gray)"]
    height = footnote(svg, srcs, MACHINE, [], y1 + PH + 50, REPO)
    with open(out, "w") as fh:
        fh.write(svg.finish(height))
    print("wrote", out)
    print("| D | λ | γ | λ − forecast | bar |\n|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['D']} | {r['lam'][:24]} | {r['gamma'][:22]} | {r['delta_forecast'] or '-'} | {fc[r['D']]['bar'] if r['D'] in fc else '-'} |")


if __name__ == "__main__":
    main()
