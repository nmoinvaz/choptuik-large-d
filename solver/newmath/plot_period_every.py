#!/usr/bin/env python3
"""One picture of period_every.py: the formula as lines, the solved points as dots, and the misses below (#1326; notes/PERIOD_EVERY.md).

    python3 solver/newmath/plot_period_every.py OUT.svg [--form=E010] [--mutate=shift]

Top: echo period against D for solutions 1 to 11, 15, 20, 30, 40, 50.  Bottom: the miss of the formula at every solved point, |100 (formula/solved - 1)| in
percent, with the 0.01% line.  --mutate=shift moves the points of solution 6 by 0.05% before the misses are drawn; the script then exits 1 because a
solved point lies off the formula by more than the form's bar (it must, so the picture can fail)."""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = sys.argv[:1]
sys.path[:0] = [os.path.join(ROOT, "hp"), HERE]
import data_graphs as G  # noqa: E402
import period_every as E  # noqa: E402
from plot_period_all import ramp  # noqa: E402

P_URL = "https://github.com/nmoinvaz/choptuik-large-d"


def main():
    out = ARGS[0]
    name = OPT.get("form", "E010")
    forms, coefs = E.load_forms(); S = forms[name]; tm, co = coefs[name]
    R = E.Rows(S["Dmin"], move=6 if OPT.get("mutate") == "shift" else None)
    w, dinf = E.rows_view(S, R)
    miss = 100 * (E.predict(S, co, tm, R.k, R.n, w, dinf) / R.d - 1)
    worst = float(abs(miss).max())
    ks = list(range(1, 51))
    solved = sorted(set(int(k) for k in R.kk))
    color = ramp(ks)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "One formula for the echo period of every solution, 1 to 50", f"Lines: the formula ({len(tm)} fitted numbers), solutions 1 to 50, from x = k/(D − 2) = 1.3 on for k ≥ 4. Dots: the 16 solutions solved at finite D (at most 150 rows each in the top panel; every row below). D from 4 up.")
    lo, hi = 4.0, 100000.0
    X, Y = G.axes(svg, 70, y + 26, 860, 520, (lo, hi, "log"), (0.4, 14, "log"), "number of dimensions D", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k in ks:
        Ds = np.geomspace(max(lo, 2 + k / 1.3) if k >= 4 else lo, hi, 90)
        kk = np.full(len(Ds), float(k)); n = Ds - 2
        wk = np.full(len(Ds), R.states[k][1]) if S["dinf"] == "table" else E.omega_inf(kk, True)
        dk = 2 * math.pi / wk if S["dinf"] == "series" else np.full(len(Ds), R.states[k][0])
        f = E.predict(S, co, tm, kk, n, wk, dk)
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="1.6" stroke-opacity="0.6" points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in zip(Ds, f)) + '"/>')
        if k in (1, 2, 3, 4, 6, 8, 11, 15, 20, 30, 40, 50):
            svg.text(X(Ds[-1]) + 6, Y(f[-1]) + 4, str(k), size=12, fill=color[k])
    thin = R.thin()
    for k, Dv, dv, tn in zip(R.kk, R.D, R.d, thin):
        if tn and k in color and lo <= Dv <= hi:
            svg.add(f'<circle cx="{X(Dv):.1f}" cy="{Y(dv):.1f}" r="3.6" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {Dv:g}: {dv:.6f}</title></circle>')
    y2 = y + 590
    y2 = G.caption(svg, 16, y2, "How far off it is at every solved point", "In percent, lower is better. The dashed line is the 0.01% bar.")
    fmt = lambda v: f"{v:g}%" if abs(math.log10(v) - round(math.log10(v))) < 1e-6 else ""
    X2, Y2 = G.axes(svg, 70, y2 + 20, 860, 230, (lo, hi, "log"), (1e-4, 1, "log"), "number of dimensions D", "distance from the solved period", xfmt=lambda v: f"{v:g}", yfmt=fmt)
    svg.line(X2(lo), Y2(0.01), X2(hi), Y2(0.01), G.INK_SOFT, 1)
    for k, Dv, mv in zip(R.kk, R.D, miss):
        if k in color and lo <= Dv <= hi:
            svg.add(f'<circle cx="{X2(Dv):.1f}" cy="{Y2(max(abs(mv), 1.2e-4)):.1f}" r="3.6" fill="{color[k]}" fill-opacity="0.8"/>')
    h = G.footnote(svg, ["period_every.py, forms period_every_forms.csv, coefficients period_every_coef.csv"], None, [], y2 + 310, P_URL)
    open(out, "w").write(svg.finish(h))
    print("wrote", out, f"worst miss {worst:.5f}% over {len(R.k)} rows (bar {S['bar']}%)")
    return 1 if worst > S["bar"] else 0


if __name__ == "__main__":
    sys.exit(main())
