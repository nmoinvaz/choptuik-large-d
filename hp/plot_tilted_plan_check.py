#!/usr/bin/env python3
"""The tilted table's states on their stored plan and on a fresh plan (data/tilted_plan_check.csv): max|F| of each
state with the steps it was solved on, and with steps planned afresh at the state (tol 1e-32, hmax 0.05), both on the
outward layout. A state solves its stored plan by construction; its |F| on a fresh plan is the stored plan's error. The
half-node states inherit the steps of segment [0.0025, 0.005] from an older state, and that error grows as D falls.
The table comes from hp/i1274/rii.py --check_only (branch feat/tilt-inward, 8259d1c46) on every row's state; script and
logs in the raw-data folder I1274-mac/planscan/. Prints the table.
    cd hp && python3 plot_tilted_plan_check.py [-o tilted_plan_check.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def decade(v):
    """1e-N at every fifth decade, nothing at the other ticks"""
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 and round(e) % 5 == 0 else ""


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "tilted_plan_check.svg")
    rows = list(csv.DictReader(open(os.path.join(HERE, "data", "tilted_plan_check.csv"))))
    for r in rows:
        r["D"], r["Fs"], r["Ff"] = float(r["D"]), float(r["F_stored_plan"]), float(r["F_fresh_plan"])
    W, X, Y, PW, PH = 860, 86, 70, 620, 320
    svg = Svg(W)
    y0 = caption(svg, 16, 22, "The half-node states' inherited steps: their error grows as D falls",
                 "max|F| of each tilted-table state on the steps it was solved on (gray) and on steps planned afresh "
                 "(colored)")
    xm, ym = axes(svg, X, y0 + 10, PW, PH, (3.010, 3.045), (1e-30, 1e-5, "log"), "dimension D",
                  "max|F| of the stored state (smaller is better)", xfmt=lambda v: f"{v:.3f}",
                  yfmt=decade)
    kinds = [("half-node M 320", lambda r: r["chart"] == "half-node" and r["M"] == "320"),
             ("half-node M 384", lambda r: r["chart"] == "half-node" and r["M"] == "384"),
             ("other charts", lambda r: r["chart"] != "half-node")]
    gray = SERIES[-1]
    for r in rows:
        marker(svg, "circle", xm(r["D"]), ym(max(r["Fs"], 1e-30)), gray,
               f"D {r['D']:g} M {r['M']} {r['chart']}: stored plan {r['Fs']:.2e}")
    for i, (lab, sel) in enumerate(kinds):
        for r in rows:
            if sel(r):
                marker(svg, SHAPES[i], xm(r["D"]), ym(r["Ff"]), SERIES[i],
                       f"D {r['D']:g} M {r['M']} {r['chart']}: fresh plan {r['Ff']:.2e} (stored {r['Fs']:.2e})")
    def moved(r):
        """the change of Delta on re-solving on the fresh plan, where measured"""
        c = r["Delta_change_fresh_plan"]
        return f"; re-solved, Δ moves {float(c):+.2e}" if c else ""

    d11 = next(r for r in rows if r["D"] == 3.011)
    callout(svg, xm(d11["D"]), ym(d11["Ff"]), f"D 3.011: {d11['Ff']:.1e}{moved(d11)}", dx=230, dy=235)
    p5y = next(r for r in rows if r["D"] == 3.03 and r["chart"] == "pilot")
    callout(svg, xm(p5y["D"]), ym(p5y["Ff"]), f"D 3.03, pilot: {p5y['Ff']:.1e}{moved(p5y)}", dx=40, dy=190)
    legend(svg, X + PW, y0 + 2, [(lab, SERIES[i]) for i, (lab, _) in enumerate(kinds)] + [("stored plan", gray)])
    better_hint(svg, X, y0 + 10, PW, PH, where="right", label="smaller", reverse=True)
    srcs = ["hp/data/tilted_plan_check.csv", "hp/i1274/rii.py --check_only (feat/tilt-inward 8259d1c46)",
            "changes of Δ: Newton steps on the fresh plan (#1274)"]
    height = footnote(svg, srcs, host_specs(), [], y0 + 10 + PH + 50, REPO)
    open(out, "w").write(svg.finish(height))
    print("wrote", out)
    print("| D | M | chart | max\\|F\\|, stored plan | max\\|F\\|, fresh plan | change of Δ on re-solving |")
    print("|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['D']:g} | {r['M']} | {r['chart']} | {r['Fs']:.3e} | {r['Ff']:.3e} | {r['Delta_change_fresh_plan']} |")


if __name__ == "__main__":
    main()
