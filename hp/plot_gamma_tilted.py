#!/usr/bin/env python3
"""gamma = 1/lambda of the growing mode on the tilted states (data/gamma_tilted_lowD.csv), against D, and how well each
reading is resolved: its change from the next lower M, a second run's difference (dense against block storage) and the
estimated tail of its iteration, each relative to gamma. The tau-mapped grid's best reading (data/gamma_tau_lowD.csv)
is drawn in gray at its D. Prints the table.
    cd hp && python3 plot_gamma_tilted.py [-o gamma_tilted.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
MACHINES = "readings by hp/i1274/rii.py on an M5 Pro Mac mini (mm5), an M3 MacBook Air (macm3) and an i7-7700 (dh170)"


def decade(v):
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 and round(e) % 2 == 0 else ""


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "gamma_tilted.svg")
    rows = list(csv.DictReader(open(os.path.join(HERE, "data", "gamma_tilted_lowD.csv"))))
    for r in rows:
        r["d"], r["g"], r["lam_f"] = float(r["D"]), float(r["gamma"]), float(r["lam"])
    tau = [r for r in csv.DictReader(open(os.path.join(HERE, "data", "gamma_tau_lowD.csv"))) if r["best"] == "1"]
    Ms = sorted({r["M"] for r in rows}, key=int)
    gray = SERIES[-1]
    W, X, PW, PH = 860, 96, 600, 230
    svg = Svg(W)
    top, bottom = max(rows, key=lambda r: r["d"])["D"], min(rows, key=lambda r: r["d"])["D"]
    y0 = caption(svg, 16, 22, f"γ on the tilted states, D {top} down to {bottom} so far",
                 "γ = 1/λ of the growing mode (residual inverse iteration); below, how far each reading is resolved")
    xr = (3.010, 3.046)
    xm, ym = axes(svg, X, y0 + 10, PW, PH, xr, (0.125, 0.165), "dimension D", "γ", xfmt=lambda v: f"{v:.3f}",
                  yfmt=lambda v: f"{v:.3f}")
    for i, M in enumerate(Ms):
        for r in rows:
            if r["M"] == M:
                marker(svg, SHAPES[i], xm(r["d"]), ym(r["g"]), SERIES[i],
                       f"D {r['D']} M {M}: γ {r['gamma'][:22]}, residual {float(r['residual']):.1e}")
    for r in tau:
        marker(svg, "diamond", xm(float(r["D"])), ym(float(r["gamma"])), gray,
               f"D {r['D']} τ-mapped grid M′ {r['Mp']}: γ {r['gamma']}")
    legend(svg, X + PW, y0 + 2, [(f"M {M}", SERIES[i]) for i, M in enumerate(Ms)] + [("τ-mapped grid", gray)])
    low = min(rows, key=lambda r: r["d"])
    callout(svg, xm(low["d"]), ym(low["g"]), f"D {low['D']}, M {low['M']}: γ {low['gamma'][:12]}", dx=60, dy=-30)

    y1 = y0 + 10 + PH + 70
    xm2, ym2 = axes(svg, X, y1, PW, PH, xr, (1e-20, 1e-8, "log"), "dimension D",
                    "relative size (smaller is better)", xfmt=lambda v: f"{v:.3f}", yfmt=decade)
    kinds = [("change from the next lower M", lambda r: abs(float(r["gamma_change_from_lower_M"])) / r["g"]
              if r["gamma_change_from_lower_M"] else None),
             ("second run, dense vs block", lambda r: abs(float(r["check_dlam"])) / r["lam_f"] if r["check_dlam"] else None),
             ("iteration tail, estimated", lambda r: max(float(r["tail_est"]), 1e-30) / r["lam_f"] if r["tail_est"] else None)]
    for i, (lab, f) in enumerate(kinds):
        for r in rows:
            v = f(r)
            if v is not None:
                marker(svg, SHAPES[i], xm2(r["d"]), ym2(min(max(v, 1e-20), 1e-8)), SERIES[i],
                       f"D {r['D']} M {r['M']}: {lab} {v:.2e}")
    legend(svg, X + PW, y1 - 8, [(lab, SERIES[i]) for i, (lab, _) in enumerate(kinds)])
    top = max((r for r in rows if r["gamma_change_from_lower_M"]), key=lambda r: kinds[0][1](r))
    callout(svg, xm2(top["d"]), ym2(kinds[0][1](top)), f"M 320 → 384 at D {top['D']}: {kinds[0][1](top):.1e}",
            dx=-260, dy=30)
    better_hint(svg, X, y1, PW, PH, where="right", label="smaller", reverse=True)
    warn = [f"D {r['D']} M {r['M']}: mode residual {float(r['residual']):.1e}, above the 1e-15 bar"
            for r in rows if r["residual_ok"] != "1"]
    srcs = ["hp/data/gamma_tilted_lowD.csv (hp/export_gamma_tilted.py)", "hp/data/gamma_tau_lowD.csv (gray)",
            "tails below 1e-20 are drawn at 1e-20"]
    height = footnote(svg, srcs, MACHINES, warn, y1 + PH + 50, REPO)
    open(out, "w").write(svg.finish(height))
    print("wrote", out)
    print("| D | M | γ | residual | change from lower M (rel.) | second run (rel.) | tail (rel.) |")
    print("|---|---|---|---|---|---|---|")
    for r in rows:
        cells = [f(r) for _, f in kinds]
        print(f"| {r['D']} | {r['M']} | {r['gamma'][:22]} | {float(r['residual']):.1e} | "
              + " | ".join("-" if c is None else f"{c:.2e}" for c in cells) + " |")


if __name__ == "__main__":
    main()
