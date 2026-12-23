#!/usr/bin/env python3
"""The two echoing solutions: the field at the centre over several echoes at D 1291, and Delta(D) of both.

p(tau, x) ~ p1(tau) x near x = 0; p1 is the first M entries of a stored state (plot_echo.py), here times sqrt(D - 2), the
scale in which its first harmonic tends to the inner problem's amplitude A as D grows. Each curve is the state's own
Fourier series, with its largest value put at tau = 0.

    python3 plot_two_solutions.py RAW/I1326-win2 [-o data/two_solutions.svg]

The second solution's Delta(D) comes from data/second_solution.csv (second_solution_csv.py). It also writes
data/two_solutions.csv, the table it prints.
"""
import argparse
import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import GRID, INK, SERIES, SURFACE, Svg, axes, callout, caption, footnote, host_specs, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
STATES = [("known", "known_D1291/rls13/release_ls_h13_D1291.0000.npz"),
          ("second", "second_D1291/tail/release_ls_h15_D1291.0000.npz")]
# the selection rule's forecasts for the second solution, made before its first solve at each D
FORECAST_8000 = (1.4978, 1.49814, 1.4983)
FORECAST_LIMIT = 1.49603
KMAX = 13


def state(path):
    d = np.load(path)
    meta = json.loads(str(d["meta"]))
    M, D = int(meta["M"]), float(meta["D"])
    z = d["zh"] + d["zl"]
    p1 = z[:M] * math.sqrt(D - 2)
    return D, M, float(z[-1]), np.fft.rfft(np.r_[p1, -p1]) / M


def field(c, theta):
    k = np.arange(1, KMAX + 1, 2)
    return np.real(np.exp(1j * np.outer(theta, k)) @ c[k])


def path(xm, ym, xs, ys):
    return "M" + " L".join(f"{xm(x):.1f},{ym(y):.1f}" for x, y in zip(xs, ys))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("-o", default=os.path.join(HERE, "data", "two_solutions.svg"))
    a = ap.parse_args()
    rows = []
    for name, f in STATES:
        D, M, delta, c = state(os.path.join(a.raw, f))
        th = np.linspace(0, 2 * np.pi, 20001)
        v = field(c, th)
        rows.append(dict(name=name, D=D, M=M, Delta=delta, c=c, th0=th[int(np.argmax(v))], peak=float(v.max()), state=f))
    with open(os.path.join(HERE, "data", "delta_all.csv"), newline="") as f:
        known = sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f) if float(r["D"]) >= 240)
    with open(os.path.join(HERE, "data", "second_solution.csv"), newline="") as f:
        last_stage = {float(r["D"]): float(r["Delta"]) for r in csv.DictReader(f) if r["solution"] == "second"}
    second = sorted(last_stage.items())

    svg = Svg(900)
    X, W = 70, 780
    label = {"known": f"known solution, Δ = {rows[0]['Delta']:.4f}", "second": f"second solution, Δ = {rows[1]['Delta']:.4f}"}
    svg.text(16, 24, "Two echoing solutions of the same equations", size=14, weight="bold")
    y = caption(svg, 16, 52, "a. D = 1,291: the field at the centre repeats after Δ, and the second solution is stronger and repeats sooner",
                "Both start at a peak. After three echoes the second solution is ahead by 0.43 in τ, a logarithmic clock for the time left before the collapse.")
    TMAX, H = 5.3, 270
    xm, ym = axes(svg, X, y, W, H, (0, TMAX), (-4, 4), "logarithmic time τ", "centre field, p₁ √(D − 2)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(xm(0), ym(0), xm(TMAX), ym(0), GRID, width=2)
    t = np.linspace(0, TMAX, 1200)
    for r, color in zip(rows, SERIES):
        v = field(r["c"], r["th0"] + 2 * np.pi * t / r["Delta"])
        svg.add(f'<path d="{path(xm, ym, t, v)}" fill="none" stroke="{color}" stroke-width="2.4"><title>{label[r["name"]]}</title></path>')
    for lx, name, color in ((X + 400, "known", SERIES[0]), (X + 590, "second", SERIES[1])):
        svg.add(f'<circle cx="{lx}" cy="{y - 12}" r="4.5" fill="{color}"/>')
        svg.text(lx + 10, y - 8, label[name], size=11, fill=INK)
    k3, s3 = 3 * rows[0]["Delta"], 3 * rows[1]["Delta"]
    callout(svg, xm(s3), ym(rows[1]["peak"]), f"third echo, τ = {s3:.2f}", dx=-34, dy=14)
    callout(svg, xm(k3), ym(rows[0]["peak"]), f"{k3:.2f}", dx=22, dy=-24)

    y2 = y + H + 78
    y3 = caption(svg, 16, y2, f"b. The echo period against D: the second branch, solved at {len(second)} dimensions from {second[0][0]:,g} to {second[-1][0]:,g}",
                 "The hollow marker and the dashed line are the selection rule's forecasts for the second solution, not solutions of the full equations.")
    H2 = 250
    xm, ym = axes(svg, X, y3, W, H2, (200, 130000, "log"), (1.46, 1.72), "dimension D (log scale)", "echo period Δ",
                  xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:.2f}")
    svg.add(f'<path d="{path(xm, ym, *zip(*known))}" fill="none" stroke="{SERIES[0]}" stroke-width="2"/>')
    last = 0
    for D, dl in known:
        if D > 1.12 * last:
            marker(svg, "circle", xm(D), ym(dl), SERIES[0], f"known: D {D:g}, Δ {dl:.6f}")
            last = D
    svg.add(f'<line x1="{xm(1291):.1f}" y1="{ym(FORECAST_LIMIT):.1f}" x2="{xm(130000):.1f}" y2="{ym(FORECAST_LIMIT):.1f}" stroke="{SERIES[1]}" stroke-width="1.6" '
            f'stroke-dasharray="7 5"><title>forecast limit {FORECAST_LIMIT}</title></line>')
    lo, mid, hi = FORECAST_8000
    svg.add(f'<circle cx="{xm(8000):.1f}" cy="{ym(mid):.1f}" r="5.5" fill="{SURFACE}" stroke="{SERIES[1]}" stroke-width="2.2"><title>forecast at D 8000: {lo} to {hi}</title></circle>')
    svg.add(f'<path d="{path(xm, ym, *zip(*second))}" fill="none" stroke="{SERIES[1]}" stroke-width="2"/>')
    for D, dl in second:
        marker(svg, "diamond", xm(D), ym(dl), SERIES[1], f"second: D {D:g}, Δ {dl:.9f}")
    svg.text(xm(8000), ym(mid) - 14, "forecast at D 8,000: 1.498", size=11, anchor="middle")
    svg.text(xm(125000), ym(FORECAST_LIMIT) + 18, "forecast limit, 1.496", size=11, anchor="end")
    callout(svg, xm(1291), ym(rows[1]["Delta"]), "found first: 1.5091", dx=26, dy=-26)
    callout(svg, xm(second[0][0]), ym(second[0][1]), f"D {second[0][0]:g}: {second[0][1]:.4f}", dx=30, dy=-22)
    svg.text(xm(125000), ym(known[-1][1]) - 12, "known solution, limit 1.6439", size=11, anchor="end")
    height = footnote(svg, ["states: I1326-win2 (known, harmonics to 13; second, to 15)", "known Δ(D): hp/data/delta_all.csv; second: hp/data/second_solution.csv"], host_specs(), [], y3 + H2 + 46, REPO)
    open(a.o, "w").write(svg.finish(height))

    cols = ["solution", "D", "M", "Delta", "peak"] + [f"h{k}" for k in range(1, KMAX + 1, 2)] + ["state"]
    with open(os.path.join(HERE, "data", "two_solutions.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r["name"], f"{r['D']:g}", r["M"], repr(r["Delta"]), f"{r['peak']:.6f}"] + [f"{abs(r['c'][k]):.6e}" for k in range(1, KMAX + 1, 2)] + [r["state"]])
    print("| solution | Δ | peak | first harmonic | third | fifth |\n|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['name']} | {r['Delta']:.9f} | {r['peak']:.4f} | " + " | ".join(f"{abs(r['c'][k]):.4f}" for k in (1, 3, 5)) + " |")
    print(f"three echoes: {k3:.4f} and {s3:.4f}, apart by {k3 - s3:.4f}")


if __name__ == "__main__":
    main()
