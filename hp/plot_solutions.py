#!/usr/bin/env python3
"""The echoing solutions found so far: Delta(D) of each, and their places at D = infinity.

    python3 plot_solutions.py WALK.csv THIRD.csv [-o data/solutions.svg]

WALK.csv is second_walk_table.py's table (the second solution below D 36), THIRD.csv the third solution's solves. The rest
is read from data/ and solver/inner_stokes/data/. The fifth place is an extrapolation, not a solve: each step from one
solution to the next changes by the ratio of the last two changes.
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, SURFACE, Svg, axes, callout, caption, footnote, host_specs, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
ZEROS = os.path.join(HERE, "..", "solver", "inner_stokes", "data")
NAMES = ["known", "second", "third", "fourth"]


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def data(name):
    return rows(os.path.join(HERE, "data", name))


def path(xm, ym, pts):
    return "M" + " L".join(f"{xm(x):.1f},{ym(y):.1f}" for x, y in pts)


def interp(pts, D):
    """the cubic in log D through the four nearest points"""
    near = sorted(pts, key=lambda p: abs(math.log(p[0] / D)))[:4]
    t = math.log(D)
    return sum(v * math.prod((t - math.log(b)) / (math.log(a / b)) for b, _ in near if b != a) for a, v in near)


def crossing(p, q):
    lo, hi = 20.0, 200.0
    f = lambda D: interp(p, D) - interp(q, D)  # noqa: E731
    assert f(lo) * f(hi) < 0
    while hi - lo > 1e-6:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(lo) * f(mid) > 0 else (lo, mid)
    return lo


def next_step(v):
    s = [b - a for a, b in zip(v, v[1:])]
    d = [b - a for a, b in zip(s, s[1:])]
    return v[-1] + s[-1] + d[-1] * d[-1] / d[-2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("walk")
    ap.add_argument("third")
    ap.add_argument("-o", default=os.path.join(HERE, "data", "solutions.svg"))
    a = ap.parse_args()

    known = {float(r["D"]): float(r["Delta"]) for r in data("stretched_walk.csv")}
    known.update({float(r["D"]): float(r["Delta"]) for r in data("delta_all.csv")})
    known = sorted(known.items())
    walk = rows(a.walk)
    coarse = sorted((float(r["D"]), float(r["Delta"])) for r in walk if r["resolved"] == "no")
    second = {float(r["D"]): float(r["Delta"]) for r in walk}
    second.update({float(r["D"]): float(r["Delta"]) for r in data("second_solution_low.csv")})
    second.update({float(r["D"]): float(r["Delta"]) for r in data("second_solution.csv") if r["solution"] == "second"})
    second = sorted(second.items())
    third = sorted({float(r["D"]): float(r["Delta"]) for r in rows(a.third) if r["solution"] == "third"}.items())

    lim = {r["solution"]: r for r in data("second_solution_limit.csv") if r["kind"] == "limit"}
    z = {r["zero"]: r for r in rows(os.path.join(ZEROS, "third_zero_zeros.csv"))}
    m7 = {r["zero"]: float(r["A"]) for r in rows(os.path.join(ZEROS, "second_zero_by_M.csv")) if r["M"] == "7" and "Newton" in r["method"]}
    limit = [float(lim[n]["Delta"]) for n in NAMES[:2]] + [float(z[k]["delta_star"]) for k in ("Z1", "Z2")]
    A = [m7["known"], m7["second"], float(z["Z1"]["A"]), float(z["Z2"]["A"])]
    A5 = math.sqrt(next_step([v * v for v in A]))
    d5 = limit[0] / next_step([limit[0] / v for v in limit])
    X0 = crossing(known, second)

    svg = Svg(900)
    X, W, H = 70, 780, 330
    svg.text(16, 24, "Echoing solutions of the same equations", size=14, weight="bold")
    y = caption(svg, 16, 52, "a. The echo period at every dimension solved so far",
                "Filled markers are full solves. Hollow ones are the second solution below D 12, where 32 time samples are too few: finer runs are under way.")
    xm, ym = axes(svg, X, y, W, H, (2.8, 1e5, "log"), (1.2, 4.4), "dimension D (log scale)", "echo period Δ",
                  xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<path d="{path(xm, ym, known)}" fill="none" stroke="{SERIES[0]}" stroke-width="2.6"><title>known solution</title></path>')
    for pts, color, d in ((second, SERIES[1], limit[1]), (third, SERIES[2], limit[2])):
        svg.add(f'<path d="{path(xm, ym, pts)}" fill="none" stroke="{color}" stroke-width="2"/>')
        svg.add(f'<path d="{path(xm, ym, [pts[-1], (30000, d), (1e5, d)])}" fill="none" stroke="{color}" stroke-width="1.6" stroke-dasharray="6 5"><title>limit {d:.4f}</title></path>')
    svg.add(f'<path d="{path(xm, ym, [(20000, limit[3]), (1e5, limit[3])])}" fill="none" stroke="{SERIES[3]}" stroke-width="1.6" stroke-dasharray="6 5"><title>limit {limit[3]:.4f}</title></path>')
    hollow, last = {D for D, _ in coarse}, 0
    for D, dl in second:
        if D < 1.07 * last:
            continue
        last = D
        if D in hollow:
            svg.add(f'<circle cx="{xm(D):.1f}" cy="{ym(dl):.1f}" r="4.5" fill="{SURFACE}" stroke="{SERIES[1]}" stroke-width="2"><title>second, coarse: D {D:g}, Δ {dl:.4f}</title></circle>')
        else:
            marker(svg, "diamond", xm(D), ym(dl), SERIES[1], f"second: D {D:g}, Δ {dl:.6f}")
    for D, dl in third:
        marker(svg, "square", xm(D), ym(dl), SERIES[2], f"third: D {D:g}, Δ {dl:.6f}")
    svg.text(xm(3.75), ym(3.6), "known", size=12, anchor="middle", weight="bold")
    svg.text(xm(9.4), ym(3.55), "second", size=12, weight="bold")
    svg.text(xm(560), ym(1.27), "third", size=12, anchor="middle", weight="bold")
    svg.text(xm(17000), ym(limit[3]) + 4, "fourth, at D = ∞ only", size=11, anchor="end")
    callout(svg, xm(X0), ym(interp(known, X0)), f"equal periods at D {X0:.1f}, different strengths", dx=26, dy=-46)
    callout(svg, xm(known[0][0]), ym(known[0][1]), f"lowest D: {known[0][0]:.5f}", dx=26, dy=34)

    y2 = y + H + 78
    y3 = caption(svg, 16, y2, "b. At D = ∞: the four places where the selection rule holds, with seven harmonics",
                 "Each solution is stronger at the centre and echoes sooner than the one before. The hollow marker extrapolates the pattern, and a search for it is running.")
    H2 = 230
    xm, ym = axes(svg, X, y3, W, H2, (2.4, 5.8), (1.15, 1.7), "strength at the centre, A", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
    svg.add(f'<path d="{path(xm, ym, list(zip(A + [A5], limit + [d5])))}" fill="none" stroke="{INK}" stroke-width="1" stroke-dasharray="3 4" opacity="0.5"/>')
    for n, av, dv, shape, color in zip(NAMES, A, limit, ("circle", "diamond", "square", "triangle"), SERIES):
        marker(svg, shape, xm(av), ym(dv), color, f"{n}: A {av:.4f}, Δ {dv:.4f}")
        svg.text(xm(av) + 12, ym(dv) - 8, f"{n}, Δ = {dv:.4f}", size=11.5)
    svg.add(f'<circle cx="{xm(A5):.1f}" cy="{ym(d5):.1f}" r="5" fill="{SURFACE}" stroke="{INK}" stroke-width="2"><title>fifth, extrapolated: A {A5:.3f}, Δ {d5:.3f}</title></circle>')
    svg.text(xm(A5) + 4, ym(d5) - 12, "a fifth?", size=11.5, anchor="middle")
    height = footnote(svg, ["known: hp/data/delta_all.csv, stretched_walk.csv; second: second_solution*.csv and the walk's table", "third and fourth: seven-harmonic zeros, third_zero_zeros.csv"], host_specs(), [], y3 + H2 + 46, REPO)
    open(a.o, "w").write(svg.finish(height))

    print("| solution | A | Δ at D = ∞ | solved from | to |\n|---|---|---|---|---|")
    for n, av, dv, p in zip(NAMES, A, limit, (known, second, third, None)):
        print(f"| {n} | {av:.4f} | {dv:.4f} | " + (f"{p[0][0]:g} | {p[-1][0]:g} |" if p else "– | – |"))
    print(f"| fifth, extrapolated | {A5:.3f} | {d5:.3f} | – | – |\nequal periods at D {X0:.2f}, Δ {interp(known, X0):.4f}")


if __name__ == "__main__":
    main()
