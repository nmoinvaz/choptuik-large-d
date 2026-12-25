#!/usr/bin/env python3
"""How close an ingoing ray comes to closing, against D (ingoing_ray.csv, written by hp/ingoing_ray.py table), and each
solution's extrapolation to D = 3. Draws ingoing_ray.svg and prints the tables.

    cd hp/data && python3 plot_ingoing_ray.py [--csv=ingoing_ray.csv] [-o=ingoing_ray.svg] [--mutate=low|line]

kappa = 1 - (D - 3) <a_h^2 - 1> is read at the horizon, where the least drop sits in every state: drop = pi kappa/omega,
and a ray closes there when kappa = 0. Each extrapolation is a least-squares polynomial through a solution's five lowest
D, with all five and with each one left out. A form is tried first on the first solution with D < 7 hidden, on D 7, 7.5,
8, 10 and 30: it is used only if every one of its fits stays within BAR of the measured kappa at D 3.2 to 4. BAR was
chosen after the first numbers were seen.

Exit 1 if a used form misses that bar, or if the straight line in 1/(D - 2) passes it. Controls, both exit 1:
--mutate=low lowers the first solution's hidden kappa by 0.3, --mutate=line counts the line in 1/(D - 2) as used.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "solver", "proof"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402
import la  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
HIDDEN = (7.0, 7.5, 8.0, 10.0, 30.068824)       # the first solution's points for the test of a form
TRUTH = (3.2, 3.5, 4.0)                         # where it is then compared
BAR = 0.2
FORMS = {                                       # name -> (variable, degree)
    "linear in D": (lambda D: D, 1),
    "quadratic in D": (lambda D: D, 2),
    "linear in ln(D-2)": (lambda D: math.log(D - 2), 1),
    "quadratic in ln(D-2)": (lambda D: math.log(D - 2), 2),
    "linear in 1/(D-2)": (lambda D: 1 / (D - 2), 1),
}
USED = [f for f in FORMS if "1/(D-2)" not in f]
NAMES = dict(first=("first solution", SERIES[0]), second=("second solution", SERIES[1]))
kw = dict((a.lstrip("-").split("=", 1) + [""])[:2] for a in sys.argv[1:])


def read(path):
    """solution -> {D: row} at the highest M, and the largest change between M at one D"""
    best, spread = {}, {}
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        at = best.setdefault(r["solution"], {})
        D = float(r["D"])
        if D in at:
            for key in ("drop", "drop09", "kappa", "ratio"):
                spread[key] = max(spread.get(key, 0.0), abs(float(r[key]) - float(at[D][key])))
        if D not in at or int(r["M"]) > int(at[D]["M"]):
            at[D] = r
    return best, spread, rows


def fit(form, pts):
    var, deg = FORMS[form]
    c = la.polyfit([var(D) for D, _ in pts], [v for _, v in pts], deg)
    return lambda D: float(sum(a * var(D) ** (deg - i) for i, a in enumerate(c)))


def fits(form, pts):
    """the fit through all of pts and through pts with each one left out"""
    return [fit(form, pts)] + [fit(form, pts[:i] + pts[i + 1:]) for i in range(len(pts))]


def zero(f, lo=3.0, hi=7.0):
    """the largest D in [lo, hi] at which f changes sign, or None"""
    n = 4000
    for i in range(n, 0, -1):
        a, b = lo + (hi - lo) * (i - 1) / n, lo + (hi - lo) * i / n
        if (f(a) <= 0) != (f(b) <= 0):
            return b
    return None


def test(kappa):
    """form -> its worst miss of the first solution's measured kappa at TRUTH, fitting HIDDEN only"""
    pts = [(D, kappa[D]) for D in HIDDEN]
    shift = -0.3 if kw.get("mutate") == "low" else 0.0
    return {form: max(abs(f(D) - (kappa[D] + shift)) for f in fits(form, pts) for D in TRUTH) for form in FORMS}


def draw(out, best, ext):
    W, X, PW, PH = 860, 96, 640, 250
    svg = Svg(W)
    y = caption(svg, 16, 22, "No solution heads for a closed ingoing ray above D = 3",
                "least drop of ln(x/(1 − x)) over one period (a ray closes at 0), and κ = 2 drop/Δ; dashed: extrapolations")
    xr = (1, 100, "log")
    for i, (key, label, top) in enumerate((("drop", "least drop per period", 1.6), ("kappa", "κ at the horizon", 1.0))):
        y0 = y + 14 + i * (PH + 62)
        bottom = -0.5 if key == "kappa" else 0.0
        xm, ym = axes(svg, X, y0, PW, PH, xr, (bottom, top), "dimension D (spaced as ln(D − 2))",
                      label, xfmt=lambda v: f"{v + 2:g}", yfmt=lambda v: f"{v:g}")

        def path(f, lo, hi, color, width=1, dash="5 4"):
            pts = [(lo - 2) * ((hi - 2) / (lo - 2)) ** (j / 80) + 2 for j in range(81)]
            d = " L".join(f"{xm(D - 2):.1f},{ym(f(D)):.1f}" for D in pts if bottom <= f(D) <= top)
            if d:
                svg.add(f'<path d="M{d}" fill="none" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>')

        svg.line(X, ym(0), X + PW, ym(0), INK, 1.5)
        svg.text(X + PW - 4, ym(0) - 5, "a ray closes here", size=11, fill=INK_SOFT, anchor="end")
        for sol, (name, color) in NAMES.items():
            for form in USED:
                path(ext[sol][key][form][0], 3.0, sorted(best[sol])[4], color)
            for D, r in sorted(best[sol].items()):
                marker(svg, "circle", xm(D - 2), ym(float(r[key])), color, f"{name}, D {D:g}: {key} {float(r[key]):.6f}")
        if key == "kappa":
            gray = SERIES[-1]
            for sol in NAMES:
                path(ext[sol][key]["linear in 1/(D-2)"][0], 3.0, sorted(best[sol])[4], gray, 1.5, "2 3")
            lo = min(best["first"])
            line = ext["hidden"]
            path(line, lo, 7.0, gray, 1.5, "2 3")
            callout(svg, xm(3.2 - 2), ym(line(3.2)), "line in 1/(D − 2) from D ≥ 7: the first solution is at 0.65", dx=40, dy=16)
        else:
            lows = min(best["second"])
            callout(svg, xm(lows - 2), ym(float(best["second"][lows][key])), f"D {lows:g}: {float(best['second'][lows][key]):.3f}",
                    dx=16, dy=-30)
    legend(svg, X + PW, y + 4, [(NAMES[s][0], NAMES[s][1]) for s in NAMES] + [("line in 1/(D − 2), fails the test", SERIES[-1])])
    height = footnote(svg, ["hp/data/ingoing_ray.csv (hp/ingoing_ray.py table)"], f"states read in float64 on {host_specs()}",
                      [], y + 14 + 2 * (PH + 62) - 20, REPO)
    with open(out, "w") as fh:
        fh.write(svg.finish(height))
    print("wrote", out)


def main():
    best, spread, rows = read(kw.get("csv") or os.path.join(HERE, "ingoing_ray.csv"))
    print("| solution | D | M | kappa | least drop | ± nodes | drop, x0 ≤ 0.9 | ± nodes | max P1/x0 | (1−P1)/(1−x0) at x0 → 1 |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['solution']} | {float(r['D']):g} | {r['M']} | {float(r['kappa']):.6f} | {float(r['drop']):.6f} | {r['drop_err']} "
              f"| {float(r['drop09']):.6f} | {r['drop09_err']} | {float(r['ratio']):.6f} | {float(r['slope_h']):.6f} |")
    print("largest change between two M at one D:", {k: f"{v:.1e}" for k, v in spread.items()})
    low = {s: min(float(r["drop"]) for r in best[s].values()) for s in NAMES}
    print("least drop of each solution:", {s: f"{v:.6f}" for s, v in low.items()})

    kappa = {D: float(r["kappa"]) for D, r in best["first"].items()}
    missing = [D for D in HIDDEN + TRUTH if D not in kappa]
    if missing:
        sys.exit(f"FAIL: the first solution has no row at D {missing}")
    miss = test(kappa)
    used = USED + (["linear in 1/(D-2)"] if kw.get("mutate") == "line" else [])
    print(f"\n| form | worst miss of the first solution's kappa at D {TRUTH}, fit on D ≥ 7 | used |\n|---|---|---|")
    for form in FORMS:
        print(f"| {form} | {miss[form]:.3f} | {'yes' if form in used else 'no'} |")
    bad = [f for f in used if not miss[f] <= BAR] + [f for f in FORMS if f not in used and miss[f] <= BAR]

    ext = dict(first={}, second={}, hidden=fit("linear in 1/(D-2)", [(D, kappa[D]) for D in HIDDEN]))
    print("\n| solution | quantity | form | at D 3 (all five) | at D 3, one left out | lowest from D 3 to the data | zero between D 3 and the data |")
    print("|---|---|---|---|---|---|---|")
    for sol in NAMES:
        five = sorted(best[sol])[:5]
        print(f"the five lowest D of the {sol} solution: {five}")
        for key in ("kappa", "drop"):
            pts = [(D, float(best[sol][D][key])) for D in five]
            ext[sol][key] = {form: fits(form, pts) for form in FORMS}
            for form in FORMS:
                fs = ext[sol][key][form]
                at = [f(3.0) for f in fs]
                least = min(f(3 + (five[0] - 3) * i / 200) for f in fs for i in range(201))
                z = [zero(f, 3.0, five[0]) for f in fs]
                z = [v for v in z if v is not None]
                print(f"| {sol} | {key} | {form} | {at[0]:.3f} | {min(at[1:]):.3f} to {max(at[1:]):.3f} | {least:.3f} "
                      f"| {f'{min(z):.2f} to {max(z):.2f}' if z else 'none'} |")
    draw(kw.get("o") or os.path.join(HERE, "ingoing_ray.svg"), best, ext)
    print("FAIL" if bad else "PASS", f"forms on the wrong side of the bar {BAR}: {bad}" if bad else "")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
