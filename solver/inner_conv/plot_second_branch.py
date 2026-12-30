#!/usr/bin/env python3
"""plot_second_branch.py [--check] [--mutate=drop]: data/second_branch.svg from the tables second_branch.py writes.
Top: omega against e = 1/(D - 2), solution 1's two branches from the finite-e solver (second_branch_branch2.csv), the fractions' second sheet beside them (second_branch_sheets.csv), and the first sheets of solutions 2-4.
Middle: the field's size and the size of its high-power tail along both branches. Bottom: the pole strength |r_k| at e_k = -1/(2k+1), from the omega scans and from the series' coefficients.
--check compares the stored picture with a new one, exit 1 when they differ (--mutate=drop leaves the first branch-2 row out). Standard library only; no extended precision."""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G
W, REPO = 960, "https://github.com/nmoinvaz/choptuik-large-d"
BAND = 0.3


def table(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def path(pts, X, Y, color, dash=None, width=2.0):
    d = " ".join(("M" if i == 0 else "L") + f"{X(x):.1f},{Y(y):.1f}" for i, (x, y) in enumerate(pts))
    return f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "") + "/>"


def draw(drop=False):
    br = table("second_branch_branch2.csv"); sh = table("second_branch_sheets.csv"); po = table("second_branch_poles.csv"); sp = table("second_branch_series_poles.csv")
    if drop: br = [r for r in br if r["rows_from_fold"] != "1"]
    b1 = [(float(r["e"]), float(r["omega"])) for r in br if r["branch"] == "1"]; b2 = [(float(r["e"]), float(r["omega"])) for r in br if r["branch"] == "2"]
    fold = b1[-1]; last = b2[-1]; n = len(br)
    s = G.Svg(W); y0 = G.caption(s, 60, 34, "Solution 1 at negative e: the square-root point, the second branch, and the resonances",
                                 "e = 1/(D - 2). Both branches from the finite-e solver (13 harmonics, J 30). The dashed lines are the fractions of large_d_series.csv, on the second sheet beyond the solver's range.")
    X, Y = G.axes(s, 90, y0 + 14, 800, 300, (-0.062, 0), (0, 60), "e = 1/(D - 2)", "echo frequency omega = 2 pi / Delta", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    tip = lambda sol, sheet, r: f"solution {sol}, sheet {sheet}, e {float(r['e']):+.5f}: omega {r['omega_median']} ({r['omega_low']} to {r['omega_high']})"
    rows2 = [r for r in sh if r["solution"] == "1" and r["sheet"] == "2"]; ok = [r for r in rows2 if (float(r["omega_high"]) - float(r["omega_low"])) / abs(float(r["omega_median"])) <= BAND]
    lo = [(float(r["e"]), float(r["omega_low"])) for r in ok]; hi = [(float(r["e"]), float(r["omega_high"])) for r in ok]
    s.add('<polygon points="' + " ".join(f"{X(x):.1f},{Y(min(y, 60)):.1f}" for x, y in lo + hi[::-1]) + f'" fill="{G.SERIES[1]}" fill-opacity="0.18" stroke="none"/>')
    s.add(path([(float(r["e"]), float(r["omega_median"])) for r in ok], X, Y, G.SERIES[1], dash="5 4"))
    for k, c in ((2, G.SERIES[2]), (3, G.SERIES[3]), (4, G.SERIES[4])):
        pts = [(float(r["e"]), float(r["omega_median"])) for r in sh if r["solution"] == str(k)]; s.add(path(pts, X, Y, c, width=1.5)); G.marker(s, "circle", X(pts[0][0]), Y(pts[0][1]), c, f"solution {k}, e {pts[0][0]:+.4f}: omega {pts[0][1]:.4f}")
        s.text(X(pts[0][0]) + 8, Y(pts[0][1]) + 4, f"solution {k}", size=11, fill=c, weight="bold")
    s.add(path(b1, X, Y, G.SERIES[0])); s.add(path(b2, X, Y, G.SERIES[1]))
    G.marker(s, "circle", X(fold[0]), Y(fold[1]), G.SERIES[0], f"the square-root point, e {fold[0]:+.6f}: omega {fold[1]:.5f}"); G.marker(s, "square", X(last[0]), Y(last[1]), G.SERIES[1], f"last solved point of branch 2, e {last[0]:+.6f}: omega {last[1]:.4f}")
    G.callout(s, X(fold[0]), Y(fold[1]), "join, D = -16.3", dx=-12, dy=-44)
    G.callout(s, X(last[0]), Y(last[1]), "solver ends: J not converged", dx=-24, dy=-44)
    x0, y1 = X(-0.0395), Y(54)
    for i, (t, c) in enumerate((("solution 1, first branch (solver)", G.SERIES[0]), ("solution 1, second branch (solver)", G.SERIES[1]), ("second sheet of the fractions: median and range, shown while the range is below 30 %", G.SERIES[1]))):
        s.text(x0 + 14, y1 + 16 * i, t, size=11, fill=G.INK); s.add(f'<rect x="{x0 - 2:.1f}" y="{y1 + 16 * i - 9:.1f}" width="10" height="10" fill="{c}"/>')
    y2 = G.caption(s, 60, y0 + 374, "Size of the fields along both branches", "Largest coefficient of Y, and the tail in the highest powers of v. Hover a point for its value.")
    rows = [(float(r["e"]), math.log10(float(r["Ymax"])), math.log10(float(r["tail_j"])), r["branch"]) for r in br]; X, Y = G.axes(s, 90, y2 + 14, 800, 200, (-0.062, 0), (0, 36), "e = 1/(D - 2)", "size of the field", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "1" if v == 0 else f"1e{round(v)}")
    for col, idx, name in ((G.SERIES[0], 1, "Y, largest coefficient"), (G.SERIES[2], 2, "tail in the highest powers of v")):
        for b, dash in (("1", None), ("2", "5 4")): s.add(path([(r[0], r[idx]) for r in rows if r[3] == b], X, Y, col, dash=dash))
    s.text(X(-0.0585), Y(33), "Y, largest coefficient", size=11, fill=G.SERIES[0], weight="bold"); s.text(X(-0.0585), Y(4), "tail in the highest powers of v", size=11, fill=G.SERIES[2], weight="bold")
    s.text(X(-0.04), Y(30), "solid: first branch. dashed: second branch.", size=11, fill=G.INK)
    y3 = G.caption(s, 60, y2 + 270, "Strength of a pole of omega at e_k = -1/(2k + 1)", "Dots: median over the 9 fits per k of the omega scans, bars their range (estimator ranges). Squares: series fit, bars one least-squares sigma; a bar to the floor means sigma is at least |r|.")
    X, Y = G.axes(s, 90, y3 + 14, 800, 200, (8, 32), (-55, -5), "k, the power of u", "|r_k|, strength of the pole", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{round(v)}")
    by = {}
    for r in po: by.setdefault(int(r["k"]), []).append(abs(float(r["r"])))
    for k, v in sorted(by.items()):
        v = sorted(v); m = v[len(v) // 2]; G.marker(s, "circle", X(k), Y(math.log10(max(m, 1e-55))), G.SERIES[0], f"k {k}: median |r| {m:.2e} over {len(v)} fits, range {v[0]:.1e} to {v[-1]:.1e}"); s.line(X(k), Y(math.log10(max(v[0], 1e-55))), X(k), Y(math.log10(max(v[-1], 1e-55))), G.SERIES[0], 1.5)
    first = [r for r in sp if (r["lo"], r["hi"], r["p"]) == (sp[0]["lo"], sp[0]["hi"], sp[0]["p"])]
    for r in first:
        k, v, sg = int(r["k"]), abs(float(r["r_k"])), float(r["sigma"]); G.marker(s, "square", X(k), Y(math.log10(v)), G.SERIES[1], f"series fit, k {k}: r {float(r['r_k']):.2e} +- {sg:.1e} (one sigma)"); s.line(X(k), Y(math.log10(max(v - sg, 1e-55))), X(k), Y(math.log10(v + sg)), G.SERIES[1], 1.5)
    s.text(X(8.6), Y(-42), "omega scans", size=12, fill=G.SERIES[0], weight="bold"); s.text(X(8.6), Y(-47), "series coefficients (orders 30 to 70, 8 smooth terms)", size=12, fill=G.SERIES[1], weight="bold")
    h = G.footnote(s, ["second_branch.py tables: second_branch_branch2.csv, second_branch_sheets.csv, second_branch_poles.csv, second_branch_series_poles.csv"], "float64, 13 to 25 harmonics", ["the second branch is not resolved in J above omega 20"], y3 + 270, REPO)
    return s.finish(h), n


if __name__ == "__main__":
    out = os.path.join(DATA, "second_branch.svg"); text, n = draw("--mutate=drop" in sys.argv)
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        ok = open(out).read() == text; print(("PASS" if ok else "FAIL") + f": {n} rows of the branch table, the stored picture is {'the same' if ok else 'another one'}"); sys.exit(int(not ok))
    open(out, "w").write(text); print(f"{out}: {n} rows")
