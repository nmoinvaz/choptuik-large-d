#!/usr/bin/env python3
"""The formula of period_all.py against solved points it was not fitted to, and the picture of both (#1326; notes/PERIOD_ALL.md).

    python3 solver/newmath/plot_period_all.py table                  # fills period_all_unseen.csv from its columns solution, D, Delta_solved, source
    python3 solver/newmath/plot_period_all.py                        # writes solver/newmath/period_all.svg
    python3 solver/newmath/plot_period_all.py [table] --mutate=shift # must fail, exit 1, and write nothing

The test: every unseen point with an error estimate (x = k/(D - 2) up to 1) is hit within that estimate, which was stored before the points were
scored.  The mutation moves the three points of solution 50 by 0.05%.  Needs numpy.
"""
import colorsys, csv, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "hp"))
MUT = "--mutate=shift" in sys.argv; TABLE = "table" in sys.argv; sys.argv = sys.argv[:1]
import data_graphs as G
import period_all as P
CSV, SVG = os.path.join(HERE, "period_all_unseen.csv"), os.path.join(HERE, "period_all.svg")
COLUMNS = ["solution", "D", "x", "Delta_solved", "source", "Delta_law", "Delta_formula", "law_miss_percent", "miss_percent", "estimate_percent"]


def rainbow(ks):
    """one color per solution, violet for the lowest to red for the highest"""
    n = len(ks) - 1
    rgb = lambda i: colorsys.hls_to_rgb(0.76 * (1 - i / n), 0.60 if i < 4 else 0.47, 0.80)
    return {k: "#%02x%02x%02x" % tuple(round(255 * c) for c in rgb(i)) for i, k in enumerate(ks)}


def table():
    rows, out, bad = list(csv.DictReader(open(CSV, newline=""))), [], 0
    coefs = P.load_coef()
    for r in rows:
        k, D, d = int(r["solution"]), float(r["D"]), float(r["Delta_solved"]) * (1.0005 if MUT and r["solution"] == "50" else 1)
        o = P.period(k, D, coefs); law, a, e = 100 * (o["law"] / d - 1), 100 * (o["A"] / d - 1), o["est_A"]
        held = e is None or abs(a) <= e; bad += not held
        out.append([k, r["D"], f"{o['x']:.4f}", r["Delta_solved"], r["source"], f"{o['law']:.9f}", f"{o['A']:.9f}", f"{law:+.4f}", f"{a:+.5f}", "" if e is None else f"{e:g}"])
        print(f"solution {k:2d} D {D:8g} x {o['x']:.3f}: the plain rule misses by {law:+.3f}%, the formula by {a:+.5f}%, its estimate {'none' if e is None else f'{e:g}%'}" + ("" if held else "  FAIL"))
    print("PASS: every point with an estimate is inside it" if not bad else f"FAIL: {bad} points outside the formula's own estimate")
    return out, bad


def draw(unseen):
    D = P._D(); coefs = P.load_coef()
    svg = G.Svg(860, surface="#ffffff")
    y = G.caption(svg, 16, 26, "One formula for the echo period of every solution", "Each line is one echoing solution. All lines come from one calculated rule, corrected by the same 24 fitted numbers.")
    ks = [k for k in sorted({int(k) for k in D.k[~D.inf]}) if k >= 4]
    lo, hi = 4.5, 4000; color = rainbow(ks)
    X, Y = G.axes(svg, 70, y + 26, 720, 400, (lo, hi, "log"), (0.5, 13, "log"), "number of dimensions D", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k in ks:
        Ds = [float(d) for d in np.geomspace(k / (0.9 if k <= 11 else 0.5) + 2, hi, 70)]; law = P.law_values(k, Ds)
        pts = [(X(d), Y(P.form_value(coefs, "A", k, k / (d - 2), law[d]))) for d in Ds if d in law]
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="1.8" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts) + '"/>')
        s = (D.k == k) & ~D.inf
        for d, v in zip(D.D[s], D.d[s]):
            if lo <= d <= hi: svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="2" fill="{color[k]}"><title>solution {k}, D {d:g}: {v:.6f}</title></circle>')
        if k in (4, 6, 8, 11, 15, 20, 30, 40, 50): svg.text(X(hi) + 6, pts[-1][1] + 4, str(k), size=12, fill=color[k])
    svg.text(X(hi) + 6, Y(1.62), "solution", size=11, fill=G.INK_SOFT)
    for r in unseen: G.marker(svg, "diamond", X(float(r[1])), Y(float(r[3])), G.INK, f"solution {r[0]}, D {r[1]}: solved {float(r[3]):.6f}, formula {float(r[6]):.6f}")
    kx, ky = X(60), y + 48
    for i, k in enumerate(ks): svg.line(kx + 26 * i / len(ks), ky - 4, kx + 26 * (i + 1) / len(ks), ky - 4, color[k], 3)
    svg.text(kx + 34, ky, "the formula, one color per solution", size=12, fill=G.INK)
    svg.add(f'<circle cx="{kx + 13:.1f}" cy="{ky + 17:.1f}" r="2.6" fill="{color[15]}"/>'); svg.text(kx + 34, ky + 21, "solved points it was fitted to", size=12, fill=G.INK)
    G.marker(svg, "diamond", kx + 13, ky + 38, G.INK, "unseen"); svg.text(kx + 34, ky + 42, "solved points it had never seen", size=12, fill=G.INK)
    y2 = y + 520
    y2 = G.caption(svg, 16, y2, "How far off it is at the points it had never seen", "In percent, lower is better. Gray circles: the plain rule before the correction. Colored diamonds: the formula.")
    fmt = lambda v: f"{v:g}%" if abs(math.log10(v) - round(math.log10(v))) < 1e-6 and v > 2e-4 else ""
    X2, Y2 = G.axes(svg, 70, y2 + 20, 720, 230, (lo, hi, "log"), (1e-4, 100, "log"), "number of dimensions D", "distance from the solved period", xfmt=lambda v: f"{v:g}", yfmt=fmt)
    for r in unseen:
        a, b, x = max(abs(float(r[8])), 1e-4), abs(float(r[7])), X2(float(r[1]))
        svg.line(x, Y2(a), x, Y2(b), G.GRID, 1)
        G.marker(svg, "circle", x, Y2(b), G.SERIES[9], f"solution {r[0]}, D {r[1]}: the plain rule {float(r[7]):+.3f}%")
        G.marker(svg, "diamond", x, Y2(a), color[r[0]], f"solution {r[0]}, D {r[1]}: the formula {float(r[8]):+.5f}%")
    far = max(unseen, key=lambda r: abs(float(r[8])))
    svg.text(X2(float(far[1])) + 14, Y2(45), f"solution {far[0]} at D {far[1]}: too low, the formula stops working here", size=12, fill=G.INK)
    low = [r for r in unseen if r[0] == 50]
    svg.text(X2(float(low[0][1])) - 12, Y2(0.6), "solution 50", size=12, fill=G.INK)
    h = G.footnote(svg, ["period_all.py, coefficients period_all_coef.csv; unseen points period_all_unseen.csv"], None, [], y2 + 310, P_URL)
    open(SVG, "w").write(svg.finish(h)); print("wrote", SVG)


P_URL = "https://github.com/nmoinvaz/choptuik-large-d"
if __name__ == "__main__":
    out, bad = table()
    if bad: sys.exit(1)
    if TABLE:
        with open(CSV, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(COLUMNS); w.writerows(out)
        print("wrote", CSV)
    else: draw(out)
