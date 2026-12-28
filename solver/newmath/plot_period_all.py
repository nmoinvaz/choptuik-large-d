#!/usr/bin/env python3
"""The formula of period_all.py against solved points it was not fitted to, and the picture of both (#1326; notes/PERIOD_ALL.md).

    python3 solver/newmath/plot_period_all.py table                  # fills period_all_unseen.csv from its columns solution, D, Delta_solved, source
    python3 solver/newmath/plot_period_all.py                        # writes solver/newmath/period_all.svg
    python3 solver/newmath/plot_period_all.py [table] --mutate=shift # must fail, exit 1, and write nothing

The test: every unseen point with an error estimate (x = k/(D - 2) up to 1) is hit within that estimate, which was stored before the points were
scored.  The mutation moves the three points of solution 50 by 0.05%.  Needs numpy.
"""
import csv, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "hp"))
MUT = "--mutate=shift" in sys.argv; TABLE = "table" in sys.argv; sys.argv = sys.argv[:1]
import data_graphs as G
import period_all as P
CSV, SVG = os.path.join(HERE, "period_all_unseen.csv"), os.path.join(HERE, "period_all.svg")
COLUMNS = ["solution", "D", "x", "Delta_solved", "source", "Delta_law", "Delta_formula", "law_miss_percent", "miss_percent", "estimate_percent"]


def ramp(ks):
    """one color per solution, blended between six colors of the palette (purple, blue, green, yellow, orange, red) in light and in dark mode"""
    anchors = [G.SERIES[i] for i in (6, 0, 2, 3, 1, 7)]
    rgb = lambda c: [int(c[i:i + 2], 16) for i in (1, 3, 5)]
    out = {}
    for i, k in enumerate(ks):
        t = i / (len(ks) - 1) * (len(anchors) - 1); a = min(int(t), len(anchors) - 2)
        mix = lambda f: "#%02x%02x%02x" % tuple(round(u + (t - a) * (v - u)) for u, v in zip(rgb(f(anchors[a])), rgb(f(anchors[a + 1]))))
        out[k] = mix(lambda c: c)
        G.DARK.setdefault(out[k], mix(lambda c: G.DARK.get(c, c)))
    return out


def diamond(svg, x, y, r, color, tip):
    svg.add(f'<path d="M{x:.1f} {y - r:.1f}L{x + r:.1f} {y:.1f}L{x:.1f} {y + r:.1f}L{x - r:.1f} {y:.1f}Z" fill="{color}" stroke="{G.SURFACE}" stroke-width="1.5"><title>{tip}</title></path>')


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
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "One formula for the echo period of every solution", "Each line is one echoing solution. All lines come from one calculated rule, corrected by the same 24 fitted numbers.")
    ks = [k for k in sorted({int(k) for k in D.k[~D.inf]}) if k >= 4]
    lo, hi = 4.5, 4000; color = ramp(ks)
    X, Y = G.axes(svg, 70, y + 26, 860, 560, (lo, hi, "log"), (0.5, 13, "log"), "number of dimensions D", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    dots = []
    for k in ks:
        Ds = [float(d) for d in np.geomspace(k / (0.9 if k <= 11 else 0.5) + 2, hi, 70)]; law = P.law_values(k, Ds)
        pts = [(X(d), Y(P.form_value(coefs, "A", k, k / (d - 2), law[d]))) for d in Ds if d in law]
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="1.6" stroke-opacity="0.55" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts) + '"/>')
        s = (D.k == k) & ~D.inf
        dots += [(d, v, k) for d, v in zip(D.D[s], D.d[s]) if lo <= d <= hi]
        if k in (4, 6, 8, 11, 15, 20, 30, 40, 50): svg.text(X(hi) + 6, pts[-1][1] + 4, str(k), size=12, fill=color[k])
    for d, v, k in dots: svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="3.6" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {d:g}: {v:.6f}</title></circle>')
    svg.text(X(hi) + 6, Y(1.62), "solution", size=11, fill=G.INK_SOFT)
    for r in unseen: diamond(svg, X(float(r[1])), Y(float(r[3])), 6, G.INK, f"solution {r[0]}, D {r[1]}: solved {float(r[3]):.6f}, formula {float(r[6]):.6f}")
    kx, ky = X(80), y + 56
    for i, k in enumerate(ks): svg.line(kx + 26 * i / len(ks), ky - 4, kx + 26 * (i + 1) / len(ks), ky - 4, color[k], 3)
    svg.text(kx + 34, ky, "the formula, one color per solution", size=12, fill=G.INK)
    svg.add(f'<circle cx="{kx + 13:.1f}" cy="{ky + 17:.1f}" r="3.6" fill="{color[15]}"/>'); svg.text(kx + 34, ky + 21, "solved points it was fitted to", size=12, fill=G.INK)
    diamond(svg, kx + 13, ky + 38, 6, G.INK, "unseen"); svg.text(kx + 34, ky + 42, "solved points it had never seen", size=12, fill=G.INK)
    y2 = y + 680
    y2 = G.caption(svg, 16, y2, "How far off it is at the points it had never seen", "In percent, lower is better. Gray circles: the plain rule before the correction. Colored diamonds: the formula.")
    fmt = lambda v: f"{v:g}%" if abs(math.log10(v) - round(math.log10(v))) < 1e-6 and v > 2e-4 else ""
    X2, Y2 = G.axes(svg, 70, y2 + 20, 860, 230, (lo, hi, "log"), (1e-4, 100, "log"), "number of dimensions D", "distance from the solved period", xfmt=lambda v: f"{v:g}", yfmt=fmt)
    for r in unseen:
        a, b, x = max(abs(float(r[8])), 1e-4), abs(float(r[7])), X2(float(r[1]))
        svg.line(x, Y2(a), x, Y2(b), G.GRID, 1)
        G.marker(svg, "circle", x, Y2(b), G.SERIES[9], f"solution {r[0]}, D {r[1]}: the plain rule {float(r[7]):+.3f}%")
        diamond(svg, x, Y2(a), 6, color[r[0]], f"solution {r[0]}, D {r[1]}: the formula {float(r[8]):+.5f}%")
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
