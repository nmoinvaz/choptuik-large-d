#!/usr/bin/env python3
"""How a branch of RT solutions ends as D falls to 3: g = -d eps / d Delta and Q = -g / (dg / d Delta), eps = sqrt(D - 3).

    python3 solver/rt/rt_low_end.py [TABLE.csv] [--M=128] [--below=0.0027]     solver/rt/rt_low_end.csv by default
    python3 solver/rt/rt_low_end.py --exact [--M=192]                          from the exact slopes alone
    python3 solver/rt/rt_low_end.py --selftest                                 planted curves and a control
    python3 solver/rt/rt_low_end.py --plot[=FILE.svg]                          Delta against D - 3, solver/rt/rt_low_end.svg by default

No law is fitted. eps(Delta) is differentiated twice through the 7, 9 and 11 nearest solved points; the spread is that of
the three. With --exact g is the slope that rtshoot forms at each point, and Q comes from ln|g| through the 3, 4 and 5
nearest points that have one, so that a few points at more harmonics stand by themselves. What Q does:

  a turn at Delta_t        Q falls to 0 with d Q / d Delta = -1 there, where g changes sign
  a floor, eps -> e_0      Q stays constant: eps - e_0 = g Q falls exponentially in Delta (Delta grows as a logarithm)
  a blow-up, Delta ~ (eps - e_0)^-r     Q grows, d Q / d Delta = r / (1 + r)

Columns of the table: M, eps, D, Delta, mu, constraint (the largest residual of the constraint equation, in omega_1's
units), top (the share of the top quarter of harmonics), deps_dDelta (the exact slope from the tangent in mu, where it was
formed), F (max|F| at the end) and run.
"""
import csv
import os
import sys

from mpmath import mp, mpf

mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))


def slopes(X, Y, x, n):
    """The first and second derivative at x of the polynomial through the n points nearest to it"""
    k = sorted(sorted(range(len(X)), key=lambda i: abs(X[i] - x))[:n])
    X, c = [X[i] for i in k], [Y[i] for i in k]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (X[i] - X[i - j])
    t = [c[-1], mpf(0), mpf(0)]
    for i in range(n - 2, -1, -1):
        u = x - X[i]
        t = [t[0] * u + c[i], t[1] * u + t[0], t[2] * u + t[1]]
    return t[1], 2 * t[2]


def rows(points):
    """eps, Delta, g, its spread, Q, its spread and d Q / d Delta from the row before, with rising Delta"""
    P = sorted(points, key=lambda p: p[1])
    X, Y = [p[1] for p in P], [p[0] for p in P]
    out = []
    for e, d in P:
        g, q = [], []
        for n in (7, 9, 11):
            a, b = slopes(X, Y, d, n)
            g.append(-a)
            q.append(-a / b)
        s = (q[1] - out[-1][4]) / (d - out[-1][1]) if out else mpf("nan")
        out.append((e, d, g[1], max(g) - min(g), q[1], max(q) - min(q), s))
    return out


def exact(points):
    """The same columns from (eps, Delta, g) with exact slopes g of one sign"""
    P = sorted(points, key=lambda p: p[1])
    if min(p[2] for p in P) < 0 < max(p[2] for p in P):
        sys.exit("g changes sign: the branch turns")
    X, Y = [p[1] for p in P], [mp.log(abs(p[2])) for p in P]
    out = []
    for e, d, g in P:
        q = [-1 / slopes(X, Y, d, n)[0] for n in (3, 4, 5)]
        s = (q[1] - out[-1][4]) / (d - out[-1][1]) if out else mpf("nan")
        out.append((e, d, g, mpf(0), q[1], max(q) - min(q), s))
    return out


def show(R):
    print(f"{'eps':>12} {'Delta':>9} {'g x 1e3':>10} {'spread':>8} {'Q':>9} {'spread':>8} {'dQ/dDelta':>9}")
    for e, d, g, sg, q, sq, s in R:
        print(f"{float(e):12.10f} {float(d):9.6f} {float(g) * 1e3:10.6f} {float(sg) * 1e3:8.1e} {float(q):9.6f} {float(sq):8.1e} {float(s):9.4f}")


def selftest():
    grid = [mpf("2.29") + mpf("0.0145") * k + mpf("0.0007") * (k % 3) for k in range(24)]
    e0, w = mpf("0.00238"), mpf("0.09")
    curves = {
        # name: eps(Delta), what the last row's Q and d Q / d Delta must be
        "turn": (lambda d: e0 + mpf("0.001") * (d - mpf("2.65")) ** 2, lambda d: (mpf("2.65") - d, mpf(-1))),
        "floor": (lambda d: e0 + mpf("0.0003") * mp.exp(-(d - 2) / w), lambda d: (w, mpf(0))),
        "blow-up": (lambda d: e0 + mpf("1e-4") * (d - 2) ** (-1 / mpf("0.5")), lambda d: ((d - 2) / 3, mpf(1) / 3)),
    }
    bad = 0
    for name, (f, want) in curves.items():
        R = rows([(f(d), d) for d in grid])
        q, s = want(grid[-6])
        got = R[-6]
        ok = abs(got[4] - q) < mpf("1e-4") and abs(got[6] - s) < mpf("1e-2")
        bad += not ok
        print(f"{name}: Q {float(got[4]):.6f} (planted {float(q):.6f}), dQ/dDelta {float(got[6]):.4f} ({float(s):.4f}): {'pass' if ok else 'FAIL'}")
        few = grid[-13:-2:2]
        h = mpf("1e-9")
        Q = exact([(f(d), d, -(f(d + h) - f(d - h)) / (2 * h)) for d in few])[3]
        q, s = want(few[3])
        ok = abs(Q[4] - q) < mpf("2e-3")
        bad += not ok
        print(f"  from the exact slopes at {len(few)} points: Q {float(Q[4]):.5f} (planted {float(q):.5f}), spread {float(Q[5]):.1e}: {'pass' if ok else 'FAIL'}")
        # the control: a few points off by 1e-7 must show in the spread
        noisy = rows([(f(d) + (mpf("1e-7") if k % 5 == 0 else 0), d) for k, d in enumerate(grid)])
        seen = noisy[-6][5] > 100 * got[5] and noisy[-6][5] > mpf("1e-3")
        bad += not seen
        print(f"  with every fifth point off by 1e-7 the spread of Q is {float(noisy[-6][5]):.1e} against {float(got[5]):.1e}: {'seen' if seen else 'NOT SEEN'}")
    return bad


def plot(path, dest):
    """Delta of the first solution against D - 3 from data/rt_values.csv and, at 192 points and more, from the table, with the
    values and the fit in print (hp/data/published_lowD_table.csv, its sources; the fit: Eq. (110) of arXiv:2602.10185); prints what it draws"""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    from data_graphs import INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker
    best = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "rt_values.csv"))):
        if r["solution"] == "1" and int(r["M"]) >= 64 and mpf(r["D"]) <= 4:
            best.setdefault(round(mpf(r["D_solved"]) - 3, 12), []).append((int(r["M"]), mpf(r["Delta"])))
    for r in csv.DictReader(open(path)):
        if int(r["M"]) >= 192:
            best.setdefault(round(mpf(r["D"]) - 3, 12), []).append((int(r["M"]), mpf(r["Delta"])))
    P = sorted((float(x), float(max(v)[1]), max(v)[0]) for x, v in best.items())
    print_ = [(float(mpf(r["D"]) - 3), float(r["Delta" if "Delta" in r else "value"]), float(r["err"] or 0), r["source"]) for r in
              csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "published_lowD_table.csv"))) if r["quantity"] == "Delta" and mpf(r["D"]) > 3]
    kinds = [(256, "triangle", SERIES[3]), (192, "circle", SERIES[0]), (128, "square", SERIES[1]), (96, "diamond", SERIES[2]), (64, "cross", SERIES[4])]
    svg, x0, w, h = Svg(860), 78, 740, 380
    y = caption(svg, 16, 26, "The critical solution's echo period as D goes to 3", "Read it from right to left: D = 4 is at the right end, and each step of 10 to the left is ten times closer to D = 3. Color: points in t.")
    legend(svg, x0 + w, y - 4, [(f"{m} points", c) for m, _, c in kinds] + [("in print", INK_SOFT)])
    y += 16
    xm, ym = axes(svg, x0, y, w, h, (4e-6, 1.3, "log"), (1.8, 3.6), "D - 3, log scale (D = 3 itself is never reached)", "echo period", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
    svg.add(f'<path d="M{" L".join(f"{xm(a):.1f},{ym(d):.1f}" for a, d, _ in P)}" fill="none" stroke="{INK_SOFT}" stroke-width="1.2"/>')
    fit = [(a, 3.88 * a ** 0.15) for a in (10 ** (i / 20 - 2.3) for i in range(37))]
    svg.add(f'<path d="M{" L".join(f"{xm(a):.1f},{ym(d):.1f}" for a, d in fit if 1.8 < d < 3.6)}" fill="none" stroke="{INK_SOFT}" stroke-width="1.6" stroke-dasharray="6 4"/>')
    svg.text(xm(0.0095), ym(1.845), "published fit, 3.88 (D - 3)^0.15", 12, INK_SOFT, "start")
    svg.text(xm(0.0225), ym(2.06), "Bland 2007", 12, INK_SOFT, "start")
    ya, xa = ym(3.4), xm(3e-4)
    svg.line(xa, ya, xa - 120, ya, INK_SOFT, 1.6)
    svg.add(f'<path d="M{xa - 128:.1f},{ya:.1f} l10,-5 v10 z" fill="{INK_SOFT}"/>')
    svg.text(xa + 8, ya + 4, "toward D = 3", 13, INK_SOFT, "start")
    for a, d, e, src in print_:
        if src.startswith("Bland"):
            svg.line(xm(a), ym(d - e), xm(a), ym(d + e), INK_SOFT, 2)
            marker(svg, "circle", xm(a), ym(d), INK_SOFT, f"Bland 2007, D {3 + a:.6g}: {d} +- {e}")
            print(f"D - 3 = {a:.6g}: in print {d} +- {e}, Bland 2007")
        elif abs(a * 40 - round(a * 40)) < 1e-9 or a < 0.0461:
            marker(svg, "diamond", xm(a), ym(d), INK_SOFT, f"arXiv:2602.10185, D {3 + a:.6g}: {d:.7g}")
            print(f"D - 3 = {a:.6g}: in print {d:.7g}, arXiv:2602.10185")
    for a, d, M in sorted(P, key=lambda p: p[2]):
        shape, color = next((s, c) for m, s, c in kinds if M >= m)
        marker(svg, shape, xm(a), ym(d), color, f"D {3 + a:.10g}: {d:.10f}, {M} points")
        print(f"D - 3 = {a:.12g}: Delta {d:.10f}, {M} points")
    near = [p for p in P if 1e-3 < p[0] < 1.3e-3]
    low = min(near, key=lambda p: p[1])
    callout(svg, xm(low[0]), ym(low[1]), "smallest: 1.9170 near D 3.00115", -40, -60)
    end = max(P[:20], key=lambda p: p[1])
    callout(svg, xm(end[0]), ym(end[1]), f"last point: {end[1]:.4f} at D {3 + end[0]:.8g}", 40, -34)
    out = footnote(svg, ["solver/rt/data/rt_values.csv, rt_low_end.csv; in print: hp/data/published_lowD_table.csv"], host_specs(), [], y + h + 44, "https://github.com/nmoinvaz/choptuik-large-d")
    with open(dest, "w") as f:
        f.write(svg.finish(out))


def main():
    kw = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if "--selftest" in sys.argv:
        sys.exit(1 if selftest() else 0)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    path = args[0] if args else os.path.join(HERE, "rt_low_end.csv")
    if "--plot" in sys.argv or "plot" in kw:
        return plot(path, kw.get("plot", os.path.join(HERE, "rt_low_end.svg")))
    T = [r for r in csv.DictReader(open(path)) if r["M"] == kw.get("M", "128")]
    if "--exact" in sys.argv:
        E = [(mp.sqrt(mpf(r["D"]) - 3), mpf(r["Delta"]), -mpf(r["deps_dDelta"])) for r in T if r["deps_dDelta"]]
        if len(E) < 5:
            sys.exit(f"{len(E)} rows with a slope: 5 are needed")
        return show(exact(E))
    if len(T) < 11:
        sys.exit(f"{len(T)} rows: 11 are needed")
    R = [r for r in rows([(mp.sqrt(mpf(r["D"]) - 3), mpf(r["Delta"])) for r in T]) if r[0] < mpf(kw.get("below", "0.0027"))]
    show(R)


if __name__ == "__main__":
    main()
