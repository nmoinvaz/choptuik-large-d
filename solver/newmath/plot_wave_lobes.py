#!/usr/bin/env python3
"""plot_wave_lobes.py [--check] [--mutate=merge]: the D where growth ends against the number of lobes across (#1335).

Writes solver/newmath/ring_waves_lobes.svg and wave_lobes_laws.csv, from wave_second_zeros.csv (l = 2 to 16),
wave_lobes_zeros.csv (l = 8 up, a second discretization) and wave_lobes_forecast.csv.  wave_lobes_laws.csv holds, for each
l, the excess D_end - 3.4625 and what the laws make of it: the power between l/2 and l in l + (n - 1)/2, the constant
sqrt(excess) ln l, and the limit that a power law through l/4, l/2 and l points to.  Each comes with the range over
3.4625 +- 0.0012, the spread of the D where the light rings merge.
--check writes nothing and exits 1 when a file differs from what the data give.  --mutate=merge puts the rings' end at 3.47,
so --check must fail.
"""
import csv
import io
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402

MERGE, SPREAD = 3.4625, 0.0012


def read(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def lobes(l, D):
    return l + (D - 3.0) / 2.0     # l + (n - 1) / 2 with n = D - 2


def ends():
    first = {int(r["l"]): float(r["D"]) for r in read("wave_second_zeros.csv") if r["quantity"] == "growth ends"}
    second = {int(r["l"]): float(r["D_end"]) for r in read("wave_lobes_zeros.csv")}
    return first, second


def power(l, D, merge):
    """p of excess ~ (l + (n - 1)/2)^-p between l/2 and l."""
    a, b = D[l // 2], D[l]
    return math.log((a - merge) / (b - merge)) / math.log(lobes(l, b) / lobes(l // 2, a))


def limit(l, D):
    """D_inf of D_end = D_inf + A (l + (n - 1)/2)^-p through l/4, l/2 and l; None when no p > 0 fits."""
    ks = (l // 4, l // 2, l)
    x, y = [lobes(k, D[k]) for k in ks], [D[k] for k in ks]
    want = (y[0] - y[1]) / (y[1] - y[2])

    def ratio(p):
        return (x[0] ** -p - x[1] ** -p) / (x[1] ** -p - x[2] ** -p)

    lo, hi = 1e-6, 8.0
    if not ratio(lo) < want < ratio(hi):
        return None
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ratio(mid) < want else (lo, mid)
    A = (y[1] - y[2]) / (x[1] ** -lo - x[2] ** -lo)
    return y[2] - A * x[2] ** -lo


def laws(D, merge):
    text = "l,D_end,excess,power,power_lo,power_hi,log_constant,log_constant_lo,log_constant_hi,free_limit\n"
    for l in sorted(D):
        row = [str(l), "%.5f" % D[l], "%.5f" % (D[l] - merge)]
        if l // 2 in D:
            p = [power(l, D, m) for m in (merge, merge - SPREAD, merge + SPREAD)]
            row += ["%.3f" % p[0], "%.3f" % min(p), "%.3f" % max(p)]
        else:
            row += ["", "", ""]
        K = [math.sqrt(D[l] - m) * math.log(l) for m in (merge, merge + SPREAD, merge - SPREAD)]
        row += ["%.4f" % K[0], "%.4f" % min(K), "%.4f" % max(K)]
        free = limit(l, D) if l // 4 in D and l // 2 in D else None
        row.append("" if free is None else "%.4f" % free)
        text += ",".join(row) + "\n"
    return text


def line(svg, X, Y, pts, color, width=2.0, dash=None):
    extra = ' stroke-dasharray="%s"' % dash if dash else ""
    svg.add('<polyline fill="none" stroke="%s" stroke-width="%g"%s points="%s"/>'
            % (color, width, extra, " ".join("%.1f,%.1f" % (X(a), Y(b)) for a, b in pts)))


def figure(first, second, merge):
    forecast = read("wave_lobes_forecast.csv")
    both = dict(first, **{})
    both.update(second)
    top_l = max(second)
    svg = G.Svg(900)
    y = G.caption(svg, 16, 26, "The more lobes a wave has, the sooner it stops growing as D rises",
                  "The D where the growth rate of a test wave on solution 1 changes sign. Forecasts were written from "
                  "l = 2 to 16, before l = 32 and up were computed.")
    top, H = y + 16, 420
    X, Y = G.axes(svg, 76, top, 780, H, (1.6, 190.0, "log"), (3.45, 3.56), "lobes across, l (log scale)",
                  "D where growth ends", xfmt=lambda v: "%g" % v, yfmt=lambda v: "%.2f" % v)
    svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" opacity="0.18"/>'
            % (X(1.6), Y(MERGE + SPREAD), X(190) - X(1.6), Y(MERGE - SPREAD) - Y(MERGE + SPREAD), G.INK_SOFT))
    svg.add('<path d="M%.1f %.1fH%.1f" stroke="%s" stroke-width="1.6" stroke-dasharray="7 4"/>'
            % (X(1.6), Y(merge), X(190), G.INK_SOFT))
    svg.text(X(1.7), Y(merge) + 17, "the two light rings merge, D ≈ %.4f" % merge, size=12.5, fill=G.INK_SOFT)
    laws_of = (("power", G.SERIES[2], "3 4", "forecast: a power of l"), ("log", G.SERIES[3], "9 4", "forecast: log law"))
    for law, color, dash, label in laws_of:
        pts = [(16, both[16])] + [(int(r["l"]), float(r["D_end"])) for r in forecast if r["law"] == law]
        pts = [p for p in pts if p[0] <= top_l]
        line(svg, X, Y, pts, color, dash=dash)
    line(svg, X, Y, sorted(both.items()), G.SERIES[0])
    for l, D in sorted(second.items()):
        G.marker(svg, "square", X(l), Y(D), G.SERIES[1], "finite differences, l = %d: %.5f" % (l, D))
        svg.text(X(l) + 9, Y(D) - 9, "%.4f" % D, size=12, fill=G.INK, tabular=True)
    for l, D in sorted(first.items()):
        G.marker(svg, "circle", X(l), Y(D), G.SERIES[0], "polynomials, l = %d: %.4f" % (l, D))
        if l not in second:
            svg.text(X(l) + 9, Y(D) - 9, "%.4f" % D, size=12, fill=G.INK, tabular=True)
    ky = top + H + 58
    items = (("circle", G.SERIES[0], "computed, polynomials"), ("square", G.SERIES[1], "computed, finite differences"))
    for k, (shape, color, label) in enumerate(items):
        xk = 80 + k * 200
        G.marker(svg, shape, xk, ky - 4, color, label)
        svg.text(xk + 14, ky, label, size=12.5, fill=G.INK)
    for k, (law, color, dash, label) in enumerate(laws_of):
        xk = 490 + k * 195
        svg.add('<path d="M%d %dh24" stroke="%s" stroke-width="2.5" stroke-dasharray="%s"/>' % (xk, ky - 4, color, dash))
        svg.text(xk + 30, ky, label, size=12.5, fill=G.INK)
    h = G.footnote(svg, ["wave_second_zeros.csv (wave_second.py), wave_lobes_zeros.csv and wave_lobes_forecast.csv "
                         "(wave_lobes.py)"], None, ["numerical evidence; float64; a test wave"], ky + 6,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def main():
    mutate = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
    merge = 3.47 if mutate == "merge" else MERGE
    first, second = ends()
    both = dict(first)
    both.update(second)
    text = laws(both, merge)
    sys.stdout.write(text)
    files = (("wave_lobes_laws.csv", text), ("ring_waves_lobes.svg", figure(first, second, merge)))
    if "--check" in sys.argv:
        bad = False
        for name, want in files:
            with open(os.path.join(HERE, name)) as f:
                same = f.read() == want
            print(name, "is current" if same else "DIFFERS")
            bad |= not same
        return int(bad)
    for name, want in files:
        with io.open(os.path.join(HERE, name), "w", newline="") as f:
            f.write(want)
    return 0


if __name__ == "__main__":
    sys.exit(main())
