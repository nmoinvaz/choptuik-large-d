#!/usr/bin/env python3
"""plot_wave_second.py [--check] [--mutate=ring]: where growth and the light ring end, and what goes in and what leaves (#1335).

Writes solver/newmath/wave_second_zeros.csv, wave_second_shares.csv and wave_second.svg there, from wave_second_rates.csv,
wave_second_balance.csv and wave_second_rings.csv.  wave_second_zeros.csv holds, for each l, the D where Re lambda changes
sign (polynomial interpolation through the computed rates: degree 3, with the spread over degrees 1 to 4) and the D where the
two light rings merge ((trace_unstable - trace_stable)^2 taken to zero: the last two D with rings, with the spread over the
pairs of the three).  wave_second_shares.csv holds, for each energy and l, what goes in and what leaves at D = 3.4 and 3.6.
--check writes nothing and exits 1 when a file differs from what the data give.  --mutate=ring
moves the trace of the last unstable ring by 10%, so --check must fail.
"""
import csv
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402

ENERGY = (("kodama", "Kodama energy (the physical one)"), ("flat", "energy with no weight a⁻²"),
          ("novolume", "energy with no volume factor xⁿ"))


def read(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def interpolate(pts, D):
    v = [p[1] for p in pts]
    for k in range(1, len(pts)):
        for i in range(len(pts) - k):
            v[i] = ((D - pts[i + k][0]) * v[i] + (pts[i][0] - D) * v[i + 1]) / (pts[i][0] - pts[i + k][0])
    return v[0]


def crossing(pts):
    """the root between the two points where the values change sign, by degrees 1 to 4."""
    i = next(k for k, p in enumerate(pts) if p[1] < 0)
    a, b = pts[i - 1][0], pts[i][0]
    roots = []
    for degree in (1, 2, 3, 4):
        near = sorted(sorted(pts, key=lambda p: abs(p[0] - (a + b) / 2))[:degree + 1])
        lo, hi = a, b
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if interpolate(near, mid) > 0 else (lo, mid)
        roots.append(lo)
    return roots[2], max(roots) - min(roots)


def ring_end(mutate):
    traces = {}
    for r in read("wave_second_rings.csv"):
        if r["x"]:
            traces.setdefault(float(r["D"]), {})[r["kind"]] = float(r["trace"])
    D = sorted(traces)
    if mutate == "ring":
        traces[D[-1]]["unstable"] *= 1.1
    q = {d: (traces[d]["unstable"] - traces[d]["stable"]) ** 2 for d in D}

    def zero(u, v):
        return v + q[v] * (v - u) / (q[u] - q[v])

    ends = [zero(u, v) for u, v in ((D[-2], D[-1]), (D[-3], D[-1]), (D[-3], D[-2]))]
    return ends[0], max(ends) - min(ends)


def table(mutate):
    rates = [r for r in read("wave_second_rates.csv") if r["rank"] == "1"]
    zeros = []
    for l in sorted({int(r["l"]) for r in rates}):
        zeros.append((l,) + crossing(sorted((float(r["D"]), float(r["re"])) for r in rates if int(r["l"]) == l)))
    end = ring_end(mutate)
    text = "quantity,l,D,spread\n" + "".join("growth ends,%d,%.4f,%.4f\n" % z for z in zeros)
    return text + "light rings merge,,%.4f,%.4f\n" % end, rates, zeros, end


def shares():
    """for each energy and l, from D = 3.4 to 3.6: what goes in, what leaves, and the part of the fall of 2 Re lambda that
    the fall of what goes in makes up."""
    rows = {(r["energy"], int(r["l"]), r["D"]): r for r in read("wave_second_balance.csv")}
    text = "energy,l,in_3.4,in_3.6,out_3.4,out_3.6,share_of_in\n"
    for key, _ in ENERGY:
        for l in (2, 4, 8, 16):
            (i0, o0), (i1, o1) = [(float(r["scaling"]) + float(r["weight"]) + float(r["gravity"]), float(r["flux"]))
                                  for r in (rows[key, l, "3.4"], rows[key, l, "3.6"])]
            text += "%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f\n" % (key, l, i0, i1, o0, o1, (i0 - i1) / (i0 - i1 + o1 - o0))
    return text


def line(svg, X, Y, pts, color, width=2.2, dash=None):
    extra = ' stroke-dasharray="%s"' % dash if dash else ""
    svg.add('<polyline fill="none" stroke="%s" stroke-width="%g"%s points="%s"/>'
            % (color, width, extra, " ".join("%.1f,%.1f" % (X(a), Y(b)) for a, b in pts)))


def figure(rates, zeros, end):
    balance = read("wave_second_balance.csv")
    svg = G.Svg(1100)
    y = G.caption(svg, 16, 26, "Waves with l = 2 to 16 stop growing between D = 3.50 and 3.56, after the light ring has gone",
                  "Top: one growing wave (angular number l = 4) over one echo, split three ways. In minus out is the same "
                  "in all three. How the change with D is shared between the two is not.")
    IN, OUT, NET = G.SERIES[0], G.SERIES[1], G.INK_SOFT
    W, H, top = 290, 270, y + 40
    fmtD = lambda v: "%.2f" % v
    for i, (key, name) in enumerate(ENERGY):
        x0 = 66 + i * 355
        svg.text(x0, top - 14, name, size=13.5, fill=G.INK, weight=700)
        X, Y = G.axes(svg, x0, top, W, H, (3.38, 3.62), (-0.6, 1.2), "number of dimensions D", "rate (per unit of τ)",
                      xfmt=fmtD, yfmt=lambda v: "%.1f" % v)
        rows = sorted((r for r in balance if r["energy"] == key and r["l"] == "4"), key=lambda r: float(r["D"]))
        series = (("goes in", IN, "circle", [(float(r["D"]), float(r["scaling"]) + float(r["weight"])
                                              + float(r["gravity"])) for r in rows]),
                  ("leaves through the light cone", OUT, "square", [(float(r["D"]), float(r["flux"])) for r in rows]),
                  ("in minus out, 2 Re λ", NET, "diamond", [(float(r["D"]), float(r["two_re"])) for r in rows]))
        svg.add('<path d="M%.1f %.1fH%.1f" stroke="%s" stroke-width="1"/>' % (X(3.38), Y(0), X(3.62), G.INK_SOFT))
        for label, color, shape, pts in series:
            line(svg, X, Y, pts, color)
            for D, v in pts:
                G.marker(svg, shape, X(D), Y(v), color, "%s, D %g: %.4f" % (label, D, v))
    ky = top + H + 58
    for k, (label, color) in enumerate((("goes in", IN), ("leaves through the light cone", OUT), ("in minus out", NET))):
        xk = 66 + k * 250
        svg.add('<path d="M%d %dh22" stroke="%s" stroke-width="3"/>' % (xk, ky - 4, color))
        svg.text(xk + 30, ky, label, size=13, fill=G.INK)

    top2 = ky + 58
    svg.text(66, top2 - 14, "Twice the rate of the fastest smooth wave, by angular number l", size=13.5, fill=G.INK,
             weight=700)
    X, Y = G.axes(svg, 66, top2, 700, 330, (3.38, 3.62), (-2.4, 1.6), "number of dimensions D", "2 Re λ",
                  xfmt=fmtD, yfmt=lambda v: "%g" % v)
    svg.add('<path d="M%.1f %.1fH%.1f" stroke="%s" stroke-width="1.2"/>' % (X(3.38), Y(0), X(3.62), G.INK_SOFT))
    svg.add('<path d="M%.1f %.1fV%.1f" stroke="%s" stroke-width="1.4" stroke-dasharray="5 4"/>'
            % (X(end[0]), Y(-2.4), Y(1.6), G.INK_SOFT))
    svg.text(X(end[0]) - 8, Y(-1.5), "light ring to the left of this", size=12.5, fill=G.INK_SOFT, anchor="end")
    svg.text(X(end[0]) - 8, Y(-1.5) + 17, "D ≈ %.3f" % end[0], size=12.5, fill=G.INK_SOFT, anchor="end")
    for k, (l, D0, _) in enumerate(zeros):
        pts = sorted((float(r["D"]), float(r["re"]) * 2) for r in rates if int(r["l"]) == l)
        color, shape = G.SERIES[k], G.SHAPES[k]
        line(svg, X, Y, pts, color)
        for D, v in pts:
            G.marker(svg, shape, X(D), Y(v), color, "l = %d, D %g: %.4f" % (l, D, v))
        yy = top2 + 30 + 46 * k
        G.marker(svg, shape, 806, yy - 4, color, "l = %d" % l)
        svg.text(820, yy, "l = %d" % l, size=13.5, fill=G.INK, weight=700)
        svg.text(820, yy + 18, "stops growing at D = %.3f" % D0, size=12.5, fill=G.INK_SOFT)
    h = G.footnote(svg, ["wave_second_rates.csv, wave_second_balance.csv, wave_second_rings.csv (wave_second.py, "
                         "light_rays.py)"], None, ["numerical evidence; float64"], top2 + 330 + 56,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def main():
    mutate = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
    text, rates, zeros, end = table(mutate)
    sys.stdout.write(text)
    share = shares()
    sys.stdout.write(share)
    files = (("wave_second_zeros.csv", text), ("wave_second_shares.csv", share),
             ("wave_second.svg", figure(rates, zeros, end)))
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
