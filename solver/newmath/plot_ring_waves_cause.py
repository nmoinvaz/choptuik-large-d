#!/usr/bin/env python3
"""plot_ring_waves_cause.py [--check] [--mutate=shift]: solver/newmath/ring_waves_cause.svg, what feeds the growth of waves on solution 1 and what takes it away (notes/RING_WAVES_CAUSE.md).

Top: for l = 4 the feed (volume terms of the energy), the flux through x = 1 (ring_waves_cause_energy.csv, x^0), and the leak rate K_2_3 of the ray count (ring_waves_cause_leak.csv).
Middle: the D where light rings exist on the real background (ring_waves_cause_birth.csv) and where the static V = alpha^2 / x^2 - a^2 of each average of the echo series has an extremum
(ring_waves_cause_avgV.csv).  Bottom: the largest leading Re lambda over the l that were run for the real background, and for l = 4 the real background and the two consistent frozen
backgrounds (i) and (ii) (ring_waves_cause_frozen.csv).  --check compares the drawing with the committed file and exits 1 if they differ; --mutate=shift moves the balance point by
0.05 and must make --check fail.  Float64 only."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), None)
assert MUT in (None, "shift"), MUT


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return [r for r in csv.DictReader(h) if not r.get("mutate")]


def cross(pts, level=0.0):
    """first D where the piecewise-linear curve pts (sorted by D) goes from above level to at or below it"""
    for (d0, v0), (d1, v1) in zip(pts[:-1], pts[1:]):
        if v0 > level >= v1:
            return d0 + (v0 - level) * (d1 - d0) / (v0 - v1)
    return None


def top_rate(rows, kmax=None, l=None):
    best = {}
    for r in rows:
        if r["rank"] != "1" or (kmax is not None and r["kmax"] != kmax) or (l is not None and r["l"] != str(l)):
            continue
        d, v = float(r["D"]), float(r["re"])
        best[d] = max(best.get(d, -9.0), v)
    return sorted(best.items())


def data():
    f = float
    E = [r for r in read("ring_waves_cause_energy.csv") if r["p"] == "0" and r["l"] == "4"]
    feed = sorted((f(r["D"]), f(r["vol"]) + f(r["dc_t"]) + f(r["dc_x"]) + f(r["da_t"]) + f(r["da_x"])) for r in E)
    flux = sorted((f(r["D"]), -f(r["flux"])) for r in E)
    leak = sorted((f(r["D"]), f(r["K_2_3"])) for r in read("ring_waves_cause_leak.csv"))
    real = dict(top_rate(read("ring_waves_rates.csv")))
    for d, v in top_rate(read("ring_waves_cause_rates.csv")):
        real[d] = max(real.get(d, -9.0), v)
    fz = {k: top_rate(read("ring_waves_cause_frozen.csv"), k, 4) for k in ("i", "ii")}
    real4 = dict(top_rate(read("ring_waves_rates.csv"), None, 4))
    real4.update(top_rate(read("ring_waves_cause_rates.csv"), None, 4))
    B = read("ring_waves_cause_birth.csv")
    ring_real = sorted({f(r["D"]) for r in B if r["kind"] == "stable"})
    no_ring_real = sorted({f(r["D"]) for r in B if r["kind"] == "none"})
    A = read("ring_waves_cause_avgV.csv")
    avg = {}
    for w in "ABCDEF":
        has = sorted({f(r["D"]) for r in A if r["average"] == w and r["kind"] != "none"})
        none = sorted({f(r["D"]) for r in A if r["average"] == w and r["kind"] == "none"})
        avg[w] = (has[-1], none[0]) if not [d for d in has if d > none[0]] else None
    return feed, flux, leak, sorted(real.items()), fz, sorted(real4.items()), ring_real, no_ring_real, avg


AVG = {"A": "means of a and c", "B": "means of a and alpha", "C": "means of a^2 and alpha^2", "D": "means of ln a and ln alpha", "E": "ray energy", "F": "means of ln c and a^2"}


def interp(pts, d):
    for (d0, v0), (d1, v1) in zip(pts[:-1], pts[1:]):
        if d0 <= d <= d1:
            return v0 + (v1 - v0) * (d - d0) / (d1 - d0)
    return None


def main():
    feed, flux, leak, real, fz, real4, ring_real, no_ring_real, avg = data()
    gap = [(d, v - interp(feed, d)) for d, v in leak if interp(feed, d) is not None]
    bal = cross([(d, -g) for d, g in gap])
    zero = cross(real)
    shift = 0.05 if MUT == "shift" else 0.0
    bal = bal + shift
    print("| quantity | D |\n|---|---|")
    print(f"| K_2_3 meets the feed (l 4, x^0) | {bal - shift:.3f} |\n| largest real Re lambda crosses 0 | {zero:.3f} |")
    print(f"| last D with a real ring / first without | {ring_real[-1]:g} / {no_ring_real[0]:g} |")
    for w in "ABCDEF":
        print(f"| last D with an extremum of V, average {w} / first without | {avg[w][0]:g} / {avg[w][1]:g} |")
    c0, c1, c2, c3 = G.SERIES[0], G.SERIES[1], G.SERIES[2], G.SERIES[3]
    svg = G.Svg(900, surface="#ffffff")
    y = G.caption(svg, 16, 26, "What feeds the waves on solution 1, and what takes them out",
                  "l = 4, weight x^0, above: the feed hardly changes with D and the flux through x = 1 takes it away, but the split depends on the energy weight, so no single cause is read from it. Below: where light rings exist (it depends on the average) and the rates.")
    lo, hi, left, w = 3.2, 3.85, 80, 740
    ta, ha = y + 10, 230
    X, Y = G.axes(svg, left, ta, w, ha, (lo, hi), (0, 3.0), "D", "per unit tau (energy terms over the energy, leak rate)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for pts, col, name in ((feed, c0, "feed (volume terms)"), (flux, c1, "- flux through x = 1"), (leak, c2, "leak K_2_3 of the ray count")):
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{X(d):.1f},{Y(v):.1f}" for d, v in pts if lo <= d <= hi) + '"/>')
        for d, v in pts:
            if lo <= d <= hi:
                G.marker(svg, "circle", X(d), Y(v), col, f"{name}, D {d:g}: {v:.4f}")
    svg.line(X(bal), ta, X(bal), ta + ha, G.INK_SOFT, 1.2)
    svg.text(X(bal) + 6, ta + 14, f"leak = feed, D {bal - shift:.2f}", size=12, fill=G.INK)
    svg.line(X(zero), ta, X(zero), ta + ha, c3, 1.2)
    svg.text(X(zero) + 6, ta + 30, f"largest rate = 0, D {zero:.2f}", size=12, fill=G.INK)
    G.legend(svg, left + 330, ta + 60, [("feed", c0), ("- flux", c1), ("leak K_2_3", c2)])
    names = (("real background (light_rays.py rings)", ring_real[-1], no_ring_real[0]),) + tuple((f"V, average {w}: " + AVG[w], avg[w][0], avg[w][1]) for w in "ABCDEF")
    tr = ta + ha + 40
    G.axes(svg, left, tr, w, 22 * len(names) + 14, (lo, hi), (0, 1), "D", "ring present (bar), none (line)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
    for k, (name, last, first) in enumerate(names):
        yy = tr + 22 + 22 * k
        col = c1 if k == 0 else c0
        svg.line(X(lo), yy, X(last), yy, col, 5)
        svg.line(X(last), yy, X(first), yy, col, 2)
        svg.text(X(lo) + 6, yy - 7, name, size=11, fill=G.INK)
    tb, hb = tr + 22 * len(names) + 80, 250
    X2, Y2 = G.axes(svg, left, tb, w, hb, (lo, hi), (-0.5, 1.2), "D", "leading Re lambda", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(left, Y2(0), left + w, Y2(0), G.INK, 1.2)
    for pts, col, name in ((real, c1, "real, largest over l"), (real4, c3, "real, l = 4"), (fz["i"], c0, "(i) ln c mean, l = 4"), (fz["ii"], c2, "(ii) c and a means, l = 4")):
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(f"{X2(d):.1f},{Y2(v):.1f}" for d, v in pts if lo <= d <= hi) + '"/>')
        for d, v in pts:
            if lo <= d <= hi:
                G.marker(svg, "circle", X2(d), Y2(v), col, f"{name}, D {d:g}: {v:+.4f}")
    G.legend(svg, left + w - 6, tb + 20, [("real, largest over l", c1), ("real, l = 4", c3), ("(i) l = 4", c0), ("(ii) l = 4", c2)])
    h = G.footnote(svg, ["plot_ring_waves_cause.py", "ring_waves_cause_{energy,leak,frozen,birth,avgV,rates}.csv, ring_waves_rates.csv"], None, ["numerical evidence"], tb + hb + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "ring_waves_cause.svg")
    if "--check" in sys.argv:
        with open(out) as fh:
            same = fh.read() == text
        print("ring_waves_cause.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as fh:
        fh.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
