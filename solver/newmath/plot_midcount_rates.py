#!/usr/bin/env python3
"""plot_midcount_rates.py [--check] [--mutate=drop]: the growing rates of solutions 2 to 5 against D from 4 to 40 (#1326)

Writes midcount_rates.svg and midcount_rates_all.csv (source, solution, D, re, im, pair: every plotted rate, one row per line, a complex pair as one row)
and prints the same rows as a table. --check compares both with the files on disk and exits 1 on a difference. --mutate=drop leaves the
rates of the flow states out of the files, so that --check must exit 1.

Rates: midcount_rates.csv (the lines every grid has; flow states, Im = phase / half period of the principal branch), rt_modes.csv (kind physical,
the highest M of each D), growth_flow.csv (the 2k - 1 fastest lines, real parts only), large_d_rates_direct.csv (slowest pair and the next
rate), mode_finite_dd.csv (conjugate pairs). Meetings of the slowest pair: large_d_rates_meet.csv.
Im is the imaginary part of the rate, in the units of its real part (per unit of -ln R).
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G
from solution_colors import ramp

KS = (2, 3, 4, 5)
DMAX = 40.0
FIELDS = ["source", "solution", "D", "re", "im", "pair"]
MUT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--mutate="))
SVG = os.path.join(HERE, "midcount_rates.svg")
CSV = os.path.join(HERE, "midcount_rates_all.csv")


def rows(*path):
    with open(os.path.join(HERE, *path)) as f:
        return list(csv.DictReader(f))


def flow_states():
    """one row per line every grid has, from the first grid of each state in G1, G4, G6 order"""
    out, seen = [], {}
    for r in rows("midcount_rates.csv"):
        if r["agreed"] != "1":
            continue
        key = r["solution"], r["D"]
        if seen.setdefault(key, r["grid"]) != r["grid"]:
            continue
        im = abs(float(r["im"]))
        if r["kind"] == "complex":
            if float(r["im"]) < 0:
                continue
            out.append(("flow states", int(r["solution"]), float(r["D"]), float(r["rate"]), im, 1))
        else:
            out.append(("flow states", int(r["solution"]), float(r["D"]), float(r["rate"]), 0.0 if r["kind"] == "real" else im, 0))
    return out


def stored():
    out = []
    best = {}
    for r in rows("..", "rt", "data", "rt_modes.csv"):
        if r["kind"] == "physical" and int(r["solution"]) in KS and float(r["lambda_im"]) >= 0:
            best.setdefault((int(r["solution"]), float(r["D"])), []).append((int(r["M"]), float(r["lambda"]), float(r["lambda_im"])))
    for (k, D), v in best.items():
        top = max(m for m, _, _ in v)
        out += [("rt_modes", k, D, re, im, int(im > 1e-4)) for m, re, im in v if m == top]
    first = {}
    for r in rows("growth_flow.csv"):
        k = int(r["solution"])
        if first.setdefault((k, r["D"]), r["state"]) != r["state"]:
            continue
        if k in KS and int(r["rank"]) <= 2 * k - 1 and float(r["phase"]) >= 0:
            out.append(("growth_flow", k, float(r["D"]), float(r["rate"]), 0.0, 0))
    for r in rows("..", "inner_conv", "data", "large_d_rates_direct.csv"):
        k, D = int(r["solution"]), float(r["D"])
        out.append(("large_d_rates_direct", k, D, float(r["rate1_re"]), abs(float(r["rate1_im"])), int(abs(float(r["rate1_im"])) > 1e-4)))
    by = {}
    for r in rows("..", "inner_conv", "data", "mode_finite_dd.csv"):
        by.setdefault((int(r["solution"]), float(r["D"])), []).append((float(r["Re"]), float(r["Im"])))
    for (k, D), v in by.items():
        out += [("mode_finite_dd", k, D, a, b, 1) for a, b in v if b > 0 and any(abs(a - c) < 1e-9 and abs(b + d) < 1e-9 for c, d in v) and b < 3 and a > 0.3]
    return [r for r in out if r[1] in KS and 4 <= r[2] <= DMAX]


def meetings():
    return {int(r["solution"]): float(r["meeting_D"]) for r in rows("..", "inner_conv", "data", "large_d_rates_meet.csv") if int(r["solution"]) in KS}


def table():
    new = [] if MUT.get("mutate") == "drop" else flow_states()
    return sorted(stored() + new, key=lambda r: (r[1], r[2], r[0], -r[3]))


def csv_text(t):
    lines = [",".join(FIELDS)] + [f"{s},{k},{D:g},{re:.9f},{im:.9f},{p}" for s, k, D, re, im, p in t]
    return "\n".join(lines) + "\n"


def draw(t, meet):
    col = ramp(list(KS))
    svg = G.Svg(1000, surface="#ffffff")
    top = G.caption(svg, 16, 26, "Growing rates of solutions 2 to 5 against D",
                    "Top: real part of every growing rate. Bottom: imaginary part of a complex pair. Filled: flow states of this task; open: stored rates.") + 6
    w, h, gap = 170, 250, 60
    for c, k in enumerate(KS):
        x0 = 64 + c * (w + gap)
        svg.text(x0 + w / 2, top - 6, f"solution {k}, {2 * k - 1} growing modes", size=13, fill=G.INK, anchor="middle", weight=700)
        X, Y = G.axes(svg, x0, top, w, h, (4, DMAX), (0, 4), "dimension D", "growth rate, real part", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        X2, Y2 = G.axes(svg, x0, top + h + 70, w, 110, (4, DMAX), (0, 1.5), "dimension D", "imaginary part", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        m = meet[k]
        for xx, yy, hh in ((X, top, h), (X2, top + h + 70, 110)):
            svg.add(f'<path d="M{xx(m):.1f} {yy:.1f}V{yy + hh:.1f}" stroke="{G.INK_SOFT}" stroke-width="1.2" stroke-dasharray="4 3"/>')
        svg.text(X(m) - 4, top + h - 6, f"meeting {m:g}", size=10.5, fill=G.INK_SOFT, anchor="end")
        for s, kk, D, re, im, pair in t:
            if kk != k:
                continue
            shape = "circle" if s == "flow states" else "diamond"
            tip = f"solution {k}, D {D:g}: {re:.6f}" + (f" +- {im:.6f} i" if pair else "") + f" ({s})"
            if s == "flow states":
                G.marker(svg, shape, X(D), Y(re), col[k], tip)
            else:
                svg.add(f'<g><path d="M{X(D):.1f} {Y(re) - 5:.1f}L{X(D) + 5:.1f} {Y(re):.1f}L{X(D):.1f} {Y(re) + 5:.1f}L{X(D) - 5:.1f} {Y(re):.1f}Z" fill="{G.SURFACE}" stroke="{col[k]}" stroke-width="1.8"/><title>{G.esc(tip)}</title></g>')
            if pair and im < 1.5:
                if s == "flow states":
                    G.marker(svg, shape, X2(D), Y2(im), col[k], tip)
                else:
                    svg.add(f'<g><path d="M{X2(D):.1f} {Y2(im) - 5:.1f}L{X2(D) + 5:.1f} {Y2(im):.1f}L{X2(D):.1f} {Y2(im) + 5:.1f}L{X2(D) - 5:.1f} {Y2(im):.1f}Z" fill="{G.SURFACE}" stroke="{col[k]}" stroke-width="1.8"/><title>{G.esc(tip)}</title></g>')
    bottom = top + h + 70 + 110 + 40
    h2 = G.footnote(svg, ["midcount_rates.csv (flow_period rates)", "rt_modes.csv, growth_flow.csv, large_d_rates_direct.csv, mode_finite_dd.csv", "large_d_rates_meet.csv (dashed)"], None, ["numerical evidence"], bottom + 20, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h2)


def main():
    t = table()
    text, svgtext = csv_text(t), draw(t, meetings())
    print(text, end="")
    if "--check" in sys.argv:
        same = [os.path.exists(p) and open(p).read() == s for p, s in ((CSV, text), (SVG, svgtext))]
        print("midcount_rates_all.csv", "is current" if same[0] else "DIFFERS")
        print("midcount_rates.svg", "is current" if same[1] else "DIFFERS")
        return 0 if all(same) else 1
    for p, s in ((CSV, text), (SVG, svgtext)):
        with open(p, "w") as f:
            f.write(s)
    return 0


if __name__ == "__main__":
    sys.exit(main())
