#!/usr/bin/env python3
"""#1154 gate 1: the epsilon predictor's error per solve against epsilon = 1/n, for the stored start and for an exact
start's best schedule, beside the level and plain bars, as one SVG. With --csv it also writes trackb2_gate1.csv.

Reads gate1_eps.py's JSON and recomputes the schedule's per-solve errors with gate1_eps.schedule; prints the same
numbers as a table. Standard library, mpmath (through gate1_eps) and hp/data_graphs.py.

    python3 plot_gate1.py GATE1.json [gate1_errors.svg] [--csv] [--src="gate1_eps.py <commit>"]
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, \
    legend, marker  # noqa: E402

import gate1_eps as G  # noqa: E402

SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    g = json.load(open(args[0]))
    out = args[1] if len(args) > 1 else "gate1_errors.svg"
    lv, pl = g["level_bar"], g["plain_bar"]
    bars = (math.log10(lv), math.log10(pl))
    fr, st = g["fit"], g["start"]
    la = G.envelope(fr["c"], fr["R"])
    best = g["exact_start"]["best"]
    sch, _ = G.schedule(best["eps_s"], best["r"], best["p"], G.taylor(0.0, 0.0, 0.0, st["a3"]), la, bars)
    ET = G.taylor(st["eps0"], st["d1"], st["d2"], st["a3"])
    print("%-5s %12s %14s %10s" % ("kind", "eps", "log10 error", "evals"))
    for e, lg, kind in sch:
        print("%-5s %12.3e %14.2f %10d" % (kind, e, lg, 3 if lg <= bars[1] else 150))
    if "csv" in o:
        rows = [dict(quantity=k, value=v) for k, v in (
            ("ladder points", g["points"]), ("fit K", fr["K"]), ("fit max residual/err", "%.3f" % fr["resid_over_err"]),
            ("envelope c", "%.4e" % fr["c"]), ("envelope R", "%.4e" % fr["R"]),
            ("a1 relative", "%.6e" % fr["rel"][1]), ("a2 relative", "%.6e" % fr["rel"][2]),
            ("level bar", "%.4e" % lv), ("plain bar", "%.4e" % pl),
            ("stored eps0", "%.1e" % st["eps0"]), ("stored |dDelta1| relative", "%.4e" % st["d1"]),
            ("stored |dDelta2| relative", "%.4e" % st["d2"]), ("|a3| envelope", "%.4e" % st["a3"]),
            ("gate 1 (stored start) feasible", int(g["gate1"]["feasible"])),
            ("exact start feasible", int(g["exact_start"]["feasible"])),
            ("exact start eps_s", "%.4e" % best["eps_s"]), ("exact start r", "%.4f" % best["r"]),
            ("exact start p", best["p"]), ("exact start steps", best["steps"]),
            ("exact start evaluations", best["evaluations"]),
            ("exact start cpu days", "%.3f" % (best["cpu_s"] / 86400)),
            ("exact start nested steps", best["nested"]),
            ("largest eps0 that passes", "%.3e" % g["largest_eps0"] if g["largest_eps0"] else ""),
            ("largest |dDelta1| that passes", "%.3e" % g["largest_d1"] if g["largest_d1"] else ""),
            ("controls as registered", int(g["controls_ok"])))]
        with open(os.path.join(HERE, "trackb2_gate1.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["quantity", "value"])
            w.writeheader()
            w.writerows(rows)
    svg = Svg(760)
    y0 = caption(svg, 16, 22, "Gate 1: the ε predictor's error per solve against ε = 1/n, B2 at M 8",
                 "Relative error in Δ of each solve's starting guess; a solve below the plain bar takes 3 evaluations,"
                 " below only the level bar 150.")
    x, y, w, h = 96, y0 + 8, 560, 330
    xs = [e for e, _, _ in sch]
    xlo, xhi = 10 ** math.floor(math.log10(min(xs))), 1e-2
    ylo = 20 * math.floor(min(lg for _, lg, _ in sch) / 20)
    xl, ym = axes(svg, x, y, w, h, (math.log10(xlo), math.log10(xhi)), (ylo, 0), "ε = 1/n (D 1000 at ε ≈ 10⁻³)",
                  "log₁₀ predictor error (relative)",
                  xfmt=lambda v: "10" + str(round(v)).translate(SUP), yfmt=lambda v: "%d" % v)
    xm = lambda v: xl(math.log10(v))
    for val, name in ((lv, "level bar"), (pl, "plain bar")):
        py = ym(math.log10(val))
        svg.add(f'<line x1="{x}" y1="{py:.1f}" x2="{x + w}" y2="{py:.1f}" stroke="{INK_SOFT}" stroke-width="1.5" '
                f'stroke-dasharray="6 4"/>')
        svg.text(x + 6, py - 6, "%s %s" % (name, "%.1e" % val), size=11, fill=INK)
    pts = [(e, math.log10(ET(e))) for e in [xlo * 10 ** (k / 4) for k in range(int(4 * math.log10(xhi / xlo)) + 1)]]
    svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="2"/>' % (
        " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts), SERIES[1]))
    for e, lg, kind in sch:
        marker(svg, "circle" if kind == "seed" else "diamond", xm(e), ym(lg), SERIES[0],
               "%s at ε %.2e: 10^%.1f" % (kind, e, lg))
    callout(svg, xm(1e-12), ym(math.log10(ET(1e-12))), "stored start: ε₀ = 2×10⁻⁵ alone fails", dx=-90, dy=175)
    nested = [(e, lg) for e, lg, k in sch if lg > bars[1]]
    if nested:
        callout(svg, xm(nested[0][0]), ym(nested[0][1]), "%d nested solves" % len(nested), dx=-40, dy=40)
    legend(svg, x + w, y - 10, [("stored start E_T(ε)", SERIES[1]),
                                ("exact start, best schedule", SERIES[0])])
    better_hint(svg, x, y, w, h, where="right", label="smaller", reverse=True)
    svg.text(x, y + h + 52, "circle: Taylor seed;  diamond: order-%d extrapolation step, r %.2f;  %d solves, %.2f days "
             "of CPU" % (best["p"], best["r"], best["steps"], best["cpu_s"] / 86400), size=10)
    hgt = footnote(svg, [o.get("src", "gate1_eps.py")], host_specs(), [], y + h + 64,
                   repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
