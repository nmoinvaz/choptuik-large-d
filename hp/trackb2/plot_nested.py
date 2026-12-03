#!/usr/bin/env python3
"""#1154, PLAN_XI.md amendment 5 (b): the nested solve on B2's real rows at xi1 0.10 from the ladder starts, against
step 0's plain Newton from the same starts, as one SVG of max|G| against Newton evaluations at D 1000 and 4000.

Reads b2_newton.py's records (NESTED/b2n_D*.json and PLAIN/b2n_D*.json, through plot_stored.rows_of), writes the
SVG and, with --csv, the nested runs' numbers; prints the same numbers as a table. Standard library and
hp/data_graphs.py only.

    python3 plot_nested.py NESTED PLAIN [nested_vs_plain.svg] [--csv=trackb2_nested.csv] [--src=...] [--machine=...]
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, \
    host_specs, legend, marker  # noqa: E402
from plot_stored import pow10, rows_of  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    nested, plain = rows_of(args[0]), rows_of(args[1])
    out = args[2] if len(args) > 2 else "nested_vs_plain.svg"
    print("%-6s %-7s %4s %11s %12s %8s" % ("D", "solve", "nev", "max|G|", "dDelta_lad", "cpu_s"))
    for name, rows in (("nested", nested), ("plain", plain)):
        for r in rows:
            print("%-6d %-7s %4d %11.3e %12.3e %8.1f" % (r["D"], name, r["nev"], r["max_G"], r["dDelta_ladder"],
                                                       r["cpu_s"]))
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(nested[0]))
            w.writeheader()
            w.writerows(nested)
        print("wrote %s" % o["csv"])
    Ds = sorted({r["D"] for r in nested})
    nmax = max(r["nev"] for r in nested)
    lo = min(r["max_G"] for r in nested)
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "B₂'s real rows at ξ₁ 0.10 from #1098's ladder starts: nested levels against plain Newton",
                 "Each outer step of the nested solve re-solves harmonics 3, 5, 7 inside it, and every one is "
                 "accepted at full length; plain Newton stalls after its first step.")
    x, y, w, h = 96, y0 + 8, 600, 330
    ylo = math.floor(math.log10(lo)) - 2
    xm, yl = axes(svg, x, y, w, h, (0, max(nmax, 30) * 1.05), (ylo, -6), "Newton evaluations (each one a full path)",
                  "max|G| (log scale)", xfmt=lambda v: "%d" % v, yfmt=lambda v: pow10(10.0 ** v))
    ym = lambda v: yl(math.log10(v))
    for i, D in enumerate(Ds):
        for rows, dash, shape in ((nested, "", SHAPES[i]), (plain, ' stroke-dasharray="5 4"', "cross")):
            pts = [(r["nev"], r["max_G"]) for r in rows if r["D"] == D]
            svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"%s/>' % (
                " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[i], dash))
            for a, b in pts:
                marker(svg, shape, xm(a), ym(b), SERIES[i], "D %d, %s, evaluation %d: max|G| %.3e" % (
                    D, "nested" if rows is nested else "plain Newton", a, b))
    for i, D in enumerate(Ds):
        start = [r["max_G"] for r in nested if r["D"] == D][0]
        bar = start * 1e-20
        svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="2 3"/>' % (
            x, ym(bar), x + w, ym(bar), SERIES[i]))
    svg.text(x + w - 4, ym([r["max_G"] for r in nested if r["D"] == Ds[0]][0] * 1e-20) - 6,
             "dotted: converged, 10⁻²⁰ of each start", size=11, fill=INK, anchor="end")
    for i, D in enumerate(Ds):
        last = [r for r in nested if r["D"] == D][-1]
        callout(svg, xm(last["nev"]), ym(last["max_G"]), "D %d: %.1e after %d" % (D, last["max_G"], last["nev"]),
                dx=-30 - 40 * i, dy=-40 - 30 * i)
    pl = [r for r in plain if r["D"] == Ds[0]][-1]
    callout(svg, xm(pl["nev"]), ym(pl["max_G"]), "plain Newton stalls", dx=40, dy=-30)
    legend(svg, x + w, y - 10, [("D %d" % D, SERIES[i]) for i, D in enumerate(Ds)])
    better_hint(svg, x, y, w, h, where="right", label="better", reverse=True)
    svg.text(x, y + h + 52, "Solid: nested (the start, the start with harmonics 3–7 solved, then each accepted outer step); "
             "dashed with crosses: step 0's plain Newton from the same starts.", size=10)
    hgt = footnote(svg, [o.get("src", "b2_newton.py, raw I1154-mm5/nested and /stored")], o.get("machine", host_specs()),
                   [], y + h + 64, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
