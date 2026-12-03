#!/usr/bin/env python3
"""#1154 step 0: plain Newton on B2's real rows at xi1 0.10 from the stored ladder starts, as one SVG.

Two panels against the evaluation count: max|G| (left) and Delta_8's distance from the ladder's Delta (right), at
D 1000 and 4000. Reads b2_newton.py's records (DIR/b2n_D*.json), writes the SVG and, with --csv, the numbers; prints
the same numbers as a table. Standard library and hp/data_graphs.py only.

    python3 plot_stored.py DIR [stored_newton.svg] [--csv=trackb2_stored.csv] [--src="..."] [--machine="..."]
"""
import csv
import glob
import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, \
    host_specs, legend, marker  # noqa: E402

SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def pow10(v):
    return "10" + str(int(round(math.log10(v)))).translate(SUP)


def rows_of(d):
    out = []
    for f in sorted(glob.glob(os.path.join(d, "b2n_D*.json"))):
        A = json.load(open(f))["A"]
        seen = set()
        for h in A["hist"]:
            if h["nev"] in seen:
                continue  # the start is logged twice (before and at the first evaluation)
            seen.add(h["nev"])
            out.append(dict(D=A["D"], xi1=A["xi1"], nev=h["nev"], max_G=h["res"], dDelta_ladder=h["dDelta_ladder"],
                            dP_start=h["dP_start"], cpu_s=h["cpu"], stop=A["stop"]))
        if A["nev"] not in seen:  # the stop: the accepted state after the last (rejected) trial evaluation
            f = A["final"]
            out.append(dict(D=A["D"], xi1=A["xi1"], nev=A["nev"], max_G=f["res"], dDelta_ladder=f["dDelta_ladder"],
                            dP_start=f["dP_start"], cpu_s=A["cpu_s"], stop=A["stop"]))
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    rows = rows_of(args[0])
    out = args[1] if len(args) > 1 else "stored_newton.svg"
    print("%-6s %4s %11s %12s %10s %8s" % ("D", "nev", "max|G|", "dDelta_lad", "dP_start", "cpu_s"))
    for r in rows:
        print("%-6d %4d %11.3e %12.3e %10.2e %8.1f" % (r["D"], r["nev"], r["max_G"], r["dDelta_ladder"],
                                                       r["dP_start"], r["cpu_s"]))
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("wrote %s" % o["csv"])
    Ds = sorted({r["D"] for r in rows})
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "Plain Newton on B₂'s real rows at ξ₁ 0.10, started from #1098's ladder states cut to M 8",
                 "One full step cuts max|G| about 3×10⁴; no later full step is accepted, and damped steps barely "
                 "lower |G| while Δ₈ drifts. Neither D reaches the 10⁻²⁰ bar.")
    pw, ph = 330, 280
    # left: max|G|
    xl, yt = 90, y0 + 8
    xm, yl = axes(svg, xl, yt, pw, ph, (0, 31), (-30, -6), "Newton evaluations", "max|G| (log scale)",
                  xfmt=lambda v: "%d" % v, yfmt=lambda v: pow10(10.0 ** v))
    ym = lambda v: yl(math.log10(v))
    for i, D in enumerate(Ds):
        pts = [(r["nev"], r["max_G"]) for r in rows if r["D"] == D]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[i]))
        for a, b in pts:
            marker(svg, SHAPES[i], xm(a), ym(b), SERIES[i], "D %d, evaluation %d: max|G| %.3e" % (D, a, b))
    bar = [r["max_G"] for r in rows if r["D"] == Ds[0] and r["nev"] == 1][0] * 1e-20
    svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (
        xl, ym(bar), xl + pw, ym(bar), INK_SOFT))
    svg.text(xl + pw - 4, ym(bar) - 6, "converged: 10⁻²⁰ of the start (D 10³)", size=11, fill=INK, anchor="end")
    last = [r for r in rows if r["D"] == Ds[0]][-1]
    callout(svg, xm(last["nev"]), ym(last["max_G"]), "stalls: ratio %.1e" % (last["max_G"] / (bar * 1e20)),
            dx=-30, dy=-70)
    l4 = [r for r in rows if r["D"] == Ds[-1]][-1]
    callout(svg, xm(l4["nev"]), ym(l4["max_G"]), "D %d stops: no damped step accepted" % Ds[-1], dx=20, dy=60)
    better_hint(svg, xl, yt, pw, ph, where="right", label="better", reverse=True)
    # right: Delta_8 against the ladder
    xr = xl + pw + 120
    xm2, y4 = axes(svg, xr, yt, pw, ph, (0, 31), (0, 2.5), "Newton evaluations", "(Δ₈/Δ_ladder − 1) × 10⁴",
                   xfmt=lambda v: "%d" % v, yfmt=lambda v: "%g" % v)
    ym2 = lambda v: y4(v * 1e4)
    for lim, lab in ((2e-4, "agreement bar 2×10⁻⁴"),):
        svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1.5" '
                'stroke-dasharray="6 4"/>' % (xr, ym2(lim), xr + pw, ym2(lim), INK_SOFT))
        svg.text(xr + 4, ym2(lim) - 6, lab, size=11, fill=INK)
    for i, D in enumerate(Ds):
        pts = [(r["nev"], r["dDelta_ladder"]) for r in rows if r["D"] == D]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm2(a), ym2(b)) for a, b in pts), SERIES[i]))
        for a, b in pts:
            marker(svg, SHAPES[i], xm2(a), ym2(b), SERIES[i], "D %d, evaluation %d: Δ₈/Δ_ladder − 1 = %.3e" % (
                D, a, b))
    one = [r for r in rows if r["D"] == Ds[0] and r["nev"] == 2][0]
    callout(svg, xm2(2), ym2(one["dDelta_ladder"]), "after the full step: %.1e" % one["dDelta_ladder"], dx=40,
            dy=-40)
    legend(svg, xr + pw, yt - 10, [("D %d" % D, SERIES[i]) for i, D in enumerate(Ds)])
    svg.text(xl, yt + ph + 52, "Accepted states at the evaluations b2_newton.py logs (1, 2, 5, 10, ..., 30, and "
             "the stop). The start is Δ_ladder itself (10⁻⁴⁰ off). Mixed-D control: 4.9×10⁻³ (fires).", size=10)
    hgt = footnote(svg, [o.get("src", "b2_newton.py, raw I1154-mm5/stored/b2n_D*.json")], o.get("machine", host_specs()),
                   ["shared machine: CPU times beside D 50000's far point"] if "machine" in o else [],
                   yt + ph + 64, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
