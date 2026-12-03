#!/usr/bin/env python3
"""#1154, PLAN_XI.md amendment 6 (c): hp's form S at M 8 on the ladder's layout against B2 at M 8, as one SVG: the M 8
Newton runs' max|F| against step (left), and |Delta_8^B2/Delta_8^hp - 1| at each D with t5's two bars and the
mixed-D control (right).

Reads hp8_delta.py's records (DIR/hp8_D*.json), writes the SVG and, with --csv, one row per D; prints the same numbers
as a table. Standard library and hp/data_graphs.py only.

    python3 plot_hp8.py DIR [hp8_vs_b2.svg] [--csv=trackb2_hp8.csv] [--src=...] [--machine=...]
"""
import csv
import glob
import json
import math
import os
import sys
from decimal import Decimal, getcontext

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, \
    host_specs, legend, marker  # noqa: E402
from plot_stored import pow10  # noqa: E402

getcontext().prec = 60


def rel(a, b):
    return float(Decimal(a) / Decimal(b) - 1)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    recs = sorted((json.load(open(p)) for p in glob.glob(os.path.join(args[0], "hp8_D*.json"))), key=lambda r: r["D"])
    out = args[1] if len(args) > 1 else "hp8_vs_b2.svg"
    rows = []
    for r in recs:
        rows.append(dict(D=int(round(r["D"])), M=r["M"], S0_F=r["S0_F"], S0_ctrl_F=r["S0_ctrl_F"],
                         dropped_rel_max=r["dropped_rel_max"], F_start=r["hist"][0]["F"], steps=r["steps"],
                         F_final=r["F_final"], stop=r["stop"], Delta8_hp=r["Delta8_hp"], Delta8_B2=r.get("Delta8_B2", ""),
                         rel_B2=r.get("rel_B2", ""), Delta_ladder=r["Delta_ladder"], rel_ladder=r["rel_ladder"],
                         B2_rel_ladder=rel(r["Delta8_B2"], r["Delta_ladder"]) if r.get("Delta8_B2") else "",
                         est=r["est"], dDelta_kc20=r["disc"]["kc+20"]["dDelta"], dDelta_ks200=r["disc"]["ks+200"]["dDelta"],
                         dDelta_steps_halved=r["disc"]["steps halved"]["dDelta"], wall_s=r["wall_s"]))
    print("%-5s %5s %10s %10s %10s %10s %12s %12s %12s" % ("D", "steps", "S0", "F_start", "F_final", "|rel_B2|",
                                                        "rel_ladder", "B2_rel_lad", "est"))
    for w in rows:
        print("%-5d %5d %10.2e %10.2e %10.2e %10.2e %+12.4e %+12.4e %+12.2e" % (
            w["D"], w["steps"], w["S0_F"], w["F_start"], w["F_final"], abs(w["rel_B2"]), w["rel_ladder"],
            w["B2_rel_ladder"], w["est"]))
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        print("wrote %s" % o["csv"])
    ctl = None
    by = {w["D"]: w for w in rows}
    if 1000 in by and 4000 in by:
        ctl = abs(rel(by[1000]["Delta8_hp"], by[4000]["Delta8_B2"]))
        print("control: |Delta_8^hp(1000)/Delta_8^B2(4000) - 1| = %.3e" % ctl)
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "hp's form S at M 8 on the ladder's layout against B₂ at M 8, at ξ₁ 0.10",
                 "Left: Newton in double-double from each ladder state truncated to M 8. Right: how far the two "
                 "Δ₈ are apart, against t5's bars.")
    pw, ph = 330, 270
    xl, yt = 90, y0 + 8
    nmax = max(w["steps"] for w in rows)
    lo = min(math.log10(h["F"]) for r in recs for h in r["hist"])
    hi = max(math.log10(h["F"]) for r in recs for h in r["hist"])
    xm, ym = axes(svg, xl, yt, pw, ph, (0, nmax + 0.5), (math.floor(lo) - 1, math.ceil(hi) + 1), "Newton step",
                  "max|F| (log scale)", xfmt=lambda v: "%d" % v, yfmt=lambda v: pow10(10.0 ** v))
    for i, r in enumerate(recs):
        pts = [(h["it"], math.log10(h["F"])) for h in r["hist"]]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[i]))
        for (a, b), h in zip(pts, r["hist"]):
            marker(svg, SHAPES[i], xm(a), ym(b), SERIES[i], "D %d, step %d: max|F| %.3e" % (
                int(round(r["D"])), a, h["F"]))
        callout(svg, xm(pts[-1][0]), ym(pts[-1][1]), "D %d: floor %.1e" % (int(round(r["D"])), r["F_final"]),
                dx=-50 - 20 * i, dy=-40 - 34 * i)
    legend(svg, xl + pw, yt - 10, [("D %d" % int(round(r["D"])), SERIES[i]) for i, r in enumerate(recs)])
    better_hint(svg, xl, yt, pw, ph, where="right", label="better", reverse=True)
    xr = xl + pw + 130
    vals = [abs(w["rel_B2"]) for w in rows] + ([ctl] if ctl else [])
    ylo = min(-10, math.floor(math.log10(max(min(vals), 1e-40))) - 1)
    xm2, ym2 = axes(svg, xr, yt, pw, ph, (0.5, len(rows) + 0.5), (ylo, 0), "D",
                    "|Δ₈^B2 / Δ₈^hp − 1| (log scale)", xfmt=lambda v: "", yfmt=lambda v: pow10(10.0 ** v))
    for j, w in enumerate(rows):
        svg.text(xm2(j + 1), yt + ph + 16, "%d" % w["D"], size=11, fill=INK, anchor="middle")
    for v, lab in ((1e-8, "truncation: at most 10⁻⁸"), (1e-6, "differ: at least 10⁻⁶")):
        svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (
            xr, ym2(math.log10(v)), xr + pw, ym2(math.log10(v)), INK_SOFT))
        svg.text(xr + pw - 4, ym2(math.log10(v)) - 6, lab, size=11, fill=INK, anchor="end")
    for j, w in enumerate(rows):
        v = max(abs(w["rel_B2"]), 1e-40)
        marker(svg, SHAPES[j], xm2(j + 1), ym2(math.log10(v)), SERIES[j], "D %d: |Delta_8^B2/Delta_8^hp - 1| %.3e" % (
            w["D"], abs(w["rel_B2"])))
        callout(svg, xm2(j + 1), ym2(math.log10(v)), "%.1e" % abs(w["rel_B2"]), dx=30, dy=30 + 20 * j)
    if ctl:
        marker(svg, "cross", xm2(1), ym2(math.log10(ctl)), SERIES[-1], "control: Delta_8^hp(1000) against "
               "Delta_8^B2(4000): %.3e" % ctl)
        svg.text(xm2(1) + 10, ym2(math.log10(ctl)) + 4, "control (D mixed): %.1e" % ctl, size=10, fill=INK)
    better_hint(svg, xr, yt, pw, ph, where="right", label="closer", reverse=True)
    by0 = yt + ph + 40
    svg.text(xl, by0, "Each run stops when a step cuts max|F| by less than 10×. Δ₈^hp/Δ_ladder − 1: " + ", ".join(
        "%+.3e at D %d" % (w["rel_ladder"], w["D"]) for w in rows) + "; B₂'s: " + ", ".join(
        "%+.3e" % w["B2_rel_ladder"] for w in rows) + ".", size=10)
    hgt = footnote(svg, [o.get("src", "hp8_delta.py, raw I1154-mm5/hp8")], o.get("machine", host_specs()), [],
                   by0 + 12, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
