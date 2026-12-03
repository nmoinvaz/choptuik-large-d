#!/usr/bin/env python3
"""#1154, PLAN_XI.md amendment 6 (c): hp's form S at M 8 on the ladder's layout, as one SVG: the M 8 Newton runs' max|F|
against step (left), and at D 1000 the exact Jacobian's four smallest singular values against max|F| at each iterate
(right, from hp8_diag.py's log). The two Delta_8 and their gap are in the table and the CSV.

Reads hp8_delta.py's records (DIR/hp8_D*.json), writes the SVG and, with --csv, one row per D; prints the same numbers
as a table. Standard library and hp/data_graphs.py only.

    python3 plot_hp8.py DIR [hp8_vs_b2.svg] [--csv=trackb2_hp8.csv] [--diag=DIR/diag_D1000.log] [--src=...]
        [--machine=...]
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


def diag_sv(path, rec):
    """[(max|F|, four smallest singular values, smallest first)] at the start and after each step, from hp8_diag.py's
    log; the start's max|F| from the run's record"""
    import re
    if not (os.path.exists(path) and rec):
        return []
    F = {0: rec["F_start"]}
    out = []
    for ln in open(path):
        m = re.match(r"step (\d+): max\|F\| (\S+)", ln)
        if m:
            F[int(m.group(1))] = float(m.group(2))
        m = re.match(r"singular values after (\d+) steps: largest \S+; smallest (.*)", ln)
        if m:
            vals = sorted(float(x) for x in m.group(2).split())
            out.append((F[int(m.group(1))], vals))
    return out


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
    y0 = caption(svg, 16, 22, "hp's form S at M 8 on the ladder's layout: Newton stalls, and its Jacobian turns singular",
                 "Left: Newton in double-double from each ladder state truncated to M 8. Right: at D 1000, the "
                 "smallest singular values fall with the residual, so the M 8 solution's Jacobian is singular.")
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
    sv = diag_sv(o.get("diag", os.path.join(args[0], "diag_D1000.log")), by.get(1000))
    if sv:
        xs = [math.log10(f) for f, _ in sv]
        ys = [math.log10(v) for _, vals in sv for v in vals]
        lo2, hi2 = math.floor(min(xs + ys)) - 1, math.ceil(max(xs)) + 1
        xm2, ym2 = axes(svg, xr, yt, pw, ph, (lo2, hi2), (lo2, hi2), "max|F| at the Newton iterate (log scale)",
                        "the Jacobian's smallest singular values", xfmt=lambda v: pow10(10.0 ** v),
                        yfmt=lambda v: pow10(10.0 ** v))
        svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="6 4"/>' % (
            xm2(lo2), ym2(lo2), xm2(hi2), ym2(hi2), INK_SOFT))
        svg.text(xm2(hi2) - 4, ym2(hi2) + 14, "σ = max|F|", size=11, fill=INK, anchor="end")
        for r in range(4):
            pts = [(math.log10(f), math.log10(vals[r])) for f, vals in sv]
            col = SERIES[0] if r < 2 else SERIES[-1]
            svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
                " ".join("%.1f,%.1f" % (xm2(a), ym2(b)) for a, b in pts), col))
            for k, (a, b) in enumerate(pts):
                marker(svg, "circle" if r < 2 else "square", xm2(a), ym2(b), col,
                       "D 1000, after %d steps: singular value %d from the bottom %.2e at max|F| %.2e" % (
                           k, r + 1, 10 ** b, 10 ** a))
        f2, v2 = sv[-1]
        callout(svg, xm2(math.log10(f2)), ym2(math.log10(v2[0])), "harmonic 7 in every field: %.1e" % v2[0],
                dx=40, dy=-30)
        legend(svg, xr + pw, yt - 10, [("two weakest", SERIES[0]), ("next two", SERIES[-1])])
        better_hint(svg, xr, yt, pw, ph, where="right", label="better conditioned")
    by0 = yt + ph + 58
    svg.text(xl, by0, "Each run stops when a step cuts max|F| by less than 10×. Δ₈^hp/Δ_ladder − 1: " + ", ".join(
        "%+.3e at D %d" % (w["rel_ladder"], w["D"]) for w in rows) + "; B₂'s: " + ", ".join(
        "%+.3e" % w["B2_rel_ladder"] for w in rows) + ".", size=10)
    hgt = footnote(svg, [o.get("src", "hp8_delta.py, raw I1154-mm5/hp8")], o.get("machine", host_specs()), [],
                   by0 + 12, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
