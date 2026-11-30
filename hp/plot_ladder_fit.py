#!/usr/bin/env python3
"""#1098: the ladder's approach to Delta_inf and each point's leave-one-out residual, as one SVG (two panels).

Reads data/ladder_fit_real.json (ladder_fit.py real --out, with check_resid and check_loo) and writes
ladder_fit.svg; prints the same numbers as a table. Standard library and data_graphs.py only.

    cd hp && python3 plot_ladder_fit.py [data/ladder_fit_real.json] [ladder_fit.svg]
"""
import json
import subprocess
import sys
from decimal import Decimal, getcontext

from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, marker

getcontext().prec = 40
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(v):
    """10^e or m×10^e for a log tick."""
    e = 0
    while abs(v) >= 10 * 10 ** e:
        e += 1
    while abs(v) < 10 ** e:
        e -= 1
    m = round(v / 10 ** e)
    return ("10" if m == 1 else f"{m}×10") + str(e).translate(SUP)


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "data/ladder_fit_real.json"
    out = sys.argv[2] if len(sys.argv) > 2 else "ladder_fit.svg"
    d = json.load(open(src))
    dinf = Decimal(d["Delta_inf"])
    rows = []
    for k, p in d["points"].items():
        D = float(k)
        rows.append(dict(D=D, dd=float(Decimal(p["Delta"]) - dinf), sigma=p["sigma"],
                         resid=d["check_resid"]["%g" % D], loo=d["check_loo"].get("%s" % k)))
    rows.sort(key=lambda r: r["D"])
    print(f"Delta_inf = {d['Delta_inf']} (central fit {d['central'][0]}, K {d['central'][2]}; raw {d['raw_commit']})")
    print("%8s  %-12s  %-9s  %-11s  %s" % ("D", "Delta-Dinf", "sigma", "fit-data/s", "leave-one-out z"))
    for r in rows:
        print("%8g  %.6e  %.2e  %+.4f      %s" % (r["D"], r["dd"], r["sigma"], r["resid"],
                                                  "-" if r["loo"] is None else "%+.3f" % r["loo"]))

    svg = Svg(720)
    blue, last = SERIES[0], SERIES[1]
    newest = rows[-1]
    x0, w = 96, 580
    y = caption(svg, 16, 24, "Δ − Δ∞ against D, the 21 full solves (log–log)",
                f"Δ∞ = {d['Delta_inf'][:22]} from the ladder's fit rule; each Δ to about 10⁻²⁵")
    h1 = 250
    xm, ym = axes(svg, x0, y, w, h1, (200, 30000, "log"), (3e-4, 6e-2, "log"), "dimension D",
                  "Δ(D) − Δ∞", xfmt=lambda v: "%g" % v, yfmt=sci)
    pts = [(xm(r["D"]), ym(r["dd"])) for r in rows]
    svg.add('<polyline fill="none" stroke="%s" stroke-width="1.5" points="%s"/>' % (
        INK_SOFT, " ".join("%.1f,%.1f" % p for p in pts)))
    for r, (px, py) in zip(rows[:-1], pts[:-1]):
        marker(svg, "circle", px, py, blue, "D %g: Δ − Δ∞ = %.6e, σ %.1e" % (r["D"], r["dd"], r["sigma"]))
    px, py = pts[-1]
    marker(svg, "diamond", px, py, last, "D %g: Δ − Δ∞ = %.6e, σ %.1e" % (newest["D"], newest["dd"], newest["sigma"]))
    callout(svg, px, py, "D 20000, newest", dx=-36, dy=14)
    svg.text(x0 + 10, y + h1 - 12, "line: the rule's central fit (degree %d in 1/D)" % d["central"][2], size=11,
             fill=INK_SOFT)

    y2 = y + h1 + 56
    y2 = caption(svg, 16, y2, "Each point predicted by the rule run without it",
                 "(Δ − prediction) / sd, sd with the point's σ, the prediction's error and its next-degree change; "
                 "alarm at |z| > 10")
    h2 = 120
    xm2, ym2 = axes(svg, x0, y2, w, h2, (200, 30000, "log"), (-1, 1), "dimension D",
                    "z (sd)", xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    svg.line(x0, ym2(0), x0 + w, ym2(0), INK_SOFT)
    for r in rows:
        if r["loo"] is None:
            continue
        c, shape = (last, "diamond") if r is newest else (blue, "circle")
        marker(svg, shape, xm2(r["D"]), ym2(r["loo"]), c, "D %g: z = %+.3f" % (r["D"], r["loo"]))
    worst = max(rows, key=lambda r: abs(r["loo"] or 0))
    callout(svg, xm2(worst["D"]), ym2(worst["loo"]), "largest |z| %.2f" % abs(worst["loo"]), dx=34,
            dy=26 if worst["loo"] < 0 else -26)
    try:
        head = subprocess.check_output(["git", "rev-parse", "--short=8", "HEAD"], text=True).strip()
    except (subprocess.SubprocessError, OSError):
        head = "unknown"
    height = footnote(svg, ["ladder_fit.py real (main %s)" % head,
                            "records: raw I1098-mac-a/ladder_records at %s" % d["raw_commit"]],
                      "", [], y2 + h2 + 44, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(height))
    print("wrote " + out)


if __name__ == "__main__":
    main()
