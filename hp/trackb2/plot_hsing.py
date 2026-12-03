#!/usr/bin/env python3
"""#1154 (d), option (1): why B2's path fails at M 16, as one SVG. Left: Newton with a fresh Jacobian at every iterate
from ho_step's own start at M 16's arc steps 20, 22 and 24 (path step 0.075; ho_sing.py --trace_steps, from its log):
it converges quadratically each time, from a start whose residual grows along the arc. Right: the step matrix's
smallest singular value at each diagnosed point, M 8 against M 16: it stays near 0.15, so the matrix is not singular
where ho_step's Newton fails.

Writes the SVG and, with --csv=PREFIX, PREFIX_steps.csv (one row per diagnosed step of every run) and PREFIX_trace.csv
(one row per traced iterate); prints the same numbers. Standard library and hp/data_graphs.py only.

    python3 plot_hsing.py TRACE.log LABEL=RUN.json [LABEL=RUN.json ...] [--out=hsing.svg] [--csv=trackb2_hsing]
        [--radius="LABEL=path_diag.log;LABEL=path_diag.log"] [--src=...] [--machine=...]

--radius also writes PREFIX_radius.csv: path_diag.py --locate's radius of the solution's Taylor series (from the decay
of its coefficients) and the offset of the singularity it points to, at each converged point, with the step's length.
"""
import csv
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, \
    host_specs, legend, marker  # noqa: E402
from plot_stored import pow10  # noqa: E402

TOL = 2.0 ** -262  # ho_step's tolerance at 282 bits, relative to the step's scale


def read_trace(path):
    out = []
    for ln in open(path):
        m = re.match(r"\s+trace of step (\d+), .*max\|G\|/scale ([^;]+); Jacobian at 2\^-141 against 2\^-100: (\S+) ", ln)
        if m:
            out.append(dict(step=int(m.group(1)), res=[float(v) for v in m.group(2).split()],
                            jac_eps=float(m.group(3))))
    return out


def read_radius(path):
    """path_diag.py --locate's readings: [(step, x, |h| of the step, radius from |a| decay, offset |s|)]"""
    out, prev, cur = [], None, None
    for ln in open(path):
        m = re.match(r"step\s+(\d+): x \[(\S+) \+/- \S+\](?: \+ \[(\S+) \+/- \S+\]j)?", ln)
        if m:
            prev, cur = cur, (int(m.group(1)), complex(float(m.group(2)), float(m.group(3) or 0.0)))
        m = re.match(r"\s+nearest singularity from .*radius (\S+) \(\|a\| decay\), offset \|s\| (\S+),", ln)
        if m and cur:
            out.append((cur[0], cur[1], abs(cur[1] - prev[1]) if prev else float("nan"), float(m.group(1)),
                        float(m.group(2))))
    return out


def along(steps, x0, s):
    """distance along the path: |x| on the ray, then x0 times the angle turned from the ray's"""
    a0 = math.atan2(steps[0]["x"][1], steps[0]["x"][0])
    ax = math.hypot(*s["x"])
    return ax if ax < x0 - 1e-3 else x0 + x0 * (a0 - math.atan2(s["x"][1], s["x"][0]))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    tr = read_trace(args[0])
    runs = []
    for a in args[1:]:
        lab, _, p = a.partition("=")
        runs.append((lab, json.load(open(p))))
    x0 = 3.1591
    rows = []
    for lab, r in runs:
        for s in r["steps"]:
            if "check_median" not in s:
                continue
            rows.append(dict(run=lab, M=r["M"], eta=r["eta"], arc_eta=r["arc_eta"], step=s["step"], kind=s["kind"],
                             x_re=s["x"][0], x_im=s["x"][1], newton=s["newton"],
                             unconverged="" if s["unconverged"] is None else s["unconverged"],
                             max_abs_hlam=s["max_abs_hlam"], max_re_hlam=s["max_re_hlam"],
                             max_re_harmonic=s["max_re_harmonic"], sv_min=s["sv_small"][0] if "sv_small" in s else "",
                             sv_max=s.get("sv_large", ""), check_median=s["check_median"],
                             control_median=s["control_median"], check=s["check"]))
    print("%-16s %4s %5s %6s %8s %8s %9s %9s %5s" % ("run", "step", "N", "|hl|", "Re hl", "sv_min", "check", "control",
                                                     ""))
    for w in rows:
        print("%-16s %4d %5d %6.2f %8.2f %8s %9.1e %9.1e %5s" % (
            w["run"], w["step"], w["newton"], w["max_abs_hlam"], w["max_re_hlam"],
            "%.2e" % w["sv_min"] if w["sv_min"] != "" else "-", w["check_median"], w["control_median"], w["check"]))
    for t in tr:
        print("trace step %d: %s; Jacobian difference-step sensitivity %.1e" % (
            t["step"], " ".join("%.1e" % v for v in t["res"]), t["jac_eps"]))
    rad = []
    for a in [v for v in o.get("radius", "").split(";") if v]:
        lab, _, p = a.partition("=")
        for st_, x, hs, R, off in read_radius(p):
            rad.append(dict(run=lab, step=st_, x_re=x.real, x_im=x.imag, step_length=hs, radius=R, offset=off))
            print("radius %s step %d: x %.4f%+.4fi, step length %.4f, radius %.3f (%.1f steps), offset %.3f" % (
                lab, st_, x.real, x.imag, hs, R, R / hs, off))
    if "csv" in o:
        pre = o["csv"]
        if rad:
            with open(pre + "_radius.csv", "w", newline="") as fh:
                wr = csv.DictWriter(fh, fieldnames=list(rad[0]))
                wr.writeheader()
                wr.writerows(rad)
        with open(pre + "_steps.csv", "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        with open(pre + "_trace.csv", "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["step", "iteration", "max_G_over_scale", "jacobian_eps_sensitivity"])
            for t in tr:
                for i, v in enumerate(t["res"]):
                    wr.writerow([t["step"], i, v, t["jac_eps"]])
        print("wrote %s_steps.csv, %s_trace.csv" % (pre, pre))
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "B₂ at M 16: the step matrix stays regular; Newton's start degrades along the arc",
                 "Left: from ho_step's own start, Newton with a fresh Jacobian converges quadratically. Right: the "
                 "step matrix's smallest singular value where ho_step's Newton slows and fails.")
    pw, ph = 320, 270
    xl, yt = 90, y0 + 8
    nmax = max(len(t["res"]) for t in tr) - 1
    lo = math.floor(math.log10(min(min(t["res"]) for t in tr + [dict(res=[TOL])]))) - 2
    xm, ym = axes(svg, xl, yt, pw, ph, (-0.3, nmax + 0.3), (lo, 2), "Newton iteration (fresh Jacobian, full steps)",
                  "max|G| / the step's scale (log)", xfmt=lambda v: "%d" % v, yfmt=lambda v: pow10(10.0 ** v))
    svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="6 4"/>' % (
        xl, ym(math.log10(TOL)), xl + pw, ym(math.log10(TOL)), INK_SOFT))
    svg.text(xl + 4, ym(math.log10(TOL)) - 6, "ho_step's tolerance", size=10, fill=INK)
    for i, t in enumerate(tr):
        pts = [(j, math.log10(max(v, 1e-300))) for j, v in enumerate(t["res"])]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[i]))
        for a, b in pts:
            marker(svg, SHAPES[i], xm(a), ym(b), SERIES[i], "step %d, iteration %d: %.2e" % (t["step"], a, 10 ** b))
    t24 = tr[-1]
    callout(svg, xm(0), ym(math.log10(t24["res"][0])), "step %d starts at %.1f" % (t24["step"], t24["res"][0]),
            dx=40, dy=10)
    for i, t in enumerate(tr):
        legend(svg, xl + pw - 8, yt + 16 + 18 * i, [("arc step %d" % t["step"], SERIES[i])])
    better_hint(svg, xl, yt, pw, ph, where="right", label="better", reverse=True)
    xr = xl + pw + 120
    sv = [(lab, r) for lab, r in runs if any("sv_small" in s for s in r["steps"])]
    pts_all = [(along(r["steps"], x0, s), math.log10(s["sv_small"][0])) for _, r in sv for s in r["steps"]
               if "sv_small" in s]
    xs = [a for a, _ in pts_all]
    xm2, ym2 = axes(svg, xr, yt, pw, ph, (math.floor(min(xs) * 2) / 2, math.ceil(max(xs) * 2) / 2), (-3, 0),
                    "distance along the path (|x|, then the arc)", "the step matrix's smallest singular value",
                    xfmt=lambda v: "%g" % v, yfmt=lambda v: pow10(10.0 ** v))
    svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="6 4"/>' % (
        xm2(x0), yt, xm2(x0), yt + ph, INK_SOFT))
    svg.text(xm2(x0) + 4, yt + 14, "ray | arc", size=10, fill=INK)
    for i, (lab, r) in enumerate(sv):
        col = SERIES[-1] if r["M"] == 8 else SERIES[i]
        ss = [s for s in r["steps"] if "sv_small" in s]
        pts = [(along(r["steps"], x0, s), math.log10(s["sv_small"][0]), s) for s in ss]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm2(a), ym2(b)) for a, b, _ in pts), col))
        for a, b, s in pts:
            marker(svg, SHAPES[i], xm2(a), ym2(b), col, "%s, step %d: smallest singular value %.2e, ho_step's Newton "
                   "%d%s" % (lab, s["step"], 10 ** b, s["newton"], "" if s["unconverged"] is None else
                             ", unconverged %.1e" % s["unconverged"]))
        a, b, s = pts[-1]
        if s["unconverged"] is not None:
            callout(svg, xm2(a), ym2(b), "Newton fails here: %.2f" % 10 ** b, dx=20, dy=40)
    legend(svg, xr + pw, yt + ph - 14, [(lab, SERIES[-1] if r["M"] == 8 else SERIES[i]) for i, (lab, r) in
                                        enumerate(sv)])
    better_hint(svg, xr, yt, pw, ph, where="right", label="regular")
    by0 = yt + ph + 58
    svg.text(xl, by0, "The Jacobian at difference steps 2⁻¹⁴¹ and 2⁻¹⁰⁰ differs by %.0e of its largest entry. ho_step "
             "keeps a Jacobian while steps cut max|G| 10×, for 40 iterations at most." % max(
                 t["jac_eps"] for t in tr), size=10)
    hgt = footnote(svg, [o.get("src", "ho_sing.py; raw I1154-mm5/m16 (hs_*), I1154-mac/hsing")],
                   o.get("machine", host_specs()), [], by0 + 12, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    out = o.get("out", "hsing.svg")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
