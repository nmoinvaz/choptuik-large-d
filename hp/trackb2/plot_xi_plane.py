#!/usr/bin/env python3
"""#1154 (1): B2's paths in the xi plane, the real solution's singular point s near the ray, and where the
monodromy loops (loop_mono.py) stopped, as one SVG.

Reads loop_mono.py's logs in DIR: s and its exponent from the last "located again" of loop_D<D>.log, and each loop's
stopping step (the first step at Newton's cap of 40 that left max|y| infinite or above 10^3, or a residual above
10^-50). xi = x / sqrt(D - 2). Writes the SVG and, with --csv, the points; prints the same numbers as a table.
Standard library and hp/data_graphs.py only.

    python3 plot_xi_plane.py DIR [xi_plane.svg] [--csv=trackb2_xi_singular.csv] [--src="..."] [--machine="..."]
"""
import csv
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import GRID, INK, INK_SOFT, SERIES, SHAPES, Svg, axes, callout, caption, footnote, host_specs, \
    legend, marker  # noqa: E402

PHI = 5 * math.pi / 16  # the ray's argument, phi0/2 with phi0 = 5 pi / 8
ETA = 0.15
NUM = r"\[?([-0-9.e]+)(?: \+/- [0-9.e-]+)?\]?"
CX = re.compile(r"x %s \+ %sj" % (NUM, NUM))
LOC = re.compile(r"located again at %s \+ %sj \(alpha %s \+ %sj" % (NUM, NUM, NUM, NUM))
STEP = re.compile(r"step +(\d+): x %s \+ %sj, max\|y\| ([^,]+), Newton (\d+), unconverged (\S+)" % (NUM, NUM))
# Loops whose stop is drawn, with what each was (amendments 2-4 of PLAN_XI.md)
STOPS = [(1000, "loop_D1000_r120_steps.log", "radius 1.20 loop (amendment 1)"),
         (1000, "loop_D1000_r0556.log", "radius 0.556 loop (amendment 2)"),
         (1000, "loop_D1000_r015_full.log", "full loop of radius 0.15, after 262° (amendment 3)"),
         (4000, "loop_D4000.log", "clockwise half loop of radius 0.30 (amendment 4)")]


def located(path):
    s = None
    for line in open(path):
        m = LOC.search(line)
        if m:
            a = [float(v) for v in m.groups()]
            s = (complex(a[0], a[1]), complex(a[2], a[3]))
    return s


def stop_of(path):
    for line in open(path):
        m = STEP.search(line)
        if not m or int(m.group(5)) < 40:
            continue
        my, un = m.group(4), m.group(6)
        big = my == "inf" or float(my) > 1e3
        if big or (un != "None" and float(un) > 1e-50):
            return int(m.group(1)), complex(float(m.group(2)), float(m.group(3))), my
    return None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    d = args[0]
    out = args[1] if len(args) > 1 else "xi_plane.svg"
    rows = []
    for D in (1000, 4000):
        s, alpha = located(os.path.join(d, "loop_D%d.log" % D))
        rn = math.sqrt(D - 2)
        rows.append(dict(D=D, what="s (Domb-Sykes, order 40)", x_re=s.real, x_im=s.imag, xi_re=s.real / rn,
                         xi_im=s.imag / rn, xi_abs=abs(s) / rn, xi_arg=math.atan2(s.imag, s.real),
                         alpha_re=alpha.real, step="", source="loop_D%d.log" % D))
    for D, f, what in STOPS:
        st = stop_of(os.path.join(d, f))
        if st is None:
            continue
        n, x, my = st
        rn = math.sqrt(D - 2)
        rows.append(dict(D=D, what="stop of the " + what, x_re=x.real, x_im=x.imag, xi_re=x.real / rn,
                         xi_im=x.imag / rn, xi_abs=abs(x) / rn, xi_arg=math.atan2(x.imag, x.real), alpha_re="",
                         step=n, source=f))
    print("%-5s %-58s %9s %9s %8s %7s %6s" % ("D", "point", "Re xi", "Im xi", "|xi|", "arg", "alpha"))
    for r in rows:
        print("%-5d %-58s %9.5f %9.5f %8.5f %7.4f %6s" % (r["D"], r["what"][:58], r["xi_re"], r["xi_im"], r["xi_abs"],
                                                         r["xi_arg"], "%.3f" % r["alpha_re"] if r["alpha_re"] != ""
                                                         else ""))
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("wrote %s" % o["csv"])
    s1 = [complex(r["xi_re"], r["xi_im"]) for r in rows if r["what"].startswith("s ")]
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "B₂'s readout paths in the ξ plane and the real solution's branch point beside the ray",
                 "Left: the paths to ξ₁ 0.10 and 0.2 (ray at arg 5π/16, then an arc to the real axis). Right: the "
                 "box near s, with the loops about s and where each stopped.")
    # left: the quarter plane, equal scales
    xl, yt, sz = 80, y0 + 8, 330
    xm, ym = axes(svg, xl, yt, sz, sz, (0, 0.22), (0, 0.22), "Re ξ  (ξ = x/√(D − 2))", "Im ξ",
                  xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    xc = math.sqrt(0.7 / 998)

    def path_pts(xi1):
        pts, r = [], xc
        while r < xi1:
            r = min(r * (1 + ETA), xi1)
            pts.append((r * math.cos(PHI), r * math.sin(PHI)))
        nseg = math.ceil(PHI / ETA)
        pts += [(xi1 * math.cos(PHI * (1 - k / nseg)), xi1 * math.sin(PHI * (1 - k / nseg))) for k in range(1, nseg + 1)]
        return [(xc * math.cos(PHI), xc * math.sin(PHI))] + pts

    for i, (xi1, dash) in enumerate(((0.10, ""), (0.2, ' stroke-dasharray="7 4"'))):
        pts = path_pts(xi1)
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="2"%s/>' % (
            " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[2 + i], dash))
        svg.text(xm(xi1) + 4, ym(0) - 6, "ξ₁ %s" % ("0.10" if xi1 == 0.10 else "%g" % xi1), size=11, fill=INK)
    for i, z in enumerate(s1):
        marker(svg, SHAPES[i], xm(z.real), ym(z.imag), SERIES[i], "s at D %d: ξ %.5f + %.5fi" % (
            (1000, 4000)[i], z.real, z.imag))
    callout(svg, xm(s1[0].real), ym(s1[0].imag), "s: branch point, |ξ| 0.179", dx=36, dy=-40)
    bx0, bx1, by0, by1 = 0.085, 0.135, 0.100, 0.160
    svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="none" stroke="%s" stroke-width="1"/>' % (
        xm(bx0), ym(by1), xm(bx1) - xm(bx0), ym(by0) - ym(by1), INK_SOFT))
    legend(svg, xl + sz, yt - 10, [("path to ξ₁ 0.10", SERIES[2]), ("path to ξ₁ 0.2", SERIES[3])])
    # right: the box near s, equal scales
    xr, w2 = xl + sz + 110, 300
    h2 = w2 * (by1 - by0) / (bx1 - bx0)
    xm2, ym2 = axes(svg, xr, yt, w2, h2, (bx0, bx1), (by0, by1), "Re ξ", "Im ξ", xfmt=lambda v: "%g" % v,
                    yfmt=lambda v: "%g" % v)
    svg.add('<clipPath id="box"><rect x="%.1f" y="%.1f" width="%.1f" height="%.1f"/></clipPath>' % (xr, yt, w2, h2))
    k = (xm2(1) - xm2(0))
    pts = path_pts(0.2)
    svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="2" stroke-dasharray="7 4" '
            'clip-path="url(#box)"/>' % (" ".join("%.1f,%.1f" % (xm2(a), ym2(b)) for a, b in pts), SERIES[3]))
    # the loops: radius 1.20 and 0.556 about the first estimate of s (D 1000); the half loops about s (both D)
    s0 = complex(3.3325, 4.5731) / math.sqrt(998)
    for rad in (1.20, 0.556):
        svg.add('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="none" stroke="%s" stroke-width="1" '
                'stroke-dasharray="3 3" clip-path="url(#box)"/>' % (xm2(s0.real), ym2(s0.imag),
                                                                     rad / math.sqrt(998) * k, SERIES[0]))
    for i, (z, rad, D) in enumerate(zip(s1, (0.15, 0.30), (1000, 4000))):
        svg.add('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            xm2(z.real), ym2(z.imag), rad / math.sqrt(D - 2) * k, SERIES[i]))
    for i, z in enumerate(s1):
        marker(svg, SHAPES[i], xm2(z.real), ym2(z.imag), SERIES[i], "s at D %d: ξ %.5f + %.5fi, exponent %.3f" % (
            (1000, 4000)[i], z.real, z.imag, [r["alpha_re"] for r in rows if r["what"].startswith("s ")][i]))
    labels = {"loop_D1000_r120_steps.log": ("r 1.20 stops", 14, 26), "loop_D1000_r0556.log": ("r 0.556 stops", 16, 18),
              "loop_D1000_r015_full.log": ("full loop, 262°", -16, -26), "loop_D4000.log": ("cw half stops", 18, -30)}
    for r in rows:
        if r["what"].startswith("s "):
            continue
        i = 0 if r["D"] == 1000 else 1
        z = complex(r["xi_re"], r["xi_im"])
        marker(svg, "cross", xm2(z.real), ym2(z.imag), SERIES[i], "D %d, %s: step %s at ξ %.5f + %.5fi" % (
            r["D"], r["what"], r["step"], z.real, z.imag))
        lab, dx, dy = labels[r["source"]]
        svg.line(xm2(z.real) + (6 if dx > 0 else -6), ym2(z.imag) + (4 if dy > 0 else -4), xm2(z.real) + dx,
                 ym2(z.imag) + dy, GRID)
        svg.text(xm2(z.real) + dx + (2 if dx > 0 else -2), ym2(z.imag) + dy + (10 if dy > 0 else 0), lab, size=10,
                 fill=INK, anchor="start" if dx > 0 else "end")
    legend(svg, xr + w2, yt - 10, [("D 10³", SERIES[0]), ("D 4·10³", SERIES[1])])
    by = int(yt + max(sz, h2) + 52)
    svg.text(xl, by, "Markers: circle, square = s (Domb–Sykes); cross = where a loop stopped (Newton at its cap, y "
             "unbounded). Solid circles: the half loops; dashed: earlier loops of D 10³.", size=10)
    svg.text(xl, by + 14, "D 10³'s half loops differ by m 4.3 (branch point); D 4·10³'s clockwise half stopped at "
             "the antipode, which its counterclockwise half reached with max|y| 9.6.", size=10)
    hgt = footnote(svg, [o.get("src", "loop_mono.py, raw I1154-mm5/stored/loop_*.log")],
                   o.get("machine", host_specs()), [], by + 26, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
