#!/usr/bin/env python3
"""#1154 (d): does B2's Delta_M converge in M? One SVG for the estimate: the D 1000 ladder state's harmonic amplitudes
(left, from m_decay.py's output), with the first harmonic that M 8 and M 16 drop, and the Newton iterations of each
Hermite-Obreshkov step along B2's path at M 8 and M 16 (right, from path_diag.py's logs), against the distance along the
path (|x| on the ray, then x0 times the angle turned on the arc).

Writes the SVG and, with --csv=PREFIX, PREFIX_decay.csv (field, harmonic, amplitude), PREFIX_predict.csv (M, tail,
predicted offsets) and PREFIX_path.csv (one row per path step); prints the same numbers. Standard library and
hp/data_graphs.py only.

    python3 plot_m16.py DECAY.txt LABEL=PATH.log [LABEL=PATH.log ...] [--out=m16.svg] [--csv=trackb2_m16]
        [--fail=LABEL] [--src=...] [--machine=...]
"""
import csv
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, \
    host_specs, legend, marker  # noqa: E402
from plot_stored import pow10  # noqa: E402

FIELDS = ("p1", "c0", "mh")


def read_decay(path):
    amp, pred = {}, []
    for ln in open(path):
        m = re.match(r"\s+(\w+)\s+(h\d+ .*)$", ln)
        if m and m.group(1) in ("p1", "c0", "n0p", "n2p", "n4p", "n4m", "n4c", "mh"):
            amp[m.group(1)] = [(int(h), float(a)) for h, a in re.findall(r"h(\d+) (\S+)", m.group(2))]
        m = re.match(r"\s+M\s+(\d+): tail (\S+) \((\w+)\); tail\(M\)/tail\(8\) (\S+); predicted off\(M\) (\S+) \[(\S+)\]; "
                     r"fall from M 8 (\d+)x", ln)
        if m:
            pred.append(dict(M=int(m.group(1)), tail=float(m.group(2)), tail_field=m.group(3),
                             tail_ratio=float(m.group(4)), off_linear=float(m.group(5)), off_square=float(m.group(6)),
                             fall_linear=float(m.group(7))))
    return amp, pred


def read_path(path):
    """[(step, |x|, arg x, Newton iterations, unconverged)] and the header's M, eta, x0"""
    M, eta, steps = 8, None, []
    for ln in open(path):
        m = re.match(r"D \d+, (?:M (\d+), )?xi1 \S+ .* x0 (\S+), eta (\S+), k", ln)
        if m:
            M, x0, eta = int(m.group(1) or 8), float(m.group(2)), float(m.group(3))
        m = re.match(r"step\s+(\d+): x \[(\S+) \+/- \S+\](?: \+ \[(\S+) \+/- \S+\]j)? \|x\| (\S+),.* Newton (\d+), "
                     r"halvings \d+, unconverged (\S+)", ln)
        if m:
            re_, im = float(m.group(2)), float(m.group(3) or 0.0)
            un = None if m.group(6) == "None" else float(m.group(6))
            steps.append((int(m.group(1)), float(m.group(4)), math.atan2(im, re_), int(m.group(5)), un))
    return dict(M=M, eta=eta, x0=x0, steps=steps)


def along(p, absx, arg):
    """distance along the path: |x| on the ray, then x0 times the angle turned from the ray's"""
    a0 = p["steps"][0][2]
    return absx if absx < p["x0"] - 1e-3 else p["x0"] + p["x0"] * (a0 - arg)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    amp, pred = read_decay(args[0])
    runs = []
    for a in args[1:]:
        lab, _, p = a.partition("=")
        runs.append((lab, read_path(p)))
    print("predicted offset of Delta_M/Delta_ladder - 1 from M 8's -6.42e-5:")
    for r in pred:
        print("  M %2d: tail %.2e (%s), ratio %.2e; linear %+.2e, square %+.2e; fall %.0fx" % (
            r["M"], r["tail"], r["tail_field"], r["tail_ratio"], r["off_linear"], r["off_square"], r["fall_linear"]))
    rows = []
    for lab, p in runs:
        for s, ax, ag, n, un in p["steps"]:
            rows.append(dict(run=lab, M=p["M"], eta=p["eta"], step=s, abs_x=ax, arg_x=round(ag, 6),
                             along=round(along(p, ax, ag), 6), newton=n, unconverged="" if un is None else un))
        print("%s: M %d, eta %s, %d steps; Newton per step %s" % (lab, p["M"], p["eta"], len(p["steps"]),
                                                                  " ".join(str(s[3]) for s in p["steps"])))
    if "csv" in o:
        pre = o["csv"]
        with open(pre + "_decay.csv", "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["field", "harmonic", "amplitude"])
            for f, hs in amp.items():
                for h, a in hs:
                    wr.writerow([f, h, a])
        for nm, data in (("_predict.csv", pred), ("_path.csv", rows)):
            with open(pre + nm, "w", newline="") as fh:
                wr = csv.DictWriter(fh, fieldnames=list(data[0]))
                wr.writeheader()
                wr.writerows(data)
        print("wrote %s_decay.csv, %s_predict.csv, %s_path.csv" % (pre, pre, pre))
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "B₂ at M 16: the truncation predicts a tiny offset, but the path cannot be carried",
                 "Left: the D 1000 ladder state's harmonics fall about 15× per odd harmonic. Right: on the arc, B₂'s "
                 "path steps at M 16 need ever more Newton iterations, then turn singular.")
    pw, ph = 320, 270
    xl, yt = 90, y0 + 8
    hmax = max(h for hs in amp.values() for h, _ in hs)
    vals = [math.log10(a) for f in FIELDS for _, a in amp[f] if a > 1e-30]
    xm, ym = axes(svg, xl, yt, pw, ph, (-0.5, hmax + 0.5), (math.floor(min(vals)) - 1, 1), "harmonic",
                  "amplitude / the field's largest value (log)", xfmt=lambda v: "%d" % v,
                  yfmt=lambda v: pow10(10.0 ** v))
    for cut, lab in ((9, "M 8 drops h ≥ 9"), (17, "M 16 drops h ≥ 17")):
        svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="6 4"/>' % (
            xm(cut - 0.5), yt, xm(cut - 0.5), yt + ph, INK_SOFT))
        svg.text(xm(cut - 0.5) + 4, yt + 14, lab, size=10, fill=INK)
    for i, f in enumerate(FIELDS):
        pts = [(h, math.log10(a)) for h, a in amp[f] if a > 1e-30]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[i]))
        for h, b in pts:
            marker(svg, SHAPES[i], xm(h), ym(b), SERIES[i], "%s, harmonic %d: %.2e" % (f, h, 10 ** b))
    p1 = dict(amp["p1"])
    callout(svg, xm(9), ym(math.log10(p1[9])), "M 8's largest drop %.1e" % p1[9], dx=40, dy=-30)
    callout(svg, xm(17), ym(math.log10(p1[17])), "M 16's %.1e" % p1[17], dx=30, dy=-40)
    legend(svg, xl + 170, yt + ph - 14, [(f, SERIES[i]) for i, f in enumerate(FIELDS)])
    better_hint(svg, xl, yt, pw, ph, where="right", label="smaller", reverse=True)
    xr = xl + pw + 120
    smax = max(along(p, s[1], s[2]) for _, p in runs for s in p["steps"])
    nmax = max(s[3] for _, p in runs for s in p["steps"])
    xm2, ym2 = axes(svg, xr, yt, pw, ph, (0.5, math.ceil(smax + 0.5)), (0, nmax + 5),
                    "distance along the path (|x|, then the arc)", "Newton iterations per path step",
                    xfmt=lambda v: "%g" % v, yfmt=lambda v: "%d" % v)
    x0 = runs[0][1]["x0"]
    svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="6 4"/>' % (
        xm2(x0), yt, xm2(x0), yt + ph, INK_SOFT))
    svg.text(xm2(x0) + 4, yt + 14, "ray | arc", size=10, fill=INK)
    for i, (lab, p) in enumerate(runs):
        col = SERIES[-1] if p["M"] == 8 else SERIES[i]
        pts = [(along(p, s[1], s[2]), s[3], s[4]) for s in p["steps"]]
        svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
            " ".join("%.1f,%.1f" % (xm2(a), ym2(b)) for a, b, _ in pts), col))
        for (a, b, un), s in zip(pts, p["steps"]):
            marker(svg, SHAPES[i], xm2(a), ym2(b), col, "%s, step %d at %.3f: %d Newton iterations%s" % (
                lab, s[0], a, b, "" if un is None else ", unconverged %.2e" % un))
        a, b, un = pts[-1]
        if un is not None:
            right = a >= max(along(r, r["steps"][-1][1], r["steps"][-1][2]) for _, r in runs
                             if r["steps"][-1][4] is not None) - 1e-9
            callout(svg, xm2(a), ym2(b), "residual %.2g" % un, dx=24 if right else -24,
                    dy=16 if right else 20)
    for i, (lab, p) in enumerate(runs):
        legend(svg, xr + 150, ym2(24) + 18 * i, [(lab, SERIES[-1] if p["M"] == 8 else SERIES[i])])
    better_hint(svg, xr, yt, pw, ph, where="right", label="cheaper", reverse=True)
    by0 = yt + ph + 58
    p16 = [r for r in pred if r["M"] == 16]
    if p16:
        svg.text(xl, by0, "Predicted Δ₁₆/Δ_ladder − 1 from M 8's −6.42·10⁻⁵: %+.1e if the offset scales with the "
                 "largest dropped amplitude, %+.1e with its square." % (p16[0]["off_linear"], p16[0]["off_square"]),
                 size=10)
    if "fail" in o:
        svg.text(xl, by0 + 14, o["fail"], size=10)
    hgt = footnote(svg, [o.get("src", "m_decay.py, path_diag.py; raw I1154-mac/verdicts, I1154-mm5/m16")],
                   o.get("machine", host_specs()), [], by0 + 26, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    out = o.get("out", "m16.svg")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
