#!/usr/bin/env python3
"""C5's first Newton step at amendment 15's seeds (#1107, notes/NEG_N.md 2.9), from step_probe.py's records: max|F|
along the step at fractions lam against the linear model, and the linear model's residual against the strong-subspace
cut tau with the step's size relative to the unknowns. Writes negn_probe.csv beside this file and the graph; prints the
table.
    python3 plot_probe.py RAW/I1107-mac/step3/qd/probe [-o probe.svg] [--csv negn_probe.csv]
"""
import argparse
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from data_graphs import (INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend,  # noqa: E402
                         marker)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
SEEDS = (("n39", "n −39.3"), ("n43", "n −43.6"))
BLOCKS = ("P1", "c0", "Mh", "Delta", "W")
COLS = ("seed", "n", "kind", "equil", "tau", "lam", "F0", "F1", "ratio", "lin_res", "held") + \
    tuple("dz_" + b for b in BLOCKS) + tuple("rel_" + b for b in BLOCKS) + ("code", "raw")


def read(path):
    lines = [json.loads(x) for x in open(path) if x.strip()]
    return lines[0], lines[1:]


def rows(probe):
    out = []
    for key, _ in SEEDS:
        for kind, files in (("lam", ["lam_%s.txt" % key]), ("tau", ["lin_%s_%s.txt" % (key, q) for q in
                                                                    ("none", "rows", "both")])):
            for f in files:
                head, recs = read(os.path.join(probe, f))
                for r in recs:
                    row = dict(seed=key, n="%.4f" % (1 / head["e"]), kind=kind, equil=head["equil"], tau=r["tau"],
                               lam=r.get("lam", ""), F0=head["F"], F1=r.get("F1", ""), ratio=r.get("ratio", ""),
                               lin_res=r["lin_res"], held=r["held"], code=head["code"],
                               raw="I1107-mac/step3/qd/probe/" + f)
                    for b in BLOCKS:
                        row["dz_" + b] = "%.3e" % r["dz"][b]
                        row["rel_" + b] = "%.3e" % (r["dz"][b] / head["z"][b])
                    out.append(row)
    return out


def lg(v):
    return math.log10(max(abs(v), 1e-300))


def dec(v):
    return f"1e{int(round(v))}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("probe")
    ap.add_argument("-o", default="probe.svg")
    ap.add_argument("--csv", default=os.path.join(HERE, "negn_probe.csv"))
    a = ap.parse_args()
    rs = rows(a.probe)
    with open(a.csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rs)
    W, X, PW, PH = 780, 86, 560, 240
    svg = Svg(W)
    y0 = caption(svg, 16, 22, "C5's first Newton step from amendment 15's seeds",
                 "top: the change of max|F| along the step (cut 1e-14), against the linear model's fall; "
                 "bottom: what the linear model leaves")
    cols = {key: SERIES[i] for i, (key, _) in enumerate(SEEDS)}
    lam = [r for r in rs if r["kind"] == "lam"]
    xm0, ym0 = axes(svg, X, y0 + 10, PW, PH, (-10, -2), (-11, 3), "fraction of the step taken (log₁₀)",
                    "|Δ max|F|| / max|F| at the start (log₁₀)", xfmt=dec, yfmt=dec)
    xm, ym = (lambda v: xm0(lg(v))), (lambda v: ym0(lg(v)))
    pts = " ".join(f"{xm(v):.1f},{ym(v):.1f}" for v in (1e-10, 1e-2))
    svg.add(f'<polyline points="{pts}" fill="none" stroke="{INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
    svg.text(xm(1e-5) + 4, ym(1e-5) + 16, "linear model: falls by the fraction", size=10, fill=INK_SOFT)
    for key, name in SEEDS:
        p = [r for r in lam if r["seed"] == key]
        for r in p:
            ch = r["ratio"] - 1.0
            top = not math.isfinite(ch) or ch > 1e3
            y = ym(1e3) if top else ym(abs(ch))
            shape = "triangle" if ch > 0 else "triangle-down"
            marker(svg, shape, xm(r["lam"]), y, cols[key],
                   f"{name}: fraction {r['lam']:g}, max|F| {r['F1']:.6e} from {r['F0']:.6e} "
                   f"({'overflow' if not math.isfinite(r['F1']) or r['F1'] > 1e300 else 'ratio %.10f' % r['ratio']})")
    r39 = [r for r in lam if r["seed"] == "n39" and r["lam"] == 1e-8]
    if r39:
        callout(svg, xm(1e-8), ym(abs(r39[0]["ratio"] - 1)), "n −39.3: rises from 1e-8 up", dx=36, dy=-34)
    r43 = [r for r in lam if r["seed"] == "n43" and r["lam"] == 1e-2]
    if r43:
        callout(svg, xm(1e-2), ym(min(abs(r43[0]["ratio"] - 1), 1e3)),
                "at 1e-2: n −43.6 ×%.0f, n −39.3 overflows" % r43[0]["ratio"], dx=-30, dy=30)
    legend(svg, X + PW, y0 + 2, [(f"{name} (▲ rises, ▼ falls)", cols[key]) for key, name in SEEDS])

    y1 = y0 + 10 + PH + 64
    tau = [r for r in rs if r["kind"] == "tau" and r["equil"] == "none"]
    xt0, yt0 = axes(svg, X, y1, PW, PH * 0.8, (-16, -2), (-4, 0), "strong-subspace cut τ (s ≥ τ s_max, no scaling; "
                    "log₁₀)", "max|J dz + F| / max|F| (log₁₀)", xfmt=dec, yfmt=dec)
    xt, yt = (lambda v: xt0(lg(v))), (lambda v: yt0(lg(v)))
    svg.add(f'<line x1="{xt(1e-14):.1f}" y1="{y1:.1f}" x2="{xt(1e-14):.1f}" y2="{y1 + PH * 0.8:.1f}" '
            f'stroke="{INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
    svg.text(xt(1e-14) + 4, y1 + 12, "C5's cut", size=10, fill=INK_SOFT)
    for key, name in SEEDS:
        p = [r for r in tau if r["seed"] == key]
        line = " ".join(f"{xt(r['tau']):.1f},{yt(r['lin_res'] / r['F0']):.1f}" for r in p)
        svg.add(f'<polyline points="{line}" fill="none" stroke="{cols[key]}" stroke-width="1.5" opacity="0.6"/>')
        for r in p:
            rel = ", ".join(f"{b} {float(r['rel_' + b]):.0%}" for b in BLOCKS)
            marker(svg, "circle" if key == "n39" else "square", xt(r["tau"]), yt(r["lin_res"] / r["F0"]), cols[key],
                   f"{name}: τ {r['tau']:g}, {r['held']} held, linear residual {r['lin_res']:.2e}; step / unknowns: "
                   f"{rel}")
    c = [r for r in tau if r["seed"] == "n39" and r["tau"] == 1e-14]
    if c:
        r = c[0]
        callout(svg, xt(1e-14), yt(r["lin_res"] / r["F0"]),
                f"step: M_h {float(r['rel_Mh']):.0%}, Δ {float(r['rel_Delta']):.0%} of their size", dx=40, dy=30)
    better_hint(svg, X, y1, PW, PH * 0.8, where="right", label="better", reverse=True)
    codes = sorted({r["code"] for r in rs})
    srcs = ["raw I1107-mac/step3/qd/probe", "step_probe.py " + ", ".join(codes), "hp/i1107/plot_probe.py"]
    height = footnote(svg, srcs, "MacBook (Apple silicon)", [], y1 + PH * 0.8 + 50, REPO)
    open(a.o, "w").write(svg.finish(round(height)))
    print("wrote", a.o, "and", a.csv)
    print("| seed | fraction | max\\|F\\| | ratio to the start |")
    print("|---|---|---|---|")
    for r in lam:
        print(f"| {r['seed']} | {r['lam']:g} | {r['F1']:.6e} | {r['ratio']:.10f} |")
    print("\n| seed | τ | held | linear residual | " + " | ".join(f"step/{b}" for b in BLOCKS) + " |")
    print("|---|---|---|---|" + "---|" * len(BLOCKS))
    for r in tau:
        print(f"| {r['seed']} | {r['tau']:g} | {r['held']} | {r['lin_res']:.2e} | " +
              " | ".join(f"{float(r['rel_' + b]):.1e}" for b in BLOCKS) + " |")


if __name__ == "__main__":
    main()
