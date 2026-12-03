#!/usr/bin/env python3
"""How much each of p1's harmonics changes between neighbouring far points, and what is left to D = infinity.

    python3 harmonics_pairs.py STATES_DIR LIMIT.csv OUT.svg

    # the stored figure: the states of harmonics_vs_D.py's run plus D 32000's tail h13 state from dh610's raw clone
    # (I1098-dh610/ladder/D32000/tail), with data/harmonics_vs_D_limit.csv
    python3 harmonics_pairs.py /tmp/hs data/harmonics_vs_D_limit.csv harmonics_pairs.svg

STATES_DIR holds the released states of D 10000, 20000, 32000 and 50000 (release_ls_h<K>_D<D>.npz; only harmonics up to
K are used), LIMIT.csv is harmonics_vs_D.py's D = infinity limit. For each harmonic k it plots |c_k(D_b) - c_k(D_a)| with
c_k = p1's harmonic k times sqrt(n), n = D - 2, for each neighbouring pair, and |c_k(infinity) - c_k(50000)|. The change
between two D is proportional to the change of 1/n between them when c_k is linear in 1/n, so it shrinks as D grows.
"""
import csv
import glob
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import harmonics_vs_D as H  # noqa: E402
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote, legend, marker  # noqa: E402

mp.mp.dps = 160
DS = [10000, 20000, 32000, 50000]


def main():
    sdir, lim_csv, out_svg = sys.argv[1:4]
    c, rel = {}, {}
    for D in DS:
        path = glob.glob(os.path.join(sdir, f"release_ls_h*_D{D}.0000.npz"))[0]
        rel[D] = int(re.search(r"_h(\d+)_", path).group(1))
        parts, meta = H.load(path)
        n = mp.mpf(meta["D_str"]) - 2
        ks = [k for k in range(1, 18, 2) if k <= rel[D] and k not in H.HELD.get(meta["D_str"], ())]
        cc = H.coeffs(parts, int(meta["M"]), ks)
        c[D] = {k: (cc[k][0] * mp.sqrt(n), cc[k][1] * mp.sqrt(n)) for k in ks}
    lim = {int(r["k"]): (mp.mpf(r["a_inf_sqrt_n"]), mp.mpf(r["b_inf_sqrt_n"])) for r in csv.DictReader(open(lim_csv))}
    series = []
    for a, b in zip(DS, DS[1:]):
        du = 1 / mp.mpf(a - 2) - 1 / mp.mpf(b - 2)
        pts = [(k, mp.sqrt((c[b][k][0] - c[a][k][0]) ** 2 + (c[b][k][1] - c[a][k][1]) ** 2)) for k in c[a] if k in c[b]]
        series.append((f"D {a} → {b}", pts, du))
    last = DS[-1]
    du = 1 / mp.mpf(last - 2)
    pts = [(k, mp.sqrt((lim[k][0] - c[last][k][0]) ** 2 + (lim[k][1] - c[last][k][1]) ** 2)) for k in c[last] if k in lim]
    series.append((f"D {last} → ∞", pts, du))
    print("pair              step in 1/n    |dc_k| at k = 1, 5, 9, 13")
    for lab, pts, du in series:
        d = dict(pts)
        print(f"{lab:16s}  {mp.nstr(du, 4):>10}   " + "  ".join(mp.nstr(d[k], 4) for k in (1, 5, 9, 13) if k in d))

    W, H_ = 760, 470
    svg = Svg(W)
    svg.text(16, 24, "How much each harmonic of p1 changes between neighbouring far points", size=15, fill=INK_SOFT,
             weight="bold")
    svg.text(16, 42, "each step is proportional to its step in 1/n, so the change shrinks as D grows and the D = ∞ value "
             "follows", size=11)
    ys = [float(v) for _, pts, _ in series for _, v in pts if v > 0]
    x, y, w, h = 90, 80, 520, 310
    xm, ym = axes(svg, x, y, w, h, (0, 18), (min(ys) / 3, max(ys) * 3, "log"), "harmonic k", "|Δc_k| (√n-scaled)",
                  xfmt=lambda v: f"{v:g}", yfmt=H.p10)
    cols = [SERIES[0], SERIES[1], SERIES[2], SERIES[-1]]
    for (lab, pts, du), col in zip(series, cols):
        dash = ' stroke-dasharray="5 4"' if "∞" in lab else ""
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xm(k):.1f},{ym(float(v)):.1f}" for j, (k, v) in enumerate(pts))
                + f'" fill="none" stroke="{col}" stroke-width="1.6"{dash}/>')
        for k, v in pts:
            marker(svg, "circle", xm(k), ym(float(v)), col, f"{lab}, harmonic {k}: {mp.nstr(v, 4)} (step in 1/n {mp.nstr(du, 3)})")
    for i, ((lab, pts, du), col) in enumerate(zip(series, cols)):
        svg.text(x + w + 14, y + 14 + 18 * i, lab, size=11, fill=col)
        svg.text(x + w + 14, y + 26 + 18 * i + 2, "", size=9)
    svg.text(x + w + 14, y + 14 + 18 * 4 + 6, "D 32000: harmonics", size=10, fill=INK_SOFT)
    svg.text(x + w + 14, y + 14 + 18 * 4 + 20, "to 13 released so far", size=10, fill=INK_SOFT)
    hh = footnote(svg, ["released states at D 10000, 20000 (ladder records), 32000 (dh610 tail h13), 50000 (mm5 tail h17)",
                        "hp/harmonics_pairs.py"], None, [], y + h + 60, "github.com/nmoinvaz/choptuik-large-d")
    open(out_svg, "w").write(svg.finish(max(H_, hh)))


if __name__ == "__main__":
    main()
