#!/usr/bin/env python3
"""p1's harmonics against D from released form-S states (#1098's ladder records and far points): how each harmonic
changes as D grows, and whether that change is linear in 1/n (n = D - 2), so that its D -> infinity limit follows.

    python3 harmonics_vs_D.py STATES_DIR OUT.csv OUT.svg [--kmax=17]

    # the stored run (hp/data/harmonics_vs_D.csv, _limit.csv): the 22 ladder records' final states from the raw-data
    # clone beside the checkout, and D 50000's tail h17 state (I1098-mm5/ladder/D50000/tail), copied into one folder:
    mkdir -p /tmp/hs && for f in $(git -C ../../choptuik-large-d-raw ls-tree -r --name-only origin/main I1098-mac-a/ladder_records | grep 'release_ls_h.*npz$'); do git -C ../../choptuik-large-d-raw show origin/main:$f > /tmp/hs/$(basename $f); done
    python3 harmonics_vs_D.py /tmp/hs data/harmonics_vs_D.csv harmonics_vs_D.svg

STATES_DIR holds release_ls_h<K>_D<D>.npz states (the raw-data repository's I1098-mac-a/ladder_records/D*/ and the far
points' tail folders). A state named h<K> has harmonics up to K released; higher ones are held and are not used. Each
harmonic's cos/sin coefficients (a_k, b_k) of the centre field p1 are taken from its half-grid samples, all eight parts
summed at 160 digits (pinning.band_coeffs's sums), and scaled by sqrt(n) as form_s.scale_s scales p1 (the quantity
patch_held.py fits in 1/n). Left panel: |c_k| sqrt(n) against n. Right panel: the change between neighbouring D per unit
change of 1/n, |c_k(D_i) - c_k(D_i-1)| / |1/n_i - 1/n_i-1|; a flat line means c_k is linear in 1/n there, so its limit
is c_k at the last D minus that slope times 1/n. The CSV holds every coefficient.
"""
import csv
import glob
import json
import os
import re
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote, legend, marker  # noqa: E402

DPS = 160   # set in main(), so that an import leaves the caller's precision alone
# Harmonics a state's name counts as released but whose tail stage ended with no accepted step, so they still hold the
# patch value (patch_held.py) and are not data (#1161, comment 7370999301: two tests that share only the state file).
HELD = {"10000.0": {15, 17, 19, 21}, "20000.0": {17, 19, 21}}


def load(path):
    d = np.load(path)
    meta = json.loads(str(d["meta"]))
    parts = [np.asarray(d[k]) for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in d]
    return parts, meta


def coeffs(parts, M, ks):
    """(a_k, b_k) of the odd field whose half-grid samples are the first M entries, summed over the parts"""
    f = [sum(mp.mpf(float(p[j])) for p in parts) for j in range(M)]
    N = 2 * M
    out = {}
    for k in ks:
        a = b = mp.mpf(0)
        for j in range(M):
            th = 2 * mp.pi * j / N
            a += 2 * f[j] * mp.cos(k * th)
            b += 2 * f[j] * mp.sin(k * th)
        out[k] = (a * 2 / N, b * 2 / N)
    return out


def p10(v):
    """a power of ten as 1e<e>; the minor ticks between them unlabeled"""
    e = int(round(mp.log10(v)))
    return f"1e{e}" if abs(v / 10.0 ** e - 1) < 1e-9 else ""


def main():
    mp.mp.dps = DPS
    sdir, out_csv, out_svg = sys.argv[1:4]
    kmax = int(next((a.split("=", 1)[1] for a in sys.argv[4:] if a.startswith("--kmax=")), 17))
    ks = list(range(1, kmax + 1, 2))
    rows = []
    for path in glob.glob(os.path.join(sdir, "release_ls_h*_D*.npz")):
        m = re.search(r"release_ls_h(\d+)_D([0-9.]+)\.npz$", path)
        released = int(m.group(1))
        parts, meta = load(path)
        M = int(meta["M"])
        n = mp.mpf(meta["D_str"]) - 2
        use = [k for k in ks if k <= released and k < M and k not in HELD.get(meta["D_str"], ())]
        c = coeffs(parts, M, use)
        for k in use:
            a, b = (x * mp.sqrt(n) for x in c[k])
            rows.append(dict(D=meta["D_str"], n=n, k=k, a=a, b=b, released=released, M=M, src=os.path.basename(path)))
    rows.sort(key=lambda r: (r["k"], r["n"]))
    held = []
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "k", "a_k_sqrt_n", "b_k_sqrt_n", "abs_sqrt_n", "released_to", "M", "state"])
        for r in rows:
            w.writerow([r["D"], r["k"], mp.nstr(r["a"], 30), mp.nstr(r["b"], 30), mp.nstr(mp.sqrt(r["a"] ** 2 + r["b"] ** 2), 12),
                        r["released"], r["M"], r["src"]])

    by_k = {k: [r for r in rows if r["k"] == k] for k in ks}
    left = {k: [(float(r["n"]), float(mp.sqrt(r["a"] ** 2 + r["b"] ** 2))) for r in v] for k, v in by_k.items()}
    right = {}
    for k, v in by_k.items():
        pts = []
        for r0, r1 in zip(v, v[1:]):
            dc = mp.sqrt((r1["a"] - r0["a"]) ** 2 + (r1["b"] - r0["b"]) ** 2)
            du = abs(1 / r0["n"] - 1 / r1["n"])
            pts.append((float(mp.sqrt(r0["n"] * r1["n"])), float(dc / du), r0["D"], r1["D"]))
        right[k] = pts
    print("k   D range         |c_k| sqrt(n) at the last D   slope d c_k / d(1/n), last three pairs")
    for k in ks:
        tail = ", ".join(f"{s:.3e}" for _, s, _, _ in right[k][-3:])
        lastD = by_k[k][-1]["D"] if by_k[k] else "-"
        print(f"{k:2d}  {by_k[k][0]['D'] if by_k[k] else '-':>6}-{lastD:<7}  {left[k][-1][1] if left[k] else float('nan'):.6e}   {tail}")

    # held out: each harmonic at the last D predicted from the two D before it, linear in 1/n, against its solved value
    print("\nheld out: c_k at the last D from the two D before it, linear in 1/n")
    print("k   predicted from D        relative error |pred - solved| / |solved|")
    for k in ks:
        v = by_k[k]
        if len(v) < 3:
            continue
        r0, r1, r2 = v[-3], v[-2], v[-1]
        u0, u1, u2 = 1 / r0["n"], 1 / r1["n"], 1 / r2["n"]
        pa = r1["a"] + (r1["a"] - r0["a"]) / (u1 - u0) * (u2 - u1)
        pb = r1["b"] + (r1["b"] - r0["b"]) / (u1 - u0) * (u2 - u1)
        err = mp.sqrt((pa - r2["a"]) ** 2 + (pb - r2["b"]) ** 2) / mp.sqrt(r2["a"] ** 2 + r2["b"] ** 2)
        held.append((k, r0["D"], r1["D"], r2["D"], err))
        print(f"{k:2d}  {r0['D']} and {r1['D']} -> {r2['D']}   {mp.nstr(err, 3)}")

    # D -> infinity: c_k(u) fitted by least squares as a quadratic in u = 1/n through the NFIT largest D; the limit is
    # its value at u = 0, and the fit's spread is the distance to the linear fit through the two largest D
    NFIT = 4
    lim = {}
    print("\nD -> infinity: |c_k| sqrt(n) at u = 0 (quadratic in 1/n through the %d largest D), and the spread to the "
          "linear limit from the two largest" % NFIT)
    for k in ks:
        v = by_k[k][-NFIT:]
        if len(v) < NFIT:
            continue
        us = [1 / r["n"] for r in v]
        sc = max(us)
        A = mp.matrix([[(u / sc) ** j for j in range(3)] for u in us])
        ab = []
        for key in ("a", "b"):
            c = mp.lu_solve(A.T * A, A.T * mp.matrix([r[key] for r in v]))
            ab.append(c[0])
        r1, r2 = v[-2], v[-1]
        u1, u2 = 1 / r1["n"], 1 / r2["n"]
        lin = [r2[key] - (r2[key] - r1[key]) / (u2 - u1) * u2 for key in ("a", "b")]
        size = mp.sqrt(ab[0] ** 2 + ab[1] ** 2)
        spread = mp.sqrt((ab[0] - lin[0]) ** 2 + (ab[1] - lin[1]) ** 2) / size
        lim[k] = (ab[0], ab[1])
        print(f"{k:2d}  {mp.nstr(size, 12)}   relative spread {mp.nstr(spread, 3)}")
    dev = {}
    for k, v in by_k.items():
        if k not in lim:
            continue
        a0, b0 = lim[k]
        size = mp.sqrt(a0 ** 2 + b0 ** 2)
        dev[k] = [(float(r["n"]), float(mp.sqrt((r["a"] - a0) ** 2 + (r["b"] - b0) ** 2) / size), r["D"]) for r in v]
    with open(out_csv.replace(".csv", "_limit.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["k", "a_inf_sqrt_n", "b_inf_sqrt_n", "abs_inf_sqrt_n", "fit"])
        for k, (a0, b0) in lim.items():
            w.writerow([k, mp.nstr(a0, 30), mp.nstr(b0, 30), mp.nstr(mp.sqrt(a0 ** 2 + b0 ** 2), 12),
                        f"quadratic in 1/n, {NFIT} largest D"])

    W, H = 1240, 470
    svg = Svg(W)
    svg.text(16, 24, "p1's harmonics against D, from the released ladder and far-point states", size=15, fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "left: each harmonic's size, scaled by √n; right: its distance from its D = ∞ value (a quadratic fit "
             "in 1/n to the four largest D)", size=11)
    pw, ph, top = 470, 330, 70
    xs = [p[0] for v in left.values() for p in v]
    ys = [p[1] for v in left.values() for p in v if p[1] > 0]
    xl, yl = axes(svg, 80, top, pw, ph, (min(xs) * 0.8, max(xs) * 1.25, "log"), (min(ys) / 3, max(ys) * 3, "log"),
                  "n = D − 2", "|c_k| √n", xfmt=lambda v: f"{v:g}", yfmt=p10)
    for i, k in enumerate(ks):
        col = SERIES[i % len(SERIES)]
        pts = left[k]
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xl(x):.1f},{yl(y):.1f}" for j, (x, y) in enumerate(pts))
                + f'" fill="none" stroke="{col}" stroke-width="1.4"/>')
        for x, y in pts:
            marker(svg, "circle", xl(x), yl(y), col, f"harmonic {k}, n {x:g}: |c_k| sqrt(n) {y:.4e}")
    xs2 = [p[0] for v in dev.values() for p in v]
    ys2 = [p[1] for v in dev.values() for p in v if p[1] > 0]
    x0 = 80 + pw + 110
    xr, yr = axes(svg, x0, top, pw, ph, (min(xs2) * 0.8, max(xs2) * 1.25, "log"), (min(ys2) / 3, max(ys2) * 3, "log"),
                  "n = D − 2", "|c_k − c_k(∞)| / |c_k(∞)|", xfmt=lambda v: f"{v:g}", yfmt=p10)
    for i, k in enumerate(ks):
        if k not in dev:
            continue
        col = SERIES[i % len(SERIES)]
        pts = [(x, y, d) for x, y, d in dev[k] if y > 0]
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xr(x):.1f},{yr(y):.1f}" for j, (x, y, _) in enumerate(pts))
                + f'" fill="none" stroke="{col}" stroke-width="1.4"/>')
        for x, y, d in pts:
            marker(svg, "circle", xr(x), yr(y), col, f"harmonic {k}, D {d}: {y:.3e} from its D = ∞ value")
    n0, n1 = min(xs2), max(xs2)
    y0 = max(ys2)
    svg.add(f'<path d="M{xr(n0):.1f},{yr(y0):.1f} L{xr(n1):.1f},{yr(y0 * n0 / n1):.1f}" fill="none" stroke="{INK_SOFT}" '
            f'stroke-width="1" stroke-dasharray="4 4"/>')
    svg.text(xr(n1) - 4, yr(y0 * n0 / n1) - 6, "∝ 1/n", size=10, fill=INK_SOFT, anchor="end")
    legend(svg, W - 20, top - 12, [(f"k {k}", SERIES[i % len(SERIES)]) for i, k in enumerate(ks)])
    nD = len({r["D"] for r in rows})
    h = footnote(svg, [f"{nD} released states: I1098-mac-a/ladder_records (D 250–20000), I1098-mm5 D 50000 tail h17",
                       "hp/harmonics_vs_D.py"], None, [], top + ph + 60, "github.com/nmoinvaz/choptuik-large-d")
    open(out_svg, "w").write(svg.finish(max(H, h)))


if __name__ == "__main__":
    main()
