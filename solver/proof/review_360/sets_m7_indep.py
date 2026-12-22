#!/usr/bin/env python3
"""Second implementation of Theorem A(7)'s set checks on the path rho = xi1 = 0.15 (proof/A_lemmas_M.md 6.2, #360).

Tests, from the JSON files and the definitions of 6.2 and A_M2.md 2 alone:
  (2) X_c = p(X) lies inside X_b = c +- 2e-14 (c the covering's centre, ray.json "x"), every coordinate;
  (3) X_c lies inside the parameter box over which lemma 6a's state box is valid, p(X_main): the same chart and half-widths
      no larger (checked also by mapping 256 corners and random points of X_c through the chart and back through the
      chart's triangular inverse onto X_main's coordinates).
Chart (A_M2.md 2): p(x) = p^ + T x + (1/2)(0, Gamma[x_o, x_o]), x_o = (x_0, x_1), T = [[I, 0], [C, I]], Gamma rows
[g00, g01, g11] per inner coordinate, X = [-h, h]^2 x [-w_1, w_1]^2 x [-w_2, w_2]^2 x [-w_3, w_3]^2.

Shares with theorem_A_sets_M.py: the stored JSON files and the definitions above, nothing else. It imports json,
fractions and random only (no python-flint, no mpmath, no numpy, no module of this repository), and does all arithmetic
in exact rationals; the decimal strings are read exactly. The only inexact input is the certificate's p^, which the
certificate takes as the 256-bit midpoint of the decimal: SLACK = 2^-240 per coordinate covers that and the radii of the
tilt's balls are added.

    python3 review_360/sets_m7_indep.py --cert=BOX_fallback.json --main=BOX_main.json --ray=ray.json
                                         --six_a=EXPORT.json [--chart=CHART.json ...] [--mutate=NAME]
    mutations (each of the first six must FAIL, exit 1; the last two are null and must HOLD, exit 0):
      centre     the covering's centre c moved by 3e-14 in A                (2) fails
      edge       c moved by 1.95e-14 in A: hull 1e-15 + shift > 2e-14      (2) fails, 0.05e-14 past the edge
      hwide      X_c's outer half-width 3e-14                               (2) and (3) fail
      wwide      X_c's first inner half-width 1e-28 (main: 1e-29)         (3) fails
      gamma      one digit of one Gamma entry of X_c changed              (3) fails (the chart is not the export's)
      path       the export's xi1 read as 0.3                             (3) fails
      shift:X    c moved by X in A (null for X <= 1.8e-14: holds)
      null       nothing changed
Exit 0: HOLD. Exit 1: FAIL. Exit 2: usage or a file that does not parse.
"""
import json
import random
import re
import sys
from fractions import Fraction as Fr

SLACK = Fr(1, 2 ** 240)
XB_H = Fr("2e-14")             # the covering's half-width, lemma 6b1 (7) design, --h=2e-14
THEOREM_H = Fr("1e-15")        # 6.2: X_c's outer half-width
THEOREM_W = [Fr("1e-30"), Fr("1e-32"), Fr("1e-33")]    # 6.2: the inner half-widths of the pairs (B3,C3), (B5,C5), (B7,C7)
M = 7
m = M + 1
NAMES = ["A", "w/w_inf", "B3", "C3", "B5", "C5", "B7", "C7"]
ARB = re.compile(r"^\s*\[\s*([^\s\]]+)\s*\+/-\s*([^\s\]]+)\s*\]\s*$")


def num(s):
    """an exact decimal or an arb ball string -> (midpoint, radius), both Fractions"""
    mt = ARB.match(s)
    if mt:
        return Fr(mt.group(1)), Fr(mt.group(2))
    return Fr(s), Fr(0)


def load(f):
    with open(f) as fh:
        return json.load(fh)


def chart_of(d):
    """(p^ as midpoints, C as (mid, rad) lists, Gamma, h, w list of 3) from a box or export file"""
    p = [Fr(x) for x in d["p"]]
    C = [[num(x) for x in row] for row in d["C"]]
    G = [[num(x) for x in row] for row in d["Gamma"]]
    assert len(p) == m and len(C) == m - 2 and all(len(r) == 2 for r in C), "chart shape"
    assert len(G) == m - 2 and all(len(r) == 3 for r in G), "Gamma shape"
    return p, C, G, Fr(d["h"]), [Fr(x) for x in d["w"]]


def halfwidths(h, w):
    """the coordinate half-widths of X: h, h, then w[0], w[0], w[1], w[1], w[2], w[2]"""
    return [h, h] + [w[a // 2] for a in range(m - 2)]


def hull(p, C, G, h, w):
    """per coordinate, (lo, hi) of p(X) by interval arithmetic: tilt, widths and the quadratic term termwise"""
    hw = halfwidths(h, w)
    out = [(p[k] - hw[k], p[k] + hw[k]) for k in range(2)]
    h2 = h * h
    for a in range(m - 2):
        (c0, r0), (c1, r1) = C[a]
        tilt = (abs(c0) + r0 + abs(c1) + r1) * h
        (g00, e00), (g01, e01), (g11, e11) = G[a]
        # (1/2)(g00 x0^2 + 2 g01 x0 x1 + g11 x1^2): x_k^2 in [0, h^2], x0 x1 in [-h^2, h^2]
        q_lo = Fr(0)
        q_hi = Fr(0)
        for g, e, rng in ((g00, e00, (0, h2)), (g01 * 2, e01 * 2, (-h2, h2)), (g11, e11, (0, h2))):
            lo = min(g * rng[0], g * rng[1]) - e * h2
            hi = max(g * rng[0], g * rng[1]) + e * h2
            q_lo += lo
            q_hi += hi
        q_lo, q_hi = q_lo / 2, q_hi / 2
        k = 2 + a
        out.append((p[k] - tilt - hw[k] + q_lo, p[k] + tilt + hw[k] + q_hi))
    return out


def chart_point(p, C, G, x):
    """p(x) at a rational x (midpoints of the tilt and of Gamma)"""
    out = list(p[:2])
    out[0] += x[0]
    out[1] += x[1]
    for a in range(m - 2):
        q = (G[a][0][0] * x[0] * x[0] + 2 * G[a][1][0] * x[0] * x[1] + G[a][2][0] * x[1] * x[1]) / 2
        out.append(p[2 + a] + C[a][0][0] * x[0] + C[a][1][0] * x[1] + x[2 + a] + q)
    return out


def chart_inverse(p, C, G, y):
    """x with p(x) = y: the chart is lower triangular, so x_o = y_o - p^_o and the inner x follow exactly"""
    x = [y[0] - p[0], y[1] - p[1]]
    for a in range(m - 2):
        q = (G[a][0][0] * x[0] * x[0] + 2 * G[a][1][0] * x[0] * x[1] + G[a][2][0] * x[1] * x[1]) / 2
        x.append(y[2 + a] - p[2 + a] - C[a][0][0] * x[0] - C[a][1][0] * x[1] - q)
    return x


def same_chart(a, b):
    """p^, C and Gamma equal as exact numbers (mids and radii)"""
    pa, Ca, Ga = a[:3]
    pb, Cb, Gb = b[:3]
    return pa == pb and Ca == Cb and Ga == Gb


def main(argv):
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in argv)
    chart_files = [a.split("=", 1)[1] for a in argv if a.startswith("--chart=")]
    for k in ("cert", "main", "ray", "six_a"):
        if k not in o:
            print(__doc__)
            return 2
    mut = o.get("mutate")
    cert, main_box, ray, ex = load(o["cert"]), load(o["main"]), load(o["ray"]), load(o["six_a"])
    p, C, G, h, w = chart_of(cert)
    shift = Fr(0)                  # the covering's centre moved in A: X_b moves, X_c and the chart stay
    if mut == "centre":
        shift = Fr("3e-14")
    elif mut == "edge":
        shift = Fr("1.95e-14")
    elif mut and mut.startswith("shift:"):
        shift = Fr(mut.split(":", 1)[1])
    elif mut == "hwide":
        h = Fr("3e-14")
    elif mut == "wwide":
        w = [Fr("1e-28")] + w[1:]
    elif mut == "gamma":
        g = G[0][0]
        G[0][0] = (g[0] + Fr("1e-12"), g[1])
    elif mut not in (None, "null", "path"):
        print(f"unknown mutation {mut}")
        return 2
    fails = []

    # the data of 6.2, from the theorem's statement
    if mut is None and (h != THEOREM_H or w != THEOREM_W):
        fails.append(f"X_c's half-widths are not 6.2's: h {cert['h']}, w {cert['w']}")
    print(f"X_c: half-widths h {float(h):.3g}, w {[float(x) for x in w]} (6.2: {float(THEOREM_H):.3g}, "
          f"{[float(x) for x in THEOREM_W]}); path {cert.get('path')}")

    # (2) X_c inside X_b
    c = [Fr(x) for x in ray["x"]]
    assert len(c) == m
    c[0] += shift
    if Fr(ray["h"]) != XB_H:
        fails.append(f"the covering's h is {ray['h']}, not 2e-14")
    hl = hull(p, C, G, h, w)
    slack2 = []
    for k in range(m):
        lo, hi = hl[k]
        s = XB_H - max(hi - c[k], c[k] - lo) - SLACK
        slack2.append(s)
    ok2 = all(s >= 0 for s in slack2)
    kmin = min(range(m), key=lambda k: slack2[k])
    print(f"(2) X_c inside X_b = c +- 2e-14: {ok2}; smallest slack {float(slack2[kmin]):+.3e} at {NAMES[kmin]}; "
          f"|p^ - c| max {float(max(abs(p[k] - c[k]) for k in range(m))):.2e}; hull half-widths "
          + ", ".join(f"{NAMES[k]} {float((hl[k][1] - hl[k][0]) / 2):.2e}" for k in range(m)))
    if not ok2:
        fails.append("(2) X_c not inside X_b")

    # sampling: corners and random points of X through the chart must land in X_b
    rnd = random.Random(360)
    hw = halfwidths(h, w)
    pts = [[s * hw[k] for k, s in enumerate(sg)] for sg in
           ([(1 if (i >> k) & 1 else -1) for k in range(m)] for i in range(1 << m))]
    pts += [[Fr(rnd.uniform(-1, 1)) * hw[k] for k in range(m)] for _ in range(2000)]
    worst = max(max(abs(y - c[k]) for k, y in enumerate(chart_point(p, C, G, x))) for x in pts)
    ok2s = worst + SLACK <= XB_H
    print(f"    {len(pts)} points of X_c (256 corners, 2000 random) through the chart: largest |p(x) - c| {float(worst):.3e}: "
          f"{ok2s}")
    if not ok2s:
        fails.append("(2) a point of X_c outside X_b")

    # (3) X_c inside p(X_main), lemma 6a's box
    exh = ex["h"], ex["w"]
    cm, ce = chart_of(main_box), chart_of(ex)
    same_m = same_chart((p, C, G), cm) if mut != "gamma" else False
    same_e = same_chart((p, C, G), ce) if mut != "gamma" else False
    xi1_ex = str(ex["xi1"]) if mut != "path" else "0.3"
    path_ok = (ex.get("path") == cert.get("path") == main_box.get("path") and Fr(xi1_ex) == Fr(cert["path"][3])
               and Fr(xi1_ex) == Fr("0.15") and Fr(cert["path"][2]) == Fr("0.15"))
    wide = all(a <= b for a, b in zip([h] + w, [ce[3]] + ce[4]))
    same_hw = (ce[3], ce[4]) == (cm[3], cm[4])
    # the explicit inversion test: each point of X_c, mapped by X_c's chart, lies in X_main's coordinates
    inv_ok = True
    worst_ratio = Fr(0)
    ehw = halfwidths(ce[3], ce[4])
    for x in pts:
        y = chart_point(p, C, G, x)
        xm = chart_inverse(ce[0], ce[1], ce[2], y)
        for k in range(m):
            worst_ratio = max(worst_ratio, abs(xm[k]) / ehw[k])
    inv_ok = worst_ratio <= 1
    ok3 = same_m and same_e and path_ok and wide and same_hw and inv_ok
    print(f"(3) X_c inside the box of lemma 6a's state set: chart equal to the main box's {same_m} and the export's "
          f"{same_e}; export built from the main box's h and w {same_hw}; paths and xi1 agree (0.15) {path_ok}; "
          f"half-widths <= the export's {wide}; chart inverse of {len(pts)} points of X_c within X_main's coordinates "
          f"(largest |x'|/half-width {float(worst_ratio):.3e}) {inv_ok}: {ok3}")
    if not ok3:
        fails.append("(3) X_c not inside lemma 6a's box")

    # the charts of the chart files, if given: the centre p^ of 6.2 is theirs
    for f in chart_files:
        cf = load(f)
        same_p = [Fr(x) for x in cf["p"]] == [Fr(x) for x in cert["p"]]
        print(f"    chart file {f}: p^ equal to X_c's {same_p}")
        if not same_p:
            fails.append(f"chart file {f} has another centre")
    print(f"INDEPENDENT SETS CHECK (M = 7, mutation {mut}): " + ("HOLD" if not fails else "FAIL: " + "; ".join(fails)))
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
