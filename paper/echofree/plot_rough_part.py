#!/usr/bin/env python3
"""rough_part.svg: at D = 4, the coefficient C(N) of the term that is not smooth at the light cone, for the solution that is regular at the center (solver/newmath/no_echo_plane.py, double
precision), each branch divided by R_l/2. It runs from -infinity to +infinity between two integers, so it vanishes in between. Prints the zeros.   python3 plot_rough_part.py [OUT.svg]"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; out = Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "rough_part.svg"); sys.argv = sys.argv[:1]
sys.path[:0] = [str(ROOT / "hp"), str(ROOT / "solver/newmath")]
import numpy as np

import data_graphs as G
import no_echo_plane as P
import no_echo_proof as E

n, CLIP, rows, zeros = 2, 14, [], []
for k in range(2, 7):
    s = float(E.obstruction(n, k)) / 2; xs = np.concatenate([k + np.geomspace(0.02, 0.5, 40), k + 1 - np.geomspace(0.5, 0.02, 40)[1:]]); ys = [P.gap(n, x) / s for x in xs]; rows.append((k, xs, ys))
    i = next(i for i in range(len(ys) - 1) if ys[i] * ys[i + 1] < 0); a, b = xs[i], xs[i + 1]
    for _ in range(40): m = (a + b) / 2; a, b = (m, b) if (P.gap(n, m) < 0) == (P.gap(n, a) < 0) else (a, m)
    zeros.append((a + b) / 2); print(f"l {k}: R_l {2 * s:.6g}, C at both ends {ys[0]:+.3g} {ys[-1]:+.3g}, zero at N = {zeros[-1]:.6f}, k^2 = {1 - 1 / zeros[-1]:.6f}")
svg = G.Svg(860, surface="#ffffff"); G.caption(svg, 24, 30, "Between two neighboring integers the term that is not smooth vanishes", "D = 4; each branch divided by ½R at the left integer; cut off at 14")
xm, ym = G.axes(svg, 78, 74, 740, 330, (2, 7), (-CLIP, CLIP), "N = 1/(1 − k²)", "C(N), coefficient of the term that is not smooth", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}".replace("-", "−"))
svg.line(xm(2), ym(0), xm(7), ym(0), G.INK_SOFT, 1.5)
for k in range(3, 7): svg.line(xm(k), ym(-CLIP), xm(k), ym(CLIP), G.INK_SOFT, 1)
for k, xs, ys in rows:
    p = list(zip(xs, ys))
    for (a, u), (b, v) in zip(p, p[1:]):
        if abs(u) > CLIP and abs(v) > CLIP: continue
        if abs(u) > CLIP: a, u = b + (a - b) * (np.copysign(CLIP, u) - v) / (u - v), np.copysign(CLIP, u)
        if abs(v) > CLIP: b, v = a + (b - a) * (np.copysign(CLIP, v) - u) / (v - u), np.copysign(CLIP, v)
        svg.line(xm(a), ym(u), xm(b), ym(v), G.SERIES[0], 2.5)
for z in zeros: G.marker(svg, "circle", xm(z), ym(0), G.SERIES[1], f"N = {z:.6f}"); svg.text(xm(z) + 9, ym(0) + 18, f"{z:.4f}", 11, G.INK)
G.callout(svg, xm(zeros[0]), ym(0), "Brady et al. 2002", 8, 78)
h = G.footnote(svg, ["solver/newmath/no_echo_plane.py, double precision"], None, [], 456)
out.write_text(svg.finish(h), encoding="utf-8")
