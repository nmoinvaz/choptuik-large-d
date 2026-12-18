#!/usr/bin/env python3
"""The midpoint form of the control D2 (certify_M2.py d2check), per block, assembled independently (proof/A_M2_review.md).

For a saved C^2 run and the finite differences of certify_M2_fd.py (converted to the run's chart as d2check does),
per (row block, pair block): the largest |FD|, radius / |FD|, |FD - mid| / |FD|, 3 err / |FD| (err the Richardson
estimate), the largest contribution to |K_i| / w_i, and the midpoint ratio |FD - mid| / (3 err + 1e-10 |FD|), which
leaves the enclosure's radius out. The containment form of D2 passes when the FD value lies in the enclosure (within
its error); the midpoint form also fails when a wrong term widens the radius as much as it moves the midpoint (the w0
and chart mutations at M = 5). d2check applies both. This script assembles with review_M2_indep.assemble (arb, 768
bits), not certify_M2's, so its worst ratio is a second computation of d2check's.

    python3 review_M2_d2mid.py data/A_M2_box_M5_1e-10.json data/A_M2_fd_M5.json        (any M >= 3)
Exit status 1 if the midpoint ratio exceeds 1 anywhere. At M >= 7 the chart conversion and Y FD are formed in arb at
768 bits from the finite differences' decimals (D2_str): the chart term cancels D2's inner rows past what float64 keeps.
Below M = 7 Y FD, and at every M |Y| err, are the exact products of the float64 arrays, rounded once to float64 (in arb,
exact_matvec), as d2check's la.matmul: a BLAS product rounds in its own order, and Y FD cancels its terms so far that the worst ratio
at M = 5 depended on the BLAS (0.013398 or 0.015691 from the same inputs, #1304).
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import review_M2_indep as R  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402


def jump_rows_M(n, M):
    """review_M2_indep.jump_rows for any M: l ((M + 1) x 2n) on z = (Re y, Im y), the D labels odd in [-M, M] first"""
    odd = [q for q in range(-M, M + 1) if q % 2]
    rows = []
    for nu in range(1, M + 1, 2):
        ip, im = odd.index(nu), odd.index(-nu)
        re, imr = [0] * (2 * n), [0] * (2 * n)
        re[ip], re[im] = 1, -1
        imr[n + ip], imr[n + im] = 1, 1
        rows += [re, imr]
    return arb_mat([[arb(x) for x in r] for r in rows])


def assemble_M(bx):
    """review_M2_indep.assemble for any M (the same steps, with jump_rows_M)"""
    ctx.prec = 768
    S = bx["sets"]
    n = len(S["c"])
    m = bx["M"] + 1
    ell = jump_rows_M(n, bx["M"])
    LV0 = R.lohner_apply(ell, S, "cV", "QV", "qV")
    Dm = arb_mat([[arb(LV0[i][j].mid()) for j in range(m)] for i in range(m)])
    Yb = Dm.inv()
    Y = arb_mat([[arb(Yb[i, j].mid()) for j in range(m)] for i in range(m)])
    Yl = Y * ell
    G1 = R.lohner_apply(Yl, S, "cV", "QV", "qV")
    G2 = R.lohner_apply(Yl, S, "cW", "QW", "qW")
    return Y, G1, G2, ell, LV0


def exact_matvec(A, x):
    """A x for a float64 matrix and vector, each entry the exact sum rounded once to float64 (the same bits on every machine)"""
    ctx.prec = 768
    v = arb_mat([[arb(a) for a in r] for r in A]) * arb_mat([[arb(b)] for b in x])
    if any(v[i, 0].rad() != 0 for i in range(len(A))):
        raise SystemExit("exact_matvec: a sum does not fit in 768 bits, so it is not exact")
    return np.array([float(v[i, 0].mid()) for i in range(len(A))])


bx = json.load(open(sys.argv[1]))
M = bx["M"]
m = M + 1
fd = json.load(open(sys.argv[2]))
Y, G1, G2, ell, LV0 = assemble_M(bx)
D2 = np.array(fd["D2"])
err = np.nan_to_num(np.array(fd["err"]), nan=0.0)
G = [[float(arb(x).mid()) for x in r] for r in bx["Gamma"]]
# Dgt(0) = l V0 midpoints (for the chart conversion, as d2check does)
D1 = np.array([[float(LV0[i][j].mid()) for j in range(m)] for i in range(m)])
D2c = D2.copy()
for j in range(2):
    for k in range(2):
        for i in range(2, m):
            D2c[:, j, k] += D1[:, i] * G[i - 2][j + k]
Yn = np.array([[float(Y[i, j].mid()) for j in range(m)] for i in range(m)])
w = [float(bx["h"])] * 2 + [float(bx["w"][(i // 2) % len(bx["w"])]) for i in range(M - 1)]
blk = lambda i: "o" if i < 2 else f"z{2 * ((i - 2) // 2) + 3}"  # noqa: E731
pairs = [(j, k) for j in range(m) for k in range(j, m)]
YFD = None
if M >= 7:
    ctx.prec = 768
    D1a = [[arb(LV0[i][j].mid()) for j in range(m)] for i in range(m)]
    Ga = [[arb(x) for x in r] for r in bx["Gamma"]]
    D2a = [[[arb(arb(fd["D2_str"][i][j][k]).mid()) for k in range(m)] for j in range(m)] for i in range(m)]
    YFD = {}
    for (j, k) in pairs:
        col = [D2a[i][j][k] + (sum((D1a[i][q] * Ga[q - 2][j + k] for q in range(2, m)), arb(0)) if j < 2 and k < 2
                               else arb(0)) for i in range(m)]
        v = Y * arb_mat([[x] for x in col])
        YFD[(j, k)] = np.array([float(v[i, 0].mid()) for i in range(m)])
rows = {}
for p, (j, k) in enumerate(pairs):
    yfd = exact_matvec(Yn, D2c[:, j, k]) if YFD is None else YFD[(j, k)]
    yerr = exact_matvec(np.fabs(Yn), err[:, j, k])
    for i in range(m):
        z = G2[i][p]
        mid, rad = float(z.mid()), float(z.rad())
        dev = abs(yfd[i] - mid)
        contrib = (1 if j == k else 2) * (abs(mid) + rad) * w[j] * w[k] / w[i]
        key = (blk(i), blk(j) + blk(k))
        r = rows.setdefault(key, [0, 0, 0, 0, 0, 0])
        r[0] = max(r[0], rad / (abs(yfd[i]) + 1e-300))
        r[1] = max(r[1], dev / (abs(yfd[i]) + 1e-300))
        r[2] = max(r[2], contrib)
        r[3] = max(r[3], abs(yfd[i]))
        r[4] = max(r[4], 3 * yerr[i] / (abs(yfd[i]) + 1e-300))
        r[5] = max(r[5], dev / (3 * yerr[i] + 1e-10 * abs(yfd[i]) + 1e-300))
print(f"{'rows':4s} {'pairs':6s} {'max|FD|':>10s} {'rad/|FD|':>10s} {'dev/|FD|':>10s} {'FDerr/|FD|':>10s} {'max contrib':>11s} {'dev/(3err+1e-10|FD|)':>21s}")
for key in sorted(rows):
    r = rows[key]
    print(f"{key[0]:4s} {key[1]:6s} {r[3]:10.2e} {r[0]:10.2e} {r[1]:10.2e} {r[4]:10.2e} {r[2]:11.2e} {r[5]:21.2e}")
print('max dev / (3 err + 1e-10 |FD|) over all entries:', max(r[5] for r in rows.values()))
sys.exit(1 if max(r[5] for r in rows.values()) > 1 else 0)
