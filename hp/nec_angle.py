#!/usr/bin/env python3
"""Angle of the null-energy-condition lines at the centre of a stored critical solution (#1150).

C. Ecker, F. Ecker, D. Grumiller, PRD 112, L021505 (arXiv:2411.09233): the lines UV/x^2 = 0, along which the scalar
field's null energy density vanishes, meet at the centre x = 0 at a time tau_0 where the centre value v_1 of V/x has a
simple zero, and their angle is alpha(D) = 2 arccot(D - 1). This script measures that angle on a stored state of hp's
layout (polar-areal gauge, p = r(Phi + Pi), m = r(Phi - Pi), c = alpha_lapse / a) and compares it with the formula.
It reproduces the alpha columns of hp/data/nec_angle.csv, one state per call.

Method. UV is proportional to p m / c^2, so the lines are p = 0 and m = 0. Regularity at the centre gives p odd and m
even-mirrored, p(-x) = m(x), so with p = p1 x + p2 x^2 + ..., m = -p1 x + p2 x^2 + ..., sigma_2 = lim (p + m)/x^2 = 2 p2.
Near a zero tau_0 of p1 the lines are p1'(tau_0) (tau - tau_0) = -+ p2 x, so d tau / d x = -+ sigma_2 / (2 p1'). At the
centre a = 1, the lapse is c0, and t = -exp(-tau), so a step in the orthonormal frame has dT/dR = c0 d tau / d x. The
wedge about the R axis therefore has the vertex angle

    alpha = 2 arctan(c0 sigma_2 / (2 |p1'|))   at the zero of p1, with p1' = d p1 / d tau = (2 pi / Delta) d p1 / d theta.

p1, c0 and Delta are stored (the state's first two blocks and its last entry). sigma_2 is not: it is extrapolated from the
nodes' (p + m)/x^2, which is even in x, by the polynomial in x^2 through the first Q nodes evaluated at x^2 = 0.
Zeros of p1, p1' and sigma_2 at a zero come from the trigonometric interpolant of the half-period grid (p1 and sigma_2
change sign over half a period, c0 does not), so the angle is read at a point between grid points. Every zero of the
period is read (two, by the sign change of the half period); they must agree.

Error terms, as in hp/data/nec_angle.csv: alpha_err is the larger of the change when the extrapolation uses Q - 1 nodes
(node drop) and, when --second STATE is given, the change to the second state of the same D (resolution). Both are
changes under a choice, not bounds. The pass criterion, fixed before the states were read:
|alpha - alpha(D)| <= 3 alpha_err + 1e-13, and exactly 2 simple zeros of p1 per period.

    python3 hp/nec_angle.py STATE.npz [--second STATE2.npz] [--table hp/data/nec_angle.csv] [--mutate=NAME]

--table also compares with the row of the same D and M: |alpha - alpha_measured| must be at most that row's alpha_err.
Prints one JSON line; exits 1 when a criterion fails. The states are in the raw-data repository (I1150-mac/README.md
lists them); only numpy is needed. The extrapolation weights are exact interpolation weights, not a fit.

Controls (each must exit 1 on every state):
    --mutate=c0       drops the lapse c0 from the angle
    --mutate=flip3    flips the sign of p1's third harmonic (the zero count changes)
    --mutate=formula  compares with alpha(D + 0.1)
    --mutate=nodes    reads sigma_2 from the first node alone, without extrapolating
"""
import csv
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

Q = 4
MUTATIONS = ("c0", "flip3", "formula", "nodes")


PARTS = ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7")


def load(path):
    """form A (p, m, a, c at each node) or form S (p, m, c at each node), each after the centre's p1 and c0, by size"""
    z = np.load(path, allow_pickle=True)
    meta = json.loads(str(z["meta"]))
    M, nodes = int(meta["M"]), np.array(meta["nodes"], dtype=float)
    parts = [z[k] for k in PARTS if k in z.files]
    K, n = len(nodes), parts[0].size
    if n == 4 * M * (1 + K) + 1:
        per = 4
    elif n == 3 * M * (1 + K) + 1:
        per = 3
    else:
        raise SystemExit(f"{path}: not hp's layout (size {n} for M {M} and {K} nodes)")
    return dict(D=float(meta["D"]), M=M, nodes=nodes, parts=parts, K=K, per=per,
                Delta=float(sum(q[-1] for q in reversed(parts))))


def total(st, sl):
    """the part sums over a slice, smallest part first"""
    acc = np.zeros(sl.stop - sl.start)
    for q in reversed(st["parts"]):
        acc = acc + q[sl]
    return acc


def centre_fields(st):
    M = st["M"]
    return total(st, slice(0, M)), total(st, slice(M, 2 * M))


def node_sum(st):
    """(p + m)(x_i, theta_j) for every node; each part's sum is formed before the cancellation is summed"""
    M, K, per = st["M"], st["K"], st["per"]
    out = np.zeros((K, M))
    for i in range(K):
        o = 2 * M + per * M * i
        for q in reversed(st["parts"]):
            out[i] = out[i] + (q[o:o + M] + q[o + M:o + 2 * M])
    return out


def weights_at_zero(y):
    """Lagrange weights w_i of the polynomial through the points y_i, evaluated at 0, from exact fractions"""
    ys = [Fraction(float(v)) for v in y]
    w = []
    for i, yi in enumerate(ys):
        r = Fraction(1)
        for j, yj in enumerate(ys):
            if j != i:
                r *= (0 - yj) / (yi - yj)
        w.append(float(r))
    return np.array(w)


def sigma2(st, q):
    S = node_sum(st)
    x = st["nodes"]
    S = S / (x ** 2)[:, None]
    if q == 1:
        return S[0]
    return weights_at_zero(x[:q] ** 2) @ S[:q]


class Trig:
    """Trigonometric interpolant on the full circle of g = [f, s f] sampled at theta_j = j pi / M, j < 2M"""

    def __init__(self, f, sign):
        g = np.r_[f, sign * f]
        n = len(g)
        self.k = np.fft.fftfreq(n, 1.0 / n)
        self.k[n // 2] = 0.0          # the Nyquist harmonic has no derivative; it is zero for these fields
        self.G = np.fft.fft(g) / n
        self.g = g

    def val(self, th):
        return float(np.real(np.sum(self.G * np.exp(1j * self.k * th))))

    def dval(self, th):
        return float(np.real(np.sum(1j * self.k * self.G * np.exp(1j * self.k * th))))


def zeros(tr):
    """zeros of the interpolant on [0, 2 pi): grid sign changes refined by safeguarded Newton"""
    g, n = tr.g, len(tr.g)
    out = []
    for j in range(n):
        a, b = g[j], g[(j + 1) % n]
        if a == 0.0:
            out.append(j * math.pi / (n / 2))
        elif a * b < 0:
            lo_, hi_ = j * 2 * math.pi / n, (j + 1) * 2 * math.pi / n
            th = lo_ - a * (hi_ - lo_) / (b - a)
            flo = a
            for _ in range(100):
                f = tr.val(th)
                if (f > 0) == (flo > 0):
                    lo_ = th
                else:
                    hi_ = th
                d = tr.dval(th)
                nxt = th - f / d if d != 0 else 0.5 * (lo_ + hi_)
                if not (lo_ < nxt < hi_):
                    nxt = 0.5 * (lo_ + hi_)
                if abs(nxt - th) < 1e-15:
                    th = nxt
                    break
                th = nxt
            out.append(th)
    return out


def angles(st, q, mutate=""):
    M = st["M"]
    p1, c0 = centre_fields(st)
    if mutate == "flip3":
        # the third harmonic of the antiperiodic half-period field: coefficient index 3 and its mirror of the 2M circle
        G = np.fft.fft(np.r_[p1, -p1])
        G[3] *= -1
        G[-3] *= -1
        p1 = np.real(np.fft.ifft(G))[:M]
    sg = sigma2(st, 1 if mutate == "nodes" else q)
    tp, ts, tc = Trig(p1, -1.0), Trig(sg, -1.0), Trig(c0, 1.0)
    om = 2 * math.pi / st["Delta"]
    th0 = zeros(tp)
    al = []
    slope = []
    for th in th0:
        d1 = om * tp.dval(th)
        c = 1.0 if mutate == "c0" else tc.val(th)
        al.append(2 * math.atan(c * abs(ts.val(th)) / (2 * abs(d1))))
        slope.append(abs(tp.dval(th)))
    pmax = float(np.max(np.abs(tp.g)))
    return dict(zeros=len(th0), alpha=al, min_rel_v1prime=(min(slope) / pmax if slope else float("nan")))


def formula(D):
    return 2 * math.atan2(1.0, D - 1.0)


def fmt(v):
    return float(f"{v:.15g}")


def run(path, second=None, table=None, mutate=""):
    st = load(path)
    D = st["D"]
    main = angles(st, Q, mutate)
    drop = angles(st, Q - 1, mutate)
    ok = True
    notes = []
    if main["zeros"] != 2:
        ok = False
        notes.append(f"{main['zeros']} zeros of p1 per period, not 2")
    if not main["alpha"]:
        return dict(D=D, M=st["M"], ok=False, notes=notes + ["no zero"], state=os.path.basename(path))
    a = main["alpha"][0]
    spread = max(main["alpha"]) - min(main["alpha"])
    err_drop = abs(a - drop["alpha"][0]) if drop["alpha"] else float("inf")
    err_res = 0.0
    if second:
        s2 = angles(load(second), Q, mutate)
        err_res = abs(a - s2["alpha"][0]) if s2["alpha"] else float("inf")
    err = max(err_drop, err_res)
    f = formula(D + 0.1 if mutate == "formula" else D)
    if not abs(a - f) <= 3 * err + 1e-13:
        ok = False
        notes.append("angle differs from the formula by more than 3 alpha_err")
    if spread > 1e-12:
        ok = False
        notes.append(f"the two zeros of the period differ by {spread:.2e}")
    rec = dict(D=D, M=st["M"], alpha_measured=fmt(a), alpha_err=float(f"{err:.3g}"), alpha_formula=fmt(f),
               diff=float(f"{a - f:+.3g}"), zeros_per_period=main["zeros"], min_rel_v1prime=float(f"{main['min_rel_v1prime']:.4g}"),
               err_node_drop=float(f"{err_drop:.3g}"), err_resolution=float(f"{err_res:.3g}"), zero_spread=float(f"{spread:.2e}"),
               state=os.path.basename(path))
    if table:
        row = next((r for r in csv.DictReader(open(table))
                    if abs(float(r["D"]) - D) <= 1e-9 * D and int(r["M"]) == st["M"]), None)
        if row is None:
            ok = False
            notes.append("no row of the table has this D and M")
        else:
            dt = a - float(row["alpha_measured"])
            rec.update(table_alpha=float(row["alpha_measured"]), table_alpha_err=float(row["alpha_err"]), minus_table=float(f"{dt:+.3g}"))
            if abs(dt) > float(row["alpha_err"]):
                ok = False
                notes.append("angle differs from the table's by more than the table's alpha_err")
    rec.update(ok=ok, notes=notes, mutate=mutate)
    return rec


def main(argv):
    mutate, second, table, path = "", None, None, None
    it = iter(argv)
    for a in it:
        if a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
            if mutate not in MUTATIONS:
                raise SystemExit(f"--mutate takes one of {', '.join(MUTATIONS)}")
        elif a == "--second":
            second = next(it)
        elif a == "--table":
            table = next(it)
        elif a.startswith("-"):
            raise SystemExit(__doc__)
        else:
            path = a
    if not path:
        raise SystemExit(__doc__)
    rec = run(path, second, table, mutate)
    print(json.dumps(rec))
    return 0 if rec["ok"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
