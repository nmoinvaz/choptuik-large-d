#!/usr/bin/env python3
"""note_numbers.py: the sizes that proof/FRONT_SLOPE.md 1.4 (b) and (c) quote, on the blocks it names.

    note_numbers.py STATE                       exit 0 when the quoted identity holds on both blocks, exit 1 otherwise
    note_numbers.py STATE --mutate=nok          the identity without its right side, which must exit 1

STATE is solution 1 at D = infinity.  This is NOT an independent check of the formula: it uses the operator of
solver/inner_conv/mode_finite.py (as front_slope.py does).  The left null vector is taken from an SVD here, not by inverse
iteration.  Norms are Euclidean on the scaled coefficients.  In |(A + 2)x|, the last power J is left out, as
mode_finite.residual_known does, because y_(J+1) is missing there."""
import os
import sys

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = "nok" if "--mutate=nok" in sys.argv else ""
sys.argv = sys.argv[:1]
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "inner_conv"))
import mode_finite as F  # noqa: E402


def run(path, J, M, s=0.6):
    st = F.State(path, D="inf")
    J, M = min(J, st.J), min(M, st.M)
    bg = st.series(J)
    L, a = st.L, st.a
    p = F.Pencil(st, J, M, s)
    mul = lambda x, y: np.convolve(x, y)[L:3 * L + 1]

    def prod(P, Q):
        R = np.zeros_like(P)
        for i in range(J + 1):
            for j in range(J + 1 - i):
                R[i + j] += mul(P[i], Q[j])
        return R

    def du(P):                                   # d/du = (1 - v)^2 d/dv / a
        k = np.arange(J + 1)[:, None]
        R = -2 * k * P
        R[:-1] += k[1:] * P[1:]
        R[1:] += (k[1:] - 1) * P[:-1]
        return R / a

    sc = (s ** np.arange(J + 1))[:, None]
    sel = lambda P: (P[:, L + p.mo] * sc).ravel()
    Y, Z, E, c, W, B = (bg[x] for x in ("Y", "Z", "E", "c", "W", "B"))
    xt = (prod(c, W), prod(c, B))
    xs = (du(Y), du(Z))
    b = np.concatenate([sel(x) for x in xs])
    Q = p.A + 2 * np.eye(p.n)
    U = sl.svd(Q, check_finite=False)[0]
    psi = U[:, -1]

    def shift(P, m):
        S = np.zeros_like(P)
        if m > 0:
            S[:, 2 * m:] = P[:, :-2 * m]
        elif m < 0:
            S[:, :2 * m] = P[:, -2 * m:]
        else:
            S = P.copy()
        return S

    vs = [np.concatenate([sel(shift(x, m)) for x in xt]) for m in (-1, 0, 1, 2)]
    pv = max(abs(np.vdot(psi, v)) / np.linalg.norm(v) for v in vs)
    pb = abs(np.vdot(psi, b)) / np.linalg.norm(b)
    ks = E[0] / 2                                # gamma(0) of the shift vector, a series in theta
    kxt = np.concatenate([sel(np.array([mul(ks, x[j]) for j in range(J + 1)])) for x in xt])
    cut = lambda v: v.reshape(2, p.Jn, p.no)[:, :-1].ravel()
    if MUT == "nok":
        kxt = 0 * kxt
    Ab = cut(Q @ b)
    res = np.linalg.norm(Ab - cut(kxt))
    return dict(pv=pv, pb=pb, ratio=pv / pb, rel_Ab=np.linalg.norm(Ab) / np.linalg.norm(cut(b)),
                res_k=res / np.linalg.norm(cut(kxt)) if MUT != "nok" else res / np.linalg.norm(Ab), res_b=res / np.linalg.norm(cut(b)))


if __name__ == "__main__":
    bad = 0
    res = {}
    for J, M in ((30, 9), (44, 13)):
        r = res[J] = run(ARGS[0], J, M)
        print(f"J {J} M {M}: |psi v|/|v| {r['pv']:.2e}, |psi b|/|b| {r['pb']:.2e}, ratio {r['ratio']:.2e}; |(A+2)b|/|b| {r['rel_Ab']:.3f}; "
              f"|(A+2)x_s - k_s x_time| / |k_s x_time| {r['res_k']:.2e}, / |x_s| {r['res_b']:.2e}")
    ok = res[44]["res_b"] < res[30]["res_b"] < 0.1
    print(f"[{'ok' if ok else 'FAIL'}] (A + 2) x_s = k_s x_time: the residual over |x_s| is below 0.1 and falls with the block")
    bad += not ok
    print("PASS" if not bad else "FAILED")
    sys.exit(1 if bad else 0)
