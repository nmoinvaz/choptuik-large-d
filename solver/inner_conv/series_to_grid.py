#!/usr/bin/env python3
"""series_to_grid.py: a state of the center series (conv_v.py) as a state of the full solver in Gundlach's form (form_s.py) (#1326).

    series_to_grid.py make SERIES.npz LIKE.npz OUT.npz [--M=48]      OUT.npz: the series solution in LIKE's layout (nodes, orders of the series)
    series_to_grid.py compare SERIES.npz GRID.npz [--tol=1e-6]       the same without a file: the largest difference by field from GRID, exit 1 above --tol
        --mutate=clock|cone|swap     the center's clock kept, the light cone at the wrong place by 0.1%, p and m exchanged; compare must then fail

The series has the metric ds^2 = -c^2 b dt^2 + b dr^2 + r^2 dOmega_n with c = 1 at the center, theta = -w ln|t|, u = r^2/(n t^2), p - m = sqrt(u) Y and
p + m = u Z/sqrt(n) (conv.py). The grid state has the time t' in which the past light cone is r = |t'|, the coordinate x = r/|t'| and c = 1 at x = 1.

  1  The cone in the center's time is r = X(theta)|t|. An ingoing light ray has dr/dt = -c, so X - w X' = c(u = X^2/n, theta).
  2  On each slice |t'| = X|t|, so theta' = theta - w ln X, x = sqrt(n u)/X and c' = c/(X - w X').
  3  p, m and b are the same functions on the slice. At the center p = p1 x with p1 = Y(0, theta) X/(2 sqrt(n)).

The origin of theta' is LIKE's: the shift makes the first harmonic of p1 have LIKE's phase. Float64: OUT.npz is a start for form_s.py's Newton, not a
solved state. Test: solution 1 at D 74 from the series (M 17, J 120) against the grid state solved without it (raw I1326-dh370/low/known/D74_h13_M32.npz)
agrees to 1.8e-7 in every field, and each mutation misses by 1e-3 or more."""
import json
import sys

import numpy as np

from conv_v import ConvV


class Fields:
    """Y, Z and c of a series state at any u and theta"""
    def __init__(s, path):
        z = np.load(path); s.q = q = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s.n = 1 / float(z["e"]); s.Y, s.Z, s.w = q.unpack(z["x"])
        s.Y, s.Z = s.Y[:, :-1], s.Z[:, :-1]; s.c = s.lapse()

    def at(s, F, u, th):
        v = u / (u + s.q.a); return np.real(np.einsum("ij,jk,ik->i", v[:, None] ** np.arange(len(F)), F, np.exp(1j * th[:, None] * s.q.mu)))

    def lapse(s, K=128):
        """ln c = int E du/2 by the E and c recursions of conv_v.res, here on a grid of theta: every product is one of values in theta"""
        q = s.q; J, a, e = q.J, q.a, q.e; e1 = e / (1 - e); th = 2 * np.pi * np.arange(K) / K; B = np.exp(1j * th[:, None] * q.mu)
        Y, Z = (np.real(F @ B.T) for F in (s.Y, s.Z)); mul = lambda A, C, k, l0=0: sum(A[l] * C[k - l] for l in range(l0, k + 1))
        ZZ = np.array([mul(Z, Z, k) for k in range(J + 1)]); uZZ = np.zeros_like(ZZ); uZZ[1:] = a * np.cumsum(ZZ, 0)[:-1]
        E, uE, X, c = (np.zeros((J + 1, K)) for _ in range(4)); c[0] = 1; cum = np.zeros(K)
        for k in range(J + 1):
            h = Q = (mul(Y, Y, k) + e * uZZ[k]) / 2; uE[k] = a * cum
            if k: h = Q + e1 * mul(uE, X, k, 1) + 2 * e1 * (k - 1) * E[k - 1]
            E[k] = h / (1 + 2 * e1 * (1 + k)); X[k] = Q - E[k]; cum = cum + E[k]
            if k < J: c[k + 1] = (a * mul(c, E, k) / 2 + 2 * k * c[k] - (k - 1) * (c[k - 1] if k > 1 else 0)) / (k + 1)
        s.tail = np.abs(c[-1]).max(); C = np.fft.fft(c, axis=1) / K; return C[:, q.mu % K]


def cone(f, scale=1.0, N=128):
    """the harmonics of X with X - w X' = c(X^2/n, theta), by iteration; returns X(theta) and w X'(theta) as functions"""
    th = 2 * np.pi * np.arange(N) / N; k = np.fft.fftfreq(N, 1 / N); k[N // 2] = 0; X = np.ones(N)
    for i in range(200):
        H = np.fft.fft(f.at(f.c, X * X / f.n, th)) / N / (1 - 1j * f.w * k); new = np.real(np.fft.ifft(H * N)); d = np.abs(new - X).max(); X = new
        if d < 1e-15 * X.max(): break
    H = H * scale; ev = lambda c, t: np.real(np.exp(1j * t[:, None] * k) @ c); return (lambda t: ev(H, t)), (lambda t: ev(1j * f.w * k * H, t)), d


def convert(f, x, M, like, mutate=None):
    """the unknowns p1, c0 | p, m, c at each node x | m at x = 1 | Delta on M points, theta' = pi i/M, in the order of form_s.py"""
    X, wX, err = cone(f, 1.001 if mutate == "cone" else 1.0)
    if mutate == "clock": X, wX = (lambda t: np.ones(len(t))), (lambda t: np.zeros(len(t)))
    def back(tp):                                                   # theta from theta' = theta - w ln X(theta)
        t = tp.copy()
        for _ in range(100): t = tp + f.w * np.log(X(t))
        return t
    def fields(tp, xg):
        t = back(tp); Xt = X(t); u = (xg * Xt) ** 2 / f.n; y, z = f.at(f.Y, u, t), f.at(f.Z, u, t); s, d = u * z / np.sqrt(f.n), np.sqrt(u) * y
        p, m = (s + d) / 2, (s - d) / 2
        if mutate == "swap": p, m = m, p
        return p, m, f.at(f.c, u, t) / (Xt - wX(t))
    def center(tp):
        t = back(tp); Xt = X(t); return f.at(f.Y, 0 * t, t) * Xt / (2 * np.sqrt(f.n)), 1 / (Xt - wX(t))
    first = lambda g, N: np.sum(g * np.exp(-1j * np.pi * np.arange(N) / N)); N = 2 * M; g = np.pi * np.arange(N) / N
    shift = np.angle(first(like, len(like))) - np.angle(first(center(g)[0], N))                                   # p1(theta' + shift) has like's phase
    tp = np.pi * np.arange(M) / M + shift; p1, c0 = center(tp); out = [p1, c0]
    for xg in x: out += fields(tp, xg)
    _, mh, ch = fields(tp, 1.0); out += [mh, [2 * np.pi / f.w]]
    return np.concatenate(out), dict(cone_step=err, c_at_cone=float(np.abs(ch - 1).max()), X=(float(X(g).min()), float(X(g).max())), shift=float(shift))


def split(z, M, K):
    names = ["p1", "c0"] + [f"{q} at node {i + 1}" for i in range(K) for q in ("p", "m", "c")] + ["m at the cone"]
    return {k: z[i * M:(i + 1) * M] for i, k in enumerate(names)}


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    mutate = kw.get("mutate"); assert mutate in (None, "clock", "cone", "swap") and a[0] in ("make", "compare"), __doc__
    f = Fields(a[1]); d = np.load(a[2]); meta = json.loads(str(d["meta"])); M0, x = int(meta["M"]), [float(v) for v in meta["nodes"]]; old = d["zh"]
    assert abs(float(meta["D"]) - 2 - f.n) < 1e-9 * f.n and len(old) == 3 * M0 * (len(x) + 1) + 1, "another D, or not a state of form S"
    M = int(kw.get("M", M0)); z, info = convert(f, x, M, old[:M0], mutate)
    print(f"cone: {info['X'][0]:.6f} <= r/|t| <= {info['X'][1]:.6f}, iteration {info['cone_step']:.0e}, |c' - 1| {info['c_at_cone']:.0e}, shift {info['shift']:.6f}; Delta {z[-1]:.12f}")
    if a[0] == "make":
        keep = {k: meta[k] for k in ("D", "D_str", "nodes", "kt", "kc", "ks", "form", "hmob", "segs", "plan_tol") if k in meta}; o = np.zeros(len(z))
        np.savez(a[3], zh=z, **{k: o for k in ("zl", "z2", "z3", "z4", "z5", "z6", "z7")}, meta=json.dumps(dict(keep, M=M, kfreeze=None, solved=False, parts=1, source="series_to_grid.py")))
        print(f"wrote {a[3]}: M {M}, {len(z)} unknowns, not solved"); return 0
    A, B = split(z, M, len(x)), split(old, M0, len(x)); worst = abs(z[-1] - old[-1]); print(f"{'Delta':>16} {worst:.2e}")
    for k in A: e = np.abs(A[k] - B[k]).max(); worst = max(worst, e / np.abs(B[k]).max()); print(f"{k:>16} {e:.2e} of {np.abs(B[k]).max():.3g}")
    tol = float(kw.get("tol", 1e-6)); print(f"largest relative difference {worst:.2e}: {'ok' if worst < tol else 'ABOVE'} {tol:g}"); return int(worst >= tol)


if __name__ == "__main__": sys.exit(main())
