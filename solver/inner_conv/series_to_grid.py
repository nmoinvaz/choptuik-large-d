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
agrees to 1.8e-7 in every field, and each mutation misses by 1e-3 or more.
Solution 3 at D 12 (M 41, J 330) agrees with a 32-point grid solve (raw I1326-1326s3/states_for_rt/D12.npz) to 3.3e-6 in Delta."""
import json
import sys

import numpy as np

from conv_v import ConvV


class Past(Exception):
    """a point outside the range of the lapse"""


class Fields:
    """Y, Z and c of a series state at any u and theta"""
    def __init__(s, path):
        z = np.load(path); s.q = q = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s.n = 1 / float(z["e"]); s.Y, s.Z, s.w = q.unpack(z["x"])
        s.Y, s.Z = s.Y[:, :-1], s.Z[:, :-1]
        for i in range(8):                                              # the lapse as far out as the cone's Newton steps go: at D 9.5 past v = 0.97
            s.c = s.lapse(top=1 - 0.03 * 1.5 ** -i)
            try: cone(s); return
            except Past: pass
        raise SystemExit("the light cone is past the range of the lapse")

    def at(s, F, u, th):
        v = u / (u + s.q.a); return np.real(np.einsum("ij,jk,ik->i", v[:, None] ** np.arange(len(F)), F, np.exp(1j * th[:, None] * s.q.mu)))

    def lapse(s, K=128, N=160, top=0.97):
        """c on N Chebyshev points of v in [0, top] and K theta: E + 2 e1 (1 + v (1 - v) d/dv) E = Q/2 + e1 u E (Q/2 - E) by Newton at each theta, then
        ln c = int E du/2.  In powers of v the same two equations amplify rounding by 1.15 a power (solution 3, D 10)."""
        q = s.q; a, e = q.a, q.e; e1 = e / (1 - e); g = np.cos(np.pi * np.arange(N) / (N - 1)); s.v = v = top * (1 - g) / 2; u = a * v / (1 - v); th = 2 * np.pi * np.arange(K) / K
        wt = (-1.0) ** np.arange(N); wt[[0, -1]] /= 2; s.bary = wt; dv = v[:, None] - v + np.eye(N); D = wt / wt[:, None] / dv; D[np.diag_indices(N)] = 0; D[np.diag_indices(N)] = -D.sum(1)
        Y, Z = (np.stack([s.at(F, u, np.full(N, t)) for t in th[:K // 2]], 1) for F in (s.Y, s.Z)); Q = (Y ** 2 + e * u[:, None] * Z ** 2) / 2
        lin = (1 + 2 * e1) * np.eye(N) + 2 * e1 * (v * (1 - v))[:, None] * D; E = Q / (1 + 2 * e1); s.tail = 0.0
        T = np.cos(np.pi * np.outer(np.arange(N), np.arange(N)) / (N - 1)); I = np.zeros((N, N))              # I: the integral from v = 0 of the interpolant
        A = np.linalg.inv(T); n = np.arange(N); up = lambda f: np.polynomial.chebyshev.chebint(f, lbnd=1)
        for m in n: I[:, m] = -top / 2 * np.polynomial.chebyshev.chebval(g, up(A[:, m]))
        for i in range(K // 2):                                         # E, even in the harmonics, repeats after half a period
            for _ in range(60):
                x = E[:, i]; r = lin @ x - Q[:, i] - e1 * u * x * (Q[:, i] - x); d = np.linalg.solve(lin - np.diag(e1 * u * (Q[:, i] - 2 * x)), r); E[:, i] = x - d
                if np.abs(d).max() < 1e-13 * np.abs(E[:, i]).max(): break
            else: raise SystemExit(f"E does not converge at theta {th[i]:.3f}: last step {np.abs(d).max():.1e}")
        s.tail = float(np.abs((A @ E)[-4:]).max()); E = np.hstack([E, E]); c = np.exp(I @ (E * (a / (1 - v) ** 2)[:, None]) / 2); s.kc = np.fft.fftfreq(K, 1 / K); return np.fft.fft(c, axis=1) / K

    def lapse_at(s, u, th):
        """c and dc/du = c E/2 at any u and theta, from the interpolant in v"""
        q = s.q; v = u / (u + q.a)
        if not v.max() <= s.v[-1]: raise Past(f"u {u.max():.3f} is past the range of the lapse")
        d = v[:, None] - s.v; hit = np.abs(d) < 1e-14; w = s.bary / np.where(hit, 1, d); w = np.where(hit.any(1)[:, None], hit, w); w = w / w.sum(1)[:, None]
        return np.real(np.einsum("ij,jk,ik->i", w, s.c, np.exp(1j * th[:, None] * s.kc)))


def cone(f, scale=1.0, N=128):
    """the harmonics of X with X - w X' = c(X^2/n, theta), by Newton; returns X(theta) and w X'(theta) as functions, and the last step"""
    th = 2 * np.pi * np.arange(N) / N; k = np.fft.fftfreq(N, 1 / N); X = np.ones(N); B = np.exp(1j * th[:, None] * k); k[N // 2] = 0
    L = np.real(B @ np.diag(1 - 1j * f.w * k) @ np.conj(B.T)) / N
    for i in range(60):
        h = 1e-6 * X; c = f.lapse_at(X * X / f.n, th); dc = (f.lapse_at((X + h) ** 2 / f.n, th) - f.lapse_at((X - h) ** 2 / f.n, th)) / (2 * h)
        step = np.linalg.solve(L - np.diag(dc), L @ X - c); X = X - step * min(1, 0.3 / np.abs(step / X).max()); d = np.abs(step).max()
        if d < 1e-13 * X.max(): break
    H = np.fft.fft(X) / N * scale; ev = lambda c, t: np.real(np.exp(1j * t[:, None] * k) @ c); return (lambda t: ev(H, t)), (lambda t: ev(1j * f.w * k * H, t)), d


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
        return p, m, f.lapse_at(u, t) / (Xt - wX(t))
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
    h = np.abs(np.fft.fft(np.concatenate([z[:M], -z[:M]])))[1:M:2]; kept = h[-3:].max() / h.max()
    print(f"p1's last three harmonics are {kept:.0e} of its first" + (": take more points, --M" if kept > 1e-6 else ""))
    if a[0] == "make":
        keep = {k: meta[k] for k in ("D", "D_str", "nodes", "kt", "kc", "ks", "form", "hmob", "segs", "plan_tol") if k in meta}; o = np.zeros(len(z))
        np.savez(a[3], zh=z, **{k: o for k in ("zl", "z2", "z3", "z4", "z5", "z6", "z7")}, meta=json.dumps(dict(keep, M=M, kfreeze=None, solved=False, parts=1, source="series_to_grid.py")))
        print(f"wrote {a[3]}: M {M}, {len(z)} unknowns, not solved"); return 0
    A, B = split(z, M, len(x)), split(old, M0, len(x)); worst = abs(z[-1] - old[-1]); print(f"{'Delta':>16} {worst:.2e}")
    for k in A: e = np.abs(A[k] - B[k]).max(); worst = max(worst, e / np.abs(B[k]).max()); print(f"{k:>16} {e:.2e} of {np.abs(B[k]).max():.3g}")
    tol = float(kw.get("tol", 1e-6)); print(f"largest relative difference {worst:.2e}: {'ok' if worst < tol else 'ABOVE'} {tol:g}"); return int(worst >= tol)


if __name__ == "__main__": sys.exit(main())
