#!/usr/bin/env python3
"""no_echo_colloc.py [--D=4] [--j=0,1,2] [--M=32,40,48] [--X=1.08,1.04] [--csv=FILE]: the smooth solutions without an echo and all their spherical modes by
collocation on Chebyshev points of |x| <= X, a little beyond the light cone x = 1, so only functions smooth through the cone are represented.

Background: x^2 c' = c((x-c)p^2 + (x+c)m^2), x(x-c)p' = x c' p - c p + n/2 c(p+m), m(x) = p(-x), c(1) = 1, by Newton from the center series at the N of
no_echo_plane.py. Modes ~ (-t)^-lam: -lam x dp = d(rhs), lam dB = d((n-1+q)B), x dc' = d((n-1)c(1/B-1)), dc(0) = 0: a generalized eigenvalue problem
whose finite eigenvalues that agree between the last two M to 1e-6 and
do not move with X are the modes: B adds a band n - 1 + q(x), 0 < x < X, whose edges move with X and are printed as dropped. lam = 1 (shift of t) must appear; --mutate=lapse drops dc and must lose it."""
import csv
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig

ARGS = sys.argv[:]; sys.argv = ARGS[:1]
import no_echo as ne
import no_echo_plane as pl

sys.argv = ARGS; kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))


def grid(M, X):
    """2M points, no point at 0; differentiation matrix; flip; the even extension of a field given on the M points x > 0"""
    k = np.arange(2 * M); x = np.cos(np.pi * (k + 0.5) / (2 * M)); w = (-1.0)**k * np.sin(np.pi * (k + 0.5) / (2 * M)); d = x[:, None] - x[None, :] + np.eye(2 * M)
    D = w[None, :] / w[:, None] / d; np.fill_diagonal(D, 0); np.fill_diagonal(D, -D.sum(1)); return x * X, D / X, np.eye(2 * M)[::-1], np.vstack([np.eye(M), np.eye(M)[::-1]])


def value(x, X, at):
    """row that evaluates the interpolant at one point"""
    n = len(x); k = np.arange(n); w = (-1.0)**k * np.sin(np.pi * (k + 0.5) / n); r = w / (at - x); return r / r.sum()


def background(n, N, M, X):
    x, D, R, E = grid(M, X); r = np.sqrt(n - n * n / (2 * N)); h = x[:M]; one = value(x, X, 1.0) @ E; sr = ne.cone(n, -r / np.sqrt(2 * n), 10); at = lambda i, t: np.polyval(sr[i][::-1], t)
    in_ = np.sort(h[h < 0.95])[::-1]; sol = solve_ivp(ne.rhs, (0.95, in_[-1]), [at(i, -0.05) for i in range(3)], args=(n,), t_eval=in_, rtol=1e-11, atol=1e-13, method="DOP853").y       # in from the cone's own series
    Y = np.hstack([[at(i, h[h >= 0.95] - 1) for i in range(3)], sol]); C, p = Y[0], np.concatenate([Y[1], Y[2][::-1]])
    for it in range(60):
        cc, dc = E @ C, D @ (E @ C); m, dp = R @ p, D @ p; S = p + m
        f1 = (x**2 * dc - cc * ((x - cc) * p**2 + (x + cc) * m**2))[:M]; f2 = x * (x - cc) * dp - x * dc * p + cc * p - n / 2 * cc * S; f1[-1] = one @ C - 1; F = np.concatenate([f1, f2])
        d = lambda v: np.diag(v)
        J11 = (d(x**2) @ D @ E - d((x - cc) * p**2 + (x + cc) * m**2 + cc * (m**2 - p**2)) @ E)[:M]; J12 = (-d(2 * cc * (x - cc) * p) - d(2 * cc * (x + cc) * m) @ R)[:M]; J11[-1] = one; J12[-1] = 0
        J21 = d(-x * dp + p - n / 2 * S) @ E - d(x * p) @ D @ E; J22 = d(x * (x - cc)) @ D + d(-x * dc + cc - n / 2 * cc) - d(n / 2 * cc) @ R
        st = np.linalg.solve(np.block([[J11, J12], [J21, J22]]), -F); t = min(1.0, 0.3 / np.abs(st).max()); C, p = C + t * st[:M], p + t * st[M:]
        if np.abs(st).max() < 1e-12: break
    m = R @ p; b = np.mean((((E @ C) - x) * p - ((E @ C) + x) * m) / (2 * x)); return x, D, R, E, C, p, b * np.sqrt(2 * n), np.abs(st).max()


def modes(n, N, M, X):
    x, D, R, E, C, p, r, res = background(n, N, M, X); cc, m = E @ C, R @ p; dc, dp = D @ cc, D @ p; q = ((x - cc) * p**2 + (x + cc) * m**2) / x; B = (n - 1) / (n - 1 + q); G = x * dc; I = np.eye(2 * M); d = np.diag
    Zc = np.zeros((2 * M, M)) if kw.get("mutate") == "lapse" else E                                    # unknowns dc, dB (M each, even), dp (2M)
    qc, qp = d((m**2 - p**2) / x) @ Zc, d(2 * (x - cc) * p / x) + d(2 * (x + cc) * m / x) @ R; Gc, GB = d((n - 1) * (1 / B - 1)) @ Zc, -d((n - 1) * cc / B**2) @ E
    pc = d(x * dp - p + n / 2 * (p + m)) @ Zc + d(p) @ Gc; pB = d(p) @ GB; pp = -d(x * (x - cc)) @ D + d(G - cc + n / 2 * cc) + d(n / 2 * cc) @ R      # lam x dp = this
    z = lambda a, b: np.zeros((a, b)); A1 = np.hstack([(d(x) @ D @ E - Gc)[:M], -GB[:M], z(M, 2 * M)]); A1[-1] = 0; A1[-1, :M] = value(x, X, 0.0) @ E
    A2 = np.hstack([(d(B) @ qc)[:M], (d(n - 1 + q) @ E)[:M], (d(B) @ qp)[:M]]); A = np.vstack([A1, A2, np.hstack([pc, pB, pp])]); W = np.zeros((4 * M, 4 * M)); W[M:2 * M, M:2 * M] = np.eye(M); W[2 * M:, 2 * M:] = d(x)
    l = eig(A, W, right=False); return r, res, l[np.isfinite(l) & (np.abs(l) < 60)]


if __name__ == "__main__":
    Ms = [int(a) for a in kw.get("M", "32,40,48").split(",")]; Xs = [float(a) for a in kw.get("X", "1.08,1.04").split(",")]; rows, bad = [], 0
    for D in map(float, kw.get("D", "4").split(",")):
        n = D - 2; Ns = pl.roots(n, 1 + max(int(a) for a in kw.get("j", "0,1,2").split(","))); Ns = Ns if min(abs(v - (n + 1) / 2) for v in Ns) < 1e-6 else [(n + 1) / 2] + Ns
        for j in map(int, kw.get("j", "0,1,2").split(",")):
            Nj = Ns[j] + (1e-4 if abs(Ns[j] - round(Ns[j])) < 1e-6 else 0); L = [modes(n, Nj, M, Xs[0]) for M in Ms[-2:]]; other = modes(n, Nj, Ms[-1], Xs[1])[2]; good, moved = [], []
            for a in L[-1][2]:
                e, eX = np.abs(L[0][2] - a).min(), np.abs(other - a).min()
                if a.real > -1.5 and e < 1e-5 * max(1, abs(a)): (good if eX < 1e-6 * max(1, abs(a)) else moved).append((a, max(e, eX)))
            moved.sort(key=lambda v: v[0].real)
            good.sort(key=lambda v: -v[0].real); ok = any(abs(a - 1) < 1e-5 for a, _ in good); bad += not ok
            print(f"D {D:g} r_{j} = {L[-1][0]:.10f} (from N {np.sqrt(n - n * n / 2 / Ns[j]):.10f}, Newton {L[-1][1]:.0e}) modes with Re > -1.5: " + ", ".join(f"{a.real:.6f}{a.imag:+.6f}i ({e:.0e})" if abs(a.imag) > 1e-7 else f"{a.real:.7f} ({e:.0e})" for a, e in good) + (f"; dropped, moves with X: {len(moved)}, real parts {moved[0][0].real:.4f} to {moved[-1][0].real:.4f}" if moved else "") + ("  OK" if ok else "  FAIL: no 1"), flush=True)
            rows += [[f"{D:g}", j, f"{L[-1][0]:.10f}", f"{a.real:.9f}", f"{a.imag:.9f}", f"{e:.1e}"] for a, e in good]
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["D", "j", "r", "re", "im", "change"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
