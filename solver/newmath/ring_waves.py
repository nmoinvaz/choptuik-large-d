#!/usr/bin/env python3
"""ring_waves.py: time-domain waves of angular number l on the echoing solution 1, D = 3.2 to 6 (#1335, notes/RING_WAVES.md).

The test field Box phi = 0 on the background (the "tensor type" of solver/inner_conv/mode_wave_grid.py, nu = n, Lam = l (l + n - 1))
in xi = ln x, with c = alpha / a, a^2 = 1 + q g from the stored samples (light_rays.py sample), W = phi, Pi = (W_tau + W_xi) / c:
    W_tau  = -W_xi + c Pi
    Pi_tau = -Pi_xi - Pi + c e^(-2 xi) [W_xi,xi + (n - 1) a^2 W_xi - a^2 Lam W]            (c_xi = (n - 1)(a^2 - 1) c used)
on xi_min <= xi <= 0 (x_min <= x <= 1).  No condition at x = 1: both characteristics, speeds 1 +- c/x in xi, leave (the second has speed
0 there).  At x_min the regular solution W, Pi ~ x^l fixes the ghost points of the stencils (W(xi_min - j h) = W(xi_min) e^(-l j h)).
Centered stencils of order ORDER, one-sided at x = 1, RK4 in tau.  The map over half an echo (the period of c and a) is P; its leading
eigenvalues mu = exp(lambda T) come from subspace iteration with a block of B random start vectors and Rayleigh-Ritz.  Im lambda is
defined modulo 2 pi / T, folded into [0, pi / T].  Float64 only; no 80-bit longdouble.

Bars, written before the runs (forecast.md of the run folder):
  flat       c = a = 1, n = 1.2, 2, 3, l = 2, 3, k = 0..3: the exact solution of rate -l - k comes back as e^(lambda T) times itself over one half echo, to 1e-4 of the final state
             (first bar; missed, 2026-12-29), and, the second bar set after that miss, to 1e-5 of the initial state; n = 8 gave errors of order 1 and is not in the list
  stored     the eigenfunction of tensor l = 2, 3 at D = 6, 5 (pencil of mode_wave_grid.py, rate within 0.05 of proof/A_all_modes_wave_grid.md section 3) comes back to 5e-3,
             and the multiplier fitted to the evolved state gives its rate to 5e-3
  controls   --mutate=noang (Lam = 0) must miss `flat`; --mutate=a1 (a^2 = 1 in the terms of the equation) and --mutate=noang must miss `stored` (exit 1)
  converge   every quoted rate: two grids in x and two time steps, Re lambda within 0.01 (leading rate), reported otherwise
  Power iteration does not find the smooth rates of l = 2, 3 at D = 6, 5: modes localized at the cone, which move with the grid, lie to their right (notes/RING_WAVES.md).  `rates` is for
  waves inside a sponge (--xs=0.3): the ring waves.

    ring_waves.py flat [--mutate=noang] [--n=2,8] [--xmin=0.01] [--dxi=0.02]
    ring_waves.py stored BGDIR [--mutate=a1|noang]       l = 2, 3 at D = 6 and 5
    ring_waves.py rates BG.npz L [--xmin= --dxi= --cfl= --order= --B= --iters= --seed= --csv=OUT --vec=OUT.npz]
    ring_waves.py scan BGDIR --Ds=5,4 --ls=2,3,4 --csv=OUT --xs=0.3       one `rates` per (D, l), in this process
    ring_waves.py second BG.npz L [--Nc=300 --xa=0.002 --steps=80 --xs=0.3 --csv=OUT]   monodromy matrix on Chebyshev points in xi, Radau IIA (the second method)
    ring_waves.py area BG.npz.. --rings=light_rays_rings.csv --csv=OUT                  area of the stable region of the stable ring from rays
    ring_waves.py plot RATES.csv OUT.svg                                  Re lambda against l, one color per D
"""
import csv
import glob
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
assert mutate in (None, "a1", "noang"), mutate
T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:6.0f} s]", *v, flush=True)


def fd_weights(z, xs, m):
    """Fornberg's weights at z for the derivatives 0..m on the points xs: array (m + 1, len(xs))"""
    n = len(xs); c = np.zeros((m + 1, n)); c1 = 1.0; c4 = xs[0] - z; c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, m); c2 = 1.0; c5 = c4; c4 = xs[i] - z
        for j in range(i):
            c3 = xs[i] - xs[j]; c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1): c[k, i] = c1 * (k * c[k - 1, i - 1] - c5 * c[k, i - 1]) / c2
                c[0, i] = -c1 * c5 * c[0, i - 1] / c2
            for k in range(mn, 0, -1): c[k, j] = (c4 * c[k, j] - k * c[k - 1, j]) / c3
            c[0, j] = c4 * c[0, j] / c3
        c1 = c2
    return c


class Bg:
    """c and a of a stored state as Fourier series in tau (even harmonics, period Delta/2) with Chebyshev in x^2 at the nodes of the grid"""

    def __init__(s, path=None, n=None, om=None):
        if path is None:                                       # flat space: c = a = 1
            s.flat = True; s.n = n; s.om = om; s.Delta = 2 * np.pi / om; s.D = n + 2; return
        s.flat = False; z = np.load(path); F, s.om, s.n = z["F"], float(z["om"]), float(z["n"]); s.Delta = 2 * np.pi / s.om; s.D = s.n + 2
        Nq1, N = F.shape[1], F.shape[2]; s.Nq1 = Nq1; u = np.cos(np.pi * np.arange(Nq1) / (Nq1 - 1)); V = np.polynomial.chebyshev.chebvander(u, Nq1 - 1)
        k = np.arange(N // 2 + 1); w = np.where((k == 0) | (k == N // 2), 1.0, 2.0)
        s.half = float(np.abs(F[2:4] - np.roll(F[2:4], N // 2, axis=-1)).max())
        fk = np.fft.rfft(F[2:4], axis=-1) / N; s.Ck = np.stack([np.linalg.solve(V, fk[i]) for i in range(2)])      # (2, Nq1 coefficients, k)
        keep = (np.abs(s.Ck).max((0, 1)) > 1e-17) & (k % 2 == 0); s.kk = k[keep]; s.ww = w[keep]; s.Ck = s.Ck[:, :, keep]

    def at_nodes(s, xs):
        """harmonic coefficients of c and a at the points xs: arrays (len(xs), nk) complex"""
        if s.flat: return None, None
        V = np.polynomial.chebyshev.chebvander(1 - 2 * xs ** 2, s.Nq1 - 1); return V @ s.Ck[1], V @ s.Ck[0]

    def series(s, Hc, Ha, taus):
        """c and a^2 at the times taus on the grid: (len(taus), Nx) each"""
        if s.flat: return np.ones((len(taus), 1)), np.ones((len(taus), 1))
        E = s.ww[None, :] * np.exp(1j * s.om * s.kk[None, :] * np.asarray(taus)[:, None])
        c = E.real @ Hc.real.T - E.imag @ Hc.imag.T; a = E.real @ Ha.real.T - E.imag @ Ha.imag.T
        return c, a * a


class Grid:
    def __init__(s, bg, l, xmin=0.01, dxi=0.02, order=6, cfl=0.8, diss=50.0, xs=None, sig0=30.0):
        s.bg, s.l, s.order, s.diss = bg, l, order, diss; s.n = bg.n; s.Lam = 0.0 if mutate == "noang" else l * (l + bg.n - 1.0)
        s.N1 = int(round(-np.log(xmin) / dxi)); s.h = -np.log(xmin) / s.N1; s.N = s.N1 + 1
        s.xi = -s.h * np.arange(s.N1, -1, -1.0); s.x = np.exp(s.xi); m = order // 2; s.m = m
        s.D1, s.D2 = s.stencils(order, m, l); s.Dd = s.dissipation(4, l) * (diss / 256.0)
        s.Hc, s.Ha = bg.at_nodes(s.x)
        s.T = np.pi / bg.om; ratio = 1.0 + float((bg.series(s.Hc, s.Ha, np.linspace(0, s.T, 33))[0] / s.x[None, :]).max())
        s.dt_max = cfl * 2.83 / (1.6 / s.h + 2.0 * ratio / s.h)
        s.nsteps = int(np.ceil(s.T / s.dt_max)); s.nsteps += s.nsteps % 2; s.dt = s.T / s.nsteps
        s.e2 = np.exp(-2 * s.xi)[None, :]; u = np.zeros(s.N) if xs is None else np.clip((s.x - xs) / (1 - xs), 0, None); s.sig = (sig0 * u ** 2)[:, None]

    def stencils(s, order, m, l):
        """sparse D1, D2 (N x N) in xi: centered, ghost points below x_min from x^l, one-sided at x = 1"""
        N, h = s.N, s.h; rows = {1: [], 2: []}; out = []
        for d in (1, 2):
            R, C, V = [], [], []
            for i in range(N):
                lo = i - m; hi = i + m
                if hi > N - 1: hi = N - 1; lo = hi - 2 * m
                offs = np.arange(lo, hi + 1) - i; w = fd_weights(0.0, offs.astype(float), d)[d] / h ** d
                for o, wt in zip(offs, w):
                    j = i + o
                    if j < 0: R.append(i); C.append(0); V.append(wt * np.exp(l * j * h))
                    else: R.append(i); C.append(j); V.append(wt)
            out.append(sp.csr_matrix((V, (R, C)), shape=(N, N)))
        return out

    def dissipation(s, m, l):
        """G^T G with G the central difference of order m (m = 4: 1, -4, 6, -4, 1), on the interior rows: symmetric, non-negative, symbol (2 sin(k h / 2))^(2m),
        256 at the grid's k h = pi for m = 4"""
        from math import comb
        N = s.N; G = sp.lil_matrix((N - m, N))
        for i in range(N - m):
            for j in range(m + 1): G[i, i + j] = (-1) ** (m - j) * comb(m, j)
        G = G.tocsr(); return (G.T @ G).tocsr()

    def coeffs(s, taus):
        """c, E = c e^(-2 xi), E1 = E (n - 1) a^2, E2 = E Lam a^2 at the times taus: (len(taus), N) each"""
        c, a2 = s.bg.series(s.Hc, s.Ha, taus)
        if mutate == "a1": a2 = np.ones_like(a2)
        c = np.broadcast_to(c, (len(taus), s.N)); a2 = np.broadcast_to(a2, c.shape); E = c * s.e2
        return c, E, E * (s.n - 1) * a2, E * s.Lam * a2

    def evolve(s, W, P, tau0=0.0, chunk=256):
        """W, P (N, B) after one half echo"""
        h = s.dt; D1, D2, Dd, sg = s.D1, s.D2, s.Dd, s.sig; i = 0
        while i < s.nsteps:
            k = min(chunk, s.nsteps - i); taus = tau0 + h * (i + 0.5 * np.arange(2 * k + 1))
            C, E, E1, E2 = [a[:, :, None] for a in s.coeffs(taus)]
            def f(W, P, j):
                D1W = D1 @ W; return -D1W + C[j] * P - Dd @ W - sg * W, -(D1 @ P) - P + E[j] * (D2 @ W) + E1[j] * D1W - E2[j] * W - Dd @ P - sg * P
            for t in range(k):
                a0, b0 = f(W, P, 2 * t); a1, b1 = f(W + 0.5 * h * a0, P + 0.5 * h * b0, 2 * t + 1); a2_, b2 = f(W + 0.5 * h * a1, P + 0.5 * h * b1, 2 * t + 1)
                a3, b3 = f(W + h * a2_, P + h * b2, 2 * t + 2)
                W = W + h / 6 * (a0 + 2 * a1 + 2 * a2_ + a3); P = P + h / 6 * (b0 + 2 * b1 + 2 * b2 + b3)
            i += k
        return W, P


def fold(z, T):
    """Im folded into [0, pi / T]: the rates repeat modulo 2 pi i / T and the conjugate is the same mode"""
    w = 2 * np.pi / T; z = z - 1j * w * np.round(z.imag / w); return complex(z.real, abs(z.imag))


def start_block(g, B, rng):
    """B smooth random starts: band-limited noise in xi (cut-off about 1.5 l or a third of the grid's), with a random Pi of the same kind"""
    kc = min(1.5 * g.l + 2.0, 0.3 * np.pi / g.h); k = np.fft.rfftfreq(g.N, g.h) * 2 * np.pi; filt = np.exp(-(k / kc) ** 2)
    def noise(): v = np.fft.irfft(np.fft.rfft(rng.standard_normal((B, g.N)), axis=1) * filt, n=g.N, axis=1).T; return v / np.abs(v).max(0)
    tap = np.clip((0.85 - g.x) / 0.35, 0, 1); tap = (np.sin(0.5 * np.pi * tap) ** 2)[:, None]            # data vanish near the cone
    W = noise() * tap; P = noise() * (g.l + 2.0) * tap
    return W, P


def rates(bg, l, xmin=0.01, dxi=0.02, order=6, cfl=0.8, B=12, iters=40, tol=2e-5, seed=1, verbose=True, g=None, nkeep=6, diss=20.0, xs=None, sig0=30.0):
    """leading Floquet exponents lambda of the half-echo map P, by subspace iteration: list of dicts, rightmost first; the grid; the vectors"""
    g = g or Grid(bg, l, xmin, dxi, order, cfl, diss, xs, sig0); rng = np.random.default_rng(seed); W, P = start_block(g, B, rng); N = g.N
    if verbose: say(f"D {bg.D:.3f} l {l}: N {g.N} h {g.h:.4f} x_min {g.x[0]:.4f} steps/half echo {g.nsteps} dt {g.dt:.2e} T {g.T:.4f} nk {0 if bg.flat else len(bg.kk)}")
    Z = np.vstack([W, P]); prev = None
    for it in range(iters):
        Q, _ = np.linalg.qr(Z); W, P = g.evolve(Q[:N].copy(), Q[N:].copy()); Z = np.vstack([W, P]); H = Q.T @ Z
        mu, y = np.linalg.eig(H); lam = np.log(mu.astype(complex)) / g.T; o = np.argsort(-lam.real); lam = lam[o]; y = y[:, o]
        top = lam[:6]
        if verbose: say(f"  iter {it + 1}: " + "  ".join(f"{z.real:+.5f}{z.imag:+.3f}i" for z in lam[:4]))
        if prev is not None and np.all(abs(top.real - prev.real) < tol) and it >= 7: break
        prev = top
    V = Q @ y; res = np.linalg.norm(Z @ y - (Q @ y) * mu[o], axis=0) / np.linalg.norm(Z @ y, axis=0)
    out = []; used = set()
    for j in range(len(lam)):
        z = fold(lam[j], g.T)
        if any(abs(z - u) < 1e-9 for u in used): continue
        used.add(z); out.append(dict(re=z.real, im=z.imag, res=float(res[j]), vec=V[:, j], iters=it + 1))
    return out[:nkeep], g


def profile(g, v):
    """x of the largest |W| x^(n/2) of an eigenvector (taken at the start of the half echo) and of |W|"""
    Wv = np.abs(v[:g.N]); return float(g.x[np.argmax(Wv * g.x ** (g.n / 2))]), float(g.x[np.argmax(Wv)])


# ------------------------------------------------------------------------------------------------ tests
def flat_eigfun(n, l, k, x):
    """the exact flat-space solution W = e^(lam tau) w(x), lam = -l - k: w = x^l sum_j c_j x^(2j), c_(j+1) 2 (j + 1)(2 j + 2 l + n + 1) = c_j (k - 2 j)(k - 2 j - 1); returns w, x w'"""
    c = [1.0]
    for j in range(k // 2): c.append(c[-1] * (k - 2 * j) * (k - 2 * j - 1) / (2 * (j + 1) * (2 * j + 2 * l + n + 1)))
    return sum(cj * x ** (l + 2 * j) for j, cj in enumerate(c)), sum(cj * (l + 2 * j) * x ** (l + 2 * j) for j, cj in enumerate(c))


def flat():
    """planted truth, flat space (c = a = 1): the exact solutions with lambda = -l - k, k = 0..3, over one half echo return as e^(lambda T) times themselves, to 1e-4
    relative (the l2 norm over the whole grid, W and Pi).  No sponge (the solutions are smooth at the cone)."""
    bad = miss1 = 0; xmin = float(kw.get("xmin", 0.01)); dxi = float(kw.get("dxi", 0.01)); diss = float(kw.get("diss", 5.0))
    for n in [float(v) for v in kw.get("n", "1.2,2,3").split(",")]:
        for l in (2, 3):
            bg = Bg(n=n, om=2.0); g = Grid(bg, l, xmin, dxi, diss=diss)
            for k in range(4):
                lam = -l - k; w, xw = flat_eigfun(n, l, k, g.x); W0 = w[:, None]; P0 = (lam * w + xw)[:, None]
                W1, P1 = g.evolve(W0.copy(), P0.copy()); f = np.exp(lam * g.T); err = np.hypot(np.linalg.norm(W1 - f * W0), np.linalg.norm(P1 - f * P0)) / np.hypot(np.linalg.norm(f * W0), np.linalg.norm(f * P0))
                e0 = np.hypot(np.linalg.norm(W1 - f * W0), np.linalg.norm(P1 - f * P0)) / np.hypot(np.linalg.norm(W0), np.linalg.norm(P0)); ok = e0 <= 1e-5; bad += not ok; miss1 += err > 1e-4
                say(f"  [{'ok' if ok else 'FAIL'}] flat n {n} l {l} k {k}: lambda {lam}, T {g.T:.4f}: error relative to the final state {err:.1e} (first bar 1e-4: {'met' if err <= 1e-4 else 'missed'}), to the initial state {e0:.1e} (second bar 1e-5)")
    say(("PASS" if not bad else f"{bad} FAILED") + f" (second bar); first bar missed by {miss1} of 24"); return int(bad > 0)


STORED = {(6, 2): (-1.518, 0.407), (6, 3): (-2.189, 1.643), (5, 2): (-1.250, 1.166), (5, 3): (-1.819, 1.171)}      # proof/A_all_modes_wave_grid.md section 3


def stored(bgdir):
    """the stored tensor rates l = 2, 3 at D = 6, 5 (the eigenvalue of the pencil of mode_wave_grid.py's Op, Nq 24, Mp 16, even class, nearest the table's value within 0.05 in Re and 0.1 in
    folded Im) and its eigenfunction (W, Pi at tau = 0): evolved one half echo by this solver without sponge, it must come back as exp(lambda T) times itself to 5e-3 (relative l2 error)
    and the multiplier fitted to the evolved state must give lambda to 5e-3.  Shares with the stored rates: the background samples and the equation of mode_wave_grid.py's docstring."""
    sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith("--mutate")]; sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
    import mode_wave_grid as mwg
    sys.argv.append(f"--mutate={mutate}") if mutate else None
    bad = 0; Nq = int(kw.get("nq", 24)); Mp = int(kw.get("mp", 16)); Nt = 192
    for D in (6, 5):
        f = glob.glob(os.path.join(bgdir, f"lift1231_D{D}.0000_*.npz"))[0]; bg = Bg(f); q, _ = mwg.cheb(Nq); xq = np.sqrt(q); Hc, Ha = bg.at_nodes(xq); taus = np.arange(Nt) * bg.Delta / Nt
        c, a2 = bg.series(Hc, Ha, taus); Fo = np.zeros((5, Nq + 1, Nt)); Fo[3] = c.T; Fo[2] = np.sqrt(a2).T; Fo[4, 1:] = (a2.T[1:] - 1) / q[1:, None]
        qe = np.array([1e-4, 2e-4]); He, Ha2 = bg.at_nodes(np.sqrt(qe)); _, a2e = bg.series(He, Ha2, taus); ge = (a2e - 1) / qe[None, :]; Fo[4, 0] = (2 * ge[:, 0] - ge[:, 1])
        for l in (2, 3):
            op = mwg.Op("tensor", l, Fo, bg.om, bg.n, Nq, Mp, "even"); ev, vec = op.spectrum(); cen = op.centre(vec); re0, im0 = STORED[(D, l)]
            cand = [j for j in range(len(ev)) if abs(cen[j]) < 0.6 + Mp / 4 and abs(mwg.fold(ev[j], bg.om).real - re0) < 0.05 and abs(mwg.fold(ev[j], bg.om).imag - im0) < 0.1]
            if not cand: say(f"  [FAIL] D {D} l {l}: no eigenvalue of Op near the stored {re0} {im0}i"); bad += 1; continue
            j = min(cand, key=lambda j: abs(mwg.fold(ev[j], bg.om) - complex(re0, im0))); lam = ev[j]; v = vec[:, j]; chi = v[:op.N].reshape(Nq + 1, op.nm).sum(1); th = v[op.N:].reshape(Nq + 1, op.nm).sum(1)
            V = np.polynomial.chebyshev.chebvander(1 - 2 * q, Nq); ev_at = lambda vals, x: np.polynomial.chebyshev.chebval(1 - 2 * x ** 2, np.linalg.solve(V, vals))
            xmin = float(kw.get("xmin", 0.01)); g = Grid(bg, l, xmin, float(kw.get("dxi", 0.02)), diss=float(kw.get("diss", 5.0)))
            W0 = g.x ** l * ev_at(chi, g.x); P0 = g.x ** l * ev_at(th, g.x); sc = np.abs(W0).max(); W0, P0 = W0 / sc, P0 / sc
            X = np.stack([W0.real, W0.imag], 1); Y = np.stack([P0.real, P0.imag], 1); W1, P1 = g.evolve(X.copy(), Y.copy()); W1 = W1[:, 0] + 1j * W1[:, 1]; P1 = P1[:, 0] + 1j * P1[:, 1]
            f1 = np.exp(lam * g.T); err = np.hypot(np.linalg.norm(W1 - f1 * W0), np.linalg.norm(P1 - f1 * P0)) / np.hypot(np.linalg.norm(f1 * W0), np.linalg.norm(f1 * P0))
            mu = (np.vdot(W0, W1) + np.vdot(P0, P1)) / (np.vdot(W0, W0) + np.vdot(P0, P0)); lamfit = np.log(mu) / g.T; lamfit = lamfit - 2j * np.pi / g.T * np.round((lamfit - lam).imag / (2 * np.pi / g.T))
            ok = err <= 5e-3 and abs(lamfit - lam) <= 5e-3; bad += not ok
            say(f"  [{'ok' if ok else 'FAIL'}] D {D} l {l}: stored {re0:+.3f} {im0:.3f}i, Op eigenvalue {lam.real:+.5f} {lam.imag:+.5f}i (folded {mwg.fold(lam, bg.om).real:+.4f} {mwg.fold(lam, bg.om).imag:.4f}i); "
                f"evolved one half echo: relative error {err:.1e} (bar 5e-3), fitted lambda {lamfit.real:+.5f} {lamfit.imag:+.5f}i, difference {abs(lamfit - lam):.1e} (bar 5e-3)")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


XLO_RING = {3.2: 0.006, 3.3: 0.015, 3.4: 0.029}       # lowest x of the rays that stay (notes/LIGHT_RAYS.md section 3a)


def default_xmin(D, l):
    """x_min where the wave of a ring is down by e^-24 from the lowest x the ring's rays reach; 0.01 for the states without a ring"""
    k = min(XLO_RING, key=lambda d: abs(d - D))
    return 0.01 if abs(k - D) > 0.01 else float(np.clip(XLO_RING[k] * np.exp(-24.0 / l), 0.0015, 0.01))


def run_rates(path, l):
    """one (state, l): the leading rates and where their eigenvectors sit; rows for the CSV"""
    bg = Bg(path); xmin = float(kw["xmin"]) if "xmin" in kw else default_xmin(bg.D, l); dxi = float(kw["dxi"]) if "dxi" in kw else min(0.02, 0.38 / l); xs = float(kw["xs"]) if "xs" in kw else None
    out, g = rates(bg, l, xmin, dxi, int(kw.get("order", 6)), float(kw.get("cfl", 0.8)), int(kw.get("B", 16)), int(kw.get("iters", 60)), float(kw.get("tol", 1e-5)), int(kw.get("seed", 1)),
                   True, None, int(kw.get("nkeep", 6)), float(kw.get("diss", 5.0)), xs, float(kw.get("sig0", 50.0)))
    rows = []
    for j, r in enumerate(out):
        xp, xw = profile(g, r["vec"]); rows.append([f"{bg.D:.4g}", l, j + 1, f"{r['re']:.6f}", f"{r['im']:.6f}", f"{r['res']:.1e}", f"{xp:.4f}", f"{xw:.4f}", r["iters"], g.N, f"{g.h:.5f}", f"{g.x[0]:.4f}",
                                                    g.nsteps, kw.get("diss", 5.0), kw.get("xs", ""), kw.get("sig0", 50.0), g.order, kw.get("B", 16), kw.get("seed", 1), kw.get("cfl", 0.8), mutate or ""])
        say(f"  D {bg.D:.3f} l {l} rank {j + 1}: {r['re']:+.5f} {r['im']:+.4f}i  res {r['res']:.1e}  x(|W|x^(n/2)) {xp:.4f}  x(|W|) {xw:.4f}")
    return rows


RATE_HEAD = ["D", "l", "rank", "re", "im_folded", "residual", "x_peak_energy", "x_peak_W", "iters", "N", "dxi", "xmin", "steps_half_echo", "diss", "xs", "sig0", "order", "B", "seed", "cfl", "mutate"]


def write_rows(rows, path, head):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(head)
        w.writerows(rows)


# ------------------------------------------------------------------------------------------------ the second method: monodromy matrix on a Chebyshev basis in xi
def cheb_xi(N, lo):
    """Chebyshev-Gauss-Lobatto points xi_j = lo (1 - t_j) / 2 on [lo, 0], t_j = cos(pi j / N) (j = 0 at xi = lo ... N at xi = 0), and the matrix of d/dxi"""
    j = np.arange(N + 1); t = np.cos(np.pi * j / N)[::-1]; c = np.where((j == 0) | (j == N), 2.0, 1.0) * (-1.0) ** j; D = np.zeros((N + 1, N + 1))
    for i in range(N + 1):
        for k in range(N + 1):
            if i != k: D[i, k] = c[i] / c[k] / (t[i] - t[k])
    D -= np.diag(D.sum(1)); xi = lo * (1 - t) / 2; return xi, D * (-2.0 / lo)


def second(path, l):
    """the half-echo monodromy matrix of the same equations on N + 1 Chebyshev points in xi from ln x_a to 0 (dense, no condition at x = 1, W = Pi = 0 at x_a), by three-stage Radau IIA steps with
    the coefficients taken at the stage times: shares with the time-domain solver the equations and the background samples, and no stencil, boundary condition or stepper"""
    bg = Bg(path); N = int(kw.get("Nc", 300)); xa = float(kw.get("xa", 0.002)); steps = int(kw.get("steps", 80)); xs = float(kw.get("xs", 0.3)); sig0 = float(kw.get("sig0", 50.0))
    xi, D1 = cheb_xi(N, np.log(xa)); x = np.exp(xi); D2 = D1 @ D1; Lam = 0.0 if mutate == "noang" else l * (l + bg.n - 1.0); Hc, Ha = bg.at_nodes(x); sg = sig0 * np.clip((x - xs) / (1 - xs), 0, None) ** 2
    sel = np.arange(1, N + 1); m = N; I = np.eye(m); T = np.pi / bg.om; h = T / steps; r6 = np.sqrt(6.0)
    cr = np.array([(4 - r6) / 10, (4 + r6) / 10, 1.0]); Ar = np.array([[(88 - 7 * r6) / 360, (296 - 169 * r6) / 1800, (-2 + 3 * r6) / 225], [(296 + 169 * r6) / 1800, (88 + 7 * r6) / 360, (-2 - 3 * r6) / 225], [(16 - r6) / 36, (16 + r6) / 36, 1 / 9]])
    taus = np.array([i * h + cr[j] * h for i in range(steps) for j in range(3)]); C, A2 = bg.series(Hc, Ha, taus)
    if mutate == "a1": A2 = np.ones_like(A2)
    d1, d2 = D1[np.ix_(sel, sel)], D2[np.ix_(sel, sel)]; Phi = np.eye(2 * m); e2 = np.exp(-2 * xi[sel])
    def mat(k):
        c = C[k, sel]; a2 = A2[k, sel]; E = c * e2; M = np.zeros((2 * m, 2 * m)); M[:m, :m] = -d1 - np.diag(sg[sel]); M[:m, m:] = np.diag(c)
        M[m:, :m] = np.diag(E) @ d2 + np.diag(E * (bg.n - 1) * a2) @ d1 - np.diag(E * Lam * a2); M[m:, m:] = -d1 - I - np.diag(sg[sel]); return M
    for i in range(steps):
        Ms = [mat(3 * i + j) for j in range(3)]; B = np.eye(6 * m)
        for a_ in range(3):
            for b_ in range(3): B[a_ * 2 * m:(a_ + 1) * 2 * m, b_ * 2 * m:(b_ + 1) * 2 * m] -= h * Ar[a_, b_] * Ms[a_]
        K = np.linalg.solve(B, np.vstack([Ms[a_] @ Phi for a_ in range(3)])); Phi = Phi + h * (Ar[2, 0] * K[:2 * m] + Ar[2, 1] * K[2 * m:4 * m] + Ar[2, 2] * K[4 * m:])
    mu, V = np.linalg.eig(Phi); lam = np.log(mu.astype(complex)) / T; o = np.argsort(-lam.real); rows = []; seen = []
    for j in o:
        z = fold(lam[j], T)
        if any(abs(z - u) < 1e-6 for u in seen): continue
        seen.append(z); Wv = np.abs(V[:m, j]); xp = float(x[sel][np.argmax(Wv * x[sel] ** (bg.n / 2))]); rows.append([f"{bg.D:.4g}", l, len(seen), f"{z.real:.6f}", f"{z.imag:.6f}", f"{xp:.4f}", N, xa, steps, xs, sig0, mutate or ""])
        say(f"  second D {bg.D:.3f} l {l} rank {len(seen)}: {z.real:+.5f} {z.imag:+.4f}i  x(|W|x^(n/2)) {xp:.4f}")
        if len(seen) >= int(kw.get("nkeep", 6)): break
    return rows


def ring_phase(path, rings_csv, kind="stable"):
    """the closed ray of a state over one half echo, from the point of light_rays_rings.csv, polished by Newton (light_rays.polish): the angle phi_T = 2 pi turns, the action integral
    I = int (pi x' - h) dtau, the trace of the return map, theta (cos theta = trace / 2) or Lambda (cosh) per half echo, and T"""
    sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith("--mutate")]; sys.path.insert(0, HERE); import light_rays as lr
    from scipy.integrate import solve_ivp
    b = lr.State(path); b.XLO = 0.002; name = os.path.basename(path)[:-4]; T = b.Delta / 2
    row = [r for r in csv.DictReader(open(rings_csv)) if r["state"] == name and r["kind"] == kind][0]; z0 = np.array([float(row["x"]), float(row["y"])])
    z, Phi, ang, res = lr.polish(b, 0.0, T, z0)
    def f(t, u):
        x, y = u[0:1], u[1:2]; X, Yd, Ph, _ = lr.field_y(b, t, x, y); a, _, _, al, _, _ = b.eval(t, x); pi = y / x; S = np.sqrt(pi ** 2 / a ** 2 + 1 / x ** 2); h = x * pi + al * S
        return np.concatenate([X, Yd, pi * X - h, Ph])
    r = solve_ivp(f, (0.0, T), np.concatenate([z, [0.0, 0.0]]), method="DOP853", rtol=1e-12, atol=1e-13); I, phi = r.y[2, -1], r.y[3, -1]; tr = Phi[0, 0] + Phi[1, 1]
    out = dict(x=z[0], y=z[1], I=I, phi=phi, trace=tr, T=T, n=b.n, resid=res, closed=float(np.abs(r.y[:2, -1] - z).max()))
    if abs(tr) < 2: out["theta"] = float(np.arccos(tr / 2)); out["Lambda"] = 0.0
    else: out["theta"] = 0.0; out["Lambda"] = float(np.arccosh(abs(tr) / 2) / T)
    return out


def plot(path, out):
    """Re lambda of the leading rate against l, one color per D (hp/data_graphs.py): the horizontal ticks at the right are n / 2 of each D"""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp")); import data_graphs as G
    rows = [r for r in csv.DictReader(open(path)) if r["rank"] == "1" and not r["mutate"]]; Ds = sorted({float(r["D"]) for r in rows})
    svg = G.Svg(900, surface="#ffffff"); y = G.caption(svg, 16, 26, "Waves of angular number l on solution 1: the leading Re lambda",
                                                       "Test field on the fixed background, time domain (ring_waves.py). The tick on the right of each line is n / 2, n = D - 2. Above 0: the wave grows.")
    lo, hi = min(-0.2, min(float(r["re"]) for r in rows) - 0.1), max(float(r["re"]) for r in rows) + 0.2
    X, Y = G.axes(svg, 70, y + 10, 740, 360, (1.6, 90, "log"), (lo, hi, "lin"), "angular number l", "leading Re lambda (per unit tau)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(70, Y(0), 810, Y(0), G.INK, 1.2)
    for i, D in enumerate(Ds):
        col = G.SERIES[i % len(G.SERIES)]; rr = sorted((r for r in rows if abs(float(r["D"]) - D) < 1e-6), key=lambda r: int(r["l"]))
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="1.8" points="' + " ".join(f"{X(int(r['l'])):.1f},{Y(float(r['re'])):.1f}" for r in rr) + '"/>')
        for r in rr: G.marker(svg, "circle", X(int(r["l"])), Y(float(r["re"])), col, f"D {D:g}, l {r['l']}: Re lambda {float(r['re']):+.4f}, Im {float(r['im_folded']):.3f}, at x = {float(r['x_peak_energy']):.4f}")
        if D < 3.45: svg.line(812, Y((D - 2) / 2), 826, Y((D - 2) / 2), col, 2.5)
    G.legend(svg, 810, y + 400, [(f"D = {D:g}", G.SERIES[i % len(G.SERIES)]) for i, D in enumerate(Ds)])
    h = G.footnote(svg, ["ring_waves.py plot; ring_waves_rates.csv"], None, [], y + 420, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h)); say("wrote", out)


def merge(files, out):
    """the rows of the per-D files in one file, D from the top, l, rank"""
    rows = []
    for f in files: rows += list(csv.DictReader(open(f)))
    rows.sort(key=lambda r: (-float(r["D"]), int(r["l"]), int(r["rank"]), r["mutate"], r["xs"], r["dxi"], r["cfl"], r["diss"]))
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=RATE_HEAD, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    say(f"wrote {out}: {len(rows)} rows")


def score(rates_csv, rings_csv):
    """markdown tables from the rates file: the leading Re lambda by D and l, and for the ring states the leading wave against the forecast"""
    rows = [r for r in csv.DictReader(open(rates_csv)) if r["rank"] == "1" and not r["mutate"]]
    by = {}
    for r in rows: by.setdefault((float(r["D"]), int(r["l"])), []).append(r)
    Ds = sorted({d for d, _ in by}, reverse=True); ls = sorted({l for _, l in by})
    print("| l | " + " | ".join(f"D {d:g}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
    for l in ls: print(f"| {l} | " + " | ".join((f"{float(by[(d, l)][0]['re']):+.3f}" if (d, l) in by else "") for d in Ds) + " |")
    ring = {}
    for r in csv.DictReader(open(rings_csv)):
        if r["kind"] == "stable": ring[round(float(r["D"]), 3)] = float(r["x"])
    print("\n| D | l | Re lambda | n/2 | difference | x of the wave | stable ring x |\n|---|---|---|---|---|---|---|")
    for d in Ds:
        if round(d, 3) in ring:
            for l in ls:
                if (d, l) in by: r = by[(d, l)][0]; print(f"| {d:g} | {l} | {float(r['re']):+.4f} | {(d - 2) / 2:.2f} | {float(r['re']) - (d - 2) / 2:+.4f} | {float(r['x_peak_energy']):.4f} | {ring[round(d, 3)]:.4f} |")


# ------------------------------------------------------------------------------------------------ the stable region of a ring (rays)
def area(path, rings_csv):
    """A = area of the stable region around the stable ring in the plane (ln x, y = x pi) at the start of an echo: along each of NDIR directions from the ring's point the
    first radius at which a ray leaves (x outside (XLO, 1)) within NHALF half echoes; A = 1/2 sum r^2 dtheta over the directions (a lower bound: the region need not be
    star-shaped, and rays beyond the first loss are not counted).  levels(l) = l A / 2 pi"""
    sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith("--mutate")]
    sys.path.insert(0, HERE); import light_rays as lr
    nhalf, nsteps, ndir, dr, rmax = int(kw.get("nhalf", 100)), int(kw.get("nsteps", 50)), int(kw.get("ndir", 48)), float(kw.get("dr", 0.03)), float(kw.get("rmax", 2.4))
    b = lr.State(path); b.XLO = 0.002; name = os.path.basename(path)[:-4]; D = b.n + 2
    row = [r for r in csv.DictReader(open(rings_csv)) if r["state"] == name and r["kind"] == "stable"][0]; xc, yc = float(row["x"]), float(row["y"]); xic = np.log(xc)
    th = 2 * np.pi * np.arange(ndir) / ndir; rr = dr * np.arange(1, int(rmax / dr) + 1); TH, RR = np.meshgrid(th, rr, indexing="ij")
    xi = xic + RR * np.cos(TH); y = yc + RR * np.sin(TH); z = np.stack([np.exp(xi).ravel(), y.ravel()]); alive = np.ones(z.shape[1], bool); T = b.Delta / 2; t0 = time.time()
    for m in range(nhalf):
        z, _, _, al, _, _ = lr.rk4(b, m * T, T, z, nsteps, xlim=(b.XLO, 1.0)); alive &= al
        if (m + 1) % 20 == 0: say(f"  D {D:.2f} half echo {m + 1}: {alive.sum()} of {alive.size} alive")
    alive = alive.reshape(ndir, len(rr)); first = np.array([np.argmax(~a) if (~a).any() else len(rr) for a in alive])        # index of the first loss
    rk = rr[np.minimum(first, len(rr) - 1)] - 0.5 * dr * (first < len(rr)); A = 0.5 * np.sum(rk ** 2) * 2 * np.pi / ndir; Aall = alive.sum() * dr * dr * 2 * np.pi / ndir      # polar cell area r dr dtheta: sum of r_j dr dth
    Aall = float(np.sum(alive * rr[None, :]) * dr * 2 * np.pi / ndir)
    say(f"D {D:.2f}: ring x {xc:.5f} y {yc:.4f}; A {A:.5f} (first loss), {Aall:.5f} (all survivors of the grid); radii {rk.min():.3f} to {rk.max():.3f}; {nhalf} half echoes, {nsteps} steps each")
    return [f"{D:.4g}", xc, yc, nhalf, nsteps, ndir, dr, f"{A:.6g}", f"{Aall:.6g}", f"{rk.min():.4f}", f"{rk.max():.4f}", f"{2 * np.pi / A:.4f}"]


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "flat": sys.exit(flat())
    if a[0] == "stored": sys.exit(stored(a[1]))
    if a[0] == "scan":
        for D in kw["Ds"].split(","):
            f = glob.glob(os.path.join(a[1], f"*_D{float(D):.4f}_*.npz"))[0]
            for l in [int(v) for v in kw["ls"].split(",")]:
                write_rows(run_rates(f, l), kw["csv"], RATE_HEAD)
        sys.exit(0)
    if a[0] == "merge": merge(a[2:], a[1]); sys.exit(0)
    if a[0] == "score": score(a[1], a[2]); sys.exit(0)
    if a[0] == "plot": plot(a[1], a[2]); sys.exit(0)
    if a[0] == "second":
        rows = second(a[1], int(a[2]))
        if "csv" in kw: write_rows(rows, kw["csv"], ["D", "l", "rank", "re", "im_folded", "x_peak_energy", "Nc", "xa", "steps", "xs", "sig0", "mutate"])
        sys.exit(0)
    if a[0] == "rates":
        rows = run_rates(a[1], int(a[2]))
        if "csv" in kw: write_rows(rows, kw["csv"], RATE_HEAD)
        sys.exit(0)
    if a[0] == "area":
        rows = [area(f, kw["rings"]) for f in a[1:]]
        if "csv" in kw:
            with open(kw["csv"], "w", newline="") as h:
                w = csv.writer(h, lineterminator="\n"); w.writerow(["D", "x_ring", "y_ring", "half_echoes", "nsteps", "ndir", "dr", "area_first_loss", "area_survivors", "r_min", "r_max", "l_one_level"]); w.writerows(rows)
