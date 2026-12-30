#!/usr/bin/env python3
"""ring_waves.py: time-domain waves of angular number l on the echoing solution 1, D = 3.2 to 6 (#1335, notes/RING_WAVES.md).

The test field Box phi = 0 on the background (the "tensor type" of solver/inner_conv/mode_wave_grid.py, nu = n, Lam = l (l + n - 1))
in xi = ln x, with c = alpha / a, a^2 = 1 + q g from the stored samples (light_rays.py sample), W = phi, Pi = (W_tau + W_xi) / c:
    W_tau  = -W_xi + c Pi
    Pi_tau = -Pi_xi - Pi + c e^(-2 xi) [W_xi,xi + (n - 1) a^2 W_xi - a^2 Lam W]            (c_xi = (n - 1)(a^2 - 1) c used)
on xi_min <= xi <= 0 (x_min <= x <= 1).  No condition at x = 1: both characteristics, speeds 1 +- c/x in xi, leave (the second has speed
0 there).  At x_min the regular solution W, Pi ~ x^l fixes the ghost points of the stencils (W(xi_min - j h) = W(xi_min) e^(-l j h)).
Centered stencils of order ORDER, one-sided at x = 1.  The map over half an echo (the period of c and a) is P, by RK4 or by the Radau IIA
method of three stages and order 5 (Hairer and Wanner, Solving Ordinary Differential Equations II, section IV.5) with a banded LU per step.
RK4's steps are held small by the waves' speed c/x at the center.  The implicit ones follow the wave, max(200, 50 l) to a half echo and
max a^2 / 5 times as many where a^2 passes 5 (D < 3.4), and cost more each (STEP_COST): --step=auto, the default, takes the cheaper map,
mostly the implicit one at l <= 16.  It keeps its factors while they take less than LU_BYTES, so one process peaks at 1.9 GB; --step=rk4
needs none of that.  Below D = 3.2 use --step=implicit or a smaller --cfl: at D = 3.1, l = 4, RK4's default step, which auto takes there, is
off by up to 6e-3 in the three leading rates.  The leading eigenvalues mu = exp(lambda T) of P come from subspace iteration with a block
of B random start vectors and Rayleigh-Ritz.  Im lambda is defined modulo 2 pi / T, folded into [0, pi / T].  --xs=0.3 adds damping of W and
Pi beyond x = 0.3 (a check only).  Float64 only; no 80-bit longdouble.

Bars, written before the runs (forecast.md of the run folder):
  flat       c = a = 1, n = 1.2, 2, 3, l = 2, 3, k = 0..3: the exact solution of rate -l - k comes back as e^(lambda T) times itself over one half echo, to 1e-4 of the final
             state (first bar; missed by 9 of 24), and, the second bar set after that miss, to 1e-5 of the initial state.  Run with --diss=0.5; n = 8 gave errors of order 1
             and is not in the list
  stored     the eigenfunction of tensor l = 2, 3 at D = 6, 5 (pencil of mode_wave_grid2.py, rate near proof/A_all_modes_wave_grid.md section 3) comes back to 5e-3, and
             the multiplier fitted to the evolved state gives its rate to 5e-3
  own        the field of the solution itself obeys the equation with l = 0 and flips its sign in half an echo: rate i pi / T.  Its value at x_min -> 0, from two inner edges
             (the x^0 ghosts there leave an error of order x_min^2), within 3e-3 of it, and the constant's rate within 1e-4 of 0.  Set after the first runs of the review; it is
             the one check that tests the samples of the background
  controls   --mutate=a1 must miss `own`; --mutate=noang (Lam = 0) must miss `flat`; --mutate=a1 (a^2 = 1 in the terms of the equation) and --mutate=noang must miss `stored`; --mutate=noL must miss `score`
  step       the stored rates of ring_waves_rates.csv with converged = 1, all made with RK4, come back with the implicit step to 1e-3 in Re and Im (`steps`)
  converge   every row of `rates`: a finer grid (dxi x 0.75), half the time step, half of x_min: Re lambda within 0.01

    ring_waves.py flat --diss=0.5 [--mutate=noang] [--n=2,8] [--xmin=0.01] [--dxi=0.01]
    ring_waves.py stored BGDIR [--mutate=a1|noang]            l = 2, 3 at D = 6 and 5
    ring_waves.py own BG.npz ... --csv=ring_waves_own.csv [--mutate=a1]
    ring_waves.py rates BG.npz L [--xmin= --dxi= --cfl= --order= --B= --iters= --seed= --xs= --nochecks --csv=OUT]
    ring_waves.py steps BGDIR --Ds=3.4 --ls=4,16              the stored rates again on their own grid by the implicit step [--csv=OUT; --nmap=N: a small N must miss]
    ring_waves.py scan BGDIR --Ds=5,4 --ls=2,3,4 --csv=OUT    `rates` for every (D, l) not yet in OUT, small index of --ls first

--nmap=N sets the implicit steps per half echo at --cfl=0.8, so the check with half the time step still halves it.
The files beside this script, BGDIR the folder of the sampled backgrounds (raw output of the run):
    ring_waves.py merge ring_waves_rates.csv scan_*.csv       the outputs of `scan`
    ring_waves.py second BGDIR/BG.npz L --at=RE,IM --grids=200:0.04,240:0.1 --csv=ring_waves_second.csv [--mutate=a1]
    ring_waves.py area BGDIR/*_D3.[234]000_*.npz --rings=light_rays_rings.csv --csv=ring_waves_area.csv      appends; then the finer grid, one D at a time:
        --nhalf=200 --ndir=96 with --rmax=0.4 --dr=0.01 (D 3.4), --rmax=0.8 --dr=0.015 (D 3.3), --rmax=1.4 --dr=0.02 (D 3.2)
    ring_waves.py score ring_waves_rates.csv light_rays_rings.csv BGDIR [--mutate=noL]
    ring_waves.py steps BGDIR --Ds=D --ls=2,3,4,6,8,12,16 --csv=ring_waves_steps.csv      appends; one run for each D of 3.2, 3.3, 3.4, 3.5, 3.8, 4, 5
    ring_waves.py plot ring_waves_rates.csv ring_waves.svg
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
assert mutate in (None, "a1", "noang", "noL"), mutate
STEP = kw.get("step", "auto")                          # the half-echo map of `rates`, `flat` and `stored`: rk4, implicit, or auto, the cheaper of them
assert STEP in ("auto", "implicit", "rk4"), STEP
STEP_COST = 3, 8                                       # an implicit step against one of RK4's, with its factors kept or made again for each map: 2.2 and 6.2 measured, with room for other machines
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
        s.T = np.pi / bg.om; c, a2 = bg.series(s.Hc, s.Ha, np.linspace(0, s.T, 33)); ratio = 1.0 + float((c / s.x[None, :]).max())
        s.dt_max = cfl * 2.83 / (1.6 / s.h + 2.0 * ratio / s.h)
        s.nsteps = int(np.ceil(s.T / s.dt_max)); s.nsteps += s.nsteps % 2; s.dt = s.T / s.nsteps
        s.nmap = int(np.ceil((int(kw["nmap"]) if "nmap" in kw else max(200, 50 * l) * max(1.0, float(np.max(a2)) / 5)) * 0.8 / cfl)); s.lus = None
        i, j = (abs(s.D1) + abs(s.D2) + abs(s.Dd)).nonzero(); s.keep = s.nmap * 6 * s.N * (12 * int((i - j).max()) + 6 * int((j - i).max()) + 16) * 8 < LU_BYTES
        s.implicit = STEP == "implicit" or (STEP == "auto" and STEP_COST[not s.keep] * s.nmap < s.nsteps)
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


    def echo(s, W, P):
        """W, P (N, B) after one half echo from tau = 0, by the method of --step"""
        return s.radau(W, P) if s.implicit else s.evolve(W, P)

    def bands(s):
        """where the stage equations' entries sit: the stencils' pairs (i, j), and the rows and columns of (field, stage) at each, unknown 6 i + 2 stage + field"""
        D1, D2, Dd = (m.toarray() for m in (s.D1, s.D2, s.Dd)); i, j = np.nonzero((D1 != 0) | (D2 != 0) | (Dd != 0) | np.eye(s.N, dtype=bool)); s.at = i, j
        s.vals = D1[i, j], D2[i, j], Dd[i, j], (i == j) * 1.0, s.sig[i, 0] * (i == j)
        s.sel = [(a, b, p, q) for a in range(3) for b in range(3) for p in range(2) for q in range(2)]
        s.row = np.concatenate([6 * i + 2 * a + p for a, _, p, _ in s.sel]); s.col = np.concatenate([6 * j + 2 * b + q for _, b, _, q in s.sel])
        s.kl, s.ku = int((s.row - s.col).max()), int((s.col - s.row).max())

    def factor(s, k):
        """the banded LU of 1 - h (a_ab A(tau_b)), the three stages of step k; W_tau, Pi_tau = A(tau) (W, Pi)"""
        from scipy.linalg.lapack import dgbtrf
        i = s.at[0]; d1, d2, dd, one, sg = s.vals; h = s.T / s.nmap; c, E, E1, E2 = (v[:, i] for v in s.coeffs((k + RADAU_C) * h)); own = -d1 - dd - sg
        A = {(0, 0): np.broadcast_to(own, c.shape), (0, 1): c * one, (1, 0): E * d2 + E1 * d1 - E2 * one, (1, 1): np.broadcast_to(own - one, c.shape)}
        v = np.concatenate([(a == b and p == q) * one - h * RADAU_A[a, b] * A[p, q][b] for a, b, p, q in s.sel])
        ab = np.zeros((2 * s.kl + s.ku + 1, 6 * s.N), order="F"); np.add.at(ab, (s.kl + s.ku + s.row - s.col, s.col), v)
        lu, piv, info = dgbtrf(ab, s.kl, s.ku, overwrite_ab=1); assert info == 0, f"step {k}: singular stage equations ({info})"; return lu, piv

    def radau(s, W, P):
        """W, P (N, B) after one half echo in nmap steps of Radau IIA, whose last stage is the step's end.  The factors are kept while they take less than LU_BYTES"""
        from scipy.linalg.lapack import dgbtrs
        if s.lus is None:
            s.bands(); s.lus = [s.factor(k) for k in range(s.nmap)] if s.keep else []
        N, B = W.shape; y = np.empty((6 * N, B), order="F")
        for f in range(3): y[2 * f::6], y[2 * f + 1::6] = W, P
        for k in range(s.nmap):
            lu, piv = s.lus[k] if s.lus else s.factor(k); y, info = dgbtrs(lu, s.kl, s.ku, y, piv, overwrite_b=1)
            for f in range(2): y[2 * f::6], y[2 * f + 1::6] = y[4::6], y[5::6]
        return y[4::6].copy(), y[5::6].copy()


R6 = 6 ** 0.5
RADAU_A = np.array([[(88 - 7 * R6) / 360, (296 - 169 * R6) / 1800, (-2 + 3 * R6) / 225], [(296 + 169 * R6) / 1800, (88 + 7 * R6) / 360, (-2 - 3 * R6) / 225], [(16 - R6) / 36, (16 + R6) / 36, 1 / 9]])
RADAU_C = np.array([(4 - R6) / 10, (4 + R6) / 10, 1.0])
LU_BYTES = 3 << 29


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


def rates(bg, l, xmin=0.01, dxi=0.02, order=6, cfl=0.8, B=12, iters=40, tol=2e-5, seed=1, verbose=True, g=None, nkeep=6, diss=20.0, xs=None, sig0=30.0, start=None, ntop=3, minit=8):
    """leading Floquet exponents lambda of the half-echo map P, by subspace iteration: list of dicts, rightmost first; the grid; a real basis of the block (2 N, B).  `start` is such a basis on the same grid."""
    g = g or Grid(bg, l, xmin, dxi, order, cfl, diss, xs, sig0); rng = np.random.default_rng(seed); W, P = (start[:g.N], start[g.N:]) if start is not None else start_block(g, B, rng); N = g.N
    if verbose: say(f"D {bg.D:.3f} l {l}: N {g.N} h {g.h:.4f} x_min {g.x[0]:.4f} steps/half echo {g.nmap if g.implicit else g.nsteps} ({'implicit' if g.implicit else 'rk4'}) T {g.T:.4f} nk {0 if bg.flat else len(bg.kk)}")
    Z = np.vstack([W, P]); prev = None
    for it in range(iters):
        Q, _ = np.linalg.qr(Z); W, P = g.echo(Q[:N].copy(), Q[N:].copy()); Z = np.vstack([W, P]); H = Q.T @ Z
        mu, y = np.linalg.eig(H); lam = np.log(mu.astype(complex)) / g.T; o = np.argsort(-lam.real); lam = lam[o]; y = y[:, o]
        top = lam[:ntop]
        if verbose: say(f"  iter {it + 1}: " + "  ".join(f"{z.real:+.5f}{z.imag:+.3f}i" for z in lam[:4]))
        if prev is not None and np.all(abs(top.real - prev.real) < tol) and it >= minit - 1: break
        prev = top
    g.lus = None                                           # up to LU_BYTES
    V = Q @ y; res = np.linalg.norm(Z @ y - (Q @ y) * mu[o], axis=0) / np.linalg.norm(Z @ y, axis=0)
    out = []; used = set()
    for j in range(len(lam)):
        z = fold(lam[j], g.T)
        if any(abs(z - u) < 1e-9 for u in used): continue
        used.add(z); out.append(dict(re=z.real, im=z.imag, res=float(res[j]), vec=V[:, j], iters=it + 1))
    return out[:nkeep], g, Q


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
                W1, P1 = g.echo(W0.copy(), P0.copy()); f = np.exp(lam * g.T); err = np.hypot(np.linalg.norm(W1 - f * W0), np.linalg.norm(P1 - f * P0)) / np.hypot(np.linalg.norm(f * W0), np.linalg.norm(f * P0))
                e0 = np.hypot(np.linalg.norm(W1 - f * W0), np.linalg.norm(P1 - f * P0)) / np.hypot(np.linalg.norm(W0), np.linalg.norm(P0)); ok = e0 <= 1e-5; bad += not ok; miss1 += err > 1e-4
                say(f"  [{'ok' if ok else 'FAIL'}] flat n {n} l {l} k {k}: lambda {lam}, T {g.T:.4f}: error relative to the final state {err:.1e} (first bar 1e-4: {'met' if err <= 1e-4 else 'missed'}), to the initial state {e0:.1e} (second bar 1e-5)")
    say(("PASS" if not bad else f"{bad} FAILED") + f" (second bar); first bar missed by {miss1} of 24"); return int(bad > 0)


OWN_HEAD = ["D", "omega", "dre_xmin_0.008", "dre_xmin_0.004", "dre_extrapolated", "dim_extrapolated", "constant", "pass", "mutate"]


def own(paths):
    """the planted truth on the background itself, l = 0 (docstring of the module)"""
    bad = 0
    for f in paths:
        bg = Bg(f); w = bg.om; e = []; c = []
        for xmin in (0.008, 0.004):
            out, _, _ = rates(bg, 0, xmin, 0.02, B=16, iters=40, tol=1e-5, diss=5.0, nkeep=8, verbose=False); z = [complex(r["re"], r["im"]) for r in out]
            u = min(z, key=lambda v: abs(v - 1j * w)); e.append(u - 1j * w); c.append(min(abs(v) for v in z))
        x = (4 * e[1] - e[0]) / 3; ok = abs(x) <= 3e-3 and max(c) <= 1e-4; bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] D {bg.D:.3f}: the field itself off by {abs(e[0]):.1e}, {abs(e[1]):.1e} at x_min 0.008, 0.004, {abs(x):.1e} extrapolated (bar 3e-3); the constant by {max(c):.1e} (bar 1e-4)")
        if "csv" in kw: write_rows([[f"{bg.D:.4g}", f"{w:.6f}", *(f"{v.real:.3e}" for v in e), f"{x.real:.3e}", f"{x.imag:.3e}", f"{max(c):.1e}", int(ok), mutate or ""]], kw["csv"], OWN_HEAD)
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


STORED = {(6, 2): (-1.518, 0.407), (6, 3): (-2.189, 1.643), (5, 2): (-1.250, 1.166), (5, 3): (-1.819, 1.171)}      # proof/A_all_modes_wave_grid.md section 3


class Nodal:
    """the background of a Bg on the radial nodes of mode_wave_grid2.py and Nt times of one period, in the form its class Wave reads"""

    def __init__(b, bg, nd, Nt=192):
        Hc, Ha = bg.at_nodes(nd.x); b.nd, b.n, b.D, b.bg_w, b.Nt, b.flat = nd, bg.n, bg.D, bg.om, Nt, False
        c, a2 = bg.series(Hc, Ha, np.arange(Nt) * bg.Delta / Nt); b.c, b.a = c.T, np.sqrt(a2).T

    def dtau(b, g):
        k = np.fft.fftfreq(b.Nt, 1 / b.Nt); k[b.Nt // 2] = 0; return np.fft.ifft(np.fft.fft(g, axis=1) * 1j * b.bg_w * k, axis=1).real


def stored(bgdir):
    """the stored tensor rates l = 2, 3 at D = 6, 5: the eigenvalue of the pencil of mode_wave_grid2.py (class Wave, Nx 36 nodes, M = 24, beta 0.1, shift-and-invert at the table's value) within 0.05 in Re and 0.1
    in Im, and its eigenfunction (W, Pi at tau = 0): evolved one half echo by this solver without sponge it must come back as exp(lambda T) times itself to 5e-3 (relative l2 error) and the multiplier fitted to
    the evolved state must give lambda to 5e-3.  Shares with the stored rates: the background samples and the equations."""
    sys.argv = [v for v in sys.argv if not v.startswith("--mutate")]; sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
    import mode_wave_grid2 as mw
    bad = 0; Nx = int(kw.get("nx", 36)); M = int(kw.get("M", 24)); beta = float(kw.get("beta", 0.1))
    for D in (6, 5):
        bg = Bg(glob.glob(os.path.join(bgdir, f"*_D{D:.4f}_*.npz"))[0]); nd = mw.sg.Nodes(Nx, beta); B = Nodal(bg, nd)
        for l in (2, 3):
            Wv = mw.Wave(B, "tensor", l, M, "even"); re0, im0 = STORED[(D, l)]; ev, vec = Wv.eig_shift([complex(re0, im0)], nev=4); j = int(np.argmin(abs(ev - complex(re0, im0)))); lam = ev[j]
            if abs(lam.real - re0) > 0.05 or abs(lam.imag - im0) > 0.1: say(f"  [FAIL] D {D} l {l}: no eigenvalue of the pencil near the stored {re0} {im0}i (nearest {lam:.4f})"); bad += 1; continue
            f = vec[:, j].reshape(len(Wv.mu), Nx); bf = (1j * Wv.mu * B.bg_w)[:, None] * f + l * f + 2 * f @ nd.Th.T
            xmin = float(kw.get("xmin", 0.01)); g = Grid(bg, l, xmin, float(kw.get("dxi", 0.02)), diss=float(kw.get("diss", 5.0)))
            z = g.x ** 2 / (g.x ** 2 + beta) if beta > 0 else g.x ** 2; d = z[:, None] - nd.z[None, :]; d[np.abs(d) < 1e-15] = 1e-15; L = nd.w[None, :] / d; L = L / L.sum(1, keepdims=True)
            c0 = bg.series(*bg.at_nodes(g.x), [0.0])[0][0]; W0 = g.x ** l * (L @ f.sum(0)); P0 = g.x ** l * (L @ (lam * f.sum(0) + bf.sum(0))) / c0; sc = np.abs(W0).max(); W0, P0 = W0 / sc, P0 / sc
            X = np.stack([W0.real, W0.imag], 1); Y = np.stack([P0.real, P0.imag], 1); W1, P1 = g.echo(X.copy(), Y.copy()); W1 = W1[:, 0] + 1j * W1[:, 1]; P1 = P1[:, 0] + 1j * P1[:, 1]
            f1 = np.exp(lam * g.T); err = np.hypot(np.linalg.norm(W1 - f1 * W0), np.linalg.norm(P1 - f1 * P0)) / np.hypot(np.linalg.norm(f1 * W0), np.linalg.norm(f1 * P0))
            mu = (np.vdot(W0, W1) + np.vdot(P0, P1)) / (np.vdot(W0, W0) + np.vdot(P0, P0)); fit = np.log(mu) / g.T; fit = fit - 2j * np.pi / g.T * np.round((fit - lam).imag / (2 * np.pi / g.T))
            ok = err <= 5e-3 and abs(fit - lam) <= 5e-3; bad += not ok
            say(f"  [{'ok' if ok else 'FAIL'}] D {D} l {l}: stored {re0:+.3f} {im0:.3f}i, pencil {lam.real:+.5f} {lam.imag:+.5f}i; evolved one half echo: relative error {err:.1e} (bar 5e-3), "
                f"fitted lambda {fit.real:+.5f} {fit.imag:+.5f}i, difference {abs(fit - lam):.1e} (bar 5e-3)")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


XLO_RING = {3.2: 0.006, 3.3: 0.015, 3.4: 0.029}       # lowest x of the rays that stay (notes/LIGHT_RAYS.md section 3a)
BAR = 0.01                                             # the leading Re lambda of the three checks against the run's


def default_xmin(D, l):
    """x_min where the wave of a ring is down by e^-24 from the lowest x the ring's rays reach, within [0.0015, 0.004]; 0.01 for the states without a ring"""
    k = min(XLO_RING, key=lambda d: abs(d - D))
    return 0.01 if abs(k - D) > 0.01 else float(np.clip(XLO_RING[k] * np.exp(-24.0 / l), 0.0015, 0.004))


def regrid(Q, g, h):
    """a basis on the grid g taken to the grid h (cubic splines in xi; below g's x_min the regular solution x^l)"""
    from scipy.interpolate import CubicSpline
    out = []
    for F in (Q[:g.N], Q[g.N:]):
        G = CubicSpline(g.xi, F)(np.maximum(h.xi, g.xi[0])); G *= np.exp(h.l * np.minimum(h.xi - g.xi[0], 0.0))[:, None]; out.append(G)
    return np.vstack(out)


def run_rates(path, l):
    """one (state, l): the leading rates and where their eigenvectors sit, then the same from that subspace on a finer grid (dxi x 0.75), with half the time step and with x_min halved; rows for the CSV"""
    bg = Bg(path); xmin = float(kw["xmin"]) if "xmin" in kw else default_xmin(bg.D, l); dxi = float(kw["dxi"]) if "dxi" in kw else min(0.02, 0.38 / l); xs = float(kw["xs"]) if "xs" in kw else None
    order, cfl, B, diss, sig0 = int(kw.get("order", 6)), float(kw.get("cfl", 0.8)), int(kw.get("B", 16)), float(kw.get("diss", 5.0)), float(kw.get("sig0", 50.0))
    opt = dict(order=order, B=B, iters=int(kw.get("iters", 60)), tol=float(kw.get("tol", 1e-5)), seed=int(kw.get("seed", 1)), nkeep=int(kw.get("nkeep", 4)), diss=diss, xs=xs, sig0=sig0)
    out, g, Q = rates(bg, l, xmin, dxi, cfl=cfl, **opt); checks = []
    for name, x_, d_, c_ in (("grid", xmin, 0.75 * dxi, cfl), ("dt", xmin, dxi, 0.5 * cfl), ("xmin", 0.5 * xmin, dxi, cfl)):
        if "nochecks" in kw: checks.append(None); continue
        h = Grid(bg, l, x_, d_, order, c_, diss, xs, sig0); o2, _, _ = rates(bg, l, g=h, start=regrid(Q, g, h), minit=4, **{**opt, "nkeep": B}); checks.append([complex(r["re"], r["im"]) for r in o2])
        say(f"  check {name}: leading {checks[-1][0].real:+.5f} {checks[-1][0].imag:.4f}i against {out[0]['re']:+.5f} {out[0]['im']:.4f}i")
    rows = []
    for j, r in enumerate(out):
        z = complex(r["re"], r["im"]); near = [None if c is None else min(c, key=lambda u: abs(u - z)) for c in checks]; dre = ["" if u is None else f"{u.real - z.real:.2e}" for u in near]
        ok = "" if None in near else int(all(abs(u.real - z.real) <= BAR for u in near) and (j > 0 or all(c[0].real - z.real <= BAR for c in checks)))
        xp, xw = profile(g, r["vec"]); rows.append([f"{bg.D:.4g}", l, j + 1, f"{r['re']:.6f}", f"{r['im']:.6f}", f"{r['res']:.1e}", *dre, ok, f"{xp:.4f}", f"{xw:.4f}", r["iters"], g.N, f"{g.h:.5f}", f"{g.x[0]:.4f}",
                                                    g.nmap if g.implicit else g.nsteps, diss, kw.get("xs", ""), sig0, g.order, B, opt["seed"], cfl, mutate or ""])
        say(f"  D {bg.D:.3f} l {l} rank {j + 1}: {r['re']:+.5f} {r['im']:+.4f}i  res {r['res']:.1e}  d(grid, dt, x_min) {' '.join(dre)}  ok {ok}  x(|W|x^(n/2)) {xp:.4f}  x(|W|) {xw:.4f}")
    return rows


RATE_HEAD = ["D", "l", "rank", "re", "im_folded", "residual", "dre_grid", "dre_dt", "dre_xmin", "converged", "x_peak_phi", "x_peak_absW", "iters", "N", "dxi", "xmin", "steps_half_echo", "diss", "xs",
             "sig0", "order", "B", "seed", "cfl", "mutate"]


def write_rows(rows, path, head):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(head)
        w.writerows(rows)


STEPS_HEAD = ["D", "l", "rank", "re", "im_folded", "change_re", "change_im", "dre_grid", "dre_dt", "dre_xmin", "converged", "steps_stored", "steps", "mutate"]


def steps(bgdir, stored="ring_waves_rates.csv", state=None, label=mutate):
    """the rates stored in `stored` for --Ds and --ls again, on the grid and options of their rows, by the implicit step (or --step=rk4): every row with converged = 1, of any rank, must have a rate within 1e-3 in
    Re and Im, and no rate may stand above the row of rank 1 by more than that; the other rows are printed only.  --csv=OUT: every row's change beside its own changes under a finer grid, half the step and half of x_min.  With --nmap=N the map takes N steps, and a small N must miss."""
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, stored))) if not r["mutate"]]; bad = seen = 0; missing = False
    for l in [int(v) for v in kw["ls"].split(",")]:
        for D in [float(v) for v in kw["Ds"].split(",")]:
            mine = [r for r in rows if float(r["D"]) == D and int(r["l"]) == l]; path = glob.glob(state(bgdir, D) if state else os.path.join(bgdir, f"*_D{D:.4f}_*.npz"))
            if not mine or not path: say(f"  D {D} l {l}: no {'row' if path else 'background'}"); missing = True; continue
            r, bg, t = mine[0], Bg(path[0]), time.time(); g = Grid(bg, l, float(kw.get("xmin", default_xmin(bg.D, l))), float(kw.get("dxi", min(0.02, 0.38 / l))), int(r["order"]), float(r["cfl"]), float(r["diss"]), float(r["xs"]) if r["xs"] else None, float(r["sig0"]))
            if (g.N, f"{g.h:.5f}", f"{g.x[0]:.4f}") != (int(r["N"]), r["dxi"], r["xmin"]): say(f"  D {D} l {l}: N {g.N}, stored {r['N']}: another grid"); missing = True; continue
            g.implicit = STEP != "rk4"; out, _, _ = rates(bg, l, g=g, B=int(r["B"]), iters=60, tol=1e-5, seed=int(r["seed"]), verbose=False, nkeep=int(r["B"])); z = [complex(v["re"], v["im"]) for v in out]; line, table = [], []
            for r in mine:
                u = complex(float(r["re"]), float(r["im_folded"])); d = min(z, key=lambda v: abs(v - u)) - u; miss = max(abs(d.real), abs(d.imag)) > 1e-3; must = r["converged"] == "1"
                if must and r["rank"] == "1": miss |= z[0].real > u.real + 1e-3
                bad += must and miss; seen += must; line.append(f"{r['rank']}: {u.real:+.4f} by {d.real:+.0e} {d.imag:+.0e}i" + (" FAIL" if must and miss else "" if must else " (not converged)"))
                table.append([r["D"], l, r["rank"], r["re"], r["im_folded"], f"{d.real:.1e}", f"{d.imag:.1e}", r["dre_grid"], r["dre_dt"], r["dre_xmin"], r["converged"], r["steps_half_echo"], g.nmap if g.implicit else g.nsteps, label or ""])
            if "csv" in kw: write_rows(table, kw["csv"], STEPS_HEAD)
            say(f"  D {D} l {l}, {g.nmap if g.implicit else g.nsteps} steps, {out[0]['iters']} maps, {time.time() - t:.0f} s: " + "; ".join(line))
    say("PASS" if seen and not bad and not missing else f"{bad} FAILED of {seen}"); return int(bad > 0 or not seen or missing)


# ------------------------------------------------------------------------------------------------ the second method: the full monodromy on Chebyshev nodes in x
def cheb_parity(N, l):
    """the N positive Chebyshev-Lobatto points of [-1, 1] (x = 1 among them, x = 0 not) and d/dx, d2/dx2 there on functions of the parity of x^l"""
    M = 2 * N - 1; x = np.cos(np.pi * np.arange(M + 1) / M); c = np.ones(M + 1); c[[0, M]] = 2; c *= (-1.0) ** np.arange(M + 1)
    D = np.outer(c, 1 / c) / (x[:, None] - x[None, :] + np.eye(M + 1)); D -= np.diag(D.sum(1))
    fold_ = lambda A: A[:N, :N] + (-1.0) ** l * A[:N, :N - 1:-1]
    return x[:N], fold_(D), fold_(D @ D)


def monodromy(bg, l, N, delta=0.0, cfl=2.0):
    """the eigenvalues lambda of the map over one half echo, all 2 N of them: W_tau = -x W_x + c Pi, Pi_tau = -x Pi_x - Pi + c (W_xx + (1 + (n - 1) a^2) W_x / x - a^2 Lam W / x^2), no condition at x = 1,
    RK4 on the unit matrix; the step is cfl / (the largest modulus of the eigenvalues of the frozen operator at 9 times).  delta > 0 takes the points through the odd map x = delta sinh(k X), which draws
    them to the center and keeps the parity"""
    x, D1, D2 = cheb_parity(N, l)
    if delta > 0:
        k = np.arcsinh(1 / delta); d1 = delta * k * np.cosh(k * x); x = delta * np.sinh(k * x); D2 = D2 / d1[:, None] ** 2 - (k * k * x / d1 ** 3)[:, None] * D1; D1 = D1 / d1[:, None]
    Hc, Ha = bg.at_nodes(x); n = bg.n; T = np.pi / bg.om; Lam = 0.0 if mutate == "noang" else l * (l + n - 1.0); adv = -x[:, None] * D1; Z = np.eye(N)

    def operator(c, a2):
        if mutate == "a1": a2 = np.ones_like(a2)
        return np.block([[adv, np.diag(c)], [c[:, None] * (D2 + ((1 + (n - 1) * a2) / x)[:, None] * D1 - np.diag(Lam * a2 / x ** 2)), adv - Z]])

    rho = max(np.abs(np.linalg.eigvals(operator(c, a2))).max() for c, a2 in zip(*bg.series(Hc, Ha, np.linspace(0, T, 9))))
    ns = int(np.ceil(T * rho / cfl)); h = T / ns; C, A2 = bg.series(Hc, Ha, 0.5 * h * np.arange(2 * ns + 1)); Y = np.eye(2 * N); left = operator(C[0], A2[0])
    for i in range(ns):
        mid, right = operator(C[2 * i + 1], A2[2 * i + 1]), operator(C[2 * i + 2], A2[2 * i + 2])
        k1 = left @ Y; k2 = mid @ (Y + 0.5 * h * k1); k3 = mid @ (Y + 0.5 * h * k2); k4 = right @ (Y + h * k3); Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); left = right
    mu = np.linalg.eigvals(Y); mu = mu[np.abs(mu) > 1e-12]
    return np.array([fold(z, T) for z in np.log(mu.astype(complex)) / T]), ns


def second(path, l):
    """the monodromy on each grid of --grids=N:delta,N:delta against --at=re,im of the time-domain solver.  A grid passes if its nearest eigenvalue is within 0.01 and no eigenvalue that it shares (within 0.02) with
    the grid before it lies to the right of --at by more than 0.01; a polynomial basis has eigenvalues far to the right that move with the grid, so one grid cannot say which is rightmost.  Shares with
    the time-domain solver the background samples and the equations; not the basis (global polynomials in x against stencils in ln x), the inner condition (parity against x^l ghosts at x_min), the
    dissipation or the eigenvalue iteration.  Returns the rows and the exit code."""
    bg = Bg(path); at = complex(*[float(v) for v in kw["at"].split(",")]); rows = []; bad = 0; T = np.pi / bg.om; before = None
    for grid in kw["grids"].split(","):
        N, delta = int(grid.split(":")[0]), float(grid.split(":")[1]); ev, ns = monodromy(bg, l, N, delta); z = min(ev, key=lambda u: abs(u - fold(at, T))); d = abs(z - fold(at, T))
        shared = [] if before is None else [u for u in ev if np.abs(before - u).min() <= 0.02]; top = max(shared, key=lambda u: u.real) if shared else None
        ok = bool(d <= 0.01 and (before is None or (top is not None and top.real <= at.real + 0.01))); bad += not ok; before = ev
        rows.append([f"{bg.D:.4g}", l, N, delta, ns, f"{z.real:.6f}", f"{z.imag:.6f}", f"{at.real:.6f}", f"{at.imag:.6f}", f"{d:.2e}", "" if top is None else f"{top.real:.6f}", "" if top is None else f"{top.imag:.6f}", int(ok), mutate or ""])
        say(f"  [{'ok' if ok else 'FAIL'}] D {bg.D:.3f} l {l} N {N} delta {delta}, {ns} steps: nearest {z.real:+.5f} {z.imag:.5f}i, from the time domain's {at.real:+.5f} {at.imag:.5f}i by {d:.1e}; rightmost shared "
            + ("(first grid)" if rows and len(rows) == 1 else "none" if top is None else f"{top.real:+.5f} {top.imag:.5f}i"))
    return rows, int(bad > 0)


SECOND_HEAD = ["D", "l", "N", "delta", "steps", "re", "im_folded", "re_time_domain", "im_time_domain", "distance", "re_rightmost_shared", "im_rightmost_shared", "pass", "mutate"]


def ring_phase(path, rings_csv):
    """the closed ray of the stable ring over one half echo, from the point of light_rays_rings.csv, polished by Newton (light_rays.polish): phi = the angle it advances, I = int (pi x' - h) dtau
    (equal to -phi, h being of degree 1 in (pi, angular momentum)), Theta = the whole clockwise angle of the linearized flow in (x, pi), and T"""
    sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith("--mutate")]; sys.path.insert(0, HERE); import light_rays as lr
    from scipy.integrate import solve_ivp
    b = lr.State(path); b.XLO = 0.002; name = os.path.basename(path)[:-4]; T = b.Delta / 2
    row = [r for r in csv.DictReader(open(rings_csv)) if r["state"] == name and r["kind"] == "stable"][0]; z0 = np.array([float(row["x"]), float(row["y"])])
    z, M, _, res = lr.polish(b, 0.0, T, z0)
    def f(t, u):
        x, y = u[0:1], u[1:2]; X, Yd, Ph, J = lr.field_y(b, t, x, y); a, _, _, al, _, _ = b.eval(t, x); pi = y / x; h = x * pi + al * np.sqrt(pi ** 2 / a ** 2 + 1 / x ** 2)
        return np.concatenate([X, Yd, pi * X - h, Ph, (J[:, :, 0] @ u[4:].reshape(2, 2)).ravel()])
    r = solve_ivp(f, (0.0, T), np.concatenate([z, [0.0, 0.0], np.eye(2).ravel()]), method="DOP853", rtol=1e-12, atol=1e-13, max_step=T / 800)
    I, phi = r.y[2, -1], r.y[3, -1]; tr = M[0, 0] + M[1, 1]; assert abs(tr) < 2, ("the ring is not stable", tr)
    ang = -np.unwrap(np.arctan2(r.y[[6, 7]], r.y[[4, 5]]), axis=1); vec = float((ang[:, -1] - ang[:, 0]).mean())          # clockwise angle of the two columns of the variational matrix
    base = np.arccos(tr / 2); base = base if M[0, 1] > 0 else 2 * np.pi - base; Th = base + 2 * np.pi * np.round((vec - base) / (2 * np.pi))
    return dict(x=z[0], y=z[1], I=I, phi=phi, trace=tr, Theta=float(Th), Theta_vectors=vec, T=T, n=b.n, resid=res)


def plot(path, out):
    """Re lambda of the leading rate against l, one color per D (hp/data_graphs.py): crosses moved by more than 0.01 in a check, the ticks at the right are n / 2 of the D with a light ring"""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp")); import data_graphs as G; from solution_colors import ramp
    rows = [r for r in csv.DictReader(open(path)) if r["rank"] == "1" and not r["mutate"]]; Ds = sorted({float(r["D"]) for r in rows}); col = ramp(Ds)
    svg = G.Svg(900, surface="#ffffff"); y = G.caption(svg, 16, 26, "Waves of angular number l on solution 1: the leading Re lambda",
                                                       "Test field on the fixed background. Above 0 the wave grows. Cross: not converged to 0.01. Tick at the right: n / 2, n = D - 2.")
    lo, hi = min(float(r["re"]) for r in rows) - 0.1, max(float(r["re"]) for r in rows) + 0.2
    X, Y = G.axes(svg, 70, y + 10, 740, 420, (1.8, 72, "log"), (lo, hi), "angular number l", "leading Re lambda (per unit tau)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(70, Y(0), 810, Y(0), G.INK, 1.2)
    for D in Ds:
        rr = sorted((r for r in rows if float(r["D"]) == D), key=lambda r: int(r["l"]))
        svg.add(f'<polyline fill="none" stroke="{col[D]}" stroke-width="1.8" points="' + " ".join(f"{X(int(r['l'])):.1f},{Y(float(r['re'])):.1f}" for r in rr) + '"/>')
        for r in rr:
            G.marker(svg, "circle" if r["converged"] == "1" else "cross", X(int(r["l"])), Y(float(r["re"])), col[D], f"D {D:g}, l {r['l']}: Re lambda {float(r['re']):+.4f}, Im {float(r['im_folded']):.3f}, at x = {float(r['x_peak_phi']):.4f}")
        if D < 3.45: svg.line(812, Y((D - 2) / 2), 826, Y((D - 2) / 2), col[D], 2.5)
    G.legend(svg, 810, y + 490, [(f"D = {D:g}", col[D]) for D in Ds])
    h = G.footnote(svg, ["ring_waves.py plot", "ring_waves_rates.csv"], None, [], y + 500, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h)); say("wrote", out)


def merge(files, out):
    """the rows of the per-D files in one file, D from the top, l, rank"""
    rows = []
    old = {"x_peak_energy": "x_peak_phi", "x_peak_W": "x_peak_absW"}                             # the headers of outputs made before the columns were renamed
    for f in files: rows += [{old.get(k, k): v for k, v in r.items()} for r in csv.DictReader(open(f))]
    rows.sort(key=lambda r: (-float(r["D"]), int(r["l"]), int(r["rank"]), r["mutate"], r["xs"], r["dxi"], r["cfl"], r["diss"]))
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=RATE_HEAD, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    say(f"wrote {out}: {len(rows)} rows")


def score(rates_csv, rings_csv, bgdir):
    """markdown tables from the rates file: the leading Re lambda by D and l, and at the ring states the leading wave against n / 2 and against the ring's phase.  A wave running around the ring with L = l + (n - 1) / 2
    has Im lambda = (L phi + Theta / 2) / T modulo 2 pi / T (ring_phase); the forecast's form is L = l and Theta = arccos(trace / 2).  Exit 1 if at D 3.2 or 3.3 some l >= 8 is off the first form by more than 0.05.
    --mutate=noL takes L = l in it and must exit 1."""
    rows = [r for r in csv.DictReader(open(rates_csv)) if r["rank"] == "1" and not r["mutate"]]; by = {(float(r["D"]), int(r["l"])): r for r in rows}
    Ds = sorted({d for d, _ in by}, reverse=True); ls = sorted({l for _, l in by})
    print("| l | " + " | ".join(f"D {d:g}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
    for l in ls: print(f"| {l} | " + " | ".join((f"{float(by[(d, l)]['re']):+.3f}" + ("" if by[(d, l)]["converged"] == "1" else " \\*") if (d, l) in by else "") for d in Ds) + " |")
    print("\n\\* moved by more than 0.01 in one of the three checks.\n\n| D | l | Re lambda | minus n/2 | x of the wave | stable ring x | Im lambda | minus the ring's phase | minus the forecast's form |\n|---|---|---|---|---|---|---|---|---|")
    ring = {round(float(r["D"]), 3): r for r in csv.DictReader(open(rings_csv)) if r["kind"] == "stable"}; bad = 0
    for d in Ds:
        if round(d, 3) not in ring: continue
        p = ring_phase(glob.glob(os.path.join(bgdir, f"*_D{d:.4f}_*.npz"))[0], rings_csv); T, n = p["T"], p["n"]; w = 2 * np.pi / T
        wrap = lambda u: u - w * np.round(u / w)
        for l in ls:
            if (d, l) not in by: continue
            r = by[(d, l)]; im = float(r["im_folded"]); L = l + (0 if mutate == "noL" else (n - 1) / 2)
            d1 = im - abs(wrap((L * p["phi"] + 0.5 * p["Theta"]) / T)); d0 = im - abs(wrap((l * p["phi"] + 0.5 * np.arccos(p["trace"] / 2)) / T))
            bad += d < 3.35 and l >= 8 and abs(d1) > 0.05
            print(f"| {d:g} | {l} | {float(r['re']):+.4f} | {float(r['re']) - n / 2:+.4f} | {float(r['x_peak_phi']):.4f} | {float(ring[round(d, 3)]['x']):.4f} | {im:.4f} | {d1:+.4f} | {d0:+.4f} |")
    say("PASS" if not bad else f"{bad} off by more than 0.05"); return int(bad > 0)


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
    if a[0] == "own": sys.exit(own(a[1:]))
    if a[0] == "steps": sys.exit(steps(a[1]))
    if a[0] == "scan":
        done = {(r["D"], int(r["l"])) for r in csv.DictReader(open(kw["csv"]))} if os.path.exists(kw["csv"]) else set()
        for l in [int(v) for v in kw["ls"].split(",")]:
            for D in kw["Ds"].split(","):
                if (f"{float(D):.4g}", l) not in done: write_rows(run_rates(glob.glob(os.path.join(a[1], f"*_D{float(D):.4f}_*.npz"))[0], l), kw["csv"], RATE_HEAD)
        sys.exit(0)
    if a[0] == "merge": merge(a[2:], a[1]); sys.exit(0)
    if a[0] == "score": sys.exit(score(a[1], a[2], a[3]))
    if a[0] == "plot": plot(a[1], a[2]); sys.exit(0)
    if a[0] == "second":
        rows, code = second(a[1], int(a[2]))
        if "csv" in kw: write_rows(rows, kw["csv"], SECOND_HEAD)
        sys.exit(code)
    if a[0] == "rates":
        rows = run_rates(a[1], int(a[2]))
        if "csv" in kw: write_rows(rows, kw["csv"], RATE_HEAD)
        sys.exit(0)
    if a[0] == "area":
        rows = [area(f, kw["rings"]) for f in a[1:]]
        if "csv" in kw:
            head = not os.path.exists(kw["csv"])
            with open(kw["csv"], "a", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                if head: w.writerow(["D", "x_ring", "y_ring", "half_echoes", "nsteps", "ndir", "dr", "area_first_loss", "area_survivors", "r_min", "r_max", "l_one_level"])
                w.writerows(rows)
