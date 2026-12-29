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
  flat       c = a = 1, n = 2, 8, l = 2, 3, x_min 0.01: the first three rates -l - k to 5e-3
  stored     tensor l = 2, 3 at D = 6, 5 against proof/A_all_modes_wave_grid.md section 3 (Re within 0.05, folded Im within 0.1)
  controls   --mutate=a1 (a^2 = 1 in the terms of the equation) and --mutate=noang (Lam = 0) must miss `stored` and `flat` (exit 1)
  converge   every quoted rate: two grids in x and two time steps, Re lambda within 0.01 (leading rate), reported otherwise

    ring_waves.py flat [--mutate=a1|noang] [--n=2,8] [--xmin=0.01] [--dxi=0.02]
    ring_waves.py stored BGDIR [--mutate=a1|noang]       l = 2, 3 at D = 6 and 5
    ring_waves.py rates BG.npz L [--xmin= --dxi= --cfl= --order= --B= --iters= --seed= --csv=OUT --vec=OUT.npz]
    ring_waves.py scan BGDIR --Ds=5,4 --ls=2,3,4 [--csv=OUT]              one `rates` per (D, l), in this process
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
        top = lam[:3]
        if verbose: say(f"  iter {it + 1}: " + "  ".join(f"{z.real:+.5f}{z.imag:+.3f}i" for z in lam[:4]))
        if prev is not None and np.all(abs(top.real - prev.real) < tol) and it >= 3: break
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
def flat():
    """c = a = 1: the first three rates are -l - k"""
    bad = 0; xmin = float(kw.get("xmin", 0.01)); dxi = float(kw.get("dxi", 0.02))
    for n in [float(v) for v in kw.get("n", "2,8").split(",")]:
        for l in (2, 3):
            bg = Bg(n=n, om=2.0); out, g = rates(bg, l, xmin, dxi, verbose=False); real = sorted([r["re"] for r in out if r["im"] < 1e-3], reverse=True); want = -l - np.arange(3.0)
            err = np.max(abs(np.array(real[:3]) - want)) if len(real) >= 3 else np.inf; ok = err <= 5e-3; bad += not ok
            say(f"  [{'ok' if ok else 'FAIL'}] flat n {n} l {l}: real rates {np.round(real[:4], 5)}; -l - k found to {err:.1e} (bar 5e-3)")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


STORED = {(6, 2): (-1.518, 0.407), (6, 3): (-2.189, 1.643), (5, 2): (-1.250, 1.166), (5, 3): (-1.819, 1.171)}      # proof/A_all_modes_wave_grid.md section 3


def stored(bgdir):
    """tensor l = 2, 3 at D = 6, 5 against the stored rates: Re within 0.05 and folded Im within 0.1 for the rate nearest in Re"""
    bad = 0; xmin = float(kw.get("xmin", 0.01)); dxi = float(kw.get("dxi", 0.02))
    for D in (6, 5):
        f = glob.glob(os.path.join(bgdir, f"lift1231_D{D}.0000_*.npz"))[0]; bg = Bg(f)
        for l in (2, 3):
            out, g = rates(bg, l, xmin, dxi, verbose=False, iters=60); re0, im0 = STORED[(D, l)]; near = min(out, key=lambda r: abs(r["re"] - re0) + abs(r["im"] - im0))
            ok = abs(near["re"] - re0) <= 0.05 and abs(near["im"] - im0) <= 0.1; bad += not ok
            say(f"  [{'ok' if ok else 'FAIL'}] D {D} l {l}: stored {re0:+.3f} {im0:.3f}i; nearest {near['re']:+.4f} {near['im']:.4f}i (res {near['res']:.1e}); leading " + ", ".join(f"{r['re']:+.3f}{r['im']:+.3f}i" for r in out[:4]))
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def run_rates(path, l):
    """one (state, l): the leading rates and where their eigenvectors sit; rows for the CSV"""
    bg = Bg(path); xmin = float(kw.get("xmin", 0.003 if bg.D < 3.5 else 0.01)); dxi = float(kw.get("dxi", 0.02)); xs = float(kw["xs"]) if "xs" in kw else None
    out, g = rates(bg, l, xmin, dxi, int(kw.get("order", 6)), float(kw.get("cfl", 0.8)), int(kw.get("B", 12)), int(kw.get("iters", 40)), float(kw.get("tol", 1e-5)), int(kw.get("seed", 1)),
                   True, None, int(kw.get("nkeep", 6)), float(kw.get("diss", 5.0)), xs, float(kw.get("sig0", 50.0)))
    rows = []
    for j, r in enumerate(out):
        xp, xw = profile(g, r["vec"]); rows.append([f"{bg.D:.4g}", l, j + 1, f"{r['re']:.6f}", f"{r['im']:.6f}", f"{r['res']:.1e}", f"{xp:.4f}", f"{xw:.4f}", r["iters"], g.N, f"{g.h:.5f}", f"{g.x[0]:.4f}",
                                                    g.nsteps, kw.get("diss", 5.0), kw.get("xs", ""), kw.get("sig0", 50.0), g.order, kw.get("B", 12), kw.get("seed", 1), mutate or ""])
        say(f"  D {bg.D:.3f} l {l} rank {j + 1}: {r['re']:+.5f} {r['im']:+.4f}i  res {r['res']:.1e}  x(|W|x^(n/2)) {xp:.4f}  x(|W|) {xw:.4f}")
    return rows


RATE_HEAD = ["D", "l", "rank", "re", "im_folded", "residual", "x_peak_energy", "x_peak_W", "iters", "N", "dxi", "xmin", "steps_half_echo", "diss", "xs", "sig0", "order", "B", "seed", "mutate"]


def write_rows(rows, path, head):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(head)
        w.writerows(rows)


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
    if a[0] == "rates":
        rows = run_rates(a[1], int(a[2]))
        if "csv" in kw: write_rows(rows, kw["csv"], RATE_HEAD)
        sys.exit(0)
    if a[0] == "area":
        rows = [area(f, kw["rings"]) for f in a[1:]]
        if "csv" in kw:
            with open(kw["csv"], "w", newline="") as h:
                w = csv.writer(h, lineterminator="\n"); w.writerow(["D", "x_ring", "y_ring", "half_echoes", "nsteps", "ndir", "dr", "area_first_loss", "area_survivors", "r_min", "r_max", "l_one_level"]); w.writerows(rows)
