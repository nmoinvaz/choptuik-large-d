#!/usr/bin/env python3
"""horizon_check.py: a second program for the Cauchy horizon (#1332), written from the Einstein-scalar equations alone.

It shares with outer_patch.py only the data on the past light cone (data/cone_data.csv) and the normalization of the
field (R_ab = 2 (D-2) d_a phi d_b phi, so that the cone constraint reads d ln w/d ln r = 2 m^2, w = dr/du in the
gauge f = 1).

Coordinates: ingoing rays v = const, areal radius r along them, ds^2 = 2H dv dr - 2Hk dv^2 + r^2 dOmega_n, n = D - 2.
The label v is a power of the regular label of the cone, so that the discrete scale symmetry is (v, r) -> (l v, l r).
With S = ln r, nu = v/r and sigma = ln v, rho = r/v, z = ln rho (the field equations in these variables are derived in
notes/CAUCHY_HORIZON_REVIEW.md, section 2, and checked against the Ricci tensor by sympy for n = 2 and 3):

    d_z ln H = 2 phi_z^2        d_z k = (n-1)/2 (H - 2k)        d_z q = -n/2 (q + k phi_z e^-z)
    phi_sigma = (1 - k e^-z) phi_z + q                          (q = v d_v phi at fixed u)

Stage 1 (series at the cone, finite differences in S): all fields are series in y = nu^(1-a), with a the mean of 2 m^2
over a period, and coefficients that are periodic in S.  They come from linear periodic ODEs, solved on the grid of
the cone data with a wide periodic finite-difference stencil.
Stage 2 (march in sigma, Chebyshev collocation in xi): from the series at nu0 the field phi is carried along the
outgoing rays, in a coordinate xi = 0 on the horizon (the attracting outgoing ray), until it is periodic in sigma.
The horizon slope is p = q e^z / k, and x = the mean of 2 p^2 in ln r.

    horizon_check.py run SOLUTION:D [--nxi=N --radius=R --om0=X --jmax=J --out=FILE.csv --mutate=...]
    horizon_check.py table OUT.csv      the five states of #1332, two grids each, against data/cauchy_horizon.csv

Uses only float64 (no np.longdouble).  Needs numpy and scipy."""
import argparse
import csv
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CONE = os.path.join(HERE, "data", "cone_data.csv")
REF = os.path.join(HERE, "data", "cauchy_horizon.csv")
C2 = 2.0          # kappa / n in R_ab = kappa d_a phi d_b phi


def load_cone(sol, D, M=None):
    rows = [r for r in csv.DictReader(open(CONE)) if r["solution"] == str(sol) and abs(float(r["D"]) - D) < 1e-9
            and (M is None or int(r["M"]) == M)]
    if not rows:
        raise SystemExit(f"no cone row for solution {sol}, D {D}, M {M}")
    Ms = sorted({int(r["M"]) for r in rows})
    M = Ms[-1] if M is None else M
    rows = [r for r in rows if int(r["M"]) == M]
    rows.sort(key=lambda r: int(r["k"]))
    return float(rows[0]["Delta"]), np.array([float(r["m"]) for r in rows]), M


def fornberg_first(R):
    """weights of the first derivative on the points -R..R at 0 (Fornberg's recursion, unit spacing)"""
    x = np.arange(-R, R + 1, dtype=float)
    n = len(x)
    c = np.zeros((n, 2))
    c1, c4 = 1.0, x[0]
    c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, 1)
        c2 = 1.0
        c5 = c4
        c4 = x[i]
        for j in range(i):
            c3 = x[i] - x[j]
            c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c[:, 1]


def fd_matrix(N, h, R):
    """periodic first-derivative matrix, central stencil of 2R+1 points"""
    w = fornberg_first(R) / h
    Dm = np.zeros((N, N))
    for i in range(N):
        for o, wo in zip(range(-R, R + 1), w):
            Dm[i, (i + o) % N] += wo
    return Dm


def lagrange_weights(t, R):
    """weights for the 2R nodes at offsets -R+1..R, for a point at offset t in [0, 1)"""
    off = np.arange(-R + 1, R + 1, dtype=float)
    w = np.ones(2 * R)
    for a in range(2 * R):
        for b in range(2 * R):
            if a != b:
                w[a] *= (t - off[b]) / (off[a] - off[b])
    return w


class Periodic:
    """values on a periodic uniform grid, evaluated anywhere by local Lagrange interpolation"""

    def __init__(self, h, N, R=8):
        self.h, self.N, self.R = h, N, R

    def __call__(self, arr, S):
        u = S / self.h
        i0 = math.floor(u)
        w = lagrange_weights(u - i0, self.R)
        idx = (np.arange(-self.R + 1, self.R + 1) + i0) % self.N
        return w @ arr[..., idx].T if arr.ndim > 1 else w @ arr[idx]


def cone_series(m_time, Delta, n, jmax, R, mutate=None, verbose=False):
    """series coefficients at the past cone; arrays (jmax+1, N) on the grid S_j = j h"""
    M = len(m_time)
    N = 2 * M
    h = Delta / N
    m = np.zeros(N)
    m[:M] = m_time[::-1]
    m[M:] = -m[:M]
    Dm = fd_matrix(N, h, R)
    I = np.eye(N)
    sgn = (-1.0) ** np.arange(N)
    one = (np.ones((N, N)) + np.outer(sgn, sgn)) / N
    c2 = C2
    nk = (n - 1) / 2.0
    if mutate == "coef":
        nk *= 1.01
    a = c2 * m @ m / N

    def solve(c, rhs):
        return np.linalg.solve(c * I - Dm, rhs)

    phi = np.zeros((jmax + 1, N))
    phiS = np.zeros((jmax + 1, N))
    P = np.zeros((jmax + 1, N))
    ell = np.zeros((jmax + 1, N))
    Hh = np.zeros((jmax + 1, N))
    kh = np.zeros((jmax + 1, N))
    qh = np.zeros((jmax + 1, N))
    A0 = Dm + one
    phiS[0] = m
    phi[0] = np.linalg.solve(A0, m)
    P[0] = m
    ell[0] = np.linalg.solve(A0, c2 * m * m - a)
    Hh[0] = np.exp(ell[0])
    kh[0] = np.linalg.solve(Dm + (a + n - 1) * I, nk * Hh[0])
    qh[0] = np.linalg.solve(Dm + (a + n / 2.0 - 1) * I, -(n / 2.0) * kh[0] * m)
    cmin = 1e9
    for j in range(1, jmax + 1):
        acc = qh[j - 1] - sum(kh[i] * phiS[j - 1 - i] for i in range(j))
        acc = acc + (1 - a) * sum((l + 1) * phi[l + 1] * kh[j - 2 - l] for l in range(j - 1))
        phi[j] = acc / j
        phiS[j] = Dm @ phi[j]
        P[j] = (phiS[j] - (1 - a) * qh[j - 1] + (1 - a) * sum(kh[i] * P[j - 1 - i] for i in range(j)))
        ell[j] = solve((1 - a) * j, -c2 * sum(P[i] * P[j - i] for i in range(j + 1)))
        Hh[j] = sum(i * ell[i] * Hh[j - i] for i in range(1, j + 1)) / j
        ck = j * (1 - a) - a - (n - 1)
        cq = j * (1 - a) - a - n / 2.0 + 1
        cmin = min(cmin, abs(ck), abs(cq))
        kh[j] = solve(ck, -nk * Hh[j])
        qh[j] = solve(cq, (n / 2.0) * sum(kh[i] * P[j - i] for i in range(j + 1)))
    if verbose:
        print(f"  cone: N={N} a={a:.9f} min|c|={cmin:.3f}")
    return dict(N=N, h=h, a=a, m=m, phi=phi, phiS=phiS, ell=ell, kh=kh, qh=qh, Dm=Dm)


def series_at(ser, nu0):
    a = ser["a"]
    om = nu0 ** (1 - a) / (1 - a)
    J = ser["phi"].shape[0]
    pw = om ** np.arange(J)
    out = {k: pw @ ser[k] for k in ("phi", "phiS", "ell", "kh", "qh")}
    terms = {k: np.max(np.abs(ser[k]), axis=1) * pw for k in ("phi", "qh")}
    return out, terms


class Cheb:
    """Chebyshev nodes on xi in [0,1], node 0 at xi = 1; derivative and top-down integral matrices"""

    def __init__(self, N):
        self.N = N
        x = np.cos(np.pi * np.arange(N + 1) / N)
        c = np.ones(N + 1)
        c[0] = c[-1] = 2
        c *= (-1.0) ** np.arange(N + 1)
        X = np.tile(x, (N + 1, 1)).T
        dX = X - X.T
        Dx = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
        Dx -= np.diag(Dx.sum(axis=1))
        self.xi = (x + 1) / 2
        self.D = 2 * Dx
        V = np.polynomial.chebyshev.chebvander(x, N)
        Vi = np.linalg.inv(V)
        Jm = np.zeros((N + 1, N + 1))
        for mth in range(N + 1):
            cc = np.zeros(N + 1)
            cc[mth] = 1
            F = np.polynomial.chebyshev.chebval(x, np.polynomial.chebyshev.chebint(cc, lbnd=1))
            Jm[:, mth] = F
        self.J = -(Jm @ Vi) / 2          # int_xi^1 f dxi'


class March:
    """sigma-march along the outgoing rays; the top boundary is the slice nu = nu1 (fields given on the S grid)"""

    def __init__(self, bc, h, N, a, nu1, n, nxi, Delta, mutate=None):
        self.n, self.Delta, self.a = n, Delta, a
        self.zhi = -math.log(nu1)
        self.ch = Cheb(nxi)
        self.bc = bc
        self.per = Periodic(h, N, 8)
        self.kc = (n - 1) / 2.0 * (1.01 if mutate == "coef" else 1.0)

    def bcs(self, sigma):
        return self.per(self.bc, (sigma + self.zhi) % self.Delta)

    def rhs(self, sigma, Y):
        ch, n = self.ch, self.n
        phi, zH = Y[:-1], Y[-1]
        L = self.zhi - zH
        ph_top, dph_top, lnH_top, k_top, q_top = self.bcs(sigma)
        phi = phi.copy()
        phi[0] = ph_top
        phx = ch.D @ phi
        phz = phx / L
        lnH = lnH_top - (ch.J @ (C2 * phx * phx)) / L
        H = np.exp(lnH)
        xi = ch.xi
        tt = (1 - xi) * L
        c = n - 1
        k = np.exp(c * tt) * (k_top - self.kc * (ch.J @ (np.exp(-c * tt) * H)) * L)
        c = n / 2.0
        z = zH + xi * L
        q = np.exp(c * tt) * (q_top + c * (ch.J @ (np.exp(-c * tt) * k * phz * np.exp(-z))) * L)
        kH = k[-1]
        brk = xi + (1 - xi) * kH * math.exp(-zH) - k * np.exp(-z)
        dphi = phx / L * brk + q
        dphi[0] = dph_top
        return np.append(dphi, kH * math.exp(-zH) - 1.0), dict(k=k, q=q, H=H, z=z, phz=phz)

    def run(self, nper, ns, L0=0.2):
        self.ns = ns
        zH0 = self.zhi - L0
        Y = np.append(np.full(self.ch.N + 1, self.bcs(0.0)[0]), zH0)
        dt = self.Delta / self.ns
        rec = []
        sigma = 0.0
        for step in range(nper * self.ns):
            k1, _ = self.rhs(sigma, Y)
            k2, _ = self.rhs(sigma + dt / 2, Y + dt / 2 * k1)
            k3, _ = self.rhs(sigma + dt / 2, Y + dt / 2 * k2)
            k4, _ = self.rhs(sigma + dt, Y + dt * k3)
            Y = Y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            sigma += dt
            if step >= (nper - 2) * self.ns:
                _, aux = self.rhs(sigma, Y)
                rec.append((sigma, Y[-1], aux["k"][-1], aux["q"][-1], Y[:-1].copy(), aux))
        return rec


def nu_march(ser, n, om0, g1, cfl=0.1, mutate=None):
    """stage 1b: march the slices nu = const from the series to the slice where min(1 - y k) = g1 (y = nu^(1-a))"""
    a, h, Dm, N = ser["a"], ser["h"], ser["Dm"], ser["N"]
    nk = (n - 1) / 2.0 * (1.01 if mutate == "coef" else 1.0)
    nu = ((1 - a) * om0) ** (1 / (1 - a))
    st, _ = series_at(ser, nu)
    Y = np.array([st["phi"], st["phiS"], st["ell"], st["kh"], st["qh"]])

    def rhs(nu, Y):
        phi, psi, ell, kh, qh = Y
        y = nu ** (1 - a)
        Dk = 1 - y * kh
        P = (psi - y * qh) / Dk
        phinu = nu ** (-a) * (qh - kh * psi) / Dk
        return np.array([phinu, Dm @ phinu, (Dm @ ell + a - C2 * P * P) / nu,
                         (Dm @ kh + a * kh - nk * (np.exp(ell) - 2 * kh)) / nu,
                         (Dm @ qh + (a + n / 2.0 - 1) * qh + (n / 2.0) * kh * P) / nu])

    steps = 0
    while True:
        Dk = 1 - nu ** (1 - a) * Y[3]
        if Dk.min() < g1:
            break
        sp = max(1 / nu, (nu ** (-a) * Y[3] / Dk).max())
        d = cfl * h / sp
        k1 = rhs(nu, Y)
        k2 = rhs(nu + d / 2, Y + d / 2 * k1)
        k3 = rhs(nu + d / 2, Y + d / 2 * k2)
        k4 = rhs(nu + d, Y + d * k3)
        Y = Y + d / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        nu += d
        steps += 1
    return nu, Y, steps


def horizon_numbers(rec, ns):
    """mean of 2p^2 in ln r and max |p| over each of the last two periods"""
    out = []
    for per in (0, 1):
        r = rec[per * ns:(per + 1) * ns]
        zH = np.array([x[1] for x in r])
        kH = np.array([x[2] for x in r])
        qH = np.array([x[3] for x in r])
        p = qH * np.exp(zH) / kH
        w = kH * np.exp(-zH)
        out.append((C2 * np.mean(p * p * w), np.max(np.abs(p)), p))
    return out


def run_state(sol, D, nxi, R, om0, jmax, nper, g1=0.25, stride=1, M=None, mutate=None, scale=1.0, ns=0, cfl=0.1,
              verbose=True):
    n = D - 2
    Delta, m, M = load_cone(sol, D, M)
    m = m[::stride]
    t0 = time.time()
    ser = cone_series(m * scale, Delta, n, jmax, R, mutate, verbose)
    nu1, Y, steps = nu_march(ser, n, om0, g1, cfl, mutate)
    a = ser["a"]
    bc = np.array([Y[0], Y[1], -a * math.log(nu1) + Y[2], nu1 ** (-a) * Y[3], nu1 ** (1 - a) * Y[4]])
    mar = March(bc, ser["h"], ser["N"], a, nu1, n, nxi, Delta, mutate)
    if ns == 0:
        ns = int(1.5 * nxi ** 2 + 300)
    rec = mar.run(nper, ns)
    res = horizon_numbers(rec, ns)
    x, pmax, _ = res[1]
    return dict(solution=sol, D=D, M=M, Delta=Delta, a=a, x=x, pmax=pmax, drift=abs(x - res[0][0]) / abs(x),
                seconds=time.time() - t0, rec=rec, mar=mar, res=res, nu1=nu1, nsteps=steps, ns=ns)


def ref_row(sol, D):
    rows = [r for r in csv.DictReader(open(REF)) if r["solution"] == str(sol) and abs(float(r["D"]) - D) < 1e-9]
    rows.sort(key=lambda r: int(r["M"]))
    return rows[-1] if rows else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("arg", nargs="?")
    ap.add_argument("--nxi", type=int, default=24)
    ap.add_argument("--radius", type=int, default=10)
    ap.add_argument("--om0", type=float, default=0.15)
    ap.add_argument("--jmax", type=int, default=16)
    ap.add_argument("--g1", type=float, default=0.25)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--nper", type=int, default=7)
    ap.add_argument("--ns", type=int, default=0)
    ap.add_argument("--cfl", type=float, default=0.1)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--M", type=int, default=None)
    a = ap.parse_args()
    if a.cmd == "run":
        sol, D = a.arg.split(":")
        r = run_state(int(sol), float(D), a.nxi, a.radius, a.om0, a.jmax, a.nper, a.g1, a.stride, a.M, a.mutate,
                      a.scale, a.ns, a.cfl)
        ref = ref_row(int(sol), float(D))
        print(f"sol {sol} D {D}: x={r['x']:.9e} max|p|={r['pmax']:.6e} drift={r['drift']:.1e} a={r['a']:.6f} "
              f"nu1={r['nu1']:.4f} time {r['seconds']:.0f}s")
        if ref:
            print(f"  reference: two_p2={float(ref['two_p2']):.9e} max_p={float(ref['max_p']):.6e}")


if __name__ == "__main__":
    main()
