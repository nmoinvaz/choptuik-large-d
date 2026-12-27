#!/usr/bin/env python3
"""horizon_check.py: a second program for the Cauchy horizon, written from the Einstein-scalar equations alone (#1332).

It shares with outer_patch.py only the field on the past light cone (data/cone_data.csv) and the normalization of the
field, R_ab = 2 (D-2) d_a phi d_b phi (the cone constraint then reads d ln w / d ln r = 2 m^2).

Coordinates: ingoing rays v = const and the areal radius r along them, ds^2 = 2H dv dr - 2Hk dv^2 + r^2 dOmega_n,
n = D - 2.  The label v is a power of the regular label of the cone, so that the echo is (v, r) -> (l v, l r).  With
S = ln r, nu = v/r, sigma = ln v, z = ln(r/v) the equations are (notes/CAUCHY_HORIZON_REVIEW.md, section 2)

    ray:    d_z ln H = 2 phi_z^2      d_z k = (n-1)/2 (H - 2k)      d_z q = -n/2 (q + k phi_z e^-z)
    march:  phi_sigma = (1 - k e^-z) phi_z + q                       (q = v d_v phi at fixed u)

Stage 1: series in y = nu^(1-a) at the cone, a = the mean of 2 m^2 over an echo.  Its coefficients are periodic in S
and come from linear ODEs in S, solved on the grid of the cone data with a periodic finite-difference stencil.
Stage 2: the slices nu = const are marched in nu (RK4, finite differences in S) until 1 - nu^(1-a) k = g1.
Stage 3: from that slice the field is carried along the outgoing rays in sigma (Chebyshev collocation in a coordinate
xi = 0 on the attracting outgoing ray, the horizon), until it is periodic in sigma.  The slope on the horizon is
p = q e^z / k, and x is the mean of 2 p^2 in ln r.

    horizon_check.py run SOLUTION:D [options]     one state; --mutate=coef|reverse|c2, --scale=S for the controls
    horizon_check.py table                        the states of #1332, two grids each, against data/cauchy_horizon.csv;
                                                  writes solver/cauchy/data/horizon_check.csv (--out=FILE); exit code 1
                                                  when a state disagrees; --only=1:4,1:5 and --mutate=coef|reverse for
                                                  the check that must fail (give --out=FILE then, not the tracked table)
    horizon_check.py controls                     the controls that must fail; exit code 0 when all are seen
    horizon_check.py symbolic                     the reduced equations against the Ricci tensor, n = 2 and 3 (sympy)
    horizon_check.py epsfit SOLUTION:D            tries to fit the exponent of the non-smooth part of phi (it does not
                                                  resolve it; the output is in notes/CAUCHY_HORIZON_REVIEW.md, section 6)

Writes the table with  python3 solver/cauchy/horizon_check.py table  (from the root, 4 processes).
Float64 only, no np.longdouble.  Needs numpy."""
import argparse
import csv
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CONE = os.path.join(HERE, "data", "cone_data.csv")
REF = os.path.join(HERE, "data", "cauchy_horizon.csv")
OUT = os.path.join(HERE, "data", "horizon_check.csv")
C2 = 2.0
MG_EPS_D4 = 1.4710439e-6      # Martin-Garcia and Gundlach, gr-qc/0304070, as quoted in notes/CAUCHY_HORIZON.md
MG_EPS_D4_ERR = 8e-13

GRID_KEYS = ("stride", "R", "om0", "jmax", "nxi", "cfl")
G_A4 = dict(stride=3, R=10, om0=0.15, jmax=16, nxi=32, cfl=0.1)
# (solution, D, M of the cone row, grid A, grid B); stride takes every stride-th point of the cone row
STATES = [
    (1, 4.0, 192, G_A4, dict(stride=2, R=12, om0=0.25, jmax=20, nxi=48, cfl=0.05)),
    (1, 5.0, 128, dict(G_A4, stride=2), dict(stride=1, R=12, om0=0.25, jmax=22, nxi=48, cfl=0.05)),
    (1, 6.0, 96, dict(G_A4, stride=2), dict(stride=1, R=12, om0=0.25, jmax=24, nxi=48, cfl=0.05)),
    (1, 10.0, 48, dict(stride=1, R=10, om0=0.30, jmax=60, nxi=24, cfl=0.1),
     dict(stride=1, R=14, om0=0.35, jmax=70, nxi=40, cfl=0.05)),
    (1, 3.6, 160, dict(G_A4, stride=2), dict(stride=1, R=12, om0=0.25, jmax=22, nxi=48, cfl=0.05)),
    (3, 3.3, 288, G_A4, dict(stride=2, R=12, om0=0.25, jmax=22, nxi=48, cfl=0.05)),
    (2, 6.23125, 48, dict(stride=1, R=10, om0=0.20, jmax=40, nxi=32, cfl=0.1),
     dict(stride=1, R=14, om0=0.25, jmax=50, nxi=48, cfl=0.05)),
    (2, 12.0, 48, dict(stride=1, R=10, om0=0.20, jmax=40, nxi=32, cfl=0.1),
     dict(stride=1, R=14, om0=0.25, jmax=50, nxi=48, cfl=0.05)),
]
TOL = 1e-3          # pass bar for x and max|p|: this or the grid difference, whichever is larger


def load_cone(sol, D, M):
    rows = [r for r in csv.DictReader(open(CONE)) if r["solution"] == str(sol) and abs(float(r["D"]) - D) < 1e-9
            and int(r["M"]) == M]
    if not rows:
        raise SystemExit(f"no cone row for solution {sol}, D {D}, M {M}")
    rows.sort(key=lambda r: int(r["k"]))
    return float(rows[0]["Delta"]), np.array([float(r["m"]) for r in rows])


def ref_row(sol, D):
    rows = [r for r in csv.DictReader(open(REF)) if r["solution"] == str(sol) and abs(float(r["D"]) - D) < 1e-9]
    rows.sort(key=lambda r: int(r["M"]))
    return rows[-1] if rows else None


def fornberg_first(R):
    """weights of the first derivative on the points -R..R at 0, unit spacing (Fornberg's recursion)"""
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
    w = fornberg_first(R) / h
    Dm = np.zeros((N, N))
    for i in range(N):
        for o, wo in zip(range(-R, R + 1), w):
            Dm[i, (i + o) % N] += wo
    return Dm


def lagrange_weights(t, R):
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
    """coefficients of phi, phi_S, ln H^, k^, q^ in powers of omega = nu^(1-a)/(1-a), on the grid S_j = j h"""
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
    nk = (n - 1) / 2.0 * (1.01 if mutate == "coef" else 1.0)
    a = C2 * m @ m / N

    def solve(c, rhs):
        return np.linalg.solve(c * I - Dm, rhs)

    phi, phiS, P, ell, Hh, kh, qh = (np.zeros((jmax + 1, N)) for _ in range(7))
    A0 = Dm + one
    phiS[0] = m
    phi[0] = np.linalg.solve(A0, m)
    P[0] = m
    ell[0] = np.linalg.solve(A0, C2 * m * m - a)
    Hh[0] = np.exp(ell[0])
    kh[0] = np.linalg.solve(Dm + (a + n - 1) * I, nk * Hh[0])
    qh[0] = np.linalg.solve(Dm + (a + n / 2.0 - 1) * I, -(n / 2.0) * kh[0] * m)
    cmin = 1e9
    for j in range(1, jmax + 1):
        acc = qh[j - 1] - sum(kh[i] * phiS[j - 1 - i] for i in range(j))
        acc = acc + (1 - a) * sum((l + 1) * phi[l + 1] * kh[j - 2 - l] for l in range(j - 1))
        phi[j] = acc / j
        phiS[j] = Dm @ phi[j]
        P[j] = phiS[j] - (1 - a) * qh[j - 1] + (1 - a) * sum(kh[i] * P[j - 1 - i] for i in range(j))
        ell[j] = solve((1 - a) * j, -C2 * sum(P[i] * P[j - i] for i in range(j + 1)))
        Hh[j] = sum(i * ell[i] * Hh[j - i] for i in range(1, j + 1)) / j
        ck = j * (1 - a) - a - (n - 1)
        cq = j * (1 - a) - a - n / 2.0 + 1
        cmin = min(cmin, abs(ck), abs(cq))
        kh[j] = solve(ck, -nk * Hh[j])
        qh[j] = solve(cq, (n / 2.0) * sum(kh[i] * P[j - i] for i in range(j + 1)))
    if verbose:
        print(f"  cone: N={N} a={a:.9f} min|c|={cmin:.3f}")
    return dict(N=N, h=h, a=a, phi=phi, phiS=phiS, ell=ell, kh=kh, qh=qh, Dm=Dm, nk=nk, n=n, Delta=Delta)


def series_at(ser, nu):
    a = ser["a"]
    pw = (nu ** (1 - a) / (1 - a)) ** np.arange(ser["phi"].shape[0])
    return {k: pw @ ser[k] for k in ("phi", "phiS", "ell", "kh", "qh")}


def series_constraint(ser, nu, sigma=0.37, h=1e-4):
    """residual of the (v, v) field equation on the series, relative to its largest term; the equations of the march
    do not use that equation.  nu must be inside the radius of convergence of the series"""
    a, n, per = ser["a"], ser["n"], Periodic(ser["h"], ser["N"], 8)
    z = -math.log(nu)

    def fields(sg, zz):
        v = math.exp(-zz)
        s = series_at(ser, v)
        S = (sg + zz) % ser["Delta"]
        return np.array([per(s["phi"], S), -a * math.log(v) + per(s["ell"], S), v ** (-a) * per(s["kh"], S),
                         v ** (1 - a) * per(s["qh"], S)])

    f0 = fields(sigma, z)
    dz = (fields(sigma, z + h) - fields(sigma, z - h)) / (2 * h)
    ds = (fields(sigma + h, z) - fields(sigma - h, z)) / (2 * h)
    _, lnH, k, q = f0
    H = math.exp(lnH)

    def dop(i):
        return ds[i] - dz[i] + k * math.exp(-z) * dz[i]

    terms = [dop(2), -k * dop(1), k * (n - 1) / 2 * math.exp(-z) * (2 * k - H), C2 * math.exp(z) * q * q]
    return abs(sum(terms)) / max(abs(t) for t in terms)


def nu_march(ser, om0, g1, cfl):
    """march the slices nu = const from the series to the first slice with min(1 - nu^(1-a) k) = g1"""
    a, h, Dm, N, n, nk = ser["a"], ser["h"], ser["Dm"], ser["N"], ser["n"], ser["nk"]
    nu = ((1 - a) * om0) ** (1 / (1 - a))
    st = series_at(ser, nu)
    Y = np.array([st["phi"], st["phiS"], st["ell"], st["kh"], st["qh"]])
    sgn = (-1.0) ** np.arange(N)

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
        Y = Y - np.outer(Y @ sgn / N, sgn)      # the central stencil does not see the alternating mode
        nu += d
        steps += 1
    return nu, Y, steps


class Cheb:
    """Chebyshev nodes on xi in [0,1], node 0 at xi = 1; derivative matrix and the integral from xi to 1"""

    def __init__(self, N):
        self.N = N
        x = np.cos(np.pi * np.arange(N + 1) / N)
        c = np.ones(N + 1)
        c[0] = c[-1] = 2
        c *= (-1.0) ** np.arange(N + 1)
        X = np.tile(x, (N + 1, 1)).T
        Dx = np.outer(c, 1 / c) / (X - X.T + np.eye(N + 1))
        Dx -= np.diag(Dx.sum(axis=1))
        self.xi = (x + 1) / 2
        self.D = 2 * Dx
        Vi = np.linalg.inv(np.polynomial.chebyshev.chebvander(x, N))
        Jm = np.zeros((N + 1, N + 1))
        for mth in range(N + 1):
            cc = np.zeros(N + 1)
            cc[mth] = 1
            Jm[:, mth] = np.polynomial.chebyshev.chebval(x, np.polynomial.chebyshev.chebint(cc, lbnd=1))
        self.J = -(Jm @ Vi) / 2


class March:
    """stage 3: the top boundary is the slice nu1; the lower boundary z_H(sigma) is an outgoing ray"""

    def __init__(self, bc, h, N, nu1, n, nxi, Delta, mutate=None):
        self.n, self.Delta = n, Delta
        self.zhi = -math.log(nu1)
        self.ch = Cheb(nxi)
        self.bc = bc
        self.per = Periodic(h, N, 8)
        self.kc = (n - 1) / 2.0 * (1.01 if mutate == "coef" else 1.0)

    def bcs(self, sigma):
        return self.per(self.bc, (sigma + self.zhi) % self.Delta)

    def rhs(self, sigma, Y):
        ch, n = self.ch, self.n
        phi, zH = Y[:-1].copy(), Y[-1]
        L = self.zhi - zH
        ph_top, dph_top, lnH_top, k_top, q_top, _ = self.bcs(sigma)
        phi[0] = ph_top
        phx = ch.D @ phi
        phz = phx / L
        H = np.exp(lnH_top - (ch.J @ (C2 * phx * phx)) / L)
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
        return np.append(dphi, kH * math.exp(-zH) - 1.0), (k[-1], q[-1], (ch.D @ k)[-1] / L)

    def run(self, nper, ns, L0=0.05):
        zH0 = self.zhi - L0
        b0 = self.bcs(0.0)
        Y = np.append(b0[0] + b0[5] * (zH0 + self.ch.xi * L0 - self.zhi), zH0)
        dt = self.Delta / ns
        rec, sigma = [], 0.0
        self.snap = []
        for step in range(nper * ns):
            k1, _ = self.rhs(sigma, Y)
            k2, _ = self.rhs(sigma + dt / 2, Y + dt / 2 * k1)
            k3, _ = self.rhs(sigma + dt / 2, Y + dt / 2 * k2)
            k4, _ = self.rhs(sigma + dt, Y + dt * k3)
            Y = Y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            sigma += dt
            if step >= (nper - 2) * ns:
                _, (kH, qH, kz) = self.rhs(sigma, Y)
                rec.append((Y[-1], kH, qH, kz))
                if step >= (nper - 1) * ns and (step - (nper - 1) * ns) % (ns // 32) == 0:
                    self.snap.append(Y.copy())
        return np.array(rec)


def horizon_numbers(rec, ns):
    """mean of 2 p^2 in ln r, max |p| and harmonics 1 and 3 of p, over each of the last two echoes"""
    out = []
    for per in (0, 1):
        r = rec[per * ns:(per + 1) * ns]
        p = r[:, 2] * np.exp(r[:, 0]) / r[:, 1]
        c = np.abs(np.fft.rfft(p)) / len(p) * 2
        out.append((C2 * np.mean(p * p * r[:, 1] * np.exp(-r[:, 0])), np.max(np.abs(p)), c[1], c[3]))
    return out


def run_state(sol, D, M, grid, g1=0.05, nper=7, mutate=None, scale=1.0, keep=False):
    global C2
    saved = C2
    if mutate == "c2":
        C2 = 1.05 * C2
    try:
        return _run_state(sol, D, M, grid, g1, nper, mutate, scale, keep)
    finally:
        C2 = saved


def _run_state(sol, D, M, grid, g1, nper, mutate, scale, keep):
    n = D - 2
    Delta, m = load_cone(sol, D, M)
    m = m[::int(grid["stride"])]
    if mutate == "reverse":
        m = m[::-1]
    t0 = time.time()
    ser = cone_series(m * scale, Delta, n, int(grid["jmax"]), int(grid["R"]), mutate)
    nu1, Y, steps = nu_march(ser, grid["om0"], g1, grid["cfl"])
    a = ser["a"]
    y1 = nu1 ** (1 - a)
    P1 = (Y[1] - y1 * Y[4]) / (1 - y1 * Y[3])
    bc = np.array([Y[0], Y[1], -a * math.log(nu1) + Y[2], nu1 ** (-a) * Y[3], nu1 ** (1 - a) * Y[4], P1])
    mar = March(bc, ser["h"], ser["N"], nu1, n, int(grid["nxi"]), Delta, mutate)
    ns = int(1.5 * grid["nxi"] ** 2 + 300)
    rec = mar.run(nper, ns)
    res = horizon_numbers(rec, ns)
    x, pmax, p1, p3 = res[1]
    con = series_constraint(ser, ((1 - a) * grid["om0"] * 0.8) ** (1 / (1 - a)))
    last = rec[ns:]
    floq = 1 + float(np.mean(np.exp(-last[:, 0]) * (last[:, 3] - last[:, 1])))
    out = dict(solution=sol, D=D, M=M, Delta=Delta, a=a, x=x, pmax=pmax, p1=p1, p3=p3, drift=abs(x - res[0][0]) / x,
               constraint=con, nu1=nu1, zH=float(rec[:, 0].mean()), floquet=floq, seconds=time.time() - t0)
    if keep:
        out["march"] = mar
    return out


def eps_of(x, D):
    return (D - 2) / (2 * (1 - x)) - 1


def run_both(args):
    sol, D, M, ga, gb, mutate = args
    out = []
    for g in (ga, gb):
        try:
            with np.errstate(all="ignore"):
                out.append(run_state(sol, D, M, g, mutate=mutate))
        except Exception as e:                      # a failed state is a row of the table, not a crash
            out.append(dict(failed=f"{type(e).__name__}: {e}"))
    return out


def table(out_path, mutate=None, only=None):
    t0 = time.time()
    states = [st for st in STATES if only is None or f"{st[0]}:{st[1]:g}" in only.split(",")]
    with ProcessPoolExecutor(4) as ex:
        results = list(ex.map(run_both, [(s, D, M, ga, gb, mutate) for s, D, M, ga, gb in states]))
    fields = ["solution", "D", "M", "Delta", "a", "x_A", "x_B", "pmax_A", "pmax_B", "p3_over_p1_B", "grid_diff_x",
              "grid_diff_p", "ref_two_p2", "ref_max_p", "ref_p3_over_p1", "x_vs_ref", "p_vs_ref", "pass_x", "pass_p", "eps_B", "eps_ref",
              "constraint_B", "drift_B", "floquet_B", "nu1_B", "seconds", "status"]
    rows, ok = [], True
    for (s, D, M, ga, gb), (A, B) in zip(states, results):
        ref = ref_row(s, D)
        row = dict(solution=s, D=D, M=M, ref_two_p2=ref["two_p2"], ref_max_p=ref["max_p"],
                   ref_p3_over_p1=f"{float(ref['p3']) / float(ref['p1']):.2e}")
        bad = A.get("failed") or B.get("failed") or (None if min(A["x"], B["x"]) > 0 else "x not positive")
        if bad:
            row["status"] = "no result: " + bad
            rows.append(row)
            continue
        gx = abs(A["x"] - B["x"]) / B["x"]
        gp = abs(A["pmax"] - B["pmax"]) / B["pmax"]
        vx = (B["x"] - float(ref["two_p2"])) / float(ref["two_p2"])
        vp = (B["pmax"] - float(ref["max_p"])) / float(ref["max_p"])
        px, pp = abs(vx) <= max(TOL, gx), abs(vp) <= max(TOL, gp)
        row.update(Delta=f"{B['Delta']:.12f}", a=f"{B['a']:.9f}", x_A=f"{A['x']:.9e}", x_B=f"{B['x']:.9e}",
                   pmax_A=f"{A['pmax']:.7e}", pmax_B=f"{B['pmax']:.7e}", p3_over_p1_B=f"{B['p3'] / B['p1']:.2e}",
                   grid_diff_x=f"{gx:.2e}", grid_diff_p=f"{gp:.2e}", x_vs_ref=f"{vx:+.2e}", p_vs_ref=f"{vp:+.2e}",
                   pass_x=int(px), pass_p=int(pp), eps_B=f"{eps_of(B['x'], D):.9e}", eps_ref=f"{float(ref['eps']):.9e}",
                   constraint_B=f"{B['constraint']:.1e}", drift_B=f"{B['drift']:.1e}", floquet_B=f"{B['floquet']:+.1e}", nu1_B=f"{B['nu1']:.3f}", seconds=f"{A['seconds'] + B['seconds']:.0f}",
                   status="ok" if px and pp else "disagrees")
        ok &= px and pp
        rows.append(row)
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print({k: r.get(k, "") for k in ("solution", "D", "x_A", "x_B", "ref_two_p2", "x_vs_ref", "grid_diff_x",
                                         "p_vs_ref", "status")})
    d4 = [r for r in rows if r["solution"] == 1 and r["D"] == 4.0 and r.get("eps_B")]
    if d4:
        e = float(d4[0]["eps_B"])
        print(f"D 4: eps = {e:.9e} against {MG_EPS_D4:.7e} (+-{MG_EPS_D4_ERR:.0e}) of gr-qc/0304070: "
              f"difference {abs(e - MG_EPS_D4) / MG_EPS_D4:.1e} relative, grid difference {d4[0]['grid_diff_x']}")
    print(f"{sum(1 for r in rows if r['status'].startswith('no result'))} state(s) without a result; "
          f"{time.time() - t0:.0f} s; wrote {out_path}")
    return 0 if ok else 1


def controls():
    """a wrong coefficient (1% on (n-1)/2 in the k equation), 5% on the normalization of the field (the 2 in 2 m^2), the
    cone data in the wrong direction and the cone field scaled by 1.001 must all move the results; the last by the amount
    the slope at 0.99 and 1.01 predicts"""
    sol, D, M, ga, _ = STATES[0]
    ref = float(ref_row(sol, D)["two_p2"])
    jobs = dict(base=(None, 1.0), coef=("coef", 1.0), reverse=("reverse", 1.0), c2=("c2", 1.0), up=(None, 1.001),
                up2=(None, 1.01), lo2=(None, 0.99))
    with ProcessPoolExecutor(4) as ex:
        futs = {k: ex.submit(run_state, sol, D, M, ga, 0.05, 7, mu, sc) for k, (mu, sc) in jobs.items()}
        r = {k: f.result() for k, f in futs.items()}
    print("D 4, grid A:")
    for k, v in r.items():
        print(f"  {k:8s} x={v['x']:.6e} ({(v['x'] - ref) / ref:+.2e} of ref)  max|p|={v['pmax']:.6e}  "
              f"series constraint={v['constraint']:.1e}")
    slope = (math.log(r["up2"]["x"]) - math.log(r["lo2"]["x"])) / (math.log(1.01) - math.log(0.99))
    shift = (r["up"]["x"] - r["base"]["x"]) / r["base"]["x"]
    print(f"  d ln x / d ln s = {slope:.3f} from s = 0.99 and 1.01; predicted shift of x at s = 1.001 {slope * 1e-3:+.2e}, "
          f"measured {shift:+.2e}")
    seen = {"coef": abs((r["coef"]["x"] - ref) / ref) > TOL and r["coef"]["constraint"] > 1e-4 > r["base"]["constraint"],
            "reverse": abs((r["reverse"]["x"] - ref) / ref) > TOL,
            "c2": abs((r["c2"]["x"] - ref) / ref) > TOL and abs(r["c2"]["pmax"] / r["base"]["pmax"] - 1) > TOL,
            "scale": abs(shift - slope * 1e-3) < 0.1 * abs(slope * 1e-3) and abs(shift) > 2e-5}
    for k, v in seen.items():
        print(f"  control {k}: {'seen' if v else 'NOT seen'}")
    return 0 if all(seen.values()) else 1


def epsfit(sol, D):
    """the exponent p = 1 + eps of the non-smooth part of phi along the rays, two ways.  (a) a joint fit over 32 phases
    of the echo of phi(xi) = sum_j c_j xi^j + xi^p sum_j b_j xi^j with p shared; its error is from the curvature of the sum
    of squares.  (b) the decay of the Chebyshev coefficients c_k of phi(xi), which go like k^-(2p+1) for a term xi^p at the
    end xi = 0, as an rms over the phases; this one works where 1 + eps is not an integer"""
    st = next(t for t in STATES if t[0] == sol and abs(t[1] - D) < 1e-9)
    with np.errstate(all="ignore"):
        r = run_state(sol, D, st[2], dict(st[3], nxi=96), keep=True)
    mar = r["march"]
    xi = mar.ch.xi
    p_formula = (D - 2) / (2 * (1 - r["x"]))
    print(f"sol {sol} D {D}: x = {r['x']:.6e}; formula 1 + eps = {p_formula:.7f} ({(D - 2) / 2:.7f} without x)")

    def total(p, Js, Jn, xb):
        sel = (xi > 0) & (xi <= xb)
        xs = xi[sel]
        tot, dof = 0.0, 0
        for Y in mar.snap:
            A = np.vstack([xs ** j for j in range(Js + 1)] + [xs ** (p + j) for j in range(Jn + 1)]).T
            c, *_ = np.linalg.lstsq(A, Y[:-1][sel], rcond=None)
            tot += np.sum((A @ c - Y[:-1][sel]) ** 2)
            dof += len(xs) - Js - Jn - 2
        return tot, dof

    for Js, Jn, xb in ((3, 2, 1.0), (4, 3, 1.0), (5, 4, 1.0), (6, 5, 1.0)):
        grid_p = np.arange(0.3, 1.8, 0.01)
        t = np.array([total(p, Js, Jn, xb)[0] for p in grid_p])
        i = int(np.argmin(t))
        j = max(1, min(len(t) - 2, i))
        c = np.polyfit(grid_p[j - 1:j + 2], t[j - 1:j + 2], 2)
        s2 = t[i] / total(grid_p[i], Js, Jn, xb)[1]
        err = math.sqrt(s2 / c[0]) if c[0] > 0 else float("nan")
        print(f"  model smooth {Js}, non-smooth {Jn}, xi <= {xb}: p = {-c[1] / (2 * c[0]):.4f} +- {err:.4f} (rms residual {math.sqrt(s2):.1e})")
    N = mar.ch.N
    x = np.cos(np.pi * np.arange(N + 1) / N)
    Vi = np.linalg.inv(np.polynomial.chebyshev.chebvander(x, N))
    env = np.sqrt(np.mean([(Vi @ Y[:-1]) ** 2 for Y in mar.snap], axis=0))
    res = {}
    for name, extra in (("k^-(2p+1)", False), ("k^-(2p+1) (1 + b/k)", True)):
        ps = []
        for k0 in (10, 12, 14, 16, 20):
            kk = np.arange(k0, N)
            cols = [np.ones(len(kk)), np.log(kk)] + ([1 / kk] if extra else [])
            slope = np.linalg.lstsq(np.vstack(cols).T, np.log(env[kk]), rcond=None)[0][1]
            ps.append((-slope - 1) / 2)
        ps = np.array(ps)
        res[extra] = np.median(ps)
        print(f"  Chebyshev tail |c_k| ~ {name} over k0..{N - 1}, k0 = 10, 12, 14, 16, 20: p = "
              f"{', '.join(f'{q:.4f}' for q in ps)}; median {np.median(ps):.4f} (half range {(ps.max() - ps.min()) / 2:.4f})")
    print(f"  p = {(res[False] + res[True]) / 2:.4f} +- {abs(res[True] - res[False]) / 2:.4f} (midpoint of the two medians, "
          f"half their difference); formula {p_formula:.4f}")
    return 0


def symbolic(mutate=None):
    """the reduced equations against the Ricci tensor of ds^2 = 2H dv dr - 2Hk dv^2 + r^2 dOmega_n for n = 2, 3;
    exit code 0 when all residuals vanish (--mutate=coef puts 1.01 on the coefficient of the k equation)"""
    import sympy as sp
    bad = 0
    for n in (2, 3):
        v, r = sp.symbols("v r", positive=True)
        th = sp.symbols(f"t1:{n + 1}")
        H, k, ph = (sp.Function(f)(v, r) for f in ("H", "k", "phi"))
        X = [v, r, *th]
        N = n + 2
        g = sp.zeros(N, N)
        g[0, 0], g[0, 1], g[1, 0] = -2 * H * k, H, H
        fac = r ** 2
        for i in range(n):
            g[2 + i, 2 + i] = fac
            fac = fac * sp.sin(th[i]) ** 2
        gi = g.inv()
        Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                     for d in range(N)) / 2 for c in range(N)] for b in range(N)] for a in range(N)]

        def Ric(b, c):
            return sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                       + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(N))
                       for a in range(N))

        kap = C2 * n
        Err = Ric(1, 1) - kap * sp.diff(ph, r) ** 2
        Ett = Ric(2, 2)
        sg = H * r ** n
        box = sum(sp.diff(sg * gi[a, b] * sp.diff(ph, X[b]), X[a]) for a in range(2) for b in range(2)) / sg
        f1 = sp.diff(H, r) / H - C2 * r * sp.diff(ph, r) ** 2                       # (1)
        f2 = sp.diff(k, r) - (n - 1) / 2 * (1.01 if mutate == "coef" else 1) / r * (H - 2 * k)       # (2)
        Q = sp.diff(ph, v) + k * sp.diff(ph, r)
        f3 = sp.diff(Q, r) + n / (2 * r) * Q + n * k / (2 * r) * sp.diff(ph, r)    # (3)
        Hr = sp.diff(H, r)
        kr = sp.solve(f2, sp.diff(k, r))[0]
        res = [sp.simplify(Err.subs(Hr, sp.solve(f1, Hr)[0])), sp.simplify(Ett.subs(sp.diff(k, r), kr)),
               sp.simplify((box - 2 * f3 / H).subs(sp.diff(k, r), kr))]
        for name, e in zip(("(1) from rr", "(2) from theta theta", "(3) from box phi"), res):
            ok = e == 0
            bad += not ok
            print(f"  n = {n}: {name}: {'zero' if ok else str(e)[:80]}")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("arg", nargs="?")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--g1", type=float, default=0.05)
    ap.add_argument("--nper", type=int, default=7)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--M", type=int, default=None)
    ap.add_argument("--grid", default="A")
    ap.add_argument("--only", default=None, help="table: comma list of SOLUTION:D")
    for key in GRID_KEYS:
        ap.add_argument("--" + key, type=float, default=None)
    a = ap.parse_args()
    if a.cmd == "table":
        sys.exit(table(a.out, a.mutate, a.only))
    if a.cmd == "controls":
        sys.exit(controls())
    if a.cmd == "symbolic":
        sys.exit(symbolic(a.mutate))
    if a.cmd == "epsfit":
        sol, D = a.arg.split(":")
        sys.exit(epsfit(int(sol), float(D)))
    sol, D = a.arg.split(":")
    st = next(s for s in STATES if s[0] == int(sol) and abs(s[1] - float(D)) < 1e-9)
    grid = dict(st[3] if a.grid == "A" else st[4])
    for key in GRID_KEYS:
        if getattr(a, key) is not None:
            grid[key] = getattr(a, key)
    r = run_state(int(sol), float(D), a.M or st[2], grid, a.g1, a.nper, a.mutate, a.scale)
    print(f"sol {sol} D {D}: x={r['x']:.9e} max|p|={r['pmax']:.6e} p3/p1={r['p3'] / r['p1']:.1e} drift={r['drift']:.1e} "
          f"a={r['a']:.6f} nu1={r['nu1']:.4f} constraint={r['constraint']:.1e} time {r['seconds']:.0f}s")
    ref = ref_row(int(sol), float(D))
    if ref:
        print(f"  reference: two_p2={float(ref['two_p2']):.9e} max_p={float(ref['max_p']):.6e}")


if __name__ == "__main__":
    main()
