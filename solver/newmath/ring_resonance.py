#!/usr/bin/env python3
"""ring_resonance.py: what decides how many pairs of light rings a solution has? (#1335; notes/RING_RESONANCES.md)

The rays are those of light_rays_higher.py (gauge of Reiterer and Trubowitz): h = xi pi + sqrt(pi^2 + a^2 / xi^2), a = rho / mu, in (x, y = xi pi) and in the
states' time theta = t, over which the metric has period 2 pi (half an echo).  There the flow is mu times
    x' = x + y / W,    y' = W / x - Q_x / (2 W),    W = sqrt(y^2 + Q),    Q = a^2,
and a ray turns around the center at the rate Q / (x W).  The rotation number of a closed ray is the angle, over 2 pi, that a tangent vector of the linearized
return map turns in (x, y) over one half echo, counted clockwise and followed without losing whole turns.

The background between stored states is the polynomial in ln(D - 3) through the six nearest ones (mu and every Chebyshev-Fourier coefficient of a).

The tables beside this file, from the repository root (BG: samples of solutions 1 to 3, BG4: of solution 4, both made by sample):
    ring_resonance.py loo --bg=BG --out=ring_resonance_loo.csv
    ring_resonance.py count --bg=BG --out=ring_resonance_count.csv
    ring_resonance.py ends --bg=BG --out=ring_resonance_ends.csv
    ring_resonance.py drive --bg=BG --out=ring_resonance_drive.csv
    ring_resonance.py resonant --bg=BG --ends=solver/newmath/ring_resonance_ends.csv --out=ring_resonance_turning.csv
    ring_resonance.py means --bg=BG --out=ring_resonance_means.csv
    ring_resonance.py average --bg=BG --order=3 --out=ring_resonance_average.csv
    ring_resonance.py second --bg=BG --out=ring_resonance_second.csv
    ring_resonance.py periods --bg=BG --out=ring_resonance_periods.csv
    ring_resonance.py curve --bg=BG --out=ring_resonance_curve.csv
    ring_resonance.py predict --k=4 --D=3.9,3.8,4.1,4.3,4.5 --bg=BG4 --out=ring_resonance_predict.csv
    ring_resonance.py blind --k=4 --bg=BG4 --out=ring_resonance_blind.csv
    ring_resonance.py normal --bg=BG --ends=solver/newmath/ring_resonance_ends.csv --out=ring_resonance_normal.csv
    ring_resonance.py low --bg=BGLOW --search=solver/newmath/ring_resonance_low_search.csv --out=ring_resonance_low.csv --ends_out=ring_resonance_low_ends.csv
    ring_resonance.py further --k=4 --m=1 --start=3.87 --D=3.6 --bg=BG4LOW --out=ring_resonance_further.csv
    ring_resonance.py further --k=4 --m=2 --start=3.56 --D=3.38 --bg=BG4LOW --out=ring_resonance_further_m2.csv
    ring_resonance.py further --k=4 --m=3 --start=3.28 --D=3.2 --bg=BG4LOW --out=ring_resonance_further_m3.csv
    ring_map.py pairs BG4LOW/s4_3.2_*.npz BG4LOW/s4_3.225_*.npz BG4LOW/s4_3.25_*.npz BG4LOW/s4_3.3_*.npz --solution=4 --xmin=0.005 --nx=56 --csv=ring_resonance_s4_search.csv
    ring_resonance.py census --k=4 --m=3 --D=3.3,3.25,3.225,3.2 --end=solver/newmath/ring_resonance_further_m3.csv --search=solver/newmath/ring_resonance_s4_search.csv --bg=BG4LOW --out=ring_resonance_s4_pairs.csv
    ring_map.py pairs BGLOW/s1_*.npz --solution=1 --xmin=0.005 --nx=56 --csv=ring_resonance_low_search.csv

    ring_resonance.py sample STATES/*.rts --bg=DIR [--procs=6]          DIR/sK_D_nq128.npz by light_rays_higher.py sample
    ring_resonance.py loo --bg=DIR [--out=CSV] [--mutate=period]        the interpolation in D against each stored state left out
    ring_resonance.py planted [--mutate=period|bracket|harmonic|kappa]  rotation number, averaging series and normal form on cases with a known answer
    ring_resonance.py count --bg=DIR --out=CSV [--mutate=period|end]    step 2: rotation numbers of both rings of each pair against D, up to its end
    ring_resonance.py ends --bg=DIR --out=CSV [--fam=mean,inv2,ham] [--mutate=s0|harmonic|join]     step 3: D where each pair ends (trace 2) with the pulsing times s
    ring_resonance.py drive --bg=DIR --out=CSV                          the resonant drive: its frequency, amplitude term, strength and the predicted shift of n
    ring_resonance.py average --bg=DIR --out=CSV [--mutate=harmonic|bracket]           step 4: n at the ends from the averaged Hamiltonian, order by order
    ring_resonance.py second --bg=DIR --out=CSV [--mutate=family]       the exact second order in the pulsing, harmonic by harmonic
    ring_resonance.py means --bg=DIR --out=CSV [--mutate=swap]          step 5: n at the true ends with each average
    ring_resonance.py periods --bg=DIR --out=CSV                        step 7: half echo, frequency of the ring, their product
    ring_resonance.py curve --bg=DIR --out=CSV                          n of the averaged ring against D
    ring_resonance.py derive [--mutate=generator|bracket|fold]          sympy: the second-order averaging term and the fold of the driven oscillator
    ring_resonance.py resonant --bg=DIR --ends=CSV --out=CSV            each pair's end against the pulsing's strength, averaged in the turning frame
    ring_resonance.py predict --k=4 --D=3.9,... --bg=DIR --out=CSV      step 6: pairs and last end from the averaged ring alone
    ring_resonance.py low --bg=DIR --out=CSV --ends_out=CSV [--search=CSV] [--mutate=whole]   the extra pair just above D = 3 (ring_resonance_low.csv and
                                                                          ring_resonance_low_ends.csv)
    ring_resonance.py further --k=4 --m=1 --start=3.87 --D=3.6 --bg=DIR --out=CSV [--mutate=whole|partner]   a further pair's end and its two rings below it
    ring_resonance.py census --k=4 --m=3 --D=3.3,... --end=CSV --search=CSV --bg=DIR --out=CSV [--mutate=end]   the further pairs at stored states
    ring_resonance.py blind --k=4 --bg=DIR --out=CSV [--mutate=period|guess|rings]  step 6: the last pair found on the full equations
    ring_resonance.py normal --bg=DIR --ends=CSV --out=CSV [--mutate=pump]    the next orders of the driven oscillator (resonant normal form)
--pairs=1last,2second,... restricts count, ends, drive, average and second to those pairs.  --nsteps=800 RK4 steps per half echo.
Every command exits 0, or prints a FAIL line and exits 1.  Float64 only; no 80-bit longdouble.  Needs numpy, scipy, and multidouble for the fits (requirements-dd.txt).
"""
import csv
import glob
import math
import os
import re
import subprocess
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la  # noqa: E402  (double-double fits; requirements-dd.txt)
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
NSTEPS = int(KW.get("nsteps", 800))
FAILS = []
NC = 129                      # nodes in xi of a sample
NH = 96                       # harmonics of theta kept
STENCIL = 6
XLO, XHI, HX = 0.02, 0.90, 0.002

# name, solution, label, whole number the pair comes from, true end (notes/RING_MAP.md, RING_END.md)
PAIRS = [("1last", 1, "last", 0, 3.46268), ("2second", 2, "second", 1, 3.33829), ("2last", 2, "last", 0, 3.7412),
         ("3third", 3, "third", 2, 3.25372), ("3second", 3, "second", 1, 3.50520), ("3last", 3, "last", 0, 3.87042)]


def chosen():
    want = KW["pairs"].split(",") if "pairs" in KW else [p[0] for p in PAIRS]
    return [p for p in PAIRS if p[0] in want]


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f": {detail}" if detail else ""), flush=True)
    if not ok:
        FAILS.append(name)


def finish():
    print("FAILED: " + ", ".join(FAILS) if FAILS else "all checks passed")
    sys.exit(1 if FAILS else 0)


def write_csv(path, head, rows):
    with open(path, "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(head)
        w.writerows([[f"{v:.10g}" if isinstance(v, (float, np.floating)) else v for v in r] for r in rows])
    print(f"{len(rows)} rows in {path}")


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


# ------------------------------------------------------------------------------------------------ backgrounds
UNODE = np.cos(np.pi * np.arange(NC) / (NC - 1))                     # u = 1 - 2 xi^2 at the nodes of a sample
VINV = np.linalg.inv(C.chebvander(UNODE, NC - 1))
XG = np.arange(XLO, XHI + HX / 2, HX)


def _xmats():
    """node values -> value, first and second xi-derivative on XG"""
    u = 1 - 2 * XG ** 2
    D1 = np.stack([C.chebder(row) for row in np.eye(NC)], 1)             # coefficients of d/du
    D2 = np.stack([C.chebder(row, 2) for row in np.eye(NC)], 1)
    V = C.chebvander(u, NC - 1)
    v0 = V @ VINV
    du = V[:, :NC - 1] @ D1 @ VINV
    d2u = V[:, :NC - 2] @ D2 @ VINV
    return v0, -4 * XG[:, None] * du, -4 * du + 16 * XG[:, None] ** 2 * d2u


XMATS = None


class Solution:
    """the stored states of one solution and the interpolation between them"""

    def __init__(s, k, bg):
        files = glob.glob(os.path.join(bg, f"s{k}_*.npz"))
        assert files, f"no samples of solution {k} in {bg}"
        st = []
        for f in files:
            z = np.load(f); F = z["F"]; m = F.shape[2] // 2; a = F[2][:, :m]
            g = np.fft.rfft(a, axis=1) / m; G = np.zeros((a.shape[0], NH), complex); n = min(NH, m // 2); G[:, :n] = g[:, :n]
            assert a.shape[0] == NC
            st.append((float(z["n"]) + 2, float(z["mu"]), G))
        st.sort(key=lambda t: t[0])
        s.k = k; s.D = np.array([t[0] for t in st]); s.mu = np.array([t[1] for t in st]); s.G = np.stack([t[2] for t in st])

    def stencil(s, D, drop=None):
        d = np.abs(np.log(s.D - 3) - math.log(D - 3))
        if drop is not None:
            d[drop] = np.inf
        return tuple(sorted(np.argsort(d)[:STENCIL]))

    def at(s, D, st=None):
        st = list(st or s.stencil(D)); x = np.log(s.D[st] - 3); x0 = math.log(D - 3)
        w = np.array([np.prod([(x0 - x[q]) / (x[p] - x[q]) for q in range(len(st)) if q != p]) for p in range(len(st))])
        return float(w @ s.mu[st]), np.einsum("i,ijk->jk", w, s.G[st])


def theta_values(G, th, keep=None):
    """a at the nodes (NC) and the times th (J,): (NC, J); keep = the harmonics kept (all)"""
    k = np.arange(NH); w = np.where(k == 0, 1.0, 2.0)
    if keep is not None:
        w = w * np.isin(k, keep)
    return ((G * w) @ np.exp(1j * np.outer(k, th))).real


MEANS = {"mean": (lambda a: a, lambda m: m), "inv2": (lambda a: a ** -2.0, lambda m: m ** -0.5),
         "inv1": (lambda a: 1 / a, lambda m: 1 / m), "ln": (lambda a: np.log(a), lambda m: np.exp(m))}


def node_mean(G, fam):
    """the mean of a over theta at the nodes, in the sense of fam"""
    f, finv = MEANS[fam]
    return finv(f(theta_values(G, 2 * np.pi * np.arange(256) / 256)).mean(1))


def node_values(G, fam, s, th, keep=None):
    """a_s = mean + s (a - mean) at the nodes and the times th; for fam ham, a itself (the average is taken in the flow)"""
    a = theta_values(G, th, keep)
    if fam == "ham" or (s == 1 and keep is None):
        return a
    m = node_mean(G, fam)[:, None]
    return m + s * (a - m)


def quintic(f, d, q):
    """coefficients (..., cells, 6) in t = (x - x_i) / HX from value, derivative, second derivative on XG (last axis)"""
    f0, f1 = f[..., :-1], f[..., 1:]; d0, d1 = HX * d[..., :-1], HX * d[..., 1:]; q0, q1 = HX ** 2 * q[..., :-1], HX ** 2 * q[..., 1:]
    c0, c1, c2 = f0, d0, q0 / 2
    r0, r1, r2 = f1 - c0 - c1 - c2, d1 - c1 - 2 * c2, q1 - 2 * c2
    return np.stack([c0, c1, c2, 10 * r0 - 4 * r1 + r2 / 2, -15 * r0 + 7 * r1 - r2, 6 * r0 - 3 * r1 + r2 / 2], -1)


class Field:
    """Q = a^2 on the RK4 times of one half echo (times 1.1 with --mutate=period in count) and on XG, and the ray flow with its variational equation"""

    def __init__(s, mu, G, fam="mean", sval=1.0, period=2 * np.pi, nsteps=NSTEPS, keep=None):
        global XMATS
        if XMATS is None:
            XMATS = _xmats()
        s.mu, s.fam, s.s, s.period, s.nsteps = mu, fam, sval, period, nsteps
        th = period * np.arange(2 * nsteps + 1) / (2 * nsteps)
        static = fam != "ham" and sval == 0
        s.static = static
        s.tab = s._table(G, fam, sval, th[:1] if static else th, keep)
        if fam == "ham":
            s.qtab = s._table(G, fam, 1.0, 2 * np.pi * np.arange(128) / 128, keep)

    def _table(s, G, fam, sval, th, keep):
        a = node_values(G, fam, sval, th, keep)
        v, d, q = (M @ a for M in XMATS)
        Q, Q1, Q2 = v * v, 2 * v * d, 2 * d * d + 2 * v * q
        return quintic(Q.T, Q1.T, Q2.T)                                  # (times, cells, 6)

    @staticmethod
    def _eval(c, t):
        c0, c1, c2, c3, c4, c5 = (c[..., i] for i in range(6))
        Q = c0 + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * c5))))
        Q1 = (c1 + t * (2 * c2 + t * (3 * c3 + t * (4 * c4 + t * 5 * c5)))) / HX
        Q2 = (2 * c2 + t * (6 * c3 + t * (12 * c4 + t * 20 * c5))) / HX ** 2
        return Q, Q1, Q2

    @staticmethod
    def _terms(x, y, Q, Q1, Q2):
        W = np.sqrt(y * y + Q); W3 = W * W * W
        return (x + y / W, W / x - Q1 / (2 * W),
                1 - y * Q1 / (2 * W3), Q / W3,
                Q1 / (2 * W * x) - W / x ** 2 - Q2 / (2 * W) + Q1 * Q1 / (4 * W3), y / (W * x) + Q1 * y / (2 * W3),
                Q / (x * W))

    def rhs(s, j, x, y):
        """mu times (x', y', J11, J12, J21, J22, angle') at the RK4 half step j"""
        xc = np.clip(x, XLO, XHI - 1e-9); f = (xc - XLO) / HX; i = np.minimum(f.astype(int), len(XG) - 2); t = f - i
        tab = s.tab[0 if s.static else j]
        out = s._terms(xc, y, *s._eval(tab[i], t))
        if s.fam == "ham" and s.s != 1:
            avg = s._terms(xc[None, :], y[None, :], *s._eval(s.qtab[:, i], t[None, :]))
            out = [s.s * o + (1 - s.s) * a.mean(0) for o, a in zip(out, avg)]
        return [s.mu * o for o in out]


def integrate(fd, z):
    """z (2, B) over one half echo: zT, Phi (2, 2, B), clockwise turns of the tangent vector Phi e1, turns of the ray around the center, inside"""
    x, y = z[0].astype(float).copy(), z[1].astype(float).copy(); B = x.size
    P = np.zeros((4, B)); P[0] = 1; P[3] = 1
    h = fd.period / fd.nsteps; ang = np.zeros(B); phi = np.zeros(B); inside = np.ones(B, bool); prev = np.zeros(B); big = 0.0

    def f(j, x, y, P):
        fx, fy, a, b, c, d, w = fd.rhs(j, x, y)
        return fx, fy, np.stack([a * P[0] + b * P[2], a * P[1] + b * P[3], c * P[0] + d * P[2], c * P[1] + d * P[3]]), w

    for n in range(fd.nsteps):
        j = 2 * n
        k1 = f(j, x, y, P)
        k2 = f(j + 1, x + h / 2 * k1[0], y + h / 2 * k1[1], P + h / 2 * k1[2])
        k3 = f(j + 1, x + h / 2 * k2[0], y + h / 2 * k2[1], P + h / 2 * k2[2])
        k4 = f(j + 2, x + h * k3[0], y + h * k3[1], P + h * k3[2])
        x = x + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y = y + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        P = P + h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]); phi += h / 6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        out = (x < XLO) | (x > XHI - 0.01) | ~np.isfinite(x + y)
        if out.any():
            inside &= ~out; x = np.where(out, 0.5, x); y = np.where(out, 0.0, y); P = np.where(out, np.eye(2).reshape(4, 1), P)
        now = np.arctan2(P[2], P[0]); d = (now - prev + np.pi) % (2 * np.pi) - np.pi; prev = now; ang += d
        big = max(big, float(np.abs(d[inside]).max()) if inside.any() else 0.0)
    integrate.max_step_angle = big
    return np.stack([x, y]), P.reshape(2, 2, B), -ang / (2 * np.pi), phi / (2 * np.pi), inside


def rotation(M, f):
    """the rotation number (turns, clockwise) of the monodromy M (2 x 2) whose first basis vector turned f turns: the whole turns from f, the rest from M"""
    tr = M[0, 0] + M[1, 1]
    if tr > 2:
        return float(round(f))
    if tr < -2:
        return round(f - 0.5) + 0.5
    th = math.acos(max(-1.0, min(1.0, tr / 2))) / (2 * np.pi)
    frac = th if M[1, 0] < 0 else 1 - th                                # M[1, 0] < 0: clockwise by th
    return frac + round(f - frac)


def closed_ray(fd, z0, tol=1e-11, itmax=30):
    """Newton for a fixed point of the return map from z0: dict or None"""
    z = np.array(z0, float).reshape(2, 1)
    last = np.inf
    for _ in range(itmax):
        zT, P, rot, phi, ins = integrate(fd, z)
        if not ins[0]:
            return None
        r = (zT - z)[:, 0]; M = P[:, :, 0]; res = np.abs(r).max()
        if res < tol * max(1, np.abs(z).max()) or (res < 1e-8 and res > 0.5 * last):
            return dict(x=float(z[0, 0]), y=float(z[1, 0]), M=M, tr=float(M[0, 0] + M[1, 1]), det=float(np.linalg.det(M)), turns=float(abs(phi[0])),
                        rot=rotation(M, rot[0]), res=float(res))
        last = res
        try:
            dz = np.linalg.solve(M - np.eye(2), r)
        except np.linalg.LinAlgError:
            return None
        lim = min(1.0, 0.03 / max(abs(dz[0]), 1e-30), 0.5 / max(abs(dz[1]), 1e-30))
        z = z - lim * dz.reshape(2, 1)
    return None


# ------------------------------------------------------------------------------------------------ the end of a pair
class End:
    """the point (x, y, D) where the return map with the pulsing times s has a closed ray of trace 2"""

    lowest = 3.02

    def __init__(s, sol, fam, stencil=None, keep=None, period=2 * np.pi):
        s.sol, s.fam, s.stencil, s.keep, s.period, s.cache = sol, fam, stencil, keep, period, {}

    def field(s, D, sval, st):
        key = (D, sval, st)
        if key not in s.cache:
            mu, G = s.sol.at(D, st)
            if len(s.cache) > 6:
                s.cache.clear()
            s.cache[key] = Field(mu, G, s.fam, sval, period=s.period, keep=s.keep)
        return s.cache[key]

    def residual(s, u, sval, st, jac=False):
        x, y, D = u; h = 2e-6
        fd = s.field(D, sval, st)
        pts = np.array([[x, x + h, x - h, x, x], [y, y, y, y + 10 * h, y - 10 * h]])
        zT, P, rot, _, ins = integrate(fd, pts)
        if not ins.all():
            return None
        tr = P[0, 0] + P[1, 1]
        G = np.array([zT[0, 0] - x, zT[1, 0] - y, tr[0] - 2])
        if not jac:
            return G, None, (P[:, :, 0], rot[0])
        J = np.zeros((3, 3))
        J[:2, :2] = P[:, :, 0] - np.eye(2)
        J[2, 0] = (tr[1] - tr[2]) / (2 * h); J[2, 1] = (tr[3] - tr[4]) / (20 * h)
        dD = 2e-5
        g = []
        for sg in (1, -1):
            zT2, P2, _, _, ins2 = integrate(s.field(D + sg * dD, sval, st), np.array([[x], [y]]))
            if not ins2.all():
                return None
            g.append(np.array([zT2[0, 0] - x, zT2[1, 0] - y, P2[0, 0, 0] + P2[1, 1, 0] - 2]))
        J[:, 2] = (g[0] - g[1]) / (2 * dD)
        return G, J, (P[:, :, 0], rot[0])

    def solve(s, u0, sval, itmax=20, quiet=True):
        """Newton from u0 = (x, y, D): (u, M, rot turns, residual) or None"""
        u = np.array(u0, float); st = s.stencil or s.sol.stencil(u[2]); best = None; J = None
        for it in range(itmax):
            r = s.residual(u, sval, st, jac=True)
            if r is None:
                return None
            G, J, (M, rot) = r
            res = max(np.abs(G[:2]).max(), 1e-3 * abs(G[2]))
            if not quiet:
                print(f"    it {it} x {u[0]:.8f} y {u[1]:.8f} D {u[2]:.8f} |map| {np.abs(G[:2]).max():.1e} tr-2 {G[2]:.1e}", flush=True)
            if np.abs(G[:2]).max() < 1e-10 and abs(G[2]) < 1e-7:
                return u, M, rot, res
            try:
                du = np.linalg.solve(J, G)
            except np.linalg.LinAlgError:
                return None
            lim = min(1.0, 0.02 / max(abs(du[0]), 1e-30), 0.15 / max(abs(du[1]), 1e-30), 0.02 / max(abs(du[2]), 1e-30))
            u = u - lim * du
            if not (s.lowest < u[2] < 4.3):
                return None
        return None


# ------------------------------------------------------------------------------------------------ stored rings and tracking
def stored_rings():
    """(solution, D) -> [(x, y, turns)] from the tables beside this file"""
    out = {}
    for name in ("ring_map_pairs.csv", "light_rays_higher_rings.csv"):
        for r in read_csv(os.path.join(HERE, name)):
            if r["x"]:
                out.setdefault((int(r["solution"]), round(float(r["D"]), 4)), []).append((float(r["x"]), float(r["y"]), float(r["turns"])))
    for name, k in (("ring_end_rings.csv", 1), ("ring_end_rings_s2.csv", 2)):
        for r in read_csv(os.path.join(HERE, name)):
            if r["x"] and r["gauge"] == "rt":
                out.setdefault((k, round(float(r["D"]), 4)), []).append((float(r["x"]), float(r["y"]), float(r["turns"])))
    return out


def branches(k, pair):
    """{ray: [(D, turns)]} of a pair (notes/RING_MAP.md)"""
    out = {}
    for r in read_csv(os.path.join(HERE, "ring_map_branches.csv")):
        if int(r["solution"]) == k and r["pair"] == pair:
            out.setdefault(r["ray"], []).append((float(r["D"]), float(r["turns"])))
    return {key: sorted(v) for key, v in out.items()}


def start_pair(sol, pair, end, Dreal):
    """both rings of the pair at the largest stored D below end - 0.002, polished on the full background: (D, [ring, ring])"""
    rings = stored_rings(); br = branches(sol.k, pair)
    Ds = sorted({D for (k, D) in rings if k == sol.k and 3.04 < D < Dreal - 0.002}, reverse=True)
    for D in Ds:
        mu, G = sol.at(D); fd = Field(mu, G)
        got = []
        for ray in ("fewer turns", "more turns"):
            a = np.array(br[ray]); want = float(np.interp(D, a[:, 0], a[:, 1]))
            cands = sorted((abs(t - want), x, y) for x, y, t in rings[(sol.k, D)] if abs(t - want) < 0.004 * want + 0.002)
            for _, x, y in cands[:3]:
                q = closed_ray(fd, (x, y))
                if q and abs(q["turns"] - want) < 0.004 * want + 0.002 and all(abs(q["x"] - o["x"]) > 1e-6 or abs(q["y"] - o["y"]) > 1e-5 for o in got):
                    got.append(q); break
        if len(got) == 2:
            return D, got
    raise RuntimeError(f"no stored pair for solution {sol.k} {pair}")


def true_end(sol, name, pair, Dtrue, endobj=None):
    """the end at s = 1, solved from the stored pair closest below it: (u, D of the pair, the two rings)"""
    D0, got = start_pair(sol, pair, name, Dtrue)
    E = endobj or End(sol, "mean")
    z0, z1 = (np.array([g["x"], g["y"]]) for g in got)
    for guess in ((z0 + z1) / 2, z0, z1):
        r = E.solve((guess[0], guess[1], Dtrue), 1.0)
        if r:
            return r[0], D0, got
    raise RuntimeError(f"{name}: no end found from the stored pair at D {D0}")


# ------------------------------------------------------------------------------------------------ step 2
RAYS = ("fewer turns", "more turns")


def track_ray(sol, br, rings, ray, D, guess, hist, period):
    """the ring of one branch at D: from the stored ring of that D if there is one, else from the guess, else in small steps from the last D found.
    A ring whose turns are not those of the branch (where the branch is stored) is another ring and is refused"""
    a = np.array(br[ray]); inside = a[0, 0] - 1e-9 <= D <= a[-1, 0] + 1e-9
    want = float(np.interp(D, a[:, 0], a[:, 1])) if inside else None
    stored = rings.get((sol.k, round(float(D), 4)), [])

    def ok(q):
        if q is None:
            return False
        if want is None or D > a[-1, 0] - 0.01:
            return True
        return abs(q["turns"] - want) < 0.004 * want + 0.002
    mu, G = sol.at(D); fd = Field(mu, G, period=period)
    cands = [np.array([x, y]) for t, x, y in sorted((abs(t - want), x, y) for x, y, t in stored) if t < 0.004 * want + 0.002] if want else []
    for z in cands[:2] + [guess]:
        q = closed_ray(fd, z, tol=1e-12)
        if ok(q):
            return q
    if hist:
        Da, z = hist[-1]
        for n in (8, 32):
            zz = z
            for Dm in np.linspace(Da, D, n)[1:]:
                mu2, G2 = sol.at(Dm); q = closed_ray(Field(mu2, G2, period=period), zz, tol=1e-12)
                if q is None:
                    break
                zz = np.array([q["x"], q["y"]])
            if ok(q):
                return q
    return None


def cmd_count():
    bg = KW["bg"]; rows = []; sols = {}
    period = 2 * np.pi * (1.1 if MUT == "period" else 1.0)
    rings = stored_rings()
    for name, k, pair, m, Dtrue in chosen():
        sol = sols.setdefault(k, Solution(k, bg))
        u, D0, got = true_end(sol, name, pair, Dtrue)
        Dend = u[2]; br = branches(k, pair)
        if MUT == "end":                                              # the control: the stored end moved
            Dtrue += 1e-3
        check(f"{name} end", abs(Dend - Dtrue) < 2e-4, f"D_end {Dend:.6f} against the stored {Dtrue} (bar 2e-4)")
        below = [float(D) for D in sol.D if D < Dend - 2e-3 and D >= (3.19 if k != 2 else 3.09)]
        near = [Dend - e for e in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6)]
        Ds = sorted(set(below + near + [D0]), reverse=True)
        zstar = u[:2]; e0 = Dend - D0
        for i in range(2):
            hist = []
            for D in Ds:
                z0 = np.array([got[i]["x"], got[i]["y"]])
                if len(hist) >= 2 and D < D0:
                    (Da, za), (Db, zb) = hist[-2], hist[-1]; guess = zb + (zb - za) * (D - Db) / (Db - Da)
                else:
                    guess = zstar + (z0 - zstar) * math.sqrt((Dend - D) / e0)
                q = track_ray(sol, br, rings, RAYS[i], D, guess, hist if D < D0 else [], period)
                if q is None:
                    print(f"  {name} D {D:.6f} {RAYS[i]}: not found", flush=True)
                    continue
                if D <= D0:
                    hist.append((D, np.array([q["x"], q["y"]])))
                role = "stable" if abs(q["tr"]) < 2 else "unstable"
                rows.append([name, k, pair, m, D, Dend, Dend - D, RAYS[i], role, q["x"], q["y"], q["turns"], q["tr"], q["det"], q["rot"]])
                print(f"  {name} D {D:.7f} {role:8s} x {q['x']:.6f} turns {q['turns']:.5f} trace {q['tr']:+.6g} rotation {q['rot']:.5f} max step {integrate.max_step_angle:.2f}", flush=True)
        mine = [r for r in rows if r[0] == name]
        hyp = [r for r in mine if r[12] > 2]
        check(f"{name} ring with trace above 2 has the whole number {m}", hyp and all(r[14] == m for r in hyp),
              f"{sorted({r[14] for r in hyp})} at {len(hyp)} D from {min((r[4] for r in hyp), default=0):.4f} to {max((r[4] for r in hyp), default=0):.4f}")
        stab = sorted((r for r in mine if -2 < r[12] < 2 and r[12] > 1.0), key=lambda r: r[6])          # next to the end
        sel = [r for r in stab if r[6] < 1.1e-3]
        eps = np.array([r[6] for r in sel]); dn = np.array([r[14] - m for r in sel])
        if len(sel) < 4:
            check(f"{name} stable ring tends to {m}", False, "too few D next to the end")
            continue
        p = float(la.polyfit(np.log(eps), np.log(np.abs(dn)), 1)[0])
        root = np.sqrt(np.sqrt(eps))
        V = np.stack([np.ones_like(eps), root, root * root * root], 1); lim = float(la.lstsq(V[:5], dn[:5], cov=False).x[0])
        check(f"{name} stable ring tends to {m}", abs(lim) < 2e-3 and (dn > 0).all(), f"limit of n - {m} as D -> D_end {lim:+.1e} (bar 2e-3), from above; "
              f"n - {m} = {dn[0]:+.4f} at D_end - {eps[0]:.1e}; power of D_end - D {p:.3f}")
        last = max((r for r in stab if any(abs(r[4] - D) < 1e-9 for D in sol.D)), key=lambda r: r[4], default=None)
        if last is None:
            last = max((r for r in mine if r[8] == "stable" and any(abs(r[4] - D) < 1e-9 for D in sol.D)), key=lambda r: r[4], default=None)
        check(f"{name} bar: within 0.05 at the last stored D", last is not None and abs(last[14] - m) < 0.05,
              "no stable ring at a stored D" if last is None else f"n - {m} = {last[14] - m:+.4f} at D {last[4]:.5f}")
        check(f"{name} bar: square root of the distance to the end", abs(p - 0.5) < 0.05, f"power {p:.3f}")
    if "out" in KW:
        write_csv(KW["out"], ["name", "solution", "pair", "whole", "D", "D_end", "D_end_minus_D", "ray", "kind", "x", "y", "turns", "trace", "det", "rotation"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ jets (Taylor polynomials in dx, dpi)
NJ = int(KW.get("nj", 8))
IJ = np.add.outer(np.arange(NJ + 1), np.arange(NJ + 1))
MASK = IJ <= NJ


def jmul(a, b):
    out = np.zeros(np.broadcast_shapes(a.shape, b.shape), np.result_type(a, b))
    for i in range(NJ + 1):
        for j in range(NJ + 1 - i):
            out[..., i:, j:] += a[..., i:i + 1, j:j + 1] * b[..., :NJ + 1 - i, :NJ + 1 - j]
    return out * MASK


def jdx(a):
    out = np.zeros_like(a); out[..., :-1, :] = a[..., 1:, :] * np.arange(1, NJ + 1)[:, None]; return out


def jdp(a):
    out = np.zeros_like(a); out[..., :, :-1] = a[..., :, 1:] * np.arange(1, NJ + 1); return out


def poisson(f, g):
    return jmul(jdx(f), jdp(g)) - jmul(jdp(f), jdx(g))


XFIT = 0.65


class Smooth:
    """a(theta, x) at M times as Chebyshev series in x^2 on [0, XFIT^2], of low degree, for the high derivatives of a jet"""

    def __init__(s, avals, deg=36):
        v = XFIT ** 2 * (1 - np.cos(np.pi * (np.arange(deg + 1) + 0.5) / (deg + 1))) / 2       # x^2
        u = 1 - 2 * v
        at = C.chebvander(u, NC - 1) @ (VINV @ avals)                                          # (deg+1, M)
        t = 2 * v / XFIT ** 2 - 1
        s.c = np.linalg.solve(C.chebvander(t, deg), at)

    def taylor(s, x0):
        """(M, NJ+1) Taylor coefficients of a at x0"""
        t0 = 2 * x0 ** 2 / XFIT ** 2 - 1
        dt = np.zeros(NJ + 1); dt[1] = 4 * x0 / XFIT ** 2; dt[2] = 2 / XFIT ** 2                 # t(x0 + dx) - t0
        ders = [C.chebval(t0, C.chebder(s.c, k) if k else s.c) / math.factorial(k) for k in range(NJ + 1)]
        out = 0; p = np.zeros(NJ + 1); p[0] = 1
        for k in range(NJ + 1):
            out = out + np.multiply.outer(ders[k], p); p = np.convolve(p, dt)[:NJ + 1]
        return out


class Ham:
    """H(theta, x, pi) = mu (x pi + sqrt(pi^2 + a^2 / x^2)) at M times, as jets about a point.  fam ham: a is the full background; any other fam: a is its
    mean of that kind, so the Hamiltonian is static"""

    def __init__(s, mu, G, fam="ham", M=64, keep=None):
        s.mu, s.M = mu, M
        if fam == "ham":
            a = theta_values(G, 2 * np.pi * np.arange(M) / M, keep)
        else:
            a = node_mean(G, fam)[:, None]
        s.sm = Smooth(a)

    def jets(s, x0, p0):
        """(M, NJ+1, NJ+1) jets of H at the M times"""
        a = s.sm.taylor(x0); M = a.shape[0]
        aj = np.zeros((M, NJ + 1, NJ + 1)); aj[:, :, 0] = a
        inv = np.zeros((NJ + 1, NJ + 1)); inv[:, 0] = [(-1) ** k * (k + 1) * x0 ** (-2 - k) for k in range(NJ + 1)]
        q = jmul(jmul(aj, aj), inv)
        pj = np.zeros((NJ + 1, NJ + 1)); pj[0, 0] = p0; pj[0, 1] = 1
        r = q + jmul(pj, pj)
        r0 = r[:, 0, 0].copy(); r = r / r0[:, None, None]; r[:, 0, 0] = 0
        root = np.zeros_like(r); power = np.zeros_like(r); power[:, 0, 0] = 1; binom = 1.0
        for k in range(NJ + 1):
            root += binom * power; power = jmul(power, r); binom *= (0.5 - k) / (k + 1)
        root *= np.sqrt(r0)[:, None, None]
        xj = np.zeros((NJ + 1, NJ + 1)); xj[0, 0] = x0; xj[1, 0] = 1
        return s.mu * (jmul(xj, pj) + root)

    def harmonics(s, x0, p0, kmax):
        """{k: jet} of the Fourier coefficients in theta, |k| <= kmax"""
        j = s.jets(x0, p0); n = j.shape[0]
        h = np.fft.fft(j, axis=0) / n
        if n == 1:
            return {0: h[0]}
        return {k: h[k % n] for k in range(-kmax, kmax + 1)}


def sbr(f, g, kmax):
    """bracket of two series of harmonics"""
    out = {}
    for i, a in f.items():
        for j, b in g.items():
            if abs(i + j) <= kmax:
                v = poisson(a, b)
                out[i + j] = out[i + j] + v if i + j in out else v
    return out


def sadd(out, f, c=1.0):
    for k, v in f.items():
        out[k] = out[k] + c * v if k in out else c * v


def averaged(H, order, kmax, sign=1.0):
    """[K_0 .. K_order]: the averaged Hamiltonian of the series {k: jet} H(theta), theta' = 1, order by order in 1 / frequency.  A canonical change
    exp(L_G), L F = {F, G}, with periodic G gives K = exp(L) H - sum_n L^n (dG/dtheta) / (n + 1)!; G_p is fixed by making each order independent of theta.
    sign = -1 (the control) turns every bracket around"""
    br = lambda f, g: {k: sign * v for k, v in sbr(f, g, kmax).items()}
    G = {}                                  # order p -> series
    K = []
    # LH[n][q]: order-q part of L^n H / n!;  LD[n][q]: order-q part of L^n (dG) (dG_p has order p)
    LH = {(0, 0): H}; LD = {}
    for q in range(order + 1):
        R = {}
        if q == 0:
            sadd(R, H)
        else:
            for n in range(1, q + 1):
                term = {}
                for p in range(1, q - n + 2):
                    if (n - 1, q - p) in LH and p in G:
                        sadd(term, br(LH[(n - 1, q - p)], G[p]))
                term = {k: v / n for k, v in term.items()}
                LH[(n, q)] = term
                sadd(R, term)
        for n in range(1, q + 1):                       # the dG terms of order q + 1 with n brackets
            term = {}
            for p in range(1, q + 1 - n + 1):
                if (n - 1, q + 1 - p) in LD and p in G:
                    sadd(term, br(LD[(n - 1, q + 1 - p)], G[p]))
            LD[(n, q + 1)] = term
            sadd(R, term, -1.0 / math.factorial(n + 1))
        K.append(R.get(0, np.zeros((NJ + 1, NJ + 1))).real)
        dG = {k: v for k, v in R.items() if k != 0}
        LD[(0, q + 1)] = dG
        G[q + 1] = {k: v / (1j * k) for k, v in dG.items()}
    return K


def jet_of(ham, x0, p0, order, kmax, sign=1.0, drop=None):
    H = ham.harmonics(x0, p0, kmax)
    if drop is not None:
        H = {k: v for k, v in H.items() if abs(k) != drop}
    if order == 0:
        return H[0].real, H
    return sum(averaged(H, order, kmax, sign)), H


def ring_of(ham, z0, order=0, kmax=12, sign=1.0, drop=None):
    """the critical point of the averaged Hamiltonian near z0 = (x, pi): dict(x, p, omega, K, H) with omega = sqrt(det Hess) (None when it is a saddle)"""
    z = np.array(z0, float)
    for _ in range(40):
        K, H = jet_of(ham, z[0], z[1], order, kmax, sign, drop)
        g = np.array([K[1, 0], K[0, 1]]); A = np.array([[2 * K[2, 0], K[1, 1]], [K[1, 1], 2 * K[0, 2]]])
        try:
            d = np.linalg.solve(A, g)
        except np.linalg.LinAlgError:
            return None
        lim = min(1.0, 0.02 / max(abs(d[0]), 1e-30), 0.1 / max(abs(d[1]), 1e-30))
        z = z - lim * d
        if not (0.03 < z[0] < 0.6 and -20 < z[1] < 0):
            return None
        if np.abs(d).max() < 1e-10:
            det = float(np.linalg.det(A))
            return dict(x=float(z[0]), p=float(z[1]), det=det, omega=math.sqrt(det) if det > 0 else None, A=A, K=K, H=H)
    return None


def center(ham, order=0, kmax=12, sign=1.0, drop=None, hint=None):
    """the elliptic critical point, from a scan along the line pi = -a / sqrt(1 - x^2) where x' = 0 when a does not move"""
    if hint is not None:
        r = ring_of(ham, hint, order, kmax, sign, drop)
        if r and r["omega"]:
            return r
    a0 = ham.sm
    x = np.linspace(0.06, 0.55, 50)
    am = np.array([a0.taylor(v)[:, 0].mean() for v in x])
    p = -am / np.sqrt(1 - x ** 2)
    # dK0/dx on that line: its sign changes at the critical points
    g = np.array([ham.jets(v, q).mean(0)[1, 0] for v, q in zip(x, p)])
    found = []
    for i in np.flatnonzero(np.diff(np.sign(g)) != 0):
        r = ring_of(ham, (x[i], p[i]), 0, kmax)
        if r and r["omega"]:
            found.append(r)
    if not found:
        return None
    r = min(found, key=lambda r: r["x"])
    if order == 0 and drop is None:
        return r
    return ring_of(ham, (r["x"], r["p"]), order, kmax, sign, drop)


def substitute(jet, T):
    """the jet in (q, p) of jet(dx, dpi) with (dx, dpi) = T (q, p)"""
    X = np.zeros((NJ + 1, NJ + 1), complex); X[1, 0] = T[0][0]; X[0, 1] = T[0][1]
    Y = np.zeros((NJ + 1, NJ + 1), complex); Y[1, 0] = T[1][0]; Y[0, 1] = T[1][1]
    one = np.zeros((NJ + 1, NJ + 1), complex); one[0, 0] = 1
    xp = [one]; yp = [one]
    for _ in range(NJ):
        xp.append(jmul(xp[-1], X)); yp.append(jmul(yp[-1], Y))
    out = np.zeros((NJ + 1, NJ + 1), complex)
    for i in range(NJ + 1):
        for j in range(NJ + 1 - i):
            if jet[i, j] != 0:
                out += jet[i, j] * jmul(xp[i], yp[j])
    return out


ZQ = ((1 / math.sqrt(2), 1 / math.sqrt(2)), (-1j / math.sqrt(2), 1j / math.sqrt(2)))     # (q, p) = ZQ (z, zbar)


def normal_form(A, K, H, m):
    """at the elliptic point with Hessian A: omega, kappa of K = omega I - kappa I^2 / 2 (I = |z|^2), and in the z coordinates the coefficients of the
    harmonic m that drive (z), and of harmonic 2 m that pump (z^2)"""
    w, V = np.linalg.eigh(A)
    assert w.min() > 0, "not a minimum"
    om = math.sqrt(w[0] * w[1])
    T = math.sqrt(om) * (V @ np.diag(w ** -0.5) @ V.T)                      # symplectic, T' A T = om
    S = substitute(substitute(K, T), ZQ)

    def br(f, g):
        return -1j * (jmul(jdx(f), jdp(g)) - jmul(jdp(f), jdx(g)))
    H3 = np.zeros_like(S)
    for j in range(4):
        H3[j, 3 - j] = S[j, 3 - j]
    G3 = np.zeros_like(S)
    for j in range(4):
        k = 3 - j
        G3[j, k] = -1j * H3[j, k] / (om * (k - j))
    H4 = S[2, 2] + 0.5 * br(H3, G3)[2, 2]
    kappa = float(-2 * H4.real)
    drive = pump = 0.0
    if m and m in H:
        drive = abs(substitute(substitute(H[m], T), ZQ)[1, 0])
    if m and 2 * m in H:
        pump = abs(substitute(substitute(H[2 * m], T), ZQ)[2, 0])
    return dict(omega=om, kappa=kappa, F=float(drive), pump=float(pump), T=T)


def shift(kappa, F, s=1.0):
    """omega - m at which the two extra periodic solutions of (omega - m) A - kappa A^3 = -s F appear"""
    return 3 * np.cbrt(kappa * (s * F) ** 2 / 4)


def static_hint(sol, D, fam="ham"):
    mu, G = sol.at(D)
    return center(Ham(mu, G, fam))


def static_end(sol, fam, m, Dnear):
    """D at which the static ring of the family has n = m (m >= 1), by secant: (D, ring)"""
    def n_of(D, hint=None):
        mu, G = sol.at(D, sol.stencil(Dnear)); r = center(Ham(mu, G, fam), hint=hint)
        return r
    D0, D1 = Dnear, Dnear + 0.02
    r0 = n_of(D0); r1 = n_of(D1)
    for _ in range(30):
        D2 = D1 - (r1["omega"] - m) * (D1 - D0) / (r1["omega"] - r0["omega"])
        D2 = min(max(D2, D1 - 0.08), D1 + 0.08)
        D0, r0 = D1, r1
        D1, r1 = D2, n_of(D2, (r1["x"], r1["p"]))
        if abs(D1 - D0) < 1e-10:
            return D1, r1
    raise RuntimeError(f"no D with n = {m} near {Dnear}")


# ------------------------------------------------------------------------------------------------ step 3
SVALUES = (1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001)


def walk_end(sol, name, m, u1, fam, verbose=True, keep=None):
    """D_end at each s of SVALUES, from the end u1 at s = 1 downwards, in sigma = s^(1/3): the merged ring moves like sigma for a further pair"""
    out = {}; path = [(1.0, np.array(u1, float))]
    E = End(sol, fam, keep=keep)
    targets = [s ** (1 / 3) for s in SVALUES[1:]]
    sigma = 1.0; step = 0.07
    while targets:
        nxt = max(sigma - step, targets[0])
        if len(path) >= 2:
            (sa, ua), (sb, ub) = path[-2], path[-1]
            guess = ub + (ub - ua) * (nxt - sb) / (sb - sa)
        else:
            guess = path[-1][1]
        r = E.solve(guess, nxt ** 3)
        if r is None or np.abs(r[0] - guess).max() > 0.08:
            step /= 2
            if step < 2e-3:
                print(f"  {name} {fam}: the end is lost below s = {sigma ** 3:.4g} (D {path[-1][1][2]:.5f})", flush=True)
                break
            continue
        sigma = nxt; path.append((sigma, r[0]))
        if verbose:
            print(f"  {name} {fam}: s {sigma ** 3:.5f} D_end {r[0][2]:.7f} x {r[0][0]:.5f} y {r[0][1]:.5f}", flush=True)
        if abs(sigma - targets[0]) < 1e-12:
            out[round(sigma ** 3, 6)] = (r[0], r[1], r[2]); targets.pop(0)
        step = min(step * 1.4, 0.07)
    return out, path


def cmd_ends():
    bg = KW["bg"]; rows = []; sols = {}; fams = KW.get("fam", "mean,inv2,ham").split(",")
    for name, k, pair, m, Dtrue in chosen():
        sol = sols.setdefault(k, Solution(k, bg))
        u, _, _ = true_end(sol, name, pair, Dtrue)
        for fam in fams:
            if MUT == "s0":                                            # the pulsing left out: must not give the true end
                D0, ring = static_end(sol, fam, m, Dtrue) if m else (static_fold(sol, fam, Dtrue)[0], None)
                check(f"{name} {fam} true end with s = 0", abs(D0 - Dtrue) < 2e-4, f"D_end(0) {D0:.6f} against {Dtrue}")
                continue
            keep = [h for h in range(NH) if h != m] if MUT == "harmonic" and m else None     # the control: harmonic m of a left out
            E = End(sol, fam, keep=keep)
            r = E.solve(u, 1.0)
            check(f"{name} {fam} true end at s = 1", r is not None and abs(r[0][2] - Dtrue) < 2e-4, f"D_end(1) {r[0][2] if r else float('nan'):.6f} against {Dtrue}")
            if r is None:
                continue
            got, _ = walk_end(sol, name, m, r[0], fam, keep=keep)
            got[1.0] = (r[0], r[1], r[2])
            if m:
                D0, ring = static_end(sol, fam, m, Dtrue + 0.15)
            else:
                D0, ring = static_fold(sol, fam, Dtrue)
            rows.append([name, fam, m, 0.0, D0, ring["x"], ring["x"] * ring["p"], "", ""])
            for s in sorted(got):
                uu, M, rot = got[s]
                rows.append([name, fam, m, s, uu[2], uu[0], uu[1], uu[2] - D0, rotation(M, rot)])
                print(f"  {name} {fam}: s {s:g} D_end {uu[2]:.7f} shift from s = 0 {uu[2] - D0:+.3e} rotation {rotation(M, rot):.4f}", flush=True)
            small = [(s, got[s][0][2] - D0) for s in (0.001, 0.003, 0.01) if s in got]
            if len(small) == 3:
                p = float(la.polyfit(np.log([a for a, _ in small]), np.log(np.abs([b for _, b in small])), 1)[0])
                print(f"  {name} {fam}: D_end(0) {D0:.7f}; power of s over 0.001 to 0.01: {p:.3f}", flush=True)
                # does the line reach the end of the averaged ring?  one step of the leading power from the two smallest s
                q = 2 / 3 if m else (1.0 if fam == "inv2" else 2.0)          # the rho^-2 mean of rho_s moves linearly in s
                d1, d3 = got[0.001][0][2], got[0.003][0][2]
                join = d1 - (d3 - d1) / (3 ** q - 1) + (1e-3 if MUT == "join" else 0.0)
                check(f"{name} {fam} the line reaches the averaged end", abs(join - D0) < 3e-4, f"s -> 0 gives {join:.6f}, the averaged ring {D0:.6f}")
                if m:
                    check(f"{name} {fam} bar: power of s within 0.05 of 2/3", abs(p - 2 / 3) < 0.05, f"{p:.3f}")
            else:
                check(f"{name} {fam} the line reaches small s", False, f"D_end only down to s = {min(got):g}")
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["name", "family", "whole", "s", "D_end", "x", "y", "D_end_minus_D_end_0", "rotation"], rows)
    finish()


def static_fold(sol, fam, Dnear):
    """D at which the elliptic and the hyperbolic critical points of the static Hamiltonian meet: (D, ring).  omega^2 goes like sqrt(D_fold - D)"""
    def ring(D, hint=None):
        mu, G = sol.at(D, sol.stencil(Dnear)); h = Ham(mu, G, fam)
        return h, center(h, hint=hint)

    def solve(D, z):
        """Newton on (x, pi, D): grad K = 0 and det Hess K = 0"""
        u = np.array([z[0], z[1], D])

        def G(u):
            mu, g = sol.at(u[2], sol.stencil(Dnear)); K = Ham(mu, g, fam).jets(u[0], u[1]).mean(0)
            return np.array([K[1, 0], K[0, 1], 4 * K[2, 0] * K[0, 2] - K[1, 1] ** 2])
        for _ in range(40):
            g = G(u); J = np.zeros((3, 3))
            for i, h in enumerate((1e-6, 1e-5, 1e-6)):
                e = np.zeros(3); e[i] = h; J[:, i] = (G(u + e) - G(u - e)) / (2 * h)
            d = np.linalg.solve(J, g)
            lim = min(1.0, 0.02 / max(abs(d[0]), 1e-30), 0.1 / max(abs(d[1]), 1e-30), 0.02 / max(abs(d[2]), 1e-30))
            u = u - lim * d
            if np.abs(d).max() < 1e-9:
                return u
        raise RuntimeError("no static fold")
    D = Dnear - 0.01
    h, r = ring(D)
    while r is None:
        D -= 0.02; h, r = ring(D)
    while True:
        h2, r2 = ring(D + 0.01, (r["x"], r["p"]))
        if r2 is None or r2["omega"] < 0.35 or D > Dnear + 0.05:
            break
        D, r = D + 0.01, r2
    u = solve(D, (r["x"], r["p"]))
    return u[2], dict(x=u[0], p=u[1])


# ------------------------------------------------------------------------------------------------ the resonant drive
def cmd_drive():
    bg = KW["bg"]; rows = []; sols = {}
    for name, k, pair, m, Dtrue in chosen():
        if not m:
            continue
        sol = sols.setdefault(k, Solution(k, bg))
        for fam in ("ham", "mean", "inv2"):
            def at(D, hint=None):
                mu, G = sol.at(D, sol.stencil(Dtrue + 0.08))
                full = Ham(mu, G, "ham"); base = full if fam == "ham" else Ham(mu, G, fam)
                r = center(base, hint=hint)
                H = full.harmonics(r["x"], r["p"], 2 * m + 2)
                nf = normal_form(r["A"], r["K"], H, m)
                return r, nf
            D0, _ = static_end(sol, fam, m, Dtrue + 0.15)
            r, nf = at(Dtrue)
            d_true = shift(nf["kappa"], nf["F"])
            # the predicted end: n_static(D) = m + delta(D)
            def g(D):
                r2, nf2 = at(D)
                return nf2["omega"] - m - shift(nf2["kappa"], nf2["F"]), r2, nf2
            Da, Db = D0, D0 - 0.03
            ga, gb = g(Da)[0], g(Db)[0]
            for _ in range(30):
                Dc = Db - gb * (Db - Da) / (gb - ga)
                Dc = min(max(Dc, Db - 0.08), Db + 0.08)
                Da, ga = Db, gb
                Db = Dc; gb, rp, nfp = g(Db)
                if abs(Db - Da) < 1e-8:
                    break
            miss = nf["omega"] - m
            rows.append([name, fam, m, Dtrue, nf["omega"], miss, nf["kappa"], nf["F"], nf["pump"], d_true, d_true / miss - 1,
                         np.cbrt(nf["F"] / (2 * nf["kappa"])), Db, shift(nfp["kappa"], nfp["F"]), Db - Dtrue, D0])
            print(f"  {name} {fam:4s}: at D {Dtrue}: n {nf['omega']:.4f} miss {miss:.4f} kappa {nf['kappa']:.4f} F {nf['F']:.5f} delta {d_true:.4f} "
                  f"({100 * (d_true / miss - 1):+.1f} %); predicted end D {Db:.5f} ({Db - Dtrue:+.5f}); D_end(0) {D0:.5f}", flush=True)
    if "out" in KW:
        write_csv(KW["out"], ["name", "family", "whole", "D_true", "n_static", "miss", "kappa", "F", "pump", "delta", "delta_over_miss_minus_1",
                              "merge_distance_action", "D_predicted", "delta_at_predicted", "D_predicted_minus_true", "D_end_0"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ step 4
def cmd_average():
    bg = KW["bg"]; rows = []; sols = {}; sign = -1.0 if MUT == "bracket" else 1.0; kmax = int(KW.get("kmax", 12))
    for name, k, pair, m, Dtrue in chosen():
        if not m:
            continue
        sol = sols.setdefault(k, Solution(k, bg)); mu, G = sol.at(Dtrue)
        ham = Ham(mu, G, "ham")
        r0 = center(ham, kmax=kmax)
        omega = [r0["omega"]]
        for order in range(1, int(KW.get("order", 3)) + 1):
            r = ring_of(ham, (r0["x"], r0["p"]), order, kmax, sign)
            omega.append(r["omega"] if r and r["omega"] else float("nan"))
            where = (r["x"], r["p"] * r["x"]) if r else (float("nan"),) * 2
            print(f"  {name}: order {order + 1}: n {omega[-1]:.4f} at x {where[0]:.5f} y {where[1]:.5f}", flush=True)
        for order, w in enumerate(omega):
            rows.append([name, m, Dtrue, "all", order + 1, w, w - m])
        print(f"  {name}: D {Dtrue} n by order " + " ".join(f"{w:.4f}" for w in omega) + f" (whole number {m})", flush=True)
        # the bracket term, harmonic by harmonic, at the order-one ring
        H = r0["H"]
        parts = {}
        for h in range(1, kmax + 1):
            if MUT == "harmonic" and h == 1:
                continue
            sub = {j: v for j, v in H.items() if abs(j) == h}
            parts[h] = sign * averaged_bracket(sub, kmax)
        total = sum(parts.values())
        # the same term by quadrature in theta: K = <{H - <H>, integral of (H - <H>)}> / 2
        J = ham.jets(r0["x"], r0["p"]); Jt = J - J.mean(0); n = J.shape[0]; freq = np.fft.fftfreq(n, 1 / n)
        f = np.fft.fft(Jt, axis=0); div = np.where(freq == 0, 1, 1j * freq); f[0] = 0; f[n // 2] = 0
        W = np.fft.ifft(f / div[:, None, None], axis=0).real
        Jt = np.fft.ifft(f, axis=0).real
        quad = 0.5 * poisson(Jt, W).mean(0)
        err = np.abs((total - quad)[:3, :3]).max() / np.abs(quad[:3, :3]).max()
        check(f"{name} the harmonics add up to the bracket", err < 2e-3, f"relative difference {err:.1e} (bar 2e-3)")
        for h, p in parts.items():
            K = r0["K"] + p
            z = ring_of_jet(K)
            rows.append([name, m, Dtrue, h, 2, z, z - r0["omega"]])
            if h <= 4:
                print(f"    harmonic {h}: bracket term alone moves n by {z - r0['omega']:+.4f}", flush=True)
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["name", "whole", "D", "harmonic", "order", "n", "difference"], rows)
    finish()


def averaged_bracket(sub, kmax):
    """K_1 of the harmonics in sub alone (no static part)"""
    H = dict(sub); H[0] = np.zeros((NJ + 1, NJ + 1), complex)
    return averaged(H, 1, max(kmax, max(abs(j) for j in H)))[1]


def ring_of_jet(K):
    """sqrt(det Hess) at the critical point of one jet, by Newton inside the jet"""
    d = np.zeros(2)
    for _ in range(30):
        px = np.array([d[0] ** i for i in range(NJ + 1)]); pp = np.array([d[1] ** i for i in range(NJ + 1)])
        ev = lambda j: float(px @ j @ pp)
        g = np.array([ev(jdx(K)), ev(jdp(K))]); A = np.array([[ev(jdx(jdx(K))), ev(jdx(jdp(K)))], [ev(jdx(jdp(K))), ev(jdp(jdp(K)))]])
        step = np.linalg.solve(A, g); d = d - step
        if np.abs(step).max() < 1e-12:
            det = np.linalg.det(A)
            return math.sqrt(det) if det > 0 else float("nan")
    return float("nan")


# ------------------------------------------------------------------------------------------------ the exact second order
def ring_rotation(sol, D, z0, sval, keep=None):
    mu, G = sol.at(D)
    if keep is not None:
        G = G.copy(); mask = np.zeros(NH, bool); mask[list(keep)] = True; G[:, ~mask] = 0
    q = closed_ray(Field(mu, G, "mean", sval, keep=None), z0, tol=1e-12)
    return q


def cmd_second():
    """(n(s) - n(0)) / s^2 of the ring next to the static one, with one harmonic of a at a time, at the true end"""
    bg = KW["bg"]; rows = []; sols = {}; s = float(KW.get("s", 0.02))
    for name, k, pair, m, Dtrue in chosen():
        if not m:
            continue
        sol = sols.setdefault(k, Solution(k, bg)); mu, G = sol.at(Dtrue)
        r = center(Ham(mu, G, "mean"))
        z0 = (r["x"], r["x"] * r["p"])
        q0 = ring_rotation(sol, Dtrue, z0, 0.0)
        if MUT == "family":                                           # the control: the Hessian of another average
            r = center(Ham(mu, G, "inv2"))
        check(f"{name} static rotation number", abs(q0["rot"] - r["omega"]) < 1e-6, f"map {q0['rot']:.8f}, from the Hessian {r['omega']:.8f}")
        total = 0.0
        for h in range(1, 9):
            vals = []
            for sv in (s, s / 2):
                q = ring_rotation(sol, Dtrue, z0, sv, keep=(0, h))
                vals.append((q["rot"] - q0["rot"]) / sv ** 2 if q else float("nan"))
            c = (4 * vals[1] - vals[0]) / 3
            total += c
            rows.append([name, m, Dtrue, h, c, vals[0], vals[1], q0["rot"]])
            print(f"  {name} harmonic {h}: n moves by {c:+.4f} s^2 ({vals[0]:+.4f} at s {s}, {vals[1]:+.4f} at {s / 2})", flush=True)
        print(f"  {name}: all harmonics {total:+.4f} s^2; n static {q0['rot']:.4f}", flush=True)
    if "out" in KW:
        write_csv(KW["out"], ["name", "whole", "D", "harmonic", "second_order_coefficient", "at_s", "at_half_s", "n_static"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ averaging in the frame that turns with the drive
def turning(ham, x0, p0, T, m):
    """{k: jet in (Q, P)} of the Hamiltonian in the frame z = w exp(-i m theta), z = (q + i p) / sqrt 2 the normal coordinates (dx, dpi) = T (q, p) of the
    static ring: H(theta, ring + T R(m theta) (Q, P)) - m (Q^2 + P^2) / 2"""
    J = ham.jets(x0, p0); M = J.shape[0]
    th = 2 * np.pi * np.arange(M) / M; c, sn = np.cos(m * th), np.sin(m * th)
    A = np.empty((M, 2, 2))                                             # (dx, dpi) = A (Q, P)
    A[:, 0, 0] = T[0, 0] * c - T[0, 1] * sn; A[:, 0, 1] = T[0, 0] * sn + T[0, 1] * c
    A[:, 1, 0] = T[1, 0] * c - T[1, 1] * sn; A[:, 1, 1] = T[1, 0] * sn + T[1, 1] * c
    X = np.zeros((M, NJ + 1, NJ + 1)); X[:, 1, 0] = A[:, 0, 0]; X[:, 0, 1] = A[:, 0, 1]
    Y = np.zeros((M, NJ + 1, NJ + 1)); Y[:, 1, 0] = A[:, 1, 0]; Y[:, 0, 1] = A[:, 1, 1]
    one = np.zeros((M, NJ + 1, NJ + 1)); one[:, 0, 0] = 1
    xp, yp = [one], [one]
    for _ in range(NJ):
        xp.append(jmul(xp[-1], X)); yp.append(jmul(yp[-1], Y))
    out = np.zeros((M, NJ + 1, NJ + 1))
    for i in range(NJ + 1):
        for j in range(NJ + 1 - i):
            out += J[:, i:i + 1, j:j + 1] * jmul(xp[i], yp[j])
    out[:, 2, 0] -= m / 2; out[:, 0, 2] -= m / 2
    return np.fft.fft(out, axis=0) / M


def pulsed(mu, G, sval):
    """the Hamiltonian <h> + sval (h - <h>) as a Ham of many times"""
    class H(Ham):
        def jets(s, x0, p0):
            j = Ham.jets(s, x0, p0); mean = j.mean(0)
            return mean + sval * (j - mean)
    return H(mu, G, "ham", M=128)


class Turning:
    """the averaged Hamiltonian in the turning frame at (D, s), to `order`"""

    def __init__(s, sol, st, m, sval, order, kmax=20, about=None):
        """about = (x, pi, T): expand about that fixed point (m = 0, whose static ring is gone above its end) instead of the static ring of each D"""
        s.sol, s.st, s.m, s.sval, s.order, s.kmax, s.about, s.hint, s.cache = sol, st, m, sval, order, kmax, about, None, {}

    def at(s, D):
        if D not in s.cache:
            mu, G = s.sol.at(D, s.st)
            if s.about is None:
                r = center(Ham(mu, G, "ham"), hint=s.hint)
                s.hint = (r["x"], r["p"])
                nf = normal_form(r["A"], r["K"], r["H"], 0)
                x0, p0, T = r["x"], r["p"], nf["T"]
            else:
                x0, p0, T = s.about
                r = nf = None
            h = turning(pulsed(mu, G, s.sval), x0, p0, T, s.m)
            series = {k: h[k % h.shape[0]] for k in range(-s.kmax, s.kmax + 1)}
            K = sum(averaged(series, s.order - 1, s.kmax)).real if s.order > 1 else series[0].real
            s.cache[D] = (K, r, nf)
        return s.cache[D]


def poly_eval(K, q, p):
    px = q ** np.arange(NJ + 1); pp = p ** np.arange(NJ + 1)
    return float(px @ K @ pp)


def turning_fold(tw, u0):
    """(Q, P, D) with grad K = 0 and det Hess K = 0 by Newton, or None"""
    u = np.array(u0, float)

    def G(q, p, D):
        K = tw.at(D)[0]; a, b = jdx(K), jdp(K)
        return np.array([poly_eval(a, q, p), poly_eval(b, q, p),
                         poly_eval(jdx(a), q, p) * poly_eval(jdp(b), q, p) - poly_eval(jdp(a), q, p) ** 2])
    for _ in range(25):
        g = G(*u); J = np.zeros((3, 3))
        for i, h in enumerate((1e-5, 1e-5, 2e-5)):
            e = np.zeros(3); e[i] = h
            J[:, i] = (G(*(u + e)) - g) / h
        d = np.linalg.solve(J, g)
        lim = min(1.0, 0.08 / max(abs(d[0]), abs(d[1]), 1e-30), 0.03 / max(abs(d[2]), 1e-30))
        u = u - lim * d
        if not (3.05 < u[2] < 4.2) or np.hypot(u[0], u[1]) > 1.0:
            return None
        if np.abs(d).max() < 1e-7:
            return u
    return None


def walk_fold(sol, st, m, about, order, u0, path, verbose):
    """the fold of the averaged Hamiltonian at each s of path (increasing), each from the ones before, in sigma = s^(1/3): {s: (Q, P, D)} as far as it goes"""
    out = {}; done = []
    todo = [v ** (1 / 3) for v in path]; step_min = 0.01
    sigma = todo[0]
    while todo:
        if len(done) >= 2:
            (sa, ua), (sb, ub) = done[-2], done[-1]; guess = ub + (ub - ua) * (sigma - sb) / (sb - sa)
        else:
            guess = done[-1][1] if done else np.array(u0, float)
        tw = Turning(sol, st, m, sigma ** 3, order, about=about)
        try:
            got = turning_fold(tw, guess)
        except np.linalg.LinAlgError:
            got = None
        if got is not None and done and np.abs(got - guess).max() > 0.08:
            got = None                                                       # another fold
        if got is None:
            if not done or sigma - done[-1][0] < step_min:
                break
            sigma = (sigma + done[-1][0]) / 2
            continue
        done.append((sigma, got))
        if abs(sigma - todo[0]) < 1e-12:
            out[round(sigma ** 3, 6)] = got; todo.pop(0)
            if verbose:
                print(f"    order {order} s {sigma ** 3:g}: D_end {got[2]:.6f}, |w| {np.hypot(got[0], got[1]) / math.sqrt(2):.4f}", flush=True)
        if todo:
            sigma = min(todo[0], sigma + 0.12)
    if todo:
        print(f"    order {order}: the fold is lost above s = {done[-1][0] ** 3 if done else 0:.3g}", flush=True)
    return out


def cmd_resonant():
    """for each pair and s: the end found on the full equations (--ends, family ham) against theory with nothing from the rings in it.  A further pair (m >= 1):
    the leading formula n - m = 3 (kappa s^2 F^2 / 4)^(1/3), and the fold of the Hamiltonian averaged in the turning frame, order by order, walked up in s.
    A last pair: the same series with m = 0, from the fold of the static ring"""
    bg = KW["bg"]; rows = []; sols = {}
    ends = {(r["name"], r["family"], float(r["s"])): r for r in read_csv(KW["ends"])}
    orders = [int(v) for v in KW.get("order", "2,3").split(",")]
    for name, k, pair, m, Dtrue in chosen():
        sol = sols.setdefault(k, Solution(k, bg))
        svals = [float(v) for v in KW.get("s", "0.001,0.003,0.01,0.03,0.1,0.3,1").split(",")]
        e0 = ends[(name, "ham", 0.0)]
        lead = {}
        for sval in svals:
            e = ends[(name, "ham", sval)]; De, xe, ye = float(e["D_end"]), float(e["x"]), float(e["y"])
            if not m:
                lead[sval] = dict(De=De, D_lead=float(e0["D_end"]))
                continue
            st = sol.stencil(De); mu, G = sol.at(De, st)
            r = center(Ham(mu, G, "ham"))
            H = Ham(mu, G, "ham").harmonics(r["x"], r["p"], 2 * m + 2)
            nf = normal_form(r["A"], r["K"], H, m)
            delta_exact = nf["omega"] - m; delta_lead = shift(nf["kappa"], nf["F"], sval)
            dq = np.linalg.solve(nf["T"], np.array([xe - r["x"], ye / xe - r["p"]]))
            dist = float(np.linalg.norm(dq) / math.sqrt(2)); dist_lead = float(np.cbrt(sval * nf["F"] / (2 * nf["kappa"])))
            c = substitute(substitute(H[m], nf["T"]), ZQ)[1, 0]
            w0 = -dist_lead * np.conj(c) / abs(c)
            slope_g = []
            for D in (De, De + 0.005):
                mu2, G2 = sol.at(D, st); r2 = center(Ham(mu2, G2, "ham"), hint=(r["x"], r["p"]))
                H2 = Ham(mu2, G2, "ham").harmonics(r2["x"], r2["p"], 2 * m + 2); nf2 = normal_form(r2["A"], r2["K"], H2, m)
                slope_g.append(nf2["omega"] - m - shift(nf2["kappa"], nf2["F"], sval))
            D_lead = De - slope_g[0] * 0.005 / (slope_g[1] - slope_g[0])
            lead[sval] = dict(De=De, D_lead=D_lead, delta_exact=delta_exact, delta_lead=delta_lead, dist=dist, dist_lead=dist_lead, w0=w0)
            print(f"  {name} s {sval:g}: D_end {De:.6f}, leading formula {D_lead:.6f}; n - m exact {delta_exact:.5f} leading {delta_lead:.5f} "
                  f"({100 * (delta_lead / delta_exact - 1):+.1f} %); merged ring at |w| {dist:.4f}, leading {dist_lead:.4f}", flush=True)
        st = sol.stencil(lead[svals[0]]["De"])
        if m:
            about = None; w0 = lead[svals[0]]["w0"]
            u0 = (math.sqrt(2) * w0.real, math.sqrt(2) * w0.imag, lead[svals[0]]["D_lead"])
        else:
            D0 = float(e0["D_end"]); x0 = float(e0["x"]); p0 = float(e0["y"]) / x0
            st = sol.stencil(D0)
            mu, G = sol.at(D0 - 0.01, st); r = center(Ham(mu, G, "ham"))
            about = (x0, p0, normal_form(r["A"], r["K"], r["H"], 0)["T"])
            u0 = (0.0, 0.0, D0)
        for order in orders:
            got = walk_fold(sol, st, m, about, order, u0, svals, True)
            for sval in svals:
                L = lead[sval]; g = got.get(round(sval, 6))
                rows.append([name, m, sval, L["De"], L.get("delta_exact", ""), L.get("delta_lead", ""), L.get("dist", ""), L.get("dist_lead", ""), L["D_lead"], order,
                             "" if g is None else float(g[2]), "" if g is None else float(g[2]) - L["De"]])
                if g is not None:
                    print(f"  {name} order {order} s {sval:g}: D_end {g[2]:.6f}, minus the full equations {g[2] - L['De']:+.2e}", flush=True)
    if "out" in KW:
        write_csv(KW["out"], ["name", "whole", "s", "D_end", "n_minus_m", "n_minus_m_leading", "merge_distance", "merge_distance_leading", "D_end_leading",
                              "order", "D_end_turning", "D_end_turning_minus_exact"], rows)
    finish()


def cmd_derive():
    """sympy: the second-order term of the averaging for a general Hamiltonian h + sum_k (a_k cos k theta + b_k sin k theta) with one degree of freedom, from the
    Lie series itself, against the planted pair's exact rotation number; and the fold of the driven oscillator behind the leading formula of the resonance.
    Controls: --mutate=generator (wrong sign of G1), bracket (wrong sign of the bracket), fold (2 in place of 3 in the leading formula)"""
    import sympy as sp
    q, p, th, eps = sp.symbols("q p theta epsilon", real=True)
    br = lambda f, g: sp.diff(f, q) * sp.diff(g, p) - sp.diff(f, p) * sp.diff(g, q)
    sign = -1 if MUT == "bracket" else 1
    h = sp.Function("h")(q, p)
    ks = (1, 2, 3)
    a = {k: sp.Function(f"a{k}")(q, p) for k in ks}; b = {k: sp.Function(f"b{k}")(q, p) for k in ks}
    pulse = sum(a[k] * sp.cos(k * th) + b[k] * sp.sin(k * th) for k in ks)
    mean = lambda e: sp.integrate(sp.expand(e), (th, 0, 2 * sp.pi)) / (2 * sp.pi)
    # order 1: K1 = H - dG1/dtheta must not depend on theta
    G1 = sum((a[k] * sp.sin(k * th) - b[k] * sp.cos(k * th)) / k for k in ks) * (-1 if MUT == "generator" else 1)
    K1 = sp.simplify(h + pulse - sp.diff(G1, th))
    check("order 1 of the averaged Hamiltonian is the mean h", sp.simplify(K1 - h) == 0, "h + pulse - dG1/dtheta = h")
    # order 2: exp(L) H - sum L^n (dG/dtheta) / (n + 1)!, L F = {F, G}; the G2 term averages to nothing
    K2 = mean(sign * br(h + pulse, G1) - sign * br(sp.diff(G1, th), G1) / 2)
    want = -sum(br(a[k], b[k]) / (2 * k) for k in ks)
    check("order 2 is -sum {a_k, b_k} / (2 k)", sp.simplify(sp.expand((K2 - want).doit())) == 0, "harmonics 1 to 3, general a_k, b_k, h")
    # the planted pair: om (q^2 + p^2) / 2 + eps ((q^2 - p^2) cos theta - 2 q p sin theta) / 2, exact rotation number 1/2 + sign(om - 1/2) sqrt(...)
    om, e = sp.symbols("omega e", positive=True)
    A, B = eps * (q ** 2 - p ** 2) / 2, -eps * q * p
    K = om * (q ** 2 + p ** 2) / 2 - sign * br(A, B) / 2
    freq = sp.simplify(sp.diff(K, q, 2))
    exact = sp.Rational(1, 2) - sp.sqrt((sp.Rational(1, 2) - om) ** 2 - e)                 # om < 1/2, e = eps^2
    slope = sp.diff(exact, e).subs(e, 0)                                  # = 1 / (2 sqrt((1/2 - om)^2))
    slope0 = sp.nsimplify(slope.subs(om, 0))
    got = sp.simplify((freq - om) / eps ** 2)
    check("order 2 on the planted pair gives the exact eps^2 term at low frequency", sp.simplify(got - slope0) == 0, f"series {got}, exact {slope0}")
    # the fold: K(u) = d u^2 - kappa u^4 / 2 + 2 s F u on the axis of the drive; dK/du = 0 and d2K/du2 = 0
    d, kappa, F, sv = sp.symbols("delta kappa F s", positive=True)
    u = sp.symbols("u", real=True)
    Ku = d * u ** 2 - kappa * u ** 4 / 2 + 2 * sv * F * u
    u0 = -sp.cbrt(sv * F / (2 * kappa))
    d0 = (2 if MUT == "fold" else 3) * sp.cbrt(kappa * sv ** 2 * F ** 2 / 4)
    sub = lambda f: sp.powsimp(sp.expand_power_base(f.subs({d: d0, u: u0}), force=True), force=True)
    check("the two periodic orbits meet at delta = 3 (kappa s^2 F^2 / 4)^(1/3), |w| = (s F / 2 kappa)^(1/3)",
          sp.simplify(sub(sp.diff(Ku, u))) == 0 and sp.simplify(sub(sp.diff(Ku, u, 2))) == 0, "both derivatives vanish there")
    finish()


def cmd_predict():
    """the pairs of light rings of a solution from its averaged ring alone, with no ring of the pulsing background used: predict --k=4 --D=3.9,4.2
    At the fold of solution k's last pair also the s^2 term of its end, at s = 0.05, by each order of --orders=2,3,5,6.
    At each D: n of the averaged ring (family ham); for each whole m < n the drive F of harmonic m and the end n - m = delta = 3 (kappa F^2 / 4)^(1/3); the pair
    m exists where n - m > delta.  The last pair (m = 0): the fold of the static ring, and that fold moved by second-order averaging in the turning frame"""
    k = int(KW["k"]); sol = Solution(k, KW["bg"]); rows = []; hint = None; prof = []
    for D in [float(v) for v in KW["D"].split(",")]:
        mu, G = sol.at(D); r = center(Ham(mu, G, "ham"), hint=hint)
        if not r:
            print(f"  D {D:g}: no static ring"); rows.append([k, D, "static", "", "", "", "", "", ""]); continue
        hint = (r["x"], r["p"]); n = r["omega"]
        H = Ham(mu, G, "ham").harmonics(r["x"], r["p"], 2 * int(n) + 2)
        pairs = 1
        print(f"  D {D:g}: n {n:.4f} at x {r['x']:.4f}", flush=True)
        for m in range(1, int(n) + 1):
            nf = normal_form(r["A"], r["K"], H, m); d = shift(nf["kappa"], nf["F"])
            have = bool(n - m > d); pairs += have
            rows.append([k, D, m, n, nf["kappa"], nf["F"], float(d), float(n - m), int(have)])
            print(f"    m {m}: n - m {n - m:.4f}, delta {d:.4f} (kappa {nf['kappa']:.3f}, F {nf['F']:.4f}): pair {'yes' if have else 'no'}", flush=True)
        print(f"    pairs predicted: {pairs} (the last one included)")
        prof.append((D, pairs))
    Dg = float(KW["D"].split(",")[0])
    D0, r0 = static_fold(sol, "ham", Dg)
    print(f"  last pair, static fold: D {D0:.5f} at x {r0['x']:.4f}", flush=True)
    st = sol.stencil(D0)
    mu, G = sol.at(D0 - 0.01, st); r = center(Ham(mu, G, "ham"))
    about = (r0["x"], r0["p"], normal_form(r["A"], r["K"], r["H"], 0)["T"])
    got = walk_fold(sol, st, 0, about, 2, (0.0, 0.0, D0), [0.01, 0.1, 0.3, 1.0], False)
    D2 = float(got[1.0][2]) if 1.0 in got else float("nan")
    print(f"  last pair, second-order averaging: D {D2:.5f}")
    rows.append([k, D0, 0, "", "", "", "", "", "static"]); rows.append([k, D2, 0, "", "", "", "", "", "second order"])
    for order in [int(v) for v in KW.get("orders", "2,3,5,6").split(",")]:
        got = walk_fold(sol, st, 0, about, order, (0.0, 0.0, D0), [0.05], False)
        c = (float(got[0.05][2]) - D0) / 0.05 ** 2 if 0.05 in got else float("nan")
        print(f"  last pair, order {order}: (D_end(0.05) - D_end(0)) / 0.05^2 = {c:+.4f}", flush=True)
        rows.append([k, D0, 0, "", "", "", "", "", "s^2 term", order, c])
    if "out" in KW:
        write_csv(KW["out"], ["solution", "D", "whole", "n", "kappa", "F", "delta", "n_minus_m", "pair", "order", "s2_coefficient"],
                  [r + [""] * (11 - len(r)) for r in rows])
    finish()


def cmd_blind():
    """step 6, after the prediction: the last pair of solution --k=4 on the full equations.  Its fold (trace 2) is walked from the fold of the averaged
    background up to full pulsing; both rings are then followed down in D from that fold to --D=3.9; light_rays_higher.py's own integrator and Newton scan
    must close the same unstable ray there.  --mutate=period (the half echo times 1.1) must fail"""
    import light_rays_higher as HI
    k = int(KW.get("k", 4)); Dt = float(KW.get("D", "3.9")); sol = Solution(k, KW["bg"]); rows = []
    period = 2 * np.pi * (1.1 if MUT == "period" else 1.0)
    D0, ring = static_fold(sol, "ham", Dt)
    u = np.array([ring["x"], ring["x"] * ring["p"], D0])
    rows.append(["fold", "", 0.0, D0, u[0], u[1], "", 2.0, ""])
    if MUT == "guess":                                                # the control: the walk starts away from the fold
        u = u + np.array([0.2, 0.0, 0.0])
    E = End(sol, "ham", period=period)
    path = [(0.0, u)]; sval = 0.0; step = 0.05
    while sval < 1.0:
        nxt = min(1.0, sval + step)
        if len(path) > 1:
            (sa, ua), (sb, ub) = path[-2], path[-1]
            guess = ub + (ub - ua) * (nxt - sb) / (sb - sa)
        else:
            guess = path[-1][1]
        r = E.solve(guess, nxt)
        if r is None or np.abs(r[0] - guess).max() > 0.08:
            step /= 2
            if step < 2e-3:
                break
            continue
        sval = nxt; path.append((sval, r[0])); step = min(step * 1.5, 0.15)
        rows.append(["fold", "", sval, r[0][2], r[0][0], r[0][1], "", 2.0, ""])
        print(f"  s {sval:.4f}: D_end {r[0][2]:.6f} x {r[0][0]:.5f} y {r[0][1]:.5f}", flush=True)
    check(f"solution {k} the fold reaches full pulsing", sval == 1.0, f"s {sval:.4f}, D {path[-1][1][2]:.6f}")
    if sval < 1.0:
        finish()
    fold = path[-1][1][:2]; Df = float(path[-1][1][2])

    def ring_at(D, z):
        mu, G = sol.at(D)
        return closed_ray(Field(mu, G, period=period), z, tol=1e-11)
    # just below the fold the two rings lie on opposite sides of it: find one, mirror it for the other
    if MUT == "rings":                                                # the control: the fold taken 0.01 too high
        Df += 0.01
    near = Df - 0.0005; first = None
    for off in ((0.002, -0.025), (-0.002, 0.025), (0.001, -0.012), (-0.001, 0.012)):
        first = ring_at(near, fold + np.array(off))
        if first and np.abs(np.array([first["x"], first["y"]]) - fold).max() > 1e-3:
            break
    if not first:
        check(f"solution {k} both rings followed down to D {Dt:g}", False, "no ring just below the fold")
        finish()
    a = np.array([first["x"], first["y"]])
    ends = {}
    for start in (a, 2 * fold - a):
        hist = [(0.0, fold)]; D = near; step = 0.0005; guess = start; q = None; last = None
        while True:
            t = math.sqrt(Df - D)
            if len(hist) > 2:
                (ta, za), (tb, zb) = hist[-2], hist[-1]
                guess = zb + (zb - za) * (t - tb) / (tb - ta)
            q = ring_at(D, guess)
            z = None if q is None else np.array([q["x"], q["y"]])
            if z is None or np.abs(z - guess).max() > 0.02 or np.abs(z - hist[-1][1]).max() < 1e-5:
                step /= 2
                if step < 2e-5 or len(hist) < 2:
                    break
                D = Df - hist[-1][0] ** 2 - step
                continue
            hist.append((t, z)); last = q
            side = "unstable" if q["tr"] > 2 else "stable" if q["tr"] > -2 else "period doubled"
            rows.append(["ring", side, 1.0, D, q["x"], q["y"], q["turns"], q["tr"], q["rot"]])
            if D <= Dt + 1e-12:
                ends["plus" if q["tr"] > 0 else "minus"] = q
                break
            step = min(step * 1.3, 0.003)
            D = max(D - step, Dt)
        if last:
            print(f"  D {Df - hist[-1][0] ** 2:.6f}: x {last['x']:.6f} y {last['y']:.6f} turns {last['turns']:.4f} trace {last['tr']:+.4f}", flush=True)
    check(f"solution {k} both rings followed down to D {Dt:g}", len(ends) == 2, f"{len(ends)} of 2")
    if len(ends) == 2:
        L = HI.load_rays(); b = HI.rt_state_class(L)(os.path.join(KW["bg"], f"s{k}_{Dt:g}_nq128.npz"))
        q = ends["plus"]
        aq = float(b.eval(0.0, np.array([q["x"]]))[0][0]); sq = q["y"] / math.hypot(aq, q["y"])                 # its starts are (x, s), y = a s / sqrt(1 - s^2)
        zz, Phi, ang, nr, _ = L.closed_rays(b, np.linspace(q["x"] - 0.01, q["x"] + 0.01, 5), np.linspace(sq - 0.03, sq + 0.03, 5), 200, (b.XLO, 1.0))
        hit = [(abs(zz[0, j] - q["x"]) + abs(zz[1, j] - q["y"]), float(Phi[0, 0, j] + Phi[1, 1, j])) for j in np.flatnonzero(nr < 1e-9)]
        d, tr = min(hit) if hit else (float("inf"), float("nan"))
        check(f"solution {k} light_rays_higher.py closes the same ray", d < 1e-6 and abs(tr - q["tr"]) < 1e-3 * abs(q["tr"]),
              f"distance {d:.1e}, trace {tr:+.4f} against {q['tr']:+.4f}")
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["kind", "side", "s", "D", "x", "y", "turns", "trace", "rotation"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ the next orders of the driven oscillator
def resonant_form(J, ring, m, sval, W, divisor="omega", sign=1.0):
    """{(a, b): c} of K in the frame that turns with harmonic m, from the jets J (times, dx, dpi) of the rays' Hamiltonian at its static ring: the resonant normal
    form to weight W, where |w| has weight 1, s weight 3 and n - m weight 2.  Weight 4 is (n - m)|w|^2 - kappa |w|^4 / 2 + s F (w + conj w); 5 adds the drive of
    harmonic 2 m on w^2; 6 adds the change of kappa and of the drive with the amplitude and the drive of harmonic 3 m on w^3.
    divisor: the frequency in the denominators, the static ring's ("omega") or the whole number ("m", with (n - m)|w|^2 as a term of weight 4)"""
    M = J.shape[0]; T = ring["T"]; om = ring["omega"]
    Z = np.array([[T[0, 0], T[0, 1]], [T[1, 0], T[1, 1]]]) @ np.array(ZQ)                       # (dx, dpi) = Z (z, conj z)
    X = np.zeros((NJ + 1, NJ + 1), complex); X[1, 0] = Z[0, 0]; X[0, 1] = Z[0, 1]
    Y = np.zeros((NJ + 1, NJ + 1), complex); Y[1, 0] = Z[1, 0]; Y[0, 1] = Z[1, 1]
    one = np.zeros((NJ + 1, NJ + 1), complex); one[0, 0] = 1
    xp, yp = [one], [one]
    for _ in range(NJ):
        xp.append(jmul(xp[-1], X)); yp.append(jmul(yp[-1], Y))
    S = np.zeros((M, NJ + 1, NJ + 1), complex)
    for i in range(NJ + 1):
        for j in range(NJ + 1 - i):
            S += J[:, i:i + 1, j:j + 1] * jmul(xp[i], yp[j])
    a_, b_ = np.meshgrid(np.arange(NJ + 1), np.arange(NJ + 1), indexing="ij")
    deg = a_ + b_
    mean = S.mean(0); pulse = sval * (S - mean)
    k = np.fft.fftfreq(M, 1.0 / M)
    d_theta = lambda v: np.fft.ifft(1j * k[:, None, None] * np.fft.fft(v, axis=0), axis=0)
    base = om if divisor == "omega" else float(m)

    H = {}
    def add(D, w, v):
        if w <= W:
            D[w] = D[w] + v if w in D else v
    quad = np.zeros_like(mean); quad[1, 1] = base
    add(H, 2, np.broadcast_to(quad, S.shape).copy())
    if divisor == "m":
        rest = np.zeros_like(mean); rest[1, 1] = om - m
        add(H, 4, np.broadcast_to(rest, S.shape).copy())
    for d in range(3, NJ + 1):
        add(H, d, np.broadcast_to(np.where(deg == d, mean, 0), S.shape).copy())
    for d in range(1, NJ + 1):
        add(H, 3 + d, np.where(deg == d, pulse, 0))

    def br(f, g):
        return -1j * sign * (jmul(jdx(f), jdp(g)) - jmul(jdp(f), jdx(g)))

    def lie(G, w_max):
        """exp(L) H - sum_n L^n (dG/dtheta) / (n + 1)!, L F = {F, G}, weight by weight up to w_max"""
        total = {}
        term = {w: v for w, v in H.items() if w <= w_max}
        n = 0
        while term:
            for w, v in term.items():
                total[w] = total[w] + v if w in total else v
            n += 1
            new = {}
            for w1, f in term.items():
                for p, g in G.items():
                    w = w1 + p - 2
                    if w <= w_max:
                        new[w] = new[w] + br(f, g) / n if w in new else br(f, g) / n
            term = new
        term = {p: d_theta(g) for p, g in G.items() if p <= w_max}
        n = 0
        while term:
            for w, v in term.items():
                total[w] = total[w] - v / math.factorial(n + 1) if w in total else -v / math.factorial(n + 1)
            n += 1
            new = {}
            for w1, f in term.items():
                for p, g in G.items():
                    w = w1 + p - 2
                    if w <= w_max:
                        new[w] = new[w] + br(f, g) if w in new else br(f, g)
            term = new
        return total

    G, K = {}, {}
    res = (np.rint(k)[:, None, None] == m * (a_ - b_)[None, :, :])
    div = base * (a_ - b_)[None, :, :] - k[:, None, None]
    for w in range(3, W + 1):
        R = lie(G, w).get(w)
        if R is None:
            continue
        F = np.fft.fft(R, axis=0) / M
        for t in np.argwhere(res & (np.abs(F) > 0) & (deg <= w)[None, :, :]):
            key = (int(t[1]), int(t[2])); K[key] = K.get(key, 0) + F[tuple(t)]
        g = np.where(res | (np.abs(div) < 1e-9), 0, 1j * F / np.where(np.abs(div) < 1e-9, 1, div))
        G[w] = np.fft.ifft(g, axis=0) * M
    K[(1, 1)] = K.get((1, 1), 0) + (base - m)
    if MUT == "pump":                                            # the control: the drive of harmonic 2 m left out
        K = {(a, b): c for (a, b), c in K.items() if abs(a - b) != 2}
    return K


def poly_derivs(K, q, p):
    """gradient and Hessian in (Q, P), w = (Q + i P) / sqrt 2, of K = sum c w^a conj w^b"""
    w = (q + 1j * p) / math.sqrt(2); v = w.conjugate()
    fw = fv = fww = fvv = fwv = 0j
    for (a, b), c in K.items():
        if a:
            fw += c * a * w ** (a - 1) * v ** b
        if b:
            fv += c * b * w ** a * v ** (b - 1)
        if a > 1:
            fww += c * a * (a - 1) * w ** (a - 2) * v ** b
        if b > 1:
            fvv += c * b * (b - 1) * w ** a * v ** (b - 2)
        if a and b:
            fwv += c * a * b * w ** (a - 1) * v ** (b - 1)
    r = 1 / math.sqrt(2)
    gq = r * (fw + fv); gp = 1j * r * (fw - fv)
    hqq = (fww + 2 * fwv + fvv) / 2; hpp = -(fww - 2 * fwv + fvv) / 2; hqp = 1j * (fww - fvv) / 2
    return np.array([gq.real, gp.real]), np.array([[hqq.real, hqp.real], [hqp.real, hpp.real]])


class Forms:
    """the static ring and the jets of the Hamiltonian at each D, kept"""

    def __init__(s, sol, st, hint):
        s.sol, s.st, s.hint, s.cache = sol, st, hint, {}

    def at(s, D):
        if D not in s.cache:
            mu, G = s.sol.at(D, s.st)
            h = Ham(mu, G, "ham", M=128)
            r = center(Ham(mu, G, "ham"), hint=s.hint)
            nf = normal_form(r["A"], r["K"], r["H"], 0)
            s.cache[D] = (h.jets(r["x"], r["p"]), dict(omega=nf["omega"], T=nf["T"]), r)
        return s.cache[D]

    def fold(s, m, sval, W, u0, divisor="omega", sign=1.0):
        """(Q, P, D) where grad K = 0 and det Hess K = 0, by Newton, or None"""
        u = np.array(u0, float)

        def eq(q, p, D):
            J, ring, _ = s.at(D)
            g, h = poly_derivs(resonant_form(J, ring, m, sval, W, divisor, sign), q, p)
            return np.array([g[0], g[1], h[0, 0] * h[1, 1] - h[0, 1] ** 2])
        for _ in range(30):
            g = eq(*u); Jm = np.zeros((3, 3))
            for i, h in enumerate((1e-6, 1e-6, 1e-6)):
                e = np.zeros(3); e[i] = h
                Jm[:, i] = (eq(*(u + e)) - g) / h
            try:
                d = np.linalg.solve(Jm, g)
            except np.linalg.LinAlgError:
                return None
            lim = min(1.0, 0.05 / max(abs(d[0]), abs(d[1]), 1e-30), 0.02 / max(abs(d[2]), 1e-30))
            u = u - lim * d
            if not (3.05 < u[2] < 4.2) or np.hypot(u[0], u[1]) > 1.2:
                return None
            if np.abs(d).max() < 3e-8:
                return u
        return None


def cmd_normal():
    """each further pair's end from the resonant normal form, weight by weight (--W=4,5,6,7,8), against the end on the full equations (--ends) at each s.  At
    small s every weight above 4 must come much nearer than weight 4, and weight 8 must land on the full equations.  --divisor=m takes the whole number in the denominators;
    --mutate=pump leaves out the drive of harmonic 2 m, which must fail both"""
    bg = KW["bg"]; rows = []; sols = {}; divisor = KW.get("divisor", "omega"); sign = 1.0
    ends = {(r["name"], r["family"], float(r["s"])): r for r in read_csv(KW["ends"])}
    Ws = [int(v) for v in KW.get("W", "4,5,6,7,8").split(",")]
    svals = [float(v) for v in KW.get("s", "0.001,0.003,0.01,0.03,0.1,0.3,1").split(",")]
    for name, k, pair, m, Dtrue in chosen():
        if not m:
            continue
        sol = sols.setdefault(k, Solution(k, bg)); miss = {}; prev = {}
        for sval in svals:
            e = ends[(name, "ham", sval)]; De = float(e["D_end"]); st = sol.stencil(De)
            mu, G = sol.at(De, st); r = center(Ham(mu, G, "ham"))
            H = Ham(mu, G, "ham").harmonics(r["x"], r["p"], 2 * m + 2)
            nf = normal_form(r["A"], r["K"], H, m)
            c = substitute(substitute(H[m], nf["T"]), ZQ)[1, 0]
            w0 = -float(np.cbrt(sval * nf["F"] / (2 * nf["kappa"]))) * np.conj(c) / abs(c)
            F = Forms(sol, st, (r["x"], r["p"]))
            guess = (math.sqrt(2) * w0.real, math.sqrt(2) * w0.imag, De)
            for W in Ws:
                u = F.fold(m, sval, W, prev[W][1], divisor, sign) if W in prev else None
                if u is None:
                    u = F.fold(m, sval, W, guess, divisor, sign)
                if u is None and W in prev:                                  # step up in s from the last fold found
                    sa, ua = prev[W]; step = (sval - sa) / 2
                    while step > 0.005 * sval and sa < sval - 1e-12:
                        got = F.fold(m, min(sval, sa + step), W, ua, divisor, sign)
                        if got is None or np.abs(got - ua).max() > 0.08:
                            step /= 2
                            continue
                        sa, ua = min(sval, sa + step), got; step *= 1.3
                    if sa > sval - 1e-12:
                        u = ua
                    else:
                        print(f"  {name} weight {W}: the fold is lost above s = {sa:.3f} (D {ua[2]:.5f}, |w| {np.hypot(ua[0], ua[1]) / math.sqrt(2):.4f})", flush=True)
                if u is None:
                    print(f"  {name} s {sval:g} weight {W}: no fold", flush=True)
                    rows.append([name, m, sval, W, divisor, "", "", ""])
                    continue
                prev[W] = (sval, u)
                miss[(sval, W)] = float(u[2]) - De
                rows.append([name, m, sval, W, divisor, float(u[2]), float(u[2]) - De, float(np.hypot(u[0], u[1]) / math.sqrt(2))])
                print(f"  {name} s {sval:g} weight {W}: D_end {u[2]:.7f}, minus the full equations {u[2] - De:+.3e}, |w| {np.hypot(u[0], u[1]) / math.sqrt(2):.4f}", flush=True)
        for sv, bar in ((0.001, 1e-6), (0.01, 1e-5)):
            if sv in svals and max(Ws) >= 8:
                got = abs(miss.get((sv, max(Ws)), float("inf")))
                check(f"{name} s {sv:g}: the highest weight lands on the full equations", got < bar, f"{got:.1e} in D (bar {bar:g})")
        if 0.001 in svals and 4 in Ws:
            worst = max((abs(miss.get((0.001, W), float("inf"))) for W in Ws if W > 4), default=0.0)
            check(f"{name} s 0.001: every higher weight beats weight 4 fivefold", worst < abs(miss.get((0.001, 4), 0.0)) / 5,
                  f"worst {worst:.1e} against {abs(miss.get((0.001, 4), float('nan'))):.1e}")
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["name", "whole", "s", "weight", "divisor", "D_end", "D_end_minus_exact", "merge_distance"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ the extra pairs just above D = 3
# (solution, the D of the state from which the end is sought, the first guess of the end, which end)
LOW_ENDS = ((1, 3.028, 3.032, "upper"), (2, 3.02, 3.042, "upper"), (3, 3.0145, 3.0185, "upper"), (3, 3.0065, 3.006, "lower"))


def follow_ring(sol, D):
    """the ring of the averaged background at D, followed to full pulsing: (state at the last s reached, that s).  s < 1: the ring is gone there"""
    mu, G = sol.at(D)
    st = center(Ham(mu, G, "mean"))
    z = np.array([st["x"], st["x"] * st["p"]]); s = 0.0; step = 0.05
    last = ring_rotation(sol, D, z, 0.0); path = [(0.0, z, last["rot"])]
    while s < 1 - 1e-12 and step > 1e-4:
        t = min(1.0, s + step)
        guess = z if len(path) < 2 else z + (z - path[-2][1]) * (t - s) / (s - path[-2][0])
        q = ring_rotation(sol, D, guess, t)
        if q and np.hypot(q["x"] - guess[0], q["y"] - guess[1]) < 0.03 and abs(q["rot"] - path[-1][2]) < 0.15:
            s = t; z = np.array([q["x"], q["y"]]); path.append((s, z, q["rot"])); step = min(0.1, step * 1.5); last = q
        else:
            step /= 2
    return last, s


def cmd_low():
    """the extra pair of each of solutions 1 to 3 just above D = 3 (its whole number is the solution's number).  At every state: n of the averaged ring and
    delta of the drive, and the rotation number of that ring followed to full pulsing.  The ends on the full equations (trace 2), and where the leading
    formula puts them"""
    bg = KW["bg"]; rows = []; ends = []
    sols = {k: Solution(k, bg) for k in (1, 2, 3)}

    def averaged(k, D):
        mu, G = sols[k].at(D); h = Ham(mu, G, "ham"); r = center(h)
        nf = normal_form(r["A"], r["K"], h.harmonics(r["x"], r["p"], 2 * k + 2), k)
        return nf["omega"], shift(nf["kappa"], nf["F"]), nf, center(Ham(mu, G, "inv2"))["omega"]

    for k, sol in sols.items():
        for D in (float(v) for v in sol.D if v < 3.05 + 1e-9):
            n, d, nf, n2 = averaged(k, D)
            q, s = follow_ring(sol, D)
            rows.append([k, D, n, n2, nf["kappa"], nf["F"], d, n - k - d, s, q["rot"], q["tr"] if s == 1 else ""])
            print(f"  solution {k} D {D:.9g}: n {n:.4f} (rho^-2 {n2:.4f}), delta {d:.4f}; full rotation " +
                  (f"{q['rot']:.4f}" if s == 1 else f"-: the ring is gone at s = {s:.3f}, rotation {q['rot']:.3f}"), flush=True)
    for k, D0, guess, which in LOW_ENDS:
        sol = sols[k]
        q, s = follow_ring(sol, D0)
        assert s == 1, (k, D0)
        E = End(sol, "ham"); E.lowest = 3.001                           # the ends here are below the usual floor
        r = E.solve((q["x"], q["y"], guess), 1.0)
        check(f"solution {k} the {which} end of the extra pair is found", r is not None, f"from the state at D {D0}")
        if r is None:
            continue
        u, M, rot, _ = r; turns = rotation(M, rot); D = float(u[2])
        want = k + 1 if MUT == "whole" else k                            # the control: the next whole number
        check(f"solution {k} {which} end: the rotation number is {want}", abs(turns - want) < 1e-3, f"D {D:.6f}, rotation {turns:.5f}")
        n, d, _, n2 = averaged(k, D)
        lead = None
        if which == "upper":                                             # n - k = delta, by secant in D
            g = lambda Dv: averaged(k, Dv)[0] - k - averaged(k, Dv)[1]
            a, b = D, D + 0.01; ga, gb = g(a), g(b)
            for _ in range(20):
                a, b, ga = b, b - gb * (b - a) / (gb - ga), gb; gb = g(b)
                if abs(b - a) < 1e-7:
                    break
            lead = b
        slope = (averaged(k, D + 0.001)[0] - averaged(k, D - 0.001)[0]) / 0.002
        ends.append([k, which, D, turns, n, n2, d, n - k, "" if lead is None else lead, "" if lead is None else lead - D, d / abs(slope)])
        print(f"  solution {k} {which} end: D {D:.6f}; n {n:.4f}, delta {d:.4f}; leading formula " + (f"{lead:.4f} ({lead - D:+.4f})" if lead else "-"), flush=True)
    if "search" in KW:                                                   # the unstable ray the grid search found for solution 1's extra pair
        for r in read_csv(KW["search"]):
            D, x = float(r["D"]), float(r["x"])
            if x < 0.15 and float(r["trace"]) > 2 and D > 3.001:
                z = (x, float(r["y"])); q = ring_rotation(sols[1], D, z, 1.0)
                if q is None and not integrate(Field(*sols[1].at(D), "mean", 1.0), np.array(z).reshape(2, 1))[4][0]:
                    print(f"  solution 1 D {D:g}: not checked, the unstable ray passes inside x = {XLO}, where this integrator has no background", flush=True)
                    continue
                want = 2 if MUT == "whole" else 1
                check(f"solution 1 D {D:g}: the unstable ray of the extra pair has rotation number {want}", q is not None and abs(q["rot"] - want) < 1e-3,
                      "not closed" if q is None else f"x {x:.5f}, trace {q['tr']:+.4f}, rotation {q['rot']:.5f}")
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["solution", "D", "n", "n_rho_minus_2", "kappa", "F", "delta", "n_minus_whole_minus_delta", "s_reached", "rotation_at_s", "trace"], rows)
        write_csv(KW["ends_out"], ["solution", "end", "D_end", "rotation", "n", "n_rho_minus_2", "delta", "n_minus_whole", "D_end_leading", "D_end_leading_minus_exact", "drive_in_D"], ends)
    finish()


def follow(sol, w, D0, target):
    """a closed ray of the full metric carried down from D0 to target: the D reached and the ray there"""
    D = D0; track = [(D, np.array([w["x"], w["y"]]))]; step = 0.003; last = w
    while D > target + 1e-12 and step > 1e-5:
        nxt = max(target, D - step)
        guess = track[-1][1] if len(track) < 2 else track[-1][1] + (track[-1][1] - track[-2][1]) * (nxt - D) / (D - track[-2][0])
        got = ring_rotation(sol, nxt, guess, 1.0)
        if got and np.abs(np.array([got["x"], got["y"]]) - guess).max() < 0.02:
            D = nxt; track.append((D, np.array([got["x"], got["y"]]))); last = got; step = min(0.02, step * 1.4)
        else:
            step /= 2
    return D, last


def cmd_census():
    """the further pairs (m >= 1) of solution --k at stored states.  A pair is known by its unstable ray: rotation a whole number m, trace above 2 (the last
    pair, m = 0, is too unstable to be followed from one state to the next and is not counted here).  At each D of --D (falling):
    every ray of --search at that D (ring_map.py pairs) and every unstable ray of the D above followed down to it, with its rotation number; n is the count of
    the averaged ring there.  --end = the CSV
    of further for the pair --m: that pair must be there below its end and not above"""
    k, m = int(KW["k"]), int(KW["m"]); sol = Solution(k, KW["bg"]); rows = []; carried = []
    Dend = [float(r["D"]) for r in csv.DictReader(open(KW["end"])) if r["row"] == "end"][-1] + (0.03 if MUT == "end" else 0.0)    # the control: a shifted end
    net = list(csv.DictReader(open(KW["search"])))
    for D in sorted((float(v) for v in KW["D"].split(",")), reverse=True):
        found = []; n = center(Ham(*sol.at(D), "ham"))["omega"]
        def add(w, how):
            if w and all(abs(w["x"] - o["x"]) > 1e-4 or abs(w["y"] - o["y"]) > 1e-3 for o, _ in found):
                found.append((w, how))
        here = [r for r in net if abs(float(r["D"]) - D) < 1e-6]
        check(f"solution {k} D {D:g}: the search has rays here", bool(here), f"{len(here)}")
        for r in here:
            add(ring_rotation(sol, D, (float(r["x"]), float(r["y"])), 1.0), "net")
        for D0, w in carried:
            D1, got = follow(sol, w, D0, D)
            if abs(D1 - D) < 1e-9:
                add(got, "followed")
        whole = {int(round(w["rot"])): w for w, _ in found if w["tr"] > 2 and round(w["rot"]) >= 1 and abs(w["rot"] - round(w["rot"])) < 1e-3}
        want = set(range(1, m + 1 if D < Dend else m))
        check(f"solution {k} D {D:g}: {len(want)} further pairs, whole numbers 1 to {max(want)}", set(whole) == want, f"found {sorted(whole)}, the pair {m} ends at {Dend:.6f}")
        carried = [(D, w) for w in whole.values()]
        rows += [[D, n, w["x"], w["y"], w["tr"], w["rot"], how] for w, how in sorted(found, key=lambda t: t[0]["rot"])]
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["D", "n", "x", "y", "trace", "rotation", "found_by"], rows)
    finish()


def cmd_further():
    """a further pair of a solution with no rings on record: its end on the full equations, walked up in s from the resonant start at weak pulsing, and both
    its rings followed down from there to --D.  --k solution, --m whole number, --start a D just above the end at s = 0.01"""
    k, m = int(KW["k"]), int(KW["m"]); sol = Solution(k, KW["bg"]); s0 = 0.01; rows = []; name = f"solution {k} m {m}"

    def at(D):
        mu, G = sol.at(D, sol.stencil(float(KW["D"]) + 0.05)); h = Ham(mu, G, "ham"); r = center(h)
        return r, normal_form(r["A"], r["K"], h.harmonics(r["x"], r["p"], 2 * m + 2), m), h

    def g(D):
        nf = at(D)[1]
        return nf["omega"] - m - shift(nf["kappa"], nf["F"], s0)

    a, b = float(KW["start"]), float(KW["start"]) - 0.02; ga, gb = g(a), g(b)
    for _ in range(20):
        a, b, ga = b, b - gb * (b - a) / (gb - ga), gb; gb = g(b)
        if abs(b - a) < 1e-7:
            break
    r, nf, h = at(b)
    c = substitute(substitute(h.harmonics(r["x"], r["p"], 2 * m + 2)[m], nf["T"]), ZQ)[1, 0]
    w0 = -np.cbrt(s0 * nf["F"] / (2 * nf["kappa"])) * np.conj(c) / abs(c)                    # the merged ring of the driven oscillator
    dq = nf["T"] @ (math.sqrt(2) * np.array([w0.real, w0.imag]))
    x = r["x"] + dq[0]
    E = End(sol, "ham"); sigma = s0 ** (1 / 3); step = 0.07
    q = E.solve(np.array([x, x * (r["p"] + dq[1]), b]), s0)
    assert q is not None, "no end at the start"
    path = [(sigma, q[0])]; rows.append(["end", s0, q[0][2], q[0][0], q[0][1], 2.0, rotation(q[1], q[2])])
    while sigma < 1 - 1e-12 and step > 2e-3:
        nxt = min(1.0, sigma + step)
        guess = path[-1][1] if len(path) < 2 else path[-1][1] + (path[-1][1] - path[-2][1]) * (nxt - sigma) / (sigma - path[-2][0])
        got = E.solve(guess, nxt ** 3)
        if got is None or np.abs(got[0] - guess).max() > 0.08:
            step /= 2
            continue
        q = got; sigma = nxt; path.append((sigma, q[0])); step = min(0.07, step * 1.4)
        rows.append(["end", sigma ** 3, q[0][2], q[0][0], q[0][1], 2.0, rotation(q[1], q[2])])
    u, M, rot, _ = q; turns = rotation(M, rot)
    check(f"{name}: the end reaches full pulsing", sigma > 1 - 1e-12, f"s {sigma ** 3:.4f}, D {u[2]:.6f}")
    want = m + 1 if MUT == "whole" else m                                                    # the control: the next whole number
    check(f"{name}: the rotation number at the end is {want}", abs(turns - want) < 1e-3, f"D {u[2]:.6f}, rotation {turns:.5f}")
    print(f"  {name}: the pair ends at D {u[2]:.6f}", flush=True)
    target = float(KW["D"]); D0 = u[2] - 0.002
    v = np.linalg.svd(ring_rotation(sol, u[2], u[:2], 1.0)["M"] - np.eye(2))[2][-1]            # the direction in which the two rings part
    v = v / abs(v[0] if abs(v[0]) > 0.05 else v[1]); rings = []
    def side(w):
        """which ring of the pair: the unstable one keeps rotation m, the stable one lies in (m, m + 1/2]; None = another pair's ring"""
        if abs(w["rot"] - m) < 1e-3 and w["tr"] > 2:
            return "unstable"
        return "stable" if m + 1e-3 < w["rot"] < m + 0.501 else None

    guesses = [u[:2] + eps * v for eps in (0.004, 0.008, 0.015, 0.025, -0.004, -0.008, -0.015, -0.025)]
    while guesses and len(rings) < 2:
        w = ring_rotation(sol, D0, guesses.pop(0), 1.0)
        if not w or any(abs(w["x"] - o["x"]) <= 1e-4 and abs(w["y"] - o["y"]) <= 1e-3 for o in rings):
            continue
        if MUT != "partner" and (side(w) is None or side(w) in map(side, rings)):      # the control keeps any two distinct rings
            continue
        rings.append(w)
        if len(rings) == 1 and MUT != "partner":
            guesses.insert(0, 2 * u[:2] - np.array([w["x"], w["y"]]))                  # the partner lies across the merged ring
    check(f"{name}: a stable and an unstable ring of the pair just below the end", sorted(str(side(w)) for w in rings) == ["stable", "unstable"],
          f"D {D0:.5f}, rotation and trace " + ", ".join(f"{w['rot']:.4f} {w['tr']:+.3f}" for w in rings))
    for i, w in enumerate(rings):
        D, last = follow(sol, w, D0, target)
        check(f"{name}: ring {i + 1} followed down to D {target:g}", abs(D - target) < 1e-9, f"D {D:.5f}, trace {last['tr']:+.4f}, rotation {last['rot']:.4f}")
        rows.append([f"ring {i + 1}", 1.0, D, last["x"], last["y"], last["tr"], last["rot"]])
    if "out" in KW and MUT is None:
        write_csv(KW["out"], ["row", "s", "D", "x", "y", "trace", "rotation"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ steps 5 and 7
FAMS = ("ham", "mean", "inv1", "ln", "inv2")


def cmd_means():
    bg = KW["bg"]; rows = []; sols = {}
    swings = {"2second": 1.29, "3second": 1.45, "3third": 2.17}
    for name, k, pair, m, Dtrue in chosen():
        if not m:
            continue
        sol = sols.setdefault(k, Solution(k, bg)); mu, G = sol.at(Dtrue)
        out = []
        for fam in FAMS:
            r = center(Ham(mu, G, fam))
            out.append(r["omega"])
            rows.append([name, m, Dtrue, fam, r["omega"], r["omega"] - m, r["x"]])
        print(f"  {name} D {Dtrue}: " + "  ".join(f"{f} {w:.4f}" for f, w in zip(FAMS, out)), flush=True)
        got = out[-2] if MUT == "swap" else out[-1]                    # the control: the mean of 1 / rho
        check(f"{name} rho^-2 average against swings.txt", abs(got - swings[name]) < 0.01, f"{got:.4f} against {swings[name]}")
    if "out" in KW:
        write_csv(KW["out"], ["name", "whole", "D", "average", "n", "miss", "x"], rows)
    finish()


def cmd_curve():
    """the number n of the averaged ring against D, for the picture"""
    bg = KW["bg"]; rows = []
    for k in (1, 2, 3):
        sol = Solution(k, bg); hint = None
        Ds = [round(3.2 + 0.0125 * i, 4) for i in range(61)]
        for D in Ds:
            mu, G = sol.at(D)
            for fam in ("ham", "inv2"):
                r = center(Ham(mu, G, fam))
                if r:
                    rows.append([k, D, fam, r["omega"], r["x"]])
        print(f"  solution {k}: {sum(r[0] == k for r in rows)} rows", flush=True)
    if "out" in KW:
        write_csv(KW["out"], ["solution", "D", "average", "n", "x"], rows)
    finish()


def cmd_periods():
    bg = KW["bg"]; rows = []
    for k in (1, 2, 3):
        sol = Solution(k, bg)
        for D in (3.2, 3.3, 3.5):
            mu, G = sol.at(D)
            T = 2 * np.pi * mu
            out = [k, D, T]
            for fam in ("ham", "inv2"):
                r = center(Ham(mu, G, fam))
                n = r["omega"] if r else float("nan")
                out += [n * 2 * np.pi / T, n]
            rows.append(out)
            print(f"  solution {k} D {D}: half echo {T:.4f}, mean Hamiltonian: frequency {out[3]:.4f}, n {out[4]:.4f}; rho^-2: {out[5]:.4f}, {out[6]:.4f}", flush=True)
    if "out" in KW:
        write_csv(KW["out"], ["solution", "D", "half_echo", "frequency_mean_hamiltonian", "n_mean_hamiltonian", "frequency_inverse_square", "n_inverse_square"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ inputs
def cmd_sample():
    from concurrent.futures import ThreadPoolExecutor
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")

    def one(f):
        return subprocess.run([sys.executable, os.path.join(HERE, "light_rays_higher.py"), "sample", f, "--out=" + KW["bg"], f"--Nq={NC - 1}"],
                              capture_output=True, text=True, env=env)
    with ThreadPoolExecutor(int(KW.get("procs", 6))) as ex:
        out = list(ex.map(one, ARGS[1:]))
    for f, r in zip(ARGS[1:], out):
        print(r.stdout.strip() or r.stderr.strip()[-300:])
    check("every state sampled", all(r.returncode == 0 for r in out), f"{len(out)} states")
    finish()


def cmd_loo():
    bg = KW["bg"]; rows = []
    for k in (1, 2, 3):
        sol = Solution(k, bg)
        xi = np.sqrt((1 - UNODE) / 2); sel = xi < 0.6
        for i in range(1, len(sol.D) - 1):
            D = sol.D[i] + (0.01 if MUT == "period" else 0.0)
            st = sol.stencil(sol.D[i], drop=i)
            mu, G = sol.at(D, st)
            err = float(np.abs(G - sol.G[i])[sel].max())
            rows.append([k, float(sol.D[i]), err, abs(mu - sol.mu[i])])
        worst = max(r[2] for r in rows if r[0] == k)
        check(f"solution {k} interpolation", worst < 2e-3, f"worst miss of a, xi < 0.6, with that state left out: {worst:.1e} (bar 2e-3)")
    if "out" in KW:
        write_csv(KW["out"], ["solution", "D", "a_miss", "mu_miss"], rows)
    finish()


# ------------------------------------------------------------------------------------------------ planted cases
class Linear:
    """H = om (q^2 + p^2) / 2 + eps ((q^2 - p^2) cos(theta) - 2 q p sin(theta)) / 2: in the frame turning at half the drive it is static, frequency
    sqrt((om - 1/2)^2 - eps^2), so the rotation number over 2 pi is 1/2 + sign(om - 1/2) sqrt((om - 1/2)^2 - eps^2)"""

    def __init__(s, om, eps, period, nsteps=800):
        s.om, s.eps, s.period, s.nsteps, s.static = om, eps, period, nsteps, False

    def exact(s):
        return 0.5 + math.copysign(math.sqrt((s.om - 0.5) ** 2 - s.eps ** 2), s.om - 0.5)

    def rhs(s, j, x, y):
        th = s.period * j / (2 * s.nsteps); c, sn = math.cos(th), math.sin(th)
        q, p = x - 0.45, y
        a, b, d = s.om + s.eps * c, -s.eps * sn, s.om - s.eps * c                  # H = (a q^2 + 2 b q p + d p^2) / 2
        o = np.ones_like(q)
        return [b * q + d * p, -(a * q + b * p), b * o, d * o, -a * o, -b * o, 0 * o]


def planted_jets(om, eps, kmax=4):
    H = {j: np.zeros((NJ + 1, NJ + 1), complex) for j in range(-kmax, kmax + 1)}
    H[0][2, 0] = H[0][0, 2] = om / 2
    for sg in (1, -1):
        H[sg][2, 0] = eps / 4; H[sg][0, 2] = -eps / 4; H[sg][1, 1] = -sg * eps / 2j
    return H


def cmd_planted():
    # 1. rotation number with whole turns
    for om, eps in ((2.3, 0.2), (1.2, 0.15), (0.2, 0.1)):
        f = Linear(om, eps, 2 * np.pi * (1.1 if MUT == "period" else 1.0))
        z = np.array([[0.45], [0.0]]); _, P, rot, _, _ = integrate(f, z)
        n = rotation(P[:, :, 0], rot[0])
        check(f"rotation number om {om} eps {eps}", abs(n - f.exact()) < 1e-6, f"{n:.8f} against {f.exact():.8f}")
    # 2. the averaging series against the exact frequency, at large frequency of the drive (in units of om and eps)
    sign = -1.0 if MUT == "bracket" else 1.0
    om, eps = 0.05, 0.08
    H = planted_jets(om, eps)
    if MUT == "harmonic":
        H.pop(1); H.pop(-1)
    K = averaged(H, 5, 4, sign)
    exact = 0.5 - math.sqrt((0.5 - om) ** 2 - eps ** 2)
    total = 0; errs = []
    for p, k in enumerate(K):
        total = total + k
        A = np.array([[2 * total[2, 0], total[1, 1]], [total[1, 1], 2 * total[0, 2]]])
        w = math.sqrt(abs(np.linalg.det(A))) * math.copysign(1, A[0, 0])
        errs.append(abs(w - exact))
        print(f"  series to order {p + 1}: {w:.10f} exact {exact:.10f} miss {errs[-1]:.2e}")
    check("series against the exact frequency", errs[1] < errs[0] / 5 and errs[2] < errs[1] / 3 and errs[5] < 1e-6,
          f"misses {errs[0]:.1e} {errs[1]:.1e} {errs[2]:.1e} ... {errs[5]:.1e}")
    # 3. normal form: kappa against the periods of orbits of a static Hamiltonian
    from scipy.integrate import solve_ivp
    om, a3, a4 = 1.3, 0.4, 0.25
    K = np.zeros((NJ + 1, NJ + 1)); K[2, 0] = K[0, 2] = om / 2; K[3, 0] = a3; K[1, 2] = 0.3; K[4, 0] = a4; K[2, 2] = 0.1
    nf = normal_form(np.array([[om, 0], [0, om]]), K, {}, 0)
    dK = (jdx(K), jdp(K))

    def f(t, v):
        px = v[0] ** np.arange(NJ + 1); pp = v[1] ** np.arange(NJ + 1)
        gx, gp = px @ dK[0] @ pp, px @ dK[1] @ pp
        return [gp, -gx, v[1] * gp]

    def orbit(q):
        ev = lambda t, v: v[1]; ev.direction = -1
        r = solve_ivp(f, (0, 1.6 * 2 * np.pi / om), [q, 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14, events=ev)
        T = [t for t in r.t_events[0] if t > 1][0]; y = r.y_events[0][list(r.t_events[0]).index(T)]
        return 2 * np.pi / T, y[2] / (2 * np.pi)
    ks = []
    for q in (0.04, 0.02):
        W, I = orbit(q); ks.append((om - W) / I)
    num = (4 * ks[1] - ks[0]) / 3
    if MUT == "kappa":
        nf["kappa"] *= 1.01
    check("normal form kappa against orbit periods", abs(num / nf["kappa"] - 1) < 5e-3, f"periods {num:.5f}, normal form {nf['kappa']:.5f}")
    finish()


COMMANDS = dict(sample=cmd_sample, loo=cmd_loo, planted=cmd_planted, count=cmd_count, ends=cmd_ends, drive=cmd_drive, average=cmd_average,
                second=cmd_second, means=cmd_means, periods=cmd_periods, curve=cmd_curve, resonant=cmd_resonant, derive=cmd_derive, predict=cmd_predict, blind=cmd_blind, normal=cmd_normal, low=cmd_low, further=cmd_further, census=cmd_census)

if __name__ == "__main__":
    if not ARGS or ARGS[0] not in COMMANDS:
        sys.exit(__doc__)
    COMMANDS[ARGS[0]]()
