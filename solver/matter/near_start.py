#!/usr/bin/env python3
"""near_start.py: start ell_collapse_dd.py's evolution from a stored echoing state and measure how the run keeps to it
(#1331, step 2; notes/NEAR_SECOND.md 7).

    near_start.py data --state=S.npz --cells=N --out=init.npz [--cut=1.05,1.25] [--j0=20] [--mutate=delta|node]
    near_start.py data --state=SERIES.npz [--M=128] [--like=S.npz] --cells=N --out=init.npz [--j0=20] [--mutate=fit]
    near_start.py series --D=D --from=A.npz,B.npz,... --out=S.npz
    near_start.py gauge --control=ctrlpw_N.npz --dir=OUT
    near_start.py spectrum --sol1=RUNS1 [--gauge1=DIR] [--sol2=RUNS2] [--out=data/near_start_second.csv]
    near_start.py mode --dir=RUNS --mu=RE[,IM] --out=m1.npz [--level=8192*] [--degree=8] [--weight=x6]
    near_start.py evolve --init=initpw_N.npz --ray-k=30 --x0=1.15 --kend=16 --out=full_N.npz   # and, with
        --replay=full_N.npz --bump=1e-7 --shape=m1.npz, full_m1_1e-7_N.npz
    near_start.py check --part=spectrum [--mutate=raw|full|dtau|noplant|inverse|noproj|sign]
    near_start.py check --part=linear [--mutate=amp]
    near_start.py ray --init=init.npz [--ray-k=18] [--x0=1]
    near_start.py evolve --init=init.npz --out=run.npz [--ray-k=18 --x0=1 [--speed=V] | --edge=X] [--bump=E [--bump-bits=53 | --shape=shape.npz]]
                         [--mutate=scale] [--kend=K] [--margin=8] [--ghosts=2] [--ghost-order=2] [--outside=F]
                         [--replay=run.npz] [--max-steps=200000] [--threads=8]
    near_start.py planted --init=init.npz [--mutate=extremum]
    near_start.py shape --coarse=in_N.npz --fine=in_2N.npz --out=shape.npz
    near_start.py next --control=ctrl.npz --run=run.npz --prev=bump|shape.npz --out=next.npz [--mutate=noproj|noturn]
    near_start.py basis --dir=RUNS [--degree=12]
    near_start.py eig --dir=RUNS --cells=N --degree=N [--weight=flat]
    near_start.py constraints --init=init.npz [--mutate=half]
    near_start.py oldpath --old=ell_collapse_dd.py [--mutate=eps]
    near_start.py table --dir=RUNS [--out=data/near_start_control.csv]
    near_start.py check [--part=rate|power|pure|matrix] [--weight=x6] [--mutate=delta|scale|edge|f64|size|ionly|noproj|noturn|coarse|bump]

data needs hpkernel and multidouble (built locally); ray, evolve, constraints and oldpath need numba (ray only numpy);
table needs numpy, and check only the standard library. table writes solver/matter/data/near_start_control.csv from the
run files <kind>_<cells>.npz of one folder. check exits 1 when a bar is missed, and each of its mutations but ionly must
exit 1. check --part=rate holds the growth rate alone and exits 1: the rate is not established (--mutate=ionly, the one
invariant that passes, exits 0).

The state holds p, m, a, c on the half tau grid (M points) over one half period, with x = r/(T* - t) and
tau = -ln(T* - t). The slice tau0 = tau(j0) is a polar-areal slice, the evolution's own; with L0 = 1, r = x there,
X = (p + m)/(2r), Pt = (p - m)/(2r), and at r = 0, X = 0, Pt = p1. p and m change sign over half a period, a and c do
not. The evolution's time is central proper time: dt = c0(tau) e^-(tau - tau0) dtau with c0 the centre value of c. The
data come in double-double from the state's centre series (x <= first node), Taylor steps between the nodes and horizon
series in u = 1 - x, which is also used beyond x = 1, where a smooth window over --cut takes X and Pt to zero. The grid
is uniform with 1/N spacing, N a power of 2 (every x = r is then an exact float), out to r = 1.5.

A run ends its arrays --margin = 8 cells beyond a moving end, the last --ghosts = 2 of them extrapolated by a polynomial
of --ghost-order. With alpha(t, 0) = 1 and the constraints integrated outward, a surface beyond the end does not stop it.
The default end moves faster than light, dr/dt = -kappa alpha/a, from x = --x0 = 1 at tau0 to the centre at
tau_18 = tau0 + 9/8 Delta, kappa found backward on the state's c (ray). Such an end is spacelike: everything inside it
is fixed by the data inside it and nothing enters through it, so the window never matters. With the ingoing ray itself
(--x0=0, or --edge=X for a start at X) the ingoing errors of the end stay at the end, grow like r^-9 and leak inward.
A perturbed run takes its steps, cells and end from the control's record (--replay), so that the difference of the two
is the response of one fixed scheme. The bump and the factor 1.01 are applied in double-double: rounded to float64, about
1e-16 of the bump per cell, the error is grid noise that focusing at the centre amplifies past the response.
The growing mode by power iteration (next): the control and the control plus E times a shape run to tau0 + Delta/2 with
--ray-k=30 --x0=1.15 --kend=8 on data with --cut=1.2,1.4, so that the end is still at x = 1.073 there, and their
difference, mapped back, is the next shape. Chains: A from the shape guess, B from the bump, C as A at E = 1e-7, D as A
on 8192 cells, N as B without the projection. The chains do not settle: the center amplifies what a fit of the shape
adds. So the pass map is also taken as a matrix: one pass of each basis function (runbas_<q|r><k>_<cells>.npz, basis),
least squares on x <= 1 (table), its dominant eigenvector (eig), one direct pass of that (runeig_, eignext_), and
check --part=matrix (--mutate=coarse asks its bar of 2048 cells). lpow7 and lpow8 are full runs (--ray-k=30 --kend=25,
on long_N) with eig_8_4096.npz at E = 1e-7 and 1e-8; wpow7 and wpow8 the same with eig_8-x6_4096.npz (eig
--weight=x6), judged by check --part=pure --weight=x6.
Run kinds: in (the control), in17 (--ray-k=17), cubic (--ghost-order=3), slow (--speed=0.98, the end slower than
light), long (--ray-k=30 --kend=25, the end at 1.039 alpha/a, for a fourth zero of Pt(0)), indelta (the data as a Delta
1.01 times the state's would shift them, smooth: class WrongDelta), bump6 and bump7 (--bump=1e-6, 1e-7: E
exp(-(x/0.3)^2) added to Pt), neg6 (--bump=-1e-6), mode6, mode7, modeneg6 (the same with --shape), lmode6, lmode7,
lbump6 (--ray-k=30 --kend=25 --replay=long_N.npz), scale (Pt times 1.01), f64bump6 and f64bump7 (--bump-bits=53), self
(--replay with no change), null and nulldelta (--x0=0; nulldelta with the older data that restarted at the nodes and
jumped there). With --edge (--speed 1): base, cut2 (--cut=1.15,1.35), outer (--outside=1.5: X and Pt times 1.5 beyond
the end), wide and wide2 (the two windows, --edge=1.3), ex (--edge=1.02, extrapolated), full and full2 (--edge=0).

A run records Pt(0) after every step and, at tau_k = tau0 + k Delta/16 (grid points of the state), the fields L X,
L Pt, a, alpha/a at x_j = r/L = j/256 inside the ray, L = e^-(tau_k - tau0), by 6-point Lagrange interpolation.
Distance: rms of (p, m) - (p, m exact) over x_j <= min(1, 0.99 x_end(tau_k)), divided by the rms of exact (p, m).
The solution's two symmetry directions (a shift of T*, a change of scale) are spanned by d/dtau and x d/dx of the exact
fields; the growth of a perturbation is that of the difference from the unperturbed run with their least-squares part
taken out. Rate: lambda = ln(|P d(k+8)| / |P d(k)|) / (Delta/2), both over the region of k+8; gamma = 1/lambda.
Period: from the first three zeros of Pt(0), half a period apart: Delta = 2 ln((z2 - z1)/(z3 - z2)), read only from a
run that reached its end.
Rate from two runs: K_j = the extremum of lobe j times its distance from the zero before it, as invariant as I_j and
needing no zero after the lobe. I_j = the extremum of Pt(0) between its zeros j and j + 1 times their distance. A shift of T* and a
change of scale leave I_j unchanged, and it is equal and opposite for j = 1, 2 on the solution. A difference of two
runs along the growing mode therefore changes by -e^(lambda Delta/2) from I_1 to I_2. The two runs: the control on two
grids, whose truncation errors differ, or a perturbed run and its control. planted tests I_j and K_j on a known mode. The rate
is not the same from I and from K, nor from the perturbations (check --part=rate).
"""
import cmath
import csv
import json
import math
import os
import re
import sys
import time
from decimal import Decimal, localcontext

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "near_start_control.csv")
DELTA_REF, GAMMA_REF = 2.111140, 0.473754  # near_second_scope.py, D = 20.043653
R_MAX = 1.5
X_REF = 1.25   # the sampled x reach, 320 steps of 1/256
N_X, N_X1 = 320, 256   # samples at x = j/256, j <= 320; the norms use j <= 256 (x <= 1)
K_END, K_ECHO = 18, 16  # sample times tau0 + k Delta/16
TOL = 0.01  # period and gamma
TOL0 = 1e-6  # relative distance of the start from the exact solution
MARGIN, GHOSTS, RAY_K = 8, 2, 18
SHAPE_X, SHAPE_DEG = 0.76, 2  # the mode's shape: the reach of its fit and the degree in x^2
BASIS_X = 1.25  # basis: the reach of its polynomials
SERIES_FIT, SERIES_CUT = 48, 1.4  # data from a series state: the degree in x^2 on the slice and its reach in x
DELTA_HALF = {"1": 2.1111402926 / 2, "2": 2.3132803245 / 2}  # Delta/2 of solutions 1 and 2 at D 20.043653
RE_LAMBDA, STABLE = 0.3, 0.1  # spectrum: the growth that is listed, and how far apart a mode's values may lie
POWER_X, POWER_CUT, ROUND_TRIP = 1.05, (1.1, 1.25), 1e-4  # power_step: the fit's reach, the fade, the fit's bar
MAX_STEPS = 200000  # a run that needs more has left the solution for a horizon
X0 = 1.0  # where the array end starts, on the cone
BUMP_WIDTH = 0.3  # --bump=E adds E exp(-(x/0.3)^2) to Pt
ORDER_MIN = 1.5
SLOW_MIN = 10
LINEAR, FLOOR = 0.05, 30  # a perturbation's rate: linear to this, and this far above the noise
RAW_K = (0, 4, 8, 12, 16, 18)  # the sample times at which every cell inside the ray is kept
MUTATE = ""


def opt(name, default=None):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


def below_normal():
    if os.name == "nt":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)
    else:
        os.nice(10)


def window(x, lo, hi):
    """C-infinity step from 1 at x <= lo to 0 at x >= hi, as (hi, lo) parts; x an exact float"""
    if x <= lo:
        return 1.0, 0.0
    if x >= hi:
        return 0.0, 0.0
    s = (Decimal(x) - Decimal(lo)) / (Decimal(hi) - Decimal(lo))
    f, g = (-1 / s).exp(), (-1 / (1 - s)).exp()
    w = g / (f + g)
    return float(w), float(w - Decimal(float(w)))


# ------------------------------------------------------------------ data (hpkernel)

def dd_mul(ah, al, bh, bl):
    from multidouble import two_prod
    p, e = two_prod(ah, bh)
    e = e + ah * bl + al * bh
    h = p + e
    return h, e - (h - p)


def dd_over(ah, al, x):
    """(ah + al) / x, x an exact float array"""
    from multidouble import two_prod, two_sum
    q = ah / x
    p, e = two_prod(q, x)
    return two_sum(q, (((ah - p) - e) + al) / x)


class Profile:
    """the state's p, m, a, c at any x in double-double: centre series, Taylor steps from the nodes, horizon series"""

    def __init__(self, zh, zl, meta):
        import numpy as np
        from hpkernel.driver import make_solver
        self.np = np
        self.zh, self.zl = zh, zl
        self.M, self.nodes = meta["M"], meta["nodes"]
        s = make_solver(meta["D"], self.M, nodes=self.nodes, kt=meta["kt"], kc=meta["kc"], ks=meta["ks"], threads=8)
        s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
        self.s = s
        self.series = []
        for which in (0, 1):
            h, l = s.series(zh, zl, which, True)
            self.series.append((np.asarray(h).reshape(-1, 4, self.M), np.asarray(l).reshape(-1, 4, self.M),
                                s.series_scale(which)))
        self.jump = 0.0  # largest mismatch between the Taylor steps' end and the next node

    def horner(self, which, v, cols):
        """the series at the exact floats v (x or 1 - x): arrays (len v, 4, len cols)"""
        from multidouble import dd_add
        np = self.np
        ch, cl, sig = self.series[which]
        t = (v / sig)[:, None, None]
        h = np.broadcast_to(ch[-1][:, cols], (v.size, 4, len(cols))).copy()
        l = np.broadcast_to(cl[-1][:, cols], h.shape).copy()
        for k in range(ch.shape[0] - 2, -1, -1):
            h, l = dd_mul(h, l, t, 0.0)
            h, l = dd_add(h, l, ch[k][:, cols], cl[k][:, cols])
        return h, l

    def __call__(self, x, cols):
        """x ascending exact floats; returns (hi, lo) of shape (len x, 4, len cols)"""
        np, M, nodes = self.np, self.M, self.nodes
        cols = list(cols)
        h = np.zeros((x.size, 4, len(cols)))
        l = np.zeros_like(h)
        low, high = x <= nodes[0], x >= nodes[-1]
        if low.any():
            h[low], l[low] = self.horner(0, x[low], cols)
        if high.any():
            h[high], l[high] = self.horner(1, 1.0 - x[high], cols)
        take = [q * M + j for q in range(4) for j in cols]
        for b in range(len(nodes) - 1):
            idx = np.nonzero((x > nodes[0]) & (x >= nodes[b]) & (x < nodes[b + 1]) & (x < nodes[-1]))[0]
            o = 2 * M + 4 * M * b
            sh, sl = self.zh[o:o + 4 * M].copy(), self.zl[o:o + 4 * M].copy()
            at = nodes[b]
            for i in idx:
                if x[i] > at:
                    sh, sl = (np.asarray(v) for v in self.s.integrate(self.zh, self.zl, sh, sl, [at, float(x[i])]))
                    at = float(x[i])
                h[i] = sh[take].reshape(4, -1)
                l[i] = sl[take].reshape(4, -1)
            if idx.size:
                eh, el = self.s.integrate(self.zh, self.zl, sh, sl, [at, nodes[b + 1]])
                o2 = o + 4 * M
                d = (np.asarray(eh) - self.zh[o2:o2 + 4 * M]) + (np.asarray(el) - self.zl[o2:o2 + 4 * M])
                self.jump = max(self.jump, float(np.abs(d).max()))
        return h, l


class WrongDelta:
    """the state's data plus, where a series still behaves with another Delta, the difference that Delta makes: the centre
    series and Taylor steps for x <= 0.25 (faded out from 0.1), the horizon series for x >= 0.7 (faded in to 0.9). The
    data stay smooth. No profile with another Delta exists everywhere: between the two, the integration from either side
    blows up."""

    def __init__(self, truth, zh, zl, meta):
        self.truth, self.p = truth, Profile(zh, zl, meta)
        self.zh, self.zl = zh, zl
        self.shift = 0.0  # largest change of p or m

    def __call__(self, x, cols):
        from multidouble import dd_add
        np, s, M = self.p.np, self.p.s, self.p.M
        cols = list(cols)
        take = [q * M + j for q in range(4) for j in cols]
        h, l = self.truth(x, cols)
        wh, wl = np.zeros_like(h), np.zeros_like(h)  # the other Delta's values
        mid = (x > 0.1) & (x < 0.25)
        low, high = x <= 0.1, x >= 0.7
        wh[low], wl[low] = self.p.horner(0, x[low], cols)
        wh[high], wl[high] = self.p.horner(1, 1.0 - x[high], cols)
        sh, sl = (a[0].ravel() for a in self.p.horner(0, np.array([0.1]), range(M)))
        at = 0.1
        for i in np.nonzero(mid)[0]:
            sh, sl = (np.asarray(v) for v in s.integrate(self.zh, self.zl, sh, sl, [at, float(x[i])]))
            at = float(x[i])
            wh[i], wl[i] = sh[take].reshape(4, -1), sl[take].reshape(4, -1)
        for i in np.nonzero(low | mid | high)[0]:
            xi = float(x[i])
            f, g = window(xi, 0.1, 0.25) if xi < 0.5 else window(xi, 0.7, 0.9)
            if xi >= 0.5:  # fade in
                f, g = dd_add(1.0, 0.0, -f, -g)
            dh, dl = dd_add(wh[i], wl[i], -h[i], -l[i])
            dh, dl = dd_mul(dh, dl, f, g)
            self.shift = max(self.shift, float(np.abs(dh[:2]).max()))
            h[i], l[i] = dd_add(h[i], l[i], dh, dl)
        return h, l


class SeriesProfile:
    """a conv_v.py state (the centre series) as the profile data() reads: p, m, a, c at any x on M half-grid points of
    tau, by series_to_grid.py's formulas, with a^2 = 1 + u E / (D - 3), E = 2 (dc/du) / c. tau's origin is --like's (the
    phase of the first harmonic of p1). One tau column (the slice) is a Chebyshev sum in x^2 of degree SERIES_FIT through
    the series' values, summed in double-double, so that its rounding is smooth in x"""

    def __init__(self, path, like, M):
        import numpy as np
        inner_conv()
        import series_to_grid as sg
        self.np, self.f, self.M, self.jump = np, sg.Fields(path), M, 0.0
        f = self.f
        self.X, self.wX, _ = sg.cone(f)
        first = lambda g: np.sum(g * np.exp(-1j * np.pi * np.arange(g.size) / g.size))
        shift = 0.0
        if like:
            z = np.load(like)
            shift = np.angle(first(z["zh"][:json.loads(str(z["meta"]))["M"]])) - np.angle(
                first(self.center(np.pi * np.arange(2 * M) / (2 * M))[0]))
        self.tp = np.pi * np.arange(M) / M + shift
        self.delta = float(2 * np.pi / f.w)
        p1, c0 = self.center(self.tp)
        self.zh = np.concatenate([p1, c0, [self.delta]])
        self.zl = np.zeros_like(self.zh)
        # d/dv on the points of the lapse's interpolant
        d = f.v[:, None] - f.v + np.eye(f.v.size)
        D = f.bary / f.bary[:, None] / d
        np.fill_diagonal(D, 0)
        np.fill_diagonal(D, -D.sum(1))
        self.dc = D @ f.c
        self.coef, self.fit, self.fit_off = {}, SERIES_FIT, 0.0

    def back(self, tp):
        """theta at theta' = theta - w ln X(theta)"""
        np = self.np
        t = tp.copy()
        for _ in range(100):
            t = tp + self.f.w * np.log(self.X(t))
        return t

    def center(self, tp):
        np, f = self.np, self.f
        t = self.back(tp)
        Xt = self.X(t)
        return f.at(f.Y, 0 * t, t) * Xt / (2 * np.sqrt(f.n)), 1 / (Xt - self.wX(t))

    def raw(self, x, cols):
        """(len x, 4, len cols): the series itself, in float64"""
        np, f = self.np, self.f
        t = self.back(self.tp[cols])
        Xt = self.X(t)
        slip = Xt - self.wX(t)
        u = ((x[:, None] * Xt) ** 2 / f.n).ravel()
        th = np.tile(t, x.size)
        out = np.zeros((4, u.size))
        a = f.q.a
        for k in range(0, u.size, 8192):
            uu, tt = u[k:k + 8192], th[k:k + 8192]
            y, z = f.at(f.Y, uu, tt), f.at(f.Z, uu, tt)
            sm, df = uu * z / np.sqrt(f.n), np.sqrt(uu) * y
            c = f.lapse_at(uu, tt)
            d = uu / (uu + a) - 0.0
            gap = d[:, None] - f.v
            hit = np.abs(gap) < 1e-14
            w = f.bary / np.where(hit, 1, gap)
            w = np.where(hit.any(1)[:, None], hit, w)
            w = w / w.sum(1)[:, None]
            dcdv = np.real(np.einsum("ij,jk,ik->i", w, self.dc, np.exp(1j * tt[:, None] * f.kc)))
            E = 2 * dcdv * a / (uu + a) ** 2 / c
            out[:, k:k + 8192] = (sm + df) / 2, (sm - df) / 2, np.sqrt(1 + uu * E / (f.n - 1)), c
        out = out.reshape(4, x.size, len(cols)).transpose(1, 0, 2)
        out[:, 3] /= slip
        return out

    def smooth(self, x, col):
        """(hi, lo) of p, m, a, c on the column col at the exact floats x <= SERIES_CUT"""
        from multidouble import dd_add
        np = self.np
        top = SERIES_CUT**2
        if (col, self.fit) not in self.coef:
            th = np.pi * (np.arange(self.fit + 1) + 0.5) / (self.fit + 1)
            xi = np.sqrt((1 + np.cos(th)) * top / 2)
            p, m, a, c = self.raw(xi, [col])[:, :, 0].T
            vals = np.array([(p + m) / (2 * xi**2), (p - m) / (2 * xi), a, c])  # X/x, Pt, a, c: functions of x^2
            co = 2 / (self.fit + 1) * np.cos(np.outer(np.arange(self.fit + 1), th)) @ vals.T
            co[0] /= 2
            co[np.abs(co) < 3e-16 * np.abs(co).max(0)] = 0
            self.coef[col, self.fit] = co
        co = self.coef[col, self.fit]
        th_, tl_ = dd_over(2 * x * x, np.zeros_like(x), np.full_like(x, top))
        th_, tl_ = dd_add(th_, tl_, -np.ones_like(x), np.zeros_like(x))
        val = []
        for q in range(4):
            b1h, b1l = np.zeros_like(x), np.zeros_like(x)
            b2h, b2l = np.zeros_like(x), np.zeros_like(x)
            for k in range(self.fit, 0, -1):
                h, l = dd_mul(b1h, b1l, 2 * th_, 2 * tl_)
                h, l = dd_add(h, l, -b2h, -b2l)
                h, l = dd_add(h, l, np.full_like(x, co[k, q]), np.zeros_like(x))
                b1h, b1l, b2h, b2l = h, l, b1h, b1l
            h, l = dd_mul(b1h, b1l, th_, tl_)
            h, l = dd_add(h, l, -b2h, -b2l)
            val.append(dd_add(h, l, np.full_like(x, co[0, q]), np.zeros_like(x)))
        (qh, ql), (ph, pl), a, c = val
        Xh, Xl = dd_mul(qh, ql, x, 0.0)
        p = dd_mul(*dd_add(Xh, Xl, ph, pl), x, 0.0)
        m = dd_mul(*dd_add(Xh, Xl, -ph, -pl), x, 0.0)
        h = np.stack([p[0], m[0], a[0], c[0]], axis=1)[:, :, None]
        l = np.stack([p[1], m[1], a[1], c[1]], axis=1)[:, :, None]
        return h, l

    def __call__(self, x, cols):
        np = self.np
        cols = list(cols)
        if len(cols) > 1:
            h = self.raw(x, cols)
            return h, np.zeros_like(h)
        h, l = self.smooth(x, cols[0])
        probe = x[1::max(1, x.size // 200)]
        if probe.size:
            off = np.abs(self.smooth(probe, cols[0])[0] - self.raw(probe, cols)).max()
            self.fit_off = max(self.fit_off, float(off))
        return h, l


def tau_times(c0_half, delta, tau0, ks):
    """t(tau0 + k Delta/16) = int c0(tau) e^-(tau - tau0) dtau, c0 (even: period Delta/2) from its M half-grid values"""
    import numpy as np
    M = c0_half.size
    coef = np.fft.rfft(c0_half) / M
    w = np.where((np.arange(coef.size) == 0) | (2 * np.arange(coef.size) == M), 1.0, 2.0)
    nu = 2j * np.arange(coef.size) * (2 * math.pi / delta)
    return [float(np.real(np.sum(w * coef * np.exp(nu * tau0) * (np.exp((nu - 1) * (k * delta / 16)) - 1) / (nu - 1))))
            for k in ks]


def d_tau(F, delta, odd):
    """d/dtau of half-grid samples (last axis), by the trigonometric interpolant over the full period"""
    import numpy as np
    M = F.shape[-1]
    full = np.concatenate([F, -F if odd else F], axis=-1)
    c = np.fft.rfft(full, axis=-1)
    k = np.arange(c.shape[-1])
    c = c * (1j * k * (2 * math.pi / delta))
    c[..., -1] = 0
    return np.fft.irfft(c, n=2 * M, axis=-1)[..., :M]


def data():
    import numpy as np
    t0 = time.time()
    z = np.load(opt("state"))
    series = "x" in z.files
    if series:
        M = int(opt("M", "128"))
        truth = SeriesProfile(opt("state"), opt("like"), M)
        truth.fit = 8 if MUTATE == "fit" else int(opt("fit", str(SERIES_FIT)))
        zh, zl, meta = truth.zh, truth.zl, dict(D=round(1 / float(z["e"]) + 2, 9), M=M)
    else:
        from hpkernel.driver import load
        zh, zl, meta = load(opt("state"))
    cells, out = int(opt("cells")), opt("out")
    cut = [float(v) for v in opt("cut", "1.05,1.25").split(",")]
    j0 = int(opt("j0", "20"))
    if cells & (cells - 1) or cells < 256:
        raise SystemExit("--cells must be a power of 2, at least 256")
    M, D = meta["M"], meta["D"]
    delta = float(zh[-1] + zl[-1])
    if M % 8 or not 0 <= j0 < M:
        raise SystemExit("need M a multiple of 8 and 0 <= j0 < M")
    if MUTATE == "node":
        zh = zh.copy()
        zh[2 * M + 4 * M * 2] += 1e-12
    if not series:
        truth = Profile(zh, zl, meta)
    start = truth
    if MUTATE == "delta":
        bh, bl = zh.copy(), zl.copy()
        bh[-1] *= 1.01
        bl[-1] *= 1.01
        start = WrongDelta(truth, bh, bl, meta)

    # the slice on the grid
    n = int(R_MAX * cells) + 1
    x = np.arange(n) / cells
    inside = x < cut[1]
    xin = x[inside]
    fh, fl = start(xin, [j0])
    ph, pl, mh, ml = fh[:, 0, 0], fl[:, 0, 0], fh[:, 1, 0], fl[:, 1, 0]
    from multidouble import dd_add
    Xh, Xl, Ph, Pl = (np.zeros(n) for _ in range(4))
    nz = np.arange(1, xin.size)
    sh, sl = dd_add(ph[nz], pl[nz], mh[nz], ml[nz])
    Xh[nz], Xl[nz] = dd_over(sh, sl, 2 * xin[nz])
    sh, sl = dd_add(ph[nz], pl[nz], -mh[nz], -ml[nz])
    Ph[nz], Pl[nz] = dd_over(sh, sl, 2 * xin[nz])
    Ph[0], Pl[0] = start.zh[j0], start.zl[j0]
    for i in np.nonzero((x > cut[0]) & inside)[0]:
        wh, wl = window(float(x[i]), *cut)
        Xh[i], Xl[i] = dd_mul(Xh[i], Xl[i], wh, wl)
        Ph[i], Pl[i] = dd_mul(Ph[i], Pl[i], wh, wl)
    one = x[inside] <= 1.0
    a_state = np.zeros(cells + 1)
    c_state = np.zeros(cells + 1)
    a_state[:] = fh[one, 2, 0]
    c_state[:] = fh[one, 3, 0]
    c00 = float(truth.zh[M + j0])

    # the exact solution on the sample points at tau_k (the state's grid points j0 + k M/8)
    xr = np.arange(N_X + 1) / N_X1
    allc = range(M)
    F = sum(truth(xr, allc))
    eps = 2.0 ** -16
    Fp, Fm = sum(truth(xr * (1 + eps), allc)), sum(truth(xr * (1 - eps), allc))
    xdx = (Fp - Fm) / (2 * eps)
    dt = np.stack([d_tau(F[:, q], delta, q < 2) for q in range(4)], axis=1)
    p1 = truth.zh[:M]
    dp1 = d_tau(p1[None, :], delta, True)[0]
    ex = np.zeros((K_END + 1, 3, 4, N_X + 1))  # [k][value, d/dtau, x d/dx][p, m, a, c][x]
    p1k = np.zeros((K_END + 1, 2))
    for k in range(K_END + 1):
        j = j0 + k * M // 8
        jj, sign = j % M, -1.0 if (j // M) % 2 else 1.0
        sg = np.array([sign, sign, 1.0, 1.0])
        for i, G in enumerate((F, dt, xdx)):
            ex[k, i] = (G[:, :, jj] * sg).T
        p1k[k] = sign * p1[jj], sign * dp1[jj]
    tau0 = j0 * delta / (2 * M)
    tk = tau_times(truth.zh[M:2 * M], delta, tau0, range(K_END + 1))
    jump = truth.jump
    info = dict(D=D, M=M, delta=delta, cells=cells, cut=cut, j0=j0, c00=c00, mutate=MUTATE, node_jump=jump,
                delta_shift=start.shift if MUTATE == "delta" else 0.0,
                tau0=tau0, seconds=round(time.time() - t0, 1))
    np.savez(out, meta=json.dumps(info), Xh=Xh, Xl=Xl, Ph=Ph, Pl=Pl, a_state=a_state, c_state=c_state, t_k=tk, exact=ex,
             p1k=p1k, c_all=F[:, 3, :], p1=truth.zh[:M], c0=truth.zh[M:2 * M])
    ok = jump < 1e-20
    if series:  # no nodes to jump at: the slice's sum against the series itself
        info.update(fit_off=truth.fit_off, source="series")
        ok = truth.fit_off < 1e-11
    print(json.dumps(dict(info, passed=ok)))
    return 0 if ok else 1


# ------------------------------------------------------------------ data from the centre series


def inner_conv():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inner_conv"))


def series_solve():
    """series --D=D --from=A.npz,B.npz,... --out=S.npz: a conv_v.py state at D, from states of the same solution near
    it: the start is the polynomial in e = 1/(D - 2) through them, solved by conv_v.py's Newton"""
    import numpy as np
    inner_conv()
    from conv_v import ConvV, newton
    D, old = float(opt("D")), [np.load(p) for p in opt("from").split(",")]
    M, J, a = (old[0][k].item() for k in ("M", "J", "a"))
    if any((o["M"].item(), o["J"].item(), o["a"].item()) != (M, J, a) for o in old):
        raise SystemExit("the states differ in M, J or a")
    es, e = [float(o["e"]) for o in old], 1 / (D - 2)
    x = sum(math.prod((e - b) / (ei - b) for b in es if b != ei) * o["x"] for ei, o in zip(es, old))
    q = ConvV(M, J, a, e)
    y, _, step = newton(q, x, show=True)
    res, h = float(np.abs(q.res(y)).max()), q.report(y)
    np.savez(opt("out"), M=M, J=J, a=a, e=e, x=y)
    ok = res < 1e-9 and step < 1e-9
    print(json.dumps(dict(D=D, M=M, J=J, a=a, delta=h["Delta"], A=float(h["A"]), residual=res, step=float(step),
                          start_off=float(np.abs(y - x).max()), passed=bool(ok))))
    return 0 if ok else 1


# ------------------------------------------------------------------ the ray

def ray_x(np, c_all, delta, j0, k_end, speed=1.0, sub=50):
    """x at tau_k, k = 0..k_end, of the curve dr/dt = -speed c that reaches the centre at tau_{k_end}: dx/dtau =
    x - speed c(x, tau) by RK4 backwards (speed 1: the ingoing ray), c from its values at x_j = j/256 and the M half-grid points (even: period Delta/2)"""
    M = c_all.shape[1]
    coef = np.fft.rfft(c_all, axis=1) / M
    w = np.where((np.arange(coef.shape[1]) == 0) | (2 * np.arange(coef.shape[1]) == M), 1.0, 2.0)
    nu = 2j * np.arange(coef.shape[1]) * (2 * math.pi / delta)

    def c(x, tau):
        r = np.array([x])
        at = np.array([lagrange6(coef[:, n].real, 1.0 / N_X1, r, False)[0]
                       + 1j * lagrange6(coef[:, n].imag, 1.0 / N_X1, r, False)[0] for n in range(coef.shape[1])])
        return float(np.real(np.sum(w * at * np.exp(nu * tau))))

    h = -delta / 16 / sub
    tau0 = j0 * delta / (2 * M)
    x, out = 0.0, [0.0] * (k_end + 1)
    for k in range(k_end, 0, -1):
        for i in range(sub):
            t = tau0 + k * delta / 16 + i * h
            k1 = x - speed * c(x, t)
            k2 = x + h / 2 * k1 - speed * c(abs(x + h / 2 * k1), t + h / 2)
            k3 = x + h / 2 * k2 - speed * c(abs(x + h / 2 * k2), t + h / 2)
            k4 = x + h * k3 - speed * c(abs(x + h * k3), t + h)
            x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out[k - 1] = x
    return out


def speed_for(np, c_all, delta, j0, k_end, x0):
    """the factor speed >= 1 with which the curve from x0 at tau0 reaches the centre at tau_{k_end} (secant)"""
    f = lambda v: ray_x(np, c_all, delta, j0, k_end, v, 10)[0] - x0
    a, b = 1.0, 1.3
    fa, fb = f(a), f(b)
    for _ in range(30):
        a, b, fa = b, b - fb * (b - a) / (fb - fa), fb
        fb = f(b)
        if abs(fb) < 1e-7:
            return float(b)
    raise SystemExit("speed_for: no convergence")


def ray():
    """print the array end that reaches the centre at tau_{--ray-k} (default 18, tau0 + 9/8 Delta): from x0 = --x0 at
    tau0 (default 1), or with --x0=0 the ingoing ray itself"""
    import numpy as np
    init = np.load(opt("init"))
    meta = json.loads(str(init["meta"]))
    k_end = int(opt("ray-k", str(RAY_K)))
    x0 = float(opt("x0", str(X0)))
    speed = speed_for(np, init["c_all"], meta["delta"], meta["j0"], k_end, x0) if x0 else 1.0
    xs = ray_x(np, init["c_all"], meta["delta"], meta["j0"], k_end, speed)
    at = {}
    for name, k in (("half", 8), ("one", 16)):
        rr = xs[k] * math.exp(-k * meta["delta"] / 16)
        at[name] = dict(k=k, x=round(xs[k], 6), r=round(rr, 6), cells={n: int(rr * n) for n in (2048, 4096, 8192)})
    print(json.dumps(dict(speed=round(speed, 6), ray_reaches_centre_at_k=k_end, x_at_tau0=round(xs[0], 6),
                          at_tau0_plus_half_Delta=at["half"], at_tau0_plus_Delta=at["one"],
                          x_at_tau_k=[round(v, 4) for v in xs])))
    return 0


# ------------------------------------------------------------------ the mode's shape

def shape():
    """the growing mode on the first slice, from the difference of two grids' runs at tau0 + Delta/2 (--coarse, --fine),
    where the mode dominates it; the mode there is -e^(lambda Delta/2) times the mode at tau0. X = x Q(x^2) and Pt =
    R(x^2), fitted on x < 0.76 by polynomials of degree 2 in x^2 and continued to x = 1, scaled so that the largest of
    |p|, |m| on x <= 1 is 1. The fit is loose (about 10%) on purpose: a higher degree runs away past 0.76, and a fade
    inside x <= 1 sends a pulse to the centre. A shift of T* or a change of scale may remain: neither moves I_j"""
    import numpy as np
    A, B = load_run(np, opt("coarse")), load_run(np, opt("fine"))
    cells, delta = A["meta"]["cells"], A["meta"]["delta"]
    a, b, q = A["raw8"], B["raw8"], B["meta"]["cells"] // cells
    L = math.exp(-delta / 2)
    x = np.arange(min(a.shape[1], (b.shape[1] - 1) // q + 1)) / cells / L
    x = x[x < SHAPE_X]
    m = x.size
    dX, dP = [-L * ((a[i, :m] - b[i, :q * m:q]) + (a[i + 1, :m] - b[i + 1, :q * m:q])) for i in (0, 2)]
    u = 2 * (x / SHAPE_X) ** 2 - 1
    cheb = np.polynomial.chebyshev
    cq = cheb.chebfit(u[1:], dX[1:] / x[1:], SHAPE_DEG)
    cr = cheb.chebfit(u, dP, SHAPE_DEG)
    res = [float(np.abs(v).max()) for v in (x * cheb.chebval(u, cq) - dX, cheb.chebval(u, cr) - dP)]
    xx = np.arange(257) / 256.0
    uu = 2 * (xx / SHAPE_X) ** 2 - 1
    norm = float((xx * (np.abs(xx * cheb.chebval(uu, cq)) + np.abs(cheb.chebval(uu, cr)))).max())
    info = dict(coarse=os.path.basename(opt("coarse")), fine=os.path.basename(opt("fine")), cells=cells, x_max=SHAPE_X,
                degree=SHAPE_DEG, fit_residual=[r / float(np.abs(v).max()) for r, v in zip(res, (dX, dP))], norm=norm)
    np.savez(opt("out"), meta=json.dumps(info), q=cq / norm, r=cr / norm)
    print(json.dumps(info))
    return 0


def add_shape(np, s0, cells, cut, amp, path):
    """amp times the series of shape() or power_step() added to X and Pt, evaluated in decimal (no rounding noise from
    cell to cell), faded out over the file's own window, else over the data's cut, which is outside the cone"""
    z = np.load(path)
    info = json.loads(str(z["meta"]))
    top = Decimal(str(info["x_max"]))
    cut = info.get("cut", cut)
    for row, key in ((2, "q"), (4, "r")):
        c = [Decimal(float(v)) for v in z[key]]

        def add(i, v):
            x = Decimal(i) / cells
            u = 2 * (x / top) ** 2 - 1
            b1 = b2 = Decimal(0)
            for a in reversed(c[1:]):
                b1, b2 = 2 * u * b1 - b2 + a, b1
            value = u * b1 - b2 + c[0]
            wh, wl = window(float(x), *cut)
            return v + amp * value * (x if key == "q" else 1) * (Decimal(wh) + Decimal(wl))

        decimal_map(s0, row, range(int(np.ceil(cut[1] * cells))), add)


# ------------------------------------------------------------------ the mode by power iteration

def series(np, z, x):
    """(p, m) at x of a shape file: X = x Q(x^2), Pt = R(x^2)"""
    u = 2 * (x / json.loads(str(z["meta"]))["x_max"]) ** 2 - 1
    X, Pt = x * np.polynomial.chebyshev.chebval(u, z["q"]), np.polynomial.chebyshev.chebval(u, z["r"])
    return np.stack([x * (X + Pt), x * (X - Pt)])


def power_step():
    """the next shape from one half period: the run that started from the control's data plus E times the previous shape,
    minus the control, at tau0 + Delta/2, over E, with the sign of p and m turned and the two symmetry directions taken
    out (x <= 1), fitted as X = x Q(x^2), Pt = R(x^2) and scaled to rms 1. growth is the signed norm ratio: the growing
    mode gives -e^(lambda Delta/2). --mutate=noproj keeps the symmetry directions, --mutate=noturn the sign"""
    import numpy as np
    C, R = load_run(np, opt("control")), load_run(np, opt("run"))
    eps, prev = R["meta"]["eps"], opt("prev")
    x = np.arange(N_X + 1) / N_X1
    use = x <= POWER_X
    d = fields(np, (R["samples"][8] - C["samples"][8])[:2]) / eps
    if not np.isfinite(d[:, use]).all():
        raise SystemExit("power_step: the runs do not reach x = %g at k = 8" % POWER_X)
    d = np.where(np.isfinite(d), d, 0.0)
    if prev == "bump":
        b = np.exp(-(x / BUMP_WIDTH) ** 2)
        v = np.stack([x * b, -x * b])
    else:
        v = series(np, np.load(prev), x)
    if MUTATE != "noproj":
        d, v = projected(np, d, C["exact"][8]), projected(np, v, C["exact"][0])
    nxt = d if MUTATE == "noturn" else -d
    dot = float(np.sum(nxt[:, :N_X1 + 1] * v[:, :N_X1 + 1]) / (2 * (N_X1 + 1)))
    growth = -math.copysign(rms(np, nxt) / rms(np, v), dot)
    cos = dot / (rms(np, nxt) * rms(np, v))
    nxt = nxt / rms(np, nxt)
    j = use & (x > 0)
    xj, u = x[j], 2 * (x[j] / POWER_X) ** 2 - 1
    half = (nxt[0, j] + nxt[1, j]) / 2, (nxt[0, j] - nxt[1, j]) / 2  # x X = x^2 Q and x Pt = x R
    cheb = np.polynomial.chebyshev
    for degree in range(8, 41, 2):  # the lowest that meets the bar: the centre amplifies what a fit adds
        V = cheb.chebvander(u, degree)
        q, r = [np.linalg.lstsq(V * (xj ** w)[:, None], f, rcond=None)[0] for w, f in zip((2, 1), half)]
        a, b = xj ** 2 * cheb.chebval(u, q), xj * cheb.chebval(u, r)
        inside = xj <= 1
        trip = float(max(np.abs(a + b - nxt[0, j])[inside].max(), np.abs(a - b - nxt[1, j])[inside].max())
                     / np.abs(nxt[:, :N_X1 + 1]).max())
        if trip < ROUND_TRIP:
            break
    info = dict(x_max=POWER_X, cut=list(POWER_CUT), degree=degree, round_trip=trip, growth=growth, cos=cos, E=eps,
                cells=R["meta"]["cells"], run=os.path.basename(opt("run")), prev=os.path.basename(prev),
                run_status=R["meta"]["status"], x_end_8=R["meta"]["ray_x"][8], mutate=MUTATE)
    np.savez(opt("out"), meta=json.dumps(info), q=q, r=r)
    print(json.dumps(info))
    return 0 if trip < ROUND_TRIP else 1


# ------------------------------------------------------------------ evolve (numba)

def lagrange6(f, h, r, odd):
    """f on the grid i h (i >= 0) at the points r, 6-point Lagrange, reflected at r = 0 with the field's parity"""
    import numpy as np
    s = r / h
    i = np.floor(s).astype(np.int64)
    i = np.minimum(i, f.size - 4)
    u = s - i
    out = np.zeros(r.size)
    for a in range(-2, 4):
        w = np.ones(r.size)
        for b in range(-2, 4):
            if b != a:
                w *= (u - b) / (a - b)
        k = i + a
        v = f[np.abs(k)]
        if odd:
            v = np.where(k < 0, -v, v)
        out += w * v
    return out


def engine():
    threads = int(opt("threads", "8"))
    if threads > 8:
        raise SystemExit("at most 8 threads")
    os.environ["NUMBA_NUM_THREADS"] = str(threads)
    below_normal()
    sys.path.insert(0, HERE)
    import ell_collapse_dd as ec
    return ec, threads


def start_data(np, init, meta):
    """(radii as decimals, double-double data (6, N), n = D - 2)"""
    cells = meta["cells"]
    s0 = np.zeros((6, init["Xh"].size))
    s0[2], s0[3], s0[4], s0[5] = init["Xh"], init["Xl"], init["Ph"], init["Pl"]
    r = [Decimal(i) / cells for i in range(s0.shape[1])]
    return r, s0, Decimal(meta["D"]) - 2


def constraint_errors(np, meta, init, a, alpha):
    n = min(meta["cells"] + 1, a.shape[1])  # x <= 1, or as far as the arrays go
    av = a[0, :n] + a[1, :n]
    cv = (alpha[0, :n] + alpha[1, :n]) / av
    return (float(np.abs(av - init["a_state"][:n]).max()),
            float(np.abs(cv - init["c_state"][:n] / meta["c00"]).max()))


def constraints():
    """the first test: a and alpha/a from the constraints against the state's a and c/c0, x <= 1"""
    import numpy as np
    ec, threads = engine()
    init = np.load(opt("init"))
    meta = json.loads(str(init["meta"]))
    r, s0, nd = start_data(np, init, meta)
    if MUTATE == "half":
        s0[2:6] *= 2
    got = {}
    ec.evolve_data(r, s0, nd, [], on_stop=lambda k, t, s, a, alpha, ray: got.update(v=constraint_errors(np, meta, init, a, alpha)))
    da, dc = got["v"]
    ok = da < 1e-5 and dc < 1e-4
    print(json.dumps(dict(cells=meta["cells"], cut=meta["cut"], mutate=MUTATE, max_da=da, max_dc=dc, passed=ok)))
    return 0 if ok else 1


def evolve():
    import numpy as np
    ec, threads = engine()
    t0 = time.time()
    init = np.load(opt("init"))
    meta = json.loads(str(init["meta"]))
    r, s0, nd = start_data(np, init, meta)
    cells, delta = meta["cells"], meta["delta"]
    h = 1.0 / cells
    n = s0.shape[1]
    x = np.arange(n) * h
    bump = float(opt("bump", "0"))
    if bump and opt("shape"):
        add_shape(np, s0, cells, meta["cut"], Decimal(opt("bump")), opt("shape"))
    elif bump:
        # in double-double: float64 rounding of the bump is grid noise that focusing amplifies past the response
        e, w = Decimal(opt("bump")), Decimal(str(BUMP_WIDTH))
        if opt("bump-bits") == "53":
            exact = lambda i, v: v + Decimal(float(bump * math.exp(-(i * h / BUMP_WIDTH) ** 2)))
        else:
            exact = lambda i, v: v + e * (-((Decimal(i) / cells / w) ** 2)).exp()
        decimal_map(s0, 4, np.nonzero(x < R_MAX)[0], exact)
    if MUTATE == "scale":
        decimal_map(s0, 4, range(n), lambda i, v: v * Decimal("1.01"))
    margin = int(opt("margin", str(MARGIN)))
    ray_k, xray, speed = 0, [], 1.0
    if opt("edge") is None:
        ray_k = int(opt("ray-k", str(RAY_K)))
        x0 = float(opt("x0", str(X0)))
        if x0:
            speed = speed_for(np, init["c_all"], delta, meta["j0"], ray_k, x0)
        xray = ray_x(np, init["c_all"], delta, meta["j0"], ray_k, speed)
        edge = xray[0]
        speed = float(opt("speed", str(speed)))  # another speed of the end; xray stays the region compared
    else:
        edge = float(opt("edge"))
    outside = float(opt("outside", "1"))
    ghosts = int(opt("ghosts", str(GHOSTS))) if edge > 0 else 0
    order = int(opt("ghost-order", "2"))
    if outside != 1:
        s0[2:6, x > edge] *= outside
    xs = np.arange(N_X + 1) / N_X1
    samples = np.full((K_END + 1, 4, N_X + 1), np.nan)
    errs, raw = {}, {}
    k_end = int(opt("kend", str(min(K_END, ray_k - 1) if ray_k else K_END)))

    def on_stop(k, t, s, a, alpha, ray):
        L = math.exp(-k * delta / 16)
        rr = xs * L
        av, al = a[0] + a[1], alpha[0] + alpha[1]
        in_ = rr <= ray if edge > 0 else rr <= x[-1] - 4 * h
        if k <= K_END:
            sample(k, t, s, a, alpha, ray, L, rr, in_, av, al)
        if k == 0:
            errs["da"], errs["dc"] = constraint_errors(np, meta, init, a, alpha)
        print(f"k {k} t {t:.9f} Pt0 {float(s[4, 0]):.9g} max a {float(av.max()):.6f} ray r {ray:.6f} x {ray / L:.5f} "
              f"cells {s.shape[1]} elapsed {time.time() - t0:.1f} s", flush=True)

    def sample(k, t, s, a, alpha, ray, L, rr, in_, av, al):
        samples[k, 0, in_] = L * lagrange6(s[2] + s[3], h, rr[in_], True)
        samples[k, 1, in_] = L * lagrange6(s[4] + s[5], h, rr[in_], False)
        samples[k, 2, in_] = lagrange6(av, h, rr[in_], False)
        samples[k, 3, in_] = lagrange6(al / av, h, rr[in_], False)
        if k in RAW_K:
            m = int(np.searchsorted(x, ray, side="right")) if edge > 0 else s.shape[1]
            raw[f"raw{k}"] = np.stack([s[2, :m], s[3, :m], s[4, :m], s[5, :m], a[0, :m], a[1, :m]])

    replay, plan = opt("replay"), None
    if replay:
        other = np.load(replay)
        om = json.loads(str(other["meta"]))
        if (om["cells"], om["edge"], om["margin"], om["ghosts"], om["order"]) != (cells, edge, margin, ghosts, order):
            raise SystemExit("--replay: the other run has another grid or end")
        plan = other["record"]
    stops = list(init["t_k"][1:k_end + 1])
    if k_end > K_END:
        tau0 = meta["j0"] * delta / (2 * meta["M"])
        stops += tau_times(init["c0"], delta, tau0, range(K_END + 1, k_end + 1))
    status, t, rec = ec.evolve_data(r, s0, nd, stops, on_stop=on_stop, edge=edge,
                                    margin=margin, ghosts=ghosts, speed=speed, order=order, replay=plan,
                                    max_steps=int(opt("max-steps", str(MAX_STEPS))))
    info = dict(meta, replay=os.path.basename(replay) if replay else "",
                shape=os.path.basename(opt("shape")) if opt("shape") else "", eps=bump, run_mutate=MUTATE, status=status, t_end=t, ray_k=ray_k, ray_x=xray, speed=speed, order=order,
                steps=int(rec.shape[0] - 1), threads=threads, edge=edge, margin=margin, ghosts=ghosts,
                outside=outside, ray_end=float(rec[-1, 6]), cells_end=int(rec[-1, 7]), wall=round(time.time() - t0, 1), da=errs["da"],
                dc=errs["dc"])
    np.savez(opt("out"), meta=json.dumps(info), t=rec[:, 0] + rec[:, 1], pt0=rec[:, 2] + rec[:, 3],
             record=rec, samples=samples, exact=init["exact"], t_k=init["t_k"], p1k=init["p1k"], **raw)
    print(json.dumps({k: info[k] for k in ("cells", "status", "t_end", "steps", "ray_end", "cells_end", "wall", "da",
                                           "dc")}))
    return 0 if status == 0 else 1


def decimal_map(s0, f, cells, fn):
    """the double-double rows f, f + 1 of s0 at the cells: fn(i, value) in 40 decimal digits"""
    with localcontext() as ctx:
        ctx.prec = 40
        for i in cells:
            v = fn(int(i), Decimal(float(s0[f, i])) + Decimal(float(s0[f + 1, i])))
            hi = float(v)
            s0[f, i], s0[f + 1, i] = hi, float(v - Decimal(hi))


def oldpath():
    """the Gaussian run through evolve() of the old file and of this one, compared bit for bit, and the same data through
    evolve_data()"""
    import importlib.util
    import numpy as np
    ec, threads = engine()
    spec = importlib.util.spec_from_file_location("ell_collapse_dd_old", opt("old"))
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)

    def go(mod, eps):
        r = mod.make_grid(2e-3, 0.05, 10.0)
        chi, X, Pt = mod.initial_data(r, 0.02)
        return r, mod.evolve(r, chi, X, Pt, 18.043653, 0, 0.0, 4.0, 0.3, eps, 0.9999, 0.01, 1e9, 0.1, 1e9, 0.0, 1,
                             None, 6.0, 1e-3 * 2e-3 * 0.3, 500, 0.0)

    _, a = go(old, 0.5)
    r, b = go(ec, 0.5000001 if MUTATE == "eps" else 0.5)
    same = a[0] == b[0] and a[1] == b[1] and a[2] == b[2] and a[3].tobytes() == b[3].tobytes()
    s0 = ec._LAST_ID[3]
    rd = ec._grid_dec(2e-3, 0.05, r.size - 1)
    st, t, rec = ec.evolve_data(rd, s0, Decimal(repr(18.043653)), [b[1]])
    # central's chi(0) at its t against the data path's record at the same step
    at = {v: i for i, v in enumerate(rec[:, 0])}
    hits = [(row, at[row[0]]) for row in b[3] if row[0] in at]
    data_same = sum(row[2] == rec[i, 4] + rec[i, 5] for row, i in hits)
    ok = same and len(hits) == len(b[3]) and data_same == len(hits)
    print(json.dumps(dict(mutate=MUTATE, status=a[0], t=a[1], central_rows=len(a[3]), evolve_bits_equal=bool(same),
                          data_path_rows_matched=len(hits), data_path_chi0_equal=int(data_same), passed=bool(ok))))
    return 0 if ok else 1


# ------------------------------------------------------------------ analysis

def fields(np, samples):
    """(p, m) on x_j from a snapshot's (L X, L Pt)"""
    x = np.arange(N_X + 1) / N_X1
    return np.stack([x * (samples[0] + samples[1]), x * (samples[0] - samples[1])])


def gauge_coefficients(np, d, exact_k, xc=1.0):
    """least-squares parts of d = (p, m) along d/dtau and x d/dx of the exact (p, m), x <= xc; by Gram-Schmidt"""
    j = int(xc * N_X1) + 1
    g = [exact_k[i, :2, :j].ravel() for i in (1, 2)]
    v = d[:, :j].ravel()
    n0 = math.sqrt(g[0] @ g[0])
    q0 = g[0] / n0
    o = q0 @ g[1]
    w = g[1] - o * q0
    n1 = math.sqrt(w @ w)
    c1 = (w / n1) @ v / n1
    c0 = (q0 @ v - o * c1) / n0
    return c0, c1


def rms(np, d, xc=1.0):
    """over the sample points x_j <= xc; nan where the run has none"""
    return float(np.sqrt(np.mean(d[:, :int(xc * N_X1) + 1] ** 2)))


def distance(np, run, k):
    """rms of (p, m) - (p, m exact) at sample k over the rms of exact (p, m), inside the ray"""
    meta, ex = run["meta"], run["exact"]
    d = fields(np, run["samples"][k]) - ex[k, 0, :2]
    xc = reach(meta, k)
    return rms(np, d, xc) / rms(np, ex[k, 0, :2], xc)


def projected(np, d, exact_k, xc=1.0):
    c0, c1 = gauge_coefficients(np, d, exact_k, xc)
    return d - c0 * exact_k[1, :2] - c1 * exact_k[2, :2]


def reach(meta, k):
    """how far in x the run is compared at sample k: just inside its ray, and no further than the cone"""
    return min(1.0, 0.99 * meta["ray_x"][k]) if meta.get("ray_k") else 1.0


def zeros(np, t, v):
    i = np.nonzero(np.sign(v[1:]) * np.sign(v[:-1]) < 0)[0]
    return [float(t[k] - v[k] * (t[k + 1] - t[k]) / (v[k + 1] - v[k])) for k in i]


def period(np, run):
    z = zeros(np, run["t"], run["pt0"])
    if len(z) < 3 or not z[2] - z[1] < z[1] - z[0]:
        return len(z), None
    return len(z), 2 * math.log((z[1] - z[0]) / (z[2] - z[1]))


# ------------------------------------------------------------------ numbers of Pt(0) that no gauge moves

def lagrange_at(ts, vs, x, deriv=False):
    """the polynomial through (ts, vs), or its derivative, at x"""
    out = 0.0
    n = len(ts)
    for i in range(n):
        others = [j for j in range(n) if j != i]
        den = 1.0
        for j in others:
            den *= ts[i] - ts[j]
        if deriv:
            num = sum(math.prod(x - ts[j] for j in others if j != q) for q in others)
        else:
            num = math.prod(x - ts[j] for j in others)
        out += vs[i] * num / den
    return out


def root(f, a, b):
    fa = f(a)
    for _ in range(80):
        m = 0.5 * (a + b)
        if (f(m) < 0) == (fa < 0):
            a = m
        else:
            b = m
    return 0.5 * (a + b)


def lobes(np, t, v):
    """[I_1, I_2] or [I_1, I_2, I_3], I_j = the extremum of Pt(0) between its zeros j and j + 1, times their distance: unchanged by a shift
    of T* and by a change of scale, equal and opposite from one lobe to the next on the solution; None without three
    zeros"""
    i = np.nonzero(np.sign(v[1:]) * np.sign(v[:-1]) < 0)[0]
    if len(i) < 3:
        return None
    z = [root(lambda x: lagrange_at(t[k - 1:k + 3] - t[k], v[k - 1:k + 3], x), 0.0, t[k + 1] - t[k]) + t[k]
         for k in i[:4]]
    out = []
    for j in range(len(z) - 1):
        a, b = i[j], i[j + 1]
        m = a + 1 + int(np.argmax(np.abs(v[a + 1:b + 1])))
        ts, vs = t[m - 2:m + 3] - t[m], v[m - 2:m + 3]
        x = root(lambda y: lagrange_at(ts, vs, y, True), ts[1], ts[3])
        out.append(float(lagrange_at(ts, vs, x) * (z[j + 1] - z[j])))
    return out


def lobes_k(np, t, v):
    """[K_1, K_2, ..] up to three, K_j the extremum of Pt(0) in lobe j times its distance from the zero before it: as
    I_j, unchanged by a shift of T* or a change of scale, and it needs no zero after the lobe"""
    ok = np.isfinite(v)
    t, v = t[ok], v[ok]
    i = np.nonzero(np.sign(v[1:]) * np.sign(v[:-1]) < 0)[0]
    out = []
    for j in range(min(3, len(i))):
        a = i[j]
        b = i[j + 1] if j + 1 < len(i) else len(v) - 1
        m = a + 1 + int(np.argmax(np.abs(v[a + 1:b + 1])))
        if m >= len(v) - 3:
            break  # still rising where the run ends
        z = root(lambda x: lagrange_at(t[a - 1:a + 3] - t[a], v[a - 1:a + 3], x), 0.0, t[a + 1] - t[a]) + t[a]
        ts, vs = t[m - 2:m + 3] - t[m], v[m - 2:m + 3]
        x = root(lambda y: lagrange_at(ts, vs, y, True), ts[1], ts[3])
        out.append(float(lagrange_at(ts, vs, x) * (t[m] + x - z)))
    return out


def central_history(np, p1, c0, delta, j0, dp1=None, n=4000, span=9 / 8):
    """(t, Pt(0)) of the state at n + 1 values of tau from tau0 over span Delta: Pt(0) = p1 e^(tau - tau0),
    dt = c0 e^-(tau - tau0) dtau. dp1(tau): a perturbation added to p1"""
    M = p1.size
    tau0 = j0 * delta / (2 * M)
    tau = tau0 + np.arange(n + 1) * (span * delta) / n
    c = np.fft.rfft(np.concatenate([p1, -p1])) / (2 * M)
    k = np.arange(c.size)
    w = np.where((k == 0) | (k == M), 1.0, 2.0)
    p = np.real(np.exp(2j * np.pi * np.outer(tau, k) / delta) @ (w * c))
    cc = np.fft.rfft(c0) / M
    kk = np.arange(cc.size)
    ww = np.where((kk == 0) | (2 * kk == M), 1.0, 2.0)
    nu = 4j * np.pi * kk / delta
    t = np.real((np.exp((nu - 1) * (tau - tau0)[:, None]) - 1) @ (ww * cc * np.exp(nu * tau0) / (nu - 1)))
    if dp1 is not None:
        p = p + dp1(tau, p)
    return t, p * np.exp(tau - tau0)


def planted():
    """the two estimators of the rate on a known answer: the state's central history plus a mode growing at
    1/GAMMA_REF, under a shift and a change of scale 1000 times larger. I_j over 9/8 Delta, K_j to the third lobe over
    25/16 Delta, as the long runs. --mutate=extremum leaves out the zero distance"""
    import numpy as np
    init = np.load(opt("init"))
    meta = json.loads(str(init["meta"]))
    p1, c0, delta, j0 = init["p1"], init["c0"], meta["delta"], meta["j0"]
    lam, eps, s, shift = 1 / GAMMA_REF, 1e-7, 1e-3, 1e-3  # at 1e-6 the third lobe is 0.14% from linear
    tau0 = j0 * delta / (2 * p1.size)
    want = -math.exp(lam * delta / 2)
    out, ok = dict(mutate=MUTATE, planted=want), True
    for name, estimator, span, n in (("I", lobes, 9 / 8, 4000), ("K", lobes_k, 25 / 16, 6000)):
        t, v = central_history(np, p1, c0, delta, j0, n=n, span=span)
        # a second wave of the state's own shape, so it changes sign over half a period as the mode does
        other = central_history(np, p1, c0, delta, (j0 + p1.size // 5) % (2 * p1.size), n=n, span=span)[1]
        tau = tau0 + np.arange(n + 1) * (span * delta) / n
        wave = other * np.exp(-(tau - tau0))
        t1, v1 = central_history(np, p1, c0, delta, j0, n=n, span=span,
                                 dp1=lambda tau, p: eps * np.exp(lam * (tau - tau0)) * wave)
        t2, v2 = (1 + s) * t1 + shift, v1 / (1 + s)
        base, pert = estimator(np, t, v), estimator(np, t2, v2)
        if MUTATE == "extremum":
            def height(t, v, count):
                i = np.nonzero(np.sign(v[1:]) * np.sign(v[:-1]) < 0)[0]
                ends = list(i[1:]) + [v.size - 1]
                return [float(v[a + 1:b + 1][np.argmax(np.abs(v[a + 1:b + 1]))]) for a, b in zip(i, ends)][:count]
            base, pert = height(t, v, len(base)), height(t2, v2, len(pert))
        d = [b - a for a, b in zip(base, pert)]
        ratios = [d[j + 1] / d[j] for j in range(len(d) - 1)]
        out[f"exact_{name}"] = estimator(np, *central_history(np, p1, c0, delta, j0, n=n, span=span))
        out[f"ratios_{name}"] = ratios
        ok = ok and len(ratios) == (1 if name == "I" else 2) and all(abs(q / want - 1) < 1e-3 for q in ratios)
    out["passed"] = bool(ok)
    print(json.dumps(out))
    return 0 if ok else 1


def load_run(np, path):
    d = np.load(path)
    run = {k: d[k] for k in d.files if k != "meta"}
    run["meta"] = json.loads(str(d["meta"]))
    return run


def inside_difference(np, A, B, k):
    """the largest |p_A - p_B|, |m_A - m_B| over the cells inside both rays at sample k, over all of them and over
    x <= 1, divided by the rms of the exact (p, m); and the largest |a_A - a_B|"""
    ra, rb = A[f"raw{k}"], B[f"raw{k}"]
    m = min(ra.shape[1], rb.shape[1])
    r = np.arange(m) / A["meta"]["cells"]
    L = math.exp(-k * A["meta"]["delta"] / 16)
    dX = (ra[0, :m] - rb[0, :m]) + (ra[1, :m] - rb[1, :m])
    dP = (ra[2, :m] - rb[2, :m]) + (ra[3, :m] - rb[3, :m])
    d = np.maximum(np.abs(r * (dX + dP)), np.abs(r * (dX - dP))) / rms(np, A["exact"][k, 0, :2])
    da = np.abs((ra[4, :m] - rb[4, :m]) + (ra[5, :m] - rb[5, :m]))
    return float(d.max()), float(d[r <= L].max()), float(da.max())


COLS = ["row", "cells", "edge", "ray_k", "speed", "margin", "ghosts", "order", "outside", "eps", "replay", "k", "status", "t_end",
        "steps",
        "wall_s", "max_da", "max_dc", "zeros", "Delta", "Delta_err", "dist_0", "dist_1", "dist_4", "dist_8", "dist_12", "dist_16",
        "err_max_6", "x_ray_16", "cells_16", "diff_all", "diff_cone", "diff_a", "factor_0_16", "rate_a", "rate_b", "gamma_a",
        "gamma_b", "gamma_err_a", "gamma_err_b", "growth_echo_a", "growth_echo_b", "sign_resid",
        "over_floor", "I_1", "I_2", "I_3", "dI_1", "dI_2", "dI_3", "lobe_ratio", "lobe_ratio_23", "K_1", "K_2",
        "K_3", "dK_1", "dK_2", "dK_3", "k_ratio", "k_ratio_23", "gamma_k", "gamma_k_23", "pass", "growth", "cos", "degree",
        "round_trip", "shape_diff", "growth_diff", "growth_im", "residual", "weight"]
DIST = ((0, "dist_0"), (1, "dist_1"), (4, "dist_4"), (8, "dist_8"), (12, "dist_12"), (16, "dist_16"))


def table():
    """data/near_start_control.csv from the runs <kind>_<cells>.npz of one folder"""
    import numpy as np
    folder = opt("dir")
    out = opt("out", CSV)
    kinds = ("in", "long", "lpow7", "lpow8", "wpow7", "wpow8", "lmode6", "lmode7", "lbump6", "self", "in17", "cubic", "slow", "indelta", "bump6", "bump7", "neg6", "mode6", "mode7", "modeneg6", "scale", "f64bump6", "f64bump7",
             "null", "nulldelta", "base", "cut2",
             "outer", "wide", "wide2", "full", "full2", "ex")
    names = sorted((f for f in os.listdir(folder) if f.endswith(".npz") and f.split("_")[0] in kinds),
                   key=lambda f: (kinds.index(f.split("_")[0]), int(f[:-4].split("_")[1])))
    runs = {f[:-4]: load_run(np, os.path.join(folder, f)) for f in names}
    rows = []

    def row(name, meta):
        r = {c: "" for c in COLS}
        r.update(row=name, cells=meta["cells"])
        return r

    for name, run in runs.items():
        meta = run["meta"]
        r = row(name, meta)
        n, D = period(np, run)
        if meta["status"]:
            D = None  # a run that blew up crosses zero in its noise
        r.update(edge=f"{meta.get('edge', 0.0):.6f}", ray_k=meta.get("ray_k", 0) or "", margin=meta.get("margin", ""),
                 speed=f"{meta.get('speed', 1.0):.6f}" if meta.get("edge", 0) else "", order=meta.get("order", ""),
                 ghosts=meta.get("ghosts", 0), outside=meta.get("outside", 1), eps=meta["eps"], replay=meta.get("replay", ""),
                 status=meta["status"],
                 t_end=f"{meta['t_end']:.6f}", steps=meta["steps"], wall_s=meta["wall"], max_da=f"{meta['da']:.3e}",
                 max_dc=f"{meta['dc']:.3e}", zeros=n, Delta="" if D is None else f"{D:.6f}",
                 Delta_err="" if D is None else f"{D / DELTA_REF - 1:+.5f}")
        for k, col in DIST:
            v = distance(np, run, k)
            if math.isfinite(v):
                r[col] = f"{v:.4e}"
        d6 = np.abs(fields(np, run["samples"][6]) - run["exact"][6, 0, :2])
        if np.isfinite(d6).any():
            r["err_max_6"] = f"{np.nanmax(d6):.4e}"
        if meta.get("ray_k"):
            x16 = meta["ray_x"][16]
            r.update(x_ray_16=f"{x16:.5f}", cells_16=int(x16 * math.exp(-meta["delta"]) * meta["cells"]))
        rows.append(r)

    # order of convergence of the distance between successive grids
    by_name = {r["row"]: r for r in rows}
    for r in list(rows):
        kind, cells = r["row"].split("_")
        coarse = f"{kind}_{int(cells) // 2}"
        if kind not in ("in", "indelta") or coarse not in by_name:
            continue
        o = row(f"order-{kind}_{cells}", dict(cells=int(cells)))
        for k, col in DIST[1:]:
            if r[col] and by_name[coarse][col]:
                o[col] = f"{math.log2(float(by_name[coarse][col]) / float(r[col])):.3f}"
        rows.append(o)

    # the truncation constant C of distance = (C / cells across L = T* - t)^2
    for r in list(rows):
        kind, cells = r["row"].split("_")
        if kind != "in":
            continue
        t = row(f"trunc-{kind}_{cells}", dict(cells=int(cells)))
        for k, col in DIST[1:]:
            if r[col]:
                t[col] = f"{math.sqrt(float(r[col])) * int(cells) * math.exp(-k * runs[r['row']]['meta']['delta'] / 16):.3f}"
        rows.append(t)

    # cell by cell, the runs that must agree
    for name, run in runs.items():
        kind, cells = name.split("_")
        other = dict(cut2="base", outer="base", wide2="wide", in17="in", cubic="in").get(kind)
        if other is None or f"{other}_{cells}" not in runs:
            continue
        A = runs[f"{other}_{cells}"]
        for k in RAW_K:
            if f"raw{k}" not in A or f"raw{k}" not in run:
                continue
            r = row(("ends" if kind in ("in17", "cubic") else "causal") + f"-{kind}_{cells}", run["meta"])
            dall, dcone, da = inside_difference(np, A, run, k)
            r.update(k=k, edge=f"{run['meta']['edge']:.6f}", outside=run["meta"].get("outside", 1),
                     diff_all=f"{dall:.3e}", diff_cone=f"{dcone:.3e}", diff_a=f"{da:.3e}")
            v = distance(np, A, k)
            r["dist_0"] = f"{v:.4e}" if math.isfinite(v) else ""
            rows.append(r)

    # the control replayed on itself: the same samples, or the replay is not the same scheme
    for name, run in runs.items():
        kind, cells = name.split("_")
        if kind == "self" and f"in_{cells}" in runs:
            d = np.abs(run["samples"] - runs[f"in_{cells}"]["samples"])
            r = row(f"replay-self_{cells}", run["meta"])
            r["diff_all"] = f"{np.nanmax(d):.3e}"
            rows.append(r)

    # growth of a perturbation: the run minus the unperturbed one on the same grid
    for name, run in runs.items():
        kind, cells = name.split("_")
        if kind not in ("bump6", "bump7", "neg6", "mode6", "mode7", "modeneg6", "scale", "f64bump6",
                        "f64bump7") or f"in_{cells}" not in runs:
            continue
        base = runs[f"in_{cells}"]
        meta, ex, delta = run["meta"], run["exact"], run["meta"]["delta"]
        d = {k: fields(np, run["samples"][k]) - fields(np, base["samples"][k]) for k in (0, 8, 9, 16, 17)}
        r = row(f"growth-{kind}_{cells}", meta)
        r.update(eps=meta["eps"], replay=meta.get("replay", ""))
        r["dist_0"] = f"{rms(np, d[0]) / rms(np, ex[0, 0, :2]):.4e}"

        def size(k, xc):
            return rms(np, projected(np, d[k], ex[k], xc), xc)

        for tag, k0 in (("a", 8), ("b", 9)):
            xc = reach(meta, k0 + 8)
            if not np.isfinite(d[k0 + 8][:, :int(xc * N_X1) + 1]).all():
                continue
            lam = math.log(size(k0 + 8, xc) / size(k0, xc)) / (delta / 2)
            r.update({"rate_" + tag: f"{lam:.6f}", "gamma_" + tag: f"{1 / lam:.6f}",
                      "gamma_err_" + tag: f"{1 / lam / GAMMA_REF - 1:+.5f}"})
        twin = runs.get(f"cubic_{cells}")  # a second run with no bump, for the noise floor
        if twin is not None and kind != "scale":
            least = math.inf
            for k in (8, 16):
                xc = reach(meta, 16)
                noise = fields(np, twin["samples"][k]) - fields(np, base["samples"][k])
                q = rms(np, projected(np, noise, ex[k], xc), xc)
                least = min(least, size(k, xc) / q if q else math.inf)
            r["over_floor"] = f"{least:.4g}"
        twin_of = dict(neg6="bump6", modeneg6="mode6").get(kind)
        if twin_of and f"{twin_of}_{cells}" in runs:  # the two signs cancel if the response is linear
            worst = 0.0
            for k in (8, 16):
                xc = reach(meta, 16)
                pos = fields(np, runs[f"{twin_of}_{cells}"]["samples"][k]) - fields(np, base["samples"][k])
                v = rms(np, projected(np, d[k] + pos, ex[k], xc), xc) / rms(np, projected(np, pos, ex[k], xc), xc)
                worst = max(worst, v)
            r["sign_resid"] = f"{worst:.3e}"
        xc = reach(meta, 16)
        if np.isfinite(d[16][:, :int(xc * N_X1) + 1]).all():
            r.update(factor_0_16=f"{size(16, xc) / size(0, xc):.5g}",
                     growth_echo_a=f"{math.exp(float(r['rate_a']) * delta):.4f}")
        rows.append(r)

    # the invariant numbers, and how a difference of two runs grows from the first to the second
    delta = next(iter(runs.values()))["meta"]["delta"]
    I = {n: None if run["meta"]["status"] else lobes(np, run["t"], run["pt0"])  # none from a run that blew up
         for n, run in runs.items() if n.split("_")[0] in ("in", "long", "indelta", "scale", "bump6", "bump7", "neg6", "mode6", "mode7", "modeneg6")}
    init = np.load(os.path.join(folder, f"init_{max(int(n.split('_')[1]) for n in I)}.npz"))
    r = row("lobes-exact", dict(cells=""))
    exact = lobes(np, *central_history(np, init["p1"], init["c0"], delta, json.loads(str(init["meta"]))["j0"]))
    r.update(I_1=f"{exact[0]:.9f}", I_2=f"{exact[1]:.9f}")
    rows.append(r)
    for name, v in I.items():
        kind, cells = name.split("_")
        r = row(f"lobes-{name}", dict(cells=int(cells)))
        if v:
            r.update({f"I_{j + 1}": f"{x:.9f}" for j, x in enumerate(v)})
        rows.append(r)
        grid_pair = kind in ("in", "long")  # one kind on two grids, the coarser one first
        other = f"{kind}_{int(cells) // 2}" if grid_pair else f"in_{cells}"
        if other not in I:
            continue
        r = row(f"rate-{name}", dict(cells=int(cells)))
        if v and I[other]:
            d = [I[other][j] - v[j] if grid_pair else v[j] - I[other][j] for j in range(min(len(v), len(I[other])))]
            lam = 2 * math.log(abs(d[1] / d[0])) / delta
            r.update(dI_1=f"{d[0]:.6e}", dI_2=f"{d[1]:.6e}", lobe_ratio=f"{d[1] / d[0]:.5f}", rate_a=f"{lam:.6f}",
                     gamma_a=f"{1 / lam:.6f}", gamma_err_a=f"{1 / lam / GAMMA_REF - 1:+.5f}",
                     growth_echo_a=f"{(d[1] / d[0]) ** 2:.3f}")
            if len(d) > 2:
                lam = 2 * math.log(abs(d[2] / d[1])) / delta
                r.update(dI_3=f"{d[2]:.6e}", lobe_ratio_23=f"{d[2] / d[1]:.5f}", rate_b=f"{lam:.6f}",
                         gamma_b=f"{1 / lam:.6f}", gamma_err_b=f"{1 / lam / GAMMA_REF - 1:+.5f}")
        rows.append(r)

    K = {n: lobes_k(np, run["t"], run["pt0"]) for n, run in runs.items()
         if n.split("_")[0] in ("in", "long", "lpow7", "lpow8", "wpow7", "wpow8", "lmode6", "lmode7", "lbump6")}
    for name, v in K.items():
        kind, cells = name.split("_")
        r = row(f"k-{name}", dict(cells=int(cells)))
        r.update({f"K_{j + 1}": f"{x:.9f}" for j, x in enumerate(v)})
        rows.append(r)
        pair = kind in ("in", "long")
        other = f"{kind}_{int(cells) // 2}" if pair else f"long_{cells}"
        if other not in K:
            continue
        d = [K[other][j] - v[j] if pair else v[j] - K[other][j] for j in range(min(len(v), len(K[other])))]
        r = row(f"krate-{name}", dict(cells=int(cells)))
        r.update({f"dK_{j + 1}": f"{x:.6e}" for j, x in enumerate(d)})
        for j, (ratio, gamma) in enumerate((("k_ratio", "gamma_k"), ("k_ratio_23", "gamma_k_23"))):
            if j + 1 < len(d):
                r[ratio] = f"{d[j + 1] / d[j]:.5f}"
                r[gamma] = f"{delta / (2 * math.log(abs(d[j + 1] / d[j]))):.6f}"
                r[("growth_echo_a", "growth_echo_b")[j]] = f"{(d[j + 1] / d[j]) ** 2:.3f}"
        a, b = runs[name], runs[other]
        if not pair and not a["meta"]["status"] and not b["meta"]["status"]:
            va, vb = lobes(np, a["t"], a["pt0"]), lobes(np, b["t"], b["pt0"])
            di = [va[j] - vb[j] for j in range(min(len(va), len(vb)))]
            r.update({f"dI_{j + 1}": f"{x:.6e}" for j, x in enumerate(di)})
            r["lobe_ratio"] = f"{di[1] / di[0]:.5f}"
            if len(di) > 2:
                r["lobe_ratio_23"] = f"{di[2] / di[1]:.5f}"
        rows.append(r)

    # power iteration: a row per pass (pass_<chain><n>_<cells>.npz), then the last shapes against chain A's
    x = np.arange(N_X1 + 1) / N_X1
    passes = {}
    for f in os.listdir(folder):
        m = re.fullmatch(r"pass_([A-Z])(\d+)_(\d+)\.npz", f)
        if m:
            z = np.load(os.path.join(folder, f))
            v = series(np, z, x)
            passes[m[1], int(m[3]), int(m[2])] = v / rms(np, v), json.loads(str(z["meta"]))
    for (chain, cells, n), (v, info) in sorted(passes.items()):
        r = row(f"pass-{chain}{n}_{cells}", dict(cells=cells))
        r.update({"pass": n}, eps=info["E"], growth=f"{info['growth']:.6f}", cos=f"{info['cos']:.6f}",
                 degree=info["degree"], round_trip=f"{info['round_trip']:.2e}", replay=info["run"], status=info["run_status"])
        if (chain, cells, n - 1) in passes:
            u = passes[chain, cells, n - 1][0]
            r["shape_diff"] = f"{min(rms(np, v - u), rms(np, v + u)):.3e}"  # a shape's sign is free
        rows.append(r)
    last = {(c, g): passes[c, g, max(n for cc, gg, n in passes if (cc, gg) == (c, g))] for c, g, _ in passes}
    for name, key in (("starts", ("B", 4096)), ("grids", ("D", 8192)), ("sizes", ("C", 4096))):
        if key in last and ("A", 4096) in last:
            (a, ia), (b, ib) = last["A", 4096], last[key]
            r = row(f"last-{name}", dict(cells=key[1]))
            r.update(shape_diff=f"{min(rms(np, a - b), rms(np, a + b)):.3e}", growth_diff=f"{ib['growth'] / ia['growth'] - 1:+.3e}")
            rows.append(r)

    for cells in (2048, 4096, 8192):
        if not os.path.exists(os.path.join(folder, f"runbas_q0_{cells}.npz")):
            continue
        for (weight, N), pairs in galerkin(np, folder, cells).items():
            for n, (g, res) in enumerate(pairs[:4 if weight == "flat" else 1]):
                r = row(f"matrix{n + 1}-{N}-{weight}_{cells}", dict(cells=cells))
                r.update(degree=N, weight=weight, growth=f"{g.real:.6f}", growth_im=f"{g.imag:.6f}",
                         residual=f"{res:.2e}")
                rows.append(r)
    for f in sorted(os.listdir(folder)):
        m = re.fullmatch(r"eignext_(\d+)_(\d+)\.npz", f)
        if m:
            info = json.loads(str(np.load(os.path.join(folder, f))["meta"]))
            r = row(f"eig-{m[1]}_{m[2]}", dict(cells=int(m[2])))
            r.update(growth=f"{info['growth']:.6f}", cos=f"{info['cos']:.8f}", round_trip=f"{info['round_trip']:.2e}")
            rows.append(r)

    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", out, len(rows), "rows")
    return 0


def growth_bars(rows, pair, bad):
    """the bump's response is linear (two sizes and two signs, to 5%) and the same on two grids. Its rate is printed,
    with how far it stands above the difference of two runs with no bump; no rate is read from it unless it does"""
    grids = sorted(int(n.split("_")[1]) for n in rows if n.startswith(f"growth-{pair[0]}_"))
    if len([g for g in grids if g >= 4096]) < 2:
        bad(f"{pair[0]}: not on two grids")
    rate = {}
    for g in grids:
        a, b = rows[f"growth-{pair[0]}_{g}"], rows.get(f"growth-{pair[1]}_{g}")
        if not (b and a["rate_a"] and b["rate_a"]):
            bad(f"{g} cells: no rate")
            continue
        rate[g] = float(a["rate_a"])
        q = math.exp((float(a["rate_a"]) - float(b["rate_a"])) * DELTA_REF / 2)
        floor = float(a["over_floor"] or "0")
        print(f"{g} cells: growth per echo {a['growth_echo_a']} at 1e-6 and {b['growth_echo_a']} at 1e-7 (the mode: "
              f"{math.exp(DELTA_REF / GAMMA_REF):.2f}); over half an echo their ratio is {q:.4f} (bar 1 +- {LINEAR:g}); "
              f"over the floor {floor:.3g} ({'above' if floor >= FLOOR else 'under'} {FLOOR:g}); rate {a['rate_a']} "
              f"and {a['rate_b']}")
        if not abs(q - 1) <= LINEAR:
            bad(f"{g} cells: not linear in the size")
        if pair[0] == "bump6":
            n = rows.get(f"growth-neg6_{g}")
            print(f"{g} cells: the two signs leave {n['sign_resid'] if n else 'none'} of either (bar {LINEAR:g})")
            if not (n and float(n["sign_resid"]) <= LINEAR):
                bad(f"{g} cells: the sign does not flip")
    if 4096 in rate and 8192 in rate:
        q = rate[8192] / rate[4096]
        print(f"rate on 8192 cells over 4096: {q:.4f} (bar 1 +- {LINEAR:g})")
        if not abs(q - 1) <= LINEAR:
            bad("the two grids disagree")


def shape_bars(rows, bad):
    """the response to the mode's shape, lobe by lobe: linear in its size and the same on two grids, both to 5%"""
    got = {}
    for g in (4096, 8192):
        a, b = rows.get(f"krate-lmode6_{g}"), rows.get(f"krate-lmode7_{g}")
        if not (a and b and a["dK_3"] and b["dK_3"]):
            bad(f"mode shape, {g} cells: not run to the third lobe")
            continue
        got[g] = [float(a[f"dK_{j}"]) for j in (1, 2, 3)]
        small = 1e-6 if MUTATE == "size" else 1e-7
        q = [got[g][j] / float(b[f"dK_{j + 1}"]) / (1e-6 / small) for j in range(3)]
        print(f"mode shape, {g} cells: dK at 1e-6 {' '.join(f'{v:+.4e}' for v in got[g])}; over 1e-7's, per unit "
              f"size: {' '.join(f'{v:.4f}' for v in q)} (bar 1 +- {LINEAR:g})")
        if not all(abs(v - 1) <= LINEAR for v in q):
            bad(f"mode shape, {g} cells: not linear in the size")
    if len(got) == 2:
        q = [got[8192][j] / got[4096][j] for j in range(3)]
        print(f"mode shape, 8192 cells over 4096: {' '.join(f'{v:.4f}' for v in q)} (bar 1 +- {LINEAR:g})")
        if not all(abs(v - 1) <= LINEAR for v in q):
            bad("mode shape: the two grids disagree")


def rate_bars(rows, bad):
    """gamma within 1% from every measurement of the lobe-to-lobe ratio on two grids: I_j and K_j of the grid
    differences, and the replayed perturbations from the second lobe to the third. --mutate=ionly keeps only I_j"""
    sources = [("I, grid difference", "rate-in_{}", "lobe_ratio", "gamma_a")]
    if MUTATE != "ionly":
        sources += [("K, grid difference", "krate-in_{}", "k_ratio", "gamma_k"),
                    ("K, grid difference, lobes 2 to 3", "krate-long_{}", "k_ratio_23", "gamma_k_23"),
                    ("K, mode shape, lobes 2 to 3", "krate-lmode6_{}", "k_ratio_23", "gamma_k_23"),
                    ("K, bump, lobes 2 to 3", "krate-lbump6_{}", "k_ratio_23", "gamma_k_23")]
    mode = -math.exp(DELTA_REF / GAMMA_REF / 2)
    for label, name, ratio, gamma in sources:
        have = [(g, rows[name.format(g)]) for g in (4096, 8192) if rows.get(name.format(g), {}).get(gamma)]
        if not have:
            bad(f"{label}: not run")
        for g, r in have:
            off = float(r[gamma]) / GAMMA_REF - 1
            print(f"{label}, {g} cells: ratio {r[ratio]} (the mode: {mode:.4f}), gamma {r[gamma]}, {off:+.2%} of "
                  f"{GAMMA_REF} (bar +- {TOL:.0%})")
            if not (float(r[ratio]) < 0 and abs(off) <= TOL):
                bad(f"{label}, {g} cells: rate missed")


def power_bars(rows, bad):
    """power iteration: chains A (the mode-shaped guess) and B (the bump) on 4096 cells end within 1% of
    -e^(Delta/(2 gamma)) and at the same shape (1% rms); D on 8192 cells and C at a tenth of the size agree with A to 1%.
    --mutate=noturn puts a pass with the sign not turned in A's place, --mutate=noproj asks the chain without the
    projection to be within 1% at the pass from which B stays there"""
    mode = -math.exp(DELTA_REF / GAMMA_REF / 2)

    def history(chain, cells):
        out = []
        while f"pass-{chain}{len(out) + 1}_{cells}" in rows:
            out.append(float(rows[f"pass-{chain}{len(out) + 1}_{cells}"]["growth"]))
        return out

    def settled(h):
        return next((n + 1 for n in range(len(h)) if all(abs(g / mode - 1) <= TOL for g in h[n:])), None)

    for chain, cells in (("A", 4096), ("B", 4096), ("C", 4096), ("D", 8192), ("N", 4096)):
        h = history(chain, cells)
        print(f"chain {chain}, {cells} cells, growth per pass: {' '.join(f'{g:.4f}' for g in h)}; within 1% of "
              f"{mode:.4f} from pass {settled(h)}")
        if chain == "N":
            continue
        if not h:
            bad(f"chain {chain}: not run")
            continue
        g = h[-1]
        if chain == "A" and MUTATE == "noturn":
            turned = [r for n, r in rows.items() if n.startswith("pass-T")]
            g = float(turned[0]["growth"]) if turned else math.nan
            print(f"the last pass of A with the sign not turned: growth {g:.4f}")
        if not abs(g / mode - 1) <= TOL:
            bad(f"chain {chain}: the last growth, {g:.4f}, is not within 1% of {mode:.4f}")
        worst = max(float(rows[f"pass-{chain}{n + 1}_{cells}"]["round_trip"]) for n in range(len(h)))
        if not worst <= ROUND_TRIP:
            bad(f"chain {chain}: the fit's round trip, {worst:.1e}, is over {ROUND_TRIP:g}")
    for name, label in (("starts", "the two starts"), ("grids", "4096 and 8192 cells"), ("sizes", "E 1e-6 and 1e-7")):
        r = rows.get(f"last-{name}")
        if not r:
            bad(f"{label}: not compared")
            continue
        d, g = float(r["shape_diff"]), float(r["growth_diff"])
        print(f"{label}: last shapes differ by {d:.3e} rms, growth by {g:+.3e} (bar {TOL:g})")
        if not (d <= TOL and abs(g) <= TOL):
            bad(f"{label} disagree")
    if MUTATE == "noproj":
        at, h = settled(history("B", 4096)), history("N", 4096)
        if at is None or len(h) < at:
            bad("no pass to compare")
        elif not abs(h[at - 1] / mode - 1) <= TOL:
            bad(f"without the projection, pass {at} gives {h[at - 1]:.4f}: not yet within 1%")


WEIGHTS = {"flat": lambda x: 1 + 0 * x, "x2": lambda x: x**2, "x6": lambda x: x**6, "x12": lambda x: x**12,
           "x18": lambda x: x**18, "1-x2": lambda x: 1 - x**2, "1-x2/2": lambda x: 1 - x**2 / 2}


def basis():
    """basis_<q|r><k>.npz in --dir, k = 0..--degree: X = x T_k(u) (q) or Pt = T_k(u) (r), u = 2 (x/1.25)^2 - 1, faded
    out over --cut=1.1,1.25"""
    import numpy as np
    top = int(opt("degree", "12"))
    info = json.dumps(dict(x_max=BASIS_X, cut=list(POWER_CUT)))
    for fam in "qr":
        for k in range(top + 1):
            z = dict(q=np.zeros(top + 1), r=np.zeros(top + 1))
            z[fam][k] = 1.0
            np.savez(os.path.join(opt("dir"), f"basis_{fam}{k}.npz"), meta=info, **z)
    return 0


def basis_images(np, folder, cells, project=True):
    """per basis function its shape V at tau0 and its image W half a period later with the sign turned, x <= 1, both
    with the symmetry directions taken out (project); from the runs runbas_<q|r><k>_<cells>.npz"""
    C = load_run(np, os.path.join(folder, f"ctrlpw_{cells}.npz"))
    x = np.arange(N_X + 1) / N_X1
    V, W = {}, {}
    for fam in "qr":
        for k in range(99):
            path = os.path.join(folder, f"runbas_{fam}{k}_{cells}.npz")
            if not os.path.exists(path):
                break
            run = load_run(np, path)
            v = series(np, np.load(os.path.join(folder, f"basis_{fam}{k}.npz")), x)
            d = fields(np, (run["samples"][8] - C["samples"][8])[:2]) / run["meta"]["eps"]
            d = np.where(np.isfinite(d), d, 0.0)
            V[fam, k] = (projected(np, v, C["exact"][0]) if project else v)[:, :N_X1 + 1]
            W[fam, k] = -(projected(np, d, C["exact"][8]) if project else d)[:, :N_X1 + 1]
    return V, W


def pass_matrix(np, V, W, N, w):
    """least squares of T v = e v on the degree-N shapes with weight w^2: the eigenvalues e of minus the pass map,
    largest first, their residuals, and their coefficient vectors"""
    keys = [(fam, k) for fam in "qr" for k in range(N + 1)]
    U, sv, Vt = np.linalg.svd(np.array([(V[k] * w).ravel() for k in keys]).T, full_matrices=False)
    keep = sv > 1e-9 * sv[0]
    back = Vt[keep].T / sv[keep]
    TU = np.array([(W[k] * w).ravel() for k in keys]).T @ back
    e, Y = np.linalg.eig(U[:, keep].T @ TU)
    order = np.argsort(-np.abs(e))
    res = [float(np.linalg.norm(TU @ Y[:, i] - e[i] * (U[:, keep] @ Y[:, i])) / abs(e[i])) for i in order]
    return e[order], res, back @ Y[:, order]


def eig():
    """eig_<N>_<cells>.npz in --dir: the eigenvector of the largest eigenvalue of the flat-weight pass matrix at degree
    --degree, as a shape file of unit rms over x <= 1; --weight=W (WEIGHTS) writes eig_<N>-<W>_<cells>.npz"""
    import numpy as np
    folder, cells, N = opt("dir"), int(opt("cells")), int(opt("degree"))
    weight = opt("weight", "flat")
    V, W = basis_images(np, folder, cells)
    e, _, c = pass_matrix(np, V, W, N, np.sqrt(WEIGHTS[weight](np.arange(N_X1 + 1) / N_X1)))
    c = c[:, 0].real
    keys = [(fam, k) for fam in "qr" for k in range(N + 1)]
    c = c / np.sqrt(np.mean((np.array([V[k].ravel() for k in keys]).T @ c) ** 2))
    top = max(k for _, k in V)
    q, r = np.zeros(top + 1), np.zeros(top + 1)
    q[:N + 1], r[:N + 1] = c[:N + 1], c[N + 1:]
    name = f"eig_{N}_{cells}.npz" if weight == "flat" else f"eig_{N}-{weight}_{cells}.npz"
    np.savez(os.path.join(folder, name), meta=json.dumps(dict(x_max=BASIS_X, cut=list(POWER_CUT))),
             q=q, r=r)
    print(json.dumps(dict(degree=N, cells=cells, weight=weight, growth=float(-e[0].real))))
    return 0


def galerkin(np, folder, cells):
    """the pass map on the polynomials of degree N in x^2 (basis_images): per N and weight of the least squares on x <= 1
    the eigenvalues of the matrix, as growth per pass (the mode gives -e^(lambda Delta/2)), and each one's residual
    |T v - e v| / |e v| in that weight"""
    x = np.arange(N_X1 + 1) / N_X1
    V, W = basis_images(np, folder, cells)
    top = min(max((k for f, k in V if f == fam), default=-1) for fam in "qr")
    out = {}
    for name, weight in WEIGHTS.items():
        w = np.sqrt(weight(x))
        for N in range(4, top + 1):
            e, res, _ = pass_matrix(np, V, W, N, w)
            out[name, N] = [(complex(-g), q) for g, q in zip(e, res)]
    return out


SPECTRUM_N, SPECTRUM_W, SPECTRUM_CELLS = (7, 8, 9, 10), ("flat", "x6"), (4096, 8192)
ALL_N = range(7, 14)
# (pass amplitude, "scaled" where each basis function has its own; degrees): the range read first, and the range the symmetry misfits ask for (degree_range) with the
# first one again at the same amplitude. Each is judged by the same rules on its own rows
RANGES = (("1e-06", SPECTRUM_N), ("scaled", (10, 11, 12, 13)), ("scaled", SPECTRUM_N))
SPECTRUM_COLS = ["solution", "matrix", "cells", "N", "weight", "mu_re", "mu_im", "lambda_re", "lambda_im", "mark",
                 "overlap_scale", "overlap_T", "coef_T", "coef_scale", "share", "residual", "cond",
                 "dist_4", "dist_8", "dist_12", "dist_16", "x_end_8", "status",
                 "plant_mu", "shape", "lambda_im_next", "norm_ratio", "median_ratio", "amplitude", "from_k", "mark_high"]
# (matrix, its two grids, its planted matrix): "c*" is (4 M_c - M_c/2) / 3, entry by entry
LEVELS = (("deflated", (4096, 8192), "planted"), ("extrapolated", ("4096*", "8192*"), "planted*"))
ORDER_BAND = (3.0, 5.0)  # |M4096 - M2048| / |M8192 - M4096|; second order gives 4
# the sensitivity test: (q, r) of the planted shape as functions of x^2, and the planted eigenvalues. The pass map
# does not amplify these shapes (|L g| / |g| < 0.5), so the rank-one term is the added mode and not a change of the rest
PLANT_SHAPES = dict(gauss=(lambda z: math.exp(-2 * z), lambda z: (1 - 2 * z) * math.exp(-2 * z)),
                    narrow=(lambda z: math.exp(-4 * z), lambda z: math.exp(-4 * z)),
                    qonly=(lambda z: math.exp(-2 * z), lambda z: 0.0))
PLANT_MU, PLANT_DEG = (-1.5, -2.0, -3.0, -4.0, -6.0, -10.0, -20.0, -40.0), 10
GAUGE_DEG = 18


def gauge_share(np, C):
    """alpha of the scale direction d/dtau + alpha (d/dtau + x d/dx). The run's time is central proper time, dt =
    c0(tau) e^-(tau - tau0) dtau, so t* - t = h(tau) e^-(tau - tau0) with h not c0: scaling t* - t and r alike moves
    (tau, x) by h/c0 in tau and h/c0 - 1 in ln x. At tau0, h = t* = t_8 / (1 - e^(-Delta/2))"""
    m = C["meta"]
    return float(C["t_k"][8] / (1 - np.exp(-m["delta"] / 2)) / m["c00"] - 1)


def gauge_dirs(np, C):
    """the two symmetry directions of the exact fields at tau0, (p, m) at x_j: T, the shift of t*, along d/dtau + x d/dx,
    and scale, the change of scale about t*"""
    ex = C["exact"][0]
    T = (ex[1] + ex[2])[:2]
    share = gauge_share(np, C)
    return dict(T=T, scale=ex[1][:2] + share * T)


def gauge():
    """gauge --control=ctrlpw_N.npz --dir=OUT: gauge_<T|scale>.npz, the two symmetry directions as shape files, fitted
    over x <= 1.25, to run like a basis function (run_gauge_<T|scale>_<cells>.npz)"""
    import numpy as np
    C = load_run(np, opt("control"))
    x = np.arange(1, N_X + 1) / N_X1
    V = np.polynomial.chebyshev.chebvander(2 * (x / BASIS_X) ** 2 - 1, GAUGE_DEG)
    out = {}
    for name, g in gauge_dirs(np, C).items():
        g = g / np.abs(g[:, :N_X1 + 1]).max()
        p, m = g[0, 1:], g[1, 1:]
        q = np.linalg.lstsq(V, (p + m) / (2 * x**2), rcond=None)[0]
        r = np.linalg.lstsq(V, (p - m) / (2 * x), rcond=None)[0]
        info = json.dumps(dict(x_max=BASIS_X, cut=list(POWER_CUT)))
        np.savez(os.path.join(opt("dir"), f"gauge_{name}.npz"), meta=info, q=q, r=r)
        fit = series(np, dict(q=q, r=r, meta=info), np.concatenate([[0.0], x]))
        out[name] = float(np.abs(fit - g)[:, :N_X1 + 1].max())
    print(json.dumps(dict(fit_misses=out)))
    return 0


def spectrum_row(np, solution, matrix, cells, mu, delta, **more):
    """one eigenvalue mu of the pass map (the perturbation half a period later over the one at tau0, as functions of x):
    lambda = ln(-mu) / (Delta/2) on the principal branch. The fields change sign over half a period, so a real mu < 0 is
    a real lambda and a real mu > 0 has Im lambda = 2 pi / Delta"""
    mu = complex(mu.real, mu.imag + 0.0)
    lam = cmath.log(complex(-mu.real, 0.0 - mu.imag)) / (delta / 2)
    other = lam.imag + (4 * math.pi / delta) * (-1 if lam.imag > 0 else 1)  # the neighbor branch of ln(-mu)
    row = dict(solution=solution, matrix=matrix, cells=cells, mu_re=f"{mu.real:.6f}", mu_im=f"{mu.imag:.6f}",
               lambda_re=f"{lam.real:.6f}", lambda_im=f"{lam.imag:.6f}", lambda_im_next=f"{other:.6f}")
    row.update(more)
    return row


def symmetry_rows(np, C, folder, cells, solution):
    """the 2 x 2 block of the pass map on the symmetry directions, from the direct runs of the two: each comes back as a
    combination of the two (half a period on they are minus themselves). The eigenvector nearer the direction d/dtau + x
    d/dx is marked T, the other scale"""
    paths = {n: os.path.join(folder, f"run_gauge_{n}_{cells}.npz") for n in ("T", "scale")}
    if not all(os.path.exists(v) for v in paths.values()):
        return []
    x = np.arange(N_X + 1) / N_X1
    J = N_X1 + 1
    dirs = gauge_dirs(np, C)
    A = np.array([dirs[n][:, :J].ravel() for n in ("T", "scale")]).T
    before, after, out = [], [], []
    for name in ("T", "scale"):
        run = load_run(np, paths[name])
        v = series(np, np.load(os.path.join(folder, f"gauge_{name}.npz")), x)[:, :J].ravel()
        d = fields(np, (run["samples"][8] - C["samples"][8])[:2])[:, :J].ravel() / run["meta"]["eps"]
        before.append(np.linalg.lstsq(A, v, rcond=None)[0])
        after.append(np.linalg.lstsq(A, d, rcond=None)[0])
        out.append(np.linalg.norm(A @ after[-1] - d) / np.linalg.norm(d))
    M = np.array(after).T @ np.linalg.inv(np.array(before).T)
    e, Y = np.linalg.eig(M)
    share = [abs(Y[0, i]) / np.linalg.norm(Y[:, i]) for i in range(2)]
    rows = []
    for i in range(2):
        v = A @ Y[:, i]
        over = [float(abs(np.vdot(dirs[n][:, :J].ravel(), v)) / (np.linalg.norm(dirs[n][:, :J]) * np.linalg.norm(v)))
                for n in ("scale", "T")]
        big = Y[np.argmax(np.abs(Y[:, i])), i]
        rows.append(spectrum_row(np, solution, "symmetry", cells, e[i], C["meta"]["delta"], share=f"{gauge_share(np, C):.5f}",
                                 mark="T" if share[i] == max(share) else "scale", overlap_scale=f"{over[0]:.5f}",
                                 overlap_T=f"{over[1]:.5f}", coef_T=f"{(Y[0, i] / big).real:.5f}",
                                 coef_scale=f"{(Y[1, i] / big).real:.5f}", residual=f"{max(out):.2e}"))
    return rows


def planted_images(np, V, W, Wother, shape, mu):
    """the images with a rank-one term that gives the shape g the eigenvalue mu: L' = L + (mu g - L g) l, l the part
    along g over x <= 1, L g taken from the other grid's images, so that this grid's error on g stays in L'"""
    keys = [(fam, k) for fam in "qr" for k in range(PLANT_DEG + 1)]
    u_of = lambda f: (lambda u: np.array([f(BASIS_X**2 * (t + 1) / 2) for t in u]))
    a = np.concatenate([np.polynomial.chebyshev.chebinterpolate(u_of(f), PLANT_DEG) for f in PLANT_SHAPES[shape]])
    g = sum(c * V[k] for c, k in zip(a, keys))
    Lg = -sum(c * Wother[k] for c, k in zip(a, keys))
    if not np.linalg.norm(Lg) < 0.5 * np.linalg.norm(g):
        raise SystemExit(f"planted: the pass map amplifies the shape {shape}: {np.linalg.norm(Lg) / np.linalg.norm(g):.2f}")
    return {k: W[k] - (mu * g - Lg) * (np.vdot(g, V[k]) / np.vdot(g, g)) for k in W}


def level_images(np, folder, level, project=True):
    """basis_images on level cells, or for "c*" the images extrapolated from c/2 and c, on the shapes of c; None where
    the runs are not there"""
    cells = int(str(level).rstrip("*"))
    need = [cells, cells // 2] if str(level).endswith("*") else [cells]
    if not all(os.path.exists(os.path.join(folder, f"runbas_q0_{c}.npz")) for c in need):
        return None
    V, W = basis_images(np, folder, cells, project)
    if len(need) > 1:
        Wc = basis_images(np, folder, cells // 2, project)[1]
        V = {k: v for k, v in V.items() if k in Wc}
        W = {k: (4 * W[k] - Wc[k]) / 3 for k in V}
    return V, W


def order_rows(np, folder, solution):
    """the pass matrix's order in the grid, per degree and weight: |M4096 - M2048| / |M8192 - M4096| and the median of the
    entries' ratios, M the matrix on the basis' coefficients"""
    got = {c: level_images(np, folder, c) for c in (2048, 4096, 8192)}
    if not all(got.values()):
        return []
    x = np.arange(N_X1 + 1) / N_X1
    rows = []
    for N in ALL_N:
        keys = [(fam, k) for fam in "qr" for k in range(N + 1)]
        if not all(k in W for _, W in got.values() for k in keys):
            continue
        for weight in SPECTRUM_W:
            w = np.sqrt(WEIGHTS[weight](x))
            B = np.array([(got[8192][0][k] * w).ravel() for k in keys]).T
            M = {c: np.linalg.lstsq(B, np.array([(W[k] * w).ravel() for k in keys]).T, rcond=None)[0]
                 for c, (_, W) in got.items()}
            a, b = M[4096] - M[2048], M[8192] - M[4096]
            rows.append(dict(solution=solution, matrix="order", cells="2048/4096/8192", N=N, weight=weight,
                             norm_ratio=f"{np.linalg.norm(a) / np.linalg.norm(b):.3f}",
                             median_ratio=f"{np.median(a / b):.3f}"))
    return rows


def spectrum_rows(np, folder, gauges, solution):
    """every eigenvalue of the pass map with Re lambda > RE_LAMBDA: the matrix with the symmetry directions taken out
    (deflated; exact, since the map keeps their span), the matrix with them left in (full), their own 2 x 2 block, and,
    where order_rows finds second order, the matrix extrapolated to no grid spacing (extrapolated)"""
    x = np.arange(N_X1 + 1) / N_X1
    eps = amplitude(np, folder)
    rows = order_rows(np, folder, solution)
    second = bool(rows) and all(ORDER_BAND[0] <= float(r[c]) <= ORDER_BAND[1]
                                for r in rows for c in ("norm_ratio", "median_ratio"))
    print(f"solution {solution}: second order in the grid {second}")
    for cells in SPECTRUM_CELLS:
        if not os.path.exists(os.path.join(folder, f"runbas_q0_{cells}.npz")):
            continue
        C = load_run(np, os.path.join(folder, f"ctrlpw_{cells}.npz"))
        delta = C["meta"]["delta"]
        dirs = [d[:, :N_X1 + 1].ravel() for d in gauge_dirs(np, C).values()]
        cases = [("deflated", cells, {}), ("full", cells, {})]
        if second:
            cases += [("extrapolated", f"{cells}*", {})]
        if solution == 1:  # the sensitivity test
            plants = [dict(shape=shape, plant_mu=mu) for shape in PLANT_SHAPES for mu in PLANT_MU]
            cases += [("planted", cells, plant) for plant in plants]
            if second and cells == SPECTRUM_CELLS[-1]:
                cases += [("planted*", f"{cells}*", plant) for plant in plants]
        for matrix, level, plant in cases:
            got = level_images(np, folder, level, project=matrix != "full")
            if not got:
                continue
            V, W = got
            if plant:  # L g from the other grid, so that this grid's error on g stays in the planted matrix
                other = f"{sum(SPECTRUM_CELLS) - cells}" + ("*" if matrix == "planted*" else "")
                W = planted_images(np, V, W, level_images(np, folder, other)[1], plant["shape"], plant["plant_mu"])
            for N in ALL_N:
                keys = [(fam, k) for fam in "qr" for k in range(N + 1)]
                if not all(k in V for k in keys):
                    continue
                B = np.array([V[k].ravel() for k in keys]).T
                for weight in SPECTRUM_W:
                    w = np.sqrt(WEIGHTS[weight](x))
                    e, res, c = pass_matrix(np, V, W, N, w)
                    cond = float(np.linalg.cond(np.array([(V[k] * w).ravel() for k in keys]).T))
                    for g, q, vec in zip(e, res, c.T):
                        v = B @ vec
                        over = [float(abs(np.vdot(d, v)) / (np.linalg.norm(d) * np.linalg.norm(v))) for d in dirs]
                        row = spectrum_row(np, solution, matrix, level, -g, delta, N=N, weight=weight,
                                           overlap_T=f"{over[0]:.5f}", overlap_scale=f"{over[1]:.5f}",
                                           residual=f"{q:.2e}", cond=f"{cond:.1e}", **plant)
                        if float(row["lambda_re"]) > RE_LAMBDA:
                            rows.append(row)
        rows += symmetry_rows(np, C, gauges, cells, solution)
    for r in rows:
        if r["matrix"] != "symmetry":
            r["amplitude"] = eps
    return rows


def mode_shape():
    """mode --dir=RUNS --mu=RE[,IM] --out=m1.npz [--level=8192*] [--degree=8] [--weight=x6]: the pass matrix's eigenvector
    with the eigenvalue nearest mu, as a shape file for evolve --shape, of unit rms over x <= 1. A complex pair gives the
    real part as --out and the imaginary part beside it (..._im.npz), with one common scale"""
    import numpy as np
    level, N, weight = opt("level", "8192*"), int(opt("degree", "8")), opt("weight", "x6")
    want = complex(*(float(v) for v in opt("mu").split(",")))
    V, W = level_images(np, opt("dir"), level)
    x = np.arange(N_X1 + 1) / N_X1
    e, _, c = pass_matrix(np, V, W, N, np.sqrt(WEIGHTS[weight](x)))
    i = int(np.argmin(np.abs(-e - want)))
    keys = [(fam, k) for fam in "qr" for k in range(N + 1)]
    B = np.array([V[k].ravel() for k in keys]).T
    vec = c[:, i] * np.exp(-1j * np.angle(c[np.argmax(np.abs(c[:, i])), i]))
    vec = vec / np.sqrt(np.mean(np.abs(B @ vec) ** 2))
    parts = [(opt("out"), vec.real)]
    if abs(e[i].imag) > 1e-9:
        parts.append((opt("out").replace(".npz", "_im.npz"), vec.imag))
    top = max(k for _, k in V)
    for path, part in parts:
        q, r = np.zeros(top + 1), np.zeros(top + 1)
        q[:N + 1], r[:N + 1] = part[:N + 1], part[N + 1:]
        np.savez(path, meta=json.dumps(dict(x_max=BASIS_X, cut=list(POWER_CUT))), q=q, r=r)
    print(json.dumps(dict(level=level, degree=N, weight=weight, mu=[float(-e[i].real), float(-e[i].imag)],
                          files=[os.path.basename(p_) for p_, _ in parts])))
    return 0


def full_growth(np, control, runs, k):
    """the pass map of a mode (one run) or of a pair (its two runs) from sample k to k + 8: the matrix A with d_(k+8) =
    d_k A, d the run less its control in (p, m), the symmetry directions taken out, x inside the ray at k + 8. Returns
    A's eigenvalues and the part of d_(k+8) that A leaves"""
    xc = reach(control["meta"], k + 8)
    J = int(xc * N_X1) + 1
    cols = []
    for at in (k, k + 8):
        d = []
        for run in runs:
            v = fields(np, (run["samples"][at] - control["samples"][at])[:2]) / run["meta"]["eps"]
            if MUTATE != "noproj":
                v = projected(np, v, control["exact"][at], xc)
            d.append(v[:, :J].ravel())
        cols.append(np.array(d).T)
    A = np.linalg.lstsq(cols[0], cols[1], rcond=None)[0]
    off = float(np.linalg.norm(cols[0] @ A - cols[1]) / np.linalg.norm(cols[1]))
    return np.linalg.eigvals(A), off


def full_rows(np, folder, solution):
    """step 3b: from full_<cells>.npz (the control to one period) and full_<mode>_<amplitude>_<cells>.npz (a mode added;
    <mode>_im beside it for a pair), the growth over each half period"""
    rows = []
    for cells in SPECTRUM_CELLS:
        path = os.path.join(folder, f"full_{cells}.npz")
        if not os.path.exists(path):
            continue
        control = load_run(np, path)
        found = sorted(f for f in os.listdir(folder) if re.fullmatch(rf"full_m\d+_[0-9e-]+_{cells}\.npz", f))
        for name in found:
            mode, amp = name.split("_")[1:3]
            runs = [load_run(np, os.path.join(folder, name))]
            twin = os.path.join(folder, f"full_{mode}im_{amp}_{cells}.npz")
            if os.path.exists(twin):
                runs.append(load_run(np, twin))
            for k in (0, 8):
                e, off = full_growth(np, control, runs, k)
                for mu in e:
                    rows.append(spectrum_row(np, solution, "full run", cells, complex(mu), control["meta"]["delta"],
                                             mark=mode, amplitude=amp, from_k=k, residual=f"{off:.2e}",
                                             status=runs[0]["meta"]["status"]))
    return rows


def full_bars(rows, bad):
    """step 3b's runs: the growth over the second half period is that of a mode of the table within 10%, and the two
    amplitudes agree to 1%. --mutate=noproj keeps the symmetry directions, --mutate=sign compares with -mu"""
    full = [r for r in rows if r["matrix"] == "full run" and r["from_k"] == "8"]
    for r in full:
        mu = complex(float(r["mu_re"]), float(r["mu_im"])) * (-1 if MUTATE == "sign" else 1)
        table_ = [complex(float(t["mu_re"]), float(t["mu_im"])) for t in rows
                  if t["solution"] == r["solution"] and t["matrix"] in ("deflated", "extrapolated") and t["mark"] == "mode"]
        near = min((abs(mu - t) / abs(t) for t in table_), default=math.inf)
        twin = [complex(float(t["mu_re"]), float(t["mu_im"])) for t in full
                if (t["solution"], t["mark"], t["cells"]) == (r["solution"], r["mark"], r["cells"])
                and t["amplitude"] != r["amplitude"]]
        apart = min((abs(mu - t * (-1 if MUTATE == "sign" else 1)) / abs(mu) for t in twin), default=math.inf)
        print(f"full run {r['mark']} {r['amplitude']} {r['cells']} cells: mu {mu.real:.3f}{mu.imag:+.3f}j, from the table's "
              f"{near:.1%}, from the other amplitude {apart:.2%}, residual {r['residual']}")
        if not near <= STABLE:
            bad(f"full run {r['mark']} {r['amplitude']} {r['cells']}: no mode of the table within 10%")
        if not apart <= TOL:
            bad(f"full run {r['mark']} {r['amplitude']} {r['cells']}: the two amplitudes differ by {apart:.2%}")


MISFIT_N = range(6, 25)


def misfit_rows(np, folder, solution):
    """how far the basis of degree N is from the two symmetry directions, which are exact and need no rate: least squares
    of (p, m) on x <= 1, the misfit over the direction's own size, with no evolution. The basis is x T_k(u) for X and
    T_k(u) for Pt, u = 2 (x / BASIS_X)^2 - 1: even in x, so the parity at the center is used"""
    C = load_run(np, os.path.join(folder, f"ctrlpw_{SPECTRUM_CELLS[0]}.npz"))
    J = N_X1 + 1
    x = np.arange(J) / N_X1
    info = json.dumps(dict(x_max=BASIS_X, cut=list(POWER_CUT)))
    rows = []
    for N in MISFIT_N:
        unit = np.eye(N + 1)
        shapes = [series(np, dict(q=c, r=0 * c, meta=info), x) for c in unit]
        shapes += [series(np, dict(q=0 * c, r=c, meta=info), x) for c in unit]
        for weight in SPECTRUM_W:
            w = np.sqrt(WEIGHTS[weight](x))
            A = np.array([(b * w).ravel() for b in shapes]).T
            for name, g in gauge_dirs(np, C).items():
                y = (g[:, :J] * w).ravel()
                off = np.linalg.norm(A @ np.linalg.lstsq(A, y, rcond=None)[0] - y) / np.linalg.norm(y)
                rows.append(dict(solution=solution, matrix="misfit", N=N, weight=weight, mark=name, residual=f"{off:.3e}"))
    return rows


def degree_range(rows):
    """N_a and N_b of solution 2: the smallest degrees at which its misfit, the larger of the two directions', is no
    larger than solution 1's at N = 7 and at N = 10, the larger degree of the two weights. No eigenvalue enters.
    Returns {7: (N_a, per weight), 10: (N_b, per weight)}, None where no degree of MISFIT_N does"""
    def worst(solution, N, weight):
        return max(float(r["residual"]) for r in rows if (str(r["solution"]), r["matrix"], str(r["N"]), r["weight"])
                   == (solution, "misfit", str(N), weight))

    out = {}
    for at in (SPECTRUM_N[0], SPECTRUM_N[-1]):
        per = {w: next((N for N in MISFIT_N if worst("2", N, w) <= worst("1", at, w)), None) for w in SPECTRUM_W}
        out[at] = (None if None in per.values() else max(per.values())), per
    return out


LINEAR_TOL = 1e-5


def amplitude(np, folder):
    """the amplitude of a folder's basis passes, "scaled" where they differ from function to function"""
    cells = SPECTRUM_CELLS[0]
    got = {f"{load_run(np, os.path.join(folder, f))['meta']['eps']:.0e}" for f in os.listdir(folder)
           if re.fullmatch(rf"runbas_[qr]\d+_{cells}\.npz", f)}
    return got.pop() if len(got) == 1 else "scaled"


def image_sizes(np, folder, cells):
    """the largest |image| over x <= 1 of each basis function's pass, by name"""
    W = basis_images(np, folder, cells, project=False)[1]
    return {f"{k[0]}{k[1]}": float(np.abs(v).max()) for k, v in W.items()}


def linear_rows(np, folder, solution):
    """whether the folder's passes are linear: each lin_<shape>_<label>_<cells>.npz, a pass of a basis shape at another
    amplitude, against the folder's own pass of that shape; the relative difference of the two images"""
    cells = SPECTRUM_CELLS[0]
    found = sorted(f for f in os.listdir(folder) if re.fullmatch(rf"lin_[qr]\d+_[0-9a-z-]+_{cells}\.npz", f))
    if not found:
        return []
    size = image_sizes(np, folder, cells)
    C = load_run(np, os.path.join(folder, f"ctrlpw_{cells}.npz"))
    rows = []
    for f in found:
        name, label = f.split("_")[1:3]
        own, other = load_run(np, os.path.join(folder, f"runbas_{name}_{cells}.npz")), load_run(np, os.path.join(folder, f))
        d = [fields(np, (r["samples"][8] - C["samples"][8])[:2])[:, :N_X1 + 1] / r["meta"]["eps"] for r in (own, other)]
        rows.append(dict(solution=solution, matrix="linear", cells=cells, shape=name, amplitude=amplitude(np, folder),
                         mark="largest" if size[name] == max(size.values())
                         else "smallest" if size[name] == min(size.values()) else "other",
                         plant_mu=f"{own['meta']['eps']:.1e}", weight=f"against {other['meta']['eps']:.1e}",
                         residual=f"{np.linalg.norm(d[0] - d[1]) / np.linalg.norm(d[1]):.3e}"))
    return rows


def linear_bars(rows, bad):
    """on the passes used for the second range (their own amplitude each), a pass and one at another amplitude differ by
    at most 1e-5 on both the largest and the smallest image. --mutate=amp judges the passes made at one amplitude, 1e-6
    (quadratic part) and 1e-11 (rounding of the samples), instead"""
    got = [r for r in rows if r["matrix"] == "linear" and (r["amplitude"] == "scaled") == (MUTATE != "amp")]
    for r in got:
        print(f"solution {r['solution']}, {r['mark']} image {r['shape']}, passes at {r['amplitude']} ({r['plant_mu']}) "
              f"{r['weight']}: {r['residual']}")
        if not float(r["residual"]) <= LINEAR_TOL:
            bad(f"solution {r['solution']}: {r['shape']} at {r['plant_mu']} is not linear to {LINEAR_TOL:g}")
    for solution in ("1", "2"):
        for end in ("largest", "smallest"):
            if MUTATE != "amp" and not any((r["solution"], r["mark"]) == (solution, end) for r in got):
                bad(f"solution {solution}: no linearity row for the {end} image")


def control_rows(np, folder, solution):
    """one row per control run in_<cells>.npz of the folder: the distance from the state at Delta/4, /2, 3/4 and one echo"""
    rows = []
    for cells in (2048, 4096, 8192):
        path = os.path.join(folder, f"in_{cells}.npz")
        if not os.path.exists(path):
            continue
        run = load_run(np, path)
        row = dict(solution=solution, matrix="control", cells=cells, status=run["meta"]["status"],
                   x_end_8=f"{run['meta']['ray_x'][8]:.6f}" if run["meta"].get("ray_x") else "")
        for k, col in DIST[2:]:
            v = distance(np, run, k)
            row[col] = f"{v:.4e}" if math.isfinite(v) else ""
        rows.append(row)
    return rows


def spectrum():
    """spectrum --sol1=DIR[,DIR] [--gauge1=DIR] [--sol2=DIR[,DIR]] [--lin1=DIR] [--lin2=DIR] (folders read for linearity rows only) [--gauge2=DIR] [--out=data/near_start_second.csv]: spectrum_rows of
    solution 1's basis runs (the planted case) and of solution 2's; the symmetry runs are in --gauge<n>, by default the
    basis runs' folder"""
    import numpy as np
    out = opt("out", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "near_start_second.csv"))
    rows = []
    for solution in (1, 2):
        folders = opt(f"sol{solution}")
        if folders:
            folder = folders.split(",")[0]
            rows += control_rows(np, folder, solution)
            rows += misfit_rows(np, folder, solution)
            rows += spectrum_rows(np, folder, opt(f"gauge{solution}", folder), solution)
            rows += full_rows(np, folder, solution)
            rows += linear_rows(np, folder, solution)
            for extra in folders.split(",")[1:]:
                rows += spectrum_rows(np, extra, extra, solution)
                rows += linear_rows(np, extra, solution)
            for other in (opt(f"lin{solution}") or "").split(","):
                if other:
                    rows += linear_rows(np, other, solution)
    text = [{k: str(r.get(k, "")) for k in SPECTRUM_COLS} for r in rows]
    for amp, degrees in RANGES:
        column = "mark" if degrees == SPECTRUM_N else "mark_high"
        these = [i for i, t in enumerate(text) if t["amplitude"] == amp and t["N"] in [str(n) for n in degrees]]
        for matrix, grids, _ in LEVELS:
            if not any(text[i]["matrix"] == matrix for i in these):
                continue
            for i, label in zip(these, classify([text[i] for i in these], degrees, SPECTRUM_W, matrix, grids=grids)[2]):
                if label:
                    rows[i][column] = label
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, SPECTRUM_COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out} {len(rows)} rows")
    return 0


def stable_modes(rows, solution, weight, cells=8192, matrix="deflated", degrees=SPECTRUM_N):
    """the eigenvalues mu found at every degree, each within STABLE of their mean: for each one at the second degree the
    nearest at the others. A list of (mean, largest distance over |mean|)"""
    at = {N: [complex(float(r["mu_re"]), float(r["mu_im"])) for r in rows
              if (r["solution"], r["matrix"], r["cells"], r["N"], r["weight"]) == (str(solution), matrix, str(cells),
                                                                                   str(N), weight)] for N in degrees}
    found = []
    for z in at[degrees[len(degrees) > 1]]:
        if not all(at.values()):
            break
        near = [min(at[N], key=lambda a: abs(a - z)) for N in degrees]
        mean = sum(near) / len(near)
        off = max(abs(a - mean) for a in near) / abs(mean)
        if abs(z.imag) > 1e-9 and any(min(at[N], key=lambda a: abs(a - z.conjugate())) == n
                                      for N, n in zip(degrees, near)):
            continue  # one member of a complex pair without the other
        if off <= STABLE and all(abs(mean - m) > STABLE * abs(mean) for m, _ in found):
            found.append((mean, off))
    return found


def same(a, b):
    return abs(a - b) <= STABLE * abs(a)


def seen_plain(rows, solution, mu, degrees, weights):
    """whether the plain matrices carry a value mu of the extrapolated one: per grid the eigenvalue nearest mu at every
    degree and weight, the mean of the distances over |mu|. Seen: the mean on 8192 cells is within STABLE and smaller than
    on 4096. Returns (seen, mean on 4096, mean on 8192)"""
    off = []
    for c in (4096, 8192):
        d = []
        for N in degrees:
            for w in weights:
                at = [complex(float(r["mu_re"]), float(r["mu_im"])) for r in rows
                      if (r["solution"], r["matrix"], r["cells"], r["N"], r["weight"]) == (str(solution), "deflated", str(c), str(N), w)]
                d.append(min((abs(a - mu) / abs(mu) for a in at), default=math.inf))
        off.append(sum(d) / len(d))
    return off[1] <= STABLE and off[1] < off[0], off[0], off[1]


def why_not(rows, solution, mu, degrees, weights, matrix, grids, floor, plain_floor):
    """the reasons a candidate is not a mode"""
    found = {w: [a for a, _ in stable_modes(rows, solution, w, grids[-1], matrix, degrees)] for w in weights}
    out = [f"not stable in N on {grids[-1]} under {w}" for w in weights if not any(same(mu, a) for a in found[w])]
    if abs(mu) <= floor:
        out.append(f"|mu| not above F = {floor:.2f}")
    if matrix == "extrapolated" and floor < abs(mu) <= plain_floor:
        seen, a, b = seen_plain(rows, solution, mu, degrees, weights)
        if not seen:
            out.append(f"below {plain_floor:.2f} and not seen in the plain matrix: off by {b:.1%} on 8192, {a:.1%} on 4096")
    return "; ".join(out)


def classify(rows, degrees, weights, matrix, floor=None, grids=(4096, 8192)):
    """(floor, {solution: (modes, candidates)}, a mark per row). The floor F is the largest |mu| of solution 1's false
    eigenvalues on the finer grid (8192 cells), those away from its one mode. A mode: stable_modes there under every weight, the
    values within STABLE, |mu| > F. A candidate: any other stable_modes value, on either grid under either weight; it is
    not decided"""
    of = lambda s, w, c=grids[-1]: stable_modes(rows, s, w, c, matrix, degrees)
    one = [a for a, _ in of(1, weights[0]) if any(same(a, b) for b, _ in of(1, weights[-1]))]
    true = max(one, key=abs, default=0.0)
    floor = floor if floor is not None else max((abs(complex(float(r["mu_re"]), float(r["mu_im"]))) for r in rows
                 if (r["solution"], r["matrix"], r["cells"]) == ("1", matrix, str(grids[-1])) and int(r["N"]) in degrees
                 and not same(true, complex(float(r["mu_re"]), float(r["mu_im"])))), default=0.0)
    plain = classify(rows, degrees, weights, "deflated")[0] if matrix == "extrapolated" else floor
    out = {}
    for solution in sorted({r["solution"] for r in rows if r["matrix"] == matrix}):
        first_, last = of(solution, weights[0]), of(solution, weights[-1])
        modes = [a for a, _ in first_ if any(same(a, b) for b, _ in last) and abs(a) > floor]
        if matrix == "extrapolated":  # below the plain matrix's floor the plain matrices must carry it too
            modes = [a for a in modes if abs(a) > plain or seen_plain(rows, solution, a, degrees, weights)[0]]
        candidates = []
        for c in grids:
            for w in weights:
                for a, _ in of(solution, w, c):
                    if not any(same(m, a) for m in modes + candidates):
                        candidates.append(a)
        out[solution] = (modes, candidates)
    marks = []
    for r in rows:
        label = ""
        if r["matrix"] == matrix:
            mu = complex(float(r["mu_re"]), float(r["mu_im"]))
            modes, candidates = out[r["solution"]]
            label = "mode" if any(same(m, mu) for m in modes) else "not decided" if any(same(m, mu) for m in candidates) else ""
        marks.append(label)
    return floor, out, marks


def candidate_lines(rows, solution, mu, degrees, weights, delta_half, matrix, grids):
    """a mode's or a candidate's values at every degree on both grids, the change from the coarser to the finer, and
    lambda"""
    lam = cmath.log(complex(-mu.real, 0.0 - mu.imag)) / delta_half
    other = lam.imag + 2 * math.pi / delta_half * (-1 if lam.imag > 0 else 1)
    yield (f"  mu {mu.real:.3f}{mu.imag:+.3f}j: lambda {lam.real:.4f}{lam.imag:+.4f}i (neighbor branch "
           f"{lam.real:.4f}{other:+.4f}i)")
    for w in weights:
        means = []
        for c in grids:
            near = []
            for N in degrees:
                at = [complex(float(r["mu_re"]), float(r["mu_im"])) for r in rows
                      if (r["solution"], r["matrix"], r["cells"], r["N"], r["weight"]) == (solution, matrix, str(c), str(N), w)]
                if at:
                    near.append(min(at, key=lambda a: abs(a - mu)))
            if not near:
                continue
            means.append(sum(near) / len(near))
            spread = max(abs(a - means[-1]) for a in near) / abs(means[-1])
            yield f"    {c} cells, {w}: " + " ".join(f"{a.real:.3f}{a.imag:+.3f}j" for a in near) + f"  spread {spread:.1%}"
        if len(means) == 2:
            yield f"    {w}: {grids[0]} to {grids[1]} moves the mean by {abs(means[1] - means[0]) / abs(means[1]):.1%}"


def planted_bars(rows, mode, bad, matrix, cells, degrees):
    """the sensitivity test: a planted mu counts as found when stable_modes on the finer grid gives a value within 20% of
    it under both weights (and, printed beside it, within 10%). Returns the size from which on every shape is found at 20%,
    the floor F_c above which the absence of a further mode is shown, and the same at 10%; the bar is that there is an F_c"""
    found = {}
    for shape in PLANT_SHAPES:
        for mu in PLANT_MU:
            these = [r for r in rows if r["matrix"] == matrix and r["shape"] == shape and float(r["plant_mu"]) == mu]
            got = {w: [a for a, _ in stable_modes(these, "1", w, cells, matrix, degrees)] for w in SPECTRUM_W}
            hit = [min(got[w], key=lambda a: abs(a - mu), default=complex(math.nan)) for w in SPECTRUM_W]
            for tol in (0.2, 0.1):
                found[tol, shape, mu] = all(abs(a - mu) <= tol * abs(mu) for a in hit)
            print(f"{matrix} {shape} mu {mu:g}: " + ", ".join(f"{w} {a.real:.3f}{a.imag:+.3f}j" for w, a in zip(SPECTRUM_W, hit))
                  + f"; found within 20% {found[0.2, shape, mu]}, within 10% {found[0.1, shape, mu]}")
    out = []
    for tol in (0.2, 0.1):
        measured = [abs(mu) for mu in PLANT_MU
                    if all(found[tol, s, m] for s in PLANT_SHAPES for m in PLANT_MU if abs(m) >= abs(mu))]
        out.append(min(measured, default=math.inf))
    print(f"{matrix}: every |mu| >= F_c = {out[0]:g} is found for all shapes within 20%; within 10% from {out[1]:g} on")
    if not math.isfinite(out[0]):
        bad(f"{matrix}: the largest planted mu is not found for every shape")
    return out


def range_bars(rows, degrees, mode, bad):
    """the rules on one range's rows: order, floors, the planted test, solution 1's mode and solution 2's values"""
    degrees, weights = ((degrees[1],), ("flat",)) if MUTATE == "raw" else (degrees, SPECTRUM_W)
    orders = [r for r in rows if r["matrix"] == "order"]
    for r in orders:
        ratios = [float(r[c]) for c in ("norm_ratio", "median_ratio")]
        if MUTATE == "inverse":
            ratios = [1 / v for v in ratios]
        print(f"solution {r['solution']} order, N {r['N']} {r['weight']}: norm ratio {ratios[0]:.3f}, median ratio {ratios[1]:.3f}")
        formed = any((e["solution"], e["matrix"]) == (r["solution"], "extrapolated") for e in rows)
        if formed and not all(ORDER_BAND[0] <= v <= ORDER_BAND[1] for v in ratios):
            bad(f"solution {r['solution']}, N {r['N']} {r['weight']}: not second order")
    levels = [("full", (4096, 8192), None)] if MUTATE == "full" else LEVELS
    for matrix, grids, plant in levels:
        floor, found, _ = classify(rows, degrees, weights, matrix, 0.0 if MUTATE == "raw" else None, grids)
        print(f"{matrix}: floor F = {floor:.2f} (largest false |mu| of solution 1)")
        complete = (math.nan, math.nan)
        if plant and MUTATE != "raw":
            planted = rows
            if MUTATE == "noplant":
                plain = [r for r in rows if r["solution"] == "1" and r["matrix"] == matrix]
                planted = [dict(r, matrix=plant, shape=shape, plant_mu=str(m)) for r in plain for shape in PLANT_SHAPES
                           for m in PLANT_MU]
            complete = planted_bars(planted, mode, bad, plant, grids[-1], degrees)
        for solution, (modes, candidates) in found.items():
            for w in weights:
                for cells in grids:
                    got = stable_modes(rows, solution, w, cells, matrix, degrees)
                    print(f"solution {solution}, {matrix} {cells} cells, weight {w}: " + (", ".join(
                        f"mu {m.real:.3f}{m.imag:+.3f}j (spread {off:.1%})" for m, off in got) or "none"))
            print(f"solution {solution}, {matrix}: at least {len(modes)} growing modes found with |mu| > F = {floor:.2f}, "
                  f"{len(candidates)} candidates not decided; exactly that many only if none lies below F_c = {complete[0]:g}")
            plain = classify(rows, degrees, weights, "deflated")[0]
            for label, values in (("mode", modes), ("not decided", candidates)):
                for mu in values:
                    reason = why_not(rows, solution, mu, degrees, weights, matrix, grids, floor, plain)
                    print(f" {label}{': ' + reason if label != 'mode' else ''}")
                    for line in candidate_lines(rows, solution, mu, degrees, weights, DELTA_HALF[solution], matrix, grids):
                        print(line)
            if solution == "1":
                if len(modes) != 1:
                    bad(f"solution 1, {matrix}: {len(modes)} modes, not one")
                elif not abs(modes[0] / mode - 1) <= 0.02:
                    bad(f"solution 1, {matrix}: the mode {modes[0].real:.3f} is not within 2% of {mode:.3f}")


def spectrum_bars(bad):
    """on data/near_start_second.csv (classify, F; planted_bars, F_c). Solution 1, the planted case, must give one mode, within 2% of
    -e^(Delta/(2 gamma)), and symmetry eigenvalues lambda = 1 (marked T) and 0 (marked scale) to 0.01, the scale
    eigenvector with no part of T beyond 2e-3; planted_bars holds the sensitivity test. --mutate=raw asks for no
    stability and no floor (N = 8 and the flat weight alone), --mutate=full takes the matrix with the symmetry directions left in,
    --mutate=dtau takes d/dtau for the scale direction, --mutate=noplant reads the plain matrix for every planted one,
    --mutate=inverse turns the order ratios over"""
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "near_start_second.csv"),
              encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    mode = -math.exp(DELTA_REF / GAMMA_REF / 2)
    present = []
    for amp, degrees in RANGES:
        these = [r for r in rows if r["amplitude"] == amp and r["N"] in [str(n) for n in degrees]
                 and r["matrix"] != "symmetry"]
        if any(r["matrix"] == "deflated" and r["solution"] == "1" and r["N"] == str(degrees[-1]) for r in these):
            present.append((amp, degrees, these))
    if len(present) < len(RANGES):
        print(f"ranges with solution 1's runs: {[(a, d[0], d[-1]) for a, d, _ in present]}")
    for amp, degrees, these in present:
        print(f"=== amplitude {amp}, N = {degrees[0]}..{degrees[-1]}")
        range_bars(these, degrees, mode, bad)
    full_bars(rows, bad)
    if any(r["matrix"] == "misfit" and r["solution"] == "2" for r in rows):
        for name in ("T", "scale"):
            for weight in SPECTRUM_W:
                for solution in ("1", "2"):
                    print(f"misfit solution {solution} {name} {weight}: " + " ".join(
                        f"{r['N']}:{float(r['residual']):.1e}" for r in rows if (r["solution"], r["matrix"], r["mark"], r["weight"])
                        == (solution, "misfit", name, weight)))
        for at, (N, per) in degree_range(rows).items():
            print(f"solution 2 reaches solution 1's misfit at N = {at} from N = {N} on (" + ", ".join(
                f"{w} {v}" for w, v in per.items()) + ")")
    for solution in sorted({r["solution"] for r in rows}):
        sym = {(r["mark"], r["cells"]): float(r["lambda_re"]) for r in rows
               if r["solution"] == solution and r["matrix"] == "symmetry"}
        for (mark, cells), lam in sorted(sym.items()):
            print(f"solution {solution}, {cells} cells, symmetry {mark}: lambda {lam:.6f}")
        for r in rows:
            if r["solution"] == solution and r["matrix"] == "symmetry" and r["mark"] == "scale":
                print(f"solution {solution}, {r['cells']} cells, alpha from the runs "
                      f"{float(r['coef_T']) + float(r['share']):.5f}, t*/c0 - 1 = {float(r['share']):.5f}")
        for matrix, grids, _ in LEVELS:
            for cells in grids:
                for N in SPECTRUM_N:
                    for w in SPECTRUM_W:
                        got = [r for r in rows if (r["solution"], r["matrix"], r["cells"], r["N"], r["weight"])
                               == (solution, matrix, str(cells), str(N), w)]
                        if got and solution != "1":
                            print(f"every value, {matrix} {cells} N {N} {w}: " + ", ".join(
                                f"{float(r['mu_re']):.3f}" + (f"{float(r['mu_im']):+.3f}j" if float(r["mu_im"]) else "")
                                + f" [{r['mark'] or 'not stable'}]" for r in got))
        for r in rows:  # the scale eigenvector has no share of T once T's share alpha is in its direction
            if r["solution"] == solution and r["matrix"] == "symmetry" and float(r["coef_scale"]) == 1.0:
                share = float(r["coef_T"]) + (float(r["share"]) if MUTATE == "dtau" else 0.0)
                if not abs(share) <= 2e-3:
                    bad(f"solution {solution}, {r['cells']} cells: the scale eigenvector has {share:.4f} of T")
        for mark, want in (("T", 1.0), ("scale", 0.0)):
            for cells in ("4096", "8192"):
                if not abs(sym.get((mark, cells), math.nan) - want) <= 0.01:
                    bad(f"solution {solution}, {cells} cells: the symmetry {mark} is not at lambda {want:g}")


def matrix_bars(rows, bad):
    """the pass matrix on 8192 cells: at degrees 7 and 8 the largest growth is within 1% of -e^(Delta/(2 gamma)) under
    every weight, and on 4096 cells a direct pass of the flat weight's eigenvector gives the matrix's value to 1% at
    cos 0.999. Degrees 4 to 10 are printed: which of them holds the bar was seen after the data.
    --mutate=coarse asks the same of 2048 cells"""
    mode = -math.exp(DELTA_REF / GAMMA_REF / 2)
    cells = 2048 if MUTATE == "coarse" else 8192
    for g in (2048, 4096, 8192):
        for N in range(4, 11):
            got = [rows.get(f"matrix1-{N}-{name}_{g}") for name in WEIGHTS]
            if all(got):
                print(f"{g} cells, degree {N} (the mode: {mode:.4f}): "
                      + ", ".join(f"{name} {float(r['growth']):.3f}" for name, r in zip(WEIGHTS, got)))
    fine, mid = rows.get("matrix1-8-flat_8192"), rows.get("matrix1-8-flat_4096")
    if fine and mid:
        print(f"degree 8, flat: (4 v8192 - v4096) / 3 = {(4 * float(fine['growth']) - float(mid['growth'])) / 3:.3f}")
    for N in (7, 8):
        for name in WEIGHTS:
            r = rows.get(f"matrix1-{N}-{name}_{cells}")
            if not r:
                bad(f"degree {N}, weight {name}, {cells} cells: not run")
            elif not (abs(complex(float(r["growth"]), float(r["growth_im"])) / mode - 1) <= TOL):
                bad(f"degree {N}, weight {name}, {cells} cells: {r['growth']} is not within 1%")
    for N in (6, 8, 10):
        r, m = rows.get(f"eig-{N}_4096"), rows.get(f"matrix1-{N}-flat_4096")
        if not r or not m:
            bad(f"degree {N}: no direct pass of the eigenvector")
            continue
        print(f"degree {N}: the matrix {m['growth']}, a direct pass of its eigenvector {r['growth']} at cos {r['cos']}")
        if not (abs(float(r["growth"]) / float(m["growth"]) - 1) <= TOL and float(r["cos"]) >= 0.999):
            bad(f"degree {N}: the direct pass does not give the matrix's value")


def pure_bars(rows, bad):
    """the full run with the matrix's eigenvector, replayed: I_j and K_j give -e^(Delta/(2 gamma)) to 1% from each lobe
    to the next, at both E and on both grids (on 4096 cells the run ends too soon for I). --weight=x6 judges the second
    shape; --mutate=bump puts the run with the plain bump in its place"""
    mode = -math.exp(DELTA_REF / GAMMA_REF / 2)
    kinds = ("wpow7", "wpow8") if opt("weight") else ("lpow7", "lpow8")
    for kind in ("lbump6",) if MUTATE == "bump" else kinds:
        for g in (4096, 8192):
            r = rows.get(f"krate-{kind}_{g}")
            if not r:
                bad(f"{kind}, {g} cells: not run")
                continue
            got = {c: r[c] for c in ("lobe_ratio", "lobe_ratio_23", "k_ratio", "k_ratio_23") if r[c]}
            print(f"{kind}, {g} cells (the mode: {mode:.4f}): " + ", ".join(
                f"{'I' if c.startswith('lobe') else 'K'} {'2 to 3' if c.endswith('23') else '1 to 2'} {v}"
                for c, v in got.items()))
            print("  gamma " + ", ".join(f"{float(r[c]):.6f} ({float(r[c]) / GAMMA_REF - 1:+.2%})"
                                       for c in ("gamma_k", "gamma_k_23") if r[c])
                  + "; growth per echo " + ", ".join(r[c] for c in ("growth_echo_a", "growth_echo_b") if r[c])
                  + "".join(f"; I against K {float(got[i]) / float(got[k]) - 1:+.2%}" for i, k in
                            (("lobe_ratio", "k_ratio"), ("lobe_ratio_23", "k_ratio_23")) if i in got and k in got))
            if "k_ratio_23" not in got:
                bad(f"{kind}, {g} cells: no third lobe")
            for c, v in got.items():
                if not abs(float(v) / mode - 1) <= TOL:
                    bad(f"{kind}, {g} cells: {c} {v} is not within 1%")


def check():
    """the bars on the stored table. --part=power (power_bars) and --part=pure (pure_bars) hold the power iteration's,
    --part=matrix (matrix_bars) the pass matrix's.
    --part=rate holds the growth rate's bar alone (rate_bars); it is not met, and exits
    1. Without it, the bars that are met. Causality: on x <= 1 (and, for the second window, on all cells inside the ray) the
    runs differ by less than the run's own distance from the exact solution on the finer grid, and by 3x less than on
    the coarser. The two array ends, and two extrapolation orders, agree to that distance; an end at 0.98 c shows the
    junk (largest error over 10x the control's). The distance falls at order 1.5 or more; the start is the
    solution; the period is within 1% on two grids; the perturbations are linear (growth_bars, shape_bars).
    --mutate=delta or scale puts the broken start in the control's place, --mutate=edge the two windows with the ray at
    1.3 in the causality bar, --mutate=f64 the perturbed runs whose bump was built in float64, --mutate=size takes the
    two sizes of the mode's shape as equal; each must exit 1"""
    table_ = list(csv.DictReader(open(CSV, newline="", encoding="utf-8")))
    rows = {r["row"]: r for r in table_ if not r["row"].startswith(("causal-", "ends-"))}
    fails = []

    def bad(msg):
        fails.append(msg)
        print("FAIL:", msg)

    part = opt("part")
    if part == "linear":
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "near_start_second.csv"),
                  encoding="utf-8") as fh:
            linear_bars(list(csv.DictReader(fh)), bad)
        print(json.dumps(dict(part=part, mutate=MUTATE, failed=len(fails), passed=not fails)))
        return 1 if fails else 0
    if part == "spectrum":
        spectrum_bars(bad)
        print(json.dumps(dict(part=part, mutate=MUTATE, failed=len(fails), passed=not fails)))
        return 1 if fails else 0
    if part:
        dict(rate=rate_bars, power=power_bars, pure=pure_bars, matrix=matrix_bars)[part](rows, bad)
        print(json.dumps(dict(part=part, mutate=MUTATE, failed=len(fails), passed=not fails)))
        return 0 if not fails else 1

    def agree(prefix, col, label, improves=True):
        got = {}
        for r in table_:
            if r["row"].startswith(prefix):
                g = int(r["cells"])
                v, q = got.get(g, (0.0, 0.0))
                ratio = float(r[col]) / float(r["dist_0"]) if int(r["k"]) else 0.0
                got[g] = max(v, float(r[col])), max(q, ratio)
        if len(got) < 2:
            bad(f"{label}: fewer than two grids")
            return
        gs = sorted(got)
        print(f"{label}, {col}: " + ", ".join(f"{g} cells {got[g][0]:.2e} ({got[g][1]:.2g} of the distance)" for g in gs))
        if not got[gs[-1]][1] <= 1:
            bad(f"{label} {col}: differs by more than the truncation error")
        if improves and not (got[gs[-1]][0] == 0 or got[gs[-1]][0] <= got[gs[0]][0] / 3):
            bad(f"{label} {col}: does not improve with cells")

    if MUTATE in ("", "edge", "size"):
        if MUTATE == "edge":
            agree("causal-wide2_", "diff_all", "causality, ray 1.3")
        else:
            agree("causal-cut2_", "diff_all", "causality, second window")
            agree("causal-cut2_", "diff_cone", "causality, second window")
            agree("causal-outer_", "diff_cone", "causality, outer data x 1.5")
            agree("ends-in17_", "diff_all", "the two array ends", improves=False)
            agree("ends-cubic_", "diff_all", "extrapolation of order 2 and 3 at the end", improves=False)
    if MUTATE in ("", "size"):
        same = [r for r in table_ if r["row"].startswith("replay-self_")]
        if not same:
            bad("replay of the control on itself: not run")
        for r in same:
            print(f"{r['row']}: largest difference from the control {r['diff_all']}")
            if float(r["diff_all"]) != 0:
                bad(f"{r['row']}: the replay is not the control's scheme")
        slow = sorted(int(n.split("_")[1]) for n in rows if n.startswith("slow_"))
        if len(slow) < 2:
            bad("slow end: fewer than two grids")
        for g in slow:
            r, q = rows[f"slow_{g}"], rows[f"in_{g}"]
            worst = float(r["err_max_6"] or "inf") / float(q["err_max_6"])
            print(f"slow_{g}: an end at {r['speed']} c ran to t {r['t_end']} (the control {q['t_end']}); its largest error "
                  f"at tau0 + 3/8 Delta is {r['err_max_6']}, {worst:.3g} times the control's (bar above {SLOW_MIN:g})")
            if not worst > SLOW_MIN:
                bad(f"slow_{g}: the slow end shows no junk")
    if MUTATE != "edge":
        start = "indelta" if MUTATE == "delta" else "scale" if MUTATE == "scale" else "in"
        grids = sorted(int(n.split("_")[1]) for n in rows if n.startswith(start + "_"))
        if len(grids) < 2:
            bad("fewer than two grids")
        if start != "scale":
            for g in grids:
                r = rows[f"{start}_{g}"]
                print(f"{start}_{g}: start distance {float(r['dist_0'] or 'nan'):.3e} (bar {TOL0:.0e}), at Delta/16 "
                      f"{r['dist_1'] or 'none'}, ran to t {r['t_end']}, Delta "
                      f"{r['Delta'] or 'none'} (bar {DELTA_REF} +- 1%), status {r['status']}")
                if not float(r["dist_0"] or "nan") <= TOL0:
                    bad(f"{start}_{g}: the start is not the solution")
                if g >= 4096 and not (r["Delta"] and abs(float(r["Delta"]) / DELTA_REF - 1) <= TOL):
                    bad(f"{start}_{g}: period missed")
            for g in grids[1:]:
                o = rows.get(f"order-{start}_{g}", {})
                orders = [o.get(c, "") for c in ("dist_4", "dist_8", "dist_12", "dist_16")]
                print(f"order of convergence to {g} cells at Delta/16: {o.get('dist_1') or 'none'}; at Delta/4, /2, 3/4, 1: "
                      f"{', '.join(v or 'none' for v in orders)}")
                if not all(v and float(v) >= ORDER_MIN for v in orders):
                    bad(f"order-{start}_{g}: does not converge")
        if MUTATE in ("delta", "scale"):  # a broken start has no rate either
            names = sorted((n for n in rows if n.startswith(f"rate-{start}_")), key=lambda n: int(n.split("_")[1]))
            if len(names) < 2:
                bad(f"rate from the {start} runs: not on two grids")
            for n in names:
                r = rows[n]
                print(f"{n}: lobe ratio {r['lobe_ratio'] or 'none'}, gamma {r['gamma_a'] or 'none'}")
                if not (r["gamma_a"] and float(r["lobe_ratio"]) < 0 and abs(float(r["gamma_a"]) / GAMMA_REF - 1) <= TOL):
                    bad(f"{n}: rate missed")
        if MUTATE == "scale":
            names = sorted((n for n in rows if n.startswith("growth-scale_")), key=lambda n: int(n.split("_")[1]))
            if not names:
                bad("scale: not run")
            for n in names:
                r = rows[n]
                print(f"{n}: start distance {float(r['dist_0']):.3e} (bar {TOL0:.0e}), growth per echo "
                      f"{r['growth_echo_a'] or 'none'} (the mode: {math.exp(DELTA_REF / GAMMA_REF):.2f})")
                if not float(r["dist_0"]) <= TOL0:
                    bad(f"{n}: the start is not the solution")
                if not (r["gamma_a"] and abs(float(r["gamma_a"]) / GAMMA_REF - 1) <= TOL):
                    bad(f"{n}: rate missed")
        elif MUTATE in ("", "f64", "size"):
            growth_bars(rows, ("f64bump6", "f64bump7") if MUTATE == "f64" else ("bump6", "bump7"), bad)
            if MUTATE != "f64":
                shape_bars(rows, bad)
    print(json.dumps(dict(mutate=MUTATE, failed=len(fails), passed=not fails)))
    return 0 if not fails else 1


if __name__ == "__main__":
    MUTATE = opt("mutate", "")
    COMMANDS = dict(series=series_solve, spectrum=spectrum, gauge=gauge, mode=mode_shape, next=power_step, basis=basis, eig=eig, shape=shape, planted=planted, data=data, ray=ray, evolve=evolve, constraints=constraints, oldpath=oldpath, table=table,
                    check=check)
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        print(__doc__)
        sys.exit(2)
    sys.exit(COMMANDS[sys.argv[1]]())
