#!/usr/bin/env python3
"""near_start.py: start ell_collapse_dd.py's evolution from a stored echoing state and measure how the run keeps to it
(#1331, step 2; notes/NEAR_SECOND.md 4).

    near_start.py data --state=S.npz --cells=N --out=init.npz [--cut=1.05,1.25] [--j0=20] [--mutate=delta|node]
    near_start.py evolve --init=init.npz --out=run.npz [--pert=mode.npz --eps=E] [--mutate=scale] [--threads=8]
                         [--edge=1.02] [--margin=8] [--outside=F] [--ghosts=2]
    near_start.py constraints --init=init.npz [--mutate=half]
    near_start.py mode --runs=coarse.npz,fine.npz --init=fine_init.npz --out=mode.npz
    near_start.py oldpath --old=ell_collapse_dd.py [--mutate=eps]
    near_start.py table --dir=RUNS [--out=data/near_start_control.csv]
    near_start.py check [--mutate=scale|delta|edge]

data needs hpkernel and multidouble (built locally); evolve, constraints and oldpath need numba; mode, table and check
need numpy, and check only the standard library's csv. table writes solver/matter/data/near_start_control.csv from the
run files of one folder (names: <kind>_<cells>.npz; kind base, plus, minus, scale, delta, and for the causality test cut2,
outer, wide, wide2; full and full2 are the two cuts on the whole grid, --edge=0). check exits 1 when the control misses a
bar; with --mutate= it applies the same bars to the broken start and must exit 1.

The state holds p, m, a, c on the half tau grid (M points) over one half period, with x = r/(T* - t) and
tau = -ln(T* - t). The slice tau0 = tau(j0) is a polar-areal slice, the evolution's own; with L0 = 1, r = x there,
X = (p + m)/(2r), Pt = (p - m)/(2r), and at r = 0, X = 0, Pt = p1. p and m change sign over half a period, a and c do
not. The evolution's time is central proper time: dt = c0(tau) e^-(tau - tau0) dtau with c0 the centre value of c. The
data come in double-double from the state's centre series (x <= first node), Taylor steps between the nodes and horizon
series in u = 1 - x, which is also used beyond x = 1, where a smooth window over --cut takes X and Pt to zero. The grid
is uniform with 1/N spacing, N a power of 2 (every x = r is then an exact float), out to r = 1.5.

The window's own ingoing pulse focuses (D = 20) and forms a horizon outside x = 1, which polar slicing cannot pass. So a
run follows the ingoing ray dr/dt = -alpha/a from r = --edge = 1.02 and ends its arrays --margin = 8 cells (4 stages of a
step, each reaching 2 cells) beyond the last cell inside it: with alpha(t, 0) = 1 and the constraints integrated outward,
nothing inside the ray depends on what is outside. The causality test: the runs with the windows 1.05-1.25 and 1.15-1.35
(cut2), and one with X and Pt multiplied by 1.5 beyond x = 1.02 (outer), agree inside the ray; with the ray at 1.3 (wide,
wide2) the two windows are inside it and the runs must disagree.

A run records Pt(0) after every step and, at tau_k = tau0 + k Delta/16 (grid points of the state, k <= 18), the fields
L X, L Pt, a, alpha/a at x_j = r/L = j/256 <= 1.25, L = e^-(tau_k - tau0), by 6-point Lagrange interpolation.
Distance: rms of (p, m) - (p, m exact) over x_j <= 1, divided by the rms of exact (p, m). The solution's two symmetry
directions (a shift of T*, a change of scale) are spanned by d/dtau and x d/dx of the exact fields; "projected" means
their least-squares part is taken out. Rate: lambda = ln(|P d(k+8)| / |P d(k)|) / (Delta/2), P the projection, d half
the difference of the +eps and -eps runs on one grid; gamma = 1/lambda. Period: from the first three zeros of Pt(0),
half a period apart: Delta = 2 ln((z2 - z1)/(z3 - z2)).
"""
import csv
import json
import math
import os
import sys
import time
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "near_start_control.csv")
DELTA_REF, GAMMA_REF = 2.111140, 0.473754  # near_second_scope.py, D = 20.043653
R_MAX = 1.5
X_REF = 1.25   # the sampled x reach, 320 steps of 1/256
N_X, N_X1 = 320, 256   # samples at x = j/256, j <= 320; the norms use j <= 256 (x <= 1)
K_END, K_ECHO = 18, 16  # sample times tau0 + k Delta/16
TOL = 0.01  # period and gamma
TOL0 = 1e-6  # relative distance of the start from the exact solution
EDGE, MARGIN, GHOSTS = 1.02, 8, 2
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
    from hpkernel.driver import load
    t0 = time.time()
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
    truth = Profile(zh, zl, meta)
    start = truth
    if MUTATE == "delta":
        bh, bl = zh.copy(), zl.copy()
        bh[-1] *= 1.01
        bl[-1] *= 1.01
        start = Profile(bh, bl, meta)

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
    jump = max(truth.jump, start.jump)
    info = dict(D=D, M=M, delta=delta, cells=cells, cut=cut, j0=j0, c00=c00, mutate=MUTATE, node_jump=jump,
                tau0=tau0, seconds=round(time.time() - t0, 1))
    np.savez(out, meta=json.dumps(info), Xh=Xh, Xl=Xl, Ph=Ph, Pl=Pl, a_state=a_state, c_state=c_state, t_k=tk, exact=ex,
             p1k=p1k)
    ok = jump < 1e-20 or MUTATE == "delta"
    print(json.dumps(dict(info, passed=ok)))
    return 0 if ok else 1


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
    n = meta["cells"] + 1
    av = a[0, :n] + a[1, :n]
    cv = (alpha[0, :n] + alpha[1, :n]) / av
    return float(np.abs(av - init["a_state"]).max()), float(np.abs(cv - init["c_state"] / meta["c00"]).max())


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
    ec.evolve_data(r, s0, nd, [], on_stop=lambda k, t, s, a, alpha: got.update(v=constraint_errors(np, meta, init, a, alpha)))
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
    eps = float(opt("eps", "0"))
    pert = opt("pert")
    if pert:
        mode = np.load(pert)
        inside = x <= 1.04  # beyond the ray's start nothing enters
        for row, key, odd in ((2, "dq", True), (4, "ds", False)):
            dv = np.zeros(n)
            dv[inside] = eps * lagrange6(mode[key], 1.0 / N_X1, x[inside], odd)
            s0[row], s0[row + 1] = two_parts(s0[row], s0[row + 1], dv)
    if MUTATE == "scale":
        s0[4:6] *= 1.01
    edge, margin = float(opt("edge", str(EDGE))), int(opt("margin", str(MARGIN)))
    outside = float(opt("outside", "1"))
    ghosts = int(opt("ghosts", str(GHOSTS))) if edge > 0 else 0
    if outside != 1:
        s0[2:6, x > EDGE] *= outside
    xs = np.arange(N_X + 1) / N_X1
    samples = np.full((K_END + 1, 4, N_X + 1), np.nan)
    errs, raw = {}, {}
    k_end = int(opt("kend", str(K_END)))

    def on_stop(k, t, s, a, alpha, ray):
        L = math.exp(-k * delta / 16)
        rr = xs * L
        av, al = a[0] + a[1], alpha[0] + alpha[1]
        in_ = rr <= ray if edge > 0 else rr <= x[-1] - 4 * h
        samples[k, 0, in_] = L * lagrange6(s[2] + s[3], h, rr[in_], True)
        samples[k, 1, in_] = L * lagrange6(s[4] + s[5], h, rr[in_], False)
        samples[k, 2, in_] = lagrange6(av, h, rr[in_], False)
        samples[k, 3, in_] = lagrange6(al / av, h, rr[in_], False)
        if k in RAW_K:
            m = int(np.searchsorted(x, ray, side="right")) if edge > 0 else s.shape[1]
            raw[f"raw{k}"] = np.stack([s[2, :m], s[3, :m], s[4, :m], s[5, :m], a[0, :m], a[1, :m]])
        if k == 0:
            errs["da"], errs["dc"] = constraint_errors(np, meta, init, a, alpha)
        print(f"k {k} t {t:.9f} Pt0 {float(s[4, 0]):.9g} max a {float(av.max()):.6f} ray r {ray:.6f} x {ray / L:.5f} "
              f"cells {s.shape[1]} elapsed {time.time() - t0:.1f} s", flush=True)

    status, t, rec = ec.evolve_data(r, s0, nd, list(init["t_k"][1:k_end + 1]), on_stop=on_stop, edge=edge,
                                    margin=margin, ghosts=ghosts)
    info = dict(meta, eps=eps, pert=os.path.basename(pert) if pert else "", run_mutate=MUTATE, status=status, t_end=t,
                steps=int(rec.shape[0] - 1), threads=threads, edge=edge, margin=margin, ghosts=ghosts,
                outside=outside, ray_end=float(rec[-1, 6]), cells_end=int(rec[-1, 7]), wall=round(time.time() - t0, 1), da=errs["da"],
                dc=errs["dc"])
    np.savez(opt("out"), meta=json.dumps(info), t=rec[:, 0] + rec[:, 1], pt0=rec[:, 2] + rec[:, 3],
             samples=samples, exact=init["exact"], t_k=init["t_k"], p1k=init["p1k"], **raw)
    print(json.dumps({k: info[k] for k in ("cells", "status", "t_end", "steps", "ray_end", "cells_end", "wall", "da",
                                           "dc")}))
    return 0 if status == 0 else 1


def two_parts(hi, lo, d):
    """(hi + lo) + d, d float64, renormalized"""
    s = hi + d
    bb = s - hi
    e = (hi - (s - bb)) + (d - bb) + lo
    t = s + e
    return t, e - (t - s)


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


def gauge_coefficients(np, d, exact_k):
    """least-squares parts of d = (p, m) along d/dtau and x d/dx of the exact (p, m), x <= 1; by Gram-Schmidt"""
    g = [exact_k[i, :2, :N_X1 + 1].ravel() for i in (1, 2)]
    v = d[:, :N_X1 + 1].ravel()
    n0 = math.sqrt(g[0] @ g[0])
    q0 = g[0] / n0
    o = q0 @ g[1]
    w = g[1] - o * q0
    n1 = math.sqrt(w @ w)
    c1 = (w / n1) @ v / n1
    c0 = (q0 @ v - o * c1) / n0
    return c0, c1


def rms(np, d):
    return float(np.sqrt(np.mean(d[:, :N_X1 + 1] ** 2)))


def projected(np, d, exact_k):
    c0, c1 = gauge_coefficients(np, d, exact_k)
    return d - c0 * exact_k[1, :2] - c1 * exact_k[2, :2]


def zeros(np, t, v):
    i = np.nonzero(np.sign(v[1:]) * np.sign(v[:-1]) < 0)[0]
    return [float(t[k] - v[k] * (t[k + 1] - t[k]) / (v[k + 1] - v[k])) for k in i]


def period(np, run):
    z = zeros(np, run["t"], run["pt0"])
    if len(z) < 3 or not z[2] - z[1] < z[1] - z[0]:
        return len(z), None
    return len(z), 2 * math.log((z[1] - z[0]) / (z[2] - z[1]))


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


def mode():
    """the growing mode's shape at tau0 from two unperturbed runs: their difference one period later (same phase),
    gauge parts taken out, scaled to the size of the exact fields"""
    import numpy as np
    a, b = (load_run(np, p) for p in opt("runs").split(","))
    k = K_ECHO
    ex = b["exact"]
    d = fields(np, a["samples"][k]) - fields(np, b["samples"][k])
    c0, c1 = gauge_coefficients(np, d, ex[k])
    dq = a["samples"][k, 0] - b["samples"][k, 0]
    ds = a["samples"][k, 1] - b["samples"][k, 1]
    x = np.arange(N_X + 1) / N_X1
    for c, i in ((c0, 1), (c1, 2)):
        g = ex[k, i]
        gq = np.zeros(N_X + 1)
        gs = np.zeros(N_X + 1)
        gq[1:] = (g[0, 1:] + g[1, 1:]) / (2 * x[1:])
        gs[1:] = (g[0, 1:] - g[1, 1:]) / (2 * x[1:])
        # d/dtau of Pt(0) L = p1; x d/dx vanishes at the centre, as L Pt is even in x
        gs[0] = b["p1k"][k, 1] if i == 1 else 0.0
        dq -= c * gq
        ds -= c * gs
    if not np.isfinite(dq[x <= 1.05]).all() or not np.isfinite(ds[x <= 1.05]).all():
        raise SystemExit("mode: the runs do not reach x = 1.05 inside their ray")
    dq, ds = np.nan_to_num(dq), np.nan_to_num(ds)
    d = np.stack([x * (dq + ds), x * (dq - ds)])
    scale = rms(np, ex[0, 0, :2]) / rms(np, d)
    raw = rms(np, d) / rms(np, ex[k, 0, :2])
    np.savez(opt("out"), dq=dq * scale, ds=ds * scale)
    print(json.dumps(dict(relative_size_of_the_difference=raw, gauge_coefficients=[float(c0), float(c1)],
                          scale=scale)))
    return 0


COLS = ["row", "cells", "cut_lo", "cut_hi", "edge", "margin", "outside", "eps", "k", "status", "t_end", "steps", "ray_x_end",
        "cells_end", "diff_all", "diff_cone", "diff_a", "wall_s", "max_da", "max_dc", "zeros", "Delta",
        "Delta_err", "dist_0", "dist_half", "dist_echo", "dist_half_proj", "dist_echo_proj", "rate_a", "rate_b",
        "gamma_a", "gamma_b", "gamma_err_a", "gamma_err_b", "growth_echo_a", "growth_0_echo"]


def table():
    """data/near_start_control.csv from the runs <kind>_<cells>.npz of one folder"""
    import numpy as np
    folder = opt("dir")
    out = opt("out", CSV)
    kinds = ("base", "plus", "minus", "scale", "delta", "cut2", "outer", "wide", "wide2", "full", "full2")
    names = sorted(f for f in os.listdir(folder) if f.endswith(".npz") and f.split("_")[0] in kinds)
    runs = {f[:-4]: load_run(np, os.path.join(folder, f)) for f in names}
    rows = []

    def row(name, meta):
        r = {c: "" for c in COLS}
        r.update(row=name, cells=meta["cells"], cut_lo=meta["cut"][0], cut_hi=meta["cut"][1])
        return r

    def pair_row(name, meta, d, ex, delta):
        r = row(name, meta)
        r["eps"] = meta["eps"]
        P = [rms(np, projected(np, d[k], ex[k])) for k in range(K_END + 1)]
        raw = [rms(np, d[k]) / rms(np, ex[k, 0, :2]) for k in range(K_END + 1)]
        r.update(dist_0=f"{raw[0]:.6e}", dist_half=f"{raw[8]:.6e}", dist_echo=f"{raw[16]:.6e}",
                 dist_half_proj=f"{P[8] / rms(np, ex[8, 0, :2]):.6e}",
                 dist_echo_proj=f"{P[16] / rms(np, ex[16, 0, :2]):.6e}", growth_0_echo=f"{P[16] / P[0]:.4f}")
        for tag, k in (("a", 8), ("b", 9)):
            lam = math.log(P[k + 8] / P[k]) / (delta / 2)
            r["rate_" + tag] = f"{lam:.6f}"
            r["gamma_" + tag] = f"{1 / lam:.6f}" if lam else ""
            r["gamma_err_" + tag] = f"{(1 / lam) / GAMMA_REF - 1:+.5f}" if lam else ""
        r["growth_echo_a"] = f"{math.exp(float(r['rate_a']) * delta):.4f}"
        return r

    for name, run in runs.items():
        meta, ex = run["meta"], run["exact"]
        r = row(name, meta)
        n, D = period(np, run)
        d = [fields(np, run["samples"][k]) - ex[k, 0, :2] for k in range(K_END + 1)]
        have = [k for k in (0, 8, 16) if np.isfinite(d[k][:, :N_X1 + 1]).all()]
        ray = meta.get("ray_end", 0.0)
        r.update(eps=meta["eps"], status=meta["status"], steps=meta["steps"], wall_s=meta["wall"],
                 edge=meta.get("edge", 0.0), margin=meta.get("margin", ""), outside=meta.get("outside", 1),
                 t_end=f"{meta['t_end']:.6f}", cells_end=meta.get("cells_end", ""),
                 ray_x_end=f"{ray / math.exp(-K_END * meta['delta'] / 16):.5f}" if ray > 0 and not meta["status"] else "",
                 max_da=f"{meta['da']:.3e}", max_dc=f"{meta['dc']:.3e}", zeros=n,
                 Delta="" if D is None else f"{D:.6f}", Delta_err="" if D is None else f"{D / DELTA_REF - 1:+.5f}")
        for k, col in ((0, "dist_0"), (8, "dist_half"), (16, "dist_echo")):
            if k in have:
                r[col] = f"{rms(np, d[k]) / rms(np, ex[k, 0, :2]):.6e}"
                if k:
                    r[col + "_proj"] = f"{rms(np, projected(np, d[k], ex[k])) / rms(np, ex[k, 0, :2]):.6e}"
        rows.append(r)
    for name, run in runs.items():
        kind, rest = name.split("_", 1)
        if kind == "plus" and "minus_" + rest in runs:
            other = runs["minus_" + rest]
            d = [(fields(np, run["samples"][k]) - fields(np, other["samples"][k])) / 2 for k in range(K_END + 1)]
        elif kind in ("scale", "delta") and "base_" + rest in runs:
            other = runs["base_" + rest]
            d = [fields(np, run["samples"][k]) - fields(np, other["samples"][k]) for k in range(K_END + 1)]
        else:
            continue
        label = "pair" if kind == "plus" else kind + "-base"
        if not all(np.isfinite(v[:, :N_X1 + 1]).all() for v in d):
            continue
        rows.append(pair_row(f"{label}_{rest}", run["meta"], d, run["exact"], run["meta"]["delta"]))
    for name, run in runs.items():
        kind, rest = name.split("_", 1)
        other = dict(cut2="base", outer="base", wide2="wide").get(kind)
        if other is None or other + "_" + rest not in runs:
            continue
        A = runs[other + "_" + rest]
        for k in RAW_K:
            if f"raw{k}" not in A or f"raw{k}" not in run:
                continue
            r = row(f"causal-{kind}_{rest}", run["meta"])
            dall, dcone, da = inside_difference(np, A, run, k)
            r.update(k=k, edge=run["meta"]["edge"], margin=run["meta"]["margin"], outside=run["meta"]["outside"],
                     diff_all=f"{dall:.3e}", diff_cone=f"{dcone:.3e}", diff_a=f"{da:.3e}")
            d = fields(np, A["samples"][k]) - A["exact"][k, 0, :2]
            r["dist_echo"] = f"{rms(np, d) / rms(np, A['exact'][k, 0, :2]):.6e}"
            rows.append(r)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", out, len(rows), "rows")
    return 0


def check():
    """the bars on the stored table: causality (the runs agree inside the ray to the base run's own distance from the
    exact solution, better on the finer grid); the start is the solution (dist_0); period and gamma within 1% on two
    grids. --mutate=scale or delta puts the broken start's rows in the control's place, --mutate=edge the two cuts with
    the ray at 1.3 in the causality bar"""
    table_ = list(csv.DictReader(open(CSV, newline="", encoding="utf-8")))
    rows = {r["row"]: r for r in table_ if not r["row"].startswith("causal-")}
    fails = []

    def bad(msg):
        fails.append(msg)
        print("FAIL:", msg)

    for kind in ("wide2",) if MUTATE == "edge" else ("cut2", "outer"):
        for col in ("diff_all", "diff_cone"):
            worst = {}
            for r in table_:
                if r["row"].startswith(f"causal-{kind}_"):
                    g = r["cells"]
                    ratio = float(r[col]) / max(float(r["dist_echo"]), 1e-30) if int(r["k"]) else 0.0
                    v, q = worst.get(g, (0.0, 0.0))
                    worst[g] = max(v, float(r[col])), max(q, ratio)
            if len(worst) < 2:
                bad(f"causality {kind}: fewer than two grids")
                continue
            vals = [worst[g] for g in sorted(worst, key=int)]
            print(f"causality {kind} {col}: largest over the sample times "
                  + ", ".join(f"{g} cells {worst[g][0]:.2e} ({worst[g][1]:.2e} of the run's distance)"
                              for g in sorted(worst, key=int)))
            if not all(q <= 1 for _, q in vals):
                bad(f"causality {kind} {col}: differs by more than the truncation error")
            if not (vals[-1][0] == 0 or vals[-1][0] <= vals[0][0] / 3):
                bad(f"causality {kind} {col}: does not improve with cells")
    if MUTATE == "edge":
        print(json.dumps(dict(mutate=MUTATE, failed=len(fails), passed=not fails)))
        return 0 if not fails else 1
    grids = sorted((n.split("_")[1] for n in rows if n.startswith("pair_")), key=int)
    if len(grids) < 2:
        bad("fewer than two grids")
    if MUTATE:
        broken = sorted(n for n in rows if n.startswith(MUTATE + "_"))
        if not broken:
            print("no rows of the broken start", MUTATE)
            return 2
    for g in grids:
        if MUTATE:
            names = [n for n in (f"{MUTATE}_{g}",) if n in rows]
            pname = f"{MUTATE}-base_{g}"
        else:
            names = [f"base_{g}", f"plus_{g}", f"minus_{g}"]
            pname = f"pair_{g}"
        for n in names:
            r = rows[n]
            d0, D = float(r["dist_0"]), r["Delta"]
            # the +-eps starts are off the solution by eps itself
            limit = TOL0 + 2 * abs(float(r["eps"]))
            print(f"{n}: start distance {d0:.3e} (bar {limit:.1e}), Delta {D or 'none'} (bar {DELTA_REF} +- 1%)")
            if not d0 <= limit:
                bad(f"{n}: the start is not the solution")
            if not D or not abs(float(D) / DELTA_REF - 1) <= TOL:
                bad(f"{n}: period missed")
        if pname in rows:
            r = rows[pname]
            print(f"{pname}: gamma {r['gamma_a']} and {r['gamma_b']} (bar {GAMMA_REF} +- 1%), growth per echo "
                  f"{r['growth_echo_a']}")
            if not all(r[c] and abs(float(r[c]) / GAMMA_REF - 1) <= TOL for c in ("gamma_a", "gamma_b")):
                bad(f"{pname}: rate missed")
    print(json.dumps(dict(mutate=MUTATE, grids=grids, failed=len(fails), passed=not fails)))
    return 0 if not fails else 1


if __name__ == "__main__":
    MUTATE = opt("mutate", "")
    COMMANDS = dict(data=data, evolve=evolve, constraints=constraints, mode=mode, oldpath=oldpath, table=table,
                    check=check)
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        print(__doc__)
        sys.exit(2)
    sys.exit(COMMANDS[sys.argv[1]]())
