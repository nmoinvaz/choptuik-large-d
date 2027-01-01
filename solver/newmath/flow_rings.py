#!/usr/bin/env python3
"""Light rings (closed rays of the half-echo map) of a solution of flow_period, read from its flow without the RT gauge.

    flow_rings.py table SOL.txt OUT.npz [--bin=FLOW_PERIOD] [--nc=320] [--w0=-7.5]   the metric of a solution: `flow_period metric` at each step of
                                                             each piece, as Chebyshev series in ln X of G and gb
    flow_rings.py ring TABLE.npz ... [--guess=X,P] [--csv=FILE [--append]] [--s0=0] [--net=300] [--reach=5]   every closed ray of the half-echo map (a net of starts when
                                                             there is no guess), with turns and trace of its return map
    flow_rings.py selftest [--mutate=clock|angle]             the ray equations on Minkowski space (G = gb = g1 = 1), where a ray is a
                                                             straight line, against that line; a mutation must exit 1
    flow_rings.py validate TABLE.npz [--s0=0] [--mutate=angle]   the rings of the table against the stored rings of solution 4 in
                                                             ring_map_fourth.csv at the same D (turns to 1e-6, trace to 1e-5 of it); exit 1 on a miss
    flow_rings.py check TABLE.npz                              the tables against the relations of the flow: the series of G and gb
                                                             at the seam ln X = -x1, d gb/dX = (n-1)(G - gb)/X, and the time spline

The metric, in the Bondi coordinates of flow_period (u the time at the center, r the radius, ln G = 2 int r phi_r^2 dr,
gb = (n-1) r^(1-n) int G r^(n-2) dr, so that G = gb = 1 at the center):

    ds^2 = -G gb du^2 - 2 G du dr + r^2 dOmega_n          (ingoing light: dr/du = -gb/2; |grad r|^2 = gb/G).

A ray of angular momentum 1 has p_r = -q and the energy H = (gb q^2 + G / r^2) / (2 q) in u.  With X = r / R, R = exp(-s) the
radius of the past light cone, du/ds = 2 R / g1 (g1 = gb on the cone) and P = q R the equations are

    dX/ds = X - gb/g1 + G / (g1 P^2 X^2),
    dP/ds = -P + (gb_X P^2 + G_X / X^2 - 2 G / X^3) / (g1 P),        d theta/ds = 2 G / (g1 X^2 P).

G, gb and g1 repeat after h = Delta/2, so (X, P) -> (X, P) after h is the half-echo map; turns = int d theta/(2 pi), trace = tr of
its derivative, both independent of the gauge.  Only the region exp(w0) <= X < 1, with w0 = -7.5 (0.00055) unless --w0 says otherwise, is tabled; a ring with X below it is not seen.
`flow_rings.csv` is `ring T1.npz T2.npz ... --csv=flow_rings.csv` over the tables that its `table` column names, in the order of
that column (solution, D, grid), the tables made by `table` from the solutions of the raw folder I1326-five_low-dh370 (its met/ holds
them; the tables of solution 4 at D 3.92, 3.925, 3.9273 and 3.9274 are in met/ of I1335-ringfix-dh170); a D with no closed ray is a row with empty X. flow_ends.py reads it.
Needs numpy, scipy, and the binary of solver/newmath/flow_period (cargo build --release there)."""
import csv, math, os, subprocess, sys
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.interpolate import BSpline, make_interp_spline

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
BIN = os.path.expanduser(KW.get("bin", os.path.join(HERE, "flow_period", "target", "release", "flow_period")))
W0 = float(KW.get("w0", -7.5))          # ln X, the table's lower end; below a piece's first log domain the core polynomial in X is used


def points(n):
    return -np.cos(np.pi * np.arange(n) / (n - 1))


def bary(z, f, axis=0):
    """the polynomial through f at points(len(f)), at each z (f: (n,) or (n, k))"""
    n = len(f)
    w = (-1.0) ** np.arange(n)
    w[0] /= 2
    w[-1] /= 2
    d = np.atleast_1d(z)[:, None] - points(n)
    hit = np.abs(d) < 1e-15
    d[hit] = 1
    c = w / d
    v = (c @ f) / c.sum(1).reshape((-1,) + (1,) * (f.ndim - 1))
    i, k = np.where(hit)
    v[i] = f[k]
    return v


# ---------------------------------------------------------------------------------------------- the table
def read_dump(path):
    """the records of `flow_period metric`: per piece (header, steps); a step is (s, g1, p, G, gb, gs, gbs)"""
    b = np.fromfile(path)
    pieces, i = [], 0
    while i < len(b):
        assert b[i] == -1.0
        m, k, n0, nd = (int(v) for v in b[i + 2:i + 6])
        dom = b[i + 6:i + 6 + 2 * nd].reshape(nd, 2).astype(int)
        x = b[i + 6 + 2 * nd:i + 6 + 2 * nd + m]
        i += 6 + 2 * nd + m
        size = 2 + 3 * m + 2 * (k + 1)
        steps = []
        while i < len(b) and b[i] != -1.0:
            steps.append(b[i:i + size])
            i += size
        pieces.append(dict(m=m, k=k, n0=n0, dom=dom, x=x, steps=np.array(steps)))
    return pieces


def evaluate(pc, rec, w, xs, x1):
    """G and gb of one step at ln X = w (W0 <= w <= 0): the polynomials of the log domains, the core polynomial in X below them,
    the series above ln X = -x1"""
    m, k = pc["m"], pc["k"]
    G, gb = rec[2 + m:2 + 2 * m], rec[2 + 2 * m:2 + 3 * m]
    gs, gbs = rec[2 + 3 * m:2 + 3 * m + k + 1], rec[2 + 3 * m + k + 1:]
    out = np.empty((2, len(w)))
    lo0 = pc["dom"][0][0]
    x0 = pc["x"][lo0]
    ser = w > -x1
    core = w < math.log(x0)
    for q, (F, S) in enumerate(((G, gs), (gb, gbs))):
        if ser.any():
            out[q, ser] = np.polynomial.polynomial.polyval(w[ser] / xs, S)
        if core.any():
            out[q, core] = bary(2 * np.exp(w[core]) / x0 - 1, F[:lo0 + 1])
        for lo, n in pc["dom"]:
            a, b = math.log(pc["x"][lo]), math.log(pc["x"][lo + n - 1])
            m_ = ~ser & ~core & (w >= a - 1e-14) & (w <= b + 1e-14)
            if m_.any():
                out[q, m_] = bary(2 * (w[m_] - a) / (b - a) - 1, F[lo:lo + n])
    return out


def build_table(sol, out, nc=320):
    """the metric functions of a solution as Chebyshev series in ln X on [W0, 0] for every step of the half period"""
    head = open(sol).read(400).split("\n")
    spec = head[3].split()
    xs, x1 = float(spec[7]), float(spec[6])
    dump = out + ".dump"
    r = subprocess.run([BIN, "metric", sol, dump], capture_output=True, text=True, check=True).stdout.split()
    D, h, S = float(r[1]), float(r[3]), int(r[5])
    pieces = read_dump(dump)
    wz = -np.cos(np.pi * (np.arange(nc) + .5) / nc)
    w = (wz + 1) / 2 * (0 - W0) + W0
    s, g1, cG, cb, err = [], [], [], [], 0.0
    for pc in pieces:
        for rec in pc["steps"]:
            v = evaluate(pc, rec, w, xs, x1)
            s.append(rec[0])
            g1.append(rec[1])
            cG.append(C.chebfit(wz, v[0], nc - 1))
            cb.append(C.chebfit(wz, v[1], nc - 1))
    os.remove(dump)
    np.savez_compressed(out, D=D, h=h, S=S, s=np.array(s), g1=np.array(g1), cG=np.array(cG), cb=np.array(cb), xs=xs, x1=x1, w0=W0)
    print(f"{out}: D {D:g} h {h:.12f} {len(s)} steps, {nc} Chebyshev terms")


class Metric:
    """G, gb, g1 and their X derivatives at (X, s), from a table"""

    def __init__(self, path, nc=None):
        z = np.load(path)
        self.D, self.h, self.n = float(z["D"]), float(z["h"]), float(z["D"]) - 2
        s = z["s"]
        self.nc = z["cG"].shape[1] if nc is None else nc
        ext = np.r_[s - self.h, s, s + self.h]
        cg, cb, g1 = (np.tile(z[k], (3, 1) if z[k].ndim == 2 else 3) for k in ("cG", "cb", "g1"))
        cg, cb = cg[:, :self.nc], cb[:, :self.nc]
        self.spl = make_interp_spline(ext, np.c_[cg, cb, g1], k=5, axis=0)
        self.w0 = float(z["w0"]) if "w0" in z else W0
        self.z = z
        self.cache = {}

    def at(self, s, X, deriv=True):
        """(G, G_X, gb, gb_X, g1) at s and the array X"""
        key = float(s)
        hit = self.cache.get(key)
        if hit is None:
            v = self.spl(key % self.h + self.h)
            nc = self.nc
            hit = self.cache[key] = (v[:nc], v[nc:2 * nc], v[2 * nc], C.chebder(v[:nc]), C.chebder(v[nc:2 * nc]))
            if len(self.cache) > 20000:
                self.cache.clear()
        cg, cb, g1, dg, db = hit
        w = np.log(np.where(X > 0, X, np.nan))
        zz = 2 * (w - self.w0) / (0 - self.w0) - 1
        zz = np.where(np.abs(zz) <= 1, zz, np.nan)
        sc = 2 / (0 - self.w0) / X
        if zz.size <= 64:
            B = np.cos(np.outer(np.arccos(zz), np.arange(len(cg))))
            return B @ cg, (B[:, :len(dg)] @ dg) * sc, B @ cb, (B[:, :len(db)] @ db) * sc, g1
        G, Gb = C.chebval(zz, cg), C.chebval(zz, cb)
        return G, C.chebval(zz, dg) * sc, Gb, C.chebval(zz, db) * sc, g1


# ---------------------------------------------------------------------------------------------- the rays
def rhs(M, s, z):
    """d/ds of (X, P, theta) for z of shape (3, B)"""
    X, P = z[0], z[1]
    G, GX, Gb, GbX, g1 = M.at(s, X)
    if KW.get("mutate") == "clock":
        g1 = g1 * 1.001
    ang = 2 * G / (g1 * X * X * P)
    if KW.get("mutate") == "angle":
        ang = ang * 1.001
    return np.stack([X - Gb / g1 + G / (g1 * P * P * X * X), -P + (GbX * P * P + GX / (X * X) - 2 * G / X ** 3) / (g1 * P), ang])


def half(M, z0, s0, nsteps=200, T=None, track=False):
    """the half-echo map by RK4 for a batch z0 = (2, B) from s0: end point, angle (and the extremes of X on the way)"""
    T = M.h if T is None else T
    dt = T / nsteps
    z = np.vstack([z0, np.zeros(z0.shape[1])])
    lo, hi = z0[0].copy(), z0[0].copy()
    for k in range(nsteps):
        s = s0 + k * dt
        a = rhs(M, s, z)
        b = rhs(M, s + dt / 2, z + dt / 2 * a)
        c = rhs(M, s + dt / 2, z + dt / 2 * b)
        d = rhs(M, s + dt, z + dt * c)
        z = z + dt / 6 * (a + 2 * b + 2 * c + d)
        if track:
            lo, hi = np.minimum(lo, z[0]), np.maximum(hi, z[0])
    if track:
        return z[:2], z[2], lo, hi
    return z[:2], z[2]


def segments(M, ln, s0, seg, nsteps, e=1e-6):
    """the map over each of seg pieces of the half period from the states ln (seg, 2) in ln X, ln P: ln of the ends (seg, 2),
    the 2x2 derivatives (seg, 2, 2) in ln, angles and the extremes of X"""
    T = M.h / seg
    out, Js, angs, lo, hi = [], [], [], [], []
    eye = np.eye(2)
    for j in range(seg):
        l0 = ln[j]
        cols = np.array([l0] + [l0 + sg * e * eye[k] for k in (0, 1) for sg in (1, -1)])
        end, ang, a, b = half(M, np.exp(cols).T, s0 + j * T, nsteps, T=T, track=True)
        le = np.log(end)
        out.append(le[:, 0])
        Js.append(np.stack([(le[:, 1 + 2 * k] - le[:, 2 + 2 * k]) / (2 * e) for k in (0, 1)], axis=1))
        angs.append(ang[0])
        lo.append(a[0])
        hi.append(b[0])
    return np.array(out), np.array(Js), np.array(angs), min(lo), max(hi)


def newton(M, z, s0, it=60, seg=8, nsteps=400):
    """the closed ray near (X, P) at s0 by multiple shooting with a line search; None when it does not converge"""
    nseg = nsteps // seg
    ln = np.zeros((seg, 2))
    cur = np.log(np.asarray(z, float))
    T = M.h / seg
    for j in range(seg):
        ln[j] = cur
        end, _ = half(M, np.exp(cur)[:, None], s0 + j * T, nseg, T=T)
        cur = np.log(end[:, 0])
    if not np.isfinite(ln).all():
        return None

    def resid(ln):
        le, J, ang, lo, hi = segments(M, ln, s0, seg, nseg)
        return le - np.roll(ln, -1, axis=0), J, ang, lo, hi

    F, J, ang, lo, hi = resid(ln)
    for _ in range(it):
        if not np.isfinite(F).all():
            return None
        if np.abs(F).max() < 1e-12:
            break
        A = np.zeros((2 * seg, 2 * seg))
        for j in range(seg):
            A[2 * j:2 * j + 2, 2 * j:2 * j + 2] = J[j]
            k = (j + 1) % seg
            A[2 * j:2 * j + 2, 2 * k:2 * k + 2] -= np.eye(2)
        dl = -np.linalg.solve(A, F.ravel()).reshape(seg, 2)
        t = 1.0
        while t > 1e-4:
            Fn = resid(ln + t * dl)[0]
            if np.isfinite(Fn).all() and np.abs(Fn).max() < (1 - 1e-4 * t) * np.abs(F).max():
                break
            t /= 2
        else:
            return None
        ln = ln + t * dl
        F, J, ang, lo, hi = resid(ln)
        if KW.get('verbose'):
            print(f'  newton |F| {np.abs(F).max():.3e} step {t:g}', flush=True)
    else:
        return None
    Phi = np.eye(2)
    for j in range(seg):
        Phi = J[j] @ Phi
    z = np.exp(ln[0])
    return dict(X=z[0], P=z[1], turns=ang.sum() / (2 * math.pi), trace=float(np.trace(Phi)), det=float(np.linalg.det(Phi)),
                residual=float(np.abs(F).max()), xmin=float(lo), xmax=float(hi))


def rings(M, s0=0.0, n=None, nsteps=100):
    """closed rays: the net of starts in (ln X, ln P) is mapped once, and every cell where the linearized map has its fixed point
    inside is given to Newton"""
    np.seterr(all="ignore")
    n = int(KW.get("net", 300)) if n is None else n
    reach = float(KW.get("reach", 5))
    lx = np.linspace(math.log(0.001), math.log(0.99), n)
    lp = np.linspace(0.0, math.log(1000.0), n)
    A, B = np.meshgrid(lx, lp, indexing="ij")
    l0 = np.stack([A.ravel(), B.ravel()])
    e, _ = half(M, np.exp(l0), s0, nsteps)
    F = (np.log(e) - l0).reshape(2, n, n)
    hx, hp = lx[1] - lx[0], lp[1] - lp[0]
    ok = np.isfinite(F).all(0)
    starts = []
    for i in range(1, n - 1):
        for j in range(1, n - 1):
            if not ok[i - 1:i + 2, j - 1:j + 2].all():
                continue
            J = np.array([[F[0, i + 1, j] - F[0, i - 1, j], F[0, i, j + 1] - F[0, i, j - 1]],
                          [F[1, i + 1, j] - F[1, i - 1, j], F[1, i, j + 1] - F[1, i, j - 1]]]) / np.array([[2 * hx, 2 * hp]] * 2)
            if abs(np.linalg.det(J)) < 1e-12:
                continue
            dl = -np.linalg.solve(J, F[:, i, j])
            if abs(dl[0]) < reach * hx and abs(dl[1]) < reach * hp:
                starts.append((math.exp(lx[i] + dl[0]), math.exp(lp[j] + dl[1])))
    found = []
    for z in starts:
        r = newton(M, z, s0, seg=16)
        if r and r["residual"] < 1e-9 and abs(r["det"] - 1) < 1e-3 and all(abs(r["X"] - f["X"]) > 1e-6 * r["X"] or abs(r["P"] - f["P"]) > 1e-6 * r["P"] for f in found):
            found.append(r)
    return sorted(found, key=lambda r: r["X"])


# ---------------------------------------------------------------------------------------------- commands
WROTE = []
FIELDS = ["table", "D", "h", "s0", "X", "P", "turns", "trace", "det", "residual", "X_path_min", "X_path_max"]


def out_rows(M, name, s0, found):
    rows = [[name, f"{M.D:g}", f"{M.h:.12g}", f"{s0:g}", f"{r['X']:.10g}", f"{r['P']:.10g}", f"{r['turns']:.10g}", f"{r['trace']:.10g}",
             f"{abs(r['det'] - 1):.1e}", f"{r['residual']:.1e}", f"{r['xmin']:.8g}", f"{r['xmax']:.8g}"] for r in found]
    if "csv" in KW and not rows:
        rows = [[name, f"{M.D:g}", f"{M.h:.12g}", f"{s0:g}"] + [""] * 8]
    if "csv" in KW:
        new = "append" not in KW and not WROTE or not os.path.exists(KW["csv"])
        WROTE.append(1)
        with open(KW["csv"], "w" if new else "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new:
                w.writerow(FIELDS)
            w.writerows(rows)
    return rows if found else []


def cmd_ring():
    for path in ARGS[1:]:
        M, s0 = Metric(path), float(KW.get("s0", 0))
        if "guess" in KW:
            r = newton(M, [float(v) for v in KW["guess"].split(",")], s0)
            found = [r] if r else []
        else:
            found = rings(M, s0)
        for r in found:
            print(f"{os.path.basename(path)}: D {M.D:g} X {r['X']:.8g} P {r['P']:.8g} turns {r['turns']:.8f} trace {r['trace']:.8g} "
                  f"det-1 {abs(r['det'] - 1):.0e} residual {r['residual']:.0e} X on path {r['xmin']:.4f} .. {r['xmax']:.4f}", flush=True)
        if not found:
            print(f"{os.path.basename(path)}: no closed ray")
        out_rows(M, os.path.basename(path), s0, found)


class Flat(Metric):
    """Minkowski space in the variables of the flow: G = gb = g1 = 1, period h"""

    def __init__(self, h=0.05):
        self.D, self.h, self.n, self.nc = 4.0, h, 2.0, 1

    def at(self, s, X, deriv=True):
        one = np.ones_like(X)
        return one, 0 * one, one, 0 * one, 1.0


def line(X0, P0, s0, s1):
    """X, P and the angle after s1 - s0 on the straight line of Minkowski space with angular momentum 1, from (X0, P0) at s0"""
    R0, R1 = math.exp(-s0), math.exp(-s1)
    r0, q0 = X0 * R0, P0 / R0
    v = (1 - (q0 * r0) ** 2) / (1 + (q0 * r0) ** 2)
    b, E = r0 * math.sqrt(1 - v * v), 1.0
    tau0 = v * r0
    u0, u1 = -2 * R0, -2 * R1
    t0 = u0 + r0 - tau0
    w = u1 - t0
    tau = (w * w - b * b) / (2 * w)
    r1 = tau - w
    v1 = tau / r1
    q1 = math.sqrt((1 - v1) / (1 + v1)) / r1
    return r1 / R1, q1 * R1, (math.atan2(tau, b) - math.atan2(tau0, b))


def planted_map(M, z0, s0, e=1e-6):
    """end point, derivative and angle of the half-echo map at z0 by differences of the RK4 map"""
    z0 = np.asarray(z0, float)
    cols = np.array([z0] + [z0 * (1 + sg * e * np.eye(2)[k]) for k in (0, 1) for sg in (1, -1)]).T
    end, ang = half(M, cols, s0, 400)
    Pm = np.stack([(end[:, 1 + 2 * k] - end[:, 2 + 2 * k]) / (2 * e * z0[k]) for k in (0, 1)], axis=1)
    return end[:, 0], Pm, ang[0]


def selftest():
    M = Flat()
    worst = 0.0
    for X0, P0, s0 in ((0.3, 3.0, 0.0), (0.6, 2.0, 0.4), (0.5, 1.0, -0.2)):
        e, ang = half(M, np.array([[X0], [P0]]), s0, 400)
        X1, P1, a1 = line(X0, P0, s0, s0 + M.h)
        worst = max(worst, abs(e[0, 0] / X1 - 1), abs(e[1, 0] / P1 - 1), abs(ang[0] - a1))
    e2, P, a2 = planted_map(M, [0.3, 3.0], 0.0)
    X1, P1, _ = line(0.3, 3.0, 0, M.h)
    d = 1e-6
    fd = np.array([[(line(0.3 * (1 + d), 3.0, 0, M.h)[i] - line(0.3 * (1 - d), 3.0, 0, M.h)[i]) / (0.6 * d) for i in range(2)],
                   [(line(0.3, 3.0 * (1 + d), 0, M.h)[i] - line(0.3, 3.0 * (1 - d), 0, M.h)[i]) / (6.0 * d) for i in range(2)]]).T
    jac = np.abs(P - fd).max()
    print(f"selftest: RK4 against the straight line {worst:.1e}, variational matrix against differences of the line {jac:.1e}")
    ok = worst < 1e-8 and jac < 1e-5
    print("selftest:", "ok" if ok else "FAILED")
    return ok


def cmd_check():
    M = Metric(ARGS[1])
    z = M.z
    xs, x1, n = float(z["xs"]), float(z["x1"]), M.n
    worst = dict(seam=0.0, relation=0.0, spline=0.0)
    X = np.exp(np.linspace(W0 + 0.05, -0.02, 400))
    for s in np.linspace(0.05, M.h - 0.05, 9):
        G, GX, Gb, GbX, g1 = M.at(s, X)
        worst["relation"] = max(worst["relation"], float(np.abs(GbX - (n - 1) * (G - Gb) / X).max() / np.abs(GbX).max()))
    st = z["s"]
    k = len(st) // 2
    sub = np.r_[0:k, k + 1:len(st)]
    Mx = Metric.__new__(Metric)
    Mx.h, Mx.n, Mx.nc, Mx.D, Mx.z, Mx.cache = M.h, M.n, M.nc, M.D, z, {}
    ext = np.r_[st[sub] - M.h, st[sub], st[sub] + M.h]
    cg, cb, g1 = (np.tile(z[q][sub], (3, 1) if z[q].ndim == 2 else 3) for q in ("cG", "cb", "g1"))
    Mx.spl = make_interp_spline(ext, np.c_[cg, cb, g1], k=5, axis=0)
    a, b = M.at(st[k], X), Mx.at(st[k], X)
    worst["spline"] = max(float(np.abs(a[i] - b[i]).max() / np.abs(a[i]).max()) for i in (0, 2))
    print(f"check {os.path.basename(ARGS[1])}: gb' = (n-1)(G-gb)/X to {worst['relation']:.1e}; the step at s = {st[k]:.4f} left out and "
          f"interpolated from its neighbors: G and gb to {worst['spline']:.1e}")
    return worst["relation"] < 1e-6 and worst["spline"] < 1e-6


def cmd_validate():
    M, s0 = Metric(ARGS[1]), float(KW.get("s0", 0))
    with open(os.path.join(HERE, "ring_map_fourth.csv")) as h:
        ref = [r for r in csv.DictReader(h) if r["set"] == "stored" and abs(float(r["D"]) - M.D) < 1e-9 and r["pair"] == "last"
               and float(r["x_im"]) == 0]
    found = rings(M, s0)
    ok = len(ref) == len(found) > 0
    for r in ref:
        t, tr = float(r["turns_re"]), float(r["trace_re"])
        m = min(found, key=lambda f: abs(f["turns"] - t), default=None)
        dt = abs(m["turns"] - t) if m else math.inf
        dtr = abs(m["trace"] - tr) / abs(tr) if m else math.inf
        print(f"stored x {float(r['x_re']):.6f} turns {t:.9f} trace {tr:.6f}: flow turns {m['turns']:.9f} trace {m['trace']:.6f}  "
              f"d turns {dt:.1e}  d trace/trace {dtr:.1e}" if m else "no ring")
        ok = ok and dt < 1e-6 and dtr < 1e-5
    print(f"validate {os.path.basename(ARGS[1])}: {len(found)} rings found, {len(ref)} stored:", "ok" if ok else "FAILED")
    return ok


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "table":
        build_table(ARGS[1], ARGS[2], int(KW.get("nc", 320)))
    elif cmd == "ring":
        cmd_ring()
    elif cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    elif cmd == "validate":
        sys.exit(0 if cmd_validate() else 1)
    elif cmd == "check":
        sys.exit(0 if cmd_check() else 1)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
