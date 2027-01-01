#!/usr/bin/env python3
"""Light rings (closed rays of the half-echo map) of a solution of flow_period, read from its flow without the RT gauge.

    flow_rings.py table SOL.txt OUT.npz [--bin=FLOW_PERIOD] [--nc=128]   the metric of a solution: `flow_period metric` at each step of
                                                             each piece, as Chebyshev series in ln X of G and gb
    flow_rings.py ring TABLE.npz ... [--guess=X,P] [--csv=FILE] [--s0=0]   every closed ray of the half-echo map (a net of starts when
                                                             there is no guess), with turns and trace of its return map
    flow_rings.py selftest [--mutate=clock|angle]             the ray equations on Minkowski space (G = gb = g1 = 1), where a ray is a
                                                             straight line, against that line; a mutation must exit 1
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
its derivative, both independent of the gauge.  Only the region exp(-4.6) = 0.0101 <= X < 1 is tabled (the core of the grid ends there).
Needs numpy, scipy, and the binary of solver/newmath/flow_period (cargo build --release there)."""
import csv, math, os, subprocess, sys
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.interpolate import BSpline, make_interp_spline
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
BIN = os.path.expanduser(KW.get("bin", os.path.join(HERE, "flow_period", "target", "release", "flow_period")))
W0 = -4.6          # ln X, the table's lower end; every piece has log domains from here (deeper pieces have more)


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
    """G and gb of one step at ln X = w (W0 <= w <= 0): the polynomials of the log domains, the series above ln X = -x1"""
    m, k = pc["m"], pc["k"]
    p, G, gb = rec[2:2 + m], rec[2 + m:2 + 2 * m], rec[2 + 2 * m:2 + 3 * m]
    gs, gbs = rec[2 + 3 * m:2 + 3 * m + k + 1], rec[2 + 3 * m + k + 1:]
    out = np.empty((2, len(w)))
    for q, (F, S) in enumerate(((G, gs), (gb, gbs))):
        ser = w > -x1
        if ser.any():
            out[q, ser] = np.polynomial.polynomial.polyval(w[ser] / xs, S)
        for lo, n in pc["dom"]:
            a, b = math.log(pc["x"][lo]), math.log(pc["x"][lo + n - 1])
            m_ = ~ser & (w >= a - 1e-14) & (w <= b + 1e-14)
            if m_.any():
                out[q, m_] = bary(2 * (w[m_] - a) / (b - a) - 1, F[lo:lo + n])
    return out


def build_table(sol, out, nc=128):
    """the metric functions of a solution as Chebyshev series in ln X on [W0, 0] for every step of the half period"""
    head = open(sol).read(400).split("\n")
    spec = head[3].split()
    xs, x1 = float(spec[7]), float(spec[6])
    dump = out + ".dump"
    r = subprocess.run([BIN, "metric", sol, dump], capture_output=True, text=True, check=True).stdout.split()
    D, h, S = float(r[1]), float(r[3]), int(r[5])
    pieces = read_dump(dump)
    for pc in pieces:
        assert math.log(pc["x"][pc["dom"][0][0]]) <= W0 + 1e-9, "the log domains start above the table"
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
    np.savez_compressed(out, D=D, h=h, S=S, s=np.array(s), g1=np.array(g1), cG=np.array(cG), cb=np.array(cb), xs=xs, x1=x1)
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
        self.dG = C.chebder
        self.z = z

    def at(self, s, X, deriv=True):
        """(G, G_X, gb, gb_X, g1) at s and the array X"""
        v = self.spl((s + 0.0) % self.h + self.h)
        nc = self.nc
        cg, cb, g1 = v[:nc], v[nc:2 * nc], v[2 * nc]
        w = np.log(np.where(X > 0, X, np.nan))
        zz = 2 * (w - W0) / (0 - W0) - 1
        zz = np.where(np.abs(zz) <= 1, zz, np.nan)
        sc = 2 / (0 - W0) / X
        G, Gb = C.chebval(zz, cg), C.chebval(zz, cb)
        return G, C.chebval(zz, C.chebder(cg)) * sc, Gb, C.chebval(zz, C.chebder(cb)) * sc, g1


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


def half(M, z0, s0, nsteps=200, T=None):
    """the half-echo map by RK4 for a batch z0 = (2, B) from s0: end point, angle"""
    T = M.h if T is None else T
    dt = T / nsteps
    z = np.vstack([z0, np.zeros(z0.shape[1])])
    for k in range(nsteps):
        s = s0 + k * dt
        a = rhs(M, s, z)
        b = rhs(M, s + dt / 2, z + dt / 2 * a)
        c = rhs(M, s + dt / 2, z + dt / 2 * b)
        d = rhs(M, s + dt, z + dt * c)
        z = z + dt / 6 * (a + 2 * b + 2 * c + d)
    return z[:2], z[2]


def half_exact(M, z0, s0, rtol=1e-12):
    """the half-echo map with the variational equation (by central differences of the field), DOP853: end point, derivative, angle"""
    def f(s, y):
        X, P = y[0], y[1]
        e = 1e-6
        base = np.array([[X, X + e * X, X - e * X, X, X], [P, P, P, P + e * P, P - e * P], [0, 0, 0, 0, 0]])
        r = rhs(M, s, base)
        J = np.array([[(r[0, 1] - r[0, 2]) / (2 * e * X), (r[0, 3] - r[0, 4]) / (2 * e * P)],
                      [(r[1, 1] - r[1, 2]) / (2 * e * X), (r[1, 3] - r[1, 4]) / (2 * e * P)]])
        F = y[3:7].reshape(2, 2)
        return np.r_[r[0, 0], r[1, 0], r[2, 0], (J @ F).ravel()]
    sol = solve_ivp(f, (s0, s0 + M.h), np.r_[z0, 0.0, 1, 0, 0, 1], method="DOP853", rtol=rtol, atol=rtol * 1e-2)
    y = sol.y[:, -1]
    return y[:2], y[3:7].reshape(2, 2), y[2], sol


def newton(M, z, s0, it=40):
    z = np.array(z, float)
    for _ in range(it):
        try:
            e, P, ang, _ = half_exact(M, z, s0)
        except Exception:
            return None
        if not (np.isfinite(e).all() and np.isfinite(P).all()):
            return None
        dz = np.linalg.solve(P - np.eye(2), z - e)
        lam = min(1.0, 0.3 * z[0] / max(abs(dz[0]), 1e-300), 0.3 * z[1] / max(abs(dz[1]), 1e-300))
        z = z + lam * dz
        if z.min() <= 0:
            return None
        if abs(dz[0]) < 1e-12 * z[0] and abs(dz[1]) < 1e-12 * z[1]:
            break
    else:
        return None
    e, P, ang, sol = half_exact(M, z, s0)
    X = sol.y[0]
    return dict(X=z[0], P=z[1], turns=ang / (2 * math.pi), trace=float(np.trace(P)), det=float(np.linalg.det(P)),
                residual=float(np.abs(e - z).max()), xmin=float(X.min()), xmax=float(X.max()))


def rings(M, s0=0.0, nx=200, npp=200, nsteps=100):
    np.seterr(all="ignore")
    """closed rays: a net of starts in (ln X, ln P) on the half-echo map, the starts with the smallest |map - id| go to Newton"""
    lx = np.linspace(math.log(0.02), math.log(0.99), nx)
    lp = np.linspace(math.log(0.02), math.log(100.0), npp)
    A, B = np.meshgrid(lx, lp, indexing="ij")
    z0 = np.exp(np.vstack([A.ravel(), B.ravel()]))
    e, ang = half(M, z0, s0, nsteps)
    with np.errstate(all="ignore"):
        d = np.abs(np.log(e / z0)).max(0)
    d = np.where(np.isfinite(d), d, 1e9).reshape(nx, npp)
    starts = [(i, j) for i in range(1, nx - 1) for j in range(1, npp - 1) if d[i, j] <= d[i - 1:i + 2, j - 1:j + 2].min() and d[i, j] < 0.6]
    found = []
    for i, j in sorted(starts, key=lambda t: d[t]):
        r = newton(M, (math.exp(lx[i]), math.exp(lp[j])), s0)
        if r and r["residual"] < 1e-9 and all(abs(r["X"] - f["X"]) > 1e-6 or abs(r["P"] - f["P"]) > 1e-6 for f in found):
            found.append(r)
    return sorted(found, key=lambda r: r["X"])


# ---------------------------------------------------------------------------------------------- commands
FIELDS = ["table", "D", "h", "s0", "X", "P", "turns", "trace", "det", "residual", "X_path_min", "X_path_max"]


def out_rows(M, name, s0, found):
    rows = [[name, f"{M.D:g}", f"{M.h:.12g}", f"{s0:g}", f"{r['X']:.10g}", f"{r['P']:.10g}", f"{r['turns']:.10g}", f"{r['trace']:.10g}",
             f"{abs(r['det'] - 1):.1e}", f"{r['residual']:.1e}", f"{r['xmin']:.8g}", f"{r['xmax']:.8g}"] for r in found]
    if "csv" in KW and rows:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new:
                w.writerow(FIELDS)
            w.writerows(rows)
    return rows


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


def selftest():
    M = Flat()
    worst = 0.0
    for X0, P0, s0 in ((0.3, 3.0, 0.0), (0.6, 2.0, 0.4), (0.5, 1.0, -0.2)):
        e, ang = half(M, np.array([[X0], [P0]]), s0, 400)
        X1, P1, a1 = line(X0, P0, s0, s0 + M.h)
        worst = max(worst, abs(e[0, 0] / X1 - 1), abs(e[1, 0] / P1 - 1), abs(ang[0] - a1))
    e2, P, a2, _ = half_exact(M, [0.3, 3.0], 0.0)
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
    Mx.h, Mx.n, Mx.nc, Mx.D, Mx.z = M.h, M.n, M.nc, M.D, z
    ext = np.r_[st[sub] - M.h, st[sub], st[sub] + M.h]
    cg, cb, g1 = (np.tile(z[q][sub], (3, 1) if z[q].ndim == 2 else 3) for q in ("cG", "cb", "g1"))
    Mx.spl = make_interp_spline(ext, np.c_[cg, cb, g1], k=5, axis=0)
    a, b = M.at(st[k], X), Mx.at(st[k], X)
    worst["spline"] = max(float(np.abs(a[i] - b[i]).max() / np.abs(a[i]).max()) for i in (0, 2))
    print(f"check {os.path.basename(ARGS[1])}: gb' = (n-1)(G-gb)/X to {worst['relation']:.1e}; the step at s = {st[k]:.4f} left out and "
          f"interpolated from its neighbors: G and gb to {worst['spline']:.1e}")
    return worst["relation"] < 1e-6 and worst["spline"] < 1e-6


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "table":
        build_table(ARGS[1], ARGS[2], int(KW.get("nc", 128)))
    elif cmd == "ring":
        cmd_ring()
    elif cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    elif cmd == "check":
        sys.exit(0 if cmd_check() else 1)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
