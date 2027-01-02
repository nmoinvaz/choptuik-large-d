#!/usr/bin/env python3
"""The misfit of the flow over the plane of the half period h and the amplitude A of the field at the center.

With h and A held, the closing error of S pieces of the half period (F, in the norm of misfit.rs) is made to vanish by two
scalar forcings along two fixed directions of the residual space:

    F(x; h) + s1 v1 + s2 v2 = 0,   A(x) = A0,   phase row,      unknowns x (all piece starts), s1, s2.

A(x) is the rms over the pieces of H at X = 0 (one period sampled at S equally spaced clocks, so it does not depend on the
time origin that the phase row fixes). The bordered matrix [[dF, V], [phase, 0], [dA, 0]] is square. A solution of the
flow is a zero of s = s1 + i s2 in the plane (h, A0), and the turning of s along a closed loop is the number of zeros inside.
All is done in the weights of the norm: x~_j = L_j u_j with L_j^T L_j the Gram matrix of piece j, so the singular values of
dF are those of the operator between normed spaces, and |s| is a norm of the forcing, as mu of period_scan4.py (g below is
the same number: S |s| / (h |x~|)).

  plane_map4.py frame STATE --out DIR                     singular values of dF at the solution STATE, and the frame V of its two
                                                          smallest left singular vectors (DIR/frame.npy)
  plane_map4.py amp STATE                                 h and A of a state
  plane_map4.py walk STATE --frame F --to H A --out DIR   straight line in (h, A0) from the state's (h, A) to (H, A)
  plane_map4.py loop STATE --frame F --center H A --radius RH RA --out DIR    one closed loop (ellipse), its winding of s
  plane_map4.py verify CSV [--mutate=...]                 checks of a step (the exit code is 1 when one fails)

Needs the flow_period binary (FLOW_PERIOD_BIN, as period_scan4.py). Floats are float64 except the residuals, which the program
forms in double-double. No 80-bit np.longdouble.
"""
import argparse
import csv
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from period_scan4 import Server, parse  # noqa: E402

FIELDS = ["kind", "label", "idx", "param", "h", "A0", "A", "s1", "s2", "smag", "g", "iters", "sigK", "vrot", "step",
          "seconds", "status", "state"]


class Lev:
    """The linearization of one iterate in the weighted coordinates: square matrix F, residual rt, rows of phase and of A."""

    def __init__(self, d):
        meta = open(f"{d}/meta.txt").read().split("\n")
        self.S, self.h, self.D = int(meta[0].split()[0]), float(meta[0].split()[1]), float(meta[0].split()[2])
        S = self.S
        self.mm = [int(v) for v in meta[1].split()]
        self.m1 = [int(v) for v in meta[2].split()]
        self.rows = [int(v) for v in meta[3].split()]
        mm = self.mm
        self.off = np.concatenate([[0], np.cumsum(mm)])
        self.ro = np.concatenate([[0], np.cumsum([mm[(j + 1) % S] for j in range(S)])])
        self.N = N = int(self.off[-1])
        r = np.fromfile(f"{d}/r.bin")
        J = np.fromfile(f"{d}/J.bin")
        Q = np.fromfile(f"{d}/Q.bin")
        self.u = np.fromfile(f"{d}/u.bin")
        ph = np.fromfile(f"{d}/phase.bin")
        jo = np.concatenate([[0], np.cumsum([mm[(j + 1) % S] * mm[j] for j in range(S)])])
        qo = 0
        self.L, self.Li = [], []
        for j in range(S):
            m1, k1 = self.m1[j], mm[j] - self.m1[j]
            wn = Q[qo:qo + m1]
            tl = Q[qo + m1:qo + m1 + self.rows[j] * k1].reshape(self.rows[j], k1)
            qo += m1 + self.rows[j] * k1
            q = np.zeros((m1 + self.rows[j], mm[j]))
            q[np.arange(m1), np.arange(m1)] = wn
            q[m1:, m1:] = tl
            L = sla.cholesky(q.T @ q, lower=False)
            self.L.append(L)
            self.Li.append(sla.solve_triangular(L, np.eye(mm[j])))
        F = np.zeros((N, N))
        self.rt = np.zeros(N)
        self.xt = np.zeros(N)
        for j in range(S):
            k = (j + 1) % S
            Jj = J[jo[j]:jo[j + 1]].reshape(mm[k], mm[j])
            F[self.ro[j]:self.ro[j + 1], self.off[j]:self.off[j + 1]] = self.L[k] @ Jj @ self.Li[j]
            F[self.ro[j]:self.ro[j + 1], self.off[k]:self.off[k + 1]] += (1.0 if k == 0 else -1.0) * np.eye(mm[k])
            self.rt[self.ro[j]:self.ro[j + 1]] = self.L[k] @ r[self.ro[j]:self.ro[j + 1]]
            self.xt[self.off[j]:self.off[j + 1]] = self.L[j] @ self.u[self.off[j]:self.off[j + 1]]
        self.F = F
        self.H0 = np.array([self.u[self.off[j]] for j in range(S)])
        self.A = float(np.sqrt(np.mean(self.H0 ** 2)))
        self.p = np.zeros(N)
        self.p[:mm[0]] = (ph / np.linalg.norm(ph)) @ self.Li[0]
        self.a = np.zeros(N)
        for j in range(S):
            self.a[self.off[j]:self.off[j + 1]] = self.H0[j] / (S * self.A) * self.Li[j][0]
        self.xn = float(np.linalg.norm(self.xt))

    def raw(self, dx):
        """a weighted step as the raw step of the unknowns"""
        return np.concatenate([self.Li[j] @ dx[self.off[j]:self.off[j + 1]] for j in range(self.S)])

    def weighted_res(self, r):
        S = self.S
        return np.concatenate([self.L[(j + 1) % S] @ r[self.ro[j]:self.ro[j + 1]] for j in range(S)])

    def border(self, V):
        N = self.N
        K = np.zeros((N + 2, N + 2))
        K[:N, :N] = self.F
        K[:N, N:] = V
        K[N, :N] = self.p
        K[N + 1, :N] = self.a
        return K


def sigma_min(lu, n=30):
    """the smallest singular value of a matrix from its LU, by inverse iteration on (K^T K)^-1"""
    rng = np.random.default_rng(1)
    x = rng.standard_normal(lu[0].shape[0])
    x /= np.linalg.norm(x)
    lam = 1.0
    for _ in range(n):
        y = sla.lu_solve(lu, x, trans=1)
        z = sla.lu_solve(lu, y)
        lam = np.linalg.norm(z)
        x = z / lam
    return 1.0 / math.sqrt(lam)


def lowdin(Y):
    w, U = np.linalg.eigh(Y.T @ Y)
    return Y @ (U / np.sqrt(w)) @ U.T


def update_frame(F, V, iters=3):
    """V moved toward the two smallest left singular vectors of F: (F F^T)^-1 applied and the result symmetrically
    orthonormalized, so the frame does not turn on its own. Returns the new frame and the angle between the two frames."""
    lu = sla.lu_factor(F)
    Y = V
    for _ in range(iters):
        Y = sla.lu_solve(lu, sla.lu_solve(lu, Y), trans=1)
        Y = lowdin(Y / np.linalg.norm(Y, axis=0))
    sv = np.linalg.svd(V.T @ Y, compute_uv=False)
    return Y, float(np.arccos(min(1.0, sv.min())))


class Plane:
    def __init__(self, state, keys, workdir, V, mutate=None):
        self.srv = Server(state, keys, workdir)
        self.V = V.copy()
        self.mutate = mutate
        self.lev = None
        self.sigref = None
        self.vmode = "never"
        self.vlag = 10.0

    def close(self):
        self.srv.close()

    def jac(self):
        a = parse(self.srv.cmd(f"jac {self.srv.dir}"))
        self.lev = Lev(self.srv.dir)
        return a

    def newton(self, h, A0, maxit=8, tol=1e-12):
        """Newton's method for the bordered system at (h, A0). Returns (s, iterations, status, relative size of the last step)."""
        srv = self.srv
        srv.cmd(f"h {h!r}")
        s = np.zeros(2)
        status, rel = "maxit", 1.0
        for it in range(1, maxit + 1):
            self.jac()
            lev = self.lev
            N = lev.N
            K = lev.border(self.V)
            lu = sla.lu_factor(K)
            sol = sla.lu_solve(lu, np.concatenate([-lev.rt, [0.0, A0 - lev.A]]))
            dx, s = sol[:N], sol[N:]
            rel = float(np.linalg.norm(dx) / lev.xn)
            m0 = math.hypot(np.linalg.norm(lev.rt + self.V @ s), lev.A - A0)
            step = lev.raw(dx)
            ok = False
            lam = 1.0
            for _ in range(8):
                (lam * step).astype("<f8").tofile(f"{srv.dir}/step.bin")
                t = srv.cmd(f"try {srv.dir}/step.bin 1.0 {srv.dir}/rtry.bin")
                if t != "fail":
                    rt = lev.weighted_res(np.fromfile(f"{srv.dir}/rtry.bin"))
                    a_new = math.sqrt(np.mean((lev.H0 + lam * np.array([step[lev.off[j]] for j in range(lev.S)])) ** 2))
                    m1 = math.hypot(np.linalg.norm(rt + self.V @ s), a_new - A0)
                    if m1 <= m0 or rel < 1e-9:
                        ok = True
                        break
                lam /= 2
            if not ok:
                return s, it, "linesearch", rel
            srv.cmd("accept")
            if rel < tol:
                status = "ok"
                break
        return s, it, status, rel


def stats(lev, s, h):
    g = lev.S * float(np.linalg.norm(s)) / (h * lev.xn)
    return g


def save_frame(path, V, meta):
    np.savez(path, V=V, **meta)


def cmd_frame(a):
    os.makedirs(a.out, exist_ok=True)
    V0 = np.zeros((1, 2))
    p = Plane(a.state, a.keys, a.out, V0)
    p.jac()
    lev = p.lev
    print(f"S {lev.S} N {lev.N} h {lev.h!r} A {lev.A!r} mu-residual rt {np.linalg.norm(lev.rt):.3e}", flush=True)
    t = time.time()
    U, sv, Wt = np.linalg.svd(lev.F)
    print(f"svd {time.time() - t:.0f} s; smallest singular values:", " ".join(f"{v:.3e}" for v in sv[-8:][::-1]), flush=True)
    print("largest:", " ".join(f"{v:.3e}" for v in sv[:3]))
    V = U[:, -2:][:, ::-1].copy()
    if a.mutate == "swapv":
        V = V[:, ::-1].copy()
    np.savez(os.path.join(a.out, "frame.npz"), V=V, sv=sv, h=lev.h, A=lev.A)
    K = lev.border(V)
    lu = sla.lu_factor(K)
    print(f"bordered matrix: smallest singular value {sigma_min(lu):.4e}", flush=True)
    p.close()


def cmd_amp(a):
    p = Plane(a.state, a.keys, a.out, np.zeros((1, 2)))
    p.jac()
    print(f"h {p.lev.h!r} period {2 * p.lev.h!r} A {p.lev.A!r}")
    p.close()


def append(path, r):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        wr = csv.DictWriter(fh, FIELDS)
        if new:
            wr.writeheader()
        wr.writerow({k: r.get(k, "") for k in FIELDS})


def point(p, kind, label, idx, param, h, A0, csvp, statedir, update=True):
    t = time.time()
    s, its, st, rel = p.newton(h, A0)
    lev = p.lev
    vrot = 0.0
    sigK = sigma_min(sla.lu_factor(lev.border(p.V)))
    if p.sigref is None:
        p.sigref = sigK
    if st == "ok" and (p.vmode == "always" or (p.vmode == "lag" and sigK < p.sigref / p.vlag)):
        p.V, vrot = update_frame(lev.F, p.V)
        sigK = sigma_min(sla.lu_factor(lev.border(p.V)))
        p.sigref = sigK
    os.makedirs(statedir, exist_ok=True)
    path = os.path.join(statedir, f"{label}_{idx:04d}.txt")
    p.srv.cmd(f"save {path}")
    r = dict(kind=kind, label=label, idx=idx, param=f"{param:.8f}", h=f"{h:.10f}", A0=f"{A0:.10f}", A=f"{lev.A:.10f}",
             s1=f"{s[0]:.6e}", s2=f"{s[1]:.6e}", smag=f"{np.linalg.norm(s):.6e}", g=f"{stats(lev, s, h):.4e}", iters=its,
             sigK=f"{sigK:.4e}", vrot=f"{vrot:.3e}", step=f"{rel:.1e}", seconds=f"{time.time() - t:.0f}", status=st, state=path)
    append(csvp, r)
    print(label, idx, f"param {param:.5f} h {h:.6f} A0 {A0:.6f} s ({s[0]:.3e}, {s[1]:.3e}) |s| {np.linalg.norm(s):.3e} "
          f"it {its} sigK {sigK:.3e} vrot {vrot:.1e} {st} {time.time() - t:.0f} s", flush=True)
    np.save(os.path.join(statedir, f"{label}_{idx:04d}_V.npy"), p.V)
    return s, its, st, sigK, np.array(lev.u)


def cmd_walk(a):
    os.makedirs(a.out, exist_ok=True)
    fr = np.load(a.frame)
    V = fr["V"]
    if a.mutate == "swapv":
        V = V[:, ::-1].copy()
    p = Plane(a.state, a.keys, a.out, V)
    p.vmode, p.vlag = a.vmode, a.vlag
    p.jac()
    h0, A0 = p.lev.h, p.lev.A
    h1, A1 = a.to
    csvp = os.path.join(a.out, a.csv)
    sdir = os.path.join(a.out, "states")
    tau, dtau, idx = 0.0, a.dtau, 0
    sig0 = None
    prev = None
    while tau < 1.0 - 1e-12:
        t2 = min(1.0, tau + dtau)
        hh, AA = h0 + (h1 - h0) * t2, A0 + (A1 - A0) * t2
        keep_u, keep_V = np.array(p.lev.u), p.V.copy()
        s, its, st, sigK, u = point(p, "walk", a.label, idx + 1, t2, hh, AA, csvp, sdir)
        if sig0 is None:
            sig0 = sigK
        if st != "ok" or its > a.maxiter:
            print("  retry with half the step", flush=True)
            p.V = keep_V
            from period_scan4 import set_u
            set_u(p.srv, keep_u)
            dtau /= 2
            if dtau < a.dtau_min:
                print("STOP: step below", a.dtau_min, flush=True)
                return 1
            continue
        idx += 1
        tau = t2
        if sigK < sig0 / 100:
            print(f"STOP: the bordered matrix's smallest singular value fell by more than 100: {sig0:.3e} -> {sigK:.3e}")
            return 1
        if its <= 3:
            dtau = min(a.dtau_max, dtau * 1.5)
    p.close()
    return 0


def cmd_loop(a):
    os.makedirs(a.out, exist_ok=True)
    fr = np.load(a.frame)
    V = fr["V"]
    if a.mutate == "swapv":
        V = V[:, ::-1].copy()
    p = Plane(a.state, a.keys, a.out, V)
    p.vmode, p.vlag = a.vmode, a.vlag
    p.jac()
    hc, Ac = a.center
    rh, rA = a.radius
    csvp = os.path.join(a.out, a.csv)
    sdir = os.path.join(a.out, "states")
    from period_scan4 import set_u
    ang, idx, th, dth = [], 0, 0.0, 2 * math.pi / a.n
    # approach: from the state's point to the loop's start along a straight line
    s0 = None
    first = True
    targets = []
    h0, A0 = p.lev.h, p.lev.A
    hs, As = hc + rh, Ac
    dtau, tau = 0.25, 0.0
    while tau < 1.0 - 1e-12:
        t2 = min(1.0, tau + dtau)
        keep_u, keep_V = np.array(p.lev.u), p.V.copy()
        s, its, st, sigK, u = point(p, "approach", a.label, idx + 1, t2, h0 + (hs - h0) * t2, A0 + (As - A0) * t2, csvp, sdir)
        if st != "ok" or its > a.maxiter:
            p.V = keep_V
            set_u(p.srv, keep_u)
            dtau /= 2
            if dtau < 1e-3:
                return 1
            continue
        idx += 1
        tau = t2
        if its <= 4:
            dtau = min(0.25, dtau * 1.5)
    start_u, start_V, s_start = np.array(p.lev.u), p.V.copy(), s.copy()
    hist = [(0.0, np.array(p.lev.u))]
    angles = [math.atan2(s[1], s[0])]
    k = 0
    dth = 2 * math.pi / a.n
    cur = 0.0
    while cur < 2 * math.pi - 1e-12:
        t2 = min(2 * math.pi, cur + dth)
        keep_u, keep_V = np.array(p.lev.u), p.V.copy()
        if len(hist) > 1:
            (t0, u0), (t1, u1) = hist[-2], hist[-1]
            set_u(p.srv, u1 + (u1 - u0) * (t2 - t1) / (t1 - t0))
        s, its, st, sigK, u = point(p, "loop", a.label, idx + 1, t2, hc + rh * math.cos(t2), Ac + rA * math.sin(t2), csvp, sdir)
        if st != "ok" or its > a.maxiter:
            p.V = keep_V
            set_u(p.srv, keep_u)
            dth /= 2
            if dth < 1e-3:
                print("STOP: loop step too small")
                return 1
            continue
        idx += 1
        cur = t2
        hist.append((cur, np.array(p.lev.u)))
        angles.append(math.atan2(s[1], s[0]))
        if its <= 5:
            dth = min(2 * math.pi / a.n, dth * 1.5)
    d = np.diff(angles)
    d = (d + math.pi) % (2 * math.pi) - math.pi
    wind = d.sum() / (2 * math.pi)
    sv = np.linalg.svd(start_V.T @ p.V, compute_uv=False)
    close = float(np.linalg.norm(s - s_start))
    print(f"WINDING {wind:+.4f} loop {a.label} points {len(angles) - 1} max angle step {np.abs(d).max():.3f} "
          f"frame angle after the loop {math.acos(min(1.0, sv.min())):.2e} |s_end - s_start| {close:.2e}", flush=True)
    append(os.path.join(a.out, "winding.csv") if False else csvp, dict(kind="winding", label=a.label, idx=idx, param=f"{wind:.6f}",
           smag=f"{close:.3e}", vrot=f"{math.acos(min(1.0, sv.min())):.3e}", status="ok"))
    p.close()
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["frame", "amp", "walk", "loop", "verify"])
    ap.add_argument("state", nargs="?")
    ap.add_argument("--keys", nargs="*", default=["pieces=20", "n0=14", "nn=16", "nf=12", "k=30"])
    ap.add_argument("--out", default=".")
    ap.add_argument("--csv", default="points.csv")
    ap.add_argument("--label", default="w")
    ap.add_argument("--frame")
    ap.add_argument("--to", type=float, nargs=2)
    ap.add_argument("--center", type=float, nargs=2)
    ap.add_argument("--radius", type=float, nargs=2)
    ap.add_argument("--n", type=int, default=16)
    ap.add_argument("--dtau", type=float, default=0.05)
    ap.add_argument("--dtau-max", dest="dtau_max", type=float, default=0.1)
    ap.add_argument("--dtau-min", dest="dtau_min", type=float, default=1e-3)
    ap.add_argument("--maxiter", type=int, default=5)
    ap.add_argument("--vmode", choices=["never", "lag", "always"], default="never",
                    help="when the frame V is moved toward the two smallest left singular vectors: never, when the bordered "
                         "matrix's smallest singular value has fallen by --vlag since the last move, or at every point")
    ap.add_argument("--vlag", type=float, default=10.0)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    return {"frame": cmd_frame, "amp": cmd_amp, "walk": cmd_walk, "loop": cmd_loop}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
