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


def plane_frame(F, p, a, Vprev):
    """The plane that the bordered matrix needs to be nonsingular for every F that can be inverted: the forcing V must lie
    outside F(C), C = ker p and ker a, and the left null space of F restricted to C is span(F^-T p, F^-T a). With that plane
    [[F, V], [p, 0], [a, 0]] is nonsingular whenever F is invertible and p, a are independent: its Schur complement is the Gram
    matrix of F^-T p, F^-T a. The basis inside the plane is moved from Vprev by projecting it and orthonormalizing it
    symmetrically, so it does not turn by itself. Returns the basis, the angle between the two planes, and the
    ratio of the two columns' independent parts."""
    lu = sla.lu_factor(F)
    Y = sla.lu_solve(lu, np.stack([p, a], axis=1), trans=1)
    Y /= np.linalg.norm(Y, axis=0)
    Q, R = np.linalg.qr(Y)
    ratio = abs(R[1, 1]) / abs(R[0, 0])
    if Vprev is None or Vprev.shape != Q.shape:
        return Q, 0.0, ratio
    U, sv, Wt = np.linalg.svd(Q.T @ Vprev)
    return Q @ (U @ Wt), float(np.arccos(min(1.0, sv.min()))), ratio


class Plane:
    """A server and the frame V. newton() is a chord iteration on the bordered system that refreshes the Jacobian when the
    steps stop shrinking; tangent() is the Euler predictor along a path of (h, A0)."""

    def __init__(self, state, keys, workdir, V, mutate=None):
        self.srv = Server(state, keys, workdir)
        self.V = V.copy()
        self.mutate = mutate
        self.lev = None
        self.lu = None
        self.rt = None
        self.sigref = None
        self.verbose = False
        self.vmode = "never"
        self.vlag = 10.0
        self.vrot = 0.0
        self.vtilt = 0.05
        self.pratio = float("nan")
        self.h = None
        self.jacs = 0

    def close(self):
        self.srv.close()

    def jac(self, newframe=False):
        self.srv.cmd(f"jac {self.srv.dir}")
        self.lev = Lev(self.srv.dir)
        self.jacs += 1
        if newframe and self.vmode in ("plane", "slow"):
            Vn, self.vrot, self.pratio = plane_frame(self.lev.F, self.lev.p, self.lev.a, self.V)
            if self.vmode == "slow" and self.vrot > self.vtilt:
                mu = self.vtilt / self.vrot
                Vn = lowdin((1 - mu) * self.V + mu * Vn)
                self.vrot = float(np.arccos(min(1.0, np.linalg.svd(self.V.T @ Vn, compute_uv=False).min())))
            self.V = Vn
        self.lu = sla.lu_factor(self.lev.border(self.V))
        self.rt = self.lev.rt
        self.A = self.lev.A
        self.h = self.lev.h

    def set_h(self, h):
        self.srv.cmd(f"h {h!r}")
        self.h = h

    def resid(self, step):
        """weighted residual and center amplitude at u + step (None when the orbit cannot be evolved); sets the trial"""
        lev, srv = self.lev, self.srv
        np.asarray(step, dtype="<f8").tofile(f"{srv.dir}/step.bin")
        if srv.cmd(f"try {srv.dir}/step.bin 1.0 {srv.dir}/rtry.bin") == "fail":
            return None
        rt = lev.weighted_res(np.fromfile(f"{srv.dir}/rtry.bin"))
        a = math.sqrt(np.mean((lev.H0 + np.array([step[lev.off[j]] for j in range(lev.S)])) ** 2))
        return rt, a

    def newton(self, h, A0, maxit=25, tol=1e-12):
        """Returns (s, iterations, status, last relative step). The Jacobian is the one of the start of the point, and is
        made again when a step is more than half the one before (self.jacs counts them)."""
        self.set_h(h)
        self.jac(newframe=True)
        lev = self.lev
        N = lev.N
        rt, A = self.rt, self.A
        prev, s, rel, status = None, np.zeros(2), 1.0, "maxit"
        for it in range(1, maxit + 1):
            sol = sla.lu_solve(self.lu, np.concatenate([-rt, [0.0, A0 - A]]))
            dx, s = sol[:N], sol[N:]
            rel = float(np.linalg.norm(dx) / lev.xn)
            if self.verbose:
                print(f"    it {it} |rt| {np.linalg.norm(rt):.3e} rel dx {rel:.3e} s ({s[0]:.3e}, {s[1]:.3e}) A-A0 {A - A0:.2e}", flush=True)
            if rel < tol:
                status = "ok"
                break
            if rel > 5.0:
                return s, it, "diverged", rel
            r = self.resid(lev.raw(dx))
            if r is None:
                return s, it, "tryfail", rel
            self.srv.cmd("accept")
            rt, A = r
            self.rt, self.A = rt, A
            lev.H0 = lev.H0 + np.array([lev.raw(dx)[lev.off[j]] for j in range(lev.S)])
            lev.u = lev.u + lev.raw(dx)
            if prev is not None and rel > 0.5 * prev and rel > 1e-9:
                self.jac()
                lev = self.lev
                rt, A = self.rt, self.A
                prev = None
            else:
                prev = rel
        return s, it, status, rel

    def tangent(self, dhdt, dAdt):
        """d(raw unknowns)/dt and ds/dt along a path of (h, A0) from the converged point (self.lu is its bordered matrix)"""
        lev = self.lev
        h0 = self.h
        zero = np.zeros(lev.N)
        r0 = self.resid(zero)[0]
        eps = 1e-6
        self.set_h(h0 + eps)
        r1 = self.resid(zero)[0]
        self.set_h(h0)
        drdh = (r1 - r0) / eps
        sol = sla.lu_solve(self.lu, np.concatenate([-drdh * dhdt, [0.0, dAdt]]))
        return lev.raw(sol[:lev.N]), sol[lev.N:]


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
    Vp, _, ratio = plane_frame(lev.F, lev.p, lev.a, None)
    print(f"plane frame: independent part of the second column {ratio:.3e}; angle between the plane and the two smallest singular "
          f"vectors {float(np.arccos(min(1.0, np.linalg.svd(V.T @ Vp, compute_uv=False).min()))):.3e}", flush=True)
    if a.mutate == "swapv":
        Vp = Vp[:, ::-1].copy()
    V = Vp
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


def point(p, kind, label, idx, param, h, A0, csvp, statedir):
    t = time.time()
    j0 = p.jacs
    s, its, st, rel = p.newton(h, A0)
    lev = p.lev
    vrot = p.vrot if p.vmode in ("plane", "slow") else 0.0
    sigK = sigma_min(p.lu) if st == "ok" else float("nan")
    if p.sigref is None:
        p.sigref = sigK
    if st == "ok" and (p.vmode == "always" or (p.vmode == "lag" and sigK < p.sigref / p.vlag)):
        p.V, vrot = update_frame(lev.F, p.V)
        p.lu = sla.lu_factor(lev.border(p.V))
        sigK = sigma_min(p.lu)
        p.sigref = sigK
    os.makedirs(statedir, exist_ok=True)
    path = os.path.join(statedir, f"{label}_{idx:04d}.txt")
    if st == "ok":
        p.srv.cmd(f"save {path}")
        np.save(os.path.join(statedir, f"{label}_{idx:04d}_V.npy"), p.V)
    r = dict(kind=kind, label=label, idx=idx, param=f"{param:.8f}", h=f"{h:.10f}", A0=f"{A0:.10f}", A=f"{p.A:.10f}",
             s1=f"{s[0]:.6e}", s2=f"{s[1]:.6e}", smag=f"{np.linalg.norm(s):.6e}", g=f"{stats(lev, s, h):.4e}", iters=its,
             sigK=f"{sigK:.4e}", vrot=f"{vrot:.3e}", step=f"{rel:.1e}", seconds=f"{time.time() - t:.0f}", status=st,
             state=path if st == "ok" else "")
    append(csvp, r)
    print(label, idx, f"param {param:.5f} h {h:.6f} A0 {A0:.6f} s ({s[0]:.3e}, {s[1]:.3e}) |s| {np.linalg.norm(s):.3e} "
          f"it {its} jacs {p.jacs - j0} sigK {sigK:.3e} vrot {vrot:.1e} {st} {time.time() - t:.0f} s", flush=True)
    return s, its, st, sigK


def follow(p, path, t0, t1, dt, dtmax, dtmin, label, csvp, sdir, idx, kind, sig0=None, stop_ratio=100.0):
    """March the bordered solution along path(t) = (h, A0, dh/dt, dA/dt) from t0 to t1 in steps that the Euler predictor and the
    chord iteration manage, halving the step on a failure. Returns (status, idx, [(t, s)], sig0)."""
    from period_scan4 import set_u
    t = t0
    pts = []
    while t < t1 - 1e-12:
        t2 = min(t1, t + dt)
        h, A0, _, _ = path(t2)
        base = (p.lev, p.lu, p.rt, p.A, p.h, p.V.copy(), np.array(p.lev.u))
        du, _ = p.tangent(*path(t)[2:])
        ok = False
        if p.resid((t2 - t) * du) is not None:
            p.srv.cmd("accept")
            s, its, st, sigK = point(p, kind, label, idx + 1, t2, h, A0, csvp, sdir)
            ok = st == "ok"
        if ok:
            if sig0 is None:
                sig0 = sigK
            if sigK < sig0 / stop_ratio:
                print(f"STOP: the bordered matrix's smallest singular value fell by more than {stop_ratio:g}: {sig0:.3e} -> {sigK:.3e}",
                      flush=True)
                return "sigma", idx, pts, sig0
            idx += 1
            t = t2
            pts.append((t, s.copy()))
            if its <= 8:
                dt = min(dtmax, dt * 1.3)
            continue
        print("  retry with half the step", flush=True)
        p.lev, p.lu, p.rt, p.A, p.h, p.V, u = base
        set_u(p.srv, u)
        p.set_h(p.h)
        dt /= 2
        if dt < dtmin:
            print("STOP: step below", dtmin, flush=True)
            return "step", idx, pts, sig0
    return "ok", idx, pts, sig0


def open_plane(a):
    V = np.load(a.frame)["V"]
    if a.mutate == "swapv":
        V = V[:, ::-1].copy()
    p = Plane(a.state, a.keys, a.out, V)
    p.vmode, p.vlag, p.verbose, p.vtilt = a.vmode, a.vlag, a.verbose, a.vtilt
    p.jac()
    return p


def cmd_walk(a):
    os.makedirs(a.out, exist_ok=True)
    p = open_plane(a)
    h0, A0 = p.lev.h, p.lev.A
    h1, A1 = a.to
    path = lambda t: (h0 + (h1 - h0) * t, A0 + (A1 - A0) * t, h1 - h0, A1 - A0)
    st, idx, pts, _ = follow(p, path, 0.0, 1.0, a.dtau, a.dtau_max, a.dtau_min, a.label, os.path.join(a.out, a.csv),
                             os.path.join(a.out, "states"), 0, "walk")
    p.close()
    return 0 if st == "ok" else 1


def cmd_loop(a):
    os.makedirs(a.out, exist_ok=True)
    p = open_plane(a)
    hc, Ac = a.center
    rh, rA = a.radius
    csvp, sdir = os.path.join(a.out, a.csv), os.path.join(a.out, "states")
    h0, A0 = p.lev.h, p.lev.A
    hs, As = hc + rh, Ac
    path = lambda t: (h0 + (hs - h0) * t, A0 + (As - A0) * t, hs - h0, As - A0)
    st, idx, pts, sig0 = follow(p, path, 0.0, 1.0, 0.25, 0.25, a.dtau_min, a.label, csvp, sdir, 0, "approach")
    if st != "ok":
        return 1
    s_start, V_start = pts[-1][1], p.V.copy()
    circ = lambda t: (hc + rh * math.cos(t), Ac + rA * math.sin(t), -rh * math.sin(t), rA * math.cos(t))
    st, idx, lp, _ = follow(p, circ, 0.0, 2 * math.pi, 2 * math.pi / a.n, 2 * math.pi / a.n, a.dtau_min, a.label, csvp, sdir, idx,
                            "loop", sig0=sig0)
    if st != "ok":
        return 1
    angles = [math.atan2(s_start[1], s_start[0])] + [math.atan2(s[1], s[0]) for _, s in lp]
    d = (np.diff(angles) + math.pi) % (2 * math.pi) - math.pi
    wind = d.sum() / (2 * math.pi)
    sv = np.linalg.svd(V_start.T @ p.V, compute_uv=False)
    fr = math.acos(min(1.0, sv.min()))
    close = float(np.linalg.norm(lp[-1][1] - s_start))
    print(f"WINDING {wind:+.4f} loop {a.label} points {len(lp)} max angle step {np.abs(d).max():.3f} frame angle after the loop "
          f"{fr:.2e} |s_end - s_start| {close:.2e}", flush=True)
    append(csvp, dict(kind="winding", label=a.label, idx=idx, param=f"{wind:.6f}", smag=f"{close:.3e}", vrot=f"{fr:.3e}",
                      status="ok"))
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
    ap.add_argument("--maxiter", type=int, default=7)
    ap.add_argument("--vmode", choices=["never", "lag", "always", "plane", "slow"], default="slow",
                    help="when the frame V is moved toward the two smallest left singular vectors: never, when the bordered "
                         "matrix's smallest singular value has fallen by --vlag since the last move, or at every point")
    ap.add_argument("--vlag", type=float, default=10.0)
    ap.add_argument("--vtilt", type=float, default=0.05, help="slow mode: the most the frame's plane may tilt at one point, radians")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    return {"frame": cmd_frame, "amp": cmd_amp, "walk": cmd_walk, "loop": cmd_loop}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
