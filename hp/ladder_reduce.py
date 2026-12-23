#!/usr/bin/env python3
"""Solve a form-S start whose equations hardly feel one direction (#1326): a Lyapunov-Schmidt reduction to one number.

    python3 ladder_reduce.py START.npz OUT.npz --D=140 [--kf=3] [--ks=300] [--threads=4] [--tmax=2] [--dt=0.1] [--steps=40]
            [--shift=0] [--near=1e-8] [--ref=DELTA] [--ref_tol=1e-9] [--mutate=none|left]

At large D the Jacobian of form S has one singular value near 1e-15: Newton falls onto a curve of near-solutions and then moves
along it by steps of noise. First ladder_solve's Newton brings |F| below --near, which puts the start on that curve. Then u and v are that value's left and right directions at the point. F(z) + s u = 0 with
v.(z - z0) = t is well conditioned, so it gives z(t) and s(t) for each t, and a zero of s is a solution of F = 0. t starts at 0,
moves by at most --dt in the direction that brings s to 0, and once s has changed sign the zero is found by regula falsi.
Harmonics 1 to --kf of p1 are free and those above, to 13, are held at the start's values. The scaled unknowns of form S set the
lengths, so t is close to the change of p1 sqrt(D - 2) at the center.

--shift moves the start by that much along v (a solved state must come back to its own Delta, --ref). --mutate=left takes a wrong
left direction, orthogonal to u: the bordered system is then singular too, and the run must fail.
Every point is a line of OUT.npz.jsonl.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from amplitude_curve import C  # noqa: E402
from form_s import held_field, scale_s  # noqa: E402
from ladder_solve import finish, newton, setup  # noqa: E402
from octo_corrector import load_o  # noqa: E402


class Reduced:
    def __init__(self, c, z, held, mutate="none"):
        self.c, self.L = c, c.L
        self.off = [np.zeros(c.L) for _ in range(4)]
        if held is not None:
            for q in range(4):
                self.off[q][3 * c.M * c.K:3 * c.M * c.K + c.M] = held[q]
        z0 = np.zeros(c.L)
        self.w = scale_s(z0 + 1.0, c.D, c.M, c.K) - scale_s(z0, c.D, c.M, c.K)
        self.z0 = [C(np.array(q)) for q in z]
        J = c.J(z)
        rng = np.random.default_rng(1)
        self.v, self.gv = self.weak(J, rng.standard_normal(c.L) / self.w, self.w)
        self.u, self.gu = self.weak((J[0].T, J[1].T), rng.standard_normal(c.L), np.ones(c.L))
        if mutate == "left":
            r = rng.standard_normal(c.L)
            r -= (r @ self.u) * self.u
            self.u = r / np.linalg.norm(r)
        if self.v[:c.M] @ np.asarray(z[0])[:c.M] < 0:
            self.v = -self.v

    def weak(self, J, x, w):
        """two inverse iterations: the direction (length 1 in the weights w) that J hardly feels, and |x| / |J x|"""
        from multidouble import dd_solve
        g = 0.0
        for _ in range(2):
            y = np.asarray(dd_solve(C(J[0]), C(J[1]), C(x), np.zeros(self.L))[0])
            g = float(np.linalg.norm(w * y) / np.linalg.norm(x))
            x = y / np.linalg.norm(w * y)
        return x, g

    def F(self, z, s):
        from multidouble import qd_axpy
        f = qd_axpy(-1.0, *self.off, *[C(np.asarray(q)) for q in self.c.s.residual_s(z, 0)])
        return qd_axpy(1.0, C(s[0] * self.u), C(s[1] * self.u), np.zeros(self.L), np.zeros(self.L), *[C(np.asarray(q)) for q in f])

    def along(self, z):
        d = sum(np.asarray(z[q]) - np.asarray(self.z0[q]) for q in range(4))
        return float((self.w * self.v) @ (self.w * d))

    def at(self, z, s, t, tol=1e-30, it_max=14):
        """z(t), s(t) and ds/dt by Newton on the bordered system"""
        from multidouble import dd_solve, qd_axpy
        L = self.L
        for it in range(it_max):
            f = self.F(z, s)
            nF, g = float(np.abs(np.asarray(f[0])).max()), self.along(z) - t
            if not np.isfinite(nF):
                return None
            J = self.c.J(z)
            Bh, Bl = np.zeros((L + 1, L + 1)), np.zeros((L + 1, L + 1))
            Bh[:L, :L], Bl[:L, :L], Bh[:L, L], Bh[L, :L] = J[0], J[1], self.u, self.w ** 2 * self.v
            if nF <= tol and abs(g) <= 1e-13:
                e = np.zeros(L + 1)
                e[L] = 1.0
                return z, s, float(np.asarray(dd_solve(C(Bh), C(Bl), e, np.zeros(L + 1))[0])[L]), it, nF
            d = dd_solve(C(Bh), C(Bl), C(-np.append(np.asarray(f[0]), g)), C(-np.append(np.asarray(f[1]), 0.0)))
            dh, dl = np.asarray(d[0]), np.asarray(d[1])
            big = float(np.abs(self.w * dh[:L]).max())
            if not np.isfinite(big) or big > 5.0:
                return None
            k = min(1.0, 0.3 / big) if big > 0 else 1.0
            z = [C(np.asarray(q)) for q in qd_axpy(1.0, C(k * dh[:L]), C(k * dl[:L]), np.zeros(L), np.zeros(L), *z)]
            sh = s[0] + k * dh[L]
            s = (sh, (s[0] - sh) + k * dh[L] + s[1] + k * dl[L])
        return None


def main(argv):
    o = dict(D="", kf="3", ks="300", threads="4", tmax="2", dt="0.1", steps="40", shift="0", ref="", ref_tol="1e-9", near="1e-8", mutate="none")
    pos = []
    for a in argv:
        if a.startswith("--"):
            k, v = a[2:].split("=", 1)
            if k not in o:
                raise SystemExit(f"unknown option --{k}")
            o[k] = v
        else:
            pos.append(a)
    mp.mp.dps = 60
    z8, meta = load_o(pos[0])
    D, kf, M = o["D"] or meta["D_str"], int(o["kf"]), int(meta["M"])
    z = [C(np.array(q)) for q in z8[:4]]
    h = held_field(list(z8), M, tuple(range(kf + 2, 14, 2)))
    t0 = time.time()
    c = setup(meta, D, kf, int(o["ks"]), int(o["threads"]), z[0])
    z, nF, ok = newton(c, z, h[:4], float(o["near"]), 30, say="near")
    if not ok:
        print(f"STOP: no near-solution from this start, |F| {nF:.1e}", flush=True)
        return 1
    c = setup(meta, D, kf, int(o["ks"]), int(o["threads"]), z[0])
    r = Reduced(c, z, h[:4], o["mutate"])
    print(f"D {D}: harmonics to {kf} free, start Delta {z[0][-1]:.10f}, A {abs(c.amp(z)[1]):.6f}; weak direction gain {r.gv:.1e} (left {r.gu:.1e}), "
          f"{time.time() - t0:.0f} s", flush=True)
    t, s, dt, seen = float(o["shift"]), (0.0, 0.0), float(o["dt"]), []
    if t:
        z = [C(z[0] + t * r.v)] + z[1:]
    log = open(pos[1] + ".jsonl", "a")
    for n in range(int(o["steps"])):
        got = r.at(z, s, t)
        if got is None:
            if not seen or abs(t - seen[-1][0]) < 1e-3:
                print(f"STOP: no point at t {t:.4f}", flush=True)
                return 1
            t = 0.5 * (t + seen[-1][0])
            z, s = seen[-1][2], seen[-1][3]
            continue
        z, s, ds, it, nF = got
        seen.append((t, s[0], z, s, ds))
        a = c.amp(z)
        print(f"  t {t:+.10f}: s {s[0]:+.6e}, ds/dt {ds:+.2e}, Delta {z[0][-1]:.13f}, A {abs(a[1]):.8f}, h3/h1 {abs(a[3] / a[1]):.4f}, |F| {nF:.0e} in {it}, "
              f"{time.time() - t0:.0f} s", flush=True)
        log.write(json.dumps(dict(D=D, kf=kf, t=t, s=s[0], ds=ds, Delta=float(z[0][-1]), A=abs(a[1]), h={k: abs(q) for k, q in a.items()})) + "\n")
        log.flush()
        neg, posi = [p for p in seen if p[1] < 0], [p for p in seen if p[1] > 0]
        if s[0] == 0.0 or (abs(s[0] / ds) < 1e-13 if ds else False):
            break
        step = -s[0] / ds if ds else 0.0
        if neg and posi:
            lo, hi = sorted((min(neg, key=lambda p: min(abs(p[0] - q[0]) for q in posi)), min(posi, key=lambda p: min(abs(p[0] - q[0]) for q in neg))),
                            key=lambda p: p[0])
            if not lo[0] < t + step < hi[0]:
                step = 0.5 * (lo[0] + hi[0]) - t
        else:
            step = float(np.clip(step, -dt, dt)) or dt
        if abs(t + step - float(o["shift"])) > float(o["tmax"]):
            print(f"STOP: no zero of s within {o['tmax']} of the start", flush=True)
            return 1
        t += step
        z = [C(z[0] + step * r.v)] + z[1:]
    else:
        print("STOP: the step cap", flush=True)
        return 1
    D_str = finish(c, z, max(nF, abs(s[0])), meta, pos[1], dict(start=os.path.basename(pos[0]), method="reduce", mutate=o["mutate"]))
    if o["ref"]:
        d = abs(mp.mpf(D_str) - mp.mpf(o["ref"]))
        ok = d <= mp.mpf(o["ref_tol"])
        print(f"  against {o['ref']}: off by {mp.nstr(d, 3)}: {'ok' if ok else 'FAIL'}", flush=True)
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
