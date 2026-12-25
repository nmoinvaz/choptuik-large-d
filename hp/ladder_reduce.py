#!/usr/bin/env python3
"""Solve a form-S start whose equations hardly feel a few directions: a Lyapunov-Schmidt reduction to k numbers (#1326).

    python3 ladder_reduce.py START.npz OUT.npz --D=140 [--kf=3,5,7,9,11,13] [--M=48] [--ks=300] [--kc=800] [--threads=4] [--dt=0.15]
            [--dt_max=0.6] [--steps=60] [--near=1e-6] [--approach=newton|held] [--inner=dd|qd] [--tail=5] [--top=23]
            [--ratios=R.json | --quot=R.json] [--shift=0]
            [--ref=DELTA --ref_tol=1e-9] [--mutate=none|left]
    python3 ladder_reduce.py walk OUTDIR --states=S1.npz,S2.npz,... --D=170,140 [--deg=3] [the same options]

At large D form S's Jacobian has singular values down to 1e-28, two for each free harmonic of p1 (its cosine and its sine). Newton falls
onto a surface of near-solutions and then moves along it by steps of noise. So the start z0 is first brought near that
surface, to |F| below --near (--approach=held: without a step along the weak directions). Then U and V span the k = kf + 1 weakest
left and right directions, and F(z) + U s = 0 with V.(z - z0) = t is well conditioned. It gives s(t), k numbers of k, and s = 0 is a
solution of F = 0. Newton on s(t), each step of t cut to --dt and until the next one, with the same ds/dt, is shorter, finds it. The
k + 1 smallest gains are printed: the last must be far below the others. A step of at most 1e-8 that is not followed by a shorter
one is the floor of s, and ends the search. The directions are taken again at the first point until the gains stop growing, after a
first point of more than three steps, and after t moves by 1. The first set comes from a start still 1e-10 off the surface, which hides
the weakest ones: their gains read 1e15 in place of 1e24 for the seventh solution at D 68, and no step along them helped.

--kf lists the stages: harmonics 1 to kf of p1 are free, and those above, to 13 or the last one listed, are held at their
current values. OUT_h3.npz and so on are the stages' states, with one json line each in OUT_h3.npz.jsonl, and every
point is a line of OUT.npz.points.jsonl. --top=23 holds those to 23 as well, for a start that has them.

--tail=K trusts the start's harmonics up to K only. Those above kf, to 23, are then held by their ratios to the one below, so
they follow the last free one: a tail held by its values while harmonic 7 moved by 4% put Delta 1e-4 off at D 51. The ratios are
with_tail's estimate, or --ratios' values per D ({"46": {"7": [re, im], ...}}), interpolated in D or in the solution's number.
--quot=R.json (from ladder_start.py index) follows the state itself: the quotients r7/r5, r9/r7, ... of its ratios are near 1.13, 1.06,
1.03, ... for every solution, and change by 1e-3 over ten units of D. Ratios extrapolated in D put the seventh solution's Delta 5e-3 off at D 68.
On a finer grid (--M) the start's harmonics must be close: free them to 21 or 23 at M 32 first.

Its records are not a CSV: ladder_table.py write collects every stage's OUT.npz.jsonl into data/ladder_solutions.csv. Its control is
--mutate=left (needs a solved state, so it runs on the raw-data clone only).

--kc is the length of the series from the center (default: the start's own). The series has a finite radius, which shrinks as the amplitude
grows and as D falls. Near it no length is enough, and the residual does not show the error, since it uses the same series: 220 terms put
the fifth solution's Delta 7e-5 off at D 51 (A 6.81). Give the start a node at x = 0.15 first, then 260 terms are enough:
    python3 form_s.py regrid START.npz OUTDIR --x 0.15 --kc 260 --allow_unraw

--shift moves the start by that much along every column of V: a solved state must come back to its own Delta (--ref).
--mutate=left takes wrong left directions, orthogonal to U. The bordered system is then singular too, and the run must fail.

ds/dt is refined against quad-double products J v. Everything else comes from the double-double Jacobian, whose directions need
not be exact. walk starts each D from the polynomial in 1/(D - 2) through the deg + 1 nearest states, the new ones included.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import held_field, resample_s, scale_s  # noqa: E402
from ladder_solve import C, finish, newton, setup  # noqa: E402
from octo_corrector import load_o  # noqa: E402


def move(z, dh, dl):
    from multidouble import qd_axpy
    o = np.zeros(len(dh))
    return [C(np.asarray(q)) for q in qd_axpy(1.0, C(dh), C(dl), o, o, *z)]


def exact_dot(a, v, parts):
    """a + v.(the sum of the parts), rounded once"""
    out = [np.array([a])]
    split = lambda x: (lambda t: (t - (t - x), x - (t - (t - x))))(134217729.0 * x)
    vh, vl = split(v)
    for x in parts:
        p, (xh, xl) = v * x, split(x)
        out += [p, ((vh * xh - p) + vh * xl + vl * xh) + vl * xl]
    return math.fsum(np.concatenate(out))


class Reduced:
    def __init__(self, c, z, held, k, mutate="none", qd=False):
        self.c, self.L, self.k, self.qd = c, c.L, k, qd
        self.off = [np.zeros(c.L) for _ in range(4)]
        if held is not None:
            for q in range(4):
                self.off[q][3 * c.M * c.K:3 * c.M * c.K + c.M] = held[q]
        o = np.zeros(c.L)
        self.w = scale_s(o + 1.0, c.D, c.M, c.K) - scale_s(o, c.D, c.M, c.K)
        self.z0 = [C(np.array(q)) for q in z]
        from multidouble import DDLu
        J = c.J(z)
        lu, rng = DDLu(C(J[0]), C(J[1])), np.random.default_rng(1)
        V, self.gv = self.weak(lu, False, rng.standard_normal((c.L, k + 1)), 1.0 / self.w, np.ones(c.L))
        U, self.gu = self.weak(lu, True, rng.standard_normal((c.L, k + 1)), np.ones(c.L), 1.0 / self.w)
        self.V, self.U = V[:, :k], U[:, :k]
        if mutate == "left":
            R = rng.standard_normal((c.L, k))
            self.U = np.linalg.qr(R - self.U @ (self.U.T @ R))[0]

    def weak(self, lu, tr, X, out, inn):
        """two block inverse iterations for A = diag(inn) J diag(out), J^T with tr: the weakest right directions of A (orthonormal columns)
        and their gains"""
        solve = lambda B, t: np.asarray(lu.solve(C(B), C(0 * B), transpose=t)[0])
        for _ in range(3):
            X = np.linalg.qr(X)[0]
            X, R = np.linalg.qr(solve(X / inn[:, None], tr) / out[:, None])
            # A^-1 maps left to right directions; the transpose brings them back
            keep, X = X, np.linalg.qr(solve(X / out[:, None], not tr) / inn[:, None])[0]
        return keep, np.abs(np.diag(R))

    def F(self, z, s):
        from multidouble import qd_axpy
        f = qd_axpy(-1.0, *self.off, *self.c.F(z))
        o = np.zeros(self.L)
        for part in s:
            for j in range(self.k):
                f = qd_axpy(float(part[j]), C(self.U[:, j]), o, o, o, *[C(np.asarray(q)) for q in f])
        return f

    def along(self, z):
        d = sum(np.asarray(z[q]) - np.asarray(self.z0[q]) for q in range(4))
        return self.V.T @ (self.w * d)

    def border(self, z):
        L, k = self.L, self.k
        J = self.c.J(z)
        Bh, Bl = np.zeros((L + k, L + k)), np.zeros((L + k, L + k))
        Bh[:L, :L], Bl[:L, :L], Bh[:L, L:], Bh[L:, :L] = J[0], J[1], self.U, (self.w[:, None] * self.V).T
        return C(Bh), C(Bl)

    def border_q(self, z):
        L, k = self.L, self.k
        P = [np.zeros((L + k, L + k)) for _ in range(4)]
        for q, J in enumerate(self.c.untie(self.c.s.jacobian_s(z, 0, tangents=4))):
            P[q][:L, :L] = np.asarray(J)
        P[0][:L, L:], P[0][L:, :L] = self.U, (self.w[:, None] * self.V).T
        return [C(q) for q in P]

    def step(self, z, f, g):
        """the Newton step for (z, s) in two parts, in quad-double arithmetic with self.qd: at M 48 the bordered system is so
        ill-conditioned that double-double steps gain a factor of 3 only"""
        from multidouble import dd_solve, qd_solve
        if not self.qd:
            d = dd_solve(*self.border(z), C(-np.append(np.asarray(f[0]), g)), C(-np.append(np.asarray(f[1]), 0 * g)))
        else:
            b = [C(-np.append(np.asarray(q), g if i == 0 else 0 * g)[:, None]) for i, q in enumerate(f)]
            d = [np.asarray(q)[:, 0] for q in qd_solve(*self.border_q(z), *b)]
        return np.asarray(d[0]), np.asarray(d[1])

    def slope(self, z):
        """ds/dt, k by k. Its entries are the weak singular values, 1e-23 at D 140, below what a double-double Jacobian resolves. So the
        bordered system's double-double LU is refined against products J v in quad-double, from the residual at z +- 2^-93 v"""
        from multidouble import DDLu, qd_axpy
        L, k, h = self.L, self.k, 2.0 ** -93
        lu, Vw = DDLu(*self.border(z)), (self.w[:, None] * self.V).T
        o, E = np.zeros(L), np.zeros((L + k, k))
        E[L:] = np.eye(k)
        X, R = [np.zeros((L + k, k)) for _ in range(4)], (E, 0 * E)
        for n in range(12):
            d = [np.asarray(q) for q in lu.solve(C(R[0]), C(R[1]))]
            X = [np.asarray(q).reshape(L + k, k) for q in qd_axpy(1.0, C(d[0].ravel()), C(d[1].ravel()), np.zeros(d[0].size), np.zeros(d[0].size),
                                                                  *[C(q.ravel()) for q in X])]
            if np.abs(d[0][L:]).max() <= 1e-4 / self.gv.max():
                return X[0][L:]
            R = np.zeros((L + k, k)), np.zeros((L + k, k))
            for j in range(k):
                v = [C(q[:L, j]) for q in X]
                f = qd_axpy(-1.0, *self.c.F([C(np.asarray(q)) for q in qd_axpy(-h, *v, *z)]), *self.c.F([C(np.asarray(q)) for q in qd_axpy(h, *v, *z)]))
                r = [np.asarray(q) * (-0.5 / h) for q in f]
                for i in range(k):
                    for q in X:
                        r = qd_axpy(-float(q[L + i, j]), C(self.U[:, i]), o, o, o, *[C(np.asarray(p)) for p in r])
                R[0][:L, j], R[1][:L, j] = np.asarray(r[0]), np.asarray(r[1])
                R[0][L:, j] = [exact_dot(E[L + i, j], -Vw[i], [q[:L, j] for q in X]) for i in range(k)]
        if not self.c.fine and self.c.M <= 32:
            self.c.fine = True
            return self.slope(z)
        raise SystemExit("STOP: the slope's refinement does not converge")

    def at(self, z, s, t, tol, it_max=25, show=False):
        """z(t), s(t) and the k by k ds/dt by Newton on the bordered system, or None. A step is cut by 2 at a time until the next one, from the
        same factors, is shorter (Deuflhard's natural test, blind to the rows' scales: at M 48 the horizon's rows are quadratic in the
        highest harmonics with a factor 1e12). The end is |F| <= tol, or a step of 1e-20 that no cut shortens: the floor. V.(z - z0) - t is
        known to a double's rounding only, so 1e-16 of it counts as none"""
        from multidouble import DDLu
        L, k = self.L, self.k
        size = lambda d: float(np.linalg.norm(np.append(self.w * np.asarray(d[0])[:L], 0.0)))                    # noqa: E731

        def gap(z):
            g = self.along(z) - t
            return np.where(np.abs(g) <= 1e-16 * np.maximum(1.0, np.abs(t)), 0.0, g)

        f = self.F(z, s)
        for it in range(it_max):
            nF, g = float(np.abs(np.asarray(f[0])).max()), gap(z)
            if not np.isfinite(nF):
                return None
            if nF <= tol and np.abs(g).max() <= 1e-12:
                return z, s, self.slope(z), it, nF
            lu = None if self.qd else DDLu(*self.border(z))
            step = lambda f, g: self.step(z, f, g) if self.qd else lu.solve(                                       # noqa: E731
                C(-np.append(np.asarray(f[0]), g)), C(-np.append(np.asarray(f[1]), 0 * g)))
            dh, dl = (np.asarray(p) for p in step(f, g))
            big, d0 = float(np.abs(self.w * dh[:L]).max()), size((dh, dl))
            if not np.isfinite(big) or big > 50.0:
                return None
            q = min(1.0, 0.3 / big) if big > 0 else 1.0
            for _ in range(12):
                zn, new = move(z, q * dh[:L], q * dl[:L]), s[0] + q * dh[L:]
                low = (s[0] - new) + q * dh[L:] + s[1] + q * dl[L:]
                hi = new + low
                sn = (hi, (new - (hi - (hi - new))) + (low - (hi - new)))        # two_sum: stage() reads the first part alone
                fn = self.F(zn, sn)
                fine = np.isfinite(np.asarray(fn[0])).all()
                theta = size(step(fn, gap(zn))) / d0 if fine and d0 > 0 else (0.0 if fine else np.inf)
                if theta <= 1.0 - 0.25 * q:
                    break
                q *= 0.5
            else:
                if big <= 1e-20:
                    return z, s, self.slope(z), it, nF
                return None
            if show:
                print(f"      it {it}: |F| {nF:.1e}, |g| {np.abs(g).max():.1e}, step {big:.1e} times {q:.3g}, the next {theta:.1e} of it", flush=True)
            z, s, f = zn, sn, fn
        return None


def approach(c, z, h, k, near, qd, it_max=60):
    """Newton from z with no step along the k weak directions, taken again at every step, until |F| <= near or the step is 1e-8. |F| keeps
    its part along the held left directions, so it need not fall to near. A step is cut by 2 at a time until the next step, from the same
    factors, is shorter (Deuflhard's natural test, blind to the rows' scales). A state brought to a finer grid is 1e-10 off or more, and
    the plain Newton turns that into steps of order 1 along the weak directions"""
    from multidouble import DDLu
    o = (np.zeros(k), np.zeros(k))
    q = 1.0
    for it in range(it_max):
        t = time.time()
        r = Reduced(c, z, h, k, "none", qd)
        lu = DDLu(*r.border(z))
        f = r.F(z, o)
        nF = float(np.abs(np.asarray(f[0])).max())
        if not np.isfinite(nF) or nF <= near:
            break
        size = lambda d: float(np.linalg.norm(r.w * np.asarray(d[0])[:c.L]))
        rhs = lambda f: (C(-np.append(np.asarray(f[0]), np.zeros(k))), C(-np.append(np.asarray(f[1]), np.zeros(k))))
        d = lu.solve(*rhs(f))
        dh, dl = (np.asarray(p)[:c.L] for p in d)
        big, d0 = float(np.abs(r.w * dh).max()), size(d)
        q = min(1.0, 0.3 / big, 4.0 * q)
        for _ in range(16):
            zn = move(z, q * dh, q * dl)
            fn = r.F(zn, o)
            theta = size(lu.solve(*rhs(fn))) / d0 if np.isfinite(np.asarray(fn[0])).all() else np.inf
            if theta <= 1.0 - 0.25 * q:
                break
            q *= 0.5
        else:
            print(f"    held it {it}: |F| {nF:.2e}, no cut of the step {big:.0e} shortens the next one", flush=True)
            break
        z = zn
        c.plan(z[0], 1e-38)
        print(f"    held it {it}: |F| {nF:.2e}, step {big:.0e} times {q:.3g}, the next {theta:.2g} of it, Delta {z[0][-1]:.13f}, "
              f"{time.time() - t:.0f} s", flush=True)
        if big <= 1e-8 and q == 1.0:
            return z, nF, True
    return z, nF, bool(nF <= near)


def stage(c, z, h, k, o, log, t0):
    """a zero of s from z with k directions held; the state, |F| and whether it was found"""
    show = o["show"] == "1"
    r = Reduced(c, z, h, k, o["mutate"], o["inner"] == "qd")
    kf = c.kw["kfreeze"]
    print(f"harmonics to {kf} free, {k} directions held, from Delta {z[0][-1]:.10f}, A {abs(c.amp(z)[1]):.6f}; gains "
          + " ".join(f"{g:.0e}" for g in r.gv) + f", {time.time() - t0:.0f} s", flush=True)
    t, s, last, cap, q = np.full(k, float(o["shift"])), (np.zeros(k), np.zeros(k)), None, float(o["dt"]), 1.0
    rough = True
    full = lambda S, s: -np.linalg.solve(S / np.abs(S).max(axis=1)[:, None], s[0] / np.abs(S).max(axis=1))          # noqa: E731
    z = move(z, (r.V @ t) / r.w, np.zeros(c.L))
    for n in range(int(o["steps"])):
        got = r.at(z, s, t, min(1e-31, 1e-13 / float(r.gv.max())), show=show)
        theta = 0.0 if last is None else np.inf if got is None else np.linalg.norm(full(last[3], got[1])) / np.linalg.norm(last[4])
        if last is not None and theta > 1.0 - 0.25 * q and np.abs(last[4]).max() <= 1e-8:
            print(f"  the floor: after a step of {np.abs(last[4]).max():.1e} the next one is no shorter", flush=True)
            return last[1], max(last[5], float(np.abs(last[2][0]).max())), True
        if got is None and last is None or q < 1e-3 and theta > 1.0 - 0.25 * q:
            print(f"STOP: no {'point at' if got is None else 'shorter next step from'} t {t}", flush=True)
            return z, 1.0, False
        if theta > 1.0 - 0.25 * q:
            q, cap = 0.5 * q, 0.5 * cap
            t = last[0] + q * last[4]
            z, s = move(last[1], (r.V @ (t - last[0])) / r.w, np.zeros(c.L)), last[2]
            why = "no point" if got is None else f"the next one is {theta:.2f} of it"
            print(f"  half the step ({why}), {time.time() - t0:.0f} s", flush=True)
            continue
        z, s, S, it, nF = got
        easy = it <= 3
        again = rough or not easy or np.abs(t).max() > 1.0
        while again:
            c.plan(z[0], 1e-38)
            old, r = r.gv[0], Reduced(c, z, h, k, o["mutate"], o["inner"] == "qd")
            again = rough = rough and r.gv[0] > 10.0 * old
            t, s, last = np.zeros(k), (np.zeros(k), np.zeros(k)), None
            print(f"  directions taken again at Delta {z[0][-1]:.10f}; gains " + " ".join(f"{g:.0e}" for g in r.gv)
                  + f", {time.time() - t0:.0f} s", flush=True)
            got = r.at(z, s, t, min(1e-31, 1e-13 / float(r.gv.max())), show=show)
            if got is None:
                print("STOP: no point at the new directions", flush=True)
                return z, 1.0, False
            z, s, S, it, nF = got
        dt = full(S, s)
        last = (t, z, s, S, dt, nF)
        big = float(np.abs(dt).max())
        a = c.amp(z)
        print(f"  |t| {np.abs(t).max():.6f}: |s| {np.abs(s[0]).max():.1e}, next step {big:.1e}, Delta {z[0][-1]:.13f}, A {abs(a[1]):.7f}, "
              f"h3/h1 {abs(a[3] / a[1]):.4f}, |F| {nF:.0e} in {it}, {time.time() - t0:.0f} s", flush=True)
        log.write(json.dumps(dict(D=c.D_str, M=c.M, kf=kf, t=list(t), s=list(s[0]), step=big, Delta=float(z[0][-1]), A=abs(a[1]),
                                  h={i: abs(q) for i, q in a.items()})) + "\n")
        log.flush()
        if big < 1e-11:
            return z, max(nF, float(np.abs(s[0]).max())), True
        if easy:
            cap = min(1.5 * cap, float(o["dt_max"]))
        q = min(1.0, cap / big)
        t = t + q * dt
        z = move(z, (r.V @ (q * dt)) / r.w, np.zeros(c.L))
    print("STOP: the step cap", flush=True)
    return z, 1.0, False


def main(argv):
    o = dict(D="", kf="3,5,7,9,11,13", M="", ks="300", threads="4", dt="0.15", dt_max="0.6", steps="60", near="1e-6", shift="0", ref="",
             ref_tol="1e-9", mutate="none", show="0", states="", deg="3", approach="newton", inner="dd", tail="0", top="0", ratios="", quot="",
             kc="0")
    pos = []
    for a in argv:
        if a.startswith("--"):
            key, v = a[2:].split("=", 1)
            if key not in o:
                raise SystemExit(f"unknown option --{key}")
            o[key] = v
        else:
            pos.append(a)
    mp.mp.dps = 60
    if pos[0] == "walk":
        return walk(pos[1], o)
    z8, meta = load_o(pos[0])
    if o["M"] and int(o["M"]) != int(meta["M"]):
        z8, meta = resample_s(z8, int(meta["M"]), int(o["M"]), len(meta["nodes"])), dict(meta, M=int(o["M"]))
    D_str = stages([C(np.array(q)) for q in z8[:4]], meta, o["D"] or meta["D_str"], pos[1], os.path.basename(pos[0]), o)
    if D_str and o["ref"]:
        d = abs(mp.mpf(D_str) - mp.mpf(o["ref"]))
        ok = d <= mp.mpf(o["ref_tol"])
        print(f"  against {o['ref']}: off by {mp.nstr(d, 3)}: {'ok' if ok else 'FAIL'}", flush=True)
        return 0 if ok else 1
    return 0 if D_str else 1


def with_tail(z, M, k, top, ratios=None, quot=None):
    """z with p1's harmonics k + 2 to top set from those up to k. The ratio of a harmonic to the one below it settles, each change of the
    ratio half the last one; ratios {harmonic: [re, im]} gives them instead, and quot the quotients of neighboring ratios. Also those ratios"""
    p, th = np.asarray(z[0])[:M], np.pi * np.arange(M) / M
    c = {n: 2.0 / M * complex(p @ np.cos(n * th), p @ np.sin(n * th)) for n in range(1, top + 1, 2)}
    q, dp = {n: c[n] / c[n - 2] for n in (k - 2, k)}, np.zeros(M)
    a = c[k]
    for n in range(k + 2, top + 1, 2):
        q[n] = q[n - 2] * complex(*quot[str(n)]) if quot else complex(*ratios[str(n)]) if ratios else q[n - 2] + (q[n - 2] - q[n - 4]) / 2
        a = a * q[n]
        dp += (a - c[n]).real * np.cos(n * th) + (a - c[n]).imag * np.sin(n * th)
    d = np.zeros(len(z[0]))
    d[:M] = dp
    return move(z, d, np.zeros(len(d))), {n: v for n, v in q.items() if n > k}


def stages(z, meta, D, path, start, o):
    """the stages of --kf at D from z; the last one's Delta as a string, or None"""
    M, kfs = int(meta["M"]), [int(v) for v in o["kf"].split(",")]
    if int(o["kc"]):
        meta = dict(meta, kc=int(o["kc"]))
    t0, log = time.time(), open(path + ".points.jsonl", "a")
    print(f"D {D}, M {M}, from {start}: Delta {z[0][-1]:.10f}", flush=True)
    tail = int(o["tail"])
    ratios = json.load(open(o["ratios"]))[D] if o["ratios"] else None
    quot = json.load(open(o["quot"]))["quotients"] if o["quot"] else None
    if quot and tail < 5:
        raise SystemExit("--quot needs --tail=5 or more: it starts from the ratio of harmonics 5 and 3")
    top = max(13, kfs[-1], int(o["top"]), 23 if tail else 0)
    for i, kf in enumerate(kfs):
        rest = tuple(range(kf + 2, top + 1, 2))
        if tail:
            z, q = with_tail(z, M, kfs[i - 1] if i else tail, top, ratios, quot)
        h = held_field(list(z) + [np.zeros(len(z[0]))] * 4, M, rest)[:4] if rest and not tail else None
        c = setup(meta, D, kf, int(o["ks"]), int(o["threads"]), z[0])
        if tail:
            c.tie_tail({n: v for n, v in q.items() if n > kf})
        if o["approach"] == "held":
            z, nF, ok = approach(c, z, h, kf + 1, float(o["near"]), o["inner"] == "qd")
        else:
            z, nF, ok = newton(c, z, h, float(o["near"]), 30, say="near")
        if not ok:
            print(f"STOP: no near-solution from this start, |F| {nF:.1e}", flush=True)
            return None
        c = setup(meta, D, kf, int(o["ks"]), int(o["threads"]), z[0])
        if tail:
            c.tie_tail({n: v for n, v in q.items() if n > kf})
        z, nF, ok = stage(c, z, h, kf + 1, o, log, t0)
        if not ok:
            return None
        out = path if kf == kfs[-1] else path.replace(".npz", f"_h{kf}.npz")
        D_str = finish(c, z, nF, meta, out, dict(start=start, method="reduce", held=list(rest), tail=tail, mutate=o["mutate"]))
        o = dict(o, shift="0")
    return D_str


def walk(folder, o):
    """solve each D of --D from the polynomial in 1/(D - 2) through the --deg + 1 nearest states, and add it to them, in place of a state
    at the same D. --M resamples the states first: far down the ladder a state from a coarser grid is too far off for Newton, so a finer
    grid starts at a D where the high harmonics are small"""
    from second_walk import plain
    os.makedirs(folder, exist_ok=True)
    sts = [load_o(p) for p in o["states"].split(",")]
    if o["M"]:
        M = int(o["M"])
        sts = [(z if int(m["M"]) == M else resample_s(z, int(m["M"]), M, len(m["nodes"])), dict(m, M=M)) for z, m in sts]
    for D in o["D"].split(","):
        use = sorted(sts, key=lambda s: abs(1 / (float(s[1]["D"]) - 2) - 1 / (float(D) - 2)))[:int(o["deg"]) + 1]
        z8 = plain(use, D, int(use[0][1]["M"]), len(use[0][1]["nodes"]))
        out = os.path.join(folder, f"D{D}.npz")
        if not stages([C(np.array(q)) for q in z8[:4]], dict(use[0][1]), D, out, "D " + " ".join(f"{float(m['D']):g}" for _, m in use), o):
            print(f"STOP: D {D} not solved", flush=True)
            return 1
        sts = [s for s in sts if float(s[1]["D"]) != float(D)] + [load_o(out)]
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
