#!/usr/bin/env python3
"""Every echoing solution on one curve at a fixed D (#1326): form S with one equation relaxed, followed in amplitude.

    python3 amplitude_curve.py curve STATE.npz OUTDIR --D=44 [--dir=1|-1] [--row=p1c|p1s|m1c|c0] [--kf=13] [--steps=400]
            [--ds=0.02] [--ds_max=0.08] [--hours=2] [--threads=4] [--stop_after=N] [--mutate=none|row|jac]
    python3 amplitude_curve.py table OUTDIR [OUTDIR ...] [--D=44]

curve: form S's equations are F(z) = 0. One fixed combination e of the horizon block's rows (--row: harmonic 1 of p's
or m's mismatch, its cosine or sine part, or the mean of c's) gets a free strength s, F(z) = s e, which leaves a curve
in (z, s). A point with s = 0 is an echoing solution, and a point with s != 0 is not one: the field has a jump of size s
in that harmonic at the last node. The curve is followed by pseudo-arclength in (p1 sqrt(D-2), Delta) with the Newton
corrector in double-double, from a solved state in the direction of growing (1) or falling (-1) amplitude. Where s
changes sign the solution is solved with s = 0 and saved. Harmonics of p1 above --kf are held at zero, so a solution's
Delta is that system's, not yet the full one's: `form_s.py release_ls` frees the rest.

A solution of the equations need not lie on this curve, so a list from it is a lower bound of what exists. A second --row
gives another curve through the same solutions, and the two lists are compared by `table`.

Each accepted point is a line of OUTDIR/curve.jsonl: s, A (harmonic 1 of p1 times sqrt(D-2)), Delta, the size of the last free
harmonic, the Newton count. Solutions go to OUTDIR/roots.jsonl and root_*.npz.
--mutate=row moves s e to a row the solutions do not relax (every root must then fail its check with s = 0 in the true
system); --mutate=jac drops e from the bordered matrix (the corrector must fail).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import dd_add, groups_s, make_solver, make_solver_s, s_to_a  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402

C = np.ascontiguousarray


class Curve:
    def __init__(self, meta, D_str, kf, row, threads, mutate, ks=None):
        self.D_str, self.D, self.M = D_str, mp.mpf(D_str), int(meta["M"])
        self.nodes, self.K = list(meta["nodes"]), len(meta["nodes"])
        self.mob, self.mutate = float(meta["hmob"]), mutate
        self.kw = dict(kt=int(meta["kt"]), kc=int(meta["kc"]), ks=int(ks or meta["ks"]), threads=threads, kfreeze=kf)
        self.n = float(self.D) - 2.0
        M, K = self.M, self.K
        self.L = 2 * M + 3 * M * K + M + 1
        th = np.pi * np.arange(M) / M
        e = np.zeros(self.L)
        r0 = 3 * M * K
        off = dict(p1c=0, p1s=0, m1c=M, m1s=M, c0=2 * M)[row]
        e[r0 + off:r0 + off + M] = 1.0 if row == "c0" else (np.cos(th) if row.endswith("c") else np.sin(th))
        self.e = e
        self.th = th
        self.sa = make_solver(self.D, M, nodes=self.nodes, **self.kw)
        self.s = None

    def plan(self, zh, tol=1e-31):
        """the Taylor steps for the state zh (form A's planner)"""
        zA = s_to_a(zh, float(self.D), self.M, self.K, self.nodes)
        segs = self.sa.plan(C(zA), np.zeros(len(zA)), tol, 0.05)
        self.segs = [list(map(float, g)) for g in segs]
        self.s = make_solver_s(self.D, self.M, self.nodes, segs=self.segs, mob=self.mob, **self.kw)

    def arc(self, z, s):
        """the coordinates the arclength is measured in"""
        return np.concatenate([z[:self.M] * np.sqrt(self.n) * np.sqrt(2.0 / self.M), [z[-1]]])

    def F(self, z, s):
        f = self.s.residual_s([C(z[0]), C(z[1])], 0)
        return dd_add(np.asarray(f[0]), np.asarray(f[1]), -s * self.e, np.zeros(self.L))

    fine = False

    def J(self, z):
        """in double-double, past M 32 the columns of the horizon's second block from quad-double: at M 48 double-double loses 20 digits
        there, and Newton then diverges; self.fine takes them from quad-double at any M. The last one is kept: callers ask for it again at the same state"""
        key = (self.D_str, self.fine, *(np.asarray(q).tobytes() for q in z[:4]))
        if getattr(self, "j_key", None) == key:
            return self.j_last
        self.j_key, self.j_last = key, self.jacobian(z)
        return self.j_last

    def jacobian(self, z):
        j = [np.array(q) for q in self.s.jacobian_s([C(z[0]), C(z[1])], 0)]
        if len(z) >= 4 and (self.M > 32 or self.fine):
            cols = np.arange(self.L - 1 - self.M, self.L - 1)
            q = self.s.jacobian_sub_s([C(np.asarray(p)) for p in z[:4]], np.arange(self.L), cols)
            j[0][:, cols], j[1][:, cols] = np.asarray(q[0]), np.asarray(q[1])
        return j[0], j[1]

    def border(self, J, t):
        """[J, -e; t.arc', 0] in double-double, t the direction in arc coordinates"""
        L, M = self.L, self.M
        Bh, Bl = np.zeros((L + 1, L + 1)), np.zeros((L + 1, L + 1))
        Bh[:L, :L], Bl[:L, :L] = J
        if self.mutate != "jac":
            Bh[:L, L] = -self.e
        Bh[L, :M] = t[:M] * np.sqrt(self.n) * np.sqrt(2.0 / M)
        Bh[L, L - 1] = t[M]
        return C(Bh), C(Bl)

    def solve(self, B, rh, rl):
        from multidouble import dd_solve
        xh, xl = dd_solve(B[0], B[1], C(rh), C(rl))
        return np.asarray(xh), np.asarray(xl)

    def amp(self, z):
        """harmonics of p1 times sqrt(D - 2): complex, k = 1, 3, ..., 15"""
        p = z[0][:self.M] * np.sqrt(self.n)
        return {k: 2.0 / self.M * complex(p @ np.cos(k * self.th), p @ np.sin(k * self.th)) for k in range(1, 16, 2)}

    def correct(self, z, s, t, a0, step, tol=1e-22, it_max=9, big=0.5):
        """Newton on F = s e and t.(arc(z) - a0) = step from (z, s); returns z, s, J, iterations or None"""
        zh, zl = z
        last = None
        for it in range(it_max):
            f = self.F((zh, zl), s)
            nF = float(np.abs(f[0]).max())
            g = float(t @ (self.arc(zh, s) - a0)) - step
            if not np.isfinite(nF) or (last is not None and nF > 4 * last and nF > 1e-6):
                return None
            if nF <= tol and abs(g) <= 1e-12:
                return (zh, zl), s, J, it
            J = self.J((zh, zl))
            d = self.solve(self.border(J, t), -np.append(f[0], g), -np.append(f[1], 0.0))
            if not np.all(np.isfinite(d[0])) or np.abs(self.arc(d[0][:-1], 0)).max() > big:
                return None
            zh, zl = dd_add(zh, zl, d[0][:-1], d[1][:-1])
            s += float(d[0][-1])
            last = nF
        return None

    def tangent(self, J, t):
        r = np.zeros(self.L + 1)
        r[-1] = 1.0
        x = self.solve(self.border(J, t), r, np.zeros(self.L + 1))[0]
        a = self.arc(x[:-1], 0)
        nm = np.linalg.norm(a)
        return x[:-1] / nm, x[-1] / nm, a / nm

    def newton0(self, z, tol=1e-24, it_max=10):
        """Newton at s = 0 (the true system); (z, |F|, iterations, converged)"""
        from multidouble import dd_solve
        zh, zl = z
        for it in range(it_max):
            f = self.F((zh, zl), 0.0)
            nF = float(np.abs(f[0]).max())
            if not np.isfinite(nF) or nF <= tol:
                return (zh, zl), nF, it, bool(nF <= tol)
            J = self.J((zh, zl))
            d = dd_solve(C(J[0]), C(J[1]), C(-f[0]), C(-f[1]))
            zh, zl = dd_add(zh, zl, np.asarray(d[0]), np.asarray(d[1]))
        return (zh, zl), nF, it_max, False


def run(argv):
    o = dict(D="44", dir="1", row="p1c", kf="13", steps="400", ds="0.02", ds_max="0.08", hours="2", threads="4", stop_after="0",
             mutate="none", ks="0")
    pos = []
    for a in argv:
        if a.startswith("--"):
            k, v = a[2:].split("=", 1)
            if k not in o:
                raise SystemExit(f"unknown option --{k}")
            o[k] = v
        else:
            pos.append(a)
    path, out = pos
    os.makedirs(out)
    mp.mp.dps = 50
    z8, meta = load_o(path)
    c = Curve(meta, o["D"], int(o["kf"]), o["row"], int(o["threads"]), o["mutate"], int(o["ks"]))
    z = (np.array(z8[0]), np.array(z8[1]))
    t0 = time.time()
    c.plan(z[0])
    z, nF, it, ok = c.newton0(z)
    a = c.amp(z)
    print(f"start: D {o['D']}, Delta {z[0][-1]:.13f}, A {a[1].real:.6f}, |F| {nF:.1e} in {it} steps, {time.time() - t0:.0f} s, "
          f"{sum(len(g) - 1 for g in c.segs)} Taylor steps, ks {c.kw['ks']}", flush=True)
    if not ok:
        raise SystemExit("STOP: the start is not a solution at this D")
    J = c.J(z)
    guess = np.zeros(c.M + 1)
    guess[:c.M] = np.cos(c.th) * np.sqrt(2.0 / c.M) * float(o["dir"])
    tz, ts, t = c.tangent(J, guess)
    if t @ guess < 0:
        tz, ts, t = -tz, -ts, -t
    s, ds, found, hist = 0.0, float(o["ds"]), 0, [(0.0, z, 0.0)]
    log, roots = open(os.path.join(out, "curve.jsonl"), "a"), open(os.path.join(out, "roots.jsonl"), "a")
    for i in range(1, int(o["steps"]) + 1):
        if time.time() - t0 > 3600 * float(o["hours"]):
            print("STOP: time cap", flush=True)
            break
        a0 = c.arc(z[0], s)
        while True:
            # predictor: the polynomial in arclength through the last up to 4 points, the tangent on the first step
            H = hist[-4:]
            if len(H) < 2:
                p, sp = dd_add(z[0], z[1], ds * tz, np.zeros(c.L)), s + ds * ts
            else:
                x = H[-1][0] + ds
                w = [np.prod([(x - b[0]) / (h[0] - b[0]) for b in H if b is not h]) for h in H]
                inc = sum(wi * ((h[1][0] - z[0]) + (h[1][1] - z[1])) for wi, h in zip(w, H))
                p, sp = dd_add(z[0], z[1], inc, np.zeros(c.L)), sum(wi * h[2] for wi, h in zip(w, H))
            try:
                c.plan(p[0])
                r = c.correct(p, sp, t, a0, ds)
            except BaseException as err:
                if isinstance(err, KeyboardInterrupt):
                    raise
                r = None
            if r is not None:
                break
            ds *= 0.5
            if ds < 1e-4:
                print(f"STOP: step below 1e-4 at A {c.amp(z)[1].real:.6f}, Delta {z[0][-1]:.9f}, s {s:+.3e}", flush=True)
                return
        zn, sn, J, it = r
        L_arc = hist[-1][0] + ds
        tz, ts, tn = c.tangent(J, t)
        turn = float(tn @ t)
        a = c.amp(zn)
        rec = dict(i=i, arc=L_arc, ds=ds, s=sn, A=a[1].real, Delta=float(zn[0][-1]), h={k: abs(v) for k, v in a.items()}, newton=it,
                   turn=turn, sec=round(time.time() - t0, 1))
        log.write(json.dumps(rec) + "\n")
        log.flush()
        print(f"{i:4} arc {L_arc:7.4f} A {rec['A']:9.6f} Delta {rec['Delta']:.9f} s {sn:+.4e} h3 {abs(a[3]):.2e} h{c.kw['kfreeze']} "
              f"{abs(a[c.kw['kfreeze']]):.1e} newton {it} {rec['sec']:.0f} s", flush=True)
        if i > 1 and s * sn < 0 or (i > 1 and sn == 0.0):
            q = s / (s - sn)
            zr = dd_add(z[0], z[1], q * ((zn[0] - z[0]) + (zn[1] - z[1])), np.zeros(c.L))
            zr, nF, itr, ok = c.newton0(zr)
            ar = c.amp(zr)
            near = min(a_ for a_ in (rec["A"], c.amp(z)[1].real)) - 0.3 <= ar[1].real <= max(rec["A"], c.amp(z)[1].real) + 0.3
            found += ok and near
            rr = dict(D=o["D"], row=o["row"], kf=c.kw["kfreeze"], M=c.M, A=ar[1].real, Delta=float(zr[0][-1]),
                      Delta_str=mp.nstr(mp.mpf(float(zr[0][-1])) + mp.mpf(float(zr[1][-1])), 25), F=nF, newton=itr, converged=ok,
                      in_bracket=bool(near), h={k: abs(v) for k, v in ar.items()}, after=i)
            roots.write(json.dumps(rr) + "\n")
            roots.flush()
            print(f"  ROOT {'ok' if ok and near else 'NOT CONFIRMED'}: A {ar[1].real:.8f} Delta {rr['Delta_str']} |F| {nF:.1e} "
                  f"in {itr} steps, h{c.kw['kfreeze']} {abs(ar[c.kw['kfreeze']]):.1e}", flush=True)
            if ok and near:
                zero = np.zeros(c.L)
                m = dict(meta, D=float(c.D), D_str=mp.nstr(c.D, 50), segs=c.segs, ks=c.kw["ks"], kfreeze=c.kw["kfreeze"], F=nF, solved=True,
                         plan_tol=1e-31, source="amplitude_curve.py")
                save_o(os.path.join(out, f"root_{found}_A{ar[1].real:.4f}.npz"), [zr[0], zr[1]] + [zero] * 6, m)
            if int(o["stop_after"]) and found >= int(o["stop_after"]):
                print("done: the asked number of roots", flush=True)
                return
        hist = (hist + [(L_arc, zn, sn)])[-6:]
        z, s, t = zn, sn, tn
        if it <= 3 and turn > 0.99:
            ds = min(ds * 1.4, float(o["ds_max"]))
        elif it >= 6 or turn < 0.95:
            ds *= 0.6
    print(f"done: {found} roots", flush=True)


def table(argv):
    pos = [a for a in argv if not a.startswith("--")]
    for p in pos:
        f = os.path.join(p, "roots.jsonl")
        for r in map(json.loads, open(f)) if os.path.exists(f) else ():
            print(f"{os.path.basename(p.rstrip('/')):24} D {r['D']} row {r['row']} kf {r['kf']} A {r['A']:.7f} Delta {r['Delta']:.12f} "
                  f"h13 {r['h']['13']:.1e} {'ok' if r['converged'] and r['in_bracket'] else 'NOT CONFIRMED'}")


if __name__ == "__main__":
    dict(curve=run, table=table)[sys.argv[1]](sys.argv[2:])
