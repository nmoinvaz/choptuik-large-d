#!/usr/bin/env python3
"""Solve a form-S start with a quad-double residual and a double-double Jacobian, p1's harmonics freed two at a time (#1326).

    python3 ladder_solve.py solve GUESS.npz OUT.npz [--D=46] [--first=3] [--kf=13] [--ks=260] [--threads=2] [--tol=1e-36]
            [--partial=1] [--M=48] [--ref=DELTA --ref_tol=1e-9] [--mutate=none|sign]
    python3 ladder_solve.py walk OUTDIR --states=S1.npz,S2.npz,... --D=65,55,50,46 [--deg=3] [--ks=260] [--threads=2]
            [--csv=1] [--partial=1]

solve takes Newton steps, each block's step cut to 0.2 in the scaled unknowns, and stops when |F| misses --tol in 120 steps. Harmonics
1 to --first of p1 are free at first and those up to --kf are held at the start's values; then two more are freed at a time.
Those above --kf are zero. OUT.npz is saved only when every stage converges, with one json line in OUT.npz.jsonl: Delta, A
(harmonic 1 of p1 times sqrt(D - 2)), the harmonics, |F| and the gain (Delta's error is at most gain times |F|).
--mutate=sign starts with harmonic 1 halved, and must not reach the same solution.

walk starts each D from the polynomial in 1/(D - 2) through the nearest deg + 1 solved states (second_walk.plain). --partial=1 goes on
with the last stage that converged, and the record's kf says which harmonics are free. --csv=1 compares Delta with
delta_all.csv's (the known solution) and exits 1 if it is off by 1e-6.

Its records are not a CSV either: ladder_table.py write collects every stage's OUT.npz.jsonl into data/ladder_solutions.csv. Its control
is --mutate=sign (it needs a start state, so it runs on the raw-data clone only); walk --csv=1 reads delta_all.csv.

The Jacobian's weakest direction, harmonic 13's, is near 1e-22 for the third solution at D 58: a double-double residual
leaves steps of 1e-8 there. ladder_reduce.py goes further.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import held_field, make_solver, make_solver_s, resample_s, s_to_a, scale_s  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


C = np.ascontiguousarray


class System:
    """form S at one D with p1's harmonics above kf held, for states in several parts"""
    fine, tie = False, None

    def __init__(self, meta, D_str, kf, threads, ks):
        self.D_str, self.D, self.M = D_str, mp.mpf(D_str), int(meta["M"])
        self.nodes, self.K = list(meta["nodes"]), len(meta["nodes"])
        self.kw = dict(kt=int(meta["kt"]), kc=int(meta["kc"]), ks=int(ks), threads=threads, kfreeze=kf)
        self.n = float(self.D) - 2.0
        self.L = 3 * self.M * (self.K + 1) + 1
        self.th = np.pi * np.arange(self.M) / self.M
        self.mob = float(meta["hmob"])

    def plan(self, zh, tol):
        """the Taylor steps for the state zh (form A's planner)"""
        zA = s_to_a(zh, float(self.D), self.M, self.K, self.nodes)
        segs = make_solver(self.D, self.M, nodes=self.nodes, **self.kw).plan(C(zA), np.zeros(len(zA)), tol, 0.05)
        self.segs = [list(map(float, g)) for g in segs]
        self.s = make_solver_s(self.D, self.M, self.nodes, segs=self.segs, mob=self.mob, **self.kw)

    def tie_tail(self, ratios):
        """hold p1's harmonics above kf by their ratios {harmonic: complex} to the one below, in place of their values: the field T p1 of
        those harmonics, T a matrix in four parts, goes off the horizon block's p rows. A double T would leak 1e-16 into the free rows"""
        k, M = self.kw["kfreeze"], self.M
        with mp.workdps(80):
            th = [mp.pi * j / M for j in range(M)]
            a, xc, xs = mp.mpc(1), [mp.mpf(0)] * M, [mp.mpf(0)] * M
            for n in sorted(ratios):
                a *= mp.mpc(ratios[n])
                for i in range(M):
                    co, si = mp.cos(n * th[i]), mp.sin(n * th[i])
                    xc[i] += a.real * co + a.imag * si
                    xs[i] += a.real * si - a.imag * co
            T = [[2 * (xc[i] * mp.cos(k * th[j]) + xs[i] * mp.sin(k * th[j])) / M for j in range(M)] for i in range(M)]
            self.tie = []
            for _ in range(4):
                self.tie.append(np.array([[float(v) for v in row] for row in T]))
                T = [[v - mp.mpf(float(v)) for v in row] for row in T]
        self.j_key = None

    def F(self, z):
        """the residual in quad-double, for z in four parts"""
        from multidouble import qd_axpy
        f = [C(np.asarray(q)) for q in self.s.residual_s(z, 0)]
        if self.tie is None:
            return f
        r0, M, t = 3 * self.M * self.K, self.M, [np.zeros(self.M) for _ in range(4)]
        for q in z:
            for j in range(M):
                t = qd_axpy(-float(q[j]), *[C(p[:, j]) for p in self.tie], *[C(np.asarray(p)) for p in t])
        off = [np.zeros(self.L) for _ in range(4)]
        for p, v in zip(off, t):
            p[r0:r0 + M] = np.asarray(v)
        return [C(np.asarray(q)) for q in qd_axpy(1.0, *off, *f)]

    def untie(self, j):
        """the Jacobian j, in two or four parts, minus T in the horizon block's p rows"""
        from multidouble import dd_add, qd_sub
        j = [np.array(q) for q in j]
        if self.tie is not None:
            b = np.s_[3 * self.M * self.K:3 * self.M * self.K + self.M, :self.M]
            t, own = [C(q.ravel()) for q in self.tie[:len(j)]], [C(q[b].ravel()) for q in j]
            new = dd_add(*own, *[-q for q in t]) if len(j) == 2 else qd_sub(*own, *t)
            for q, v in zip(j, new):
                q[b] = np.asarray(v).reshape(self.M, self.M)
        return j

    def J(self, z):
        """the Jacobian in double-double. Past M 32, or at any M with self.fine, the columns of the horizon's second block come from
        quad-double: at M 48 double-double loses 20 digits there and Newton diverges. The last one is kept, for repeated calls"""
        key = (self.D_str, self.fine, *(np.asarray(q).tobytes() for q in z[:4]))
        if getattr(self, "j_key", None) == key:
            return self.j_last
        self.j_key, self.j_last = key, self.jacobian(z)
        return self.j_last

    def jacobian(self, z):
        j = [np.array(q) for q in self.s.jacobian_s([C(z[0]), C(z[1])], 0)]
        if len(z) >= 4 and (self.M > 32 or self.fine):
            cols = np.arange(self.L - 1 - self.M, self.L - 1)
            if self.M > 48:  # the center block's and Delta's columns are 1e-22 off in double-double at M 64
                cols = np.concatenate([np.arange(2 * self.M), cols, [self.L - 1]])
            q = self.s.jacobian_sub_s([C(np.asarray(p)) for p in z[:4]], np.arange(self.L), cols)
            j[0][:, cols], j[1][:, cols] = np.asarray(q[0]), np.asarray(q[1])
        return tuple(self.untie(j))

    def amp(self, z):
        """harmonics of p1 times sqrt(D - 2): complex, k = 1, 3, ..., 15"""
        p = z[0][:self.M] * np.sqrt(self.n)
        return {k: 2.0 / self.M * complex(p @ np.cos(k * self.th), p @ np.sin(k * self.th)) for k in range(1, 16, 2)}


def blocks(M, K):
    """form S's unknowns from the center outward: (p1, c0), each node, (m_h, Delta)"""
    b = [slice(0, 2 * M)] + [slice(2 * M + 3 * M * i, 2 * M + 3 * M * (i + 1)) for i in range(K)]
    return b + [slice(2 * M + 3 * M * K, 3 * M + 3 * M * K + 1)]


def newton(c, z, held=None, tol=1e-36, it_max=120, say="", cap=0.2):
    """Newton on z in four parts: the residual in quad-double, the Jacobian and its solve in double-double; held: p1's
    harmonics that stay fixed (four parts), on the horizon block's p rows. Each block's step is cut to cap in the scaled
    variables: an outer error e returns at the center as e^2 times up to 1e20, while the center hardly acts on the outer
    blocks, so these converge whatever the center does and the center follows. At large D the equations hardly feel the
    amplitude (|F| 1e-17 with A off by 0.1 at D 140), and Newton needs up to 100 steps to slide along it"""
    from multidouble import dd_solve, qd_axpy
    L, M, K = c.L, c.M, c.K
    off = [np.zeros(L) for _ in range(4)]
    if held is not None:
        for q in range(4):
            off[q][3 * M * K:3 * M * K + M] = held[q]
    z = [C(np.array(q)) for q in z]
    for it in range(it_max + 1):
        f = qd_axpy(-1.0, *off, *c.F(z))
        nF = float(np.abs(np.asarray(f[0])).max())
        if not np.isfinite(nF) or nF <= tol or it == it_max:
            break
        t0 = time.time()
        J = c.J(z)
        d = dd_solve(C(J[0]), C(J[1]), C(-np.asarray(f[0])), C(-np.asarray(f[1])))
        dh, dl = np.array(d[0]), np.array(d[1])
        y = np.abs(scale_s(z[0] + dh, c.D, M, K) - scale_s(z[0], c.D, M, K))
        size = [float(y[b].max()) for b in blocks(M, K)]
        if not np.all(np.isfinite(size)) or size[-1] > 100.0:
            print(f"    {say} it {it}: |F| {nF:.2e}, steps by block " + " ".join(f"{v:.0e}" for v in size), flush=True)
            return z, nF, False
        if size[-1] > cap:
            dh, dl, size = dh * cap / size[-1], dl * cap / size[-1], [v * cap / size[-1] for v in size]
        for b, v in zip(blocks(M, K), size):
            if v > cap:
                dh[b] *= cap / v
                dl[b] *= cap / v
        zn = [C(np.asarray(q)) for q in qd_axpy(1.0, C(dh), C(dl), np.zeros(L), np.zeros(L), *z)]
        print(f"    {say} it {it}: |F| {nF:.2e}, steps center to horizon " + " ".join(f"{v:.0e}" for v in size)
              + f", Delta {zn[0][-1]:.13f}, {time.time() - t0:.0f} s", flush=True)
        z = zn
    return z, nF, bool(nF <= tol)


def setup(meta, D, kf, ks, thr, zh):
    c = System(meta, D, kf, thr, ks)
    c.plan(zh, 1e-38)
    return c


def staged(meta, D, z, kf, ks, thr, tol, first=3, partial=False):
    """free p1's harmonics from first to kf two at a time, those above still held at their current values; with partial, a stage
    that fails after another one passed returns that one (its harmonics above stay at the start's values)"""
    done = None
    M = int(meta["M"])
    for k in range(first, kf + 1, 2):
        c = setup(meta, D, k, ks, thr, z[0])
        rest = tuple(range(k + 2, kf + 1, 2))
        h = held_field(list(z) + [np.zeros(len(z[0]))] * 4, M, rest) if rest else None
        z, nF, ok = newton(c, z, None if h is None else h[:4], tol, 120 if k == first else 30, say=f"to {k}")
        if not ok and done:
            print(f"  harmonics to {k} do not converge: those above {k - 2} stay at the start's values", flush=True)
            return done
        if not ok:
            print(f"  NOT SOLVED with harmonics to {k} free, |F| {nF:.1e}", flush=True)
            return c, z, nF, False
        if partial:
            done = (c, z, nF, True)
        print(f"  harmonics to {k} free: Delta {z[0][-1]:.13f}, A {abs(c.amp(z)[1]):.7f}", flush=True)
    return c, z, nF, True


def finish(c, z, nF, meta, out, extra):
    from multidouble import dd_solve
    J = c.J(z)
    e = np.zeros(c.L)
    e[-1] = 1.0
    gain = float(np.abs(np.asarray(dd_solve(C(J[0].T), C(J[1].T), e, np.zeros(c.L))[0])).sum())
    a = c.amp(z)
    with mp.workdps(60):
        D_str = mp.nstr(mp.fsum(mp.mpf(float(q[-1])) for q in z), 40)
    rec = dict(D=c.D_str, M=c.M, kf=c.kw["kfreeze"], ks=c.kw["ks"], Delta=D_str, A=abs(a[1]), h={k: abs(v) for k, v in a.items()}, F=nF, gain=gain,
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), **extra)
    m = {k: meta[k] for k in ("M", "nodes", "kt", "kc", "form", "hmob") if k in meta}
    m.update(D=float(c.D), D_str=mp.nstr(c.D, 50), ks=c.kw["ks"], kfreeze=c.kw["kfreeze"], segs=c.segs, F=nF, solved=True, plan_tol=1e-38,
             parts=4, source="ladder_solve.py")
    save_o(out, list(z) + [np.zeros(c.L)] * 4, m)
    with open(out + ".jsonl", "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(f"  SOLVED D {c.D_str}: Delta {D_str}, A {rec['A']:.7f}, h3/h1 {rec['h'][3] / rec['h'][1]:.4f}, h13/h1 {rec['h'][13] / rec['h'][1]:.1e}, "
          f"|F| {nF:.1e}, Delta's error by the gain {gain * nF:.1e}", flush=True)
    return D_str


def solve(argv, o):
    z8, meta = load_o(argv[0])
    D = o.get("D", meta["D_str"])
    ks, thr, tol = int(o.get("ks", 260)), int(o.get("threads", 2)), float(o.get("tol", 1e-36))
    if int(o.get("M", meta["M"])) != int(meta["M"]):
        z8 = resample_s(z8, int(meta["M"]), int(o["M"]), len(meta["nodes"]))
        meta = dict(meta, M=int(o["M"]))
    z = [np.array(q) for q in z8[:4]]
    if o.get("mutate") == "sign":
        th = np.pi * np.arange(int(meta["M"])) / int(meta["M"])
        z[0][:len(th)] -= 0.5 * 2 / len(th) * (z[0][:len(th)] @ np.cos(th)) * np.cos(th)
    c, z, nF, ok = staged(meta, D, z, int(o.get("kf", 13)), ks, thr, tol, int(o.get("first", 3)),
                          partial=bool(int(o.get("partial", 0))))
    if not ok:
        return 1
    got = finish(c, z, nF, meta, argv[1], dict(start=os.path.basename(argv[0]), mutate=o.get("mutate", "none")))
    if "ref" in o:
        d = abs(mp.mpf(got) - mp.mpf(o["ref"]))
        ok = d <= mp.mpf(o.get("ref_tol", "1e-9"))
        print(f"  against {o['ref']}: off by {mp.nstr(d, 3)}: {'ok' if ok else 'FAIL'}", flush=True)
        return 0 if ok else 1
    return 0


def stored(D):
    """the known solution's Delta at D: the cubic through the four nearest rows of delta_all.csv"""
    import csv
    from dd_parts import D_exact
    rows = [(float(D_exact(r)), float(r["Delta"])) for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_all.csv"))) if r["Delta"]]
    rows = sorted(set(rows), key=lambda r: abs(r[0] - D))
    pts = {}
    for d, v in rows:
        if all(abs(d - q) > 1e-3 for q in pts):
            pts[d] = v
        if len(pts) == 4:
            break
    return sum(v * np.prod([(D - b) / (a - b) for b in pts if b != a]) for a, v in pts.items())


def walk(argv, o):
    from second_walk import plain
    os.makedirs(argv[0], exist_ok=True)
    sts = [load_o(p) for p in o["states"].split(",")]
    bad = 0
    for D in o["D"].split(","):
        n = float(D) - 2
        use = sorted(sts, key=lambda s: abs(1 / (float(s[1]["D"]) - 2) - 1 / n))[:int(o.get("deg", 3)) + 1]
        z8 = plain(use, D, int(use[0][1]["M"]), len(use[0][1]["nodes"]))
        z = [np.asarray(q).copy() for q in z8[:4]]
        meta = dict(use[0][1])
        print(f"D {D} from " + ", ".join(f"{float(m['D']):g}" for _, m in use) + f": start Delta {z[0][-1]:.10f}", flush=True)
        c, z, nF, ok = staged(meta, D, z, int(o.get("kf", 13)), int(o.get("ks", 260)), int(o.get("threads", 2)), float(o.get("tol", 1e-36)),
                              partial=bool(int(o.get("partial", 0))))
        if not ok:
            print(f"STOP: D {D} not solved, |F| {nF:.1e}", flush=True)
            return 1
        out = os.path.join(argv[0], f"D{D}.npz")
        got = finish(c, z, nF, meta, out, dict(start="walk"))
        sts.append(load_o(out))
        if int(o.get("csv", 0)):
            d = float(got) - stored(float(D))
            bad += abs(d) > 1e-6
            print(f"  against delta_all.csv: {d:+.1e} {'ok' if abs(d) <= 1e-6 else 'FAIL'}", flush=True)
    return int(bad > 0)


if __name__ == "__main__":
    mp.mp.dps = 50
    pos = [a for a in sys.argv[2:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--"))
    sys.exit(dict(solve=solve, walk=walk)[sys.argv[1]](pos, opt))
