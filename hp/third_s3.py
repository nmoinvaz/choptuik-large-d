#!/usr/bin/env python3
"""The third echoing solution below D 14 (#1326) in form S: one solve per D and grid, by damped Newton.

    python3 third_s3.py OUTDIR --D=14,12 --states=S1.npz,S2.npz,... [--M=48 --kf=25 --deg=3 --ks=0 --kc=400 --node=0.8
        --threads=4 --tol=1e-19 --it=30 --hq=0 --mutate=none|sign] [--allow_unraw]
    python3 third_s3.py OUTDIR --D=14.2032 --states=S.npz --stages=15,19,23,25 [...]

Each D starts from the polynomial in 1/(D - 2) through the --deg + 1 nearest states (second_walk.plain), each brought to
--M points, and every solve joins the states. p1's harmonics 1 to --kf are free and those above are held at zero. --stages
frees them in turn, each stage starting from the last. The Jacobian is double-double, enough below D 20, where Delta's gain is
about 1e10; --hq=1 takes the center block's and Delta's columns in quad above M 48 (ladder_solve.py's rule for large D) and
--hq=2 is ladder_solve.py's own Jacobian.

--node is the last node before the light cone, which sets the grid error on 48 points (at 0.7 it is far above that at
0.8, #1326); a state on another one is re-noded first.

A step is Newton's with each block's part cut to 0.2 in the scaled variables, as ladder_solve.newton does it; once the
steps are below 1e-4 the factors are kept while they contract. The end is a
step below 1e-10, or max |F| <= --tol with a step below 1e-6 after at least one step. The record also has the gain (the sum of
|dDelta/dF|), Delta's first-order change under 300 more horizon terms and under 40 more center terms, and whether it solved.
--ks=0 takes 704 up to M 48 and 1100 above.

One record per solve in OUTDIR/s3.jsonl and the state in OUTDIR/D<D>_M<M>_k<kf>.npz. --mutate=sign flips every step
and must fail.
"""
import argparse
import json
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.update(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import a_to_s, resample_s, s_to_a, scale_s  # noqa: E402
from ladder_solve import C, System, blocks  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from second_walk import plain  # noqa: E402


class Lean(System):
    """System with a double-double Jacobian; quad columns only where double-double is known to fail"""
    hq = 0

    def jacobian(self, z):
        if self.hq == 2:
            return System.jacobian(self, z)
        j = [np.array(q) for q in self.s.jacobian_s([C(z[0]), C(z[1])], 0)]
        if self.hq == 1 and self.M > 48:  # as ladder_solve.py: the center block's and Delta's columns are 1e-22 off in double-double
            cols = np.concatenate([np.arange(2 * self.M), [self.L - 1]])
            q = self.s.jacobian_sub_s([C(np.asarray(p)) for p in z[:4]], np.arange(self.L), cols)
            j[0][:, cols], j[1][:, cols] = np.asarray(q[0]), np.asarray(q[1])
        return tuple(self.untie(j))


def renode_last(z8, meta, x, threads):
    """the state with its last node moved to x, the new node read from the series (double-double at best: a start)"""
    from hpkernel.driver import make_solver, renode
    nodes = list(meta["nodes"])
    if nodes[-1] == x:
        return z8, meta
    M, K, D = int(meta["M"]), len(nodes), mp.mpf(meta["D_str"])
    new = nodes[:-1] + [x]
    za = s_to_a(sum(np.asarray(q) for q in z8[::-1]), float(D), M, K, nodes)
    sa = make_solver(D, M, nodes=nodes, kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]), threads=threads)
    zs = a_to_s(renode(sa, za, np.zeros_like(za), nodes, new, M), M, K)
    return zs + [np.zeros_like(zs[0])] * 6, {k: v for k, v in dict(meta, nodes=new).items() if k != "segs"}


def setup(meta, D, kf, ks, kc, threads, zh, hq=0):
    c = Lean(dict(meta, kc=kc), D, kf, threads, ks)
    c.hq = hq
    c.plan(zh, 1e-38)
    return c


def solve(c, z, tol, it_max, sign=1.0, say="", cap=0.2):
    """Newton in four parts with ladder_solve.newton's rule, each block's step cut to cap in the scaled variables, and the
    factors kept while steps are small; (z, max |F|, solved, DDLu of the last Jacobian)"""
    from multidouble import DDLu, qd_axpy
    o = np.zeros(c.L)
    f, lu, last, t0 = c.F(z), None, np.inf, time.time()
    for it in range(it_max):
        nF = float(np.abs(np.asarray(f[0])).max())
        if not np.isfinite(nF):
            break
        kept = lu is not None and last < 1e-4
        if not kept:
            J = c.J(z)
            lu = DDLu(C(J[0]), C(J[1]))
        d = [sign * np.asarray(v) for v in lu.solve(C(-np.asarray(f[0])), C(-np.asarray(f[1])))]
        y = np.abs(scale_s(z[0] + d[0], c.D, c.M, c.K) - scale_s(z[0], c.D, c.M, c.K))
        size = [float(y[b].max()) for b in blocks(c.M, c.K)]
        big = max(size)
        if not np.isfinite(big) or size[-1] > 100.0:
            print(f"    {say}it {it}: |F| {nF:.1e}, steps by block " + " ".join(f"{v:.0e}" for v in size), flush=True)
            break
        # at least one step: a newly freed harmonic can leave |F| below --tol with its own directions unsolved
        if it and nF <= tol and big < 1e-6 or big < 1e-10 and nF <= tol:
            return z, nF, True, lu
        if size[-1] > cap:
            d = [v * cap / size[-1] for v in d]
            size = [v * cap / size[-1] for v in size]
        for bl, v in zip(blocks(c.M, c.K), size):
            if v > cap:
                for q in d:
                    q[bl] *= cap / v
        z = [C(np.asarray(p)) for p in qd_axpy(1.0, C(d[0]), C(d[1]), o, o, *z)]
        f = c.F(z)
        print(f"    {say}it {it}: |F| {nF:.2e} steps by block " + " ".join(f"{v:.0e}" for v in size)
              + f"{' (factors kept)' if kept else ''} Delta {z[0][-1]:.13f} {time.time() - t0:.0f} s", flush=True)
        # a kept factor that no longer contracts is dropped
        last = np.inf if kept and big > 0.3 * last else big
        nF = float(np.abs(np.asarray(f[0])).max())
        if big < 1e-10 and nF <= tol:       # a tiny step with the wrong sign also leaves |F| above tol
            return z, nF, True, lu
    return z, float(np.abs(np.asarray(f[0])).max()), False, lu


def record(c, z, nF, lu, meta, ks, kc, threads):
    """gain, Delta and the two series' changes"""
    e = np.zeros(c.L)
    e[-1] = 1.0
    g = np.asarray(lu.solve(C(e), C(0 * e), transpose=True)[0])
    gain = float(np.abs(g).sum())
    F0 = [np.asarray(q) for q in c.F(z)]
    trunc = {}
    for name, ks1, kc1 in (("ks+300", ks + 300, kc), ("kc+40", ks, kc + 40)):
        c1 = setup(dict(meta, kc=kc1), c.D_str, c.kw["kfreeze"], ks1, kc1, threads, z[0])
        F1 = [np.asarray(q) for q in c1.F(z)]
        trunc[name] = float(abs(g @ sum(a - b for a, b in zip(F1, F0))))      # Delta's first-order change
    with mp.workdps(60):
        D_str = mp.nstr(mp.fsum(mp.mpf(float(q[-1])) for q in z), 40)
    p = z[0][:c.M] * np.sqrt(c.n)
    h = {k: abs(2.0 / c.M * complex(p @ np.cos(k * c.th), p @ np.sin(k * c.th))) for k in range(1, c.kw["kfreeze"] + 1, 2)}
    return D_str, gain, trunc, h


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--D", required=True)
    ap.add_argument("--states", required=True)
    ap.add_argument("--M", type=int, default=48)
    ap.add_argument("--kf", type=int, default=25)
    ap.add_argument("--stages", default="")
    ap.add_argument("--deg", type=int, default=3)
    ap.add_argument("--ks", type=int, default=0)
    ap.add_argument("--kc", type=int, default=400)
    ap.add_argument("--node", type=float, default=0.8)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tol", type=float, default=1e-19)
    ap.add_argument("--it", type=int, default=30)
    ap.add_argument("--hq", type=int, default=0)
    ap.add_argument("--mutate", default="none", choices=["none", "sign"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    log = os.path.join(a.outdir, "s3.jsonl")
    require_raw(log, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    mp.mp.dps = 60
    ks = a.ks or (704 if a.M <= 48 else 1100)
    states = []
    for path in a.states.split(","):
        z, m = renode_last(*load_o(path), a.node, a.threads)
        states.append((z, m, path))
    bad = 0
    for D in a.D.split(","):
        x = 1 / (mp.mpf(D) - 2)
        near = sorted(states, key=lambda s: (abs(1 / (mp.mpf(s[1]["D_str"]) - 2) - x), -int(s[1]["M"])))
        use = []
        for s in near:
            if all(abs(mp.mpf(s[1]["D_str"]) - mp.mpf(u[1]["D_str"])) > 1e-9 for u in use):
                use.append(s)
            if len(use) == a.deg + 1:
                break
        sts = [(z if int(m["M"]) == a.M else resample_s(z, int(m["M"]), a.M, len(m["nodes"])), dict(m, M=a.M)) for z, m, _ in use]
        meta = dict(sts[0][1])
        z8 = sts[0][0] if len(sts) == 1 and abs(mp.mpf(meta["D_str"]) - mp.mpf(D)) < 1e-9 else plain(sts, D, a.M, len(meta["nodes"]))
        z = [C(np.array(q)) for q in z8[:4]]
        for kf in [int(v) for v in a.stages.split(",")] if a.stages else [a.kf]:
            t0 = time.time()
            c = setup(meta, D, kf, ks, a.kc, a.threads, z[0], a.hq)
            z, nF, ok, lu = solve(c, z, a.tol, a.it, -1.0 if a.mutate == "sign" else 1.0, say=f"D {D} M {a.M} kf {kf} ")
            row = dict(D=D, M=a.M, kf=kf, ks=ks, kc=a.kc, solved=bool(ok), F=nF, start=[os.path.basename(p) for _, _, p in use],
                       start_D=[s[1]["D_str"] for s in use], mutate=a.mutate)
            out = os.path.join(a.outdir, f"D{D}_M{a.M}_k{kf}{'' if a.mutate == 'none' else '_' + a.mutate}.npz")
            if ok:
                Delta, gain, trunc, h = record(c, z, nF, lu, meta, ks, a.kc, a.threads)
                row.update(Delta=Delta, gain=gain, trunc=trunc, h=h)
                m = {k: meta[k] for k in ("nodes", "kt", "form", "hmob") if k in meta}
                m.update(M=a.M, D=float(c.D), D_str=D, ks=ks, kc=a.kc, kfreeze=kf, segs=c.segs, F=nF, solved=True, parts=4,
                         plan_tol=1e-38, source="third_s3.py")
                save_o(out, list(z) + [np.zeros(c.L)] * 4, m)
                row["state"] = os.path.basename(out)
            row["seconds"] = round(time.time() - t0)
            row["utc"] = time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())
            with open(log, "a") as f:
                f.write(json.dumps(row) + "\n")
            print(f"D {D} M {a.M} kf {kf}: {'SOLVED' if ok else 'NOT SOLVED'} |F| {nF:.1e} Delta {row.get('Delta', '')[:22]} "
                  f"gain {row.get('gain', 0):.1e} trunc {row.get('trunc')} {row['seconds']} s", flush=True)
            if not ok:
                bad += 1
                break
        if ok:
            states.append((list(z) + [np.zeros(len(z[0]))] * 4, dict(meta, D_str=D, M=a.M), out))
        else:
            print(f"STOP: D {D} not solved", flush=True)
            break
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
