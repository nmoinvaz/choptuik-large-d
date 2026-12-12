#!/usr/bin/env python3
"""#1274: the matched mode determinant D_m(lam) (mode_matched.py) with the valley segment on the tilted chart, which the
matched layout runs inward, on a state of the tau-mapped grid (tau_map.py) or the uniform one.

    python3 i1274/tilt_det.py OUT.jsonl STATE.npz LAM [LAM ...] [--A=1.45e-3] [--kappa=5.5] [--mutate=0|1|2]
                              [--notilt] [--match=valley|N] [--threads=6] [--hmax=0.05] [--allow_unraw]

The chart is pilot.py's (tilt_k2.py's): h' = A (phi - <phi>), phi = exp(kappa (cos 2 (theta - theta_v) - 1)), h with
mean zero, theta_v the grid angle of min (c - x) at the valley's inner node. Here both come from their Fourier series,
h' = A e^-kappa (I_0 + 2 sum I_n cos 2n u) - A e^-kappa I_0 and h = A e^-kappa sum I_n sin(2n u) / n, u = theta - theta_v,
so they can be evaluated at the mapped angles theta_j = g(s_j); set_tilt then checks h' against h with g'(s_j) (gp).
On the uniform grid this is pilot.tilt_chart's chart up to its aliasing. --mutate 1 drops the chart term omega x_theta,
2 runs the inward segment's first step in x (the kernel's controls); --notilt evaluates the untilted D_m on this build.
Each LAM gives one row: sign and ln|D_m|, the LU's pivot range, the state's residual on the matched layout and the plan.
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import mode_matched as MMD  # noqa: E402
import tau_map  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

VALLEY = (0.01, 0.02)


def angles(M, grid, dps=40):
    """theta_j = g(s_j) and g'(s_j) at s_j = pi j / M (mpf), the uniform grid when grid is None"""
    with mp.workdps(dps):
        if grid is None:
            return [mp.pi * j / M for j in range(M)], [mp.mpf(1)] * M
        s0, L = mp.mpf(grid[0]), mp.mpf(grid[1])
        th, gp = zip(*(tau_map.g_and_gp(mp.pi * j / M, s0, L) for j in range(M)))
        return list(th), list(gp)


def chart(th, theta_v, A, kappa, dps=40):
    """h and h' at the angles th (mpf lists), from the Fourier series of phi"""
    with mp.workdps(dps):
        A, kappa = mp.mpf(A), mp.mpf(kappa)
        ek = mp.exp(-kappa)
        n_max = 1
        while ek * mp.besseli(n_max, kappa) / n_max > mp.mpf(10) ** (-dps):
            n_max += 1
        In = [ek * mp.besseli(n, kappa) for n in range(n_max + 1)]
        h, hp = [], []
        for t in th:
            u = t - theta_v
            h.append(A * mp.fsum(In[n] * mp.sin(2 * n * u) / n for n in range(1, n_max + 1)))
            hp.append(A * (mp.exp(kappa * (mp.cos(2 * u) - 1)) - In[0]))
        return h, hp, n_max


def split(xs):
    hi = np.array([float(x) for x in xs])
    lo = np.array([float(x - mp.mpf(float(x))) for x in xs])
    return list(hi), list(lo)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("state")
    ap.add_argument("lams", nargs="+")
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--mutate", type=int, default=0)
    ap.add_argument("--notilt", action="store_true")
    ap.add_argument("--match", default="valley")
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(a.out, allow=a.allow_unraw)
    t0 = time.time()

    def log(msg):
        print(f"[{time.time() - t0:6.0f} s] {msg}", flush=True)

    import hpkernel
    from hpkernel.driver import load
    zh, zl, meta = load(a.state)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    grid = meta.get("map")
    b = next(i for i in range(len(nodes) - 1) if (nodes[i], nodes[i + 1]) == VALLEY)
    m = b if a.match == "valley" else int(a.match)
    s = MMD.make(meta, a.threads, match_node=m)
    info = dict(state=os.path.basename(a.state), D=meta["D"], M=M, K=len(nodes), map=grid, match=m, x_m=nodes[m],
                tilt=not a.notilt, A=a.A, kappa=a.kappa, mutate=a.mutate, hmax=a.hmax, kernel=hpkernel.__file__)
    if not a.notilt:
        o = 2 * M + 4 * M * b
        c_a = np.asarray(zh[o + 3 * M:o + 4 * M]) + np.asarray(zl[o + 3 * M:o + 4 * M])
        th, gp = angles(M, grid)
        iv = int(np.argmin(c_a - VALLEY[0]))
        h, hp, n_max = chart(th, th[iv], a.A, a.kappa)
        (hh, hl), (qh, ql) = split(h), split(hp)
        s.set_tilt(VALLEY[0], VALLEY[1], hh, hl, qh, ql, a.mutate, None if grid is None else [float(g) for g in gp])
        info.update(iv=iv, theta_v=float(th[iv]), n_max=n_max, max_h=float(max(abs(x) for x in h)),
                    min_c_minus_x=float(c_a.min() - VALLEY[0]))
        log(f"tilt on [{VALLEY[0]}, {VALLEY[1]}] (segment {b + 1}, inward: match node {m}): A {a.A:g}, kappa "
            f"{a.kappa:g}, theta_v {float(th[iv]):.6f} (index {iv}), max|h| {info['max_h']:.3e}, {n_max} terms, "
            f"mutate {a.mutate}")
    segs = MMD.planned(s, zh, zl, a.hmax)
    info.update(steps=sum(len(g) - 1 for g in segs), steps_valley=len(segs[b]) - 1,
                F_m=MMD.residual_max(s, zh, zl))
    log(f"{info['state']}: D {meta['D']} M {M} map {grid}; matched plan {info['steps']} steps ({info['steps_valley']} "
        f"in the valley), |F| {info['F_m']:.3e}")
    for lam in a.lams:
        t = time.time()
        sg, la, pmin, pmax = s.mode_det(zh, zl, float(lam), 0.0)
        row = dict(info, lam=float(lam), sign=float(sg), ln=float(la), pmin=float(pmin), pmax=float(pmax),
                   sec=round(time.time() - t, 1))
        log(f"lam {lam}: sign {sg:+.0f} ln|D_m| {la:.9f} pivots {pmin:.2e}..{pmax:.2e} ({row['sec']} s)")
        with open(a.out, "a") as fh:
            fh.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    main()
