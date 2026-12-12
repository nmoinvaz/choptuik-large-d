#!/usr/bin/env python3
"""Newton on the tilted chart from a converged untilted state, uniform or tau-mapped (tau_map.py), with the chart of
tilt_det.py on the valley segment [0.01, 0.02]: the converged tilted state, and Delta's move from the untilted one, which
is the tilted discretization's own Delta error on that grid to first order.

    python3 i1274/tilt_newton.py OUT_PREFIX STATE.npz [--A=1.45e-3] [--kappa=5.5] [--jac=dd|f64] [--it_max=6]
                                 [--tol=1e-27] [--threads=6] [--hmax=0.05] [--notilt] [--mutate=0|1] [--allow_unraw]

One Newton step per call of driver.newton_solve (the segments outward, the stored state's layout), each logged to
OUT_PREFIX.jsonl: max|F|, max|dz|, Delta (decimal, from hi + lo) and its move from the start. The run ends when |F| is
below --tol, at the floor (a step that cuts |F| by less than 10 times with max|dz| at most 1e-12), or at --it_max.
The state is saved to OUT_PREFIX.npz with the chart (meta "tilt": A, kappa, iv, the segment, h and h' as hi and lo
lists) for rii.py --tilt.

jac: the double-double Jacobian is the default. On the tau-mapped grid with the tilt, the f64 Jacobian's steps cut |F|
only 1.3 to 7 times (M' 128 and 160, D 3.044375), where the double-double one cuts it 555 times. --notilt takes the
same steps untilted (the control: no move of Delta beyond rounding). --mutate=1 drops the chart's term omega x_theta
(the kernel's control: a far larger move).
"""
import argparse
import json
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

getcontext().prec = 40


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("state")
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--jac", default="dd")
    ap.add_argument("--it_max", type=int, default=6)
    ap.add_argument("--tol", type=float, default=1e-27)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--notilt", action="store_true")
    ap.add_argument("--mutate", type=int, default=0)
    from raw_out import FLAG, HELP, require_raw
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(a.out + ".jsonl", allow=a.allow_unraw)
    t0 = time.time()

    def log(msg):
        print(f"[{time.time() - t0:6.0f} s] {msg}", flush=True)

    import hpkernel
    import mode_matched as MMD
    import tilt_det as TD
    from hpkernel.driver import load, newton_solve, save
    zh, zl, meta = load(a.state)
    zh, zl = np.asarray(zh, dtype=float), np.asarray(zl, dtype=float)
    M, nodes, grid = int(meta["M"]), list(meta["nodes"]), meta.get("map")
    b = next(i for i in range(len(nodes) - 1) if (nodes[i], nodes[i + 1]) == TD.VALLEY)
    s = MMD.make(meta, a.threads)
    info = dict(state=os.path.basename(a.state), D=meta["D"], M=M, map=grid, jac=a.jac, tilt=not a.notilt,
                mutate=a.mutate, kernel=hpkernel.__file__)
    tilt = None
    if not a.notilt:
        o = 2 * M + 4 * M * b
        c_a = zh[o + 3 * M:o + 4 * M] + zl[o + 3 * M:o + 4 * M]
        th, gp = TD.angles(M, grid)
        iv = int(np.argmin(c_a - TD.VALLEY[0]))
        h, hp, _ = TD.chart(th, th[iv], a.A, a.kappa)
        (hh, hl), (qh, ql) = TD.split(h), TD.split(hp)
        s.set_tilt(TD.VALLEY[0], TD.VALLEY[1], hh, hl, qh, ql, a.mutate, None if grid is None else [float(g) for g in gp])
        tilt = dict(A=a.A, kappa=a.kappa, iv=iv, valley=list(TD.VALLEY), h_hi=hh, h_lo=hl, hp_hi=qh, hp_lo=ql)
        info.update(A=a.A, kappa=a.kappa, iv=iv)
    segs = MMD.planned(s, zh, zl, a.hmax)
    D0 = Decimal(zh[-1]) + Decimal(zl[-1])
    F = MMD.residual_max(s, zh, zl)
    log(f"{info['state']}: D {meta['D']} M {M} map {grid} tilt {not a.notilt} mutate {a.mutate} jac {a.jac}; "
        f"{sum(len(g) - 1 for g in segs)} steps; |F| {F:.3e}; Delta {D0}")

    def write(row):
        with open(a.out + ".jsonl", "a") as fh:
            fh.write(json.dumps(row) + "\n")

    write(dict(info, step=0, F=F, Delta=str(D0)))
    reason = "it_max"
    for k in range(1, a.it_max + 1):
        if F < a.tol:
            reason = "tol"
            break
        t1 = time.time()
        z0h, z0l = zh.copy(), zl.copy()
        zh, zl, _ = newton_solve(s, zh, zl, tol=1e-45, it_max=1, jac=a.jac, verbose=False, engine="py")
        zh, zl = np.asarray(zh, dtype=float), np.asarray(zl, dtype=float)
        F1 = MMD.residual_max(s, zh, zl)
        dz = float(np.abs((zh - z0h) + (zl - z0l)).max())
        Dk = Decimal(zh[-1]) + Decimal(zl[-1])
        write(dict(info, step=k, F=F1, dz=dz, Delta=str(Dk), shift=float(Dk - D0), sec=round(time.time() - t1, 1)))
        log(f"step {k}: |F| {F1:.3e} (cut {F / F1:.3g}), max|dz| {dz:.2e}; Delta {Dk}; move {float(Dk - D0):+.3e}")
        floor = F / F1 < 10 and dz <= 1e-12
        F = F1
        if floor:
            reason = "floor"
            break
    else:
        if F < a.tol:
            reason = "tol"
    meta_o = dict(meta, segs=[list(g) for g in segs], tilt=tilt, tilt_newton=dict(start=info["state"], reason=reason,
                  F=F, jac=a.jac))
    save(a.out + ".npz", zh, zl, meta_o)
    log(f"end ({reason}): |F| {F:.3e}, Delta {Decimal(zh[-1]) + Decimal(zl[-1])}; saved {a.out}.npz")


if __name__ == "__main__":
    main()
