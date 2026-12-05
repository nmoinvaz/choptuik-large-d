#!/usr/bin/env python3
"""#1153 check K2 (notes/LOW_D_CONTINUE.md section 4): the tilted chart in hp on a converged low-D state.

    python3 tilt_k2.py STATE.npz OUT.json [--A=1.45e-3] [--kappa=5.5] [--mutate=nochart] [--threads=4]

The state's densest segment (the valley's, nodes x_a -> x_b) is tilted with x = xi + h(theta) beta(xi),
h' = A (phi - <phi>), phi = exp(kappa (cos 2(theta - theta_v) - 1)), theta_v the valley's grid angle at x_a (the same h
as the probe I1153-mac/probes/p2_tilt_segment.py). That segment's steps are planned again in the tilted chart; every
other segment keeps the stored plan. Since beta vanishes at both nodes, the residual's block at node x_b then reads the
two charts' difference: the tilted integration from the stored node state at x_a against the stored state at x_b.

Pass (written before the run, LOW_D_CONTINUE.md section 4): that block's largest relative mismatch at most 1e-6 at
M 320 and 1.5e-7 at M 384, falling with M; every other block equal to the untilted residual's (the tilt touches one
segment). Control: --mutate=nochart (the chart's term omega x_theta dropped) on the true chart's plan must fail, above
1e-3 or non-finite.

Residual block b of multishoot holds segment n_(b-1) -> n_b (rows 4M b on, row_block; hp/renode_o.py), so the segment
nodes[b] -> nodes[b+1] is block b + 1, while node b + 1's data sit at 2M + 4M (b + 1) in z (off_node). The segment
must be the valley's, [0.01, 0.02]; any other refuses the run (exit 2).
"""
import json
import sys
import time

import numpy as np

from hpkernel.driver import load, make_solver


def opt(name, default):
    for a in sys.argv[3:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def split_dd(x):
    hi = np.asarray(x, dtype=float)
    return hi, np.zeros_like(hi)


def main():
    state, out = sys.argv[1], sys.argv[2]
    A, kappa = float(opt("A", "1.45e-3")), float(opt("kappa", "5.5"))
    mutate = 1 if opt("mutate", "none") == "nochart" else 0
    threads = int(opt("threads", "4"))
    zh, zl, meta = load(state)
    M, nodes, D = int(meta["M"]), list(meta["nodes"]), float(meta["D"])
    kfreeze = meta.get("kfreeze")
    match_node = meta.get("match_node")
    kfreeze = None if kfreeze is None else int(kfreeze)
    match_node = None if match_node is None else int(match_node)
    segs = [list(g) for g in meta["segs"]]
    kt, kc, ks = int(meta.get("kt", 36)), int(meta.get("kc", meta.get("kcs", 60))), int(meta.get("ks", 100))
    b = max(range(len(nodes) - 1), key=lambda i: len(segs[i]))
    xa, xb = nodes[b], nodes[b + 1]
    print(f"segment {b}: [{xa}, {xb}], {len(segs[b]) - 1} steps; kfreeze {kfreeze}, match_node {match_node}", flush=True)
    if (xa, xb) != (0.01, 0.02):
        print(f"the densest segment is [{xa}, {xb}], not the valley's [0.01, 0.02]", file=sys.stderr)
        sys.exit(2)
    z = np.asarray(zh) + np.asarray(zl)
    # the valley's angle at x_a, on the half grid theta_j = pi j / M (c is even, period pi)
    c_a = z[2 * M + 4 * M * b + 3 * M: 2 * M + 4 * M * b + 4 * M]
    th = np.pi * np.arange(2 * M) / M
    iv = int(np.argmin(c_a - xa))
    thv = th[iv]
    phi = np.exp(kappa * (np.cos(2 * (th - thv)) - 1))
    hp_ = A * (phi - phi.mean())
    k = np.fft.fftfreq(2 * M, d=1.0 / (2 * M))
    k[M] = 0.0
    hk = np.fft.fft(hp_)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.real(np.fft.ifft(np.where(k != 0, hk / (1j * k), 0.0)))
    hh, hl = split_dd(h[:M])
    qh, ql = split_dd(hp_[:M])

    s = make_solver(D, M, nodes=nodes, kt=kt, kc=kc, ks=ks, threads=threads, kfreeze=kfreeze, match_node=match_node)
    s.set_segs(segs)
    t0 = time.time()
    fh0, fl0 = s.residual(zh, zl)
    f0 = np.asarray(fh0) + np.asarray(fl0)
    s.set_tilt(xa, xb, list(hh), list(hl), list(qh), list(ql), 0)
    plan = s.plan(zh, zl, float(opt("tol_step", "1e-30")), float(opt("hmax", "0.05")))
    segs_t = [list(g) for g in segs]
    segs_t[b] = list(plan[b])
    s.set_segs(segs_t)
    if mutate:
        # the control runs the true chart's steps: planned on the mutated field the step size collapses and the
        # planner does not end (11.5 h at M 320 before it was stopped)
        s.set_tilt(xa, xb, list(hh), list(hl), list(qh), list(ql), mutate)
    fh, fl = s.residual(zh, zl)
    f = np.asarray(fh) + np.asarray(fl)
    blk = slice(4 * M * (b + 1), 4 * M * (b + 2))
    zblk = slice(2 * M + 4 * M * (b + 1), 2 * M + 4 * M * (b + 2))
    scale = max(np.abs(z[zblk]).max(), 1e-300)
    rel = float(np.abs(f[blk]).max() / scale) if np.all(np.isfinite(f[blk])) else float("inf")
    fb = f[blk]
    per_field = {name: float(np.abs(fb[i * M:(i + 1) * M]).max() / scale) for i, name in enumerate(("p", "m", "a", "c"))}
    others = np.ones(len(f), dtype=bool)
    others[blk] = False
    same_elsewhere = bool(np.array_equal(f[others], f0[others]))
    bar = 1e-6 if M <= 320 else 1.5e-7
    if mutate:
        passed = (not np.isfinite(rel)) or rel > 1e-3
    else:
        passed = rel <= bar and same_elsewhere
    rec = dict(state=state, D=D, M=M, segment=[xa, xb], A=A, kappa=kappa, theta_v=float(thv), mutate=opt("mutate", "none"),
               steps_x=len(segs[b]) - 1, steps_tilted=len(segs_t[b]) - 1, untilted_block=float(np.abs(f0[blk]).max() / scale),
               end_rel=rel, per_field=per_field, bar=bar if not mutate else 1e-3, same_elsewhere=same_elsewhere, passed=bool(passed),
               wall_s=round(time.time() - t0, 1))
    json.dump(rec, open(out, "w"), indent=1)
    print(json.dumps(rec))
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
