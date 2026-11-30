"""#1129, option (a), step 2: a one-node start for factored_solve.py with the join at x_J past the source state's last
node x_l (z_J = 2/3: x_J = sqrt(2/3)).

    python3 join_start.py STATE.npz --xJ=X --out=OUT.npz [--h=1] [--kt=36] [--kc=240 --ks=160 --a=1] [--ks2=K,...]
        [--horizon=0] [--threads=2] [--mutate=steps]

The source state's p, m, c at x_l are carried to x_J by form S's Taylor steps (Solver.path_s, eight parts, order kt)
in n and 2n equal steps, n = ceil((x_J - x_l) N / h), N = (D - 2)/2: the ladder's own steps near x_l are 1-2/N. The
2n result is kept; the two differ by the steps' error, printed per field relative to the field's largest value at x_J.
Criterion, fixed before the runs: at most 1e-60 (exit 1 above it). --mutate=steps takes n = 2 and must FAIL.

The start is the source's (p1, c0), the path's p, m, c at x_J, the source's m_h and Delta: 6M + 1 values, saved with
save_o and meta nodes [x_J], segs None, which factored_solve.py reads with --node 0. Reported, not judged: the factored
residual at the start (centre series to kc against the node, A_0 to ks in the Moebius variable with parameter a
against the node; kernel_blocks), with --ks2 the horizon block's change when A_0 stops at each ks2 instead (its
truncation at the join), and with --horizon=1 the source's full horizon series (its ks and a) at x_J against
the path (one octo-double horizon series: about a minute at D 1e3, too slow at D 2e4).
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

import form_s
from factored_check import kernel_blocks, kernel_report
from octo_corrector import load_o, o8, save_o


def opt(name, dflt):
    return next((x.split("=", 1)[1] for x in sys.argv if x.startswith(f"--{name}=")), dflt)


def rel_field(a, b, M):
    """per field (p, m, c): max |a - b| over max |b|, a and b eight-part arrays of 3M values summed in mpmath"""
    out = []
    with mp.workprec(64 * 53):
        for f in range(3):
            va = [mp.fsum(mp.mpf(float(p[f * M + i])) for p in a) for i in range(M)]
            vb = [mp.fsum(mp.mpf(float(p[f * M + i])) for p in b) for i in range(M)]
            nb = max(abs(v) for v in vb)
            out.append(float(max(abs(x - y) for x, y in zip(va, vb)) / nb) if nb else float("inf"))
    return out


def main():
    path = [x for x in sys.argv[1:] if not x.startswith("--")][0]
    xJ, outp = float(opt("xJ", repr(math.sqrt(2 / 3)))), opt("out", None)
    if outp is None:
        raise SystemExit("--out is required")
    h, kt, thr = float(opt("h", "1")), int(opt("kt", "36")), int(opt("threads", "2"))
    kc, ks, a = int(opt("kc", "240")), int(opt("ks", "160")), float(opt("a", "1"))
    mut = opt("mutate", "")
    if mut not in ("", "steps"):
        raise SystemExit("--mutate takes steps")
    print("kernel", kernel_report(), flush=True)
    z8, meta = load_o(path)
    if meta.get("held"):
        raise SystemExit(f"held harmonics {meta['held']}: their offset (form_s.HeldS) is not in this script")
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K, xl = len(nodes), float(nodes[-1])
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    N = (float(D) - 2) / 2
    n = 2 if mut == "steps" else math.ceil((xJ - xl) * N / h)
    print(f"state {path}: D {meta['D_str']} M {M}, {K} nodes, x_l {xl!r}; x_J {xJ!r} (z_J {xJ * xJ:.6f}); kt {kt}, "
          f"n {n} and {2 * n} steps; mutate '{mut}'", flush=True)
    s = form_s.make_solver_s(D, M, nodes, kt=kt, kc=int(meta["kc"]), ks=40, threads=thr, kfreeze=meta.get("kfreeze"),
                             segs=meta.get("segs"), mob=float(meta.get("hmob", 0)))
    zp = [np.ascontiguousarray(p) for p in z8]
    res = {}
    for m in (n, 2 * n):
        xs = [float(v) for v in np.linspace(xl, xJ, m + 1)]
        xs[-1] = xJ
        t0 = time.time()
        res[m] = [np.asarray(p).reshape(-1, 3 * M)[-1] for p in s.path_s(zp, xs, [m])]
        print(f"  path_s, {m} steps: {time.time() - t0:.1f} s", flush=True)
    d = rel_field(res[n], res[2 * n], M)
    ok = max(d) <= 1e-60
    print(f"step doubling: {n} against {2 * n} steps, relative difference p {d[0]:.2e}, m {d[1]:.2e}, c {d[2]:.2e}; "
          f"criterion <= 1e-60: {'PASS' if ok else 'FAIL'}", flush=True)
    pmc = res[2 * n]
    oh = 2 * M + 3 * M * K
    z1 = o8([np.concatenate([p[:2 * M], q, p[oh:oh + M], p[-1:]]) for p, q in zip(z8, pmc)])
    assert len(z1[0]) == 6 * M + 1
    mt = dict(meta, nodes=[xJ], segs=None, join_start=dict(source=os.path.basename(path), x_l=xl, n=2 * n, kt=kt,
                                                            step_doubling=d))
    save_o(outp, z1, mt)
    print(f"saved {outp}", flush=True)
    f1 = form_s.make_solver_s(D, M, [xJ], kt=kt, kc=kc, ks=ks, threads=thr, kfreeze=meta.get("kfreeze"), segs=None,
                              mob=a)
    f1.set_two_pi(1)
    t0 = time.time()
    cen, hor, ph, _ = kernel_blocks(f1, z1, M)
    print(f"factored residual at the start (kc {kc}, ks {ks}, a {a:g}, two_pi 1): centre block max "
          f"{float(max(abs(v) for v in cen)):.3e}, horizon block (A_0) max {float(max(abs(v) for v in hor)):.3e}, "
          f"phase row {float(ph):.3e} ({time.time() - t0:.1f} s)", flush=True)
    for ks2 in [int(v) for v in opt("ks2", "").split(",") if v]:
        f2 = form_s.make_solver_s(D, M, [xJ], kt=kt, kc=kc, ks=ks2, threads=thr, kfreeze=meta.get("kfreeze"),
                                  segs=None, mob=a)
        f2.set_two_pi(1)
        _, hor2, _, _ = kernel_blocks(f2, z1, M)
        print(f"  A_0's truncation: horizon block at ks {ks2} against ks {ks}: max difference "
              f"{float(max(abs(u - v) for u, v in zip(hor2, hor))):.3e}", flush=True)
    if opt("horizon", "0") == "1":
        s2 = form_s.make_solver_s(D, M, [xJ], kt=kt, kc=40, ks=int(meta["ks"]), threads=thr,
                                  kfreeze=meta.get("kfreeze"), segs=None, mob=float(meta["hmob"]))
        t0 = time.time()
        hz = [np.asarray(p).reshape(-1) for p in s2.horizon_s([np.ascontiguousarray(p) for p in z1], 0)]
        dh = rel_field(hz, pmc, M)
        print(f"the source's horizon series (ks {meta['ks']}, a {meta['hmob']}) at x_J against the path: relative "
              f"difference p {dh[0]:.2e}, m {dh[1]:.2e}, c {dh[2]:.2e} ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
