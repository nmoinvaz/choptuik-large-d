#!/usr/bin/env python3
"""#1153: a converged state of the re-noded chart given one more node below its first, at x0 * --factor (default 1/2),
so that the centre series is summed nearer the centre. Below D 3.020 its terms at x0 fall too slowly for kc 100 (the ratio
of successive terms is 0.86 at D 3.0155), and the series' tail is part of the stored solution.

    python3 node_half.py STATE.npz OUT.npz [--factor 0.5] [--threads 10] [--tol_step 1e-30] [--hmax 0.05]
                         [--mutate shift|lo] [--allow_unraw]

STATE.npz is a converged state of pilot.py or march_rn.py on a designed chart (its meta holds nodes, segs, valley, h and hp).
The new node's state is the centre series (kc terms, scaled coefficients) summed at x0 * factor, its hi words only; every
other unknown is STATE's. The new segment [x0 * factor, x0] takes the kernel's own plan at the new state (--tol_step, --hmax);
the other segments keep their stored plans. OUT is then solved by pilot.py without --D.

Checks (bars written before the first run; exit 1 when one fails):
  N1  the centre block, each old node's block, the horizon block and Delta are STATE's, bit for bit
  N2  the residual block of the new node (the series at x0 * factor minus the node) is at most 1e-12 of the node's largest value
  N3  every residual block of STATE but its first (the series at x0 minus the node at x0) is found again at its new place,
      to 1e-30 absolute
Controls: --mutate shift sums the series at 1.01 x0 * factor (N2 must fail); --mutate lo zeroes the lo words of the node at
x0 (N1 and N3 must fail).

Logged, not checked: the residual block that now ends at x0 (the Taylor steps from the new node minus the node at x0), which
measures how far the stored node at x0 is from the series' sum, and STATE's own first block.
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import pilot  # noqa: E402  (puts hp/ on the path)
from hpkernel.driver import load, save  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402


def centre_at(s, zh, zl, x, M):
    """the centre series of z summed at x, shape (4, M), in its scaled variable x / sigma (the unscaled coefficients
    overflow f64 at kc 100 when sigma is small: 1.2e-4 at D 3.0155)"""
    h, l = s.series(np.ascontiguousarray(zh), np.ascontiguousarray(zl), 0, True)
    c = (np.asarray(h) + np.asarray(l)).reshape(-1, 4, M)
    t = x / s.series_scale(0)
    v = np.zeros((4, M))
    for k in range(c.shape[0] - 1, -1, -1):
        v = v * t + c[k]
    return v


def residual(ch, zh, zl):
    fh, fl = ch.s.residual(zh, zl)
    return np.asarray(fh) + np.asarray(fl)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--factor", type=float, default=0.5)
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--mutate", default="", choices=["", "shift", "lo"])
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(a.out, allow=a.allow_unraw)
    t0 = time.time()
    zh, zl, meta = load(a.state)
    zh, zl = np.array(zh, float), np.array(zl, float)
    if "h" not in meta:
        raise SystemExit("STATE is not on a designed chart (its meta has no h)")
    if meta.get("kfreeze") is not None or meta.get("match_node") is not None:
        raise SystemExit("kfreeze and match_node count nodes from the centre: a state with either is not supported")
    M, nodes = int(meta["M"]), [float(x) for x in meta["nodes"]]
    x0 = nodes[0]
    xn = x0 * a.factor
    if not 0 < xn < x0:
        raise SystemExit(f"--factor {a.factor} puts the node outside (0, x0)")
    segs = [[float(x) for x in g] for g in meta["segs"]]
    A, kappa = float(meta.get("A", 1.45e-3)), float(meta.get("kappa", 5.5))
    print(f"{os.path.basename(a.state)}: D {meta['D']} M {M}, {len(nodes)} nodes from x0 {x0:g}; new node {xn:g}, "
          f"mutate {a.mutate or 'none'}", flush=True)

    old = pilot.Chart(zh, zl, meta, a.threads, A, kappa, 0, a.tol_step, a.hmax, segs, None)
    F_old = residual(old, zh, zl)
    v = centre_at(old.s, zh, zl, xn * (1.01 if a.mutate == "shift" else 1.0), M)
    if not np.isfinite(v).all():
        raise SystemExit("the centre series' sum at the new node is not finite")
    c = 2 * M
    zh2 = np.concatenate([zh[:c], v.ravel(), zh[c:]])
    zl2 = np.concatenate([zl[:c], np.zeros(4 * M), zl[c:]])
    if a.mutate == "lo":
        zl2[c + 4 * M:c + 8 * M] = 0.0
    meta2 = dict(meta, nodes=[xn] + nodes, segs=[[xn, x0]] + segs, state=os.path.basename(a.out),
                 node_half=dict(source=os.path.basename(a.state), x0=x0, x_new=xn, factor=a.factor, mutate=a.mutate))
    new = pilot.Chart(zh2, zl2, meta2, a.threads, A, kappa, 0, a.tol_step, a.hmax, meta2["segs"], None)
    t1 = time.time()
    seg0 = [float(x) for x in new.s.plan(zh2, zl2, a.tol_step, a.hmax)[0]]
    if not (np.isfinite(seg0).all() and seg0[0] == xn and seg0[-1] == x0):
        raise SystemExit(f"the kernel's plan of [{xn:g}, {x0:g}] is not usable: {seg0[:3]} ... {seg0[-3:]}")
    print(f"plan of the new segment: {len(seg0) - 1} steps ({time.time() - t1:.0f} s)", flush=True)
    meta2["segs"][0] = seg0
    new.segs[0] = seg0
    new.s.set_segs(new.segs)
    F_new = residual(new, zh2, zl2)

    keep_h, keep_l = np.concatenate([zh2[:c], zh2[c + 4 * M:]]), np.concatenate([zl2[:c], zl2[c + 4 * M:]])
    n1 = bool(np.array_equal(keep_h, zh) and np.array_equal(keep_l, zl))
    b0 = float(np.abs(F_new[:4 * M]).max())
    n2 = b0 <= 1e-12 * float(np.abs(v).max())
    d3 = float(np.abs(F_new[8 * M:] - F_old[4 * M:]).max())
    n3 = d3 <= 1e-30
    at_x0 = np.abs(F_new[4 * M:8 * M]).reshape(4, M)
    rec = dict(state=os.path.basename(a.state), out=os.path.basename(a.out), D=meta["D"], M=M, x0=x0, x_new=xn,
               factor=a.factor, mutate=a.mutate, new_segment_steps=len(seg0) - 1,
               N1=n1, N2=dict(ok=n2, block=b0, node_max=float(np.abs(v).max())), N3=dict(ok=n3, max_diff=d3,
               identical=bool(np.array_equal(F_new[8 * M:], F_old[4 * M:]))),
               F_old=float(np.abs(F_old).max()), F_old_first_block=float(np.abs(F_old[:4 * M]).max()),
               F_new=float(np.abs(F_new).max()), block_to_x0=float(at_x0.max()),
               block_to_x0_fields=[float(f.max()) for f in at_x0], block_to_x0_theta=[int(f.argmax()) for f in at_x0],
               Delta=float(zh2[-1]), seconds=round(time.time() - t0, 1))
    print(f"N1 {'pass' if n1 else 'FAIL'}: the kept unknowns are STATE's bit for bit", flush=True)
    print(f"N2 {'pass' if n2 else 'FAIL'}: new node's block {b0:.3e} against 1e-12 x {rec['N2']['node_max']:.3e}", flush=True)
    print(f"N3 {'pass' if n3 else 'FAIL'}: STATE's other blocks found again to {d3:.3e}"
          f"{' (bit for bit)' if rec['N3']['identical'] else ''}", flush=True)
    print(f"block ending at x0: {rec['block_to_x0']:.3e} (fields p m a c {', '.join(f'{x:.2e}' for x in rec['block_to_x0_fields'])}); "
          f"STATE's first block {rec['F_old_first_block']:.3e}; |F| {rec['F_old']:.3e} -> {rec['F_new']:.3e}", flush=True)
    ok = n1 and n2 and n3
    save(a.out, zh2, zl2, meta2)
    with open(os.path.splitext(a.out)[0] + ".json", "w") as f:
        json.dump(dict(rec, ok=ok), f, indent=1)
    print(f"{'PASS' if ok else 'FAIL'}: {a.out} ({rec['seconds']} s)", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
