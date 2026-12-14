#!/usr/bin/env python3
"""#1153: a converged state of the re-noded chart given one more node, at either end of its nodes. --side centre (the
default) puts it below the first node, at x0 * --factor (default 1/2), so that the centre series is summed nearer the
centre: below D 3.020 its terms at x0 fall too slowly for kc 100 (the ratio of successive terms is 0.86 at D 3.0155), and
the series' tail is part of the stored solution. --side horizon puts it beyond the last node, at u = u0 * --factor with
u = 1 - x, so that the horizon series is summed nearer the light cone: its radius in u shrinks about as sqrt(D - 3) and
reaches the last node's u0 = 0.025 near D 3.011, where its terms at u0 fall by only 0.98 per order.

    python3 node_half.py STATE.npz OUT.npz [--side centre|horizon] [--factor 0.5] [--threads 10] [--tol_step 1e-30]
                         [--hmax 0.05] [--mutate shift|lo] [--allow_unraw]

STATE.npz is a converged state of pilot.py or march_rn.py on a designed chart (its meta holds nodes, segs, valley, h and hp).
The new node's state is the series of its side (kc or ks terms, scaled coefficients) summed at the new node, its hi words
only; every other unknown is STATE's. The new segment, between the new node and the end node it joins (x0: the first node,
or the last), takes the kernel's own plan at the new state (--tol_step, --hmax); the other segments keep their stored
plans. OUT is then solved by pilot.py without --D.

Checks (bars written before the first run; exit 1 when one fails):
  N1  the centre block, each old node's block, the horizon block and Delta are STATE's, bit for bit
  N2  the residual block of the series at the new node minus the node is at most 1e-12 of the node's largest value
  N3  every residual block of STATE but the series' block at x0 (the series at x0 minus the node at x0) is found again at
      its new place, to 1e-30 absolute
Controls: --mutate shift sums the series at 1.01 times the new node's x (centre) or u (horizon), so N2 must fail; --mutate
lo zeroes the lo words of the node at x0 (N1 and N3 must fail).

Logged, not checked: the residual block between the new node and x0 (the Taylor steps from the inner of the two to the
outer, minus the outer node), which measures how far the stored node at x0 is from the series' sum at the new node, and
STATE's own series block at x0.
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


def series_at(s, zh, zl, which, y, M):
    """the centre (which 0, at x = y) or horizon (which 1, at u = 1 - x = y) series of z summed there, shape (4, M), in its
    scaled variable y / sigma (the unscaled coefficients overflow f64 at kc 100 when sigma is small: 1.2e-4 at D 3.0155)"""
    h, l = s.series(np.ascontiguousarray(zh), np.ascontiguousarray(zl), which, True)
    c = (np.asarray(h) + np.asarray(l)).reshape(-1, 4, M)
    t = y / s.series_scale(which)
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
    ap.add_argument("--side", default="centre", choices=["centre", "horizon"])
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
    K, B = len(nodes), 4 * M
    centre = a.side == "centre"
    if centre:
        x0 = nodes[0]
        xn = x0 * a.factor
        y = xn
        if not 0 < xn < x0:
            raise SystemExit(f"--factor {a.factor} puts the node outside (0, x0)")
    else:
        x0 = nodes[-1]
        xn = 1.0 - (1.0 - x0) * a.factor
        y = 1.0 - xn
        if not x0 < xn < 1:
            raise SystemExit(f"--factor {a.factor} puts the node outside (x_last, 1)")
    segs = [[float(x) for x in g] for g in meta["segs"]]
    A, kappa = float(meta.get("A", 1.45e-3)), float(meta.get("kappa", 5.5))
    print(f"{os.path.basename(a.state)}: D {meta['D']} M {M}, {K} nodes, {a.side} end x0 {x0:g}; new node {xn:.10g}, "
          f"mutate {a.mutate or 'none'}", flush=True)

    old = pilot.Chart(zh, zl, meta, a.threads, A, kappa, 0, a.tol_step, a.hmax, segs, None)
    F_old = residual(old, zh, zl)
    if len(F_old) != 4 * M * (K + 1) + 1:
        raise SystemExit(f"the residual has {len(F_old)} rows, not K + 1 blocks of 4 M and the Delta row")
    v = series_at(old.s, zh, zl, 0 if centre else 1, y * (1.01 if a.mutate == "shift" else 1.0), M)
    if not np.isfinite(v).all():
        raise SystemExit("the series' sum at the new node is not finite")
    # c: where the new node's 4 M unknowns go; x0's own unknowns are the block after it (centre) or before it (horizon)
    c = 2 * M if centre else 2 * M + B * K
    zh2 = np.concatenate([zh[:c], v.ravel(), zh[c:]])
    zl2 = np.concatenate([zl[:c], np.zeros(B), zl[c:]])
    if a.mutate == "lo":
        if centre:
            zl2[c + B:c + 2 * B] = 0.0
        else:
            zl2[c - B:c] = 0.0
    if centre:
        nodes2, segs2, j = [xn] + nodes, [[xn, x0]] + segs, 0
    else:
        nodes2, segs2, j = nodes + [xn], segs + [[x0, xn]], len(segs)
    meta2 = dict(meta, nodes=nodes2, segs=segs2, state=os.path.basename(a.out),
                 node_half=dict(source=os.path.basename(a.state), side=a.side, x0=x0, x_new=xn, factor=a.factor,
                                mutate=a.mutate))
    new = pilot.Chart(zh2, zl2, meta2, a.threads, A, kappa, 0, a.tol_step, a.hmax, meta2["segs"], None)
    t1 = time.time()
    lo_x, hi_x = (xn, x0) if centre else (x0, xn)
    segj = [float(x) for x in new.s.plan(zh2, zl2, a.tol_step, a.hmax)[j]]
    if not (np.isfinite(segj).all() and segj[0] == lo_x and segj[-1] == hi_x):
        raise SystemExit(f"the kernel's plan of [{lo_x:g}, {hi_x:g}] is not usable: {segj[:3]} ... {segj[-3:]}")
    print(f"plan of the new segment: {len(segj) - 1} steps ({time.time() - t1:.0f} s)", flush=True)
    meta2["segs"][j] = segj
    new.segs[j] = segj
    new.s.set_segs(new.segs)
    F_new = residual(new, zh2, zl2)

    # residual blocks: K + 1 of 4 M each (block b ends at node b, block K is the horizon series at u0 minus the last
    # node), then the Delta row
    keep_h, keep_l = np.concatenate([zh2[:c], zh2[c + B:]]), np.concatenate([zl2[:c], zl2[c + B:]])
    n1 = bool(np.array_equal(keep_h, zh) and np.array_equal(keep_l, zl))
    if centre:
        F_ser, F_between = F_new[:B], F_new[B:2 * B]
        F_kept_new, F_kept_old = F_new[2 * B:], F_old[B:]
        F_old_ser = F_old[:B]
    else:
        F_ser, F_between = F_new[B * (K + 1):B * (K + 2)], F_new[B * K:B * (K + 1)]
        F_kept_new = np.concatenate([F_new[:B * K], F_new[B * (K + 2):]])
        F_kept_old = np.concatenate([F_old[:B * K], F_old[B * (K + 1):]])
        F_old_ser = F_old[B * K:B * (K + 1)]
    b0 = float(np.abs(F_ser).max())
    n2 = b0 <= 1e-12 * float(np.abs(v).max())
    d3 = float(np.abs(F_kept_new - F_kept_old).max())
    n3 = d3 <= 1e-30
    btw = np.abs(F_between).reshape(4, M)
    rec = dict(state=os.path.basename(a.state), out=os.path.basename(a.out), D=meta["D"], M=M, side=a.side, x0=x0,
               x_new=xn, factor=a.factor, mutate=a.mutate, new_segment_steps=len(segj) - 1,
               N1=n1, N2=dict(ok=n2, block=b0, node_max=float(np.abs(v).max())), N3=dict(ok=n3, max_diff=d3,
               identical=bool(np.array_equal(F_kept_new, F_kept_old))),
               F_old=float(np.abs(F_old).max()), F_old_series_block=float(np.abs(F_old_ser).max()),
               F_new=float(np.abs(F_new).max()), block_between=float(btw.max()),
               block_between_fields=[float(f.max()) for f in btw], block_between_theta=[int(f.argmax()) for f in btw],
               Delta=float(zh2[-1]), seconds=round(time.time() - t0, 1))
    print(f"N1 {'pass' if n1 else 'FAIL'}: the kept unknowns are STATE's bit for bit", flush=True)
    print(f"N2 {'pass' if n2 else 'FAIL'}: new node's block {b0:.3e} against 1e-12 x {rec['N2']['node_max']:.3e}", flush=True)
    print(f"N3 {'pass' if n3 else 'FAIL'}: STATE's other blocks found again to {d3:.3e}"
          f"{' (bit for bit)' if rec['N3']['identical'] else ''}", flush=True)
    print(f"block between the new node and x0: {rec['block_between']:.3e} (fields p m a c "
          f"{', '.join(f'{x:.2e}' for x in rec['block_between_fields'])}); STATE's series block at x0 "
          f"{rec['F_old_series_block']:.3e}; |F| {rec['F_old']:.3e} -> {rec['F_new']:.3e}", flush=True)
    ok = n1 and n2 and n3
    save(a.out, zh2, zl2, meta2)
    with open(os.path.splitext(a.out)[0] + ".json", "w") as f:
        json.dump(dict(rec, ok=ok), f, indent=1)
    print(f"{'PASS' if ok else 'FAIL'}: {a.out} ({rec['seconds']} s)", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
