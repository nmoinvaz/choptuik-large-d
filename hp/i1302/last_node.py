#!/usr/bin/env python3
"""#1302: a tilted state of the low-D walk with one more node between its last node and the horizon.

    python3 i1302/last_node.py STATE.npz OUT.npz --x 0.99375 [--F_rel 3] [--threads 4] [--mutate shift] [--allow_unraw]

The last stretch of the layout, from the last node to the horizon, is one power series in 1 - x (Solver.series 1, ks terms), and
at M' 384 it runs out of terms below D 3.0062 (series_tail.py). The new node's unknowns are that series at x (in f64, as
driver.renode's); every other unknown, the chart, the map and the other segments' plans are kept, and the new segment's plan is
the kernel's own at the new state. Solve the result with pilot.py.

Checks, exit 1 when one fails: the kept unknowns are the old state's bit for bit; the plan of the new segment is finite; the
new state's max |F| is at most --F_rel times the old series' last term at the old last node (the old layout's own error: a
state that solves the old equations misses the true ones by about that much) or 1e-10, whichever is larger. --mutate shift takes
the series at 1 - x + 1e-6 instead: the residual must fail.
"""
import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path[:0] = [HERE, HP, os.path.join(HP, "i1153")]
import numpy as np  # noqa: E402

import pilot  # noqa: E402
from hpkernel.driver import load, save  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from series_tail import terms  # noqa: E402


def series_at(s, zh, zl, u, M):
    """the horizon series' four fields at 1 - x = u, in f64, and its terms' sizes there"""
    c, t, size = terms(s, zh, zl, 1, u, M)
    v = np.zeros((4, M))
    for k in range(len(c) - 1, -1, -1):
        v = v * t + c[k]
    return v.ravel(), size


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--x", type=float, default=0.99375)
    ap.add_argument("--F_rel", type=float, default=3.0)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "shift"])
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    require_raw(out, allow=a.allow_unraw)
    if os.path.exists(out):
        raise SystemExit(f"{out} exists")
    zh, zl, meta = load(a.state)
    zh, zl, meta = np.array(zh), np.array(zl), dict(meta)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    if not nodes[-1] < a.x < 1:
        raise SystemExit(f"--x {a.x} is not between the last node {nodes[-1]} and the horizon")
    segs, quiet = [list(g) for g in meta["segs"]], lambda m: None
    old = pilot.Chart(zh, zl, meta, a.threads, 0.0, 0.0, 0, 1e-30, 0.05, segs, None, quiet)
    v, size = series_at(old.s, zh, zl, 1.0 - a.x + (1e-6 if a.mutate else 0.0), M)
    _, last = series_at(old.s, zh, zl, 1.0 - nodes[-1], M)
    print(f"horizon series: largest term {last.max():.2e}, last {last[-1]:.2e} at x {nodes[-1]}; {size.max():.2e}, {size[-1]:.2e} at x {a.x}")
    o = 2 * M + 4 * M * len(nodes)
    nh, nl = np.concatenate([zh[:o], v, zh[o:]]), np.concatenate([zl[:o], np.zeros(4 * M), zl[o:]])
    kept = np.array_equal(np.delete(nh, slice(o, o + 4 * M)), zh) and np.array_equal(np.delete(nl, slice(o, o + 4 * M)), zl)
    meta2 = dict(meta, nodes=nodes + [a.x], segs=segs + [[nodes[-1], a.x]], added_node=a.x, start=os.path.basename(a.state))
    for k in ("prev", "prev2", "state"):
        meta2.pop(k, None)
    t0 = time.time()
    new = pilot.Chart(nh, nl, meta2, a.threads, 0.0, 0.0, 0, 1e-30, 0.05, meta2["segs"], None, quiet)
    plan = new.s.plan(nh, nl, 1e-30, 0.05)
    meta2["segs"] = segs + [[float(x) for x in plan[-1]]]
    fin = len(plan[-1]) >= 2 and bool(np.all(np.isfinite(plan[-1]))) and plan[-1][0] == nodes[-1] and plan[-1][-1] == a.x
    new = pilot.Chart(nh, nl, meta2, a.threads, 0.0, 0.0, 0, 1e-30, 0.05, meta2["segs"], None, quiet)
    F = new.F(nh, nl)
    bar = max(1e-10, a.F_rel * float(last[-3:].max()))
    ok = kept and fin and F <= bar
    print(f"D {meta['D']}: {len(nodes)} -> {len(nodes) + 1} nodes, the new segment {len(plan[-1]) - 1} steps of {sum(len(g) - 1 for g in meta2['segs'])}; "
          f"kept unknowns {'equal' if kept else 'DIFFER'}; max|F| {F:.2e} (bar {bar:.1e}); {time.time() - t0:.0f} s  {'PASS' if ok else 'FAIL'}")
    if ok:
        save(out, nh, nl, meta2)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
