#!/usr/bin/env python3
"""#1153: the spectral tail of a stored state: the largest |harmonic| among the top 10% of each block's harmonics.

    python3 -I tail_diag.py STATE.npz [STATE.npz ...] [--csv OUT.csv] [--frac 0.1]
    python3 -I tail_diag.py --selftest [--mutate=bottom|scale]

Blocks are those of near_null.layout (p1, c0 | node_i: p, m, a, c | m_h, a_h), harmonics those of near_null.harmonics on the half
grid theta_j = pi j / M (odd for p1, p, m, m_h, even for c0, a, c, a_h). The tail of a block is the largest coefficient among the
last ceil(frac n) of its n harmonics. A field's tail is the largest over its nodes, with the harmonic of that maximum and the
block's own largest coefficient (bulk) beside it.

--selftest plants blocks with a known amplitude at a known top harmonic, and a larger one below the window, and checks that the
tail is the former to 1e-6 relative; --mutate=bottom takes the lowest window and --mutate=scale doubles every coefficient: each
makes it fail (exit 1).
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from near_null import harmonics, layout  # noqa: E402


def block_tail(f, parity, frac, mutate=""):
    """(tail, harmonic of the tail, bulk) of one block's values f on the half grid"""
    h = harmonics(f, parity)
    ks = sorted(h)
    n = max(1, math.ceil(frac * len(ks)))
    win = ks[:n] if mutate == "bottom" else ks[-n:]
    kt = max(win, key=lambda k: h[k])
    s = 2.0 if mutate == "scale" else 1.0
    return s * h[kt], kt, s * max(h.values())


def state_tail(zh, M, K, frac, mutate=""):
    """rows (field, tail, harmonic, bulk, node of the maximum) over the fields p1, c0, p, m, a, c, m_h, a_h"""
    best = {}
    for name, start, parity in layout(M, K):
        t, k, bulk = block_tail(np.asarray(zh[start:start + M], dtype=float), parity, frac, mutate)
        field = name.split(".")[-1]
        if field not in best or t > best[field][0]:
            best[field] = (t, k, bulk, name)
    return [(f, *v) for f, v in best.items()]


def selftest(mutate):
    M, K, frac = 64, 3, 0.1
    th = np.pi * np.arange(M) / M
    ok = True
    for name, start, parity in layout(M, K):
        ks = list(range(parity, M, 2))
        n = math.ceil(frac * len(ks))
        ktop = ks[-2]                     # inside the window
        klow = ks[3]                      # outside, larger
        f = 7e-9 * np.cos(ktop * th) + 1e-5 * np.cos(klow * th)
        t, k, bulk = block_tail(f, parity, frac, mutate)
        good = k == ktop and abs(t - 7e-9) < 1e-6 * 7e-9 and abs(bulk - 1e-5) < 1e-6 * 1e-5
        if not good:
            ok = False
            print(f"FAIL {name}: tail {t:.3e} at k {k} (planted 7e-9 at {ktop}), bulk {bulk:.3e}, window {n} modes")
    print("selftest", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


def main():
    args = sys.argv[1:]
    mutate = next((a.split("=")[1] for a in args if a.startswith("--mutate=")), "")
    if "--selftest" in args:
        return selftest(mutate)
    frac = float(args[args.index("--frac") + 1]) if "--frac" in args else 0.1
    out = args[args.index("--csv") + 1] if "--csv" in args else None
    skip = {args[i + 1] for i, a in enumerate(args) if a in ("--csv", "--frac")}
    paths = [a for a in args if not a.startswith("--") and a not in skip]
    rows = []
    for p in paths:
        z = np.load(p, allow_pickle=True)
        zh = z["zh"]
        M = int(__import__("json").loads(str(z["meta"]))["M"])
        K = (len(zh) - 1) // (4 * M) - 1
        for f, t, k, bulk, node in state_tail(zh, M, K, frac, mutate):
            rows.append((os.path.basename(p), f, f"{t:.4e}", k, f"{bulk:.4e}", node))
            print(f"{os.path.basename(p)}: {f:4s} tail {t:.4e} at k {k:3d} ({node}), bulk {bulk:.4e}")
    if out:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["state", "field", "tail", "k", "bulk", "block"])
            w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
