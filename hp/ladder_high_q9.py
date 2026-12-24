#!/usr/bin/env python3
"""Quotient tables for a walk whose quotient 9 is the solution's own (#1326). Quotient 9, (r9/r7)/(r7/r5) of a state's
harmonics, is read from the stored states with harmonic 9 free and interpolated in t = 1/(D - 2) through the three of them
nearest each D; the other quotients stay those of TABLE. A D outside the nodes is marked extrapolated. The check predicts
each inner node from the three nearest other nodes and fails when one is off by more than --bar.

    python3 ladder_high_q9.py OUTDIR --nodes=S1.npz,... --D=140,519,... --quot=TABLE_{D}.json [--bar=3e-4] [--mutate=node]

writes OUTDIR/quot_D<D>.json. --mutate=node moves the second node's quotient 9 by 0.01 and must fail.
"""
import json
import sys

import numpy as np

from ladder_high_walk import quotients


def t(d):
    return 1.0 / (d - 2.0)


def lagrange(nodes, use, x):
    return sum(complex(np.prod([(x - t(b)) / (t(a) - t(b)) for b in use if b != a])) * nodes[a] for a in use)


def nearest(ds, d):
    return sorted(sorted(ds, key=lambda b: abs(t(b) - t(d)))[:3])


def main(argv):
    o = dict((a[2:].split("=", 1) + [""])[:2] for a in argv if a.startswith("--"))
    out = next(a for a in argv if not a.startswith("--"))
    nodes = {}
    for path in o["nodes"].split(","):
        d, q = quotients(path)
        nodes[d] = q[9]
    ds = sorted(nodes)
    if o.get("mutate") == "node":
        nodes[ds[1]] += 0.01
    for d in ds:
        print(f"node D {d:g}: quotient 9 {nodes[d]:.7f}")
    worst = 0.0
    for d in ds[1:-1]:
        use = nearest([b for b in ds if b != d], d)
        miss = abs(lagrange(nodes, use, t(d)) - nodes[d])
        worst = max(worst, miss)
        print(f"left out D {d:g}: off by {miss:.2e} from D " + " ".join(f"{b:g}" for b in use))
    for D in o["D"].split(","):
        d = float(D)
        use = [d] if d in nodes else nearest(ds, d)
        q = nodes[d] if d in nodes else lagrange(nodes, use, t(d))
        beyond = not ds[0] <= d <= ds[-1]
        with open(o["quot"].replace("{D}", D)) as f:
            table = json.load(f)
        old = complex(*table["quotients"]["9"])
        table["quotients"]["9"] = [q.real, q.imag]
        table["q9_from_D"], table["q9_extrapolated"] = use, beyond
        with open(f"{out}/quot_D{D}.json", "w") as f:
            json.dump(table, f, indent=1)
        print(f"D {D}: quotient 9 {q:.7f}, change {q - old:.2e} from D " + " ".join(f"{b:g}" for b in use)
              + (" (extrapolated)" if beyond else ""))
    ok = worst <= float(o.get("bar", "3e-4"))
    print(f"{'PASS' if ok else 'FAIL'}: the worst left-out node is off by {worst:.2e}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
