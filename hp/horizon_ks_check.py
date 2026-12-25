#!/usr/bin/env python3
"""Form S: have the horizon series at a state's last node, and the center series at its first, converged? Run before a solve.

    python3 horizon_ks_check.py STATE.npz [--ks 500,650] [--points M] [--node X] [--D D] [--bound 1e-24] [--kc 330]
                               [--kc2 N] [--threads 1]

The horizon rows of the residual (the last node's fields less the series from the horizon) are evaluated at the two
series lengths. It exits 1 if any row moves by more than --bound. The node's fields drop out of the difference, so
--node may move the last node of a stored state without setting them. --points resamples the state first, and --D
takes the series at another D than the state's, as before a solve there.

--kc2 also evaluates the center rows (the first node's fields less the series from the center) at --kc and --kc2 terms, on
--first-node's x if given, with the same bound. The center series converges only below a radius that shrinks with D
(form_s.py regrid). The failing control is a first node far out (--first-node 0.25, before the second node).

On 64 points with the last node at 0.7, 500 terms are not enough: the fourth's D 30 rows move by 4e-16, and a full
Newton solve stalls at |F| 2.5e-18. At 0.8 they do not move. That first case (--points 64 on a 48-point state with
nodes to 0.7) is the failing control.
"""
import argparse
import json
import os
import sys

for name in ("HP_EXACT_RECIP", "HP_EXACT_DMAT", "HP_HORIZON_RELAXED"):
    os.environ.setdefault(name, "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "solver", "proof")]

import mpmath as mp
import numpy as np
from multidouble import qd_axpy

from form_s import resample_s
from ladder_solve import C, setup
from octo_corrector import load_o


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("state")
    p.add_argument("--ks", default="500,650")
    p.add_argument("--points", type=int, default=0)
    p.add_argument("--node", type=float, default=0.0)
    p.add_argument("--D", default="")
    p.add_argument("--bound", type=float, default=1e-24)
    p.add_argument("--kc", type=int, default=330)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--kc2", type=int, default=0)
    p.add_argument("--first-node", type=float, default=0.0)
    a = p.parse_args()
    mp.mp.dps = 60
    z8, meta = load_o(a.state)
    M, K = int(meta["M"]), len(meta["nodes"])
    if a.points and a.points != M:
        z8, M = resample_s(z8, M, a.points, K), a.points
    nodes = list(meta["nodes"])
    if a.node:
        nodes[-1] = a.node
    if a.first_node:
        nodes[0] = a.first_node
    meta = {k: v for k, v in meta.items() if k != "segs"}
    meta.update(M=M, nodes=nodes, kc=a.kc)
    z = [C(np.array(q)) for q in z8[:4]]
    D = a.D or meta["D_str"]
    ks = [int(v) for v in a.ks.split(",")]
    if len(ks) != 2 or ks[0] >= ks[1]:
        p.error("--ks takes two lengths, the shorter first")
    def moved_by(first, settings):
        """the largest change of the 3M rows from `first` between two solvers, per field"""
        rows = [[np.asarray(x)[first:first + 3 * M] for x in setup(dict(meta, kc=kc), D, 13, n, a.threads, z[0]).F(z)]
                for kc, n in settings]
        return np.abs(np.asarray(qd_axpy(-1.0, *[C(x) for x in rows[0]], *[C(x) for x in rows[1]])[0])).reshape(3, M).max(axis=1)

    by_field = moved_by(3 * M * K, [(a.kc, n) for n in ks])
    out = dict(D=D, M=M, node=nodes[-1], ks=ks, moved=float(f"{by_field.max():.3e}"),
               moved_pmc=[float(f"{v:.3e}") for v in by_field], bound=a.bound)
    ok = bool(by_field.max() <= a.bound)
    center = 0.0
    if a.kc2:
        center = moved_by(0, [(a.kc, ks[0]), (a.kc2, ks[0])]).max()
        out.update(first_node=nodes[0], kc=[a.kc, a.kc2], moved_center=float(f"{center:.3e}"))
        ok = ok and bool(center <= a.bound)
    print(json.dumps(dict(out, ok=ok)))
    if by_field.max() > a.bound:
        print(f"FAIL: from {ks[0]} to {ks[1]} terms the horizon rows move by {by_field.max():.1e}, over {a.bound:.0e}. "
              "Take more terms or a last node nearer 1.", file=sys.stderr)
    if center > a.bound:
        print(f"FAIL: from {a.kc} to {a.kc2} terms the center rows move by {center:.1e}, over {a.bound:.0e}. "
              "Take more terms or a first node nearer 0.", file=sys.stderr)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
