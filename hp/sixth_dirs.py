#!/usr/bin/env python3
"""Which unknowns the weakest right directions V of a sixth_grid.py solve hold (#1326).

    python3 sixth_dirs.py STATE.npz --kf 5 --M 48 [--threads 1] [--mutate=none|drop]

STATE.npz is a solved 48-point state with a Jacobian cache beside it (sixth_grid.py's STATE.npz.<key>.J.npz; without one the
Jacobian is built, minutes at M 48). Prints, for each of the kf + 1 columns of V (scaled unknowns, ladder_reduce.Reduced),
its gain (the reciprocal of its singular value of J diag(1/w): a move t along it changes F by t / gain) and its weight (the sum of squares of its entries) in each group of form S's
unknowns: p1, c0, each node's p, m, c, and m_h. A move of t along V moves the state by V t / w, so a start shifted by t sits
along these groups. Also prints the weight of p1's harmonics 1..kf+1 of the column's p1 part (cosine transform in tau).

Each column's weights must add to 1 (V is orthonormal), or the exit is 1. --mutate=drop leaves m_h out of the sums and must
exit 1.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from form_s import groups_s  # noqa: E402
from ladder_reduce import C, Reduced  # noqa: E402
from ladder_solve import setup  # noqa: E402
from octo_corrector import load_o  # noqa: E402
from sixth_grid import cached_J, ties  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("--kf", type=int, default=5)
    ap.add_argument("--M", type=int, default=48)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--mutate", default="none", choices=["none", "drop"])
    a = ap.parse_args()
    z8, meta = load_o(a.state)
    z = [C(np.asarray(p)) for p in z8[:4]]
    M, K = int(meta["M"]), len(meta["nodes"])
    assert M == a.M, (M, a.M)
    c = setup(meta, meta["D_str"], a.kf, int(meta["ks"]), a.threads, z[0])
    c.tie_tail(ties(z, M, a.kf))
    cached_J(c, a.state)
    r = Reduced(c, z, None, a.kf + 1)
    groups = groups_s(M, K)
    V = r.V.copy()
    if a.mutate == "drop":
        groups = {n: sl for n, sl in groups.items() if n != "mh"}
    print(f"D {meta['D_str']}, M {M}, K {K}, kf {a.kf}; gains of V's columns (weakest first): "
          + " ".join(f"{g:.2e}" for g in r.gv[:a.kf + 1]))
    bad = 0
    for j in range(V.shape[1]):
        w = {n: float(np.sum(V[sl, j] ** 2)) for n, sl in groups.items()}
        w["Delta"] = float(V[-1, j] ** 2)
        big = sorted(w, key=w.get, reverse=True)[:4]
        bad += abs(sum(w.values()) - 1.0) > 1e-9
        p1 = V[groups["p1"], j]
        k = np.arange(M)
        cs = np.array([abs(np.sum(p1 * np.cos(h * np.pi * k / M))) + abs(np.sum(p1 * np.sin(h * np.pi * k / M)))
                       for h in range(1, a.kf + 2)])
        cs = cs / max(cs.sum(), 1e-300)
        print(f"column {j}: gain {r.gv[j]:.2e}; weight " + ", ".join(f"{n} {w[n]:.3f}" for n in big)
              + "; p1 harmonics 1.." + str(a.kf + 1) + " share " + " ".join(f"{x:.2f}" for x in cs))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
