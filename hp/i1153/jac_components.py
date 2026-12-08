#!/usr/bin/env python3
"""#1153: where a vector of the unknowns lives: its largest (block, harmonic) components.

    python3 -I jac_components.py --selftest [--mutate=field|harmonic|parity]

components(x, M, K) splits x over the layout of z (hp/near_null.py's layout: p1, c0 | node_i: p, m, a, c | m_h, a_h | Delta) and
projects each block on its harmonics over the half grid theta_j = pi j / M (near_null.harmonics: odd harmonics for p1, p, m, m_h,
even for c0, a, c, a_h). The weight w = |coefficient| sqrt(M / 2) of a unit vector is the square root of its share of the
norm, so w = 1 for a unit vector that is one harmonic of one block. This harmonic k is the grid's cos(k theta), sin(k theta),
which is twice the rfft index of a block's M values (the residual blocks of jac_diag.blocks use that index).

--selftest plants unit vectors with a known (block, harmonic), through an index formula that does not use near_null.layout, and
checks that components returns it first with w = 1 to 3%, and a two-block vector with the weights it was given. --mutate=field
swaps the a and c blocks of a node, harmonic halves every harmonic, parity swaps the parity classes: each makes the selftest
fail (exit 1).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import near_null  # noqa: E402  (layout and harmonics of z, shared with the octo-double chain's near-null tool)


def components(x, M, K, top=5, mutate=""):
    """the `top` largest (block name, harmonic, weight) of x / |x|, by weight"""
    x = np.asarray(x, dtype=float)
    x = x / np.linalg.norm(x)
    lay = near_null.layout(M, K)
    if mutate == "field":  # a bug: a node's a and c blocks read swapped
        names = {n: n for n, _, _ in lay}
        for n in list(names):
            if n.endswith(".a"):
                names[n], names[n[:-1] + "c"] = n[:-1] + "c", n
        lay = [(names[n], s, p) for n, s, p in lay]
    out = []
    for name, start, parity in lay:
        f = x[start:start + M]
        par = 1 - parity if mutate == "parity" else parity
        for k, c in near_null.harmonics(f, par).items():
            out.append((name, k // 2 if mutate == "harmonic" else k, float(c * np.sqrt(M / 2))))
    out.sort(key=lambda r: -r[2])
    return out[:top]


def plant(M, K, node, field, k, phase=0.3):
    """a unit vector that is cos(k theta + phase) in one block of node `node` (field in p m a c), built from the layout's formula:
    p1, c0 | node i: p m a c | m_h a_h | Delta"""
    n = 2 * M + 4 * M * K + 2 * M + 1
    x = np.zeros(n)
    j = ("p", "m", "a", "c").index(field)
    s = 2 * M + 4 * M * node + j * M
    x[s:s + M] = np.cos(k * np.pi * np.arange(M) / M + phase)
    return x / np.linalg.norm(x)


def selftest(mutate=""):
    M, K = 64, 5
    ok = True
    for node, field, k in ((3, "a", 6), (0, "p", 9), (4, "c", 20), (2, "m", 31)):
        top = components(plant(M, K, node, field, k), M, K, mutate=mutate)
        name, kk, w = top[0]
        good = name == f"node{node}.{field}" and kk == k and abs(w - 1) < 0.03
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} planted node{node}.{field} k {k}: first {name} k {kk} w {w:.3f}")
    # two blocks at weights 0.8 and 0.6 (a unit vector): the order and the weights
    x = 0.8 * plant(M, K, 1, "a", 10) + 0.6 * plant(M, K, 3, "p", 5)
    top = components(x, M, K, mutate=mutate)
    good = (top[0][0], top[0][1]) == ("node1.a", 10) and (top[1][0], top[1][1]) == ("node3.p", 5) \
        and abs(top[0][2] - 0.8) < 0.03 and abs(top[1][2] - 0.6) < 0.03
    ok &= good
    print(f"{'ok  ' if good else 'FAIL'} two blocks 0.8 and 0.6: {[(n, k, round(w, 3)) for n, k, w in top[:2]]}")
    print("jac_components selftest", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    if "--selftest" not in sys.argv:
        sys.exit(__doc__)
    mut = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    sys.exit(selftest(mut))
