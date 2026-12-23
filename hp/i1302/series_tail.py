#!/usr/bin/env python3
"""#1302: how far the two end series of a tilted state are from running out of terms.

    python3 i1302/series_tail.py STATE.npz [STATE.npz ...] [--bar 1e-20] [--mutate reach]

The layout's last stretch, from the last node to the horizon, is one power series in 1 - x with ks terms, and its first one, from
the centre to the first node, one in x with kc. A Newton solve drives |F| to its floor for the truncated series, so |F| says
nothing about the terms left out. This prints, for each state, the largest of a series' last three terms at its end node
(the largest over the four fields and the angles) and the series' largest term. Exit 1 when a last term is above --bar.

The horizon's last term grows with the number of angles: at W150 (D 3.00621875) it is 3.6e-31, 3.0e-18 and 5.3e-11 at M' 256, 320
and 384, since the series carries the grid-scale harmonics across the whole stretch at once. A node nearer the horizon
(last_node.py) lowers it. --mutate reach evaluates the series at 2.5 times the distance and must exit 1 on a state that passes.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path[:0] = [p for p in (HP, os.path.join(HP, "i1153")) if p not in sys.path]
import numpy as np  # noqa: E402

BAR = 1e-20


def terms(s, zh, zl, end, dist, M):
    """(coefficients in the scaled variable, the variable's value at dist, each term's largest size there); end 0 the centre, 1 the horizon"""
    h, l = s.series(zh, zl, end, True)
    c, t = (np.asarray(h) + np.asarray(l)).reshape(-1, 4, M), dist / s.series_scale(end)
    return c, t, np.abs(c).max(axis=(1, 2)) * t ** np.arange(len(c))


def last_terms(path, reach=1.0, threads=1):
    """{end: (largest of the last three terms, largest term, number of terms)} of a stored state"""
    import pilot
    from hpkernel.driver import load
    zh, zl, meta = load(path)
    zh, zl, nodes = np.array(zh), np.array(zl), list(meta["nodes"])
    ch = pilot.Chart(zh, zl, meta, threads, 0.0, 0.0, 0, 1e-30, 0.05, [list(g) for g in meta["segs"]], None, lambda m: None)
    out = {}
    for name, end, dist in (("horizon", 1, 1.0 - nodes[-1]), ("centre", 0, nodes[0])):
        size = terms(ch.s, zh, zl, end, reach * dist, int(meta["M"]))[2]
        out[name] = float(size[-3:].max()), float(size.max()), len(size)
    return out, meta


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("states", nargs="+")
    ap.add_argument("--bar", type=float, default=BAR)
    ap.add_argument("--mutate", default="", choices=["", "reach"])
    a = ap.parse_args()
    bad = 0
    for p in a.states:
        t, meta = last_terms(p, 2.5 if a.mutate else 1.0)
        ok = all(v[0] <= a.bar for v in t.values())
        bad += not ok
        print(f"{os.path.basename(p)} D {meta['D']} M' {meta['M']} last node {meta['nodes'][-1]}: "
              + ", ".join(f"{n} {v[0]:.2e} of {v[1]:.2e} ({v[2]} terms)" for n, v in t.items()) + f"  {'ok' if ok else 'FAIL'}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
