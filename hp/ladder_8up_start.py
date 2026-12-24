#!/usr/bin/env python3
"""ladder_start.py index on copies of the states cut to the nodes they all share (#1326).

    python3 ladder_8up_start.py GUESS.npz RATIOS.json --states=1:S1.npz,2:S2.npz,... --n=7 [--ref=STATE.npz]
            [--mutate=nocut|order]

index takes node i at M + 3Mi, but the state is p1, c0 (M values each) and then the nodes, so node i starts at 2M + 3Mi.
The pieces join up again when every state has the same nodes. With a node at x = 0.15 in some states only, their c at
x = 0.15 lands in c0 and is mixed with the other states' c0. So the extra nodes are cut first. The start then needs
form_s.py regrid for its own node at 0.15. index also keeps the last state's path segments, which the cut removes too.
Check: the start's c0 is the same polynomial in 1/(n + 1) through the states' own c0, to 1e-9, else exit 2.
--mutate=nocut passes the states to index as they are: with mixed nodes the check must fail. --mutate=order is index's own.
Exit 1 if index reports a solution that does not fit the others.
"""
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from form_s import scale_s  # noqa: E402
from ladder_start import index, weights  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


def near(x, nodes):
    return any(abs(x - y) < 1e-12 for y in nodes)


def cut(z, m, nodes):
    """the state and meta on the nodes alone: whole node blocks and their segments go"""
    M, own = int(m["M"]), list(m["nodes"])
    keep = [i for i, x in enumerate(own) if near(x, nodes)]
    if keep != list(range(len(own) - len(keep), len(own))):
        raise SystemExit(f"STOP: nodes {own} differ from {nodes} at more than the leading ones")
    drop = len(own) - len(keep)
    z = [np.ascontiguousarray(np.concatenate([np.asarray(q)[:2 * M], np.asarray(q)[2 * M + 3 * M * drop:]])) for q in z]
    return z, dict(m, nodes=nodes, segs=m["segs"][drop:])


def center(z, m):
    """c0 in the scaled unknowns"""
    M = int(m["M"])
    return scale_s(sum(np.asarray(q) for q in z[::-1]), float(m["D"]), M, len(m["nodes"]))[M:2 * M]


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    mutate = opt.get("mutate")
    states = [s.split(":", 1) for s in opt["states"].split(",")]
    got = {k: load_o(p) for k, p in states}
    lists = [m["nodes"] for _, m in got.values()]
    nodes = [x for x in lists[0] if all(near(x, other) for other in lists)]
    bad = 0
    with tempfile.TemporaryDirectory() as tmp:
        if mutate != "nocut":
            for i, (k, _) in enumerate(states):
                path = os.path.join(tmp, f"{k}.npz")
                save_o(path, *cut(*got[k], nodes))
                states[i] = [k, path]
        inner = dict(opt, states=",".join(f"{k}:{p}" for k, p in states))
        if mutate == "nocut":
            inner.pop("mutate")
        try:
            index(pos[0], pos[1], inner)
        except SystemExit as e:
            if "does not fit" not in str(e):
                raise
            print(e)
            bad = 1
    ns = sorted(int(k) for k in got)
    w = weights([1 / (k + 1) for k in ns], 1 / (int(opt["n"]) + 1))
    off = float(np.abs(center(*load_o(pos[0])) - sum(a * center(*got[str(k)]) for a, k in zip(w, ns))).max())
    ok = off <= 1e-9
    print(f"  the start's c0 against the states' own: off by {off:.1e}: {'ok' if ok else 'FAIL'}")
    return bad if ok else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
