#!/usr/bin/env python3
"""A form-S start at a new D for a solution that is solved at one or more other D (the walk of the second echoing solution).

    python3 second_walk.py IN.json GUESS.npz --D=1000 --states=S1.npz[,S2.npz,...] [--deg=3] [--plain=1] [--mutate=seed|scale]

IN.json is second_seed.py's `inputs`, the solution's D = infinity data. The start is second_seed.py's field at D, which
carries the 1/n terms, plus what the solved states differ from that field at their own D, in form_s.scale_s's variables:
with one state the difference is taken as proportional to t = 1/n, with more it is the polynomial in t through the last
deg + 1 of them. `form_s.py jump --states_s GUESS --deg 0 --held 1 --delta fit` solves from it.
--mutate=seed leaves the field's change with D out, and the start must then be worse.

--plain=1 needs no field: the start is the polynomial in 1/n through the last deg + 1 states themselves, all eight parts,
in the same variables at 100 digits. The field is formed in double precision, its rounding is multiplied by the
polynomial's weights, and form S turns the 5e-11 that leaves in the horizon part into a residual of 7e-8 at D 220 (deg 5).
The plain start's residual there is 5e-12. --mutate=scale leaves the variables' powers of n out, and the start must then
be worse.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import nnlo_seed as NS  # noqa: E402
from form_s import scale_s, unscale_s  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


def seed(js, D_str, M, nodes, sign):
    """second_seed.py's field at D, one float64 vector"""
    F = np.array([complex(*v) for v in js["F"]])
    a = np.array([[complex(*v) / 2 for v in js["K1"]]])
    Dl = mp.mpf(js["Delta0"]) + mp.mpf(js["Delta1"]) / (mp.mpf(D_str) - 2)
    zh, zl = NS.fields_to_s(NS.nnlo_fields(D_str, M, nodes, F, a, {1: 1}, Dl), nodes, Dl, sign)[:2]
    return np.asarray(zh) + np.asarray(zl)


def plain(sts, D_str, M, K, scale=True):
    """the states' own polynomial in 1/n at D, as eight float64 parts"""
    from form_s import groups_s
    with mp.workdps(100):
        ns = [mp.mpf(m["D_str"]) - 2 for _, m in sts]
        n = mp.mpf(D_str) - 2
        w = [mp.fprod((1 / n - 1 / b) / (1 / a - 1 / b) for b in ns if b != a) for a in ns]
        root = np.zeros(len(sts[0][0][0]), dtype=bool)
        for nm, sl in groups_s(M, K).items():
            root[sl] = nm in ("p1", "mh") or nm[-1] in "pm"
        parts = [np.empty(len(root)) for _ in range(8)]
        for i, r in enumerate(root):
            zs = [mp.fsum(mp.mpf(float(p[i])) for p in z) for z, _ in sts]
            if i == len(root) - 1 or not scale:                                          # Delta has no scale
                v = mp.fdot(w, zs)
            elif r:
                v = mp.fdot(w, [z * mp.sqrt(a) for z, a in zip(zs, ns)]) / mp.sqrt(n)
            else:
                v = 1 + mp.fdot(w, [(z - 1) * a for z, a in zip(zs, ns)]) / n
            for q in range(8):
                parts[q][i] = float(v)
                v -= mp.mpf(parts[q][i])
    return parts


def main(inp, out, o):
    js = json.load(open(inp))
    sts = [load_o(p) for p in o["states"].split(",")]
    sts.sort(key=lambda s: -float(s[1]["D"]))
    meta = sts[-1][1]
    M, nodes, K = int(meta["M"]), list(meta["nodes"]), len(meta["nodes"])
    if any(list(m["nodes"]) != nodes or int(m["M"]) != M for _, m in sts):
        raise SystemExit("the states have different layouts")
    sts = sts[-(int(o.get("deg", 3)) + 1):]
    D_str = o["D"]
    sign = NS.state_sign(np.asarray(sts[-1][0][0]), M)
    if o.get("plain") == "1":
        parts = plain(sts, D_str, M, K, scale=o.get("mutate") != "scale")
        m = {k: meta[k] for k in ("M", "nodes", "kt", "kc", "form", "hmob", "plan_tol", "ks", "segs") if k in meta}
        m.update(D=float(D_str), D_str=D_str, kfreeze=3, parts=8, source=f"second_walk.py {js['which']} plain",
                 states=[s[1]["D_str"] for s in sts])
        save_o(out, parts, m)
        print(f"{js['which']} at D {D_str} from D {', '.join(s[1]['D_str'][:8] for s in sts)}, plain: "
              f"Delta {parts[0][-1]:.12f}; saved {out}")
        return
    fixed = o.get("mutate") == "seed"

    def y_seed(D):
        at = meta["D_str"] if fixed else D
        return scale_s(seed(js, at, M, nodes, sign), at, M, K)
    ts = np.array([1 / (float(m["D"]) - 2) for _, m in sts])
    R = np.array([scale_s(sum(np.asarray(p) for p in z[:2]), m["D"], M, K) - y_seed(m["D_str"]) for z, m in sts])
    t = 1 / (float(D_str) - 2)
    if len(sts) == 1:
        r = R[0] * t / ts[0]
    else:
        L = [np.prod([(t - tj) / (ti - tj) for tj in ts if tj != ti]) for ti in ts]      # Lagrange weights
        r = np.array(L) @ R
    y = y_seed(D_str) + r
    z = np.ascontiguousarray(unscale_s(y, float(D_str), M, K))
    m = {k: meta[k] for k in ("M", "nodes", "kt", "kc", "form", "hmob", "plan_tol", "ks", "segs") if k in meta}
    m.update(D=float(D_str), D_str=D_str, kfreeze=3, parts=8, source=f"second_walk.py {js['which']}",
             states=[s[1]["D_str"] for s in sts])
    save_o(out, [z] + [np.zeros_like(z) for _ in range(7)], m)
    print(f"{js['which']} at D {D_str} from D {', '.join(s[1]['D_str'][:8] for s in sts)}: Delta {z[-1]:.12f} "
          f"(the field's own {y_seed(D_str)[-1]:.12f}); saved {out}")


if __name__ == "__main__":
    main(*[a for a in sys.argv[1:] if not a.startswith("--")], dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--")))
