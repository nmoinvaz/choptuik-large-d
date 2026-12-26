#!/usr/bin/env python3
"""nk_box_second_d200_groups.py: the near columns of nk_box_second_wide.py in groups, against nk_box_second.py's near()
on the same small block (review of #361, D 200 to 240.1).

It imports both programs (it tests them) and runs, on one Interval object, the setup of the program once (defects,
bounds), the wide program's nodes, interpolation of the first group and inverse once, then

  1. nk_box_second.py's own nodes, interpolate and near() with that inverse,
  2. nk_box_second_wide.py's near() with --group = 1, 5 and 0 (all at once).

For every column it compares the five parts of the bound (block, rounding, interp, node, tail) and Z, to a relative
tolerance --tol.  The columns are formed by BLAS in a different shape in each case, so the values agree to rounding,
not bit for bit; the differences are reported.  Exit 0 only when every column agrees.  --mutate=skip leaves the last
group of harmonics out of the wide program's near().

    nk_box_second_d200_groups.py --centre=FILE [--k=0 --cut=3 --J=12 --M=9 --nu1=21 --L=151 --Jw=40 --tol=1e-6]
Run from solver/inner_conv.  Needs the centre file of the raw folder I361-361d200 (centre_hi.json.gz)."""
import argparse
import sys
import time
from fractions import Fraction

import numpy as np

import nk_box_second as nk
import nk_box_second_wide as wd

def trim_centre(src, dst, jc, mc):
    """a copy of the centre file cut at power jc and odd harmonic mc: a test input, not a solution of the equations"""
    import gzip
    import json
    d = json.loads(gzip.open(src, "rt").read())
    for name in ("Y", "c", "E", "Z"):
        keep = mc + (1 if name in "YZ" else 2)
        for part in (0, 1):
            for k, deg in enumerate(d[name][part]):
                w = len(deg[0]); lo = (w - keep) // 2
                d[name][part][k] = [row[lo:lo + keep] for row in deg[:jc + 1]]
    d["JC"], d["MC"] = jc, mc
    with gzip.open(dst, "wt") as f: json.dump(d, f)


PARTS = ("block", "rounding", "interp", "node", "tail")


def snapshot(s):
    out = {k: np.broadcast_to(np.asarray(v, float), s.zcol.shape).copy() for k, v in s.near_parts.items()}
    out["Z"] = np.asarray(s.zcol, float).copy()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--centre", required=True)
    ap.add_argument("--trim", help="JC:MC, with --trim_out: run on a copy of the centre cut at that power and harmonic")
    ap.add_argument("--trim_out")
    ap.add_argument("--k", type=int, default=0)
    ap.add_argument("--cut", type=int, default=3)
    ap.add_argument("--J", type=int, default=12)
    ap.add_argument("--M", type=int, default=9)
    ap.add_argument("--nu1", type=int, default=21)
    ap.add_argument("--L", type=int, default=151)
    ap.add_argument("--Jw", type=int, default=40)
    ap.add_argument("--rdisc", default="1/250")
    ap.add_argument("--pd", type=int, default=8)
    ap.add_argument("--pa", type=int, default=7)
    ap.add_argument("--kdeg", type=int, default=10)
    ap.add_argument("--ratio", default="11/10")
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--groups", default="1,5,0")
    ap.add_argument("--mutate", choices=["skip"])
    a = ap.parse_args()
    if a.trim:
        jc, mc = (int(x) for x in a.trim.split(":"))
        trim_centre(a.centre, a.trim_out, jc, mc); a.centre = a.trim_out
    nk.RATIO, nk.PD, nk.KDEG, nk.PA = Fraction(a.ratio), a.pd, a.kdeg, a.pa
    nk.ctx.prec = 200
    cfg = argparse.Namespace(centre=a.centre, cut=a.cut, J=a.J, M=a.M, nu1=a.nu1, L=a.L, Jw=a.Jw, rdisc=a.rdisc,
                             mutate=None, group=1, probe=0, k=a.k)
    t0 = time.time()
    s = wd.Wide(a.k, cfg)
    s.defects(); s.bounds()
    # the wide program's inverse once (group 0 holds every block column), used by both near()
    cfg.group = 5
    s.nodes(); s.inverse()
    A, v, adag = s.A, s.v, s.adag
    keep = {k: getattr(s, k) for k in ("Cp", "Cpw", "dlow", "dall", "dlow_w", "dall_w")}
    # 1. the original near()
    nk.Interval.nodes(s); nk.Interval.interpolate(s)
    s.A, s.v, s.adag = A, v, adag
    nk.Interval.near(s)
    ref = snapshot(s)
    ok = True
    worst = {}
    for g in [int(x) for x in a.groups.split(",")]:
        cfg.group = g
        s.nodes()
        s.A, s.v, s.adag = A, v, adag
        if a.mutate and len(s.groups) > 2: s.groups = s.groups[:-1]            # the last group's columns never computed
        s.near()
        got = snapshot(s)
        for name in PARTS + ("Z",):
            x, y = ref[name], got[name]
            # the block part and Z may differ by the rounding the program itself allows for, in either run
            slack = ref["rounding"] + got["rounding"] + 1e-12 if name in ("block", "Z") else 0.0
            rel = np.abs(x - y) / (a.tol * np.maximum(np.maximum(np.abs(x), np.abs(y)), 1e-300) + slack + 1e-300)
            w = float(rel.max()); i = int(rel.argmax())
            worst[(g, name)] = (w, i, float(x[i]), float(y[i]))
            if w > 1: ok = False
        print(f"group {g}: columns {len(ref['Z'])}; worst |difference| / (tol |value| + rounding) per part (at most 1 passes): "
              + ", ".join(f"{n} {worst[(g, n)][0]:.2g}" for n in PARTS + ("Z",)), flush=True)
        n_ = max(PARTS + ("Z",), key=lambda n: worst[(g, n)][0])
        i = worst[(g, n_)][1]
        print(f"   largest: {n_} at column {i}: original {worst[(g, n_)][2]:.12g} grouped {worst[(g, n_)][3]:.12g}; "
              f"rounding allowance {ref['rounding'][i] + got['rounding'][i]:.3g}", flush=True)
    print(f"largest column Z {ref['Z'].max():.6f} at {int(ref['Z'].argmax())}; seconds {time.time() - t0:.0f}")
    print("every column agrees to %.0e, plus the program's rounding allowance" % a.tol if ok else "FAILS: a column differs by more than %.0e" % a.tol)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
