#!/usr/bin/env python3
"""nk_box_second_dump.py: run nk_box_second.py's interval pipeline and save its per-column bounds (review of #361).

    nk_box_second_dump.py K --centre=FILE --out=FILE.npz [--J=24 --M=21 --nu1=91 --L=131 --Jw=60]

It imports the program, so it shares its code on purpose: it only writes down what the program computed for every column
(the vectors the program keeps inside and prints the maximum of), so that nk_box_second_check.py, which shares nothing
with the program, can compare single columns.  Saved: nus, the near columns' bounds (total, tail, block, node, interp,
rounding; the order is the program's: omega, then power q = 0..J+1 with nu in nus), the far-harmonic bound by power,
the far-power bound, and the sizes.  The same memory as the program at those sizes (J = 24: 2 GB)."""
import argparse
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_box_second as P


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("k", type=int)
    ap.add_argument("--centre", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--J", type=int, default=24)
    ap.add_argument("--M", type=int, default=21)
    ap.add_argument("--nu1", type=int, default=91)
    ap.add_argument("--L", type=int, default=131)
    ap.add_argument("--Jw", type=int, default=60)
    c = ap.parse_args()
    P.ctx.prec = 200
    cfg = argparse.Namespace(k=c.k, centre=c.centre, out=os.path.dirname(c.out) or ".", bmax=str(P.BMAX), cut=4, J=c.J, M=c.M,
                             nu1=c.nu1, L=c.L, Jw=c.Jw, mutate=None, probe=0, probe_mutate=None, redo=True)
    s = P.Interval(c.k, cfg)
    s.defects(); s.bounds(); s.nodes(); s.interpolate(); s.inverse(); s.near(); s.far_mu(); s.far_j(); s.defect(); s.second()
    np.savez(c.out, nus=s.nus, zcol=s.zcol, zfar=s.zfar, zj=s.zj, J=c.J, M=c.M, nu1=c.nu1, L=c.L, Jw=c.Jw, k=c.k,
             a=str(s.a), b=str(s.b), **{"part_" + k: v for k, v in s.near_parts.items()})
    print("wrote", c.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
