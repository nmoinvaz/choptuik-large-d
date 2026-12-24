#!/usr/bin/env python3
"""v_profile_361.py CENTRE.json J M N KAPPA OUT.npz

|A_B^-1|'s column sums v (nk_second.py's weights of the block's rows) for a small block, in floats, saved for
second_forecast_361.py --vfile.  v is the same at blocks 50,31,30 and 60,41,40 (7.17e10 at most, 6.1 at j = 60, 1.4 at |mu| = 41),
so a block of a few thousand unknowns gives the profile of a larger one.  Prints the largest v by j and by |mu|."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_second as ns

path, JB, MB, NB, kb = sys.argv[1], *map(int, sys.argv[2:5]), float(sys.argv[5]); out = sys.argv[6]
d = json.load(open(path)); ns.RHO = tuple(d["rho"]); cen = ns.load_centre(path); t0 = time.time()
B, DF, dw = ns.float_block(cen, JB, MB, NB, kb); Aw = np.linalg.inv(dw[:, None] * DF / dw[None, :]); v = np.abs(Aw).sum(0)
np.savez(out, v=v, yj=B.yj, ym=B.ym, cj=B.cj, cm=B.cm, n=B.n)
print(f"block {JB},{MB},{NB} kappa {kb}: n {B.n}, max v {v.max():.3e} ({time.time() - t0:.0f} s)")
for lab, vv, jj, mm in (("Y", v[:B.nY], B.yj, B.ym), ("c", v[B.nY:B.nY + B.nC], B.cj, B.cm)):
    g = lambda sel: f"{vv[sel].max():.1e}" if sel.any() else "-"
    print(" ", lab, "by j:", " ".join(f"{j}:{g(jj == j)}" for j in (0, 1, 2, 5, 10, 20, 30, 40, 50, 60, 70, 90) if j <= JB))
    print(" ", lab, "by |mu|:", " ".join(f"{m}:{g(abs(mm) == m)}" for m in (0, 1, 2, 3, 5, 11, 21, 31, 41, 51) if m <= max(MB, NB)))
