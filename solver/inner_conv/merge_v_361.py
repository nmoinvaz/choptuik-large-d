#!/usr/bin/env python3
"""merge_v_361.py OUT.npz V1.npz V2.npz ...

Joins the v profiles of `v_profile_361.py` (one per block) into one: a row in several keeps the largest v.  Give it to
`second_forecast_361.py --vfile=OUT.npz --fill=F`, which sets v by hand for the rows no profile has."""
import sys
import numpy as np

out, files = sys.argv[1], sys.argv[2:]; Y = {}; C = {}; om = 1.0
for f in files:
    z = np.load(f); nY = len(z["yj"]); v = z["v"]
    for j, m, x in zip(z["yj"], z["ym"], v[:nY]): Y[j, m] = max(Y.get((j, m), 0), x)
    for j, m, x in zip(z["cj"], z["cm"], v[nY:-1]): C[j, m] = max(C.get((j, m), 0), x)
    om = max(om, v[-1])
yk, ck = sorted(Y), sorted(C)
np.savez(out, yj=np.array([k[0] for k in yk]), ym=np.array([k[1] for k in yk]), cj=np.array([k[0] for k in ck]), cm=np.array([k[1] for k in ck]),
         v=np.array([Y[k] for k in yk] + [C[k] for k in ck] + [om]), n=len(yk) + len(ck) + 1)
print(out, len(yk), len(ck), "max", max(max(Y.values()), max(C.values())))
