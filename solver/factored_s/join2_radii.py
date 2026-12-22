"""Radii of the M = 3 truncated join at D 50 in the weighted l1 space (#89), companion of join2_krawczyk.py.

    python3 join2_radii.py --fd --state=Z.json --out=fd.csv --seed=1 --dirs=4 --mags=1e-3,1e-6,1e-10 [--ks=320 --K=520 --bits=1700]

--fd: how far the join's Jacobian moves. At z0 + C h (h a random scaled direction with max-norm 1, C the scaling of
join2_krawczyk.scale_vectors) it forms J_s with the series at a point (balls of rounding size only) and writes
|| Y (J_s(z0 + C h r) - J_s(z0)) ||_inf / r for each magnitude r, and || I - Y J_s ||_inf. This is a measurement at points, not a bound.
"""
import csv
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat

import join2_krawczyk as K


def opts(argv):
    return K.opts(argv)


def point_J(Jn, z):
    """F_s, J_s at the point z (midpoints), as arb matrices"""
    Fs, Js, R, C = K.scaled_FJ(Jn, z)
    return Fs, Js, R, C


def mid_mat(A):
    return arb_mat([[x.mid() for x in r] for r in A])


def inf_norm(M, L):
    return max(sum((abs(M[i, j]).upper() for j in range(L)), arb(0)) for i in range(L))


def run_fd(o):
    K.setprec(int(o.get("bits", 1700)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    L = len(z0)
    t0 = time.time()
    F0, J0, R, C = point_J(Jn, z0)
    J0m = mid_mat(J0)
    Y = J0m.inv()
    Y = arb_mat([[Y[i, j].mid() for j in range(L)] for i in range(L)])
    print("J_s(z0) formed (%.0f s), ||Y||_inf %s" % (time.time() - t0, inf_norm(Y, L).str(4, radius=False)), flush=True)
    rng = np.random.default_rng(int(o.get("seed", 1)))
    mags = [arb(x) for x in o.get("mags", "1e-3,1e-6,1e-10").split(",")]
    out = o["out"]
    new = not os.path.exists(out)
    for d in range(int(o.get("dirs", 1))):
        h = rng.uniform(-1, 1, L)
        h = h / np.abs(h).max()
        for r in mags:
            zp = np.array([z0[j] + C[j] * arb(float(h[j])) * r for j in range(L)], dtype=object)
            zp = K.mids(zp)
            t1 = time.time()
            _, Jp, _, _ = point_J(Jn, zp)
            D = mid_mat(Jp) - J0m
            YD = Y * D
            row = dict(seed=o.get("seed", 1), dir=d, r=r.str(3, radius=False), dJ_over_r=(inf_norm(YD, L) / r).str(4, radius=False),
                       I_YJ=inf_norm(YD, L).str(4, radius=False), ks=Jn.ks, K=Jn.K, seconds="%.0f" % (time.time() - t1),
                       h=" ".join("%.3f" % x for x in h))
            print(row, flush=True)
            with open(out, "a", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(row))
                if new:
                    w.writeheader()
                    new = False
                w.writerow(row)
    return 0


def main(argv):
    o = opts(argv)
    if "fd" in o:
        return run_fd(o)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
