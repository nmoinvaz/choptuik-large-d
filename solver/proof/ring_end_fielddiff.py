#!/usr/bin/env python3
"""Sup-norm distance between the stored fields of two samplings of one state (#1335, claim 4, numerical evidence only).

    ring_end_fielddiff.py A.npz B.npz --x0=0.30 --x1=0.46 --nx=17 --nt=48 [--json=OUT]

The norm is that of the ring_end_cert.py `--delta` runs: the largest of |da|, |da_x|, |da_xx|, |da_xxx| over the phase t in [0, 2 pi] and
x in [x0, x1], and |dnu|.  Both fields are the exact interpolants of ring_end_cert.ExactField, summed in arb; the output is a float64
sample maximum on the grid, not an enclosure.
"""
import json
import sys

from flint import arb

import ring_end_cert as C


def derivs(f, t, x):
    R = C.Rays(f, order=8, nsteps=64)
    cm = R.cmodes(f.time_series(t, 1), 1)
    A = C.field_derivs(cm, C.arb_series([x]), 3)
    return [float(a.coeffs()[0].mid()) for a in A]


def main():
    pa, pb = C.ARGS[:2]
    x0, x1, nx, nt = float(C.KW.get("x0", 0.30)), float(C.KW.get("x1", 0.46)), int(C.KW.get("nx", 17)), int(C.KW.get("nt", 48))
    fa, fb = C.ExactField(pa), C.ExactField(pb)
    worst = [0.0] * 4
    for i in range(nt):
        t = 2 * arb.pi() * i / nt
        for j in range(nx):
            x = arb(x0 + (x1 - x0) * j / (nx - 1))
            da, db = derivs(fa, t, x), derivs(fb, t, x)
            worst = [max(w, abs(p - q)) for w, p, q in zip(worst, da, db)]
    dnu = abs(float(fa.nu.mid() - fb.nu.mid()))
    rec = dict(a=pa.split("/")[-1], b=pb.split("/")[-1], x=[x0, x1], nx=nx, nt=nt, max_da=worst[0], max_da_x=worst[1], max_da_xx=worst[2],
               max_da_xxx=worst[3], dnu=dnu, norm=max(worst + [dnu]))
    print(json.dumps(rec, indent=1))
    if "json" in C.KW:
        json.dump(rec, open(C.KW["json"], "w"), indent=1)


if __name__ == "__main__":
    main()
