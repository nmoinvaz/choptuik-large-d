#!/usr/bin/env python3
"""nk_box_49_z2.py: a lower bound of the second derivative of Phi at the centre, against Z2 / a† of the record (review
of #361).

    nk_box_49_z2.py --centre=FILE --record=FILE --e=P/Q [--pmax=140] [--eps=1e-5] [--quick] [--mutate=bound] [--out=FILE]

Z2 = a† · (bound of ||D²Phi|| on the ball of radius r*), so ||D²Phi(x̄)[k, h]|| <= Z2 / a† for unit k, h.  At the exact e,
with the independent fixed-point fields of nk_box_low_check.py: for each direction k of a short list (omega; Y at (q, nu))
the centre is moved by +-eps along k, the columns of D Phi for the directions h of the same list are formed at the two
points, and (D Phi(x̄ + eps k) h − D Phi(x̄ − eps k) h) / (2 eps) is D²Phi[k, h] up to eps².  The sum of its absolute
values over all rows and harmonics is a lower bound of the operator norm in the l1 norm.  Exit 0 only if every one is
below Z2 / a†.  --quick uses two directions only.  --mutate=bound divides that bound by 10^6 and must exit 1.  Needs python-flint, numpy; 2 GB."""
import argparse
import json
import sys
import time
from fractions import Fraction

import numpy as np
import nk_box_low_check as ck


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--centre", required=True); ap.add_argument("--record", required=True); ap.add_argument("--e", required=True)
    ap.add_argument("--pmax", type=int, default=140); ap.add_argument("--K", type=int, default=151)
    ap.add_argument("--eps", default="1e-5"); ap.add_argument("--quick", action="store_true", help="only omega and (0, 1)"); ap.add_argument("--mutate", choices=["bound"]); ap.add_argument("--out")
    args = ap.parse_args()
    cen = ck.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    J, M = rec["J"], rec["M"]
    e = Fraction(args.e); t = (e - m) / h
    de = int(float(args.eps) * (1 << ck.B)); eps = de / float(1 << ck.B)
    bound = rec["Z2"] / rec["adag"] / (1e6 if args.mutate == "bound" else 1)
    dirs = [None, (0, 1), (1, 1), (10, 7), (J, 1), (J + 1, 1)]
    if args.quick: dirs = dirs[:2]
    cols = [d for d in dirs if d is not None]
    e0, win, Y0, w0, _ = ck.one_point(cen, a, b, t, ck.KDEG, J, M, args.K, args.pmax, None)

    def store(k, sign):
        Yr, w = Y0, w0
        if k is None: w = w0 + sign * de
        else:
            Yr = [(list(r), list(i)) for r, i in Y0]
            Yr[k[0]][0][(k[1] - win.mo[0]) // 2] += sign * de
        fx = ck.fields(Yr, w, e0, args.pmax, win, None)
        Fs = ck.Fl(fx, Yr, win, args.pmax)
        st = {}
        ck.dPhi(Fs, e0, float(Fraction(w, 1 << ck.B)), cols, args.pmax - 1, win, True, lambda p, o: st.__setitem__(p, o.copy()))
        return st

    print(f"e = {float(e):.9e} in [{a}, {b}], Z2 / a† = {bound:.1f}, eps = {eps:.2e}", flush=True)
    out = []; ok = True; t0 = time.time()
    for k in dirs:
        sp, sm = store(k, +1), store(k, -1)
        for hh in dirs:
            ci = 0 if hh is None else 1 + cols.index(hh)
            nrm = sum(float(np.abs(sp[p][ci] - sm[p][ci]).sum()) for p in sp if sp[p].shape[0] > ci) / (2 * eps)
            out.append(dict(k=k, h=hh, norm=nrm, bound=bound))
            ok &= nrm <= bound
            print(f"  k {str(k):9s} h {str(hh):9s} ||D2Phi[k, h]|| >= {nrm:10.3f}   of {bound:.1f}   ({nrm / bound:.2e})", flush=True)
        print(f"  ({time.time() - t0:.0f} s)", flush=True)
    top = max(out, key=lambda r: r["norm"])
    print(f"largest {top['norm']:.3f} at k {top['k']}, h {top['h']}: {top['norm'] / bound:.2e} of Z2 / a†")
    if args.out: json.dump(out, open(args.out, "w"), indent=1, default=str)
    print("OK: every value is below Z2 / a†" if ok else "FAILS: a value is above Z2 / a†")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
