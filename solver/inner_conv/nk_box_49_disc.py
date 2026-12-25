#!/usr/bin/env python3
"""nk_box_49_disc.py: columns of D Phi at the real points of the disc of an interval, against its bound M (review of #361).

    nk_box_49_disc.py --centre=FILE --record=FILE [--pmax=140] [--mutate=shrink] [--out=FILE]

Lemma 5 interpolates the columns of P D Phi on [-1, 1] with the bound M of the whole column on the disc |t| <= r, r =
rdisc/h.  The program computes M (record["disc"]["Mh"], ["Mw"]) from Lemmas 1 and 3 on the complex disc.  This script
cannot reach complex t, but the disc's real diameter [-r, r] is part of it: at t = -r and t = +r (e = m -+ rdisc, exact
rationals) it computes with the independent fixed-point fields and the linear recursion of nk_box_low_check.py a set of
columns of D Phi, the sum of |entries| over all rows and harmonics, and prints each as a share of M.  Exit 0 only if
every one is below M.  --mutate=shrink divides M by 1000 and must exit 1.  Needs python-flint, numpy; 1.5 GB."""
import argparse
import json
import sys
import time
from fractions import Fraction

import numpy as np
import nk_box_low_check as ck


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--centre", required=True); ap.add_argument("--record", required=True)
    ap.add_argument("--pmax", type=int, default=140); ap.add_argument("--K", type=int, default=151)
    ap.add_argument("--mutate", choices=["shrink"]); ap.add_argument("--out")
    args = ap.parse_args()
    cen = ck.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    J = rec["J"]; d = rec["disc"]
    r = Fraction(rec["rdisc"]) / h
    assert abs(float(r) / d["r"] - 1) < 1e-12
    Mh, Mw = d["Mh"], d["Mw"]
    if args.mutate == "shrink": Mh, Mw = Mh / 1000, Mw / 1000
    specs = [None, (0, 1), (10, 7), (30, 25), (J, 1), (J, 51), (J + 1, 1), (J + 1, 3), (J + 1, 11), (J + 1, 91), (J + 2, 1), (J + 6, 1)]
    cols = [s for s in specs if s is not None]
    ok = True; out = []
    for t in (-r, r):
        t0 = time.time()
        e, win, Yr, w, fx = ck.one_point(cen, a, b, t, ck.KDEG, J, rec["M"], args.K, args.pmax, None)
        Fs = ck.Fl(fx, Yr, win, args.pmax)
        store = {}
        ck.dPhi(Fs, e, float(Fraction(w, 1 << ck.B)), cols, args.pmax - 1, win, True, lambda p, o: store.__setitem__(p, o.copy()))
        for sp in specs:
            ci = 0 if sp is None else 1 + cols.index(sp)
            tot = sum(float(np.abs(store[p][ci]).sum()) for p in store if store[p].shape[0] > ci)
            M = Mw if sp is None else Mh
            out.append(dict(t=float(t), e=float(e), col=sp, norm=tot, M=M, share=tot / M))
            ok &= tot <= M
            print(f"t = {float(t):+7.2f} e = {float(e):.6e} column {str(sp):10s} sum|dPhi| {tot:9.4f}  M {M:8.2f}  share {tot / M:.4f}", flush=True)
        print(f"  ({time.time() - t0:.0f} s)")
    if args.out: json.dump(out, open(args.out, "w"), indent=1)
    print("OK: every column is below M" if ok else "FAILS: a column is above M")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
