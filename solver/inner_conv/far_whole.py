#!/usr/bin/env python3
"""far_whole.py: nk_forecast.py's bounds with the far matrices saved, and the float64 defect of the box with the far parametrix of far_inverse.py (#89).
*numerical evidence*, nothing here is a bound; the rigorous machinery of nk_point.py is untouched.

    far_whole.py save STATE D J M --vout=FILE.npz [nk_forecast.py's options]    runs nk_forecast.py and saves V, X and the row and column labels
"""
import sys
import numpy as np

import nk_forecast
import nk_point as K


def save_run():
    out = K.kw["vout"]; orig = K.Point.bounds

    def bounds(s, *a, **k):
        o = orig(s, *a, **k); mt = s.mt; jj, mc = mt.cols
        np.savez(out, V=mt.V, X=s.X, inside=s.inside, jr=mt.jr, mr=mt.mr, jj=jj, mc=mc, z=o["z"], zw=o["zw"], high=o["high"], wide=o["wide"], err=o["err"], XA=o["XA"],
                 J=s.J, M=s.M, M2=s.M2, N1=s.N1, Lm=s.Lm, rho=s.rf, e=mt.e0, w=mt.w0, n=s.n)
        return o
    K.Point.bounds = bounds; return nk_forecast.main()


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a and a[0] == "save":
        sys.argv = [sys.argv[0]] + sys.argv[2:]; sys.exit(save_run())
    print(__doc__); sys.exit(2)
