#!/usr/bin/env python3
"""#1108, the prediction (written before any fit): geometry and a one-constant model, no data and no truth fitted.

Model. A degree-K fit's truncation error falls like rho^-K, rho the Bernstein-ellipse parameter of the nearest
singularity for the fit's data interval (rho.py). The rule picks K* where the truncation meets the noise, so
K*(truth, variable) = K0 ln(rho0) / ln(rho), with (rho0, K0) = (T1's nearest singularity in e, the record's K* 12). The
noise s(K) = sigma0 gain(K, variable, r) is the ladder's own (ladder_fit.py gain, interpolated in ln gain between
integer K). The bar's ratio w over e is predicted as s_w(K*_w) / s_e(K*_e) (h tracks s, and F_w is assumed to be F_e).

    python3 predict.py GAINDIR      GAINDIR/gain_r<r>.json from `ladder_fit.py gain --vars=e2,w2 --r=<r> --ladders=X`
Prints per truth and per r: rho_e, rho_w, K*_e, K*_w, the predicted s ratio.
"""
import json
import math
import sys

import mpmath as mp

import rho as R

mp.mp.dps = 30
D = sys.argv[1]
RS = ("0.0275", "0.0385", "0.055", "0.077", "0.11", "0.22")
K0 = 12.0
LO, HI = 1 / (R.DMAX - 2), 1 / (R.DMIN - 2)


def t1_poles():
    rb0, rb1 = mp.mpf("1.8251453626e1"), mp.mpf("6.8182050167e1")
    d = mp.sqrt(rb0 ** 2 - 4 * rb1)
    return [(-rb0 + d) / (2 * rb1), (-rb0 - d) / (2 * rb1)]


TRUTHS = {
    "T1 (poles -0.0769, -0.1908)": t1_poles(),
    "B@0.055 (T1 + branch point at -0.055)": t1_poles() + [mp.mpf("-0.055")],
    "T3 (T1 + branch point at -0.03)": t1_poles() + [mp.mpf("-0.03")],
    "T2 (T1 + pair at |e| 0.02)": t1_poles() + [mp.mpf("0.02") * mp.expjpi(mp.mpf(2) / 3)],
    "real front (-0.0526, -0.0547, -0.0587, -0.0588)": [mp.mpf(x) for x in ("-0.0526", "-0.0547", "-0.0587", "-0.0588")],
    "T1 + pole at +0.1 (D 12)": t1_poles() + [mp.mpf("0.1")],
    "T1 + pole at +0.055 (D 20.2)": t1_poles() + [mp.mpf("0.055")],
}


def w_of(e, r):
    z = mp.mpmathify(e)
    if mp.im(z) == 0 and mp.re(z) < -r:
        z += mp.mpc(0, 1e-30)
    q = mp.sqrt(1 + z / r)
    return (q - 1) / (q + 1)


def min_rho(sing, var, r):
    if var == "e":
        return min(R.rho(s, LO, HI) for s in sing)
    lo, hi = w_of(LO, r), w_of(HI, r)
    return min(R.rho(w_of(s, r), lo, hi) for s in sing)


def gain(js, var, K):
    row = js["X"]["%s/0" % var]
    Ks = sorted(int(k) for k in row)
    K = min(max(K, Ks[0]), Ks[-1])
    lo = max(k for k in Ks if k <= K)
    hi = min(k for k in Ks if k >= K)
    if lo == hi:
        return row[str(lo)]
    f = (K - lo) / (hi - lo)
    return math.exp((1 - f) * math.log(row[str(lo)]) + f * math.log(row[str(hi)]))


def main():
    rho0 = min_rho(TRUTHS["T1 (poles -0.0769, -0.1908)"], "e", None)
    print("K* model: K* = %g ln(%.1f) / ln(rho); ladder D %g-%g; s = 1e-25 x gain" % (K0, rho0, R.DMIN, R.DMAX))
    print("%-48s %6s %7s %7s %6s %6s %9s" % ("truth", "r", "rho_e", "rho_w", "K*_e", "K*_w", "s_w/s_e"))
    out = []
    for name, sing in TRUTHS.items():
        for r in RS:
            js = json.load(open("%s/gain_r%s.json" % (D, r)))
            rr = mp.mpf(r)
            re_, rw = min_rho(sing, "e", rr), min_rho(sing, "w", rr)
            ke, kw = K0 * math.log(rho0) / math.log(re_), K0 * math.log(rho0) / math.log(rw)
            ratio = gain(js, "w(D-2)", kw) / gain(js, "1/(D-2)", ke)
            out.append(dict(truth=name, r=r, rho_e=float(re_), rho_w=float(rw), K_e=ke, K_w=kw, s_ratio=ratio))
            print("%-48s %6s %7.1f %7.1f %6.1f %6.1f %9.2f" % (name, r, re_, rw, ke, kw, ratio))
    json.dump(out, open(D + "/predict.json", "w"), indent=1)


if __name__ == "__main__":
    main()
