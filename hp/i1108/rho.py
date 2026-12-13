#!/usr/bin/env python3
"""#1108, geometry only (no data, no fit): where each singularity sits relative to the ladder's data interval in the
variables e = 1/(D-2) and w(e; r), as the Bernstein-ellipse parameter rho of the singularity for the interval
[x(D_max), x(D_min)] (a polynomial fit of degree K to analytic data converges like rho^-K; the extrapolation to x = 0
costs a noise gain that grows like cosh(K acosh(t0)) in the same interval, so a larger rho means a lower K for the
same truncation and a lower gain).

    python3 rho.py [--r=0.055] [--Dmin=250] [--Dmax=8000]

Prints one table: per singularity, |e|, w(e), rho_e, rho_w, ln rho_e / ln rho_w (the predicted ratio K*_e / K*_w).
Exit 1 if the map check fails (|w| = 1 on the cut, |w| < 1 off it, e(w(e)) = e). --mutate=sign flips the sign under
the root: the check must then fail.
"""
import sys

import mpmath as mp

DPS = 40   # set in main(), so that an import leaves the caller's precision alone
args = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
with mp.workdps(DPS):
    R = mp.mpf(args.get("r", "0.055"))
    DMIN, DMAX = mp.mpf(args.get("Dmin", "250")), mp.mpf(args.get("Dmax", "8000"))
SIGN = -1 if args.get("mutate") == "sign" else 1


def w_of_e(e, r=R):
    q = mp.sqrt(1 + SIGN * e / r)
    return (q - 1) / (q + 1)


def e_of_w(w, r=R):
    return 4 * r * w / (1 - w) ** 2


def rho(z, lo, hi):
    t = (2 * z - (lo + hi)) / (hi - lo)
    s = mp.sqrt(t * t - 1)
    return max(abs(t + s), abs(t - s))


def check_map():
    ok = True
    # the cut maps to the unit circle (both sides), the rest of the plane into the open disc, and e(w(e)) = e
    for e in (-0.06, -0.1, -0.3, -1, -10):
        for side in (1, -1):
            z = mp.mpf(e) + side * mp.mpc(0, 1e-30)
            ok &= abs(abs(w_of_e(z)) - 1) < 1e-12
    for z in (0.001, 0.05, 1, 100, -0.01, -0.05, mp.mpc(-0.1, 0.1), mp.mpc(0.3, -2), mp.mpc(-3, 0.5)):
        z = mp.mpmathify(z)
        ok &= abs(w_of_e(z)) < 1
        ok &= abs(e_of_w(w_of_e(z)) - z) < 1e-25 * max(1, abs(z))
    return bool(ok)


def main():
    mp.mp.dps = DPS
    ok = check_map()
    print("map check (|w| = 1 on the cut, |w| < 1 off it, e(w(e)) = e): %s" % ("PASS" if ok else "FAIL"))
    lo_e, hi_e = 1 / (DMAX - 2), 1 / (DMIN - 2)
    lo_w, hi_w = w_of_e(lo_e), w_of_e(hi_e)
    print("r = %s; ladder D %g-%g: e in [%s, %s], w in [%s, %s]; e_max / r = %s, w_max = %s" % (
        mp.nstr(R, 6), DMIN, DMAX, mp.nstr(lo_e, 5), mp.nstr(hi_e, 5), mp.nstr(lo_w, 5), mp.nstr(hi_w, 5),
        mp.nstr(hi_e / R, 4), mp.nstr(hi_w, 4)))
    ra = [mp.mpf(x) for x in ("1.6438975180", "4.0378045077e1")]
    rb0, rb1 = mp.mpf("1.8251453626e1"), mp.mpf("6.8182050167e1")
    d = mp.sqrt(rb0 ** 2 - 4 * rb1)
    z0 = mp.mpf("0.02") * mp.expjpi(mp.mpf(2) / 3)
    sing = [("T1 pole", (-rb0 + d) / (2 * rb1)), ("T1 pole", (-rb0 - d) / (2 * rb1)),
            ("T2 pair (angle 2pi/3)", z0), ("T3 branch point", mp.mpf("-0.03")),
            ("#1098 branch point (Hermite-Pade)", mp.mpf("-0.0547")), ("#1098 first pole of the string", mp.mpf("-0.0587")),
            ("#1107 centre resonance", mp.mpf("-0.0526")), ("#1107 centre resonance", mp.mpf("-0.0588")),
            ("B@0.055 branch point", mp.mpf("-0.055")), ("P@0.00505 pole (D 200)", mp.mpf("0.00505")),
            ("P@0.02 pole (D 52)", mp.mpf("0.02")), ("P@0.055 pole (D 20.2)", mp.mpf("0.055")),
            ("P@0.1 pole (D 12)", mp.mpf("0.1"))]
    print("%-36s %10s %12s %9s %9s %8s" % ("singularity", "e", "|w(e)|", "rho_e", "rho_w", "ratio"))
    for name, e in sing:
        w = w_of_e(mp.mpmathify(e) + (mp.mpc(0, 1e-30) if mp.im(e) == 0 and mp.re(e) < -R else 0))
        re_, rw = rho(e, lo_e, hi_e), rho(w, lo_w, hi_w)
        print("%-36s %10s %12s %9s %9s %8s" % (name, mp.nstr(mp.re(e), 4) + ("" if mp.im(e) == 0 else "+i"),
                                              mp.nstr(abs(w), 4), mp.nstr(re_, 4), mp.nstr(rw, 4),
                                              mp.nstr(mp.log(re_) / mp.log(rw), 3)))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
