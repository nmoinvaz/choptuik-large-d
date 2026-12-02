#!/usr/bin/env python3
"""The ratio test on #1098's series of Delta in e (#1107, notes/NEG_N.md 2.8): the prediction of the singularity's
place and type before the free march reaches it.

For a singularity (1 - e/e*)^alpha nearest the origin, r_k = a_k / a_(k-1) = (1/e*) (1 - (1 + alpha)/k) + O(1/k^2),
the ratio test of C. Domb and M. F. Sykes, Proc. R. Soc. A 240, 214 (1957), doi:10.1098/rspa.1957.0078. A straight
line in 1/k through consecutive pairs (k - 1, k) gives e* and alpha per pair. The spread over the pairs and over the
coefficients' ranges (a_k +- range_k / 2 from the json) is a spread over fit choices, not an error bar. alpha = 1/2 is
a fold, -1 a pole, 0 a logarithm, and other values a root.

    python3 negn_ratio.py real_D16x.json [--kmin 8 --kmax 13]
    python3 negn_ratio.py real_D16x.json --planted 0.5    # planted (1 + e/0.055)^0.5: exit 0 if e*, alpha return
    python3 negn_ratio.py real_D16x.json --planted 0.5 --expect -1    # its control: must exit 1
"""
import argparse
import json
import sys

import mpmath as mp

mp.mp.dps = 40


def pairs(a, kmin, kmax):
    out = []
    for k in range(max(kmin, 2), kmax + 1):
        r1, r0 = a[k] / a[k - 1], a[k - 1] / a[k - 2]
        slope = (r1 - r0) / (mp.mpf(1) / k - mp.mpf(1) / (k - 1))  # r = c + slope / k
        c = r1 - slope / k
        out.append((k, 1 / c, -slope / c - 1))  # e* = 1/c; slope = -c (1 + alpha)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("series")
    ap.add_argument("--kmin", type=int, default=8)
    ap.add_argument("--kmax", type=int, default=13)
    ap.add_argument("--planted", type=float, default=None, help="alpha of a planted series with e* = -0.055")
    ap.add_argument("--expect", type=float, default=None, help="with --planted: the alpha to check (default: planted)")
    a = ap.parse_args()
    if a.planted is not None:
        es, al = mp.mpf("-0.055"), mp.mpf(a.planted)
        coef = [mp.binomial(al, k) * (-1 / es) ** k for k in range(a.kmax + 1)]
        sets = {"planted": coef}
    else:
        rows = sorted(json.load(open(a.series))["rows"], key=lambda r: r["k"])
        mid = [mp.mpf(r["a"]) for r in rows]
        rg = [mp.mpf(r.get("range") or 0) for r in rows]
        sets = {"mid": mid,
                "top": [m + s / 2 for m, s in zip(mid, rg)],
                "bottom": [m - s / 2 for m, s in zip(mid, rg)]}
    print("set     k   e*          alpha")
    worst = 0.0
    for name, c in sets.items():
        for k, e_s, alpha in pairs(c, a.kmin, a.kmax):
            print("%-7s %2d  %+.5f   %+.3f" % (name, k, float(e_s), float(alpha)))
            if a.planted is not None:
                want = a.planted if a.expect is None else a.expect
                worst = max(worst, abs(float(e_s) + 0.055) / 0.055, abs(float(alpha) - want))
    if a.planted is not None:
        ok = worst < 1e-6
        print("planted: worst deviation %.1e: %s" % (worst, "PASS" if ok else "FAIL"))
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
