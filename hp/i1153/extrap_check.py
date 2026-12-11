#!/usr/bin/env python3
"""#1153: the polynomial predictor of pilot.extrapolate_poly against planted truth.

    python3 -I extrap_check.py [--mutate=weights|order]

States are z(D) = c0 + c1 D + c2 D^2 + c3 D^3 with c_i random vectors (exact in double-double at the D's used). The checks:
the cubic through four D's reproduces z at a fifth D to 1e-28 relative; through three D's it matches pilot.extrapolate_quad to
1e-28 and misses the cubic by the cubic term's size (so the check can tell the two orders apart). --mutate=weights drops one weight,
--mutate=order passes the states in the wrong order: each makes it fail (exit 1).
"""
import os
import sys
from decimal import Decimal

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
import pilot  # noqa: E402


def z_at(c, D):
    """the truth as a double-double pair: Horner in Decimal, split into hi and lo"""
    d = Decimal(repr(D))
    v = [c[0][i] + d * (c[1][i] + d * (c[2][i] + d * c[3][i])) for i in range(len(c[0]))]
    hi = np.array([float(x) for x in v])
    lo = np.array([float(x - Decimal(float(x))) for x in v])
    return hi, lo


def main():
    mutate = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
    rng = np.random.default_rng(1153)
    n = 7
    c = [[Decimal(repr(float(x))) for x in rng.standard_normal(n)] for _ in range(4)]
    Ds = [3.01125, 3.0115, 3.0120, 3.0125]
    D = 3.0110
    zs = [z_at(c, x) for x in Ds]
    if mutate == "order":
        zs[1], zs[2] = zs[2], zs[1]
    th, tl = z_at(c, D)
    scale = max(abs(float(x)) for x in th)

    def err(h, l):
        return max(abs(float((Decimal(float(a)) + Decimal(float(b))) - (Decimal(float(p)) + Decimal(float(q)))))
                   for a, b, p, q in zip(h, l, th, tl)) / scale

    h, l, w = pilot.extrapolate_poly(zs, Ds, D)
    if mutate == "weights":
        h, l, _ = pilot.extrapolate_poly(zs[:3], Ds[:3], D)
    e4 = err(h, l)
    h3, l3, _ = pilot.extrapolate_poly(zs[:3], Ds[:3], D)
    hq, lq, _ = pilot.extrapolate_quad(zs[0][0], zs[0][1], Ds[0], zs[1][0], zs[1][1], Ds[1], zs[2][0], zs[2][1], Ds[2], D)
    dq = max(abs(float((Decimal(float(a)) + Decimal(float(b))) - (Decimal(float(p)) + Decimal(float(q)))))
             for a, b, p, q in zip(h3, l3, hq, lq)) / scale
    e3 = err(h3, l3)
    ok = e4 < 1e-28 and dq < 1e-28 and e3 > 1e-12
    print(f"cubic through 4 vs truth {e4:.2e} (bar 1e-28); poly through 3 vs extrapolate_quad {dq:.2e} (bar 1e-28); "
          f"parabola vs cubic truth {e3:.2e} (must exceed 1e-12); weights {[round(x, 6) for x in w]}")
    print("selftest", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
