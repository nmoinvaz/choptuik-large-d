#!/usr/bin/env python3
"""python-flint's acb_series / acb_poly products and the midpoint of a ball product (proof/A_lemmas_M.md 7.3).

    python3 mulmid.py [--mutate=shift|enclose]

In python-flint 0.9.0 (FLINT 3.6.0) the product of two acb_series or acb_poly whose coefficients carry a relative radius r
does not have the product of the midpoints as its midpoint: it moves by about 2e-9 r, the true product stays inside the
ball, and a python loop of ball products moves nothing. certify_M2_lohner.py forms the centre of W by point arithmetic for
that reason (its `_centre_W`; the old behavior is its `ballmid` control).

Exit 0 when, for every radius r in 1e-16 .. 1e-3 and every decay of the coefficients, (1) the largest shift of a
coefficient's midpoint from the product of the midpoints, over the largest coefficient, is at most 1e-8 r (the measured
shift is at most 2.7e-9 r), and (2) every product ball contains the exact product of 20 random points of the factor
balls. The two controls must exit 1:
    shift    the series product's midpoints moved by 1e-7 r: (1) must fail
    enclose  the product's radii cut to a thousandth: (2) must fail
It prints the python-flint and FLINT versions and the measured shift over r for the series, the polynomial and the loop.
"""
import random
import sys

import flint
from flint import acb, acb_poly, acb_series, arb, ctx

PREC = 256
L = 23
RADII = (1e-16, 1e-12, 1e-8, 1e-3)
DECAYS = (1.0, 0.3, 0.05)
MAX_SHIFT = 1e-8


def balls(rr, scale, rnd):
    """(midpoints, balls of relative radius rr, each ball's mid plus a random point inside it)"""
    mids = [arb(rnd.uniform(-1, 1) * scale ** k) for k in range(L)]
    bs = [arb(m, abs(m) * rr) for m in mids]
    pts = [[m + (2 * rnd.random() - 1) * abs(m) * rr for m in mids] for _ in range(20)]
    return mids, bs, pts


def coeffs(kind, a, b):
    if kind == "series":
        return (acb_series(a, prec=L) * acb_series(b, prec=L)).coeffs()
    if kind == "poly":
        return (acb_poly(a) * acb_poly(b)).coeffs()[:L]
    return [sum((a[i] * b[k - i] for i in range(k + 1)), acb(0)) for k in range(L)]


def check(mutate=None, verbose=True):
    rnd = random.Random(1)
    ctx.prec = PREC
    ctx.cap = L
    worst, enclosed = {"series": 0.0, "poly": 0.0, "loop": 0.0}, True
    for scale in DECAYS:
        for rr in RADII:
            am, ab, ap = balls(rr, scale, rnd)
            bm, bb, bp = balls(rr, scale, rnd)
            ctx.prec = 4 * PREC
            ref = [sum((am[i] * bm[k - i] for i in range(k + 1)), arb(0)) for k in range(L)]
            exact = [[sum((a[i] * b[k - i] for i in range(k + 1)), arb(0)) for k in range(L)] for a, b in zip(ap, bp)]
            ctx.prec = PREC
            top = max(abs(float(x.mid())) for x in ref)
            for kind in ("series", "poly", "loop"):
                A = [acb(x) for x in ab]
                B = [acb(x) for x in bb]
                c = coeffs(kind, A, B)
                if mutate == "shift" and kind == "series":
                    c = [acb(z.real + 1e-7 * rr * top, z.imag) for z in c]
                if mutate == "enclose" and kind == "series":
                    c = [acb(arb(z.real.mid(), z.real.rad() * 1e-3), z.imag) for z in c]
                sh = max(abs(float((z.real.mid() - r.mid()))) for z, r in zip(c, ref)) / top
                worst[kind] = max(worst[kind], sh / rr)
                for e in exact:
                    enclosed &= all(z.real.contains(v) for z, v in zip(c, e))
    shift_ok = worst["series"] <= MAX_SHIFT and worst["poly"] <= MAX_SHIFT and worst["loop"] <= MAX_SHIFT
    if verbose:
        print(f"python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, {PREC} bits, {L} coefficients")
        for kind in ("series", "poly", "loop"):
            print(f"  {kind:7s} largest midpoint shift / (relative radius) over {len(DECAYS) * len(RADII)} cases: {worst[kind]:.2e}")
        print(f"  (1) shift at most {MAX_SHIFT:.0e} of the relative radius: {shift_ok}; (2) every product ball contains the exact "
              f"product of random points: {enclosed}")
    return shift_ok and enclosed


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
    ok = check(mutate)
    print(f"MULMID (mutation {mutate}): " + ("PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
