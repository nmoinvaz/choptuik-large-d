#!/usr/bin/env python3
"""Is a small radius of convergence read on B2's ray a singular point of the solution or the Taylor recursion's
rounding? (#1154, PLAN_XI.md amendment 5 (a), the path readings.)

The solution at the stored start is carried along path.run's ray (as loop_mono.py does) to its first point with
|x| >= R. There domb_sykes reads the series to order K at 282 bits and again at --bits2 from the same (x, y). A
singular point of the solution gives the same radius at both precisions; growth that comes from the recursion's
rounding changes with the precision. Prints, per precision, each field's |a_j| at j = 10, 20, 30, K and the estimate,
then the same formulas on an entire exponential component a_j = lam^j / j! (lam = 35.4 / radius, the radius that gives
at K 40), whose fingerprint is alpha = 1 + 39 * 3/7 = 17.7 and an offset 70 / lam: a stiff mode, not a singular point.

    python3 radius_prec.py --start=START.json --ra=R [--K=40] [--bits2=564]
"""
import json
import sys

from flint import acb, arb, ctx

import loop_mono as LM
import path as PA
import t2_core as C


def main():
    o = LM.opts(sys.argv[1:])
    st = json.load(open(o["start"]))
    D = int(float(st["D_str"]))
    pb = C.Problem(D, bits=282, xi1="0.10")
    pb.S = None
    M = pb.M
    X = [arb(v) for v in st["X0"]]
    model = PA.FormS(pb.n, X[2 * M], M, X[:M], X[M:2 * M], src=None)
    k, eta, tol = pb.k, arb(pb.eta), arb(2) ** (-(282 - 20))
    xc = acb(arb(pb.rc).sqrt()) * acb(0, pb.phi0 / 2).exp()
    y, x = LM.csum(model.centre(pb.K0), xc), xc
    ray = acb(0, pb.phi0 / 2).exp()
    r, R = abs(xc).mid(), arb(o["ra"])
    stats = dict(series=0, newton=0)
    while abs(x).mid() < R:
        r = r * (1 + eta)
        xb = acb(r) * ray
        y = LM.step(model, x, y, xb, k, tol, stats)
        x = xb
    K = int(o.get("K", "40"))
    print("D %d: ray point %s (|x| %.4f), %d Newton, unconverged %s" % (D, PA.mid(x).str(6), LM.fl(x), stats["newton"],
                                                                         stats.get("unconverged")))
    for bits in (282, int(o.get("bits2", "564"))):
        ctx.prec = bits
        T = PA.taylor(model, x, y, K)
        sz = [[LM.fl(PA.coef(T[i], j)) for j in (10, 20, 30, K)] for i in range(len(T))]
        s, alpha, Rd, f = LM.domb_sykes(model, x, y, K)
        aK = PA.coef(T[f], K)
        print("%d bits (ctx.prec %d): field %d, radius %.4f (|a| decay), s %s, alpha %s; a_%d's radius %.1e" % (
            bits, ctx.prec, f, Rd, PA.mid(s).str(6), PA.mid(alpha).str(3), K, float(aK.real.rad())))
        for i, a in enumerate(sz):
            print("    field %2d: |a_10| %.2e  |a_20| %.2e  |a_30| %.2e  |a_%d| %.2e" % (i, a[0], a[1], a[2], K, a[3]))
        sys.stdout.flush()
    ctx.prec = 282
    # an entire exponential component: a_j = lam^j / j! read by the same formulas, with lam from the radius
    lam = arb(35.4 / Rd)
    sd, alpha, Re = LM.ds_coeffs([lam ** j / arb(j).fac() for j in range(K + 1)], K)
    print("e^(lam x) with lam %.1f, same formulas: offset |s - x| %.4f (read %.4f), alpha %s, radius %.4f" % (
        float(lam.mid()), LM.fl(sd), LM.fl(s - x), PA.mid(alpha).str(4), Re))


if __name__ == "__main__":
    main()
