#!/usr/bin/env python3
"""#1095: a second code for the propagation behind `ladder_fit.py probe --term=sqrt|elog`. For each fit of the rule at
the lowest level (variables 1/(D-2), 1/(D-1), 1/D; degrees KLO to KHI) on a ladder, it computes two things for the fit
to the term alone (sqrt: e^(1/2), elog: e ln e, e = 1/(D-2)), noiseless and per unit c: the value at x = 0, and the
largest |weighted residual| (in units of sigma_0, the residual of point i divided by rel_i). It computes them twice:
- ladder_fit.ops: arb at 256 bits, a Chebyshev basis over the fitted x range, the inverse normal matrix;
- here: mpmath at 100 digits, a monomial basis in x, Householder QR (mp.qr_solve).
The two codes share the D list, the weights 1/rel_i and the term's formula, and nothing else. Exit 1 when a value at 0
or a residual differs by more than TOL relative to the larger of the two (absolute floor FLOOR).
--mutate=power fits e^0.55 on the mpmath side and must exit 1.

    cd hp && python3 i1095/probe_crosscheck.py $(cat i1108/ladder_X.args) [--term=sqrt|elog] [--mutate=power]
"""
import os
import sys

HP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HP)
sys.argv = [sys.argv[0], "crosscheck"] + sys.argv[1:]            # ladder_fit reads its options from argv[2:]
import ladder_fit as LF  # noqa: E402
import mpmath as mp  # noqa: E402
from flint import arb, arb_mat  # noqa: E402

KLO, KHI = 8, 16
TOL, FLOOR = 1e-20, 1e-40
term = LF.args.get("term", "sqrt")
mut = LF.args.get("mutate")
mp.mp.dps = 100


def g_term(D, power=None):
    e = 1 / (mp.mpf(D) - 2)
    if power is not None:
        return e ** power
    return mp.sqrt(e) if term == "sqrt" else e * mp.log(e)


def mp_fit(L, rel, f, K, power):
    """mpmath, monomial basis: (value at x = 0, largest |residual_i / rel_i|) of the weighted least-squares fit"""
    N = len(L)
    A = mp.matrix(N, K + 1)
    b = mp.matrix(N, 1)
    for i, D in enumerate(L):
        x = f(mp.mpf(D))
        wi = 1 / mp.mpf(rel[i])
        for j in range(K + 1):
            A[i, j] = wi * x ** j
        b[i] = wi * g_term(D, power)
    c, _ = mp.qr_solve(A, b)
    r = b - A * c
    return c[0], max(abs(r[i]) for i in range(N))


def lf_fit(L, rel, var, K):
    """ladder_fit.ops: the same two numbers"""
    g, P = LF.ops(L, [arb(1) / LF.a(r) for r in rel], var, K)
    tv = [LF.a(g_term(D)) for D in L]
    v = sum((g[i] * tv[i] for i in range(len(L))), arb(0))
    r = P * arb_mat([[tv[i] / LF.a(rel[i])] for i in range(len(L))])
    return mp.mpf(v.mid().str(60, radius=False)), max(abs(mp.mpf(r[i, 0].mid().str(60, radius=False)))
                                                       for i in range(len(L)))


def main():
    lk = LF.args.get("ladder", "X")
    name, L = LF.LADDERS[lk]
    rel = LF.RELS.get(lk, [1.0] * len(L))
    power = mp.mpf("0.55") if mut == "power" else None
    print("probe crosscheck, term %s%s, ladder %s (%s): per unit c, the value at x = 0 and the largest |residual| / "
          "(rel_i sigma_0) of the noiseless fit to the term alone, lowest level" % (
              term, " (MUTATION: e^0.55 on the mpmath side)" if power is not None else "", lk, name))
    worst = 0.0
    for var, f in LF.VARS.items():
        for K in range(KLO, min(KHI, len(L) - 3) + 1):
            v1, r1 = lf_fit(L, rel, var, K)
            v2, r2 = mp_fit(L, rel, f, K, power)
            dv = abs(v1 - v2) / max(abs(v1), abs(v2), FLOOR)
            dr = abs(r1 - r2) / max(abs(r1), abs(r2), FLOOR)
            worst = max(worst, float(dv), float(dr))
            print("  %-8s K %2d: value at 0 %s (arb) %s (mpmath), rel diff %.1e; residual max %s / %s, rel diff %.1e" % (
                var, K, mp.nstr(v1, 12), mp.nstr(v2, 12), float(dv), mp.nstr(r1, 6), mp.nstr(r2, 6), float(dr)))
    ok = worst <= TOL
    print("largest relative difference %.1e against %.0e: %s" % (worst, TOL, "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
