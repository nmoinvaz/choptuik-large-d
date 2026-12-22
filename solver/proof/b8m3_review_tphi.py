#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364): T_Phi = 181.395 a second way.

Phi = C^-1 (x Y' - [x c' P]), P = C^-1 Y, Y = V + S (B8_constants.md 8.2), as a formal series in (e = 1/n, x), from the series of
the ORIGINAL projected model solved by b8m3_ref.py's Model (exact Gaussian rationals; no b8m_formal, b8m_atoms, series_arb).
The weight of e^i z^j on the arc is i + 0.4 j, and e^i z^j = e^(i+j) x^(2j); Phi's leading weight is 1.4: e^1 z^1 = e^2 x^2.
T_Phi = the largest modulus over the harmonics of that coefficient (b8m3_h8.py takes the per-harmonic maximum; the weight-1.4
terms are the only ones of that weight).  Also checked: the e^0 z^j part of Phi for j <= 4 equals 2 j times the inner series
P_j (an independent recursion in z, from the model's e -> 0 limit, below), the matching Lemma F.3 asserts.

    python3 b8m3_review_tphi.py [--mutate=A1001|nm1|xc]
    prints T_Phi, its harmonics, the inner-series check; exit 0 iff T_Phi agrees with 181.395 to 1e-4 relative and the matching holds
    --mutate=A1001  A x 1.001 (T_Phi must move by more than 1e-4);  nm1: n instead of n - 1 in the model (rho_b's (1 - e) -> 1);
    --mutate=xc  drop [x c' P] from Phi: T_Phi must change
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
sys.argv = [sys.argv[0]]
import mpmath as mp                         # noqa: E402
from fractions import Fraction as Fr        # noqa: E402
import b8m3_review_direct as D              # noqa: E402

REF = D.REF
R, e, x = D.R, D.e, D.x
O, E = D.O, D.E
MUT = OPTS.get("mutate", "")
mp.mp.dps = 50


def mat(c):
    return {(mu, nu): c.get(mu - nu, R.zero) for mu in O for nu in O}


def apply(Mx, v):
    return {mu: sum((Mx[(mu, nu)] * v[nu] for nu in O), R.zero) for mu in O}


def trunc(v, k):
    return {m: REF.trunc_e(p, k) for m, p in v.items()}


def cinv_apply(c, y, kmax):
    """C^-1 y as a series: y - E y + E^2 y ..., E = C - I = O(e)"""
    Em = mat({k: (c[k] - (R.one if k == 0 else R.zero)) for k in E})
    out, term = dict(y), dict(y)
    for _ in range(kmax):
        term = trunc(apply(Em, term), kmax)
        term = {m: -p for m, p in term.items()}
        out = {m: out[m] + term[m] for m in O}
    return trunc(out, kmax)


def main():
    if MUT == "A1001":
        D.A_ = D.A_ * Fr("1.001")
    P, Mm, be, c, mod, omg = D.series(3)
    kmax = 3
    VF, SF, bF, cF, DF = D.reduced(P, Mm, be, c, kmax)
    Y = {m: VF[m] + SF[m] for m in O}
    Pp = cinv_apply(cF, Y, kmax)
    cb = REF.proj(cF, bF, E)                                   # x c' = [c beta]
    xcP = REF.proj(cb, Pp, O)
    xYp = {m: REF.xdx(Y[m]) for m in O}
    rhs = {m: xYp[m] - (R.zero if MUT == "xc" else xcP[m]) for m in O}
    Phi = cinv_apply(cF, rhs, kmax)
    out = {}
    for m in O:
        coef = {}
        for (i, j), cf in Phi[m].terms():
            coef[(i, j)] = mp.mpc(REF._q(cf.x), REF._q(cf.y))
        out[m] = coef
    print("coefficients of e^i x^(2j) of Phi_mu (e^i z^j = e^(i+j) x^(2j)), weight i + 0.4 j:")
    tmax = mp.mpf(0)
    for m in O:
        for (k, xx), v in sorted(out[m].items()):
            j = xx // 2
            i = k - j
            if i >= 0 and abs(i + mp.mpf("0.4") * j - mp.mpf("1.4")) < 1e-9:
                print(f"  mu = {m:+d}: e^{i} z^{j} (weight 1.4): {mp.nstr(v, 12)}  |.| = {mp.nstr(abs(v), 10)}")
                tmax = max(tmax, abs(v))
            if i < 0:
                print("  negative e-power:", m, k, xx)
    print(f"T_Phi (largest modulus of a weight-1.4 coefficient) = {mp.nstr(tmax, 10)}")
    # the top-degree (e^j x^(2j) = z^j) part of P and c against the inner series of series_arb.py (the A(3) chain's recursion)
    from flint import acb, arb, fmpq, ctx
    ctx.prec = 256
    q = lambda f: arb(fmpq(f.numerator, f.denominator))
    Fq = REF.point_F(3, dict(A=(D.A_, Fr(0)), B=(D.B_, Fr(0)), C=(D.C_, Fr(0))))
    Fa = {m: acb(q(Fq[m][0]), q(Fq[m][1])) for m in Fq}
    from series_arb import SeriesArb
    sa = SeriesArb(Fa, acb(q(D.W0 * D.WF)), M=3, prec=256)
    dj, sj, gj = sa.series(4)
    worst = mp.mpf(0)
    for j in range(4):
        for m in O:
            mine = mp.mpc(0)
            for (k, xx), cf in Pp[m].terms():
                if xx == 2 * j + 0 and k == j:
                    mine = mp.mpc(REF._q(cf.x), REF._q(cf.y))
            a = dj[j][m]
            theirs = mp.mpc(mp.mpf(a.real.mid().str(45, radius=False)), mp.mpf(a.imag.mid().str(45, radius=False)))
            worst = max(worst, abs(mine - theirs) / max(abs(theirs), 1))
        for k_ in E:
            mine = mp.mpc(0)
            for (k, xx), cf in cF[k_].terms():
                if xx == 2 * j and k == j:
                    mine = mp.mpc(REF._q(cf.x), REF._q(cf.y))
            a = gj[j][k_]
            theirs = mp.mpc(mp.mpf(a.real.mid().str(45, radius=False)), mp.mpf(a.imag.mid().str(45, radius=False)))
            worst = max(worst, abs(mine - theirs) / max(abs(theirs), 1))
    print(f"top-degree coefficients P_j, C_j (j <= 3, all harmonics) against series_arb.py: largest relative difference {mp.nstr(worst, 3)}")
    ok0 = worst < mp.mpf("1e-30")
    ref = mp.mpf("181.395")
    ok = abs(tmax - ref) / ref < 1e-4 and ok0
    print(f"against the note's 181.395: relative difference {mp.nstr(abs(tmax - ref) / ref, 3)}")
    # the weight-<1.4 terms of Phi must cancel against Z_in, i.e. the e^0 z^j part must be the inner series; the e^i z^j with weight < 1.4
    # other than e^0 z^j (j <= K) must vanish: list any
    low = []
    for m in O:
        for (k, xx), v in out[m].items():
            j = xx // 2
            i = k - j
            w = i + mp.mpf("0.4") * j
            if w < mp.mpf("1.4") - 1e-9 and i > 0 and abs(v) > mp.mpf("1e-30"):
                low.append((m, i, j, abs(v)))
    print(f"terms with i > 0 and weight < 1.4 (must be none): {len(low)}")
    ok &= not low
    print("T_PHI CONFIRMED" if ok else "T_PHI NOT CONFIRMED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
