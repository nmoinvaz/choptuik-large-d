#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364): the true remainder of the M = 3 model against the certified h, point by point.

The remainder R = Z - Z^K (K = 4) of the centre-regular solution with c(0) = c^K(0) is taken as the formal series of the
ORIGINAL projected model to order K' (default 9), in the solution's gauge: c_k(1) = 0 for k <= K, c_k(0) = 0 for k > K.
The series is solved with b8m3_ref.py's Model (the second implementation, exact Gaussian rationals; b8m_formal.py, b8m_atoms.py,
b8_gain.py are not used), the decoupled beta remainder R^_beta = R_beta - q R_S with q built from Lemma R's definition
(B8_constants.md 4) in mpmath.  The weights are those of the note: rho = (1+|x|)^2/n, theta = |x|/(1+|x|).  Points: the ray
arg x = alpha and arcs |x| = r, 0 <= arg x <= alpha, in the arc domain |x| <= n^0.3 minus |x - 1| < delta/2.

    python3 b8m3_review_direct.py L,L,... [--h=json] [--kp=9] [--ctl=NAME] [--csv=out.csv]
    data/b8m3_review_direct.csv: `python3 b8m3_review_direct.py 15,20 --kp=9 --csv=data/b8m3_review_direct.csv`, then the rows of
    `... 30,50,70 --kp=6 --csv=...` appended without their header (53 points per ln n)
    --h=FILE   a b8m3_scan_*.json record list (default b8m3_scan_K4_arc_zero.json: the box `zero`, closing h of each L)
    --ctl=hdiv    divide every h by 2 / (the largest ratio found): that ratio is then 2 (exit 1)
    --ctl=weight  weights rho^6 for rho^5 (the note's own control of B8_constants.md 9): must fail
    --ctl=series  S^K's e^1 coefficient x 1.01 (a wrong series): must fail
    --ctl=gauge   the light-cone gauge for k > K as well (c_k(1) = 0), the physical normalization: d = sum e^k c_k(0), |c_5(0)|_1 = 7.5e5;
                  not a failing control: R_c(0) != 0 uses 0.29 of h_c at ln n = 15 (exit 0)
    exit status 0 iff every ratio at every point of every L is below 1.
The centre used is a 13-digit rounding of A(3)'s centre, inside the box `zero` of proof/B3_scope.md 15.4 (checked below).
Needs only 64-bit floats for the report; the arithmetic is exact rational plus mpmath at 50 digits.
"""
import csv
import json
import math
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = [sys.argv[0]]                      # b8m3_ref parses argv at import
import mpmath as mp                           # noqa: E402
from sympy import QQ_I, QQ                    # noqa: E402
import b8m3_ref as REF                        # noqa: E402

R, e, x = REF.R, REF.e, REF.x
O, E = REF.harm(3)
CTL = OPTS.get("ctl", "")
K = 4
KP = int(OPTS.get("kp", "9"))
with mp.workdps(50):
    GAMMA = mp.mpf("0.3")
    KAPPA = mp.mpf("0.3")
    ALPHA = mp.pi / 4 + KAPPA / 2
    DELTA = mp.mpf("0.05")

# the centre, rounded to 13 digits (inside the box `zero`: half-widths 5.4e-13, 3.0e-13, 1.5e-13, 8.5e-15 around
# 2.72647588563088, 1.01560309485773, 0.144419478470077, 0.0110874258881167)
A_ = Fr("2.7264758856309")
WF = Fr("1.0156030948577")
B_ = Fr("0.1444194784701")
C_ = Fr("0.01108742588812")
CEN = [Fr("2.72647588563088004"), Fr("1.01560309485773330"), Fr("0.144419478470076894"), Fr("0.0110874258881167086")]
BOXR = [Fr("5.401e-13"), Fr("2.968e-13"), Fr("1.482e-13"), Fr("8.509e-15")]
with mp.workdps(50):
    W0 = Fr(str(mp.nstr(2 * mp.pi / mp.mpf("1.64389375"), 30)))          # omega_inf to 30 digits (exact rational)


def inbox():
    return all(abs(a - c) <= r for a, c, r in zip([A_, WF, B_, C_], CEN, BOXR))


def series(kp, lightcone_all=False):
    """P, M, beta, c of the model to order kp in e, c_k(1) = 0 for k <= K and c_k(0) = 0 for K < k <= kp"""
    F = REF.point_F(3, dict(A=(A_, Fr(0)), B=(B_, Fr(0)), C=(C_, Fr(0))))
    Fg = {m: REF.G(*F[m]) for m in F}
    omg = REF.G(W0 * WF, Fr(0))
    mod = REF.Model(3, omg)
    P = {m: Fg[m] * x for m in O}
    Mm = {m: -Fg[m] * x for m in O}
    be = {k: R.zero for k in E}
    c = {k: (R.one if k == 0 else R.zero) for k in E}
    half = REF.G(Fr(1, 2))
    for k in range(1, kp + 1):
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        S = {m: REF.coef_e(rp[m] - rm[m], k) for m in O}
        P = {m: P[m] + S[m] * half * REF.epow(k) for m in O}
        Mm = {m: Mm[m] + S[m] * half * REF.epow(k) for m in O}
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        be = {kk: be[kk] - REF.coef_e(rb[kk], k) * REF.epow(k) for kk in E}
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        for kk in E:
            q = -REF.coef_e(rc[kk], k)
            cs = {j: cf for (_, j), cf in q.terms()}
            if 0 in cs:
                raise ValueError("c_k: x^0 term")
            ck = {j: cf * QQ_I(QQ(1, j)) for j, cf in cs.items()}
            if k <= K or lightcone_all:
                c0 = -sum((v for v in ck.values()), QQ_I(QQ(0)))
            else:
                c0 = QQ_I(QQ(0))
            terms = {(k, j): v for j, v in ck.items()}
            terms[(k, 0)] = c0
            c[kk] = c[kk] + R(terms)
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        for m in O:
            r = REF.coef_e(rp[m] + rm[m], k + 1)
            terms = {}
            for (_, j), cf in r.terms():
                if j == 1:
                    raise ValueError("Delta_k: resonance")
                terms[(k, j)] = cf * QQ_I(QQ(1, j - 1))
            Dk = R(terms)
            P[m] = P[m] + Dk * half
            Mm[m] = Mm[m] - Dk * half
    return P, Mm, be, c, mod, omg


def reduced(P, Mm, be, c, kmax):
    """(V, S, beta, c) truncated at e^kmax from a series (V = ([c Delta] - x S)/x, truncated)"""
    S = {m: REF.trunc_e(P[m] + Mm[m], kmax) for m in O}
    Dl = {m: REF.trunc_e(P[m] - Mm[m], kmax) for m in O}
    cc = {k: REF.trunc_e(c[k], kmax) for k in E}
    bb = {k: REF.trunc_e(be[k], kmax) for k in E}
    cD = REF.proj(cc, Dl, O)
    V = {}
    for m in O:
        num = REF.trunc_e(cD[m] - x * S[m], kmax)
        if any(j == 0 for (_, j), _c in num.terms()):
            raise ValueError("V: x^0 term")
        V[m] = R({(i, j - 1): cf for (i, j), cf in num.terms()})
    return V, S, bb, cc, Dl


def ev(p, ep, xv):
    s = mp.mpc(0)
    for (i, j), cf in p.terms():
        s += mp.mpc(REF._q(cf.x), REF._q(cf.y)) * ep ** i * xv ** j
    return s


def evv(v, ep, xv, keys):
    return mp.matrix([ev(v[k], ep, xv) if k in v else mp.mpc(0) for k in keys])


def conv(a, ka, b, kb, kout, kmax):
    """projected product of vectors indexed by ka, kb onto kout (|index| <= kmax)"""
    out = mp.matrix(len(kout), 1)
    for ia, u in enumerate(ka):
        for ib, w in enumerate(kb):
            s = u + w
            if s in kout:
                out[kout.index(s)] += a[ia] * b[ib]
    return out


def qop(ep, xv, om, VK, SK, bK, cK):
    """q of B8_constants.md 4 as a 5 x 4 matrix (odd -> even), from the K-truncated series (numeric vectors at (ep, xv))"""
    n = 1 / ep
    Cm = mp.matrix(4, 4)
    for i, mu in enumerate(O):
        for j, nu in enumerate(O):
            d = mu - nu
            if d in E:
                Cm[i, j] = cK[E.index(d)]
    Id = mp.eye(4)
    cb = conv(cK, E, bK, E, E, 4)
    Bb = mp.matrix(4, 4)
    for i, mu in enumerate(O):
        for j, nu in enumerate(O):
            d = mu - nu
            if d in E:
                Bb[i, j] = cb[E.index(d)]
    Om = mp.diag([1j * m * om for m in O])
    iC = mp.inverse(Cm)
    Bm = Id - Bb * iC + Cm * Om * iC
    Am = (n - 1) * Cm * Cm + Cm * Bb - xv ** 2 * Om - xv ** 2 * Bm
    Dm = xv ** 2 * Id - Cm * Cm
    Lam = mp.inverse(Dm) * Am
    inv = mp.inverse((n - 1) * Id + Lam)
    bKK = mp.matrix([(1 if k == 0 else 0) + bK[E.index(k)] / (n - 1) for k in E])
    Y = VK + SK
    Dt = xv * (iC * Y)                       # Delta-tilde
    ell = mp.matrix(5, 4)
    for jcol in range(4):
        f = mp.matrix(4, 1)
        f[jcol] = 1
        t1 = conv(SK, O, f, O, E, 4)
        g = xv * (iC * f)
        t2 = conv(Dt, O, g, O, E, 4)
        ell[:, jcol] = (1 - ep) * conv(bKK, E, t1 + t2, E, E, 4)
    return ell * inv


def l1(v):
    return sum((abs(u) for u in v), mp.mpf(0))


def points(L):
    n = mp.exp(L)
    rmax = n ** GAMMA
    pts = []
    for r in (mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf("1.5"), mp.mpf(3), mp.mpf(5), mp.mpf(10), mp.mpf(20), rmax):
        pts.append((r, ALPHA))
    for r in (mp.mpf("0.5"), mp.mpf("0.97"), mp.mpf("1.03"), mp.mpf(2), mp.mpf(4), mp.mpf(8), mp.mpf(20), mp.mpf(50), rmax):
        for a in (mp.mpf(0), mp.mpf("0.15"), mp.mpf("0.3"), mp.mpf("0.6"), ALPHA):
            if abs(r * mp.expj(a) - 1) < DELTA / 2:
                continue
            pts.append((r, a))
    return pts


def main():
    mp.mp.dps = 50
    if not inbox():
        print("the 13-digit centre is not inside the box `zero`")
        return 2
    Ls = [float(v) for v in POS[0].split(",")]
    hfile = OPTS.get("h", os.path.join(HERE, "b8m3_scan_K4_arc_zero.json"))
    recs = {r["L0"]: r for r in json.load(open(hfile))["records"] if r.get("closes")}
    P, Mm, be, c, mod, omg = series(KP, lightcone_all=(CTL == "gauge"))
    VF, SF, bF, cF, DF = reduced(P, Mm, be, c, KP)
    VT, ST, bT, cT, DT = reduced(P, Mm, be, c, K)
    if CTL == "series":                     # the control: S^K's e^1 coefficient scaled by 1.01 (a wrong first order)
        ST = {m: p + REF.at_e(p, 1) * REF.G(Fr(1, 100)) for m, p in ST.items()}
    RV = {m: VF[m] - VT[m] for m in O}
    RS = {m: SF[m] - ST[m] for m in O}
    Rb = {k: bF[k] - bT[k] for k in E}
    Rc = {k: cF[k] - cT[k] for k in E}
    om = mp.mpf((W0 * WF).numerator) / (W0 * WF).denominator
    rows, bad, tops = [], 0, {}
    for L in Ls:
        if L not in recs:
            print(f"no closing record at ln n = {L}")
            return 2
        h = dict(recs[L]["hyp"])
        n, ep = mp.exp(L), mp.exp(-L)
        w6 = 6 if CTL == "weight" else 5
        worst = dict(V=0, S=0, b=0, c=0)
        res = []
        for (r, a) in points(L):
            xv = r * mp.expj(a)
            rho = (1 + r) ** 2 / n
            th = r / (1 + r)
            vV, vS, vb, vc = (evv(d, ep, xv, k) for d, k in ((RV, O), (RS, O), (Rb, E), (Rc, E)))
            VK, SK, bK, cK = (evv(d, ep, xv, k) for d, k in ((VT, O), (ST, O), (bT, E), (cT, E)))
            q = qop(ep, xv, om, VK, SK, bK, cK)
            rbh = vb - q * vS
            ratio = dict(V=l1(vV) / (h["V"] * rho ** w6), S=l1(vS) / (h["S"] * th * rho ** w6),
                         b=l1(rbh) / (h["b"] * th * rho ** w6), c=l1(vc) / (h["c"] * rho ** w6))
            for k in worst:
                worst[k] = max(worst[k], ratio[k])
            res.append((float(r), float(a), {k: float(v) for k, v in ratio.items()}))
            rows.append([L, float(r), float(a)] + [float(ratio[k]) for k in "VSbc"] + [float(l1(vb)) / float(h["b"] * th * rho ** w6)])
        tops[L] = {k: float(v) for k, v in worst.items()}
        print(f"ln n = {L}: {len(res)} points, largest |R|/bound: " + ", ".join(f"{k} {float(v):.3e}" for k, v in worst.items()), flush=True)
    if CTL == "hdiv":
        # h divided by twice the reciprocal of the smallest slack: the component with the smallest slack must exceed 1
        d = 2 / max(max(t.values()) for t in tops.values())
        bad = sum(1 for L in Ls for v in tops[L].values() if v * d > 1)
        print(f"control hdiv: h / {d:.3g}: {bad} component(s) exceed 1")
        return 1 if bad else 0
    over = sum(1 for L in Ls for v in tops[L].values() if v >= 1)
    if OPTS.get("csv"):
        with open(OPTS["csv"], "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["L0", "r", "arg", "ratio_V", "ratio_S", "ratio_b_hat", "ratio_c", "ratio_beta_full"])
            w.writerows(rows)
    print("ALL RATIOS BELOW 1" if not over else f"{over} component(s) at or above 1")
    return 1 if over else 0


if __name__ == "__main__":
    sys.exit(main())
