#!/usr/bin/env python3
"""Ball-arithmetic enclosure of f'(0) for a d = 3 self-similar wave-map profile, the one stored as f_1 (the threshold profile
of Bizon-Chmaj-Tabor, with one unstable mode). That the enclosed profile is f_1 is not proved; that it is not f_0 is.

Equation (solver/harmony/magnetism/wavemap_ss.py at d = 3): (1 - r^2) f'' + (2/r - 2r) f' - sin(2f)/r^2 = 0, that is
    (1 - r^2) (r^2 f')' = sin 2f          on 0 < r < 1,
f odd and analytic at r = 0 (f = a r + ...), f(1) = pi/2 and f analytic at r = 1 (f'(1) = b free). Unknowns (a, b);
f_0 = 2 arctan r has (a, b) = (2, 1). f_1 has a = 21.757..., b = -0.3057... (stored in notes/HARMONY.md).

First-order polynomial system (psi = r^2 f', s = sin 2f, c = cos 2f), with the cos/sin as unknown series so that every
equation is polynomial and every residual is a finite polynomial:
  centre r = 0, variable r:      r^2 f' = psi,   (1 - r^2) psi' = kap s,   s' = 2 c f',   c' = -2 s f',     f(0) = 0, f'(0) = a
  cone  r = 1, x = 1 - r, f = pi/2 + phi(x):  (1-x)^2 phi' = psi,   x (2-x) psi' = -kap s,   s' = 2 c phi',   c' = -2 s phi'
     with s = sin 2 phi, c = cos 2 phi, phi(0) = 0, phi'(0) = psi(0) = -b.   (kap = 1; --mutate=coef_kap sets 1.01.)
Both are regular singular points; the analytic solution has one free parameter at each (a, b).

WHAT THE CODE PROVES (ball arithmetic; `enclose` exits 0 only if every check holds):
 1. Each end has a Taylor polynomial P of degree NT (coefficients are balls over the parameter box, with a dual number d/dparam)
    and a tail h in the weighted Banach algebra l1_R (||g|| = sum |g_j| R^j, submultiplicative). The unknown series
    Y = P + h solves the polynomial system exactly iff h is a fixed point of T(h) = J[ ... ] (J = integration from 0), written
    out in the functions `contract_cone` and `contract_centre`. On the tail space (all components of degree > NT) T is a
    contraction of the ball of radius delta = 2 ||T(0)|| in the weighted norm ||h|| = ||h_phi|| + ||h_psi|| + th (||h_s|| + ||h_c||):
    ||T(0)|| is a sum of the norms of the residual polynomials E_i (their degrees from each one's threshold, NT or NT + 1 or
    NT + 2, up; the recursion makes the lower ones exactly zero as algebra, which `chk_thresholds` can only test loosely, each
    lower coefficient's ball containing 0, and the centre point's lower part tests tightly), the Lipschitz constant kappa <= 1/2 is
    assembled from the gains of J on degree >= NT (R/(NT+1)), the norms of the multipliers 1/(1-x)^2, 1/(2-x), 1/(1-r^2),
    1/r^2 and of the polynomials P_s, P_c, P_phi'. Hence the analytic solution with the parameter in the box exists, is
    Y = P + h on |x| < R, and |h(x)| <= ||h|| (|x|/R)^(NT+1).
 2. G(a, b) = (f_L - f_R, f_L' - f_R') at r_m, G = G0 + eps with G0 built from the polynomials and |eps_i| <= B_i. DG0 over the
    box by dual numbers. K(Z) = z_c - A G0(z_c) + (I - A DG0(Z)) (Z - z_c) + A [-B, B]^2 (A = DG0(z_c)^-1) in the INTERIOR of Z
    gives (Brouwer, G continuous) a zero of G in Z, and every zero of G in Z lies in K(Z).
 So: there is a solution of the ODE, analytic at 0 and 1 with f(1) = pi/2, whose f'(0) lies in the printed interval; every
 such solution with (f'(0), f'(1)) in the box has f'(0) in it.
WHAT IS NOT PROVED: that this zero is unique, among profiles or even in the box (eps is bounded, not differentiated, so the test
 gives existence and that every zero in Z lies in K(Z), not uniqueness); that it is THE profile f_1 (that needs its one unstable
 mode); anything about modes.
ASSUMED FACTS: python-flint 0.9.0 / FLINT ball arithmetic is correct; the equation as coded (cross-checked in `selftest`
 against sympy and against wavemap_ss.py, not inside `enclose`); the stored f_1'(0) is only compared with the result.
Checks inside `enclose` that can fail (each has a --mutate that fires it; see MUTATIONS): the evaluation points lie inside the norm
 radii; the lower coefficients of the residual polynomials contain 0 (box) and have weighted norm <= 1e-100 (centre point);
 kappa <= 1/2 at both ends; the measured tail of the 2 NT series, in the weighted norm and component by component, is <= delta
 and the refined component bounds; |G_2NT - G_NT| <= B at the centre; the measured ABSOLUTE tails at the evaluation points are
 <= their four bounds (this is the tight form of the B check: the signed difference is 25x below B); the measured gains of the
 linearised T (series products, truncated, so lower bounds of the true norms) are <= the claimed kappa entries (ratios 0.96-1.00,
 so a bound that is 10x too small fires); the identity T(h) = h for the measured tail (tests the formulas of T); planted Krawczyk on
 a toy map whose true zero lies ~|A| B from the centre of G0's zero, and with a displaced centre (fires k_noB, k_sign, k_pointJ even
 though the centre of the real problem is G0's zero); the dual-number columns of DG0 against difference quotients (fires dual_mul);
 Krawczyk closes;
 the stored f_1'(0), f_1'(1) (or f_0's 2 and 1) lie in K(Z). K(Z) inside Z bounds the width by the box's. The arithmetic-noise
 thresholds (1e-100, 1e-60) assume prec >= 400 bits (the default is 512); at 256 bits those two checks fail, the interval does not
 change. The identity check also passes a component whose defect is below 2^-(prec - 64), a tail under the working precision.

Commands (from the repository root):
    python3 solver/proof/wavemap_f1_enclose.py selftest [--quick]
    python3 solver/proof/wavemap_f1_enclose.py center  --out centre.json            # Newton centre (not rigorous)
    python3 solver/proof/wavemap_f1_enclose.py enclose --center centre.json         # the enclosure of f_1'(0)
    python3 solver/proof/wavemap_f1_enclose.py enclose --profile f0                 # planted: f_0 = 2 arctan r, (a, b) = (2, 1)
    ... enclose --center centre.json --displace 1e-12 --box 1e-10                   # displaced centre, must contain the zero
    ... enclose --center centre.json --rm 0.05 --rl 0.051 --rr 0.9515 --ntl 300 --ntr 1800   # another chart layout (width ~1e-39)
    ... enclose [--profile f0] --mutate NAME [--expect-fail]                        # see MUTATIONS
Exit status: 0 when the run does what it promises (with --expect-fail: 0 when the certificate fails as required), else 1.
"""
import argparse
import json
import os
import sys
import time
from fractions import Fraction

import flint
from flint import arb, arb_poly, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = set()
MUTATIONS = {
    "coef_kap": "the sin amplitude of the equation x 1.01 (both ends; the centre recursion then has no solution with f'(0) free: thresholds fail)",
    "coef_kap_cone": "the sin amplitude x 1.01 at the cone end only (recursion and residuals consistent; only the matching can notice)",
    "coef_w": "cone: (1-x)^2 -> (1-x)^2 + x^2/100 in the f' = psi/(1-x)^2 relation (recursion only)",
    "coef_ds": "cone recursion: psi_k = ((k-1) psi_{k-1} - s_k)/(2k) with (k-1) -> k",
    "coef_centre": "centre recursion: (k-1) psi_{k-1} -> k psi_{k-1}",
    "sign_b": "right parameter b: psi(0) = +b instead of -b",
    "pi_over_3": "f(1) = pi/3 instead of pi/2",
    "gain_x01": "gain of J on the tail (R/(NT+1) and 1/(NT+1)) x 0.1",
    "enorm_x01": "norms of the residual polynomials E_i x 0.1",
    "lip_x01": "Lipschitz entries (Lambda, N_c, N_s) x 0.1",
    "delta_x01": "delta = 0.2 ||T(0)|| instead of 2 ||T(0)||",
    "wnorm_x01": "multiplier norm omega_W = 1/(1-R)^2 x 0.1",
    "vnorm_x01": "multiplier norm omega_V x 0.1",
    "b_x01": "B (the evaluation error bound) x 0.1",
    "skip_thr": "residual E_i norm sums from NT+2 instead of the threshold (drops the first term)",
    "k_noB": "Krawczyk: A [-B, B] dropped",
    "k_pointJ": "Krawczyk: DG0 at the centre point instead of over Z",
    "k_sign": "Krawczyk: z_c + A G0(z_c) instead of z_c - A G0(z_c)",
    "eval_outside": "matching point moved outside the norm radius (R_L = r_m/2)",
    "dual_mul": "dual-number product rule d(xy) = x dy + 0.9 y dx",
    "tmap_x": "fixed-point probe only: factor 2 -> 1.9 in the s-row of T (a wrong formula of T)",
}


def mut(name):
    return name in MUT


def sc(name):
    """factor of a mutated bound: 0.1 when the mutation is on"""
    return arb(1) / 10 if name in MUT else arb(1)


def ar(x):
    if isinstance(x, arb):
        return x
    if isinstance(x, Fraction):
        return arb(x.numerator) / x.denominator
    return arb(x)


def up(x):
    return x.abs_upper()


def ipow(x, n):
    """x^n for an int n >= 0 by repeated multiplication (a ball)"""
    r = arb(1)
    for _ in range(n):
        r = r * x
    return r


# ---------------------------------------------------------------------------------------------------------------------
# dual numbers (value, d/dparameter)


class D:
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v = v if isinstance(v, arb) else arb(v)
        self.d = arb(0) if d is None else (d if isinstance(d, arb) else arb(d))

    def __add__(s, o):
        if isinstance(o, D):
            return D(s.v + o.v, s.d + o.d)
        return D(s.v + o, s.d)
    __radd__ = __add__

    def __sub__(s, o):
        if isinstance(o, D):
            return D(s.v - o.v, s.d - o.d)
        return D(s.v - o, s.d)

    def __rsub__(s, o):
        return D(o - s.v, -s.d)

    def __neg__(s):
        return D(-s.v, -s.d)

    def __mul__(s, o):
        if isinstance(o, D):
            if "dual_mul" in MUT:
                return D(s.v * o.v, s.v * o.d + s.d * o.v * arb("0.9"))
            return D(s.v * o.v, s.v * o.d + s.d * o.v)
        return D(s.v * o, s.d * o)
    __rmul__ = __mul__

    def __truediv__(s, o):
        return D(s.v / o, s.d / o)


def val(x):
    return x.v if isinstance(x, D) else x


def tan(x):
    return x.d if isinstance(x, D) else arb(0)


# ---------------------------------------------------------------------------------------------------------------------
# series: the exact formal solutions of the two polynomial systems


def kappa_sin():
    return arb(101) / 100 if "coef_kap" in MUT else arb(1)


def kappa_cone():
    """sin amplitude of the cone system (--mutate=coef_kap_cone changes the equation at the cone end only, consistently in the
    recursion and in the residuals, so only the matching can notice)"""
    return arb(101) / 100 if ("coef_kap" in MUT or "coef_kap_cone" in MUT) else arb(1)


def kappa_centre():
    return kappa_sin()


def cone_series(p, NT):
    """phi, psi, s, c up to degree NT in x = 1 - r; p = psi(0) = phi'(0) = -b (arb or D)."""
    zero = p * 0
    one = zero + 1
    kap = kappa_cone()
    phi, psi, s, c = [zero], [p], [zero], [one]
    jphi = [zero]                       # 2 j phi_j
    wmut = [arb(1), arb(2)]
    for m in range(2, NT + 1):
        wmut.append(2 * wmut[m - 1] - arb(101) / 100 * wmut[m - 2])
    for k in range(1, NT + 1):
        if "coef_w" in MUT:             # W = 1/(1 - 2x + 1.01 x^2) in place of 1/(1-x)^2 (recursion only)
            acc = zero
            for j in range(k):
                acc = acc + psi[j] * wmut[k - 1 - j]
        else:
            acc = zero
            for j in range(k):
                acc = acc + psi[j] * (k - j)
        pk = acc / k
        phi.append(pk)
        jphi.append(pk * (2 * k))
        sk = zero
        for j in range(1, k + 1):
            sk = sk + jphi[j] * c[k - j]
        s.append(sk / k)
        ck = zero
        for j in range(1, k + 1):
            ck = ck + jphi[j] * s[k - j]
        c.append(-(ck / k))
        km = k if "coef_ds" in MUT else k - 1
        psi.append((psi[k - 1] * km - s[k] * kap) / (2 * k))
    return phi, psi, s, c


def centre_series(a, NT):
    """f, psi, s, c up to degree NT in r (psi up to NT + 1); a = f'(0) (arb or D)."""
    zero = a * 0
    one = zero + 1
    kap = kappa_centre()
    f = [zero, a] + [zero] * (NT - 1)
    psi = [zero, zero, a] + [zero] * (NT - 1)       # psi_{k+1} = k f_k
    s = [zero, a * 2] + [zero] * (NT - 1)
    c = [one, zero] + [zero] * (NT - 1)
    jf = [zero, a * 2] + [zero] * (NT - 1)          # 2 j f_j
    # c_1 = 0; c_2 and on need f_1 only at first
    for k in range(2, NT + 1):
        shat = zero
        for j in range(1, k):
            shat = shat + jf[j] * c[k - j]
        shat = shat / k
        km = k if "coef_centre" in MUT else k - 1
        fk = (psi[k - 1] * km + shat * kap) / (k * (k + 1) - 2 * kap)
        f[k] = fk
        psi[k + 1] = fk * k
        jf[k] = fk * (2 * k)
        s[k] = shat + fk * 2
        ck = zero
        for j in range(1, k + 1):
            ck = ck + jf[j] * s[k - j]
        c[k] = -(ck / k)
    return f, psi, s, c


def horner(cf, x):
    """sum cf[k] x^k and sum k cf[k] x^(k-1); cf: arb or D coefficients, x an arb (exact point)"""
    n = len(cf)
    v = cf[n - 1]
    for k in range(n - 2, -1, -1):
        v = v * x + cf[k]
    d = cf[n - 1] * (n - 1)
    for k in range(n - 2, 0, -1):
        d = d * x + cf[k] * k
    return v, d


def pi2():
    return arb.pi() / 3 if "pi_over_3" in MUT else arb.pi() / 2


def match_values(cL, cR, rm, xm):
    """(f_L, f_L', f_R, f_R') at r_m = rm, x_m = 1 - rm from the Taylor coefficients"""
    fl, flp = horner(cL, rm)
    ph, php = horner(cR, xm)
    return fl, flp, ph + pi2(), -php


# ---------------------------------------------------------------------------------------------------------------------
# polynomial helpers (values only)


def poly(cs):
    return arb_poly([val(c) for c in cs])


def coeffs(p, n):
    cs = p.coeffs()
    return cs + [arb(0)] * (n - len(cs))


def l1(cs, R, lo=0):
    """upper bound of sum_{j >= lo} |c_j| R^j"""
    tot = arb(0)
    Rp = ipow(R, lo)
    for j in range(lo, len(cs)):
        tot = tot + up(cs[j]) * Rp
        Rp = Rp * R
    return tot.upper()


def contains0(x):
    return bool(x.contains(0))


# ---------------------------------------------------------------------------------------------------------------------
# residual polynomials and the contraction constants


def residuals_cone(cs, NT):
    """E1..E4 of the cleared cone system for the degree-NT polynomials (finite polynomials); thr = lowest degree where the
    exact recursion leaves a nonzero coefficient."""
    kap = kappa_cone()
    Pphi, Ppsi, Ps, Pc = (poly(x) for x in cs)
    dphi = Pphi.derivative()
    E1 = arb_poly([1, -2, 1]) * dphi - Ppsi
    E2 = arb_poly([0, 2, -1]) * Ppsi.derivative() + Ps * kap
    E3 = Ps.derivative() - Pc * dphi * 2
    E4 = Pc.derivative() + Ps * dphi * 2
    return dict(E=[E1, E2, E3, E4], thr=[NT, NT + 1, NT, NT], Ps=Ps, Pc=Pc, dphi=dphi, Pphi=Pphi, Ppsi=Ppsi)


def residuals_centre(cs, NT):
    """E1 = r^2 f' - psi, E2 = (1-r^2) psi' - kap s, E3 = s' - 2 c f', E4 = c' + 2 s f' for the polynomials (f, s, c of degree NT,
    psi of degree NT + 1)."""
    kap = kappa_centre()
    Pf, Ppsi, Ps, Pc = (poly(x) for x in cs)
    df = Pf.derivative()
    E1 = arb_poly([0, 0, 1]) * df - Ppsi
    E2 = arb_poly([1, 0, -1]) * Ppsi.derivative() - Ps * kap
    E3 = Ps.derivative() - Pc * df * 2
    E4 = Pc.derivative() + Ps * df * 2
    return dict(E=[E1, E2, E3, E4], thr=[NT + 2, NT + 1, NT, NT], Ps=Ps, Pc=Pc, df=df, Pf=Pf, Ppsi=Ppsi)


def chk_thresholds(res, NT):
    """each coefficient of E_i below its threshold contains 0 (the recursion solves the equation exactly there)"""
    worst = arb(0)
    for E, thr in zip(res["E"], res["thr"]):
        cs = E.coeffs()
        for j in range(min(thr, len(cs))):
            if not contains0(cs[j]):
                return False, cs[j]
            worst = max_up(worst, up(cs[j]))
    return True, worst


def max_up(a, b):
    ua, ub = a.upper(), b.upper()
    return ua if ua > ub else ub


def enorms(res, R):
    out = []
    for E, thr in zip(res["E"], res["thr"]):
        lo = thr + 1 if "skip_thr" in MUT else thr
        out.append(l1(E.coeffs(), R, lo) * sc("enorm_x01"))
    return out


def contract_cone(cs, R, NT, th, res=None):
    """Contraction of T on the tail space (all components of degree > NT) for the cone system, weights (1, 1, th, th) on
    (phi, psi, s, c). Returns a dict of the constants and `closes`."""
    res = res or residuals_cone(cs, NT)
    kap = kappa_cone()
    e1, e2, e3, e4 = enorms(res, R)
    nc, ns, nd = l1(res["Pc"].coeffs(), R), l1(res["Ps"].coeffs(), R), l1(res["dphi"].coeffs(), R)
    gJ = R / (NT + 1) * sc("gain_x01")
    gJx = arb(1) / (NT + 1) * sc("gain_x01")
    wW = arb(1) / ((1 - R) * (1 - R)) * sc("wnorm_x01")
    wV = arb(1) / (2 - R) * sc("vnorm_x01")
    t_phi = gJ * wW * e1
    t_psi = gJx * wV * e2
    t_s = gJ * (2 * nc * wW * e1 + e3)
    t_c = gJ * (2 * ns * wW * e1 + e4)
    eps0 = (t_phi + t_psi + th * (t_s + t_c)).upper()
    delta = (2 * eps0 * sc("delta_x01")).upper()
    Nc = (nc + delta / th) * sc("lip_x01")
    Ns = (ns + delta / th) * sc("lip_x01")
    Lam = (wW * (delta + e1) + nd) * sc("lip_x01")
    k_psi = gJ * wW * (1 + 2 * th * (Nc + Ns))
    k_s = gJx * wV * kap / th + 2 * gJ * Lam
    k_c = 2 * gJ * Lam
    kappa = max_up(max_up(k_psi, k_s), k_c)
    closes = bool(delta.is_finite()) and bool(kappa <= arb(1) / 2)
    out = dict(kind="cone", NT=NT, R=R, th=th, e=[e1, e2, e3, e4], nc=nc, ns=ns, nd=nd, gJ=gJ, gJx=gJx, wW=wW, wV=wV,
                eps0=eps0, delta=delta, kappa=kappa, k_psi=k_psi, k_s=k_s, k_c=k_c, closes=closes, res=res,
                t=[t_phi, t_psi, t_s, t_c])
    out["comp"] = refine_cone(out) if closes else None
    return out


def contract_centre(cs, R, NT, th, res=None):
    """Same for the centre system; the unknown tail is (psi, s, c) and f = J[psi/r^2] is derived (weights (1, th, th))."""
    res = res or residuals_centre(cs, NT)
    kap = kappa_centre()
    e1, e2, e3, e4 = enorms(res, R)       # e1 is the norm of E1 (degrees > NT + 1 only: zero identically)
    nc, ns, nd = l1(res["Pc"].coeffs(), R), l1(res["Ps"].coeffs(), R), l1(res["df"].coeffs(), R)
    gJ = R / (NT + 1) * sc("gain_x01")
    gP = R / (NT + 2) * sc("gain_x01")
    wV = arb(1) / (1 - R * R) * sc("vnorm_x01")
    iR2 = arb(1) / (R * R) * sc("wnorm_x01")
    t_psi = gP * wV * e2
    t_s = gJ * e3
    t_c = gJ * e4
    eps0 = (t_psi + th * (t_s + t_c)).upper()
    delta = (2 * eps0 * sc("delta_x01")).upper()
    Nc = (nc + delta / th) * sc("lip_x01")
    Ns = (ns + delta / th) * sc("lip_x01")
    Lam = (delta * iR2 + nd) * sc("lip_x01")
    k_psi = gJ * 2 * iR2 * th * (Nc + Ns)
    k_s = gP * wV * kap / th + 2 * gJ * Lam
    k_c = 2 * gJ * Lam
    kappa = max_up(max_up(k_psi, k_s), k_c)
    closes = bool(delta.is_finite()) and bool(kappa <= arb(1) / 2)
    out = dict(kind="centre", NT=NT, R=R, th=th, e=[e1, e2, e3, e4], nc=nc, ns=ns, nd=nd, gJ=gJ, gP=gP, wV=wV, iR2=iR2,
                eps0=eps0, delta=delta, kappa=kappa, k_psi=k_psi, k_s=k_s, k_c=k_c, closes=closes, res=res,
                t=[t_psi, t_s, t_c])
    out["comp"] = refine_centre(out) if closes else None
    return out


def refine_cone(b):
    """Component norm bounds of the fixed point h = T(h) from x_i <= t_i + sum_j M_ij x_j (M >= 0), iterated from the proven
    bounds (||h_phi||, ||h_psi|| <= delta, ||h_s||, ||h_c|| <= delta/th); each iterate is again an upper bound."""
    th, d = b["th"], b["delta"]
    kap = kappa_cone()
    e1 = b["e"][0]
    gJ, gJx, wW, wV, nc, ns, nd = b["gJ"], b["gJx"], b["wW"], b["wV"], b["nc"], b["ns"], b["nd"]
    t_phi, t_psi, t_s, t_c = (x / 1 for x in b["t"])
    lip = sc("lip_x01")
    x = [d, d, d / th, d / th]                       # phi, psi, s, c
    for _ in range(40):
        phi = t_phi + gJ * wW * x[1]
        psi = t_psi + gJx * wV * kap * x[2]
        s_ = t_s + gJ * (2 * (nc + x[3] * lip) * wW * x[1] + 2 * x[3] * (nd + wW * e1) * lip)
        c_ = t_c + gJ * (2 * (ns + x[2] * lip) * wW * x[1] + 2 * x[2] * (nd + wW * e1) * lip)
        new = [phi, psi, s_, c_]
        x = [min_up(a, b_) for a, b_ in zip(x, new)]
    return [v.upper() for v in x]


def refine_centre(b):
    th, d = b["th"], b["delta"]
    kap = kappa_centre()
    gJ, gP, wV, iR2, nc, ns, nd = b["gJ"], b["gP"], b["wV"], b["iR2"], b["nc"], b["ns"], b["nd"]
    t_psi, t_s, t_c = b["t"]
    lip = sc("lip_x01")
    x = [d, d / th, d / th]                          # psi, s, c
    for _ in range(40):
        psi = t_psi + gP * wV * kap * x[1]
        s_ = t_s + gJ * (2 * (nc + x[2] * lip) * iR2 * x[0] + 2 * x[2] * nd * lip)
        c_ = t_c + gJ * (2 * (ns + x[1] * lip) * iR2 * x[0] + 2 * x[1] * nd * lip)
        x = [min_up(a, b_) for a, b_ in zip(x, [psi, s_, c_])]
    return [v.upper() for v in x]


def min_up(a, b):
    ua, ub = a.upper(), b.upper()
    return ua if ua < ub else ub


def best_contraction(fn, cs, R, NT):
    """the weight th = 2^-k with the smallest delta among those that close (else the smallest kappa)"""
    res = (residuals_cone if fn is contract_cone else residuals_centre)(cs, NT)
    best = None
    for k in range(-2, 24):
        th = arb(1) / ipow(arb(2), k) if k >= 0 else ipow(arb(2), -k)
        b = fn(cs, R, NT, th, res)
        key = (0, float(b["delta"].mid())) if b["closes"] else (1, float(b["kappa"].mid()))
        if best is None or key < best[0]:
            best = (key, b)
    return best[1]


def tail_cone(b, x):
    """bounds of |h_phi(x)| and |h_phi'(x)| for 0 <= x <= R (x an exact arb); h_phi' = W (h_psi - E1) has degree >= NT"""
    R, NT = b["R"], b["NT"]
    xphi, xpsi = b["comp"][0], b["comp"][1]
    q = x / R
    qn = ipow(q, NT)
    return (xphi * qn * q).upper(), (b["wW"] * (xpsi + b["e"][0]) * qn).upper()


def tail_centre(b, x):
    """|h_f(x)| and |h_f'(x)|; h_f = J[h_psi / r^2] (norm <= ||h_psi|| / (R (NT+1))), h_f' = h_psi / r^2 has degree >= NT"""
    R, NT = b["R"], b["NT"]
    xpsi = b["comp"][0]
    q = x / R
    qn = ipow(q, NT)
    return (xpsi / (R * (NT + 1)) * qn * q).upper(), (xpsi * b["iR2"] * qn).upper()


# ---------------------------------------------------------------------------------------------------------------------
# the matching function, Krawczyk and the drivers

# stored f_1 data at d = 3 (notes/HARMONY.md; solver/harmony/magnetism/data/wavemap_lambda1.csv has the first 30 digits)
STORED_A = "21.75741418187837883369727765489414698471872536097"
STORED_B = "-0.3056644114068017044322596126043921229565123056072"

PROFILES = {
    "f1": dict(rm=Fraction(62, 1000), RL=Fraction(63, 1000), NTL=400, RR=Fraction(9395, 10000), NTR=1300, prec=512,
               box="1e-33"),
    "f0": dict(rm=Fraction(1, 2), RL=Fraction(11, 20), NTL=150, RR=Fraction(11, 20), NTR=150, prec=512, box="1e-30"),
}


def side_values(prm, a, b, NTL=None, NTR=None):
    """G0 (value, and the two columns of the Jacobian) from the polynomials, a and b arbs (a point or a box).
    Returns (G, cols, series) with G = [G1, G2] (arbs), cols = [(dG1/da, dG2/da), (dG1/db, dG2/db)]."""
    NTL = NTL or prm["NTL"]
    NTR = NTR or prm["NTR"]
    rm = ar(prm["rm"])
    xm = 1 - rm
    pb = -1 if "sign_b" not in MUT else 1
    cL = centre_series(D(a, 1), NTL)
    cR = cone_series(D(b * pb, pb), NTR)
    fl, flp, fr, frp = match_values(cL[0], cR[0], rm, xm)
    G = [fl.v - fr.v, flp.v - frp.v]
    cols = [(fl.d, flp.d), (-fr.d, -frp.d)]
    return G, cols, (cL, cR)


def mat_inv(J):
    det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
    return [[J[1][1] / det, -J[0][1] / det], [-J[1][0] / det, J[0][0] / det]], det


def mat_vec(A, v):
    return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]


def krawczyk(zc, Z, Gc, Jc, JZ, B):
    """K(Z) = z_c - A G0(z_c) + (I - A DG0(Z)) (Z - z_c) + A [-B, B]; JZ[i][j] = dG_i/dz_j over Z"""
    A, det = mat_inv(Jc)
    if "k_pointJ" in MUT:
        JZ = Jc
    M = [[(1 if i == j else 0) - (A[i][0] * JZ[0][j] + A[i][1] * JZ[1][j]) for j in range(2)] for i in range(2)]
    dz = [Z[0] - zc[0], Z[1] - zc[1]]
    Bv = [arb(0, B[0]), arb(0, B[1])]
    if "k_noB" in MUT:
        Bv = [arb(0), arb(0)]
    AG = mat_vec(A, Gc)
    sgn = 1 if "k_sign" in MUT else -1
    Md = mat_vec(M, dz)
    AB = mat_vec(A, Bv)
    return [zc[i] + sgn * AG[i] + Md[i] + AB[i] for i in range(2)], A, det


def inside(k, Z):
    return bool(k.upper() < Z.upper()) and bool(k.lower() > Z.lower())


def exact(y):
    m, e = y.mid().man_exp()
    return Fraction(int(m)) * (Fraction(2) ** int(e))


def outward(x, d):
    """decimal strings (lo, hi) of the ball x rounded outward to d digits after the point"""
    lo, hi = exact(x.lower()), exact(x.upper())
    scl = 1
    for _ in range(d):
        scl *= 10
    flo = (lo * scl).__floor__()
    fhi = -((-hi * scl).__floor__())

    def fmt(n):
        sign = "-" if n < 0 else ""
        n = abs(n)
        ip, fp = divmod(n, scl)
        return f"{sign}{ip}.{str(fp).zfill(d)}"
    return fmt(flo), fmt(fhi)


def dec_to_arb(s, prec_bits=None):
    """exact-midpoint arb of a decimal string (the rounding of the string to the working precision is the midpoint)"""
    return arb(s).mid()


def measured_tail(cs, kind, R, NT, th):
    """weighted norm of the part of the 2NT series in degrees NT+1..2NT (the measured tail of the true solution)"""
    if kind == "cone":
        lo = [NT + 1] * 4
        w = [1, 1, th, th]
    else:
        lo = [NT + 1, NT + 2, NT + 1, NT + 1]            # f, psi, s, c
        w = [0, 1, th, th]
    tot = arb(0)
    parts = []
    for comp, l0, wt in zip(cs, lo, w):
        n = l1([val(x) for x in comp], R, l0)
        parts.append(n)
        tot = tot + n * wt
    return tot.upper(), parts


def toy_krawczyk(displace, w, B, plant):
    """Planted Krawczyk check on a map with a known zero: G0(z) = (z1^2 - 2 z2, z2 - 3) (zero (sqrt 6, 3)), the true map is
    G = G0 + eps with the constant eps = plant * (B, -B), |eps_i| <= B, whose zero is known in closed form (it lies about |A| B
    from the zero of G0). The centre is the zero of G0 moved by `displace`. Returns (K closes, K contains the zero of G)."""
    old = ctx.prec
    ctx.prec = 256
    B = arb(B)
    e0, e1 = B * plant, -B * plant
    z2s = 3 - e1
    z1s = (2 * z2s - e0).sqrt()
    z0 = [arb(6).sqrt(), arb(3)]
    d = arb(displace)
    zc = [(z0[0] + d).mid(), (z0[1] - d / 3).mid()]
    Gc = [zc[0] * zc[0] - 2 * zc[1], zc[1] - 3]
    Jc = [[2 * zc[0], arb(-2)], [arb(0), arb(1)]]
    Z = [arb(zc[0], arb(w)), arb(zc[1], arb(w))]
    JZ = [[2 * Z[0], arb(-2)], [arb(0), arb(1)]]
    K, A, det = krawczyk(zc, Z, Gc, Jc, JZ, [B, B])
    closed = inside(K[0], Z[0]) and inside(K[1], Z[1])
    contains = bool(K[0].contains(z1s)) and bool(K[1].contains(z2s))
    ctx.prec = old
    return closed, contains


def dual_vs_difference(prm, a, b, NTL, NTR):
    """largest relative difference between the dual-number columns of DG0 and one-sided difference quotients (step 1e-40)"""
    h = arb("1e-40")
    G0, cols, _ = side_values(prm, a, b, NTL, NTR)
    Ga = point_values_pair(prm, a + h, b, NTL, NTR)
    Gb = point_values_pair(prm, a, b + h, NTL, NTR)
    worst = arb(0)
    for j, Gj in enumerate((Ga, Gb)):
        for i in range(2):
            q = (Gj[i] - G0[i]) / h
            worst = max_up(worst, up(q - cols[j][i]) / up(cols[j][i]))
    return worst


def point_values_pair(prm, a, b, NTL, NTR):
    """G0 at a point (values only)"""
    rm = ar(prm["rm"])
    xm = 1 - rm
    cL = centre_series(a, NTL)
    cR = cone_series(-b, NTR) if "sign_b" not in MUT else cone_series(b, NTR)
    fl, flp, fr, frp = match_values(cL[0], cR[0], rm, xm)
    return [fl - fr, flp - frp]


def abs_tail(cf, x, lo, hi):
    """sum_{lo <= j <= hi} |c_j| x^j and sum j |c_j| x^(j-1) (measured absolute tail of a series at the point x)"""
    v = arb(0)
    d = arb(0)
    xp = ipow(x, lo)
    for j in range(lo, hi + 1):
        a = up(val(cf[j]))
        v = v + a * xp
        d = d + a * j * xp / x
        xp = xp * x
    return v.upper(), d.upper()


def pnorm(p, R):
    return l1(p.coeffs(), R)


def probe_cone(b, DEG):
    """norms of the response of the linearisation of T at h = 0 to the monomials x^(NT+1) in psi, s, c, from series products
    truncated at degree DEG (a lower bound of the true norms); returns the three measured entries to set against
    k_psi, k_s, k_c"""
    NT, R, th = b["NT"], b["R"], b["th"]
    res = b["res"]
    kap = kappa_cone()
    Wp = arb_poly([m + 1 for m in range(DEG)])
    Vp = arb_poly([arb(1) / ipow(arb(2), m + 1) for m in range(DEG)])
    e = arb_poly([0] * (NT + 1) + [1])
    en = ipow(R, NT + 1)
    tr = lambda p: p.truncate(DEG)
    We = tr(Wp * e)
    m_psi = (pnorm((We).integral(), R) + th * (pnorm(tr(res["Pc"] * We * 2).integral(), R)
                                               + pnorm(tr(res["Ps"] * We * 2).integral(), R))) / en
    WE1 = tr(Wp * res["E"][0])
    lin = res["dphi"] - WE1                              # d/dh_s of T_c is -2 lin, d/dh_c of T_s is +2 lin
    ve = tr(Vp * e)
    r_psi = pnorm(ve.right_shift(1).integral(), R) * kap
    m_s = (r_psi + th * pnorm(tr(e * lin * 2).integral(), R)) / (th * en)
    m_c = th * pnorm(tr(e * lin * 2).integral(), R) / (th * en)
    return [m_psi, m_s, m_c]


def probe_centre(b, DEG):
    NT, R, th = b["NT"], b["R"], b["th"]
    res = b["res"]
    kap = kappa_centre()
    Vp = arb_poly([1 if m % 2 == 0 else 0 for m in range(DEG)])
    tr = lambda p: p.truncate(DEG)
    ep = arb_poly([0] * (NT + 2) + [1])
    ep2 = ep.right_shift(2)                              # h_psi / r^2
    m_psi = th * (pnorm(tr(res["Pc"] * ep2 * 2).integral(), R) + pnorm(tr(res["Ps"] * ep2 * 2).integral(), R)) / ipow(R, NT + 2)
    es = arb_poly([0] * (NT + 1) + [1])
    en = ipow(R, NT + 1)
    m_s = (pnorm(tr(Vp * es).integral(), R) * kap + th * pnorm(tr(es * res["df"] * 2).integral(), R)) / (th * en)
    m_c = pnorm(tr(es * res["df"] * 2).integral(), R) / en
    return [m_psi, m_s, m_c]


def tailpoly(cs2, lo):
    """the coefficients of degree >= lo of a series, as a polynomial (the measured tail)"""
    return arb_poly([arb(0) if j < lo else val(c) for j, c in enumerate(cs2)])


def fixed_point_cone(cs_nt, cs_2nt, R, NT):
    """T(h) - h for h = the measured tail (series of length 2 NT minus its degree-NT part), by series products. For the exact
    formal solution the identity h = T(h) holds in every coefficient up to degree 2 NT, so this tests the formulas of T
    (signs, factors, which terms) and not a bound. Returns the (|T(h) - h|, |h|) norms of the four components."""
    kap = kappa_cone()
    n = 2 * NT + 2
    res = residuals_cone(cs_nt, NT)
    E1, E2, E3, E4 = res["E"]
    Pc, Ps, dphi = res["Pc"], res["Ps"], res["dphi"]
    hphi, hpsi, hs, hc = [tailpoly(c, NT + 1) for c in cs_2nt]
    Wp = arb_poly([m + 1 for m in range(n)])
    Vp = arb_poly([arb(1) / ipow(arb(2), m + 1) for m in range(n)])
    Wd = (Wp * (hpsi - E1)).truncate(n)
    f2 = arb(19) / 10 if "tmap_x" in MUT else arb(2)               # control: a wrong factor in the s-row of T
    Tphi = Wd.integral()
    Tpsi = -(((Vp * (hs * kap + E2)).truncate(n)).right_shift(1)).integral()
    Ts = (((Pc + hc) * Wd * f2).truncate(n) + (hc * dphi * 2).truncate(n) - E3).integral()
    Tc = (-((Ps + hs) * Wd * 2).truncate(n) - (hs * dphi * 2).truncate(n) - E4).integral()
    return _fp_norms((Tphi, Tpsi, Ts, Tc), (hphi, hpsi, hs, hc), R, NT)


def fixed_point_centre(cs_nt, cs_2nt, R, NT):
    kap = kappa_centre()
    n = 2 * NT + 4
    res = residuals_centre(cs_nt, NT)
    E1, E2, E3, E4 = res["E"]
    Pc, Ps, df = res["Pc"], res["Ps"], res["df"]
    hf, hpsi, hs, hc = [tailpoly(c, lo) for c, lo in zip(cs_2nt, [NT + 1, NT + 2, NT + 1, NT + 1])]
    Vp = arb_poly([1 if m % 2 == 0 else 0 for m in range(n)])
    hf1 = hpsi.right_shift(2)                                        # h_f' = h_psi / r^2
    f2 = arb(19) / 10 if "tmap_x" in MUT else arb(2)
    Tf = hf1.integral()
    Tpsi = ((Vp * (hs * kap - E2)).truncate(n)).integral()
    Ts = (((Pc + hc) * hf1 * f2).truncate(n) + (hc * df * 2).truncate(n) - E3).integral()
    Tc = (-((Ps + hs) * hf1 * 2).truncate(n) - (hs * df * 2).truncate(n) - E4).integral()
    return _fp_norms((Tf, Tpsi, Ts, Tc), (hf, hpsi, hs, hc), R, NT)


def _fp_norms(Ts_, hs_, R, NT):
    out = []
    for T, h in zip(Ts_, hs_):
        d = T - h
        out.append((l1(d.coeffs()[:2 * NT + 1], R), l1(h.coeffs()[:2 * NT + 1], R)))
    return out


def run_enclose(a):
    prm = dict(PROFILES[a.profile])
    if a.rm:
        prm["rm"] = Fraction(a.rm)
    if a.rl:
        prm["RL"] = Fraction(a.rl)
    if a.rr:
        prm["RR"] = Fraction(a.rr)
    if a.ntl:
        prm["NTL"] = a.ntl
    if a.ntr:
        prm["NTR"] = a.ntr
    ctx.prec = a.prec or prm["prec"]
    t0 = time.time()
    checks = []

    def say(msg):
        print(f"[{time.time() - t0:5.0f} s] {msg}", flush=True)

    def check(name, ok, detail=""):
        checks.append((name, bool(ok)))
        say(f"{'ok  ' if ok else 'FAIL'} {name}{': ' + detail if detail else ''}")
        return bool(ok)

    say(f"python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}; profile {a.profile}; NT {prm['NTL']}/{prm['NTR']}; prec {ctx.prec}; "
        f"mutations {sorted(MUT)}")
    rm = ar(prm["rm"])
    xm = 1 - rm
    RL, RR = ar(prm["RL"]), ar(prm["RR"])
    if "eval_outside" in MUT:
        RL = rm / 2
    NTL, NTR = prm["NTL"], prm["NTR"]
    if a.profile == "f0":
        zc = [arb(2), arb(1)]
        known = [arb(2), arb(1)]
    else:
        cen = json.load(open(a.center))
        zc = [dec_to_arb(cen["a"]), dec_to_arb(cen["b"])]
        known = [arb(STORED_A), arb(STORED_B)]
    if a.displace != "0":
        dd = arb(a.displace)
        zc = [(zc[0] + dd).mid(), (zc[1] + dd / 10).mid()]
        say(f"centre displaced by {a.displace} (b by a tenth)")
    w = arb(a.box or prm["box"])
    check("evaluation points inside the norm radii", bool(0 < rm) and bool(rm < RL) and bool(RL < 1) and bool(0 < xm)
          and bool(xm < RR) and bool(RR < 1),
          f"r_m {rm.str(5, radius=False)} < R_L {RL.str(5, radius=False)}, x_m {xm.str(5, radius=False)} < R_R {RR.str(5, radius=False)} < 1")
    # ---- centre point
    Gc, colsc, _ = side_values(prm, zc[0], zc[1])
    Jc = [[colsc[0][0], colsc[1][0]], [colsc[0][1], colsc[1][1]]]
    say(f"G0(z_c) = ({Gc[0].str(3)}, {Gc[1].str(3)}); det DG0 = {mat_inv(Jc)[1].str(5)}")
    # ---- box: series with ball parameters, contraction, bounds
    Z = [arb(zc[0], w), arb(zc[1], w)]
    GZ, colsZ, (cL, cR) = side_values(prm, Z[0], Z[1])
    JZ = [[colsZ[0][0], colsZ[1][0]], [colsZ[0][1], colsZ[1][1]]]
    cLv = [[val(x) for x in comp] for comp in cL]
    cRv = [[val(x) for x in comp] for comp in cR]
    bl = best_contraction(contract_centre, cLv, RL, NTL)
    br = best_contraction(contract_cone, cRv, RR, NTR)
    ok_thr_l, _ = chk_thresholds(bl["res"], NTL)
    ok_thr_r, _ = chk_thresholds(br["res"], NTR)
    check("recursion residuals vanish below the thresholds (centre, cone)", ok_thr_l and ok_thr_r)
    for nm, b_ in (("centre", bl), ("cone", br)):
        say(f"{nm}: theta {b_['th'].str(3, radius=False)} E_norms {[x.str(2) for x in b_['e']]} eps0 {b_['eps0'].str(3)} "
            f"delta {b_['delta'].str(3)} kappa {b_['kappa'].str(3)} (k_psi {b_['k_psi'].str(2)}, k_s {b_['k_s'].str(2)}, k_c {b_['k_c'].str(2)})")
    if not check("contraction closes at both ends (kappa <= 1/2)", bl["closes"] and br["closes"]):
        return finish(a, False)
    tfl, tfpl = tail_centre(bl, rm)
    tfr, tfpr = tail_cone(br, xm)
    B = [((tfl + tfr) * sc("b_x01")).upper(), ((tfpl + tfpr) * sc("b_x01")).upper()]
    say(f"tail at the matching point: left (f {tfl.str(3)}, f' {tfpl.str(3)}), right (phi {tfr.str(3)}, phi' {tfpr.str(3)}); B = ({B[0].str(3)}, {B[1].str(3)})")
    # ---- measured checks at the centre point (series of length 2 NT)
    pb = -1 if "sign_b" not in MUT else 1
    cL2 = centre_series(zc[0], 2 * NTL)
    cR2 = cone_series(zc[1] * pb, 2 * NTR)
    mL, partsL = measured_tail(cL2, "centre", RL, NTL, bl["th"])
    mR, partsR = measured_tail(cR2, "cone", RR, NTR, br["th"])
    check("measured tail (degrees NT+1..2NT) <= delta (centre)", bool(mL <= bl["delta"]), f"{mL.str(3)} <= {bl['delta'].str(3)}; ratio {(mL / bl['delta']).str(3, radius=False)}")
    check("measured tail (degrees NT+1..2NT) <= delta (cone)", bool(mR <= br["delta"]), f"{mR.str(3)} <= {br['delta'].str(3)}; ratio {(mR / br['delta']).str(3, radius=False)}")
    # each component of the measured tail against its refined bound
    cl = [partsL[1], partsL[2], partsL[3]]
    cr = partsR
    check("measured component tails <= refined component bounds (centre: psi, s, c; cone: phi, psi, s, c)",
          all(bool(m <= c_) for m, c_ in zip(cl, bl["comp"])) and all(bool(m <= c_) for m, c_ in zip(cr, br["comp"])),
          "ratios " + ", ".join((m / c_).str(2, radius=False) for m, c_ in list(zip(cl, bl["comp"])) + list(zip(cr, br["comp"]))))
    fl, flp, fr, frp = match_values(cL2[0], cR2[0], rm, xm)
    G2 = [fl - fr, flp - frp]
    dG = [up(G2[0] - Gc[0]), up(G2[1] - Gc[1])]
    check("|G_2NT - G_NT| <= B at the centre", bool(dG[0] <= B[0]) and bool(dG[1] <= B[1]),
          f"({dG[0].str(3)}, {dG[1].str(3)}) <= ({B[0].str(3)}, {B[1].str(3)}); ratios {(dG[0] / B[0]).str(3, radius=False)}, {(dG[1] / B[1]).str(3, radius=False)}")
    # absolute tails at the evaluation points (no cancellation): each of the four bounds against the measured sum of |terms|
    al, alp = abs_tail(cL2[0], rm, NTL + 1, 2 * NTL)
    ar_, arp = abs_tail(cR2[0], xm, NTR + 1, 2 * NTR)
    ev = [(al, tfl * sc("b_x01")), (alp, tfpl * sc("b_x01")), (ar_, tfr * sc("b_x01")), (arp, tfpr * sc("b_x01"))]
    check("measured absolute tails at the evaluation points <= their bounds (f_L, f_L', phi_R, phi_R')",
          all(bool(m <= bnd) for m, bnd in ev), "ratios " + ", ".join((m / bnd).str(3, radius=False) for m, bnd in ev))
    # the fixed-point identity h = T(h) for the measured tail (tests the formulas of T)
    cLv2 = [[val(x) for x in comp] for comp in cL2]
    cRv2 = [[val(x) for x in comp] for comp in cR2]
    cLn = centre_series(zc[0], NTL)
    cRn = cone_series(zc[1] * pb, NTR)
    lowv = arb(0)
    for res_, R_ in ((residuals_centre([[val(x) for x in comp] for comp in cLn], NTL), RL),
                     (residuals_cone([[val(x) for x in comp] for comp in cRn], NTR), RR)):
        for E_, thr_ in zip(res_["E"], res_["thr"]):
            lowv = max_up(lowv, l1(E_.coeffs()[:thr_], R_))
    check("residuals below the thresholds vanish at the centre point (weighted norm of the lower part <= 1e-100)",
          bool(lowv <= arb("1e-100")), f"{lowv.str(3)}")
    fpl = fixed_point_centre([[val(x) for x in comp] for comp in cLn], cLv2, RL, NTL)
    fpr = fixed_point_cone([[val(x) for x in comp] for comp in cRn], cRv2, RR, NTR)
    floor = arb(1) / ipow(arb(2), ctx.prec - 64)                    # a tail below the working precision has noise only
    worst = max((d / h for d, h in fpl + fpr if bool(h > floor)), key=lambda q: float(q.mid()), default=arb(0))
    dmax = max((d for d, _ in fpl + fpr), key=lambda q: float(q.mid()))
    check("fixed-point identity T(h) = h for the measured tail, every component of both ends (defect <= 1e-60 |h| + 2^-(prec-64))",
          all(bool(d <= arb("1e-60") * h + floor) for d, h in fpl + fpr),
          f"largest relative defect {worst.str(3)}, largest defect {dmax.str(3)}")
    # gains of the linearised T against the claimed entries
    DEG_L, DEG_R = NTL + 300, NTR + 300
    pl, pr = probe_centre(bl, DEG_L), probe_cone(br, DEG_R)
    claimed_l = [bl["k_psi"], bl["k_s"], bl["k_c"]]
    claimed_r = [br["k_psi"], br["k_s"], br["k_c"]]
    check("measured gains of the linearised T <= claimed kappa entries (centre)", all(bool(m <= c_) for m, c_ in zip(pl, claimed_l)),
          "ratios " + ", ".join((m / c_).str(3, radius=False) for m, c_ in zip(pl, claimed_l)))
    check("measured gains of the linearised T <= claimed kappa entries (cone)", all(bool(m <= c_) for m, c_ in zip(pr, claimed_r)),
          "ratios " + ", ".join((m / c_).str(3, radius=False) for m, c_ in zip(pr, claimed_r)))
    # ---- planted Krawczyk checks (known zeros) and the dual numbers against difference quotients
    c1 = toy_krawczyk("0", "1e-9", "1e-14", arb("0.9"))
    c2 = toy_krawczyk("1e-5", "1e-3", "1e-14", arb(0))
    check("planted Krawczyk, toy map: the zero displaced by ~|A| B from the centre is enclosed; a centre displaced by 1e-5 too",
          all([c1[0], c1[1], c2[0], c2[1]]), f"(closes, contains) = {c1}, {c2}")
    dd_ = dual_vs_difference(prm, zc[0], zc[1], 120, 300)
    check("dual-number columns of DG0 = difference quotients of G0 (centre point, NT 120/300)", bool(dd_ <= arb("1e-25")), f"largest relative difference {dd_.str(3)}")
    # ---- Krawczyk
    K, A, det = krawczyk(zc, Z, Gc, Jc, JZ, B)
    closed = inside(K[0], Z[0]) and inside(K[1], Z[1])
    check("Krawczyk: K(Z) in the interior of Z", closed, f"K_a radius {K[0].rad().str(3)} (box {w.str(3)}), K_b radius {K[1].rad().str(3)}; |A| = {max(up(A[0][0]), up(A[0][1]), up(A[1][0]), up(A[1][1])).str(3)}")
    ok = all(c[1] for c in checks)
    if closed:
        lo, hi = outward(K[0], 40)
        blo, bhi = outward(K[1], 40)
        width = arb(hi) - arb(lo)
        say(f"RESULT f'(0) in [{lo}, {hi}]  width {width.str(3, radius=False)}")
        say(f"       f'(1) in [{blo}, {bhi}]")
        for nm, kx, k_ in (("f'(0)", K[0], known[0]), ("f'(1)", K[1], known[1])):
            inc = bool(kx.contains(k_)) if a.profile == "f0" else (exact(kx.lower()) <= exact(k_) <= exact(kx.upper()))
            ok = check(f"known/stored {nm} inside the enclosure", inc, f"{k_.str(30, radius=False)}") and ok
        ok = all(c[1] for c in checks)
        if a.out:
            json.dump(dict(profile=a.profile, ok=ok, a_lo=lo, a_hi=hi, b_lo=blo, b_hi=bhi, width=width.str(3, radius=False),
                           NTL=NTL, NTR=NTR, prec=ctx.prec, python_flint=flint.__version__, flint=flint.__FLINT_VERSION__,
                           mutate=sorted(MUT), checks=checks), open(a.out, "w"), indent=1)
    return finish(a, ok)


def finish(a, ok):
    if a.expect_fail:
        print("RESULT:", "control fired as required (the certificate failed)" if not ok else "CONTROL DID NOT FIRE (the certificate passed)")
        return 0 if not ok else 1
    print("RESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def run_center(a):
    """Newton for the zero of G0 (point evaluation, not rigorous); writes the centre as decimal strings"""
    prm = dict(PROFILES[a.profile])
    ctx.prec = a.prec or prm["prec"]
    NTL, NTR = a.ntl or prm["NTL"], a.ntr or prm["NTR"]
    prm["NTL"], prm["NTR"] = NTL, NTR
    z = [arb(STORED_A).mid(), arb(STORED_B).mid()] if a.profile == "f1" else [arb(2) * (1 + arb("1e-3")), arb(1) * (1 - arb("1e-3"))]
    for it in range(a.iters):
        G, cols, _ = side_values(prm, z[0], z[1], NTL, NTR)
        Jc = [[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]]
        A, det = mat_inv(Jc)
        dz = mat_vec(A, G)
        z = [(z[0] - dz[0]).mid(), (z[1] - dz[1]).mid()]
        print(f"iter {it}: |G| = {max(up(G[0]), up(G[1])).str(3)}  step {max(up(dz[0]), up(dz[1])).str(3)}", flush=True)
    out = dict(a=z[0].str(80, radius=False), b=z[1].str(80, radius=False), NTL=NTL, NTR=NTR, prec=ctx.prec, mutate=sorted(MUT))
    print("a =", out["a"][:70])
    print("b =", out["b"][:70])
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["selftest", "center", "enclose"])
    ap.add_argument("--profile", default="f1", choices=["f0", "f1"])
    ap.add_argument("--center")
    ap.add_argument("--out")
    ap.add_argument("--box")
    ap.add_argument("--displace", default="0")
    ap.add_argument("--prec", type=int)
    ap.add_argument("--rm", help="matching point r_m (decimal), default per profile")
    ap.add_argument("--rl", help="norm radius R_L of the centre chart (decimal)")
    ap.add_argument("--rr", help="norm radius R_R of the cone chart (decimal)")
    ap.add_argument("--ntl", type=int)
    ap.add_argument("--ntr", type=int)
    ap.add_argument("--iters", type=int, default=4)
    ap.add_argument("--mutate", action="append", default=[])
    ap.add_argument("--expect-fail", action="store_true")
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    for m in a.mutate:
        if m not in MUTATIONS:
            raise SystemExit(f"unknown mutation {m}; known: {sorted(MUTATIONS)}")
        MUT.add(m)
    if a.cmd == "center":
        return run_center(a)
    if a.cmd == "enclose":
        return run_enclose(a)
    return run_selftest(a)


def run_selftest(a):
    """Cross-checks of the equation, the two recursions, the residual thresholds and the controls. Not part of the proof."""
    import sympy as sp
    ctx.prec = 512
    results = []
    t0 = time.time()

    def item(name, fn, expect=True):
        try:
            ok, msg = fn()
        except Exception as ex:                       # a crash is a failure, with the reason
            ok, msg = False, f"exception {type(ex).__name__}: {ex}"
        good = bool(ok) == expect
        print(f"[{time.time() - t0:5.0f} s] {'ok  ' if good else 'FAIL'} {name}: {msg}", flush=True)
        results.append(good)

    r, x = sp.symbols("r x")
    f = sp.Function("f")
    phi = sp.Function("phi")

    def s1():
        # the equation of wavemap_ss at d = 3, times r^2, against (1 - r^2)(r^2 f')' - sin 2f
        d = 3
        ode = (1 - r ** 2) * f(r).diff(r, 2) + (sp.Rational(d - 1) / r - 2 * r) * f(r).diff(r) - (d - 1) * sp.sin(2 * f(r)) / (2 * r ** 2)
        mine = (1 - r ** 2) * (r ** 2 * f(r).diff(r)).diff(r) - sp.sin(2 * f(r))
        return sp.expand(ode * r ** 2 - mine) == 0, "symbolic difference is 0"
    item("S1 equation = wavemap_ss at d = 3", s1)

    def s2():
        # r = 1 - x, f = pi/2 + phi(x), d/dr = -d/dx: (1 - r^2) d/dr (r^2 df/dr) - sin 2f = x(2-x)((1-x)^2 phi')' + sin 2 phi
        F = sp.pi / 2 + phi(x)
        lhs = (1 - (1 - x) ** 2) * sp.diff((1 - x) ** 2 * sp.diff(F, x), x) - sp.sin(2 * F)
        mine = x * (2 - x) * sp.diff((1 - x) ** 2 * sp.diff(phi(x), x), x) + sp.sin(2 * phi(x))
        return sp.expand(sp.expand_trig(lhs - mine)) == 0, "symbolic difference is 0"
    item("S2 cone form of the equation", s2)

    def pmul(u, v, n):
        out = [Fraction(0)] * (n + 1)
        for i_, a_ in enumerate(u):
            if a_ == 0:
                continue
            for j_, b_ in enumerate(v):
                if i_ + j_ > n:
                    break
                out[i_ + j_] += a_ * b_
        return out

    def psin(u, n):
        # sin of a power series with u[0] = 0, by the Taylor series of sin
        out = [Fraction(0)] * (n + 1)
        pw = u[:]
        fact = 1
        for m in range(1, n + 1, 2):
            if m > 1:
                pw = pmul(pmul(pw, u, n), u, n)
            fact = 1
            for t in range(2, m + 1):
                fact *= t
            sgn = 1 if (m // 2) % 2 == 0 else -1
            for k_ in range(n + 1):
                out[k_] += sgn * pw[k_] / fact
        return out

    def series_residual(kind, p, order):
        """exact-rational residual of the second-order ODE for the arb series (taken as the dyadic midpoints), computed with a
        second, independent power-series routine (truncated products and the Taylor series of sin)"""
        if kind == "cone":
            ser = [exact(c_) for c_ in cone_series(arb(p), order)[0]]
            u = [2 * c_ for c_ in ser]
            sn = psin(u, order)
            # x(2-x)((1-x)^2 phi')' + sin 2phi
            d1 = [(k_ + 1) * ser[k_ + 1] for k_ in range(order)]
            t1 = pmul([Fraction(1), Fraction(-2), Fraction(1)], d1, order)
            d2 = [(k_ + 1) * t1[k_ + 1] for k_ in range(order - 1)]
            res = pmul([Fraction(0), Fraction(2), Fraction(-1)], d2, order)
            res = [res[k_] + sn[k_] for k_ in range(order + 1)]
        else:
            ser = [exact(c_) for c_ in centre_series(arb(p), order)[0]]
            sn = psin([2 * c_ for c_ in ser], order)
            d1 = [(k_ + 1) * ser[k_ + 1] for k_ in range(order)]
            t1 = pmul([Fraction(0), Fraction(0), Fraction(1)], d1, order)
            d2 = [(k_ + 1) * t1[k_ + 1] for k_ in range(order - 1)]
            res = pmul([Fraction(1), Fraction(0), Fraction(-1)], d2, order)
            res = [res[k_] - sn[k_] for k_ in range(order + 1)]
        return max(abs(float(res[k_])) for k_ in range(0, order - 1))

    def s3():
        w = series_residual("cone", "0.3", 16)
        return w < 1e-100, f"ODE residual of the cone series (p = 0.3) through x^14: {w:.1e}"
    item("S3 cone recursion solves the second-order ODE (exact rationals, own power-series code)", s3)

    def s4():
        w = series_residual("centre", "2.5", 17)
        return w < 1e-100, f"ODE residual of the centre series (a = 2.5) through r^15: {w:.1e}"
    item("S4 centre recursion solves the second-order ODE (exact rationals)", s4)

    def s5():
        # f_0 = 2 arctan r: centre series for a = 2; cone series for p = -1 against 2 arctan(1-x) - pi/2 from 1/(2 - 2x + x^2)
        n = 41
        f0 = centre_series(arb(2), n)[0]
        want = [0 if k % 2 == 0 else Fraction(2 * (-1) ** ((k - 1) // 2), k) for k in range(n + 1)]
        e1 = max(float(abs(f0[k] - ar(want[k])).mid()) for k in range(n + 1))
        g = [Fraction(1, 2), Fraction(1, 2)]
        for k in range(2, n + 1):
            g.append((2 * g[k - 1] - g[k - 2]) / 2)             # 1/(2 - 2x + x^2) = sum g_k x^k
        ph = cone_series(arb(-1), n)[0]
        e2 = max(float(abs(ph[k] + ar(2 * g[k - 1] / k)).mid()) for k in range(1, n + 1))
        return e1 < 1e-100 and e2 < 1e-100, f"centre series vs 2 arctan r: {e1:.1e}; cone series vs d/dx[2 arctan(1-x)] = -2/(2-2x+x^2): {e2:.1e}"
    item("S5 planted f_0: both recursions reproduce 2 arctan r", s5)

    def s6():
        sys.path.insert(0, os.path.join(HERE, "..", "harmony", "magnetism"))
        import wavemap_ss as ws
        ws.configure("3", 60, 90)
        import mpmath as mp
        A = mp.mpf(STORED_A)
        Bv = mp.mpf(STORED_B)
        fc = ws.center_series(A, 90)
        g, _ = ws.cone_series(ws.b_to_c(Bv), -Bv, 90)
        ctx.prec = 512
        cl = centre_series(arb(STORED_A), 89)[0]
        cr = cone_series(-arb(STORED_B), 89)[0]
        e1 = max(abs(float((mp.mpf(cl[k].mid().str(70, radius=False)) - fc[k]) / (abs(fc[k]) + mp.mpf(10) ** -300))) for k in range(1, 90) if abs(fc[k]) > 0)
        e2 = max(abs(float((mp.mpf(cr[k].mid().str(70, radius=False)) - g[k]) / abs(g[k]))) for k in range(1, 90))
        return e1 < 1e-40 and e2 < 1e-40, f"max relative differences, 89 coefficients at the stored f_1 data: centre {e1:.1e}, cone {e2:.1e} (wavemap_ss's second-order recursions, mpmath, 60 digits)"
    item("S6 recursions agree with wavemap_ss.py (an independent implementation) at the f_1 data", s6)

    def s7():
        ok, _ = chk_thresholds(residuals_cone(cone_series(arb("0.3"), 60), 60), 60)
        ok2, _ = chk_thresholds(residuals_centre(centre_series(arb("2.5"), 60), 60), 60)
        return ok and ok2, "E_i coefficients below the thresholds contain 0 (cone, centre)"
    item("S7 residual thresholds", s7)

    def s8():
        # dual numbers against a difference quotient of G0 over two nearby points
        prm = dict(PROFILES["f1"])
        a0, b0 = arb(STORED_A).mid(), arb(STORED_B).mid()
        h = arb("1e-30")
        G0, cols, _ = side_values(prm, a0, b0, 60, 200)
        Ga = point_values_pair(prm, a0 + h, b0, 60, 200)
        Gb = point_values_pair(prm, a0, b0 + h, 60, 200)
        da = [(Ga[i] - G0[i]) / h for i in range(2)]
        db = [(Gb[i] - G0[i]) / h for i in range(2)]
        err = max(float(abs(da[i] - cols[0][i]).mid() / abs(cols[0][i]).mid()) for i in range(2))
        err = max(err, max(float(abs(db[i] - cols[1][i]).mid() / abs(cols[1][i]).mid()) for i in range(2)))
        return err < 1e-25, f"relative difference of d G0/d(a, b) from a one-sided difference quotient (h = 1e-30): {err:.1e}"
    item("S8 dual numbers = finite differences", s8)

    def s9():
        # planted Krawczyk on a toy G with a known zero: G(z) = (z1^2 - 2 z2, z2 - 3) + eps, zero (sqrt 6, 3) for eps = 0
        ctx.prec = 256
        z0 = [arb(6).sqrt(), arb(3)]
        zc = [(z0[0] + arb("3e-9")).mid(), (z0[1] - arb("1e-9")).mid()]
        w = arb("1e-7")
        Gc = [zc[0] * zc[0] - 2 * zc[1], zc[1] - 3]
        Jc = [[2 * zc[0], arb(-2)], [arb(0), arb(1)]]
        Z = [arb(zc[0], w), arb(zc[1], w)]
        JZ = [[2 * Z[0], arb(-2)], [arb(0), arb(1)]]
        K, A, det = krawczyk(zc, Z, Gc, Jc, JZ, [arb("1e-14"), arb("1e-14")])
        ok = inside(K[0], Z[0]) and inside(K[1], Z[1]) and K[0].contains(z0[0]) and K[1].contains(z0[1])
        ctx.prec = 512
        return ok, f"K contains the planted zero (centre displaced by 3e-9): radii {K[0].rad().str(2)}, {K[1].rad().str(2)}"
    item("S9 Krawczyk finds a planted zero of a toy map", s9)

    def s10():
        ctx.prec = 256
        z0 = [arb(6).sqrt(), arb(3)]
        zc = [(z0[0] + arb("3e-9")).mid(), (z0[1] - arb("1e-9")).mid()]
        w = arb("1e-7")
        Gc = [zc[0] * zc[0] - 2 * zc[1], zc[1] - 3]
        Jc = [[2 * zc[0], arb(-2)], [arb(0), arb(1)]]
        Z = [arb(zc[0], w), arb(zc[1], w)]
        JZ = [[2 * Z[0], arb(-2)], [arb(0), arb(1)]]
        MUT.add("k_sign")
        K, A, det = krawczyk(zc, Z, Gc, Jc, JZ, [arb("1e-14"), arb("1e-14")])
        MUT.discard("k_sign")
        ok = inside(K[0], Z[0]) and inside(K[1], Z[1]) and K[0].contains(z0[0]) and K[1].contains(z0[1])
        ctx.prec = 512
        return ok, "the sign-flipped Krawczyk step must NOT contain the zero (control)"
    item("S10 control: Krawczyk with the wrong sign loses the planted zero", s10, expect=False)

    def s11():
        # the stored value used by `enclose` against the data file and the notes (30 digits in the csv, 47 in the notes)
        root = os.path.join(HERE, "..", "harmony", "magnetism")
        row = [l_.split(",") for l_ in open(os.path.join(root, "data", "wavemap_lambda1.csv")).read().splitlines()[1:] if l_.startswith("3.0,")][0]
        d_csv = abs(Fraction(row[1]) - Fraction(STORED_A))
        d_csv1 = abs(Fraction(row[2]) - Fraction(STORED_B))
        notes = open(os.path.join(HERE, "..", "..", "notes", "HARMONY.md")).read()
        return d_csv < Fraction(1, 10 ** 28) and d_csv1 < Fraction(1, 10 ** 28) and STORED_A in notes, \
            f"|csv - STORED_A| = {float(d_csv):.1e}, |csv - STORED_B| = {float(d_csv1):.1e}; STORED_A is quoted in notes/HARMONY.md: {STORED_A in notes}"
    item("S11 stored f_1'(0), f_1'(1) agree with data/wavemap_lambda1.csv and notes/HARMONY.md", s11)
    n_ok = sum(results)
    print(f"selftest: {n_ok}/{len(results)} items as required")
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
