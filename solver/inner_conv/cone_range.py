#!/usr/bin/env python3
"""cone_range.py: the cone condition e m^2 < rho and Y(0, 1) != 0 over a whole box of e, for every solution in the box's ball (#89, proof/A_finite_D.md section 6).

    cone_range.py run     --box=NAME,LO,HI,POLY,JOINLOG ... [--sub=32] [--N=100] [--L=64] [--procs=4] [--defect=3] [--csv=data/cone_range.csv]
    cone_range.py nodes   --box=NAME,LO,HI,POLY,JOINLOG,SAMPLES,K ... [--csv=data/cone_range_nodes.csv]     my |c| at the nodes against the samples' n
    cone_range.py single  --box=NAME,LO,HI,POLY,JOINLOG --at=E:M ...                                        my |c| at e = E against a printed m = M
    cone_range.py planted --box=NAME,LO,HI,POLY,JOINLOG --at=E [--rscale=1]                                 float64 fields of c_change_89.py against my bounds
    cone_range.py fit     --csv=data/cone_range_nodes.csv                                                   where e |c|^2 = rho, by extrapolation
    --mutate=cone|nochange|dropsub|wrongbox (each exits 1, see below)  --noreach (skip the bisection for the largest radius)

`run` writes data/cone_range.csv and `nodes` data/cone_range_nodes.csv (the commands that made them are in proof/A_finite_D.md section 6).
NAME,LO,HI is a box of e = 1/(D - 2) as Fractions, POLY its poly.json (nk_box.py poly: Chebyshev coefficients in s = (2 e - LO - HI)/(HI - LO) of
omega and of Y, scaled by rho^p), JOINLOG the log of `nk_box.py join` for it, whose line "Z ..; |X'F''| <= ..; r R:" gives the radius R of the ball
(printed to three digits: the program takes 1.01 R).  SAMPLES is the folder of the s<K>_<i>.npz files, only for `nodes`, which compares.  Only the
polynomial is read for the result; the samples' norms n are read by `nodes` after the result is made.  The box [LO, HI] is split into SUB intervals
of e; on each, with e a ball, this program computes by itself, in python-flint balls (python-flint 0.9.0, FLINT 3.6.0, 100 bits):

 1. the fields of the center, power by power: c = exp(I E), Z = B(c Y), P = (Y^2 + e u Z^2)/2, E = D[P + e1 u E (P - E)] (proof/A_all_box_second.md
    section 1), in a window of N powers and harmonics |mu| <= L.  A field is a polynomial in the window plus a bound of the norm of what it
    does not hold (a product's coefficients outside the window are known and their norms are added; the remainder of a factor enters
    a product through the norms).  E0 is the midpoint of the computed E.  Phi(E)_p depends on E_q for q < p only, so the formal solution E is
    unique and E0 is its window.
 2. the contraction of E: d = |Phi(E0) - E0| (the balls' radii, the remainders and the powers above N, bounded by x^-(N+1) times the norm in the
    radius x rho, from the exponential majorant), q = the Lipschitz constant of Phi on the ball of radius eps = d/(1 - q).  Then the center's
    E lies within eps of E0, and the norms nY, nZ, nE, nc of its fields follow (rho = 41/1024 weights, |f| = sum |f(p, mu)| rho^p).
 3. the change of c inside the ball |dY| + |dw| <= r, from the four rows of proof/A_finite_D_review.md section 3 (c_change_89.py's), for E a free
    variable in the ball |dE| <= v_e: the vector v = (a, z, p, e) is verified when every row at v is strictly below v, and Phi_x is a contraction
    on that ball of E (q(v) < 1), so E exists for every x in the ball and lies within v_e of the center's: no continuity along a segment is used.
 4. m = nc + a >= sup |c| (Proposition 3b of A_all_spacetime.md), e m^2, rho/(e m^2) and |Y(0, 1)| >= |Y_0(0, 1)| - r.

The program prints, per box, the largest m, the largest e m^2, the least rho/(e m^2), the least |Y(0, 1)|, and the e where each is.  It also checks, at
--defect points of each box, that the polynomial solves the selection equation Y = A(c Z) there (|defect| < 1e-5), which a polynomial read for another
box does not.  `run` exits 0 when every interval has e m^2 < rho and |Y(0, 1)| > 0, E contracts on every ball, the defect is small and the intervals
cover the box exactly (Fractions).  Controls, each exiting 1: --mutate=cone (m times 3: it needs a box with rho/(e m^2) below 9); nochange (a left out of m: `planted --rscale=1e6` sees it, since
the float64 solver's c at a point 1e6 r away is above it); dropsub (the last interval of a box left out); wrongbox (the polynomial of the box before
the last read for the last: the defect); `nodes --mutate=cone`.  Exit 0 only when the cone holds and every check holds, 1 otherwise."""
import argparse
import json
import math
import os
import re
import sys
from fractions import Fraction

from flint import acb, acb_poly, arb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATIONS = ("cone", "nochange", "dropsub", "wrongbox")


def fq(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def up(x):
    """an exact arb at the upper end of x"""
    return x.upper()


def nrm(cl):
    """upper bound of the sum of |z| over a list of acb"""
    s = arb(0)
    for z in cl: s += abs(z)
    return up(s)


# ---------------------------------------------------------------------------------------------------------------------------------
# harmonic layouts.  A field's harmonics mu = 2 (k0 + j) + par for the coefficients j of an acb_poly.  Even fields (c, E, P): mu even,
# |mu| <= Le.  Odd fields (Y, Z): mu odd, |mu| <= Lo = Le + 1.  Y is kept whole (|mu| <= its own Mc), the computed fields have the window.


class Layout:
    def __init__(s, par, L):
        s.par, s.L = par, L
        s.k0 = -(L // 2) if par == 0 else -((L + 1) // 2)
        s.n = L + 1
        s.mu = [2 * (s.k0 + j) + par for j in range(s.n)]


def crop(poly, k0, par, lay):
    """the coefficients of poly (harmonic 2 (k0 + j) + par) inside the layout, as a list of acb, and the norm of the rest"""
    assert par == lay.par
    cl = poly.coeffs() if poly.degree() >= 0 else []
    lo = max(0, lay.k0 - k0)
    hi = min(len(cl), lay.k0 - k0 + lay.n)
    out = [acb(0)] * lay.n
    if hi > lo:
        shift = k0 + lo - lay.k0
        out[shift:shift + hi - lo] = cl[lo:hi]
    return out, nrm(cl[:lo] + cl[hi:])


def zero_poly(): return acb_poly([])


class Cheb:
    """a Chebyshev series in e on the box [lo, hi]: values at a ball of e"""
    def __init__(s, lo, hi): s.lo, s.hi = Fraction(lo), Fraction(hi)
    def s_of(s, e):
        a, b = fq(s.lo), fq(s.hi)
        return (2 * e - a - b) / (b - a)
    def T(s, e, K):
        x = s.s_of(e)
        t = [arb(1), x]
        while len(t) < K: t.append(2 * x * t[-1] - t[-2])
        return t[:K]


def read_poly(path, mutate_box=None):
    """the Chebyshev coefficients of w and Y from poly.json: w as arb, Y as lists per power of acb over mu = -71 .. 71 (odd)"""
    o = json.load(open(path))
    rho = Fraction(o["rho"])
    w = [arb(v) for v in o["w"]]
    K = len(w)
    JY = max(v[0] for y in o["Y"] for v in y)
    MY = max(abs(v[1]) for y in o["Y"] for v in y)
    lay = Layout(1, MY)
    Ym = []
    for y in o["Y"]:
        rows = [[acb(0)] * lay.n for _ in range(JY + 1)]
        for v in y:
            p, mu, xr, xi, lr, li = v[0], v[1], v[2], v[3], (v[4] if len(v) > 4 else 0.0), (v[5] if len(v) > 4 else 0.0)
            rows[p][(mu - lay.mu[0]) // 2] = acb(arb(xr) + arb(lr), arb(xi) + arb(li))
        Ym.append(rows)
    return dict(rho=rho, w=w, Ym=Ym, K=K, JY=JY, lay=lay)


def ball_of(lo, hi):
    """the ball holding the interval [lo, hi], exact endpoints"""
    lo, hi = Fraction(lo), Fraction(hi)
    mid = (lo + hi) / 2
    return fq(mid) + arb(0, float((hi - lo) / 2) * (1 + 1e-9) + 1e-300) if hi > lo else fq(mid)


def build_Y(P, cheb, e):
    """Y_p (acb lists over the layout of Y), omega, at the ball e"""
    T = cheb.T(e, P["K"])
    lay = P["lay"]
    Y = []
    for p in range(P["JY"] + 1):
        row = []
        for j in range(lay.n):
            z = acb(0)
            for m in range(P["K"]):
                v = P["Ym"][m][p][j]
                if v.real != 0 or v.imag != 0: z += v * T[m]
            row.append(z)
        Y.append(row)
    w = sum((P["w"][m] * T[m] for m in range(P["K"])), arb(0))
    return Y, w


def odd_mult(w, p, lay, rho):
    """2 (p + 1) / (2 (p + 1) + i mu w) / rho for each harmonic of the layout"""
    return [2 * (p + 1) / (2 * (p + 1) + acb(0, 1) * mu * w) / rho for mu in lay.mu]


def march(P, Y, w, e, N, Le, mut=None):
    """the fields of the center at e (a ball), powers 0..N and harmonics |mu| <= Le (odd fields Le + 1), with remainders.
    Returns a dict: E0 (list of acb lists, exact midpoints), norms of E0, c, Z (arrays plus remainders), the residual d of Phi(E0) - E0 in the window,
    and the data for the tails."""
    rho = fq(P["rho"]); e1 = e / (1 - e)
    ly_e, ly_o, ly_y = Layout(0, Le), Layout(1, Le + 1), P["lay"]
    zero_e = [acb(0)] * ly_e.n
    mk = lambda lst: acb_poly(lst)
    # Y as polynomials, norms
    Yp = [mk(r) for r in Y]; nY = [nrm(r) for r in Y]; JY = len(Y) - 1
    # Y^2, power by power, in the even window
    Y2, rY2 = [], []
    for p in range(N + 1):
        S = zero_poly()
        for q in range(max(0, p - JY), min(p, JY) + 1): S += Yp[q] * Yp[p - q]
        arr, drop = crop(S, 2 * ly_y.k0 + 1, 0, ly_e)
        Y2.append(arr); rY2.append(drop)
    # the powers of Y beyond N matter for the tail only (they are in nY)
    E0, Ep, cA, cR, cN, Zp, ZA, ZR, ZN, PA, PR, EN = [], [], [], [], [], [], [], [], [], [], [], []
    d = []
    one = [acb(0)] * ly_e.n; one[-ly_e.k0] = acb(1)
    for p in range(N + 1):
        # c_p
        if p == 0:
            ca, cr = one, arb(0)
        else:
            S = zero_poly(); rem = arb(0)
            for a in range(p):
                S += Ep[a] * mk(cA[p - 1 - a]); rem += EN[a] * cR[p - 1 - a]
            arr, drop = crop(S, 2 * ly_e.k0, 0, ly_e); f = rho / (2 * p)
            ca, cr = [z * f for z in arr], up(f * (rem + drop))
        cA.append(ca); cR.append(cr); cN.append(nrm(ca) + cr)
        # Z_(p-1) from (c Y)_p
        if p >= 1:
            S = zero_poly(); rem = arb(0)
            for q in range(max(0, p - JY), p + 1):
                S += mk(cA[q]) * Yp[p - q]; rem += cR[q] * nY[p - q]
            arr, drop = crop(S, ly_e.k0 + ly_y.k0, 1, ly_o)
            mu = odd_mult(w, p - 1, ly_o, rho)
            za = [z * m for z, m in zip(arr, mu)]; zr = up((rem + drop) / rho)
            ZA.append(za); ZR.append(zr); ZN.append(nrm(za) + zr); Zp.append(mk(za))
            # (Z Z)_(p-1)
            S = zero_poly(); rem = arb(0)
            for a in range(p):
                b = p - 1 - a
                S += Zp[a] * Zp[b]
                na, nb = ZN[a] - ZR[a], ZN[b] - ZR[b]
                rem += na * ZR[b] + ZR[a] * nb + ZR[a] * ZR[b]
            arr, drop = crop(S, 2 * ly_o.k0 + 1, 0, ly_e)
            zz, zzr = arr, up(rem + drop)
            pa = [(y + (e * rho) * z) / 2 for y, z in zip(Y2[p], zz)]
            pr = up((rY2[p] + e * rho * zzr) / 2)
        else:
            pa = [y / 2 for y in Y2[0]]; pr = up(rY2[0] / 2)
        PA.append(pa); PR.append(pr)
        # E_p
        if p == 0:
            xa, xr = pa, pr
        else:
            S = zero_poly(); rem = arb(0)
            for a in range(p):
                b = p - 1 - a
                q = [x - y for x, y in zip(PA[b], E0[b])]
                S += Ep[a] * mk(q); rem += EN[a] * PR[b]
            arr, drop = crop(S, 2 * ly_e.k0, 0, ly_e)
            f = e1 * rho
            xa = [x + f * y for x, y in zip(pa, arr)]; xr = up(pr + f * (rem + drop))
        D = 1 / (1 + e1 * (2 * p + 2))
        ea = [z * D for z in xa]; er = up(D * xr)
        mid = [z.mid() for z in ea]
        rad = nrm([z - m for z, m in zip(ea, mid)])
        E0.append(mid); Ep.append(mk(mid)); EN.append(nrm(mid))
        d.append(up(rad + er))
    return dict(E0=E0, EN=EN, cN=cN, cA=cA, cR=cR, ZN=ZN, ZA=ZA, ZR=ZR, d=d, nY=nY, Ypoly=Yp, PA=PA, PR=PR, ZN_len=len(ZN), N=N, Le=Le)


def lam_list(): return [fq(Fraction(k, 20)) for k in range(21, 33)]       # 1.05 ... 1.60


def tails(M, Y, e, rho, N):
    """bounds of the norms beyond the window's powers: |c(E0)|_(>N), |Z(E0)|_(>=N), |Phi(E0)|_(>N), each the smallest over the weights x in (1.05 .. 1.6)
    of x^-(N+1) times a bound of the norm in the radius x rho of the exact fields of the polynomial E0 (exponential majorant)"""
    e1 = e / (1 - e); eu = e.upper(); e1u = (eu / (1 - eu)).upper()
    best = None
    for lam in lam_list():
        EL = sum((M["EN"][p] * lam ** p for p in range(N + 1)), arb(0))
        YL = sum((M["nY"][p] * lam ** p for p in range(len(M["nY"]))), arb(0))
        cL = (lam * rho * EL / 2).exp()
        ZL = cL * YL / (lam * rho)
        PL = (YL * YL + eu * lam * rho * ZL * ZL) / 2
        FL = PL + e1u * lam * rho * EL * (PL + EL)
        t = (up(lam ** -(N + 1) * cL), up(lam ** -N * ZL), up(lam ** -(N + 1) * FL))
        if best is None: best = list(t)
        else: best = [a if float(a) <= float(b) else b for a, b in zip(best, t)]
    return tuple(up(x) for x in best)


def lipschitz(e, rho, nY, nZ, nc, nE):
    """the bound q of the derivative of Phi on a ball: |dPhi h| <= q |h|; nP is (nY^2 + e rho nZ^2)/2"""
    eu = e.upper(); e1 = (eu / (1 - eu)).upper()
    nP = (nY * nY + eu * rho * nZ * nZ) / 2
    dp = eu * rho * nZ * nc * nY / 2
    return up(dp * (1 + e1 * rho * nE) + e1 * rho * (nP + 2 * nE))


def center_norms(M, Y, e, rho, N, mu_y):
    """the norms of the center's fields: nY, nZ, nE, nc (arb upper bounds) with the contraction of E; None if it does not close"""
    nY = up(sum(M["nY"], arb(0)))
    tc, tZ, tF = tails(M, Y, e, rho, N)
    c0 = up(sum(M["cN"], arb(0)) + tc); Z0 = up(sum(M["ZN"], arb(0)) + tZ); E0 = up(sum(M["EN"], arb(0)))
    d = up(sum(M["d"], arb(0)) + tF)
    eps = 2 * d
    for _ in range(60):
        g = (rho * eps / 2).exp()
        nc, nZ, nE = up(c0 * g), up(Z0 + c0 * (g - 1) * nY / rho), up(E0 + eps)
        q = lipschitz(e, rho, nY, nZ, nc, nE)
        if not q < 0.9: return None
        new = up(d / (1 - q) * (1 + arb(1e-6)))
        if new <= eps: break
        eps = new
    else: return None
    g = (rho * eps / 2).exp()
    nc, nZ, nE = up(c0 * g), up(Z0 + c0 * (g - 1) * nY / rho), up(E0 + eps)
    q = lipschitz(e, rho, nY, nZ, nc, nE)
    assert q < 1 and d + q * eps <= eps, (q, d, eps)
    return dict(nY=nY, nZ=nZ, nE=nE, nc=nc, mY=mu_y, eps=eps, d=d, q=q, tails=(tc, tZ, tF), c0=c0)


import c_change_89 as cc      # the four rows of proof/A_finite_D_review.md section 3 (reviewed), used for the change inside the ball


def mu_norm_Y(Y, lay):
    return up(sum((abs(z) * abs(mu) for r in Y for z, mu in zip(r, lay.mu)), arb(0)))


def certify_interval(P, cheb, lo, hi, r, N, Le, mut=None, reach=True):
    """the verdict on the e-interval [lo, hi] (Fractions): everything at once; r is an arb (the ball's radius)"""
    rho = fq(P["rho"]); e = ball_of(lo, hi)
    Y, w = build_Y(P, cheb, e)
    M = march(P, Y, w, e, N, Le, mut)
    mu_y = mu_norm_Y(Y, P["lay"])
    cn = center_norms(M, Y, e, rho, N, mu_y)
    if cn is None: return None
    eu = e.upper(); e1 = up(eu / (1 - eu))
    n = dict(e=eu, rho=rho, e1=e1, nY=cn["nY"], nZ=cn["nZ"], nE=cn["nE"], nc=cn["nc"], mY=cn["mY"])
    n["nP"] = (cn["nY"] ** 2 + eu * rho * cn["nZ"] ** 2) / 2
    try: mc = cc.column_c(n, n["mY"])
    except SystemExit: return None
    res = cc.verified(r, n, mc, None)
    if res is None: return None
    (a, z, p, ee), margin = res
    # the contraction of Phi_x on the ball |dE| <= ee, x in the ball: the norms of the fields there
    q = lipschitz(e, rho, cn["nY"] + r, cn["nZ"] + z, cn["nc"] + a, cn["nE"] + ee)
    # the largest radius at which the same test still passes (the norm of the ball is not re-derived here: the verdict has a large margin)
    lo_r, hi_r = r, arb(1)
    for _ in range(40 if reach else 0):
        mid = up((lo_r * hi_r).sqrt())
        rs = cc.verified(mid, n, mc, None)
        good = False
        if rs is not None:
            (a2, z2, p2, e2), _m = rs
            q2 = lipschitz(e, rho, cn["nY"] + mid, cn["nZ"] + z2, cn["nc"] + a2, cn["nE"] + e2)
            mm = up(cn["nc"] + a2); good = bool(q2 < 1 and eu * mm * mm < rho)
        if good: lo_r = mid
        else: hi_r = mid
    if mut == "nochange": a = arb(0)
    m = up(cn["nc"] + a)
    if mut == "cone": m = up(m * 3)
    cone = up(eu * m * m)
    y01 = abs(Y[0][P["lay"].mu.index(1)]).lower() - r
    return dict(lo=lo, hi=hi, m=m, cone=cone, ratio=rho / cone, y01=y01, a=a, z=z, p=p, ve=ee, margin=margin, q_ball=q, reach=lo_r,
                nc=cn["nc"], nE=cn["nE"], nZ=cn["nZ"], nY=cn["nY"], eps=cn["eps"], d=cn["d"], q_center=cn["q"], tails=cn["tails"], mc=mc,
                ok=bool(cone < rho and q < 1 and y01 > 0), M=M)


def defect(P, M, w, e, Le):
    """the selection equation Y = A(c Z) at the center, A = (1 + e (2p + 1)) / (2p + 1 + i mu w): |Y - A(c Z)| (arrays plus remainders), powers 0 .. N-1.
    It is zero for a solution, up to the window; a box that does not belong to the polynomial gives a large one."""
    N = M["N"]; ly_e, ly_o, ly_y = Layout(0, Le), Layout(1, Le + 1), P["lay"]
    Yp = M["Ypoly"]; tot = arb(0)
    mk = lambda lst: acb_poly(lst)
    for p in range(N):
        S = zero_poly(); rem = arb(0)
        for q in range(p + 1):
            S += mk(M["cA"][q]) * mk(M["ZA"][p - q])
            nc_, nz_ = M["cN"][q] - M["cR"][q], M["ZN"][p - q] - M["ZR"][p - q]
            rem += M["cR"][q] * nz_ + nc_ * M["ZR"][p - q] + M["cR"][q] * M["ZR"][p - q]
        arr, drop = crop(S, ly_e.k0 + ly_o.k0, 1, ly_o)
        A = [(1 + e * (2 * p + 1)) / (2 * p + 1 + acb(0, 1) * mu * w) for mu in ly_o.mu]
        cz = [a * z for a, z in zip(A, arr)]
        yw, ydrop = crop(Yp[p], ly_y.k0, 1, ly_o) if p < len(Yp) else ([acb(0)] * ly_o.n, arb(0))
        diff = [y - z for y, z in zip(yw, cz)]
        tot += nrm(diff) + ydrop + (1 + e.upper()) * (rem + drop)
    return up(tot)


G = {}      # per worker: the polynomials read once


def tofrac(x, lower=False):
    """an exact upper (or lower) bound of the arb x as a Fraction, so that results cross processes"""
    m, e = (x.lower() if lower else x.upper()).mid().man_exp()
    return Fraction(int(m)) * Fraction(2) ** int(e)


def P_rho(P): return P["rho"]


def worker_init(polys):
    ctx.prec = 100
    for name, path in polys.items(): G[name] = read_poly(path)


def interval_job(job):
    """one interval of one box, for the pool: certify_interval without its fields"""
    (name, lo, hi, box_lo, box_hi, r, N, Le, mut, reach) = job
    ctx.prec = 100
    R = certify_interval(G[name], Cheb(box_lo, box_hi), lo, hi, fq(r), N, Le, mut, reach)
    if R is None: return dict(lo=lo, hi=hi, ok=False, why="the contraction or the rows do not close")
    out = dict(lo=lo, hi=hi, ok=bool(R["ok"]))
    for k in ("m", "cone", "a", "eps", "d", "q_center", "q_ball", "reach", "nc", "nE", "nZ", "nY", "ve"): out[k] = tofrac(R[k])
    out["y01"] = tofrac(R["y01"], True)
    out["ratio"] = Fraction(P_rho(G[name])) / out["cone"]
    return out


def defect_job(job):
    """the defect of the selection equation at the point e (zero width)"""
    (name, box_lo, box_hi, e, N, Le) = job
    ctx.prec = 100
    eb = fq(e); Y, w = build_Y(G[name], Cheb(box_lo, box_hi), eb)
    M = march(G[name], Y, w, eb, N, Le)
    return e, tofrac(defect(G[name], M, w, eb, Le))


def radius_of(log):
    """the ball's radius printed by `nk_box.py join`, times 1.01 (it prints three digits); as a Fraction"""
    m = re.search(r"^Z [-+.\de]+; \|X'F''\| <= [-+.\de]+; r ([-+.\de]+):", open(log).read(), re.M)
    assert m, f"no radius line in {log}"
    return Fraction(m.group(1)) * Fraction(101, 100)


def parse_box(s):
    name, lo, hi, poly, log = s.split(",")[:5]
    return dict(name=name, lo=Fraction(lo), hi=Fraction(hi), poly=poly, log=log, r=radius_of(log))


def split(lo, hi, k): return [(lo + (hi - lo) * i / k, lo + (hi - lo) * (i + 1) / k) for i in range(k)]


def covers(parts, lo, hi):
    """the intervals follow one another exactly and run from lo to hi"""
    if not parts or parts[0][0] != lo or parts[-1][1] != hi: return False
    return all(a[1] == b[0] and a[0] < a[1] for a, b in zip(parts, parts[1:])) and parts[0][0] < parts[0][1]


def fmt(x, d=8): return f"{float(x):.{d}g}"


def run(cfg):
    import multiprocessing as mp
    boxes = [parse_box(b) for b in cfg.box]
    mut = cfg.mutate
    polys = {b["name"]: b["poly"] for b in boxes}
    if mut == "wrongbox":
        names = [b["name"] for b in boxes]
        polys[names[-1]] = polys[names[-2]]
    rows, ok = [], True
    rhos = sorted({Fraction(json.load(open(f, encoding="utf-8"))["rho"]) for f in polys.values()})
    with mp.get_context("spawn").Pool(cfg.procs, initializer=worker_init, initargs=(polys,)) as pool:
        for b in boxes:
            parts = split(b["lo"], b["hi"], cfg.sub)
            if mut == "dropsub": parts = parts[:-1]
            cov = covers(parts, b["lo"], b["hi"])
            jobs = [(b["name"], lo, hi, b["lo"], b["hi"], b["r"], cfg.N, cfg.L, mut, not cfg.noreach) for lo, hi in parts]
            res = pool.map(interval_job, jobs, chunksize=1)
            dfc = [(b["name"], b["lo"], b["hi"], b["lo"] + (b["hi"] - b["lo"]) * (i + 1) / (cfg.defect + 1), cfg.N, cfg.L) for i in range(cfg.defect)]
            dres = pool.map(defect_job, dfc, chunksize=1)
            worst_def = max((float(d) for _, d in dres), default=0.0)
            good = all(R["ok"] for R in res)
            if any("m" not in R for R in res):
                print(f"box {b['name']}: an interval does not close:", [(float(R["lo"]), R["why"]) for R in res if "m" not in R]); ok = False; continue
            if not good:
                for R in res:
                    if not R["ok"]: print("  interval", float(R["lo"]), float(R["hi"]), "fails:", R.get("why", "e m^2 < rho, a contraction or Y(0,1) not shown"))
            m = max(res, key=lambda R: float(R["m"])); c = max(res, key=lambda R: float(R["cone"])); y = min(res, key=lambda R: float(R["y01"]))
            print(f"box {b['name']}: e in [{b['lo']}, {b['hi']}], {len(parts)} intervals (covering the box: {cov}), r = {float(b['r']):.3e} (1.01 times the join log's), N {cfg.N}, L {cfg.L}")
            print(f"  largest m = {fmt(m['m'], 12)}; largest e m^2 = {fmt(c['cone'], 8)} on [{float(c['lo']):.6g}, {float(c['hi']):.6g}]; least rho/(e m^2) = {fmt(c['ratio'], 6)}; "
                  f"least |Y(0,1)| = {fmt(y['y01'], 10)}; largest a = {max(float(R['a']) for R in res):.3e}")
            print(f"  largest eps (E within eps of E0) {max(float(R['eps']) for R in res):.2e}, largest contraction constants: center {max(float(R['q_center']) for R in res):.4f}, ball "
                  f"{max(float(R['q_ball']) for R in res):.4f}; the test passes for every radius up to {min(float(R['reach']) for R in res):.2e}; defect of the selection equation at {cfg.defect} points: {worst_def:.2e} (must be < 1e-5)")
            bok = good and cov and worst_def < 1e-5
            if not bok: print(f"  BOX {b['name']} FAILS (intervals ok {good}, cover {cov}, defect {worst_def:.2e})")
            ok = ok and bok
            for end, R in (("lo", res[0]), ("hi", res[-1]), ("all", None)):
                if R is None:
                    row = dict(box=b["name"], end=end, e_lo=b["lo"], e_hi=b["hi"], m=m["m"], e_m2=c["cone"], rho_over_e_m2=min((x["ratio"] for x in res), key=float), y01=y["y01"], a=max((x["a"] for x in res), key=float), reach=min((x["reach"] for x in res), key=float))
                else:
                    row = dict(box=b["name"], end=end, e_lo=R["lo"], e_hi=R["hi"], m=R["m"], e_m2=R["cone"], rho_over_e_m2=R["ratio"], y01=R["y01"], a=R["a"], reach=R["reach"])
                rows.append(row | dict(r=float(b["r"]), intervals=len(parts), N=cfg.N, L=cfg.L, ok=bool(bok)))
    if cfg.csv and not mut:
        import csv
        with open(cfg.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["box", "end", "e_lo", "e_hi", "D_hi", "D_lo", "m_upper", "e_m2_upper", "rho_over_e_m2_lower", "Y01_lower", "dc_upper", "r", "r_reach", "intervals", "N", "L", "ok"])
            for r_ in rows:
                f_ = lambda x, d=10: f"{float(x):.{d}g}"
                dd = lambda e: "inf" if e == 0 else str(2 + 1 / e)
                w.writerow([r_["box"], r_["end"], r_["e_lo"], r_["e_hi"], dd(r_["e_hi"]), dd(r_["e_lo"]), f_(r_["m"], 12), f_(r_["e_m2"], 8), f_(r_["rho_over_e_m2"], 8), f_(r_["y01"], 10),
                            f_(r_["a"], 4), f"{r_['r']:.4e}", f_(r_["reach"], 3), r_["intervals"], r_["N"], r_["L"], int(r_["ok"])])
    print("PASS" if ok else "FAIL", f"(rho = {', '.join(map(str, rhos))}, every interval needs e m^2 < rho, |Y(0,1)| > 0, E's contraction on the ball, the selection defect small, and the intervals to cover the box)")
    return 0 if ok else 1


def node_x(i, K):
    """nk_box.py's Chebyshev node i of K, as an exact dyadic number in [-1, 1]"""
    import numpy as np
    return Fraction(round(np.cos(np.pi * (2 * i + 1) / (2 * K)) * 2 ** 30), 2 ** 30)


def sample_e(lo, hi, K, i):
    """(e of node i, the largest e its sample serves): the sample's field e is e + h gap"""
    xs = sorted(float(node_x(k, K)) for k in range(K)); g = [-1.0] + [(u + v) / 2 for u, v in zip(xs, xs[1:])] + [1.0]
    x = node_x(i, K); r = xs.index(float(x)); gap = max(g[r + 1] - xs[r], xs[r] - g[r]) * (1 + 1e-9); h = (hi - lo) / 2
    return (lo + hi) / 2 + h * x, (lo + hi) / 2 + h * x + float(h) * gap


def nodes(cfg):
    """my norms at the nodes of a box, against the sample files' n (they must not exceed theirs by more than rounding)"""
    import multiprocessing as mp
    import numpy as np
    boxes = [dict(parse_box(b), samples=b.split(",")[5], K=int(b.split(",")[6])) for b in cfg.box]
    polys = {b["name"]: b["poly"] for b in boxes}; ok = True; out = []
    mut = cfg.mutate
    with mp.get_context("spawn").Pool(cfg.procs, initializer=worker_init, initargs=(polys,)) as pool:
        for b in boxes:
            K = b["K"]; es = [sample_e(b["lo"], b["hi"], K, i) for i in range(K)]
            smp = [np.load(os.path.join(b["samples"], f"s{K}_{i}.npz")) for i in range(K)]
            bad = max(abs(float(es[i][1]) - float(smp[i]["e"])) for i in range(K))
            jobs = [(b["name"], es[i][0], es[i][0], b["lo"], b["hi"], b["r"], cfg.N, cfg.L, mut, False) for i in range(K)]
            res = pool.map(interval_job, jobs, chunksize=1)
            rat = {k: [] for k in ("Y", "c", "Z", "E")}
            for i, R in enumerate(res):
                n = smp[i]["n"]
                for k, j, mine in (("Y", 0, R["nY"]), ("c", 1, R["m"]), ("Z", 3, R["nZ"]), ("E", 5, R["nE"])): rat[k].append(float(mine) / float(n[j]))
                out.append((b["name"], i, es[i][0], float(R["nc"]), float(R["m"]), float(n[1]), float(R["nY"]), float(R["nZ"]), float(R["nE"]), float(R["cone"])))
            print(f"box {b['name']}: {K} nodes; the samples' e agree with the nodes + de to {bad:.1e}; mine / theirs: " + "; ".join(f"|{k}| {min(v):.6f} to {max(v):.6f}" for k, v in rat.items()))
            bok = bad < 1e-12 and max(rat["c"]) <= 1 + 1e-9 and max(rat["Y"]) <= 1 + 1e-9 and max(rat["Z"]) <= 1 + 1e-9 and max(rat["E"]) <= 1 + 1e-9
            print(f"  my |c| bound at the nodes does not exceed theirs by more than 1e-9 (relative): {max(rat['c']) <= 1 + 1e-9}; {'ok' if bok else 'FAILS'}")
            ok = ok and bok
    if cfg.csv and not mut:
        import csv
        with open(cfg.csv, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["box", "node", "e", "c_norm_center", "m_upper", "c_norm_sample_n1", "Y_norm", "Z_norm", "E_norm", "e_m2_upper"])
            for r_ in out: w.writerow([r_[0], r_[1], f"{float(r_[2]):.17g}", *[f"{x:.12g}" for x in r_[3:]]])
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def single(cfg):
    """my bounds at single e (zero width) in a box, against numbers printed by A_finite_D.md section 2: --at=E:M, with E a Fraction and M their m"""
    import multiprocessing as mp
    b = parse_box(cfg.box[0]); ok = True
    with mp.get_context("spawn").Pool(cfg.procs, initializer=worker_init, initargs=({b["name"]: b["poly"]},)) as pool:
        pts = [(Fraction(a.split(":")[0]), Fraction(a.split(":")[1])) for a in cfg.at]
        res = pool.map(interval_job, [(b["name"], e, e, b["lo"], b["hi"], b["r"], cfg.N, cfg.L, cfg.mutate, False) for e, _ in pts], chunksize=1)
    for (e, theirs), R in zip(pts, res):
        good = abs(float(R["nc"]) - float(theirs)) <= 6e-7
        print(f"D = {2 + 1 / e}: my |c| of the center {float(R['nc']):.9f} (+ change a {float(R['a']):.2e} in my ball, r {float(b['r']):.2e}), their m <= {float(theirs):.6f} (printed to 6 digits; mine must agree to 6e-7); e m^2 <= {float(R['cone']):.5e}; {'ok' if good else 'FAILS'}")
        ok = ok and good
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def planted(cfg):
    """float64 fields of c_change_89.make_fields (an FFT solver that shares nothing with this program) at the center and at perturbed points, against this
    program's bounds at the radius r times --rscale: |c| of the center, then |c(x')| <= m and |c(x') - c(x)| <= a for each perturbation of size r'"""
    import numpy as np
    b = parse_box(cfg.box[0]); e = Fraction(cfg.at[0]); mut = cfg.mutate; Pf = 40
    P = read_poly(b["poly"]); Lf = max(120, max(P["lay"].mu) + 39); rho = P["rho"]; cheb = Cheb(b["lo"], b["hi"]); rp = b["r"] * Fraction(cfg.rscale)
    s = float(cheb.s_of(fq(e)).mid()); K = P["K"]; Tm = [math.cos(m * math.acos(s)) for m in range(K)]
    Y0 = np.zeros((Pf + 1, 2 * Lf + 1), complex)
    ly = P["lay"]
    for m in range(K):
        for p in range(Pf + 1):
            for j in range(ly.n):
                z = P["Ym"][m][p][j]
                if z.real != 0 or z.imag != 0: Y0[p, Lf + ly.mu[j]] += Tm[m] * complex(float(z.real.mid()), float(z.imag.mid()))
    w0 = sum(Tm[m] * float(P["w"][m]) for m in range(K))
    fields = cc.make_fields(float(rho), float(e), Pf, Lf)
    f0 = fields(Y0, w0)
    nrm_ = lambda a: float(np.abs(a).sum())
    R = certify_interval(P, cheb, e, e, fq(rp), cfg.N, cfg.L, mut, False)
    print(f"e = {float(e):.8g}, r' = {float(rp):.3e}: float |c| {nrm_(f0['c']):.12f} (selection residual {f0['res']:.1e}); my |c| of the center <= {fmt(R['nc'], 12)}, m <= {fmt(R['m'], 12)}, a <= {float(R['a']):.3e}")
    ok = nrm_(f0["c"]) <= float(R["nc"]) * (1 + 1e-12) and float(R["nc"]) - nrm_(f0["c"]) < 1e-6 and f0["res"] < 1e-6
    rng = np.random.default_rng(89); odd = [m for m in range(-Lf, Lf + 1) if m % 2]; perts = []
    for tag in ("random", "low", "omega", "high"):
        y = np.zeros_like(Y0); dw = 0.0
        if tag == "random":
            for _ in range(400): y[rng.integers(0, 12), Lf + rng.choice(odd[len(odd) // 2 - 30:len(odd) // 2 + 30])] = rng.normal() + 1j * rng.normal()
        elif tag == "low": y[0, Lf + 1] = 1; y[0, Lf - 1] = 1j
        elif tag == "high": y[1, Lf + 3] = 1
        else: dw = 1.0
        perts.append((tag, y, dw))
    worst = 0.0
    for tag, y, dw in perts:
        sc = float(rp) / max(nrm_(y) + abs(dw), 1e-300)
        f1 = fields(Y0 + y * sc, w0 + dw * sc)
        da, mm = nrm_(f1["c"] - f0["c"]), nrm_(f1["c"])
        ra = da / float(R["a"]) if float(R["a"]) > 0 else math.inf; rm = mm / float(R["m"]); worst = max(worst, ra, rm)
        print(f"  {tag:7s}: |dc| = {da:.3e} against a = {float(R['a']):.3e} (ratio {ra:.4f}); |c'| = {mm:.9f} against m (ratio {rm:.9f})")
        ok = ok and da <= float(R["a"]) and mm <= float(R["m"])
    print(f"planted: largest actual/bound {worst:.4f} (must be <= 1): {'ok' if ok else 'FAILS'}")
    return 0 if ok else 1


def fit(cfg):
    """where e |c|^2 = rho, from the measured |c| at the nodes (data/cone_range_nodes.csv): polynomial fits of |c| in e of degrees 1 to 4 through la.polyfit
    (double-double least squares), the root of e c(e)^2 = rho in e beyond the data.  numerical evidence: an extrapolation, the spread is over the degree"""
    import csv
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "proof"))
    import la
    rows = list(csv.DictReader(open(cfg.csv)))
    e = np.array([float(r["e"]) for r in rows]); c = np.array([float(r["c_norm_center"]) for r in rows]); rho = float(Fraction(cfg.rho))
    t = e / 0.005; roots = []
    print(f"{len(e)} nodes, e from {e.min():.3e} to {e.max():.3e}, |c| from {c.max():.9f} down to {c.min():.9f}")
    for deg in (1, 2, 3, 4):
        co = la.polyfit(t, c, deg); res = np.polyval(co, t) - c
        f = lambda x: x * np.polyval(co, x / 0.005) ** 2 - rho
        xs = np.linspace(0.005, 0.2, 39001); fv = np.array([f(x) for x in xs]); k = int(np.argmax(fv >= 0))         # the first e beyond the data where e c^2 reaches rho
        lo, hi = xs[k - 1], xs[k]
        for _ in range(100):
            mid = (lo + hi) / 2
            if f(mid) < 0: lo = mid
            else: hi = mid
        roots.append(lo)
        print(f"degree {deg}: fit residual {np.abs(res).max():.2e}; |c|(0) = {co[-1]:.9f}; e |c|^2 = rho at e = {lo:.6f}, D = 2 + 1/e = {2 + 1 / lo:.2f}, |c| there {np.polyval(co, lo / 0.005):.5f}")
    ok = all(2 + 1 / r_ > 40 for r_ in roots)
    print(f"spread over the degree: D from {2 + 1 / max(roots):.2f} to {2 + 1 / min(roots):.2f}; at e = 0 the same condition gives D = 2 + |c|(0)^2/rho = {2 + co[-1] ** 2 / rho:.2f}")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "nodes", "single", "planted", "fit"))
    ap.add_argument("--box", action="append", default=[], help="NAME,LO,HI,POLY.json,JOINLOG[,SAMPLES_DIR,NODES]")
    ap.add_argument("--rho", default="41/1024")
    ap.add_argument("--sub", type=int, default=24)
    ap.add_argument("--N", type=int, default=100)
    ap.add_argument("--L", type=int, default=64)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--defect", type=int, default=3)
    ap.add_argument("--csv")
    ap.add_argument("--rscale", default="1")
    ap.add_argument("--noreach", action="store_true", help="skip the bisection for the largest radius (controls)")
    ap.add_argument("--at", action="append", default=[], help="E:M (single mode)")
    ap.add_argument("--mutate", choices=MUTATIONS)
    cfg = ap.parse_args()
    ctx.prec = 100
    if cfg.mode == "run": return run(cfg)
    if cfg.mode == "nodes": return nodes(cfg)
    if cfg.mode == "single": return single(cfg)
    if cfg.mode == "planted": return planted(cfg)
    if cfg.mode == "fit": return fit(cfg)
    raise SystemExit("not yet")


if __name__ == "__main__":
    sys.exit(main())
