"""review_box4_fields.py: the fields of proof/A_all.md sections 1 and 6 at a real e, order by order in the power, python-flint at 200 bits.

Written from the equations of section 1 alone (not from nk_point.py). All series are in v = u/rho: a stored coefficient is f_{j,mu} rho^j.
    c_j = rho/(2j) sum_a E_a c_(j-1-a)           (2Tc = c u E)
    W = cY,  Z_j = (2(j+1)/(2j+2+i mu w)) W_(j+1)/rho
    P_j = (Y Y)_j/2 + e rho (Z Z)_(j-1)/2
    (1+e1(2j+2)) E_j = P_j + e1 rho (E (P-E))_(j-1)
    F = (Y - A_e(cZ), Y_01 + Y_0-1),  A_e: (1+e(2j+1))/(2j+1+i mu w)
A field is a list over the power j of acb_poly in z = exp(i theta), coefficient m = mu + L."""
import json
from fractions import Fraction

import numpy as np
from flint import acb, acb_poly, arb, ctx

ctx.prec = 200


def cheb(s, K):
    t = [arb(1), s]
    while len(t) < K: t.append(2 * s * t[-1] - t[-2])
    return t[:K]


def center(poly, a, b, e, Jmax, L):
    """Y_j as acb_poly (index mu + L, zero beyond the stored harmonics) and w, at the exact fraction e of the box [a, b]"""
    c, h = (a + b) / 2, (b - a) / 2; s = (e - c) / h; arb_s = arb(s.numerator) / s.denominator
    T = cheb(arb_s, len(poly["w"]))
    w = sum((arb(v) * t for v, t in zip(poly["w"], T)), arb(0))
    rows = {}
    for t, yk in zip(T, poly["Y"]):
        for v in yk:
            j, mu = v[0], v[1]
            if j > Jmax or abs(mu) > L: continue
            z = acb(arb(v[2]) + v[4], arb(v[3]) + v[5])
            rows.setdefault(j, {}); rows[j][mu] = rows[j].get(mu, acb(0)) + z * t
    Y = []
    for j in range(Jmax + 1):
        co = [acb(0)] * (2 * L + 1)
        for mu, z in rows.get(j, {}).items(): co[mu + L] = z
        Y.append(acb_poly(co))
    return Y, w


class Ser:
    def __init__(s, L, n): s.L, s.n = L, n
    def conv(s, f, g, lo, hi, jout, shift=0):
        """sum over a in [lo, hi] of f_a g_(jout-a): the polynomial product, recentered to |mu| <= L"""
        acc = acb_poly([])
        for a in range(lo, hi + 1):
            if jout - a - shift < 0: continue
            acc += f[a] * g[jout - a - shift]
        co = acc.coeffs(); co = co[s.L:3 * s.L + 1]; co += [acb(0)] * (2 * s.L + 1 - len(co))
        return acb_poly(co)


def solve(Y, w, e, rho, Nj, L, mu_of=None):
    """E, c, W, Z, G = cZ for the powers j <= Nj (Z, G for j < Nj)"""
    S = Ser(L, Nj); mus = [m - L for m in range(2 * L + 1)]
    e = arb(e.numerator) / e.denominator if isinstance(e, Fraction) else e; e1 = e / (1 - e); rho = arb(rho.numerator) / rho.denominator if isinstance(rho, Fraction) else rho
    one = acb_poly([acb(0)] * L + [acb(1)])
    c, W, Z, P, E, PE, G = [], [], [], [], [], [], []
    zero = acb_poly([])
    for j in range(Nj + 1):
        # c_j, W_j
        if j == 0: c.append(one)
        else: c.append(S.conv(E, c, 0, j - 1, j - 1) * (rho / (2 * j)))
        W.append(S.conv(c, Y, 0, j, j))
        if j >= 1:   # Z_(j-1) from W_j
            co = W[j].coeffs(); co += [acb(0)] * (2 * L + 1 - len(co))
            Z.append(acb_poly([co[m] * (2 * j) / (2 * j + acb(0, mus[m]) * w) / rho for m in range(2 * L + 1)]))
        pj = S.conv(Y, Y, 0, j, j) * arb(0.5)
        if j >= 1: pj = pj + S.conv(Z, Z, 0, j - 1, j - 1) * (e * rho / 2)
        P.append(pj)
        ej = P[j] + (S.conv(E, PE, 0, j - 1, j - 1) * (e1 * rho) if j >= 1 else zero)
        E.append(ej * (1 / (1 + e1 * (2 * j + 2)))); PE.append(P[j] - E[j])
    for j in range(Nj): G.append(S.conv(c, Z, 0, j, j))
    return dict(E=E, c=c, W=W, Z=Z, G=G, P=P)


def residual(Y, w, e, fl, L, Nj):
    """F_Y,j as lists of complex balls (j < Nj) and the last component"""
    e = arb(e.numerator) / e.denominator if isinstance(e, Fraction) else e
    out = []
    for j in range(Nj):
        co = fl["G"][j].coeffs(); co += [acb(0)] * (2 * L + 1 - len(co)); yc = Y[j].coeffs() if j < len(Y) else []; yc += [acb(0)] * (2 * L + 1 - len(yc))
        out.append([yc[m] - co[m] * (1 + e * (2 * j + 1)) / (2 * j + 1 + acb(0, m - L) * w) for m in range(2 * L + 1)])
    ph = Y[0].coeffs(); ph += [acb(0)] * (2 * L + 1 - len(ph))
    return out, ph[L + 1] + ph[L - 1]


def norm(F, rho, lo=0, hi=None):
    """sum |F_jm| rho^j over j in [lo, hi) as an upper bound (balls)"""
    rows = F[lo:hi]; return sum((sum((abs(z) for z in r), arb(0)) for r in rows), arb(0))
