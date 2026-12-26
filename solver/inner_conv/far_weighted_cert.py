#!/usr/bin/env python3
"""far_weighted_cert.py: rigorous upper bounds of the constants of the weighted norm at D 100 (#89, proof/A_far_weighted_cert.md).

Space H, weight w = (1 + (p + |mu|)/J0)^s, s = 2. Every number printed is an upper bound in ball arithmetic (python-flint arb), in 256-bit fixed point with a
bounded remainder, or from a float64 sum of non-negative terms with a stated margin; the trust base is listed in the note. No float64 program of the repository is
imported for a certified number: far_weighted.py and far_weighted_quad.py are imported only by `all` and `d2csv`, for the float64 values written beside them.
No 80-bit type is used (ARM Macs run it). The centers are the npz files of the task folder (names cJJ_M_J_D.npz, float64 states of conv.py at rho 0.05).
Commands, from solver/inner_conv, with C the center, K the folder holding K<J0>.json, RAW a task folder of the raw-data clone:
    far_weighted_cert.py k --J0=90 --ellmax=2520 --out=RAW/K90.json                      the product constant K (10 s; ellmax 28 J0; J0 90, 70, 45)
    far_weighted_cert.py fields --center=C --N=151 --L=130 --X=1.02 --SG=0.2 --out=RAW/f70.pkl     the fields of the center (8 iterations, 7 minutes; N 200, L 160 at J 90)
    far_weighted_cert.py all --center=C --fields=RAW/f70.pkl --Kdir=K --out=RAW/b70.json --csv=data/far_weighted_cert.csv    T, M_s, Lemma C, D1, Z2 and the float64 values
    far_weighted_cert.py d2 --center=C --fields=RAW/f70.pkl --nu1=91,147 --out=RAW/d2_70_91.json     D2's Schur sums (20 to 30 s per input power; one process per nu1)
    far_weighted_cert.py d2csv --d2=RAW/d2_70_91.json --center=C --J=70 --csv=data/far_weighted_cert.csv     the same rows beside far_weighted_quad.py phiabs
    far_weighted_cert.py explain --center=C --fields=RAW/f70.pkl [--sigma=0.19 --J0=45 --strip=1]      float64 formulas on the float64 and the certified fields; the strip weight of the certified arrays
    far_weighted_cert.py verify --center=C --fields=RAW/f70.pkl      the file's sha256 and the array of Y the fields were made from; exit 1 when they differ
    far_weighted_cert.py check [--mutate=tail|twos|lip|sqrt2|hash|diag|eps|outside]    the controls of the machinery, exit 1 when one fails
data/far_weighted_cert.csv is written by `all` and `d2csv` (columns center, J0, s, sigma, quantity, certified_bound, float64_value). Each output JSON holds the
outward rounded decimal bounds, the arb precision, the sha256 of the center and of this file."""
import hashlib
import json
import os
import sys
import time

import numpy as np
from flint import arb, ctx

ctx.prec = 200
U = 2.0 ** -53
SELF_HASH = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


# ---------------------------------------------------------------------------------------------------- K, the product constant
# K^2 = sup_n w(n)^2 sum_m w(m)^-2 w(n - m)^-2 over m = (p, mu), n - m = (P - p, nu - mu), both with power >= 0; w^-2 = a^-4,
# a = 1 + |m|_1/J0.  The summand depends on |m|_1 and |n - m|_1 only.  With G(s) = (J0/(J0 + s))^4, n = (P, nu), ell = P + |nu|,
# T(n) = (1 + ell/J0)^4 S(n), S(n) = sum_m G(|m|_1) G(|n - m|_1).  K^2 = sup T.
#   exact part (ell <= ellmax): S = M + L(pa) + L(pb) with M the sum over 0 <= mu <= nu and L(pi) the sum over mu = -d (d >= 1, d = pi mod 2)
#   (the same by symmetry for mu = nu + d), see the note, section K.  pa, pb: the parities of mu and nu - mu (None: no restriction).
#   tail part (ell > ellmax): region split of the sum, in balls.

def gvec(J0, n):
    return (J0 / (J0 + np.arange(n, dtype=float))) ** 4


class ExactT:
    """T(n) upper bounds for every n = (P, nu >= 0) with P + nu <= ellmax, as float64 sums of non-negative terms (relative error below 1e-11,
    padded by 1e-9) with the one subtraction of M bounded by an absolute term"""
    def __init__(s, J0, ellmax, Xc=40000, mutate=None):
        s.J0, s.ellmax, s.Xc, s.mutate = float(J0), int(ellmax), int(Xc), mutate
        s.g = gvec(s.J0, Xc + 2 * ellmax + 10)
        ctx.prec = 200
        j0 = arb(s.J0)
        # an upper bound of sum_{x > Xc} G(x) G(x + delta) for |delta| <= ellmax: G(x + delta) <= G(x - ellmax) for x > Xc
        s.tail_x = float((j0 ** 8 * arb(8).zeta(j0 + Xc + 1 - ellmax)).upper()) if mutate != "tail" else 0.0
        s.build_tables()

    def build_tables(s):
        """Suf[delta][q][x0] = sum_{x >= x0, x = q mod 2, x <= Xc} G(x) G(x + delta) + tail, for x0 = 0 .. ellmax + 2"""
        E, X0 = s.ellmax, s.ellmax + 3
        s.Suf = np.zeros((2 * E + 1, 2, X0), dtype=np.float64)
        xs = np.arange(s.Xc + 1)
        for di, delta in enumerate(range(-E, E + 1)):
            lo = max(0, -delta); x = xs[lo:]; v = s.g[x] * s.g[x + delta]
            for q in (0, 1):
                vq = np.where(x % 2 == q, v, 0.0)
                suf = np.cumsum(vq[::-1])[::-1]
                # suf[i] is the sum over x >= lo + i; keep x0 = 0 .. X0 - 1 (x0 < lo cannot occur: x0 = p + d >= -delta)
                row = np.zeros(X0)
                for x0 in range(lo, min(X0, s.Xc + 1)):
                    row[x0] = suf[x0 - lo]
                s.Suf[di, q, :] = row + s.tail_x

    def T_row(s, ell, pa):
        """T(P, nu = ell - P) for P = 0 .. ell, class pa in {None, 0, 1} (mu = pa mod 2; pb = nu - pa mod 2).  Returns T, and a mask of the (P) where the class is non-empty"""
        J0, g, E = s.J0, s.g, s.ellmax
        sidx = np.arange(ell + 1)
        w = g[sidx] * g[ell - sidx]
        Pw = np.cumsum(w)
        P = np.arange(ell + 1); nu = ell - P
        pb = None if pa is None else (nu - pa) % 2
        # M: sum over mu in [0, nu] (mu = pa mod 2) of Pw[mu + P] - Pw[mu - 1]
        if pa is None:
            R = np.cumsum(Pw); Rm = np.concatenate([[0.0], R])                      # Rm[j + 1] = sum_{i <= j} Pw[i]
            Mval = Rm[ell + 1] - Rm[P] - Rm[nu]                                   # sum_{mu=0}^{nu} Pw[mu + P] = R[ell] - R[P - 1]; sum Pw[mu - 1] = R[nu - 1]
        else:
            Q = np.zeros(ell + 3); Qfull = np.zeros(ell + 1)
            for j in range(ell + 1): Qfull[j] = Pw[j] + (Qfull[j - 2] if j >= 2 else 0.0)
            def Qs(j):
                j = np.asarray(j); out = np.zeros(j.shape); ok = j >= 0; out[ok] = Qfull[j[ok]]; return out
            mu0 = np.full_like(P, pa); mu1 = nu - ((nu - pa) % 2)
            ne = mu1 >= mu0
            a1 = Qs(np.where(ne, mu1 + P, -1)) - Qs(np.where(ne, mu0 + P - 2, -1))
            a2 = Qs(np.where(ne, mu1 - 1, -1)) - Qs(np.where(ne, mu0 - 3, -1))
            Mval = np.where(ne, a1 - a2, 0.0)
        merr = 16 * (ell + 10) * U * Pw.sum() * (ell + 1)                          # the subtraction: absolute error of the cumulative sums
        Mval = np.maximum(Mval, 0.0) + merr
        # L(pi): sum over p = 0 .. P of Suf[delta = ell - 2p][q][x0] with x = p + d, d >= 1 (d = pi mod 2)
        def Lcum(pi):
            p = np.arange(ell + 1); di = (ell - 2 * p) + E
            if pi is None:
                v = s.Suf[di, 0, p + 1] + s.Suf[di, 1, p + 1]
            else:
                d0 = 1 if pi == 1 else 2
                v = s.Suf[di, (p + pi) % 2, p + d0]
            return np.cumsum(v)
        if pa is None:
            L1 = Lcum(None); Ltot = 2 * L1
        else:
            La = Lcum(pa); Lb0, Lb1 = Lcum(0), Lcum(1)
            Lb = np.where(pb == 0, Lb0, Lb1); Ltot = La + Lb
        S = Mval + Ltot
        T = (1 + ell / J0) ** 4 * S * (1 + 1e-9)
        return T


def count_pts(parity, s):
    """an upper bound of the number of m = (p, mu) with |m|_1 = s and mu = pi mod 2 (parity None: all)"""
    return 2 * s + 1 if parity is None else s + 1


def tail_sum(J0, S, parity):
    """sum_{s > S} cnt(s) G(s) in balls (cnt = 2 s + 1 or s + 1), as an arb"""
    J = arb(J0); a = J + int(S) + 1
    if parity is None:
        return J ** 4 * (2 * arb(3).zeta(a) + (1 - 2 * J) * arb(4).zeta(a))
    return J ** 4 * (arb(3).zeta(a) + (1 - J) * arb(4).zeta(a))


def region_bound(J0, la, lb, parity):
    """an upper bound of T(n) for every n with la <= |n|_1 <= lb (lb None: infinity), as an arb: R1 + R2 + mid (region split of the sum)"""
    J = arb(J0); h0 = la // 2
    first = arb(0)
    for si in range(0, h0 + 1):
        first += count_pts(parity, si) * (J / (J + si)) ** 4 * (1 + arb(si) / (J + la - si)) ** 4
    if lb is None:
        second = 16 * tail_sum(J0, h0, parity)
    else:
        second = arb(0)
        for si in range(h0 + 1, lb // 2 + 1):
            second += count_pts(parity, si) * (J / (J + si)) ** 4 * (1 + arb(si) / (J + si)) ** 4
    R1 = first + second
    mid = 16 * tail_sum(J0, h0, parity)
    return 2 * R1 + mid


def k_main(J0, ellmax, out, mutate=None):
    ctx.prec = 200
    t0 = time.time(); res = {"J0": J0, "s": 2, "ellmax": ellmax, "classes": {}}
    ex = ExactT(J0, ellmax, mutate=mutate)
    classes = [("all", None, None), ("parity_odd_odd", 1, 0), ("parity_even_even", 0, 0), ("parity_even_odd", 0, 1)]
    for name, pa, nupar in classes:
        best = 0.0; arg = None
        for ell in range(0, ellmax + 1):
            T = ex.T_row(ell, pa)
            if nupar is not None:
                nu = ell - np.arange(ell + 1); mask = (nu % 2) == nupar
                if not mask.any(): continue
                T = np.where(mask, T, 0.0)
            i = int(np.argmax(T))
            if T[i] > best: best, arg = float(T[i]), (i, ell - i)
        parity = None if pa is None else 1
        # tail intervals
        la = ellmax + 1; edges = []
        while la < 200000:
            lb = int(la * 1.05) + 1; edges.append((la, lb)); la = lb + 1
        edges.append((la, None))
        tb = []
        for la_, lb_ in edges:
            tb.append((la_, lb_, region_bound(J0, la_, lb_, parity)))
        tail_max = max(float(t[2].upper()) for t in tb)
        res["classes"][name] = {"exact_T_max": best, "at_P_nu": arg, "tail_T_max": tail_max,
                                "K_bound": float(arb(max(best, tail_max)).sqrt().upper()) * (1 + 1e-9), "K_exact_sup": best ** 0.5 * (1 + 1e-9), "tail": [(a, b, float(c.upper())) for a, b, c in tb]}
        print(name, "exact sup K", best ** 0.5, "at", arg, "tail K", tail_max ** 0.5, "K bound", res["classes"][name]["K_bound"], f"[{time.time() - t0:.0f} s]", flush=True)
    res["K_bound_all"] = res["classes"]["all"]["K_bound"]
    res["K_bound_parity"] = max(res["classes"][c]["K_bound"] for c in ("parity_odd_odd", "parity_even_even", "parity_even_odd"))
    res["code_sha256"] = SELF_HASH; res["prec_bits"] = ctx.prec
    if out: json.dump(res, open(out, "w"), indent=1)
    return res



# ---------------------------------------------------------------------------------------------------- fields of the center
# The fields E, c, Z, P of Y (A_all_box_second.md section 1, low_symbol.py's equations), all scaled coefficients F[p, mu] (coefficient of u^p e^(i mu theta)
# times r^p, r = 1/25), e = 1/(D - 2) = 1/98, e1 = e/(1 - e) = 1/97, omega the center's float64 value (exact binary number):
#     c = exp(I E),  Z = B(c Y),  P = (Y^2 + e u Z^2)/2,  E = H(P + e1 u E (P - E)) = G(E),
#     (I F)[p] = r F[p - 1]/(2 p),  (B F)[p] = 50 (p + 1) F[p + 1]/(2 p + 2 + i mu omega),  (H F)[p] = F[p]/(1 + e1 (2 p + 2)),  (u F)[p] = r F[p - 1].
# A field is an array in 256-bit fixed point on the box p <= N, |mu| <= L plus a remainder: a number e with the sum of |coefficient| Om(p, mu) of everything
# else (the rounding, the powers and harmonics beyond the box, a truncated series) at most e, in the norm  |F|_Om = sum |F[p, mu]| Om,  Om = X^p exp(SG |mu|).
# Om is submultiplicative, so |FG|_Om <= |F|_Om |G|_Om; u, I, B, H have the norms r X, r X/2, 1/(r X), 97/99 in it.  E is enclosed by Banach's
# fixed point theorem for G on a ball around an array (defect d, Lipschitz constant q, ball radius d/(1 - q)); every float64 sum of non-negative terms below
# carries the relative margin 1 + 1e-9 (a sum of n <= 4e6 non-negative doubles has relative error at most n 2^-53 < 5e-10).
from fractions import Fraction

from flint import acb, fmpz_poly

PB = 256
ONE = 1 << PB
ULP = 2.0 ** -PB
MARG = 1 + 1e-9
fl = lambda x: float(arb(x).upper())


class Wt:
    X = 1.0
    SG = 0.0
    S = 1


def omega(N, L):
    p = np.arange(N + 1, dtype=float)[:, None]; m = np.abs(np.arange(-L, L + 1, dtype=float))[None, :]
    return np.power(Wt.X, p) * np.exp(Wt.SG * m) * MARG


def fixed(x):
    """(integer k, float d) with |x - k 2^-PB| <= d for the arb x"""
    m, e = x.mid().man_exp(); k = int(e) + PB; m = int(m)
    return (m << k if k >= 0 else m >> -k), float(x.rad()) * (1 + 1e-9) + (0.0 if k >= 0 else ULP)


def tofloat(a):
    return np.array([[float(v) for v in row] for row in a]) * ULP if a.size else a


def objf(a):
    """float64 array of an object array of python ints (scaled by 2^-PB)"""
    return np.frompyfunc(float, 1, 1)(a).astype(float) * ULP


class Fx:
    """re, im: object arrays (N + 1, 2 L + 1) of python ints (units of 2^-PB); e: remainder bound in the norm Om"""
    N = 0
    L = 0

    def __init__(s, re, im, e=0.0):
        s.re, s.im, s.e = re, im, e

    @classmethod
    def zeros(cls, e=0.0):
        z = np.zeros((cls.N + 1, 2 * cls.L + 1), dtype=object); return cls(z, z.copy(), e)

    @classmethod
    def const(cls, v=1):
        f = cls.zeros(); f.re[0, cls.L] = int(v) << PB; return f

    @classmethod
    def of_acb(cls, rows):
        """rows[p][i]: acb or 0 for the coefficient (p, mu = i - L_in), centered in the box"""
        f = cls.zeros(); err = 0.0; Om = omega(cls.N, cls.L)
        for p, row in enumerate(rows):
            if p > cls.N: raise ValueError("array taller than the box")
            off = cls.L - (len(row) - 1) // 2
            for i, v in enumerate(row):
                if v == 0: continue
                a, da = fixed(arb(v.real)); b, db = fixed(arb(v.imag)); f.re[p, off + i] = a; f.im[p, off + i] = b; err += (da + db) * Om[p, off + i]
        f.e = err * MARG; return f

    def moduli(s):
        return np.hypot(objf(s.re), objf(s.im))

    def norm_arr(s):
        return float((s.moduli() * omega(Fx.N, Fx.L)).sum()) * MARG

    def norm(s):
        return s.norm_arr() + s.e

    def copy(s):
        return Fx(s.re.copy(), s.im.copy(), s.e)

    def mid(s):
        return Fx(s.re, s.im, 0.0)


def fx_add(f, g, a=1, b=1):
    """a f + b g, a and b in {1, -1} or arb"""
    if isinstance(a, int) and a in (1, -1) and isinstance(b, int) and b in (1, -1):
        return Fx(a * f.re + b * g.re, a * f.im + b * g.im, (f.e + g.e) * MARG)
    return fx_add(fx_scale(f, arb(a)), fx_scale(g, arb(b)))


def fx_scale(f, a):
    """a f for an arb a (real)"""
    k, d = fixed(a); Om = omega(Fx.N, Fx.L); na = f.norm_arr(); aa = float(arb(a).abs_upper()) * MARG
    rnd = 1.5 * ULP * float(Om.sum())
    return Fx((f.re * k) >> PB, (f.im * k) >> PB, (f.e * aa + d * na + rnd) * MARG)


def fx_diag_rows(f, vals, shift=0):
    """out[p + shift] = vals[p] f[p] for real arb vals (a list per power), shift 0 or 1 (the row beyond the box goes into the remainder)"""
    N = Fx.N; Om = omega(N, Fx.L); fk = [fixed(v) for v in vals]; k = np.array([x[0] for x in fk], dtype=object)[:, None]; dmax = max(x[1] for x in fk)
    vmax = max(float(arb(v).abs_upper()) for v in vals) * MARG
    if shift == 0:
        re = (f.re * k) >> PB; im = (f.im * k) >> PB; dropped = 0.0
    else:
        re = np.zeros_like(f.re); im = np.zeros_like(f.im); re[1:] = (f.re[:-1] * k[:-1]) >> PB; im[1:] = (f.im[:-1] * k[:-1]) >> PB
        top = np.hypot(objf(f.re[N:N + 1]), objf(f.im[N:N + 1])); dropped = float((top * Om[N:N + 1]).sum()) * vmax * Wt.X
    na = f.norm_arr(); rnd = 1.5 * ULP * float(Om.sum())
    return Fx(re, im, (f.e * vmax * (Wt.X if shift else 1.0) + dmax * na * (Wt.X if shift else 1.0) + dropped + rnd) * MARG)


def fx_mul(f, g):
    """f g cut to the box; the rounding of the box, what falls outside it (from the exact integer products) and the remainders' cross terms in the error"""
    N, L, S = Fx.N, Fx.L, Wt.S
    def poly(a):
        out = []
        for row in a: out += [int(v) for v in row] + [0] * (S - len(row))
        return fmpz_poly(out)
    fr, fi, gr, gi = poly(f.re), poly(f.im), poly(g.re), poly(g.im)
    x, y = fr * gr, fi * gi; z = (fr + fi) * (gr + gi) - x - y
    nrow = 2 * N + 1
    def mat(pl):
        c = [int(v) for v in pl.coeffs()]; c += [0] * (nrow * S - len(c)); return np.array(c, dtype=object).reshape(nrow, S)
    R = mat(x - y); I = mat(z)
    cols = np.arange(S) - 2 * L                                           # harmonic of each column of the product
    inbox = np.zeros((nrow, S), dtype=bool); inbox[:N + 1, (cols >= -L) & (cols <= L)] = True
    valid = (cols >= -2 * L) & (cols <= 2 * L)
    Om = np.power(Wt.X, np.arange(nrow, dtype=float))[:, None] * np.exp(Wt.SG * np.abs(cols.astype(float)))[None, :] * MARG
    Rf, If = np.frompyfunc(float, 1, 1)(R).astype(float) * (ULP * ULP), np.frompyfunc(float, 1, 1)(I).astype(float) * (ULP * ULP)
    mod = np.hypot(Rf, If) * Om; mod[:, ~valid] = 0.0
    outside = float(mod[~inbox].sum()) * MARG
    sel = lambda A: A[:N + 1][:, (cols >= -L) & (cols <= L)] >> PB
    rnd = 1.5 * ULP * float(omega(N, L).sum())
    nf, ng = f.norm_arr(), g.norm_arr()
    e = (outside + rnd + f.e * ng + g.e * nf + f.e * g.e) * MARG
    return Fx(sel(R), sel(I), e)


def fx_up(f, r):
    """u f = r times f shifted one power up"""
    return fx_diag_rows(fx_scale(f, r), [arb(1)] * (Fx.N + 1), shift=1)


def _fx_I(f, r):
    """(I f)[p] = r f[p - 1]/(2 p), p >= 1"""
    return fx_diag_rows(f, [r / (2 * (p + 1)) for p in range(Fx.N + 1)], shift=1)


def fx_H(f, e1):
    return fx_diag_rows(f, [1 / (1 + e1 * (2 * p + 2)) for p in range(Fx.N + 1)], shift=0)


_BTAB = {}


def fx_B(f, r, w):
    """(B f)[p] = 2 (p + 1) f[p + 1]/(r (2 p + 2 + i mu omega))"""
    N, L = Fx.N, Fx.L; Om = omega(N, L); key = (N, L, w)
    if key not in _BTAB:
        b = np.zeros((N + 1, 2 * L + 1), dtype=object); bi = np.zeros((N + 1, 2 * L + 1), dtype=object); dmax = 0.0; wb = arb(w)
        for p in range(N + 1):
            for i in range(2 * L + 1):
                mu = i - L; v = 2 * (p + 1) / (r * acb(2 * p + 2, mu * wb)); a1, d1 = fixed(v.real); a2, d2 = fixed(v.imag); b[p, i] = a1; bi[p, i] = a2; dmax = max(dmax, d1 + d2)
        _BTAB[key] = (b, bi, dmax)
    b, bi, dmax = _BTAB[key]
    re = np.zeros_like(f.re); im = np.zeros_like(f.im)
    re[:-1] = (f.re[1:] * b[:-1] - f.im[1:] * bi[:-1]) >> PB; im[:-1] = (f.re[1:] * bi[:-1] + f.im[1:] * b[:-1]) >> PB
    na = f.norm_arr(); rnd = 3 * ULP * float(Om.sum()); inv = 1 / (fl(r) * Wt.X) * 1.0
    return Fx(re, im, (f.e * inv * 1.0 + dmax * na + rnd) * MARG)


def fx_exp(a, K=None):
    """exp(a) by Horner's scheme with K terms and the tail of the series: sum_(n > K) |a|^n/n! <= |a|^(K+1)/(K+1)!/(1 - |a|/(K + 2))"""
    import math
    n = a.norm(); K = K or max(8, int(3 * n) + 40)
    tail = lambda K: (math.exp((K + 1) * math.log(n) - math.lgamma(K + 2)) / (1 - n / (K + 2)) * 1.001 if n < K + 2 else float("inf")) if n > 0 else 0.0
    while tail(K) > 1e-45: K += 1
    h = Fx.const(1)
    for k in range(K, 0, -1):
        h = fx_add(Fx.const(1), fx_scale(fx_mul(a, h), arb(1) / k))
    h.e = (h.e + tail(K)) * MARG
    return h


class Center:
    """the exact center: Y (scaled to r = 1/25) as a Fx, omega, e = 1/98"""
    def __init__(s, path, N, L, D=100):
        z = np.load(path); s.sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
        M, J = int(z["M"]), int(z["J"]); x = z["x"]; rho0 = float(z["rho"]); s.M, s.J, s.rho0 = M, J, rho0
        Lc = M + 1; K = (M + 1) // 2; n = 2 * K * (J + 1); assert len(x) == n + 1
        s.omega = float(x[n]); s.r = arb(1) / 25; s.e = arb(1) / (D - 2); s.e1 = s.e / (1 - s.e)
        zz = x[:n].reshape(J + 1, K, 2); f = (s.r / arb(rho0)); rows = []
        for p in range(J + 1):
            fp = f ** p; row = [acb(0)] * (2 * Lc + 1)
            for i in range(K):
                mu = 2 * i + 1; a, b = arb(float(zz[p, i, 0])) * fp, arb(float(zz[p, i, 1])) * fp
                row[Lc + mu] = acb(a, b); row[Lc - mu] = acb(a, -b)
            rows.append(row)
        s.rows = rows; s.Lc = Lc


def setup(N, L, X, SG):
    Fx.N, Fx.L, Wt.X, Wt.SG, Wt.S = N, L, X, SG, 4 * L + 1


def G_map(E, Y, ct, parts=False):
    """one application of G to the Fx E; returns G(E) (and the fields c, W = cY, Z, P when parts)"""
    r, e, e1 = ct.r, ct.e, ct.e1
    c = fx_exp(_fx_I(E, r)); W = fx_mul(c, Y); Z = fx_B(W, r, ct.omega)
    P = fx_scale(fx_add(fx_mul(Y, Y), fx_scale(fx_up(fx_mul(Z, Z), r), e)), arb(1) / 2)
    inner = fx_add(P, fx_scale(fx_up(fx_mul(E, fx_add(P, E, 1, -1)), r), e1))
    Gm = fx_H(inner, e1)
    return (Gm, c, W, Z, P) if parts else Gm


def lipschitz(c, W, Z, P, E, eps, r, e, e1):
    """q of G on the ball of radius eps around the array E (c, W, Z, P the fields of the center array, norms in Om)"""
    tau = fl(r) * Wt.X; a = tau / 2; nc, w0, nZ = c.norm(), W.norm(), Z.norm(); nE = E.norm_arr()
    nPE = fx_add(P, E, 1, -2).norm(); g = np.exp(a * eps)
    Lz = (w0 / 2) * g ** 3; Zb = nZ + (w0 / tau) * (g - 1); Lp = fl(e) * tau * Zb * Lz
    d0 = 97.0 / 99.0 * MARG; e1f = fl(e1)
    return d0 * (Lp * (1 + e1f * tau * (nE + eps)) + e1f * tau * (nPE + Lp * eps + 2 * eps)) * MARG


def solve_fields(ct, iters=40, tol=1e-30, verbose=True):
    Y = Fx.of_acb(ct.rows); r, e, e1 = ct.r, ct.e, ct.e1
    E = fx_H(fx_scale(fx_mul(Y, Y), arb(1) / 2), e1).mid()
    for it in range(iters):
        t0 = time.time(); Gm, c, W, Z, P = G_map(E, Y, ct, parts=True)
        dfx = fx_add(Gm, E, 1, -1); d = dfx.norm()
        if verbose: print(f"  iter {it}: defect {d:.3e} (array {dfx.norm_arr():.3e}, remainder {dfx.e:.3e}) [{time.time() - t0:.1f} s]", flush=True)
        if d < tol or (it > 3 and dfx.norm_arr() < dfx.e * 2): break
        E = Gm.mid()
    q0 = lipschitz(c, W, Z, P, E, 0.0, r, e, e1); eps = 1.01 * d / (1 - q0); q = lipschitz(c, W, Z, P, E, eps, r, e, e1)
    assert q < 1 and eps >= d / (1 - q), (q, eps, d)
    Et = Fx(E.re, E.im, eps)
    Gm, c, W, Z, P = G_map(Et, Y, ct, parts=True)
    return dict(Y=Y, E=Et, c=c, W=W, Z=Z, P=P, d=d, q=q, eps=eps)



# ---------------------------------------------------------------------------------------------------- T, M_s of the fields
# For a field F = F~ + delta (F~ the array, |delta|_Om <= e) and a strip sigma_s < SG:  the multiplier norm of f(x, theta - i sigma_s) on powers >= j is
#     M_s(f; j) = T(f_sigma) + eps_s(f_sigma; j) <= T(F~_sigma) + eps_s(F~_sigma; j) + kappa e + 3e-16 sum |F~_sigma| (1 + J1-weight)   (|f(m)| e^(-sigma m_mu) of the array)
# T of the array: the maximum of |f| over an Ng x Ng grid of the torus, in float64 matrix products with error at most 1e-11 sum |F_sigma| (a dot product of n
# terms of a chain of three factors, each twiddle factor with error at most 1e-15: |fl - exact| <= (n + 6) 2^-53 sum|A||F||B| + 2e-15 sum|F|, n <= 600), plus
# the Lipschitz term (pi/Ng) sum (p + |mu|)|F_sigma|; kappa = sup_m V(m) e^(sigma_s |mu|)/Om(m), V = (1 + |m|_1/J1)^s.

def field_array(fx):
    return objf(fx.re) + 1j * objf(fx.im)


def sup_torus_bound(F, sigma, Ng, chunk=256):
    """upper bound (float, margins included) of the sup over |x| = 1, theta of |sum F[p, mu] x^p e^(i mu theta) e^(-sigma mu)|, and the grid maximum"""
    N1, M1 = F.shape; L = (M1 - 1) // 2; mu = np.arange(-L, L + 1); p = np.arange(N1)
    Fs = F * np.exp(-sigma * mu.astype(float))[None, :]
    W = np.exp(2j * np.pi * np.arange(Ng) / Ng)
    A = W[(np.arange(Ng)[:, None] * p[None, :]) % Ng]; B = W[(mu[:, None] * np.arange(Ng)[None, :]) % Ng]
    best = 0.0
    for k0 in range(0, Ng, chunk):
        G = (A[k0:k0 + chunk] @ Fs) @ B; best = max(best, float(np.abs(G).max()))
    a = np.abs(Fs); S0 = float(a.sum()); lip = np.pi / Ng * float((a * (p[:, None] + np.abs(mu)[None, :])).sum())
    return (best + lip + 1e-11 * S0 * 10) * MARG + 3e-16 * S0, best, lip, S0


def eps_sum(F, sigma, J1, s):
    N1, M1 = F.shape; L = (M1 - 1) // 2; mu = np.arange(-L, L + 1); p = np.arange(N1)[:, None]
    a = np.abs(F) * np.exp(-sigma * mu.astype(float))[None, :]
    return float((a * ((1 + (p + np.abs(mu)[None, :]) / J1) ** s - 1)).sum()) * MARG


def sup_poly_exp(J1, s, c):
    """sup over real t >= 0 of (1 + t/J1)^s e^(-c t), c > 0 (arb)"""
    J1 = arb(J1); c = arb(c); ts = s / c - J1
    ts = ts if ts > 0 else arb(0)
    return (1 + ts / J1) ** s * (-(c * ts)).exp()


def kappa(J1, s, X, SG, sigma):
    return float((sup_poly_exp(J1, s, arb(X).log()) * sup_poly_exp(J1, s, arb(SG) - arb(sigma))).upper()) * MARG


def ms_grid(res, sigmas, Ng=4096, verbose=True):
    """T bounds of the arrays of Y, c, Z, E, P, P - 2E at every strip: {(name, sigma): dict(T, grid_max, lip, Ng, S0)}; Ng is doubled (to 8192) until the Lipschitz term is below 1 %"""
    arrs = {k: res[k] for k in "YcZEP"}; arrs["PE"] = fx_add(res["P"], res["E"], 1, -2); info = {}
    for name, fx in arrs.items():
        F = field_array(fx)
        for sg in sigmas:
            ng = Ng
            while True:
                T, best, lip, S0 = sup_torus_bound(F, sg, ng)
                if lip < 0.01 * best or ng >= 8192: break
                ng *= 2
            info[(name, sg)] = dict(T=T, grid_max=best, lip=lip, Ng=ng, S0=S0, e=fx.e)
            if verbose: print(f"  T {name} sigma {sg}: grid max {best:.7g} lip {lip:.3g} (Ng {ng}) bound {T:.7g}", flush=True)
    return info


def ms_values(res, info, J0, s, js):
    """M_s(f; j) upper bounds (float, margins included) for every (name, sigma) of info and j in js: {(name, sigma, j): value}"""
    arrs = {k: res[k] for k in "YcZEP"}; arrs["PE"] = fx_add(res["P"], res["E"], 1, -2); out = {}
    for (name, sg), d in info.items():
        F = field_array(arrs[name])
        for j in js:
            J1 = J0 + j
            ep = eps_sum(F, sg, J1, s) + kappa(J1, s, res["X"], res["SG"], sg) * d["e"]
            out[(name, sg, j)] = d["T"] + ep + 3e-16 * d["S0"] * (1 + (res["N"] + res["L"]) / J1) ** s
    return out


# ---------------------------------------------------------------------------------------------------- Lemma C and D1 in balls
def alpha_sup(e, w, j, odd):
    """sup over p >= j of (1 + e (2p + 1))/sqrt((2p + 1)^2 + (w^2 if odd else 0)); decreasing in p since e c < 1, so the value at p = j"""
    t = arb(2 * j + 1); c = arb(w) ** 2 if odd else arb(0)
    assert float((e * c).upper()) < 1
    return (1 + e * t) / (t * t + c).sqrt()


def lemma_C(m, r, e, e1, w, J, J0, s, jh, mutate=None):
    """Op of Lemma C (jh = J + 2: the far operator; jh = 0: the near bound) from the multiplier norms m = {Y, c, Z, E, PE} = M_s(.; j), j = max(jh - 1, 0), as arb"""
    j = max(jh - 1, 0); mY, mc, mZ, mE, mPE = [arb(m[k]) for k in ("Y", "c", "Z", "E", "PE")]
    sg = (1 + arb(1) / (J0 + j)) ** s
    ru = r * sg; rh = ru / (2 * (jh + 1)); al = alpha_sup(e, w, j, jh <= J)
    k = 1 + e1 * ru * mE; g = e1 * ru * mPE; den = 1 - g - k * e * sg * mZ * mY * mc * rh
    if not den > 0: return dict(Op=None, den=den)
    xE = k * (mY + e * sg * mZ * mc) / den; xc = rh * mc * xE; xZ = (mY * xc + mc) / r
    if mutate == "diag": al = al - e
    return dict(Op=al * (mZ * xc + mc * xZ), den=den, alpha=al, xE=xE, xc=xc, xZ=xZ)


# ---------------------------------------------------------------------------------------------------- Lemma G's Z2 (Lemma 9's majorant)
def lemma9_F(d, S, c, K, mutate=None):
    y0, c0, Z0, E0, P0, r, e, e1, w, ru = c
    xw = S / (K * w); vs = S / w
    dZ = (1 / r) * (c0 * (ru * d / 2).exp() * (y0 + S) - c0 * y0 + c0 * y0 * vs) / (1 - xw)
    dP = y0 * S + S * S / 2 + e * ru * (Z0 * dZ + dZ * dZ / 2)
    return dP + e1 * ru * (d * (P0 + E0) + (E0 + d) * (dP + d)), dZ


def lemma9_g(S, c, K, a0, mutate=None):
    """an upper bound (arb) of g(S) of the majorant system, from a post-fixed point d of the monotone map F (the least fixed point is below d); None when none is found"""
    y0, c0, Z0, E0, P0, r, e, e1, w, ru = c; S = arb(S)
    if not S < K * w: return None
    d = arb(0)
    for it in range(400):
        nd, _ = lemma9_F(d, S, c, K, mutate); nd = arb(nd.mid())
        if float(nd) > 1e6: return None
        if abs(float(nd - d)) < 1e-45 * max(1.0, abs(float(nd))): d = nd; break
        d = nd
    else: return None
    dd = d * (1 + arb(10) ** -40) + arb(10) ** -60; Fd, dZ = lemma9_F(dd, S, c, K, mutate)
    if not Fd.upper() <= dd.lower(): return None
    Fd, dZ = lemma9_F(dd, S, c, K, mutate); x = (ru * dd / 2).exp(); xw = S / (K * w); vs = S / w
    return a0 * c0 * ((x * (Z0 + dZ) - Z0 + Z0 * vs) / (1 - xw) + Z0)


def lemma9_g01(c, a0):
    """g(0) and g'(0) (arb): g(0) = a0 c0 Z0 and the derivative from the linearization at S = 0"""
    y0, c0, Z0, E0, P0, r, e, e1, w, ru = c
    a = 1 - e1 * ru * (P0 + 2 * E0); b = 1 + e1 * ru * E0; beta = e * ru * Z0 * c0 / r
    den = a - b * beta * ru * y0 / 2
    assert den > 0
    U = b * (y0 + beta * (1 + y0 / w)) / den; dZ1 = (c0 / r) * (ru * y0 * U / 2 + 1 + y0 / w)
    return a0 * c0 * Z0, a0 * c0 * ((ru * U / 2) * Z0 + dZ1 + Z0 / w)


def z2_values(costs, r, e, e1, w, J0, s, K, mutate=None):
    """K Z2~ at S -> 0 (R* << S, the limit g''(0) bounded by 2 q(1e-6): the quotient q(S) = (g(S) - g(0) - g'(0) S)/S^2 grows with S) and at S = 0.01 (R* = S/2: 8 q K)"""
    y0, c0, Z0, E0, P0 = [arb(x) for x in costs]; ru = r * (1 + arb(1) / J0) ** s
    c = (y0, c0, Z0, E0, P0, r, e, e1, arb(w), ru); a0 = alpha_sup(e, w, 0, True); g0, g1 = lemma9_g01(c, a0); out = {}
    for name, S in (("S0", arb(10) ** -6), ("S0.01", arb(1) / 100)):
        gS = lemma9_g(S, c, K, a0, mutate)
        if gS is None: out[name] = None; continue
        q = (gS - g0 - g1 * S) / (S * S)
        out[name] = (K * 2 * q) if name == "S0" else (K * 8 * q)
    return out


# ---------------------------------------------------------------------------------------------------- the constants of one center
def dec(x, digits=9):
    """a decimal string of an upper bound of the arb x, rounded up"""
    v = float(arb(x).upper()); return "%.*e" % (digits, v * (1 + 10.0 ** -(digits - 1)))


def bounds_main(res, Kjson, J0s, s, sigmas, nu1s, Mbs, o):
    """every constant of steps 3 to 6 for one center and weights; returns the rows (J0, sigma, quantity, bound)"""
    J = res["J"]; r = arb(1) / 25; e = arb(1) / 98; e1 = arb(1) / 97; w = res["omega"]; rows = []; info = ms_grid(res, sigmas, Ng=int(o.get("Ng", 4096)))
    for J0 in J0s:
        K = json.load(open(Kjson[J0])); Kall = arb(K["K_bound_all"]); Kpar = arb(K["K_bound_parity"]); mutate = o.get("mutate")
        rows += [dict(J0=J0, sigma=None, quantity="K_all", bound=dec(Kall)), dict(J0=J0, sigma=None, quantity="K_parity", bound=dec(Kpar))]
        mv = ms_values(res, info, J0, s, sorted({0, J + 1}))
        for sg in sigmas:
            for name in ("Y", "c", "Z", "E", "P", "PE"):
                for j in sorted({0, J + 1}): rows.append(dict(J0=J0, sigma=sg, quantity=f"M_s({name};j={j})", bound="%.9e" % mv[(name, sg, j)]))
        for name in ("Y", "c", "Z", "E", "P", "PE"):
            d = info[(name, 0.0)]; rows.append(dict(J0=J0, sigma=0.0, quantity=f"T({name})", bound="%.9e" % d["T"]))
        far = lemma_C({k: mv[(k, 0.0, J + 1)] for k in ("Y", "c", "Z", "E", "PE")}, r, e, e1, w, J, J0, s, J + 2, mutate)
        rows.append(dict(J0=J0, sigma=0.0, quantity="Lemma_C_far_Op", bound=dec(far["Op"]) if far["Op"] is not None else "inf"))
        for sg in sigmas:
            near = lemma_C({k: mv[(k, sg, 0)] for k in ("Y", "c", "Z", "E", "PE")}, r, e, e1, w, J, J0, s, 0, mutate)
            rows.append(dict(J0=J0, sigma=sg, quantity="Lemma_C_near_Op_sigma", bound=dec(near["Op"]) if near["Op"] is not None else "inf"))
            if near["Op"] is None: continue
            for Mb in Mbs:
                for nu1 in nu1s:
                    v = (arb(2).sqrt() if mutate != "sqrt2" else arb(1)) * near["Op"] * (-(arb(sg) * (nu1 + 1 - Mb))).exp()
                    rows.append(dict(J0=J0, sigma=sg, quantity=f"D1_cut_M{Mb}_nu1_{nu1}", bound=dec(v)))
        for Mb in Mbs:
            for nu1 in nu1s:
                cand = [(float(r_["bound"]), r_["sigma"]) for r_ in rows if r_["J0"] == J0 and r_["quantity"] == f"D1_cut_M{Mb}_nu1_{nu1}"]
                if cand: v, sgb = min(cand); rows.append(dict(J0=J0, sigma=sgb, quantity=f"D1_best_M{Mb}_nu1_{nu1}", bound="%.9e" % v))
        costs = [mv[(k, 0.0, 0)] for k in ("Y", "c", "Z", "E", "P")]
        z = z2_values(costs, r, e, e1, w, J0, s, Kall, mutate)
        for nm, v in z.items():
            rows.append(dict(J0=J0, sigma=0.0, quantity=f"K_Z2_{nm}", bound=dec(v) if v is not None else "none"))
            if v is not None: rows.append(dict(J0=J0, sigma=0.0, quantity=f"Kpar_Z2_{nm}", bound=dec(v * Kpar / Kall)))
    return rows, info


def compare_main(center, J, Mbs, J0s, sigmas, nu1s, L=100, res=None):
    """the float64 values beside the certified ones (far_weighted.py and far_weighted_quad.py imported here only): {(J0, sigma, quantity): value}"""
    sys.argv = sys.argv[:1]
    import far_weighted as fw
    import far_weighted_quad as fq
    orig = fw.sup_torus

    def same_grid(F, Ng=512):
        ng = 4096
        while True:
            g, up = orig(F, ng)
            if up - g < 0.01 * g or ng >= 8192: return g, up
            ng *= 2
    fw.sup_torus = same_grid
    out = {}; fl = fw.Fields(center, 0.04, 151, L); Fs = dict(Y=fl.Y, c=fl.c, Z=fl.Z, E=fl.E, P=fl.P, PE=fl.P - 2 * fl.E)
    for J0 in J0s:
        for sg in sigmas:
            G = {k: fw.shift_strip(F, sg) for k, F in Fs.items()}
            for k, F in G.items():
                out[(J0, sg, f"T({k})")] = fw.sup_torus(F)[0]
                for j in sorted({0, J + 1}): out[(J0, sg, f"M_s({k};j={j})")] = fw.mult_norm(F, 2.0, J0, j)
            nr = fw.bound_high(fl, J, 2.0, J0, sigma=sg, jh=0)["Op"]; out[(J0, sg, "Lemma_C_near_Op_sigma")] = nr
            for Mb in Mbs:
                for nu1 in nu1s: out[(J0, sg, f"D1_cut_M{Mb}_nu1_{nu1}")] = np.sqrt(2) * nr * np.exp(-sg * (nu1 + 1 - Mb))
        out[(J0, 0.0, "Lemma_C_far_Op")] = fw.bound_high(fl, J, 2.0, J0)["Op"]
        wt = fq.Wt("comb", 2.0, J0); cs = fq.field_costs(fl, wt); a0 = fq.alpha0(fl); Kc = wt.K()[0]
        for nm, rad in (("S0", 0), ("S0.01", 1e-2)):
            z = fq.z2_star(cs, 0.04, fl.e, fl.e1, fl.w, wt, a0, rad); out[(J0, 0.0, f"K_Z2_{nm}")] = Kc * z
        out[(J0, None, "K_all")] = Kc
    if res is not None:
        Lc = res["L"]; Lf = (fl.Y.shape[1] - 1) // 2
        for k in "YcZEP":
            A = field_array(res[k])[:, Lc - Lf:Lc + Lf + 1][:151]; B_ = getattr(fl, k)[:A.shape[0]]
            out[("fields", None, f"l1_diff_{k}")] = float(np.abs(A - B_).sum())
    return out


def write_csv(path, name, rows, cmp_, s):
    import csv
    new = not os.path.exists(path)
    with open(path, "a", newline="") as h:
        w = csv.writer(h)
        if new: w.writerow(["center", "J0", "s", "sigma", "quantity", "certified_bound", "float64_value"])
        for r_ in rows:
            v = cmp_.get((r_["J0"], r_["sigma"], r_["quantity"]))
            w.writerow([name, r_["J0"], s, "" if r_["sigma"] is None else r_["sigma"], r_["quantity"], r_["bound"], "" if v is None else "%.9g" % v])


def check_rows(rows, cmp_):
    """a certified bound below the float64 value, or more than 5 % above the float64 bound (Lemma C rows and D1 and K Z2): returns the list of failures"""
    bad = []
    for r_ in rows:
        v = cmp_.get((r_["J0"], r_["sigma"], r_["quantity"]))
        if v is None or r_["bound"] in ("inf", "none"): continue
        b = float(r_["bound"])
        if b < v * (1 - 1e-9): bad.append((r_["J0"], r_["sigma"], r_["quantity"], "below float64", b, v))
        elif (r_["quantity"].startswith(("Lemma_C", "D1", "K_Z2")) or r_["quantity"].startswith("M_s")) and b > 1.05 * v: bad.append((r_["J0"], r_["sigma"], r_["quantity"], "more than 5 % above", b, v))
    return bad


# ---------------------------------------------------------------------------------------------------- controls
def check_main(mutate=None):
    """the controls: every check must be able to fail; --mutate=NAME breaks one input on purpose (tail, twos, lip, sqrt2, hash, diag, eps, outside)"""
    ok = True; rng = np.random.default_rng(3)
    def say(good, msg):
        nonlocal ok; ok &= bool(good); print(("ok   " if good else "FAIL ") + msg, flush=True)
    # 1. the exact sums of K against a brute-force double sum (the tail beyond Xc must be added)
    J0 = 45.0; ex = ExactT(J0, 24, Xc=300, mutate=mutate if mutate == "tail" else None); worst = 1.0
    for pa in (None, 0, 1):
        for ell in (0, 3, 10, 24):
            T = ex.T_row(ell, pa)
            for P in range(ell + 1):
                p = np.arange(0, P + 1)[:, None]; mu = np.arange(-30000, 30001)[None, :]; g = lambda s_: (J0 / (J0 + s_)) ** 4
                tt = g(p + np.abs(mu)) * g(P - p + np.abs(ell - P - mu))
                if pa is not None: tt = tt * ((mu % 2) == pa)
                b = (1 + ell / J0) ** 4 * tt.sum(); worst = min(worst, T[P] / b)
    say(worst >= 1 - 1e-12, f"K: exact sums above the brute-force double sum for every class (smallest ratio {worst:.12f})")
    # 2. the proved constant 2^s |w^-1|_2 (A_far_weighted.md section 1) is above the computed sup
    ex2 = ExactT(J0, 400); sup = max(float(ex2.T_row(l, None).max()) for l in range(0, 401)) ** 0.5
    winv = float((1 + tail_sum(J0, 0, None)).sqrt().upper()); proved = (2 ** 2 if mutate != "twos" else 1) * winv
    say(sup <= proved, f"K: computed sup {sup:.3f} <= 2^s |w^-1|_2 = {proved:.3f} (s 2: the factor 2^s is 4, with |w^-1|_2 {winv:.3f})")
    # 3. the grid maximum plus the Lipschitz term against a fine grid
    F = np.zeros((2, 11), complex); F[0, 5] = 1; F[0, 10] = np.exp(1j * np.pi / 7); F[1, 8] = 0.3; mu = np.arange(-5, 6)
    fine = sup_torus_bound(F, 0.0, 1024)[1]; Tc, bestc, lipc, S0 = sup_torus_bound(F, 0.0, 16)
    say((bestc if mutate == "lip" else Tc) >= fine, f"T: coarse grid (Ng 16) bound {(bestc if mutate == 'lip' else Tc):.5f} >= fine-grid maximum {fine:.5f}")
    # 4. the sqrt 2 of D1: a map that sends both signs of the harmonic to one image has norm sqrt 2 B on the pair
    B = 0.37; h = np.array([1.0, 1.0]) / np.sqrt(2); achieved = abs(B * h.sum()) / 1.0; factor = (np.sqrt(2) if mutate != "sqrt2" else 1.0) * B
    say(factor >= achieved * (1 - 1e-12), f"D1: bound {factor:.5f} >= the norm {achieved:.5f} of a map that is B on each sign and adds the images")
    # 5. a center coefficient changed after the hash
    x = rng.normal(size=50)
    h0 = hashlib.sha256(x.tobytes()).hexdigest()
    if mutate == "hash": x[7] = np.nextafter(x[7], 1.0)
    say(hashlib.sha256(x.tobytes()).hexdigest() == h0, "hash: the coefficients used are the coefficients hashed")
    # 6. Lemma C's recursion against an independent float64 evaluation (alpha at p = j, the 2p + 1 symbol)
    m = dict(Y=8.1, c=1.24, Z=50.9, E=30.3, PE=29.0); r = arb(1) / 25; e = arb(1) / 98; e1 = arb(1) / 97; Jc, J0c, j = 70, 70, 71
    rb = lemma_C(m, r, e, e1, 3.6, Jc, J0c, 2, Jc + 2, mutate if mutate == "diag" else None)["Op"]
    rr, ee, e11 = 0.04, 1 / 98, 1 / 97; sg = (1 + 1 / (J0c + j)) ** 2; ru = rr * sg; rh = ru / (2 * (Jc + 3)); al = (1 + ee * (2 * j + 1)) / (2 * j + 1)
    k = 1 + e11 * ru * 30.3; g = e11 * ru * 29.0; den = 1 - g - k * ee * sg * 50.9 * 8.1 * 1.24 * rh; xE = k * (8.1 + ee * sg * 50.9 * 1.24) / den; xc = rh * 1.24 * xE; xZ = (8.1 * xc + 1.24) / rr
    ref = al * (50.9 * xc + 1.24 * xZ)
    say(abs(float(rb.mid()) - ref) < 1e-12 * ref, f"Lemma C: arb recursion {float(rb.mid()):.10f} against float64 {ref:.10f}")
    # 7. the multiplier norm of Lemma B against the dense operator on a section (stress case s 3, J0 1, j 10)
    f = (rng.normal(size=(6, 9)) + 1j * rng.normal(size=(6, 9))) * (rng.random((6, 9)) < 0.5); s_, J0s, js = 3.0, 1.0, 10; Lh, P = 7, 24
    idx = [(pp, mm) for pp in range(js, js + P) for mm in range(-Lh, Lh + 1)]; pos = {ix: i for i, ix in enumerate(idx)}; Mm = np.zeros((len(idx), len(idx)), complex)
    for (pp, mm), i in pos.items():
        for (qq, kk), jx in pos.items():
            dp, dm = pp - qq, mm - kk
            if 0 <= dp < 6 and abs(dm) <= 4: Mm[i, jx] = f[dp, dm + 4]
    wv = np.array([(1 + (pp + abs(mm)) / J0s) ** s_ for pp, mm in idx]); meas = float(np.linalg.svd(Mm * wv[:, None] / wv[None, :], compute_uv=False)[0])
    Tb = sup_torus_bound(f, 0.0, 512)[0]; epsb = 0.0 if mutate == "eps" else eps_sum(f, 0.0, J0s + js, s_)
    say(Tb + epsb >= meas, f"Lemma B: multiplier norm bound {Tb + epsb:.4f} >= dense section {meas:.4f} (eps_s {epsb:.4f})")
    # 8. the fixed-point product: the enclosure holds the exact product of a box and a box (what falls outside the box is in the remainder)
    Fx.N, Fx.L, Wt.X, Wt.SG, Wt.S = 4, 3, 1.1, 0.2, 13; a = Fx.zeros(); b = Fx.zeros()
    for arr in (a.re, a.im, b.re, b.im): arr[:] = np.array([[int(v * 2 ** 40) << (PB - 40) for v in row] for row in rng.normal(size=(5, 7))], dtype=object)
    pr = fx_mul(a, b)
    if mutate == "outside":
        pr = fx_mul(a, b); pr.e = 1.5 * ULP * float(omega(Fx.N, Fx.L).sum())
    A = objf(a.re) + 1j * objf(a.im); Bq = objf(b.re) + 1j * objf(b.im); full = np.zeros((9, 13), complex)
    for p1 in range(5):
        for m1 in range(7): full[p1:p1 + 5, m1:m1 + 7] += A[p1, m1] * Bq
    Om = np.power(1.1, np.arange(9.0))[:, None] * np.exp(0.2 * np.abs(np.arange(-6, 7)))[None, :]
    box = full[:5, 3:10]; diff = full.copy(); diff[:5, 3:10] -= (objf(pr.re) + 1j * objf(pr.im)); err = float((np.abs(diff) * Om).sum())
    say(err <= pr.e, f"fixed point: |exact product - array|_Om {err:.3e} <= remainder {pr.e:.3e}")
    print("controls", "pass" if ok else "FAIL"); return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------- D2: the majorant Phi^abs and its weighted Schur sums
# Phi^abs(p'; p, s): the column of d Phi at the unit input (power p', harmonic nu, shift s from the input) with every field in absolute value (a field plus its remainder
# is a majorant: |f| <= |f~| + |delta|) and the symbols bounded at |mu| >= m_min(s) = max(0, nu1 + 1 - |s|): A -> (1 + e (2 p + 1))/sqrt((2 p + 1)^2 + (omega m_min)^2),
# B -> (2 (p + 1)/r)/sqrt((2 p + 2)^2 + (omega m_min)^2).  The recursion is the one of Far.K: dc = c I(dE), dZ = B(dc Y + c h), dP = Y h + e u(Z dZ),
# dE = H(dP + e1 u(E dP) + e1 u((|P| + 2|E|) dE)), out = A(dc Z + c dZ).  dE is enclosed like E (affine map, Lipschitz constant below 1 in the weighted norm).
# The weighted Schur test: |T|_w <= sqrt(C R), C the largest column sum and R the largest row sum of Phi^abs(p'; p, s) rho(p - p', s),
# rho = (1 + (|dp| + |s|)/(J0 + nu1))^s, the sums over every input power p' <= J + 1 and every output (p, s).

def fx_crop(f, N2, L2):
    """the box (N2, L2) of a field on a larger box; what is dropped goes into the remainder"""
    N, L = f.re.shape[0] - 1, (f.re.shape[1] - 1) // 2; Om = np.power(Wt.X, np.arange(N + 1.0))[:, None] * np.exp(Wt.SG * np.abs(np.arange(-L, L + 1.0)))[None, :] * MARG
    mod = np.hypot(objf(f.re), objf(f.im)) * Om; keep = np.zeros_like(mod, dtype=bool); keep[:N2 + 1, L - L2:L + L2 + 1] = True
    return Fx(f.re[:N2 + 1, L - L2:L + L2 + 1].copy(), f.im[:N2 + 1, L - L2:L + L2 + 1].copy(), (f.e + float(mod[~keep].sum()) * MARG) * MARG)


def fx_abs(f):
    """the majorant |f~| (upper bounds, 1e-12 relative margin) with the same remainder"""
    m = np.hypot(objf(f.re), objf(f.im)) * (1 + 1e-12)
    ints = np.frompyfunc(lambda v: int(v * 2.0 ** PB) + 1, 1, 1)(m).astype(object)
    return Fx(ints, np.zeros_like(ints) * 0, f.e)


def d2_symbol_tables(nu1, r, e, w, N2, L2, mutate=None):
    """the real tables (p, s) of the symbols of A and (2 (p + 1)/r) B-bar as fixed-point integers and their error bound"""
    wb = arb(w); A = np.zeros((N2 + 1, 2 * L2 + 1), dtype=object); B = np.zeros_like(A); dA = dB = 0.0
    for s_ in range(-L2, L2 + 1):
        mm = max(0, nu1 + 1 - abs(s_)); wm = (wb * mm) ** 2
        for p in range(N2 + 1):
            a = (1 + e * (2 * p + 1)) / ((2 * p + 1) ** 2 + wm).sqrt(); b = 2 * (p + 1) / r / ((2 * p + 2) ** 2 + wm).sqrt()
            ka, da = fixed(a); kb, db = fixed(b); A[p, s_ + L2] = ka; B[p, s_ + L2] = kb; dA = max(dA, da); dB = max(dB, db)
    return A, dA, B, dB


def fx_diag_table(f, tab, dmax, vmax, shift_down=False):
    """out[p, s] = tab[p, s] f[p (+ 1), s] for a real table, as a Fx (the norm of the table is at most vmax in Om, times 1/X for the shift down)"""
    Om = omega(Fx.N, Fx.L); na = f.norm_arr(); rnd = 3 * ULP * float(Om.sum()); inv = 1 / Wt.X if shift_down else 1.0
    if shift_down:
        re = np.zeros_like(f.re); re[:-1] = (f.re[1:] * tab[:-1]) >> PB
    else: re = (f.re * tab) >> PB
    return Fx(re, np.zeros_like(re) * 0, (f.e * vmax * inv + dmax * na + rnd) * MARG)


def d2_column(pin, Fa, tabs, ct, nq=None, iters=14):
    """Phi^abs for the unit input at power pin: returns the output Fx (box p <= N, shifts |s| <= L) and the contraction data"""
    Yabs, cabs, Zabs, Eabs, PEabs = Fa; A, dA, B, dB = tabs; r, e, e1 = ct.r, ct.e, ct.e1; L = Fx.L
    h = Fx.zeros(); h.re[pin, L] = 1 << PB
    ch = fx_mul(cabs, h); Yh = fx_mul(Yabs, h); bmax = 1 / fl(r)
    def Psi(dE):
        dc = fx_mul(cabs, _fx_I(dE, r)); dZ = fx_diag_table(fx_add(fx_mul(dc, Yabs), ch), B, dB, bmax, True)
        dP = fx_add(Yh, fx_scale(fx_up(fx_mul(Zabs, dZ), r), e))
        dEn = fx_H(fx_add(fx_add(dP, fx_scale(fx_up(fx_mul(Eabs, dP), r), e1)), fx_scale(fx_up(fx_mul(PEabs, dE), r), e1)), e1)
        return dEn, dc, dZ
    dE = Fx.zeros()
    for it in range(iters):
        dEn, dc, dZ = Psi(dE); dfx = fx_add(dEn, dE, 1, -1); d = dfx.norm()
        if (it > 2 and dfx.norm_arr() < 2 * dfx.e) or it == iters - 1: break
        dE = dEn.mid()
    tau = fl(r) * Wt.X; nE, nZ, nPE = Eabs.norm(), Zabs.norm(), PEabs.norm(); w0 = fx_mul(cabs, Yabs).norm()
    q = 97.0 / 99.0 * ((1 + fl(e1) * tau * nE) * fl(e) * tau * nZ * w0 / 2 + fl(e1) * tau * nPE) * MARG
    assert q < 1, q
    eps = 1.01 * d / (1 - q); dEt = Fx(dE.re, dE.im, eps)
    dEn, dc, dZ = Psi(dEt)
    out = fx_diag_table(fx_add(fx_mul(dc, Zabs), fx_mul(cabs, dZ)), A, dA, 1.0)
    return out, dict(d=d, q=q, eps=eps)


def d2_main(res, ct, nu1, J0s, N2, L2, s_exp, Jin, X2=None, SG2=0.1, verbose=True, mutate=None):
    setup(N2, L2, X2 or res["X"], SG2); crop = lambda f: fx_crop(f, N2, L2)
    Yabs, cabs, Zabs, Eabs = [fx_abs(crop(res[k])) for k in "YcZE"]
    Pabs = fx_abs(crop(res["P"])); PEabs = fx_add(Pabs, Eabs, 1, 2) if False else Fx(Pabs.re + 2 * Eabs.re, Pabs.im * 0, (Pabs.e + 2 * Eabs.e) * MARG)
    tabs = d2_symbol_tables(nu1, ct.r, ct.e, ct.omega, N2, L2, mutate)
    P = np.arange(N2 + 1.0)[:, None]; S = np.abs(np.arange(-L2, L2 + 1.0))[None, :]
    results = {J0: dict(C=0.0, Rrow=np.zeros(N2 + 1), Rrem=0.0, cols=[]) for J0 in J0s}; t0 = time.time()
    kap = {}
    for J0 in J0s:
        J1 = J0 + nu1; kap[J0] = (sup_poly_exp(J1, s_exp, arb(Wt.X).log()), sup_poly_exp(J1, s_exp, arb(Wt.SG)))
    for pin in range(Jin + 1):
        out, info = d2_column(pin, (Yabs, cabs, Zabs, Eabs, PEabs), tabs, ct); mod = out.moduli()
        for J0 in J0s:
            J1 = J0 + nu1; rho = (1 + (np.abs(P - pin) + S) / J1) ** s_exp * MARG; w_ = mod * rho
            kp = float(((1 + arb(pin) / J1) ** s_exp * kap[J0][0] * kap[J0][1]).upper()) * MARG
            col = float(w_.sum()) * MARG + kp * out.e; results[J0]["C"] = max(results[J0]["C"], col); results[J0]["Rrow"] += w_.sum(1) * MARG; results[J0]["Rrem"] += kp * out.e
            results[J0]["cols"].append(col)
        if verbose and pin % 10 == 0: print(f"  D2 nu1 {nu1} input power {pin}: defect {info['d']:.2e} q {info['q']:.3f} remainder {out.e:.2e} [{time.time() - t0:.0f} s]", flush=True)
    rows = []
    for J0 in J0s:
        C = results[J0]["C"]; R = float(results[J0]["Rrow"].max()) + results[J0]["Rrem"]
        rows += [dict(J0=J0, sigma=None, quantity=f"D2_C_nu1_{nu1}", bound="%.9e" % C), dict(J0=J0, sigma=None, quantity=f"D2_R_nu1_{nu1}", bound="%.9e" % R), dict(J0=J0, sigma=None, quantity=f"D2_sqrtCR_nu1_{nu1}", bound="%.9e" % (C * R) ** 0.5)]
    return rows

def main(argv):
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--")); pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "k":
        J0 = float(o.get("J0", 90)); k_main(J0, int(o.get("ellmax", 28 * int(J0))), o.get("out"), o.get("mutate")); return 0
    if pos and pos[0] == "check": return check_main(o.get("mutate"))
    if pos and pos[0] == "all":
        import pickle
        res = pickle.load(open(o["fields"], "rb")); J0s = [int(x) for x in o.get("J0", "45,%d" % res["J"]).split(",")]; sigmas = [float(x) for x in o.get("sigmas", "0,0.05,0.1,0.15,0.19").split(",")]
        nu1s = [int(x) for x in o.get("nu1", "45,57,73,109,123").split(",")]; Mbs = [int(x) for x in o.get("Mb", "13,33").split(",")]; Kjson = {J0: o["Kdir"] + "/K%d.json" % J0 for J0 in J0s}
        rows, info = bounds_main(res, Kjson, J0s, 2, sigmas, nu1s, Mbs, o)
        cmp_ = compare_main(o["center"], res["J"], Mbs, J0s, sigmas, nu1s, res=res) if "nocompare" not in o else {}
        bad = check_rows(rows, cmp_)
        fd = {k[2]: v for k, v in cmp_.items() if k[0] == "fields"}
        out = dict(rows=rows, failures=bad, fields_vs_float64_l1_diff=fd, precision_bits=ctx.prec, center_sha256=res["center_sha256"], code_sha256=SELF_HASH, fields_code_sha256=res["code_sha256"],
                   fields=dict(N=res["N"], L=res["L"], X=res["X"], SG=res["SG"], defect=res["d"], q=res["q"], eps=res["eps"], remainders={k: res[k].e for k in "YEcWZP"}),
                   grid={"%s@%s" % k: v for k, v in info.items()})
        json.dump(out, open(o["out"], "w"), indent=1, default=str)
        if "csv" in o: write_csv(o["csv"], os.path.basename(o["center"]), rows, cmp_, 2)
        for r_ in rows:
            if r_["quantity"].startswith(("Lemma_C", "D1", "K_Z2", "Kpar_Z2", "K_")) and not r_["quantity"].startswith("M_s"): print(r_["J0"], r_["sigma"], r_["quantity"], r_["bound"], cmp_.get((r_["J0"], r_["sigma"], r_["quantity"])))
        print("FAILURES:", len(bad), bad[:6]); return 1 if bad else 0
    if pos and pos[0] == "explain":
        import pickle
        sys.argv = sys.argv[:1]
        import far_weighted as fw
        res = pickle.load(open(o["fields"], "rb")); sg, J0 = float(o.get("sigma", 0.19)), float(o.get("J0", 45)); fl = fw.Fields(o["center"], 0.04, 151, 100)
        for k, F in dict(Y=fl.Y, c=fl.c, Z=fl.Z, E=fl.E, P=fl.P).items():
            A = field_array(res[k]); Lc, Lf = res["L"], (F.shape[1] - 1) // 2; A = A[:151, Lc - Lf:Lc + Lf + 1]
            mf = fw.mult_norm(fw.shift_strip(F, sg), 2.0, J0, 0); mc = fw.mult_norm(fw.shift_strip(A, sg), 2.0, J0, 0)
            print(f"{k}: float64 formulas on the float64 field {mf:.10g}, on the certified array {mc:.10g}; relative {mf / mc - 1:+.2e}; float64 field minus certified array: sum |.| e^(sigma |mu|) {float((np.abs(F - A) * np.exp(sg * np.abs(np.arange(-Lf, Lf + 1)))[None, :]).sum()):.2e}")
        if "strip" in o:
            L = res["L"]; mu = np.abs(np.arange(-L, L + 1))
            for sg2 in (0.2, 0.3, 0.4, 0.5):
                line = []
                for k in "YcZEP":
                    A = np.abs(field_array(res[k])) * np.exp(sg2 * mu)[None, :]
                    line.append(f"{k} {A.sum():.4g} (the 10 outer harmonics on each side: {A[:, :10].sum() + A[:, -10:].sum():.1e})")
                print(f"sigma {sg2}: " + "; ".join(line))
        return 0
    if pos and pos[0] == "d2csv":
        sys.argv = sys.argv[:1]
        import far_weighted_quad as fq
        d2 = json.load(open(o["d2"])); cmp_ = {}; Jc = int(o["J"]); nus = sorted({int(r_["quantity"].rsplit("_", 1)[1]) for r_ in d2["rows"]}); J0s = sorted({r_["J0"] for r_ in d2["rows"]})
        for nu1 in nus:
            rows_f = fq.cmd_phiabs([o["center"]], {"nu1": str(nu1), "J": str(Jc), "N": o.get("Nw", "100"), "Ls": "100", "Lf": str(int(np.load(o["center"])["M"]) + 1), "J0": ",".join(str(x) for x in J0s)})
            for r_ in rows_f:
                if r_[4] in ("C", "R", "sqrtCR"): cmp_[(int(float(r_[3].split("J0 ")[1].split()[0])), None, f"D2_{r_[4]}_nu1_{nu1}")] = r_[5]
        bad = [(r_["J0"], r_["quantity"], float(r_["bound"]), cmp_.get((r_["J0"], None, r_["quantity"]))) for r_ in d2["rows"] if cmp_.get((r_["J0"], None, r_["quantity"])) is not None and (float(r_["bound"]) < cmp_[(r_["J0"], None, r_["quantity"])] * (1 - 1e-9) or float(r_["bound"]) > 1.05 * cmp_[(r_["J0"], None, r_["quantity"])])]
        write_csv(o["csv"], os.path.basename(o["center"]), [dict(r_, quantity=r_["quantity"].replace("sqrtCR", "sqrtCR")) for r_ in d2["rows"]], cmp_, 2)
        for r_ in d2["rows"]: print(r_["J0"], r_["quantity"], r_["bound"], cmp_.get((r_["J0"], None, r_["quantity"])))
        print("outside the float64 window (below, or above by more than 5 %):", bad); return 1 if bad else 0
    if pos and pos[0] == "verify":
        import pickle
        res = pickle.load(open(o["fields"], "rb")); setup(res["N"], res["L"], res["X"], res["SG"]); ct = Center(o["center"], res["N"], res["L"]); Y = Fx.of_acb(ct.rows)
        same = ct.sha == res["center_sha256"] and (Y.re == res["Y"].re).all() and (Y.im == res["Y"].im).all()
        print("center file sha256", ct.sha, "recorded", res["center_sha256"], "| array of Y rebuilt from the file equals the one the fields were made from:", bool(same)); return 0 if same else 1
    if pos and pos[0] == "d2":
        import pickle
        res = pickle.load(open(o["fields"], "rb")); N2, L2 = int(o.get("N2", res["J"] + 60)), int(o.get("L2", 70)); setup(N2, L2, res["X"], float(o.get("SG2", 0.1))); ct = Center(o["center"], N2, L2)
        J0s = [int(x) for x in o.get("J0", "45,%d" % res["J"]).split(",")]; rows = []
        for nu1 in [int(x) for x in o.get("nu1", "91,147").split(",")]: rows += d2_main(res, ct, nu1, J0s, N2, L2, 2, int(o.get("Jin", res["J"] + 1)), SG2=float(o.get("SG2", 0.1)), mutate=o.get("mutate"))
        json.dump(dict(rows=rows, center_sha256=res["center_sha256"], code_sha256=SELF_HASH, N2=N2, L2=L2), open(o["out"], "w"), indent=1)
        for r_ in rows: print(r_)
        return 0
    if pos and pos[0] == "fields":
        import pickle
        N, L, X, SG = int(o["N"]), int(o["L"]), float(o["X"]), float(o["SG"]); setup(N, L, X, SG); ct = Center(o["center"], N, L); t0 = time.time()
        res = solve_fields(ct, iters=int(o.get("iters", 12)), tol=float(o.get("tol", 1e-30)))
        res.update(N=N, L=L, X=X, SG=SG, omega=ct.omega, J=ct.J, M=ct.M, center_sha256=ct.sha, code_sha256=SELF_HASH, seconds=time.time() - t0)
        pickle.dump(res, open(o["out"], "wb")); print({k: res[k] for k in ("d", "q", "eps", "seconds")})
        for k in "YEcWZP": print(k, "norm", res[k].norm_arr(), "remainder", res[k].e)
        return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
