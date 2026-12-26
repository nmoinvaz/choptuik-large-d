#!/usr/bin/env python3
"""ell_collapse.py's l = 0 evolution in double-double arithmetic: a drop-in for its make_grid, initial_data and evolve
(#1156 stage 2).

    import ell_collapse_dd as ec       # or copied as ell_collapse.py into a directory a driver puts on sys.path
    python3 ell_collapse_dd.py selftest [--n=100000] [--mutate=prod]

evolve_data takes double-double data on any radii and records Pt at the centre at every step; it can follow an ingoing
ray and drop the cells beyond it (near_start.py).

The equations, grid, centre closure, outgoing condition, Kreiss-Oliger term, constraint integration, central slicing,
CFL step, statuses and central history are those of ell_collapse.py at l = 0 (L = 0, N = n):
    chi_t = c Pt,  X_t = (c Pt)_r,  Pt_t = r^-n (r^n c X)_r,  c = alpha / a,
    w_r + 2 K w = 2 r^(n-1) K,  w = r^(n-1) (1 - 1/a^2),  K = r (X^2 + Pt^2),
    (ln alpha)_r = K + (n-1)(a^2 - 1)/(2r),  alpha(t, 0) = 1,
integrated as ell_collapse.solve_constraints does (trapezoid in w and in ln alpha). Every operation is in double-double
(about 32 digits): hi/lo pairs of float64 with Knuth's error-free sum (TAOCP vol. 2) and Dekker's product (Numer. Math.
18, 224 (1971)), combined as in Hida, Li and Bailey's QD library (2001): its accurate addition and its division by two
correction steps. 1/sqrt is one Newton step from the float64 value; exp is a Cody-Waite reduction by ln 2 / 1024 (Cody
and Waite, Software Manual for the Elementary Functions, 1980) to |r| <= ln 2 / 2048, a table of 2^(j/1024) (Tang, ACM
Trans. Math. Software 15, 144 (1989)) and the Taylor series of exp(r) - 1 to r^8. Three expressions are rewritten in equivalent forms that avoid divisions:
K = r (X^2 + Pt^2) for r^-1 ((r X)^2 + r^2 Pt^2), a^2 - 1 = m a^2 for 1/(1 - m) - 1 (which keeps its relative accuracy
at small m), and c = alpha sqrt(1 - m) for alpha / a; m = w r^-(n-1) uses the tabulated reciprocal, and the trapezoid
step of w is w_{i+1} = A_i w_i + B_i with A_i, B_i formed first (solve_constraints). The pointwise parts run as
numba prange loops and the two recurrences in order, so the results do not depend on the number of threads
(NUMBA_NUM_THREADS; set it to 1 for one job per core). The step dt = cfl min (r_{i+1} - r_i) / max(c_i, c_{i+1}) is
formed in float64 from the high parts and then used exactly. The grid, every differencing coefficient and the initial
data (a Gaussian in chi, as initial_data) are computed with Python's decimal at 60 digits and rounded to
double-double.

Drop-in use: make_grid and initial_data return the float64 arrays ell_collapse returns (the high parts) and remember
their arguments; evolve() then rebuilds the double-double data from them (it checks that the arrays it receives are
those) and ignores the float64 pw it is passed. evolve() supports l = 0 and snap_dt = 0 only (raises otherwise) and
returns (status, t, peak, central, snaps_t, slices) with no snapshots. central has ell_collapse's columns (t, t,
chi(0), alpha(0), max mu, dt), as float64. Environment: ELL_DD_F64=1 runs the same operations rounded to float64 (every
low part dropped), the control that must reproduce float64's behaviour.

selftest checks the sum, product, quotient, 1/sqrt and exp, inside numba's compiled code, against decimal at 60 digits
on --n random inputs (sums, products and quotients over 600 binary orders of magnitude, 1/sqrt of (2^-300, 2^300),
exp of [-60, 5]): the relative error must stay below 1e-30. --mutate=prod drops the low part of the exact
product, which must fail it. Exit 0 on a pass.
"""
import json
import math
import os
import sys
from decimal import Decimal, getcontext

import numpy as np
from numba import njit, prange

F64 = os.environ.get("ELL_DD_F64", "0") == "1"
MUT_PROD = os.environ.get("ELL_DD_MUTATE", "") == "prod" or "--mutate=prod" in sys.argv
SPLIT = 134217729.0  # 2^27 + 1
getcontext().prec = 60
_f = Decimal(1)
_inv = []
for _k in range(1, 12):
    _f *= _k
    _h = float(1 / _f)
    _inv.append((_h, float(1 / _f - Decimal(_h))))
INV_FACT = np.array(_inv)  # 1/k!, k = 1..11
_LN2 = Decimal(2).ln()
_tab = []
for _j in range(1024):
    _v = (Decimal(_j) / 1024 * _LN2).exp()
    _h = float(_v)
    _tab.append((_h, float(_v - Decimal(_h))))
EXP_TAB = np.array(_tab)  # 2^(j/1024), j = 0..1023
_C = _LN2 / 1024
EXP_C1 = float(Decimal(int((_C * 2 ** 42).to_integral_value())) / 2 ** 42)  # 32 bits: m C1 exact for |m| < 2^21
EXP_C2 = float(_C - Decimal(EXP_C1))
EXP_C3 = float(_C - Decimal(EXP_C1) - Decimal(EXP_C2))
EXP_INVC = float(1 / _C)


# ---- double-double scalars (numba reads F64 and MUT_PROD once, when it compiles) ----

@njit(inline="always")
def two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


@njit(inline="always")
def quick_two_sum(a, b):
    s = a + b
    return s, b - (s - a)


@njit(inline="always")
def two_prod(a, b):
    p = a * b
    if MUT_PROD:
        return p, 0.0
    t = SPLIT * a
    ah = t - (t - a)
    al = a - ah
    t = SPLIT * b
    bh = t - (t - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


@njit(inline="always")
def add(ah, al, bh, bl):
    if F64:
        return ah + bh, 0.0
    s1, s2 = two_sum(ah, bh)
    t1, t2 = two_sum(al, bl)
    s2 += t1
    s1, s2 = quick_two_sum(s1, s2)
    s2 += t2
    return quick_two_sum(s1, s2)


@njit(inline="always")
def sub(ah, al, bh, bl):
    return add(ah, al, -bh, -bl)


@njit(inline="always")
def mul(ah, al, bh, bl):
    if F64:
        return ah * bh, 0.0
    p1, p2 = two_prod(ah, bh)
    p2 += ah * bl + al * bh
    return quick_two_sum(p1, p2)


@njit(inline="always")
def div(ah, al, bh, bl):
    if F64:
        return ah / bh, 0.0
    q1 = ah / bh
    ph, pl = mul(bh, bl, q1, 0.0)
    rh, rl = sub(ah, al, ph, pl)
    q2 = rh / bh
    ph, pl = mul(bh, bl, q2, 0.0)
    rh, rl = sub(rh, rl, ph, pl)
    q3 = rh / bh
    q1, q2 = quick_two_sum(q1, q2)
    return add(q1, q2, q3, 0.0)


@njit(inline="always")
def rsqrt(ah, al):
    """1/sqrt(a), a > 0: one Newton step x + x (1 - a x^2) / 2 from the float64 value"""
    if F64:
        return 1.0 / np.sqrt(ah), 0.0
    x = 1.0 / np.sqrt(ah)
    ph, pl = two_prod(x, x)
    qh, ql = mul(ah, al, ph, pl)
    eh, el = sub(1.0, 0.0, qh, ql)
    return two_sum(x, 0.5 * x * eh)


@njit(inline="always")
def dexp(ah, al):
    """exp(a) = 2^k 2^(j/1024) exp(r), m = 1024 k + j = round(a 1024 / ln 2), |r| <= ln 2 / 2048, exp(r) - 1 by its
    Taylor series to r^8 (Cody-Waite reduction with ln 2 / 1024 in three parts)"""
    if F64:
        return np.exp(ah), 0.0
    if ah > 709.0:
        return np.inf, 0.0
    if ah < -708.0:
        return 0.0, 0.0
    m = np.floor(ah * EXP_INVC + 0.5)
    rh, rl = sub(ah, al, m * EXP_C1, 0.0)
    ph, pl = two_prod(m, EXP_C2)
    rh, rl = sub(rh, rl, ph, pl + m * EXP_C3)
    sh, sl = INV_FACT[7, 0], INV_FACT[7, 1]  # Horner from 1/8!
    for j in range(6, -1, -1):
        sh, sl = mul(sh, sl, rh, rl)
        sh, sl = add(sh, sl, INV_FACT[j, 0], INV_FACT[j, 1])
    sh, sl = mul(sh, sl, rh, rl)  # expm1(r)
    sh, sl = add(sh, sl, 1.0, 0.0)
    mi = int(m)
    k = mi // 1024
    j = mi - 1024 * k
    sh, sl = mul(sh, sl, EXP_TAB[j, 0], EXP_TAB[j, 1])
    return math.ldexp(sh, k), math.ldexp(sl, k)


# ---- setup in decimal ----

def dd(x):
    h = float(x)
    return h, float(x - Decimal(h))


def dd_array(vals):
    hl = np.array([dd(v) for v in vals])
    return np.ascontiguousarray(hl.T)  # (2, len)


def _dexp(x):
    return x.exp()


def _dpow(r, p):
    return Decimal(0) if r == 0 else _dexp(p * r.ln())


_LAST_GRID = None
_LAST_ID = None
_CACHE = {}


def make_grid(dx, Lg, rmax):
    """ell_collapse.make_grid's float64 grid; remembers its arguments"""
    global _LAST_GRID
    xmax = Lg * np.arcsinh(rmax / Lg)
    nn = int(round(xmax / dx))
    x = np.arange(nn + 1) * dx
    r = Lg * np.sinh(x / Lg)
    _LAST_GRID = (dx, Lg, rmax, r.copy())
    return r


def _grid_dec(dx, Lg, nn):
    key = ("r", dx, Lg, nn)
    if key not in _CACHE:
        Ld, dxd = Decimal(repr(Lg)), Decimal(repr(dx))
        r = []
        for i in range(nn + 1):
            y = i * dxd / Ld
            r.append(Ld * (_dexp(y) - _dexp(-y)) / 2)
        _CACHE[key] = r
    return _CACHE[key]


def initial_data(r, A, r0=3.0, delta=1.0):
    """ell_collapse.initial_data's float64 arrays (the high parts of the double-double data); remembers its arguments"""
    global _LAST_ID
    dx, Lg, rmax, rg = _LAST_GRID
    if not np.array_equal(r, rg):
        raise ValueError("initial_data: r is not the grid of the last make_grid")
    rd = _grid_dec(dx, Lg, r.size - 1)
    Ad, r0d, dd_ = Decimal(repr(float(A))), Decimal(repr(float(r0))), Decimal(repr(float(delta)))
    chi = [Ad * _dexp(-((v - r0d) / dd_) ** 2) for v in rd]
    X = [-2 * (v - r0d) / dd_ ** 2 * c for v, c in zip(rd, chi)]
    X[0] = Decimal(0)
    s = np.zeros((6, r.size))
    s[0:2] = dd_array(chi)
    s[2:4] = dd_array(X)
    if F64:
        s[1::2] = 0.0
    _LAST_ID = (float(A), float(r0), float(delta), s)
    return s[0].copy(), s[2].copy(), np.zeros(r.size)


def _coeffs(dx, Lg, nn, n, eps):
    key = ("c", dx, Lg, nn, n, eps, F64)
    if key not in _CACHE:
        _CACHE[key] = coeffs_from(_grid_dec(dx, Lg, nn), Decimal(repr(float(n))), eps)
    return _CACHE[key]


def coeffs_from(r, nd, eps):
    """the differencing tables on the decimal radii r (r[0] = 0) with n = D - 2 = nd (a Decimal)"""
    N = len(r)
    rN = [_dpow(v, nd) for v in r]
    rN1 = [_dpow(v, nd + 1) for v in r]
    cX, cPp, cPm = [Decimal(0)] * N, [Decimal(0)] * N, [Decimal(0)] * N
    for i in range(1, N - 1):
        cX[i] = 1 / (r[i + 1] - r[i - 1])
        den = rN1[i + 1] - rN1[i - 1]
        cPp[i] = (nd + 1) * rN[i + 1] / den
        cPm[i] = (nd + 1) * rN[i - 1] / den
    r1, r2 = r[1], r[2]
    den = r1 * r2 ** 3 - r2 * r1 ** 3
    q0, q1, q2 = r[N - 3], r[N - 2], r[N - 1]
    w2 = (2 * q2 - q0 - q1) / ((q2 - q0) * (q2 - q1)) + nd / 2 / q2
    consts = np.array([*dd((nd + 1) * r2 ** 3 / den), *dd((nd + 1) * r1 ** 3 / den),
                       *dd((q2 - q1) / ((q0 - q1) * (q0 - q2))), *dd((q2 - q0) / ((q1 - q0) * (q1 - q2))), *dd(w2)])
    epsd = Decimal(repr(float(eps)))
    h = [r[i + 1] - r[i] for i in range(N - 1)] + [Decimal(0)]
    sc = [epsd / (16 * h[i]) for i in range(N - 1)] + [Decimal(0)]
    p0 = [_dpow(v, nd - 1) for v in r]
    rp0 = [Decimal(0)] + [1 / v for v in p0[1:]]
    qc = [Decimal(0)] + [(nd - 1) / (2 * v) for v in r[1:]]
    arr = dict(r=dd_array(r), h=dd_array(h), cX=dd_array(cX), cPp=dd_array(cPp), cPm=dd_array(cPm),
               sc=dd_array(sc), p0=dd_array(p0), rp0=dd_array(rp0), qc=dd_array(qc))
    if F64:
        for v in arr.values():
            v[1] = 0.0
        consts[1::2] = 0.0
    return arr, consts


# ---- the evolution ----

@njit(inline="always")
def _K(s, rr, i):
    xh, xl = mul(s[2, i], s[3, i], s[2, i], s[3, i])
    ph, pl = mul(s[4, i], s[5, i], s[4, i], s[5, i])
    xh, xl = add(xh, xl, ph, pl)
    return mul(rr[0, i], rr[1, i], xh, xl)


@njit(parallel=True)
def solve_constraints(s, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc):
    """ell_collapse.solve_constraints at l = 0, in passes: the pointwise parts in parallel, the two recurrences
    (w and the trapezoid sum of ln alpha) in order. a, b = 1/a, alpha, lnal: (2, N); mu: float64 (N); wk: (10, N)
    work rows K, A, B, w, g (hi, lo each). w_{i+1} = A_i w_i + B_i with A_i = (1 - h K_i)/(1 + h K_{i+1}),
    B_i = h (r_i^(n-1) K_i + r_{i+1}^(n-1) K_{i+1}) / (1 + h K_{i+1}), the trapezoid step of w_r + 2Kw = 2r^(n-1)K."""
    N = s.shape[1]
    for i in prange(N):
        wk[0, i], wk[1, i] = _K(s, rr, i)
    for i in prange(N - 1):
        h_h, h_l = hh[0, i], hh[1, i]
        kih, kil, kjh, kjl = wk[0, i], wk[1, i], wk[0, i + 1], wk[1, i + 1]
        sih, sil = mul(p0[0, i], p0[1, i], kih, kil)
        sjh, sjl = mul(p0[0, i + 1], p0[1, i + 1], kjh, kjl)
        th, tl = mul(h_h, h_l, kih, kil)
        th, tl = sub(1.0, 0.0, th, tl)
        uh, ul = add(sih, sil, sjh, sjl)
        uh, ul = mul(uh, ul, h_h, h_l)
        dh, dl = mul(h_h, h_l, kjh, kjl)
        dh, dl = add(1.0, 0.0, dh, dl)
        ih, il = div(1.0, 0.0, dh, dl)
        wk[2, i], wk[3, i] = mul(th, tl, ih, il)
        wk[4, i], wk[5, i] = mul(uh, ul, ih, il)
    wh, wl = 0.0, 0.0
    wk[6, 0], wk[7, 0] = 0.0, 0.0
    for i in range(N - 1):
        wh, wl = mul(wk[2, i], wk[3, i], wh, wl)
        wh, wl = add(wh, wl, wk[4, i], wk[5, i])
        wk[6, i + 1], wk[7, i + 1] = wh, wl
    mu[0] = 0.0
    a[0, 0], a[1, 0], b[0, 0], b[1, 0] = 1.0, 0.0, 1.0, 0.0
    wk[8, 0], wk[9, 0] = 0.0, 0.0  # g(0) = 0, as ell_collapse's g_prev
    for i in prange(1, N):
        mh, ml = mul(wk[6, i], wk[7, i], rp0[0, i], rp0[1, i])
        mu[i] = mh
        if mh < 0.999999:
            omh, oml = sub(1.0, 0.0, mh, ml)
            ah, al = rsqrt(omh, oml)
            a[0, i], a[1, i] = ah, al
            b[0, i], b[1, i] = mul(omh, oml, ah, al)  # sqrt(1 - m) = 1/a
            eh, el = mul(ah, al, ah, al)
            eh, el = mul(mh, ml, eh, el)  # a^2 - 1 = m a^2
            eh, el = mul(qc[0, i], qc[1, i], eh, el)
            wk[8, i], wk[9, i] = add(wk[0, i], wk[1, i], eh, el)
    maxmu, imax, ibh = 0.0, 0, -1
    lnal[0, 0], lnal[1, 0] = 0.0, 0.0
    for i in range(1, N):
        if mu[i] >= 0.999999:
            ibh = i
            break
        if mu[i] > maxmu:
            maxmu, imax = mu[i], i
        th, tl = add(wk[8, i - 1], wk[9, i - 1], wk[8, i], wk[9, i])
        th, tl = mul(th, tl, hh[0, i - 1], hh[1, i - 1])
        lnal[0, i], lnal[1, i] = add(lnal[0, i - 1], lnal[1, i - 1], 0.5 * th, 0.5 * tl)
    if ibh > 0:
        m = mu[ibh]
        for j in range(ibh, N):
            mu[j] = m
            a[0, j], a[1, j], b[0, j], b[1, j] = 1e6, 0.0, 0.0, 0.0
            alpha[0, j], alpha[1, j] = 0.0, 0.0
        return 1.0, ibh
    for i in prange(N):
        alpha[0, i], alpha[1, i] = dexp(lnal[0, i], lnal[1, i])
    return maxmu, imax


@njit(parallel=True)
def compute_rhs(s, out, b, alpha, cf, ar, F, G):
    """ell_collapse.compute_rhs at l = 0 with c = alpha b; cf: (k1, k2, w0, w1, w2 + n/(2 r_max)) as hi/lo;
    ar: cX, cPp, cPm, eps/(16 h) stacked (8, N)"""
    N = s.shape[1]
    for i in prange(N):
        ch, cl = mul(alpha[0, i], alpha[1, i], b[0, i], b[1, i])
        F[0, i], F[1, i] = mul(ch, cl, s[2, i], s[3, i])
        G[0, i], G[1, i] = mul(ch, cl, s[4, i], s[5, i])
    out[0, 0], out[1, 0] = G[0, 0], G[1, 0]
    out[2, 0], out[3, 0] = 0.0, 0.0
    ah, al = mul(cf[0], cf[1], F[0, 1], F[1, 1])
    bh, bl = mul(cf[2], cf[3], F[0, 2], F[1, 2])
    out[4, 0], out[5, 0] = sub(ah, al, bh, bl)
    for i in prange(1, N - 1):
        out[0, i], out[1, i] = G[0, i], G[1, i]
        dh, dl = sub(G[0, i + 1], G[1, i + 1], G[0, i - 1], G[1, i - 1])
        out[2, i], out[3, i] = mul(dh, dl, ar[0, i], ar[1, i])
        ph, pl = mul(ar[2, i], ar[3, i], F[0, i + 1], F[1, i + 1])
        qh, ql = mul(ar[4, i], ar[5, i], F[0, i - 1], F[1, i - 1])
        out[4, i], out[5, i] = sub(ph, pl, qh, ql)
    j = N - 1
    ch, cl = mul(alpha[0, j], alpha[1, j], b[0, j], b[1, j])
    for f in range(3):
        ah, al = mul(cf[4], cf[5], s[2 * f, j - 2], s[2 * f + 1, j - 2])
        bh, bl = mul(cf[6], cf[7], s[2 * f, j - 1], s[2 * f + 1, j - 1])
        ah, al = add(ah, al, bh, bl)
        bh, bl = mul(cf[8], cf[9], s[2 * f, j], s[2 * f + 1, j])
        ah, al = add(ah, al, bh, bl)
        ah, al = mul(ch, cl, ah, al)
        out[2 * f, j], out[2 * f + 1, j] = -ah, -al
    for i in prange(N - 2):
        for f in range(3):
            par = -1.0 if f == 1 else 1.0  # X is odd
            hi, lo = 2 * f, 2 * f + 1
            if i >= 2:
                m2h, m2l = s[hi, i - 2], s[lo, i - 2]
            else:
                m2h, m2l = par * s[hi, 2 - i], par * s[lo, 2 - i]
            if i >= 1:
                m1h, m1l = s[hi, i - 1], s[lo, i - 1]
            else:
                m1h, m1l = par * s[hi, 1], par * s[lo, 1]
            ph, pl = add(s[hi, i + 2], s[lo, i + 2], m2h, m2l)
            qh, ql = add(s[hi, i + 1], s[lo, i + 1], m1h, m1l)
            qh, ql = mul(qh, ql, 4.0, 0.0)
            ph, pl = sub(ph, pl, qh, ql)
            qh, ql = mul(s[hi, i], s[lo, i], 6.0, 0.0)
            ph, pl = add(ph, pl, qh, ql)
            ph, pl = mul(ar[6, i], ar[7, i], ph, pl)
            out[hi, i], out[lo, i] = sub(out[hi, i], out[lo, i], ph, pl)
    out[2, 0], out[3, 0] = 0.0, 0.0


@njit
def cfl_dt(rh, b, alpha, cfl):
    m = 1e300
    for i in range(rh.shape[0] - 1):
        c = max(alpha[0, i] * b[0, i], alpha[0, i + 1] * b[0, i + 1])
        if c <= 0.0:
            continue
        h = (rh[i + 1] - rh[i]) / c
        if h < m:
            m = h
    return cfl * m


@njit(parallel=True)
def _stage(y, s, ch, cl, k):
    for i in prange(s.shape[1]):
        for f in range(3):
            ph, pl = mul(ch, cl, k[2 * f, i], k[2 * f + 1, i])
            y[2 * f, i], y[2 * f + 1, i] = add(s[2 * f, i], s[2 * f + 1, i], ph, pl)


@njit(parallel=True)
def _rk_update(s, k1, k2, k3, k4, h6h, h6l):
    for i in prange(s.shape[1]):
        for f in range(3):
            hi, lo = 2 * f, 2 * f + 1
            ah, al = add(k2[hi, i], k2[lo, i], k3[hi, i], k3[lo, i])
            ah, al = mul(ah, al, 2.0, 0.0)
            ah, al = add(ah, al, k1[hi, i], k1[lo, i])
            ah, al = add(ah, al, k4[hi, i], k4[lo, i])
            ah, al = mul(ah, al, h6h, h6l)
            s[hi, i], s[lo, i] = add(s[hi, i], s[lo, i], ah, al)


@njit
def _solve_inside(s, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc, i_in):
    """solve_constraints, where a surface beyond the cell i_in does not count: the cells below it are solved again
    without it (the constraints integrate outward, so they do not depend on what follows)"""
    c_, i_ = solve_constraints(s, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc)
    if c_ >= 1.0 and i_ > i_in:
        c_, i_ = solve_constraints(s[:, :i_], a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc)
    return c_, i_


@njit
def _extrapolate(s, ng, order):
    """the last ng cells of the fields from the order + 1 cells before each, by a polynomial of that order"""
    N = s.shape[1]
    for j in range(N - ng, N):
        for f in range(3):
            hi, lo = 2 * f, 2 * f + 1
            h, l = 0.0, 0.0
            w = 1.0
            for q in range(1, order + 2):  # (-1)^(q+1) binomial(order + 1, q)
                w = w * (order + 2 - q) / q
                ph, pl = mul(s[hi, j - q], s[lo, j - q], w if q % 2 else -w, 0.0)
                h, l = add(h, l, ph, pl)
            s[hi, j], s[lo, j] = h, l


@njit
def _rk4_step(s, dt, a, b, alpha, mu, lnal, wk, F, G, k1, k2, k3, k4, tmp, rr, hh, p0, rp0, qc, cf, ar, i_in, ng, order):
    """one step of length dt; returns (trapped, max mu, its index), s unchanged when a stage is trapped at or below
    the cell i_in. ng > 0: the last ng cells are extrapolated after every stage instead of following the outer
    condition"""
    h6h, h6l = div(dt, 0.0, 6.0, 0.0)
    compute_rhs(s, k1, b, alpha, cf, ar, F, G)
    _stage(tmp, s, 0.5 * dt, 0.0, k1)
    _extrapolate(tmp, ng, order)
    c_, i_ = _solve_inside(tmp, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc, i_in)
    if c_ >= 1.0:
        return 1, c_, i_
    compute_rhs(tmp, k2, b, alpha, cf, ar, F, G)
    _stage(tmp, s, 0.5 * dt, 0.0, k2)
    _extrapolate(tmp, ng, order)
    c_, i_ = _solve_inside(tmp, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc, i_in)
    if c_ >= 1.0:
        return 1, c_, i_
    compute_rhs(tmp, k3, b, alpha, cf, ar, F, G)
    _stage(tmp, s, dt, 0.0, k3)
    _extrapolate(tmp, ng, order)
    c_, i_ = _solve_inside(tmp, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc, i_in)
    if c_ >= 1.0:
        return 1, c_, i_
    compute_rhs(tmp, k4, b, alpha, cf, ar, F, G)
    _rk_update(s, k1, k2, k3, k4, h6h, h6l)
    _extrapolate(s, ng, order)
    s[2, 0], s[3, 0] = 0.0, 0.0
    c_, i_ = _solve_inside(s, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc, i_in)
    return 0, c_, i_


@njit
def _evolve(s, t_end, cfl, bh_thresh, central_dt, disp_tmin, disp_frac, rdisp, dt_floor, max_central,
            rr, hh, p0, rp0, qc, cf, ar):
    N = s.shape[1]
    rh = rr[0]
    a = np.zeros((2, N)); a[0] = 1.0
    b = np.zeros((2, N)); b[0] = 1.0
    alpha = np.zeros((2, N)); alpha[0] = 1.0
    lnal = np.zeros((2, N))
    wk = np.zeros((10, N))
    mu = np.zeros(N)
    F = np.zeros((2, N)); G = np.zeros((2, N))
    k1 = np.zeros_like(s); k2 = np.zeros_like(s); k3 = np.zeros_like(s); k4 = np.zeros_like(s)
    tmp = np.zeros_like(s)
    central = np.zeros((max_central, 6)); nc = 0
    maxmu, imax = solve_constraints(s, a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc)
    peak = 0.0; status = 0; th, tl = 0.0, 0.0
    next_c = 0.0
    while True:
        dt = cfl_dt(rh, b, alpha, cfl)
        t = th
        if t >= next_c and nc < max_central:
            central[nc, 0] = t; central[nc, 1] = t; central[nc, 2] = s[0, 0] + s[1, 0]
            central[nc, 3] = alpha[0, 0]; central[nc, 4] = maxmu; central[nc, 5] = dt; nc += 1
            next_c = t + central_dt
        if not np.isfinite(s[0, 0]):
            break
        inner = 0.0
        for i in range(N):
            if rh[i] > rdisp:
                break
            if mu[i] > inner:
                inner = mu[i]
        if inner > peak:
            peak = inner
        if maxmu >= bh_thresh:
            status = 1; break
        if dt < dt_floor:
            status = 2; break
        if t > disp_tmin and inner < disp_frac * peak and inner < 0.3:
            break
        if t >= t_end:
            break
        trapped, c_, i_ = _rk4_step(s, dt, a, b, alpha, mu, lnal, wk, F, G, k1, k2, k3, k4, tmp, rr, hh, p0, rp0, qc,
                                    cf, ar, N, 0, 2)
        if trapped:
            status = 1; break
        maxmu, imax = c_, i_
        th, tl = add(th, tl, dt, 0.0)
    return status, th, peak, central[:nc]


def evolve(r, chi, X, Pt, n, l, L, t_end, cfl, eps, bh_thresh, central_dt, disp_tmin, disp_frac, snap_tmin, snap_dt,
           max_snaps, pw, rdisp, dt_floor, max_central, snap_Tstar):
    """ell_collapse.evolve's signature and return value at l = 0, snap_dt = 0, in double-double"""
    if int(l) != 0 or snap_dt > 0:
        raise ValueError("ell_collapse_dd.evolve: l = 0 and snap_dt = 0 only")
    dx, Lg, rmax, rg = _LAST_GRID
    A_, r0_, de_, s0 = _LAST_ID
    if not (np.array_equal(r, rg) and np.array_equal(chi, s0[0]) and np.array_equal(X, s0[2])
            and not np.any(Pt)):
        raise ValueError("ell_collapse_dd.evolve: data are not those of the last make_grid and initial_data")
    arr, consts = _coeffs(dx, Lg, r.size - 1, float(n), float(eps))
    ar = np.ascontiguousarray(np.concatenate([arr["cX"], arr["cPp"], arr["cPm"], arr["sc"]]))
    s = s0.copy()
    status, t, peak, central = _evolve(s, float(t_end), float(cfl), float(bh_thresh), float(central_dt),
                                       float(disp_tmin), float(disp_frac), float(rdisp), float(dt_floor),
                                       int(max_central), arr["r"], arr["h"], arr["p0"], arr["rp0"], arr["qc"],
                                       consts, ar)
    return int(status), float(t), float(peak), central, np.zeros((0, 2)), np.zeros((0, 5, r.size))


# ---- evolution of given double-double data ----

@njit
def _end_coefficients(rr, n, nh, nl, cf):
    """the outer condition's three coefficients (compute_rhs's cf[4:]) for arrays that end at the cell n - 1"""
    q0h, q0l, q1h, q1l, q2h, q2l = rr[0, n - 3], rr[1, n - 3], rr[0, n - 2], rr[1, n - 2], rr[0, n - 1], rr[1, n - 1]
    d01h, d01l = sub(q0h, q0l, q1h, q1l)
    d02h, d02l = sub(q0h, q0l, q2h, q2l)
    d12h, d12l = sub(q1h, q1l, q2h, q2l)
    xh, xl = mul(d01h, d01l, d02h, d02l)
    cf[4], cf[5] = div(-d12h, -d12l, xh, xl)
    xh, xl = mul(d01h, d01l, d12h, d12l)
    cf[6], cf[7] = div(-d02h, -d02l, -xh, -xl)
    xh, xl = mul(d02h, d02l, d12h, d12l)
    th, tl = add(-d02h, -d02l, -d12h, -d12l)
    wh, wl = div(th, tl, xh, xl)
    th, tl = div(nh, nl, 2 * q2h, 2 * q2l)
    cf[8], cf[9] = add(wh, wl, th, tl)


@njit
def _speed(r, rh, b, alpha, n):
    """c = alpha / a at the radius r, linear between the cells"""
    i = min(max(np.searchsorted(rh[:n], r, side="right") - 1, 0), n - 2)
    u = (r - rh[i]) / (rh[i + 1] - rh[i])
    return (1 - u) * alpha[0, i] * b[0, i] + u * alpha[0, i + 1] * b[0, i + 1]


@njit
def _advance(s, th, tl, sh, sl, cfl, rec, nrec, edge, n, margin, nh, nl, a, b, alpha, mu, lnal, wk, F, G, k1, k2, k3,
             k4, tmp, rr, hh, p0, rp0, qc, cf, ar, ng, speed, order, plan):
    """steps from t = th + tl to t = sh + sl (the last step is cut to end there) and writes a row (t hi, t lo,
    Pt(0) hi, lo, chi(0) hi, lo, edge, cells) after every step. With edge > 0 the arrays end margin cells beyond the
    last cell inside the curve dr/dt = -speed c from that radius (speed 1: the ingoing ray); edge <= 0: all cells. Returns (t hi, t lo, rows,
    status, edge, cells): status 0 reached, 1 trapped inside the ray, 2 rec is full, 3 not finite, 4 the ray is at the
    centre. plan (m, 3), when not empty: step number nrec takes dt, cells and edge from plan[nrec] instead"""
    rh = rr[0]
    replay = plan.shape[0] > 0
    while True:
        remh, reml = sub(sh, sl, th, tl)
        if remh <= 1e-13 * abs(sh):
            return th, tl, nrec, 0, edge, n
        if nrec >= rec.shape[0]:
            return th, tl, nrec, 2, edge, n
        i_in = n - 1
        c1 = 0.0
        if replay:
            if nrec >= plan.shape[0]:
                return th, tl, nrec, 2, edge, n
            n = int(plan[nrec, 1])
            i_in = n - 1 - margin if edge > 0 else n - 1
            if edge > 0:
                _end_coefficients(rr, n, nh, nl, cf)
        elif edge > 0:
            i_in = np.searchsorted(rh[:n], edge, side="right") - 1
            n = min(n, i_in + 1 + margin)
            if i_in < 8:
                return th, tl, nrec, 4, edge, n
            c1 = _speed(edge, rh, b, alpha, n)
            _end_coefficients(rr, n, nh, nl, cf)
        dt = plan[nrec, 0] if replay else cfl_dt(rh[:n], b, alpha, cfl)
        if dt >= remh and not replay:
            dt = remh
        trapped, c_, i_ = _rk4_step(s[:, :n], dt, a, b, alpha, mu, lnal, wk, F, G, k1, k2, k3, k4, tmp, rr, hh, p0, rp0,
                                    qc, cf, ar, i_in, ng, order)
        if trapped:
            return th, tl, nrec, 1, edge, n
        if replay:
            edge = plan[nrec, 2]
        elif edge > 0:
            c2 = _speed(edge - speed * dt * c1, rh, b, alpha, n)
            edge = edge - 0.5 * speed * dt * (c1 + c2)
        th, tl = add(th, tl, dt, 0.0)
        rec[nrec, 0], rec[nrec, 1] = th, tl
        rec[nrec, 2], rec[nrec, 3] = s[4, 0], s[5, 0]
        rec[nrec, 4], rec[nrec, 5] = s[0, 0], s[1, 0]
        rec[nrec, 6], rec[nrec, 7] = edge, n
        nrec += 1
        if not np.isfinite(s[4, 0]):
            return th, tl, nrec, 3, edge, n


def evolve_data(r_dec, s0, nd, t_stops, cfl=0.3, eps=0.5, on_stop=None, max_steps=4000000, edge=0.0, margin=8,
                ghosts=0, speed=1.0, order=2, replay=None):
    """evolve the double-double data s0 (6, N): chi, X, Pt as hi, lo rows, on the decimal radii r_dec (r[0] = 0), with
    n = D - 2 = nd (a Decimal), to the increasing times t_stops. edge > 0: follow the ingoing ray from that radius and
    drop the cells beyond it, all but margin of them (a surface out there does not stop the run). ghosts > 0: the last
    ghosts cells are extrapolated by a polynomial of the given order instead of following the outer condition. speed > 1: the edge moves
    faster than light, dr/dt = -speed c, so nothing enters through it. on_stop(k, t, s, a,
    alpha, edge) is called at k = 0 (t = 0) and at each stop k = 1.. with the fields and the metric of that time, cut to
    the cells still evolved; s, a, alpha are (.., n) hi/lo arrays. Returns (status, t, record): the record's row per
    step is (t hi, t lo, Pt(0) hi, lo, chi(0) hi, lo, edge, cells), its first row t = 0. replay: such a record, whose
    step sizes, cells and edge this run takes instead of its own, so that the difference of the two runs is the response
    of one fixed scheme to the difference of their data."""
    arr, consts = coeffs_from(r_dec, nd, eps)
    ar = np.ascontiguousarray(np.concatenate([arr["cX"], arr["cPp"], arr["cPm"], arr["sc"]]))
    rr, hh, p0, rp0, qc = arr["r"], arr["h"], arr["p0"], arr["rp0"], arr["qc"]
    nh, nl = dd(nd)
    s = np.ascontiguousarray(s0.copy())
    N = s.shape[1]
    if len(r_dec) != N:
        raise ValueError("evolve_data: s0 and r_dec have different lengths")
    a = np.zeros((2, N)); a[0] = 1.0
    b = np.zeros((2, N)); b[0] = 1.0
    alpha = np.zeros((2, N)); alpha[0] = 1.0
    lnal = np.zeros((2, N))
    wk = np.zeros((10, N))
    mu = np.zeros(N)
    F = np.zeros((2, N)); G = np.zeros((2, N))
    k1, k2, k3, k4, tmp = (np.zeros_like(s) for _ in range(5))
    edge = float(edge)
    n = N
    if edge > 0:
        n = min(N, int(np.searchsorted(rr[0], edge, side="right")) + margin)
    _solve_inside(s[:, :n], a, b, alpha, mu, lnal, wk, rr, hh, p0, rp0, qc, n - 1)
    rec = np.zeros((max_steps + 1, 8))
    rec[0, 2:] = s[4, 0], s[5, 0], s[0, 0], s[1, 0], edge, n
    nrec, th, tl, status = 1, 0.0, 0.0, 0
    plan = np.zeros((0, 3))
    if replay is not None:  # the record of another run on the same grid: its steps, cells and edge
        plan = np.zeros((replay.shape[0], 3))
        plan[1:, 0] = (replay[1:, 0] - replay[:-1, 0]) + (replay[1:, 1] - replay[:-1, 1])
        plan[:, 1], plan[:, 2] = replay[:, 7], replay[:, 6]
    if on_stop:
        on_stop(0, 0.0, s[:, :n], a[:, :n], alpha[:, :n], edge)
    for k, (sh, sl) in enumerate((t if isinstance(t, tuple) else (float(t), 0.0) for t in t_stops), 1):
        th, tl, nrec, status, edge, n = _advance(s, th, tl, sh, sl, float(cfl), rec, nrec, edge, n, int(margin), nh, nl,
                                                 a, b, alpha, mu, lnal, wk, F, G, k1, k2, k3, k4, tmp,
                                                 rr, hh, p0, rp0, qc, consts.copy(), ar,
                                                 int(ghosts), float(speed), int(order), plan)
        if status:
            break
        if on_stop:
            on_stop(k, th, s[:, :n], a[:, :n], alpha[:, :n], edge)
    return int(status), float(th), rec[:nrec].copy()


# ---- selftest ----

@njit
def _ops(a, b, out):
    for i in range(a.shape[0]):
        out[i, 0], out[i, 1] = add(a[i, 0], a[i, 1], b[i, 0], b[i, 1])
        out[i, 2], out[i, 3] = mul(a[i, 0], a[i, 1], b[i, 0], b[i, 1])
        out[i, 4], out[i, 5] = div(a[i, 0], a[i, 1], b[i, 0], b[i, 1])


@njit
def _ops1(x, e, out):
    for i in range(x.shape[0]):
        out[i, 0], out[i, 1] = rsqrt(x[i, 0], x[i, 1])
        out[i, 2], out[i, 3] = dexp(e[i, 0], e[i, 1])


def _opt(name, default):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


def selftest():
    n = int(_opt("n", "100000"))
    rng = np.random.default_rng(1156)

    def pair(h):
        lo = h * rng.uniform(-1, 1, n) * 2.0 ** -54
        s = h + lo
        return np.stack([s, lo - (s - h)], axis=1)

    def draw():
        return pair(rng.uniform(1, 2, n) * np.exp2(rng.integers(-300, 300, n)) * rng.choice([-1.0, 1.0], n))

    a, b = draw(), draw()
    a[: n // 10, 0] = -b[: n // 10, 0] * (1 + rng.uniform(-1, 1, n // 10) * 2.0 ** -40)
    a[: n // 10, 1] = 0.0
    x = pair(np.abs(draw()[:, 0]))
    e = pair(rng.uniform(-60, 5, n))
    out = np.zeros((n, 6))
    _ops(a, b, out)
    o1 = np.zeros((n, 4))
    _ops1(x, e, o1)
    worst = {}
    tests = (("add", out, 0, lambda i: (Decimal(a[i, 0]) + Decimal(a[i, 1])) + (Decimal(b[i, 0]) + Decimal(b[i, 1]))),
             ("mul", out, 2, lambda i: (Decimal(a[i, 0]) + Decimal(a[i, 1])) * (Decimal(b[i, 0]) + Decimal(b[i, 1]))),
             ("div", out, 4, lambda i: (Decimal(a[i, 0]) + Decimal(a[i, 1])) / (Decimal(b[i, 0]) + Decimal(b[i, 1]))),
             ("rsqrt", o1, 0, lambda i: 1 / (Decimal(x[i, 0]) + Decimal(x[i, 1])).sqrt()),
             ("exp", o1, 2, lambda i: (Decimal(e[i, 0]) + Decimal(e[i, 1])).exp()))
    for name, arr_, k, f in tests:
        w = 0.0
        for i in range(n):
            exact = f(i)
            got = Decimal(arr_[i, k]) + Decimal(arr_[i, k + 1])
            if exact != 0:
                w = max(w, float(abs(got - exact) / abs(exact)))
        worst[name] = w
    ok = all(v < 1e-30 for v in worst.values())
    print(json.dumps(dict(n=n, mutate="prod" if MUT_PROD else "none", f64=F64, worst_rel=worst, bar=1e-30,
                          passed=ok)))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(selftest() if len(sys.argv) > 1 and sys.argv[1] == "selftest" else 2)
