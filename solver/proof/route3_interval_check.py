#!/usr/bin/env python3
"""Second reader of route 3 on an interval of omega: point values of the plain recursion (#361; proof/route3_interval_review.md).

NEEDS an 80-bit np.longdouble (x86-64).  ARM Macs have 64 bits: the script stops there with a message.

What it does.  For one point omega = w0(1 + s) (w0 = 2 pi/1.64389375 at 300 bits, then rounded to longdouble) it builds, from the
recursion written in notes/P6_route3.md 10.14.3 (Lemma M) and 10.19 (template, cut, gate), with no code of route3_super*.py or
route3_cut_group.py:
  * the exact tables X_m(l), m <= 99, l <= Ltab: the majorant from x_1 alone, late level X_m(Ltab) = (Q_m + C2_m/(Ltab-1)) t_Ltab
    (Crude's bound from L1 to L5 of 10.17.2, in the form |u_m(l)| <= Q_m + C2_m/(l-1) for l >= 2m);
  * C = X_99(0) q^(-N0/2) of the template point (omega_T = w0(1 + r)) and kappa0 = mu omega_T^2/4: the template T_m(l) = C q^(m/2)
    (N0/m)^2 u~ kappa0^l m^(2l)/l! is a set of fixed numbers;
  * for odd nu = 101 .. numax: X_nu from the plain recursion with the tails X_m = T_m (cut: U_m t_l from l = L0(m)), the level
    X_nu(L0) = T_nu(L0), L0 = ceil(1.81 nu); the ratios X_nu(l)/T_nu(l) and beta/margin;  nu = 553 once more (Lemma Z, direct);
  * the gate G(m) = log10 T_m(L0)/(U_m t_L0), U_m the sup of Crude's bound (m <= 351) or 0.2895 4.2^m/m^2 (Lemma U at the edge of 0.0207).
Every quantity is a nonnegative sum, so no cancellation.  Arrays are stored times S^l (S = 1e-3), which commutes with convolution and
keeps t_l and T_m(l) inside the range of longdouble.  Exit 1 if a gate fails.

SHARES with the author's program: python-flint, the recursion as the notes define it, nothing else of route3_*.  SHARES with the Lemma U
review: `lemmau_second.py` (MyCrude, my_consts) for Crude's U_m and Q_m, C2_m, with its omega patched to the point's omega.

Run from solver/proof under nice -n 10.  Stages:
  --stage template --r R --out T.json            tables at w0(1+R); writes C, kappa0 (needs ~3 min)
  --stage run --template T.json --s S --out O.json [--numax 551]
Controls (each exit 1):  --mutate=kappa_lo (kappa0 at the lower end), --mutate=lowT:F (C times F), --s 3e-3 with the template of
7.8e-4, --mutate=dropk2 and --mutate=scale (--stage selftest).
"""
import argparse
import csv
import json
import math
import os
import sys
import time

import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
LD = np.longdouble
if np.finfo(LD).nmant < 63:
    sys.exit("route3_interval_check.py needs an 80-bit np.longdouble (x86-64); this machine has %d bits. Stopping." % (np.finfo(LD).nmant + 1))
np.seterr(all="ignore")

N0, MU, Q, CUT, UT = 99, LD(9) / 10, LD(35) / 1000, LD(181) / 100, LD(102) / 100
S = LD(1) / 1000
NL = 1003                      # array length of the main phase: indices 0 .. 1002 >= L0(553) + 1
XH_EDGE, K_U = LD("0.2895"), LD("4.2")


def omega_arb(s):
    ctx.prec = 300
    return 2 * arb.pi() / arb("1.64389375") * (1 + arb(s))


def ld(a):
    return LD(a.str(40, radius=False))


def L0(m):
    return int(math.ceil(1.81 * m - 1e-12))


class Pt:
    """everything that depends on omega: |a^k_l|, t_l, the scaled arrays"""

    def __init__(self, w, N):
        self.w, self.N = w, N
        self.cp = w * w / 4
        l = np.arange(N + 2, dtype=LD)
        self.l = l
        self.r = np.sqrt(((l + LD(1) / 2) ** 2 + self.cp) * ((l + 1) ** 2 + self.cp)) / (l + 1)     # |a^1_l|
        t = np.ones(N + 2, dtype=LD)
        for j in range(N + 1):
            t[j + 1] = t[j] * self.r[j] * S
        self.t = t                                                                                    # t_l S^l

    def an(self, nu):
        c = nu * nu * self.cp
        l = self.l[: self.N + 1]
        return np.sqrt(((l + LD(1) / 2) ** 2 + c) * ((l + 1) ** 2 + c)) / (l + 1)

    def cj(self, nu, n):
        j = self.l[:n]
        return np.sqrt((2 * j + 2) ** 2 + (nu * self.w) ** 2) / (4 * (j + 1))

    def sc(self, m, n):
        return np.sqrt((2 * self.l[:n] + 1) ** 2 + (m * self.w) ** 2)


def conv(a, b, n):
    return np.convolve(a[:n], b[:n])[:n]


class Tables:
    """X (majorant), Sh (S-hat), G (g-hat), E (e-hat) by order, all times S^l, length N"""

    def __init__(self, pt, N, mutate=""):
        self.pt, self.N, self.mut = pt, N, mutate
        self.X, self.Sh, self.G, self.E = {1: pt.t[:N].copy()}, {1: pt.sc(1, N) * pt.t[:N]}, {}, {}

    def lapse(self, k):
        """e-hat^(k), g-hat^(k) from the X of orders < k"""
        N, X = self.N, self.X
        es = np.zeros(N - 1, dtype=LD)
        for k1 in range(1, k, 2):
            k2 = k - k1
            if k1 > k2:
                break
            c = conv(X[k1], X[k2], N - 1)
            es += c if k1 == k2 else 2 * c
        E = np.zeros(N, dtype=LD)
        E[1:] = es * (S / 4) if self.mut != "scale" else es * (S * S / 4)
        G = E.copy()
        for k1 in range(2, k - 1, 2):
            G += conv(self.G[k1], self.E[k - k1], N)
        G[1:] /= 2 * np.arange(1, N, dtype=LD)
        self.E[k], self.G[k] = E, G

    def AB(self, nu, nB):
        """A(l) = sum_k conv(g_k, Sh_{nu-k})(l) for l < N;  B(j) = sum_k conv(g_k, X_{nu-k})(j) for j < nB"""
        N = self.N
        A = np.zeros(N, dtype=LD)
        B = np.zeros(nB, dtype=LD)
        for k in range(2, nu, 2):
            if self.mut == "dropk2" and k == 2:
                continue
            A += conv(self.G[k], self.Sh[nu - k], N)
            B += conv(self.G[k], self.X[nu - k], nB)
        return A, B

    def beta(self, nu, A, B, L):
        pt = self.pt
        return pt.cj(nu, L) * A[:L] + B[1: L + 1] / S

    def back(self, nu, beta, level, L):
        """X(l) = (X(l+1) + beta(l))/|a_l| backwards from X(L) = level (scaled)"""
        a = self.pt.an(nu)
        x = np.zeros(L + 1, dtype=LD)
        x[L] = level
        for l in range(L - 1, -1, -1):
            x[l] = (x[l + 1] / S + beta[l]) / a[l]
        return x

    def add_order(self, nu, x, A):
        """store X_nu and S-hat_nu (the S-hat of the stored X)"""
        N = self.N
        xf = np.zeros(N, dtype=LD)
        xf[: len(x)] = x[:N]
        self.X[nu] = xf
        self.Sh[nu] = self.pt.sc(nu, N) * xf + A


def crude(w_arb, nmax):
    """U_m, Q_m, C2_m from the Lemma U review's MyCrude at this omega (float64)"""
    import lemmau_second as LU
    LU.omega = lambda: w_arb
    C = LU.my_consts()
    M = LU.MyCrude(nmax, C, "note")
    for nu in range(3, nmax + 1, 2):
        M.order(nu)
    return M


def build_tables(pt, Ltab, cr, mutate="", verbose=True):
    """the exact tables m <= 99 to l = Ltab"""
    N = Ltab + 1
    T = Tables(pt, N, mutate)
    t0 = time.time()
    for nu in range(3, N0 + 1, 2):
        T.lapse(nu - 1)
        A, B = T.AB(nu, N)
        be = T.beta(nu, A, B, Ltab)
        lev = LD(cr.Q[nu] + cr.parts[nu]["C2"] / (Ltab - 1)) * pt.t[Ltab]
        x = T.back(nu, be, lev, Ltab)
        T.add_order(nu, x, A)
        if verbose and nu % 20 == 1:
            print("  table nu=%d X(0)=%s  %.0fs" % (nu, LD.__repr__(x[0]), time.time() - t0), flush=True)
    return T


def trim(T, N):
    for d in (T.X, T.Sh, T.G, T.E):
        for k in d:
            d[k] = d[k][:N].copy()
    T.N = N


def logT(C, kap, m, l):
    """log of T_m(l) S^l for an array of l"""
    lg = np.concatenate([[LD(0)], np.cumsum(np.log(np.arange(1, len(l) + 1, dtype=LD)))])[: len(l)]
    return (np.log(C) + (m / LD(2)) * np.log(Q) + 2 * np.log(LD(N0) / m) + np.log(UT) + l * np.log(kap * m * m * S) - lg)


def U_sup(m, cr):
    if m <= 351:
        return LD(cr.X[m])
    return XH_EDGE * np.exp(m * np.log(K_U) - 2 * np.log(LD(m)))


def run_orders(T, pt, C, kap, cr, numax, cut=True, extra=(553,), verbose=True):
    """orders 101 .. numax (odd) and the extras with the tails X_m = T_m (cut beyond L0(m))"""
    N = T.N
    l = pt.l[:N]
    res = {}
    t0 = time.time()
    for nu in list(range(N0 + 2, numax + 1, 2)) + [e for e in extra if e > numax]:
        Lz = L0(nu)
        T.lapse(nu - 1)
        A, B = T.AB(nu, Lz + 1)
        be = T.beta(nu, A, B, Lz)
        lt = logT(C, kap, nu, l)
        Tt = np.exp(lt)
        x = T.back(nu, be, Tt[Lz], Lz)
        a = pt.an(nu)
        marg = a[:Lz] * Tt[:Lz] - Tt[1: Lz + 1] / S
        rat = x[:Lz] / Tt[:Lz]
        rb = be / marg
        lg = np.log10(Tt[Lz] / (pt.t[Lz] * U_sup(nu, cr)))
        res[nu] = dict(Lz=Lz, ratio_max=float(rat.max()), ratio_arg=int(rat.argmax()), ratio0=float(rat[0]), beta_over_margin=float(rb.max()),
                       beta_arg=int(rb.argmax()), gate=float(lg), margin_min=float(marg.min()))
        # the stored order is the template (induction hypothesis), with the cut beyond L0
        tt = Tt.copy()
        if cut:
            tt[Lz:] = U_sup(nu, cr) * pt.t[Lz:N]
        else:
            tt[Lz:] = 0
        T.add_order(nu, tt, A)
        if verbose and (nu % 50 == 1 or nu == numax or nu in extra):
            print("  nu=%d ratio_max=%.5f (l=%d) ratio0=%.5f beta/margin=%.5f gate=%.4f  %.0fs"
                  % (nu, res[nu]["ratio_max"], res[nu]["ratio_arg"], res[nu]["ratio0"], res[nu]["beta_over_margin"], res[nu]["gate"], time.time() - t0), flush=True)
    return res


def gates_only(pt, C, kap, cr, mmax=551):
    """log10 gate for every odd m in [101, mmax], with Crude / Lemma U"""
    out = {}
    for m in range(N0 + 2, mmax + 1, 2):
        Lz = L0(m)
        l = pt.l[: Lz + 1]
        lt = logT(C, kap, m, l)
        out[m] = float(np.log10(np.exp(lt[Lz]) / (pt.t[Lz] * U_sup(m, cr))))
    return out


def arb_ref(w, L, numax, levf):
    """the same recursion in arb at 300 bits with literal sums and no scaling (orders <= numax, l <= L); returns X, t"""
    ctx.prec = 300
    cp = w * w / 4

    def a(k, l):
        c = k * k * cp
        return (((l + arb(1) / 2) ** 2 + c) * ((l + 1) ** 2 + c)).sqrt() / (l + 1)
    t = [arb(1)]
    for l in range(L):
        t.append(t[-1] * a(1, l))
    X = {1: t[: L + 1]}
    Sh = {1: [((2 * l + 1) ** 2 + w * w).sqrt() * t[l] for l in range(L + 1)]}
    G, E = {}, {}
    for nu in range(3, numax + 1, 2):
        k = nu - 1
        e = [arb(0)] * (L + 1)
        for i in range(1, L + 1):
            e[i] = sum((X[k1][j] * X[k - k1][i - 1 - j] for k1 in range(1, k, 2) for j in range(i)), arb(0)) / 4
        g = [arb(0)] * (L + 1)
        for i in range(1, L + 1):
            nest = sum((G[k1][b] * E[k - k1][i - b] for k1 in range(2, k - 1, 2) for b in range(1, i)), arb(0))
            g[i] = (e[i] + nest) / (2 * i)
        E[k], G[k] = e, g
        A = [sum((G[kk][i] * Sh[nu - kk][l - i] for kk in range(2, nu, 2) for i in range(1, l + 1)), arb(0)) for l in range(L + 1)]
        be = []
        for j in range(L):
            cj = ((2 * j + 2) ** 2 + (nu * w) ** 2).sqrt() / (4 * (j + 1))
            Bj = sum((G[kk][i] * X[nu - kk][j + 1 - i] for kk in range(2, nu, 2) for i in range(1, j + 2)), arb(0))
            be.append(cj * A[j] + Bj)
        x = [arb(0)] * (L + 1)
        x[L] = levf * t[L]
        for l in range(L - 1, -1, -1):
            x[l] = (x[l + 1] + be[l]) / a(nu, l)
        X[nu] = x
        Sh[nu] = [((2 * l + 1) ** 2 + (nu * w) ** 2).sqrt() * x[l] + A[l] for l in range(L + 1)]
    return X, t


def selftest(a, mut):
    """(1) the longdouble recursion against arb literal sums, orders <= 13, l <= 40; (2) the majorant dominates the stored true |x_{nu,0}|
    (data/route3_h1_exact.csv, omega_0) and Crude dominates the stored true peak of |u_nu|; exit 1 if not"""
    w = omega_arb(0)
    L, nm = 40, 13
    pt = Pt(ld(w), L + 1)
    T = Tables(pt, L + 1, mut)
    levf = 0.01
    for nu in range(3, nm + 1, 2):
        T.lapse(nu - 1)
        A, B = T.AB(nu, L + 1)
        x = T.back(nu, T.beta(nu, A, B, L), LD(levf) * pt.t[L], L)
        T.add_order(nu, x, A)
    X, t = arb_ref(w, L, nm, arb(levf))
    worst = 0.0
    for nu in range(1, nm + 1, 2):
        for l in range(L + 1):
            ref = X[nu][l] * arb(str(S)) ** l
            d = abs(float((LD(ref.str(40, radius=False)) - T.X[nu][l]) / T.X[nu][l]))
            worst = max(worst, d)
    ok1 = worst < 1e-15
    print("arb vs longdouble, nu <= %d, l <= %d: worst relative difference %.2e (gate 1e-15)" % (nm, L, worst))
    cr = crude(w, 99)
    pt2 = Pt(ld(w), a.ltab + 1)
    T2 = build_tables(pt2, a.ltab, cr, mut, verbose=False)
    ex = {int(r["nu"]): r for r in csv.DictReader(open(os.path.join(HERE, "data/route3_h1_exact.csv")))}
    minr, minc, wr = 1e99, 1e99, None
    for nu in range(3, N0 + 1, 2):
        rr = float(T2.X[nu][0]) / float(ex[nu]["abs_x0"])
        minr = min(minr, rr)
        if rr == minr:
            wr = nu
        minc = min(minc, cr.X[nu] / float(ex[nu]["peak_abs_u"]))
    ok2 = minr >= 1 and minc >= 1
    print("X_nu(0)/true |x_nu,0| >= %.4f (nu = %s), Crude sup / true peak >= %.4f (nu = 3 .. 99, Ltab = %d)" % (minr, wr, minc, a.ltab))
    print("X_99(0) = %s" % T2.X[99][0])
    return 0 if (ok1 and ok2) else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("template", "run", "selftest"), required=True)
    ap.add_argument("--r", default="7.8e-4")
    ap.add_argument("--s", default=None, help="point omega = w0 (1 + s); default: the template point")
    ap.add_argument("--template", default=None)
    ap.add_argument("--numax", type=int, default=551)
    ap.add_argument("--ltab", type=int, default=2910)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nocut", action="store_true")
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    mut = a.mutate.split("=", 1)[-1] if a.mutate.startswith("--mutate=") else a.mutate
    t0 = time.time()
    if a.stage == "selftest":
        return selftest(a, mut)
    if a.stage == "template":
        w = omega_arb(arb(a.r))
        pt = Pt(ld(w), a.ltab + 1)
        cr = crude(w, 101)
        T = build_tables(pt, a.ltab, cr, mut)
        x99 = T.X[99][0]
        C = x99 * np.exp(-(N0 / LD(2)) * np.log(Q))
        kap = MU * pt.cp
        json.dump(dict(r=a.r, w=str(ld(w)), x99=str(x99), C=str(C), kappa0=str(kap), ltab=a.ltab, secs=time.time() - t0), open(a.out, "w"), indent=1)
        print("template: x99 = %s  C = %s  kappa0 = %s" % (x99, C, kap))
        return 0
    tm = json.load(open(a.template))
    r = tm["r"]
    s = a.s if a.s is not None else r
    w = omega_arb(arb(s))
    pt = Pt(ld(w), a.ltab + 1)
    C, kap = LD(tm["C"]), LD(tm["kappa0"])
    if mut == "kappa_lo":
        kap = MU * ld(omega_arb(-arb(r))) ** 2 / 4
    if mut.startswith("lowT:"):
        C = C * LD(mut.split(":")[1])
    cr = crude(w, 351)
    T = build_tables(pt, a.ltab, cr)
    x99 = T.X[99][0]
    trim(T, NL)
    res = run_orders(T, pt, C, kap, cr, a.numax, cut=not a.nocut)
    gt = gates_only(pt, C, kap, cr)
    rows = [v for k, v in res.items() if k <= a.numax]
    worst = max(rows, key=lambda v: v["ratio_max"])
    wk = [k for k, v in res.items() if v is worst][0]
    gmin_m = min(gt, key=gt.get)
    ok_ratio = all(v["ratio_max"] < 1 for v in res.values())
    ok_gate = gt[gmin_m] >= 9.65
    ok_c2 = float(kap) > 1.81 ** 2
    ok_z = all(v["beta_over_margin"] < 1 for v in res.values())
    summ = dict(stage="run", r=r, s=s, mutate=mut, w=str(pt.w), x99_point=str(x99), C=str(C), kappa0=str(kap), kappa0_minus_c2=float(kap - CUT * CUT),
                worst_ratio=worst["ratio_max"], worst_nu=wk, ratio0_101=res[101]["ratio0"], ratio0_last=res[a.numax]["ratio0"],
                gate_min=gt[gmin_m], gate_min_m=gmin_m, gate_101=gt[101], lemmaZ_553=res.get(553, {}), ok_ratio=ok_ratio, ok_gate=ok_gate, ok_c2=ok_c2, ok_z=ok_z,
                secs=time.time() - t0)
    json.dump(dict(summary=summ, orders=res, gates=gt), open(a.out, "w"), indent=1)
    print(json.dumps(summ, indent=1))
    return 0 if (ok_ratio and ok_gate and ok_c2 and ok_z) else 1


if __name__ == "__main__":
    sys.exit(main())
