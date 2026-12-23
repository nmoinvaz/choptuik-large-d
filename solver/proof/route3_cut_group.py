#!/usr/bin/env python3
"""The cut tails in B2's multinomial identity: a lemma for every order (notes/P6_route3.md 10.19.1; issue #361; proof/lemmaZ_cut_group.md).

STATEMENT.  nu odd >= 203, n >= 2 odd orders m_i >= 101 with sum m_i <= nu, L < L0(nu) = ceil(1.81 nu).  Tail i is its slot s_m(l) = u~ (K m^2)^l / l! for l < L0(m) and the cut
tail U_m t_l e^(g l) / (C q^(m/2) w_m) for l >= L0(m) = ceil(1.81 m); K = kappa0 e^g, g = 2 / (nu w + 1).  The n-fold convolution at L is at most u~^n (K nu^2)^L / L!.

WHAT IS CHECKED (python-flint arb unless marked float; each prints its verdict, the run exits 0 or 1)
  gate     the level gate U_m t_L0 <= 10^-9.65 T_m(L0) for every odd m in [101, MG], from the tables (enclosures)            [input G of the lemma; Crude below 353, Lemma U above]
  facts    r_k <= k + 1 for k >= 8 (positive coefficients, arb), kappa0 > c^2, the constants xi, theta
  slots    the cut tail against the slot of order nu (true, the bound used) and of order m (the false step of 10.19.1: first l reported); Lemma 1 (eps bound), float
  stirling Lemma 3 on 2e5 random integer sets (float): ln summand <= q E + ln(q/Lambda) + 0.001
  lemmaE   the exponent inequality E <= T(y) of step 4, by branch and bound over (y, x) in arb, the maximum over X taken in closed form (concave in X)
  closed   the scalar inequality (F) of the proof in arb: every (k, m_S) at nu = 203 ... 1437 and a lattice up to 10^6 and 10^300
  direct_cut  the cut part of the group subset by subset (the convolution of the cut tails of S with the slots of the rest, all terms positive) against the proof's bound D_S
  direct   the group convolution itself (float64 logs, the review's convention) against the proof's per-subset bound and against the statement: every composition for n = 2,
           a coarse grid for n = 3, 4, at nu = 553, 737, 1437
MUTATIONS (each must exit 1)
  --mutate=slot   the cut tail is claimed to lie below the slot of order m (the false step)  -> `slots` fails
  --mutate=rest   the factor (1 - y)^2 of the rest's own slots is dropped                     -> `lemmaE` and `direct` fail
  --mutate=gate   the gate 10^-9.65 is replaced by 1e9                                        -> `closed` fails (the edge case S = all tails)
  --mutate=tight  the gate is claimed as 10^-9.70, which the data (9.65026 at m = 101) do not give -> `gate` and `direct_cut` fail

RUN, from solver/proof (tables: `route3_super.py --crude_cache 351 crude351.pkl`; `route3_lemmaz_rev.py --rebuild 99 2910 crude351.pkl t99.pkl --crude53`, 10 min):
  nice -n 10 python3 route3_cut_group.py --all t99.pkl crude351.pkl [--procs 4] [--mutate=...]
  single parts: --gate, --facts, --slots, --lemmaE, --closed, --direct NU TABLE CRUDE
Needs no 80-bit np.longdouble (arb and float64 only), so it also runs on ARM Macs.
"""
import math
import os
import pickle
import sys
import time
from math import ceil, lgamma, log
from multiprocessing import Pool

import numpy as np
from flint import arb, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import route3_lemmaz_rev as R   # tables, Crude's levels, t_l: read the way the review reads them

MUT = ""
C = 1.81
LN10 = math.log(10)
EPS0 = -9.65 * LN10          # ln of the gate factor; --mutate=gate sets it to ln 1e9
PREC = 300
STATE = {}


def setprec(p=PREC):
    ctx.prec = p


def load(table, crude):
    if "P" in STATE:
        return STATE
    setprec()
    tab, _ = R.load_table(table)
    P = R.Par(tab, N0=99)
    STATE.update(P=P, Cd=R.load_crude(crude), table=table, crude=crude)
    return STATE


def Um_arb(m):
    """sup |u_m|: Crude's pointwise level for m <= 351, Lemma U above (as the review's cut_slots and cut_groups)"""
    Cd = STATE["Cd"]
    L0m = int(ceil(C * m))
    if m <= 351:
        c = Cd[m]
        U = c["Q"] + c["C2"] / (max(L0m, c["j0"]) - 1)
        for l in range(L0m, c["j0"]):
            U = max(U, c["Xl"][l])
        return U.upper()
    return arb("0.27018") * arb(4.2) ** m / arb(m) ** 2


# ----------------------------------------------------------------------------------------------------------------- gate
def check_gate(MG=6001):
    setprec()
    P = STATE["P"]
    L0max = int(ceil(C * MG))
    t = R.tvec(L0max + 3, P.w)
    worst, arg = None, None
    lo_all = arb(9.65)
    for m in range(101, MG + 1, 2):
        L0 = int(ceil(C * m))
        lnT = (P.C.log() + P.q.log() * m / 2 + 2 * (arb(99) / m).log() + P.ut.log() + L0 * P.k0.log() + 2 * L0 * arb(m).log() - arb(L0 + 1).lgamma())
        G = (lnT - t[L0].log() - Um_arb(m).log()) / arb(10).log()
        g = G.lower()
        if worst is None or g < worst:
            worst, arg = g, m
    need = -EPS0 / LN10
    ok = bool(worst >= arb(need))
    print(f"gate: min over odd m in [101, {MG}] of log10 T_m(L0)/(t_L0 U_m) >= {float(worst.mid()):.5f} at m = {arg}; the proof needs >= {need:.4f}: {'ok' if ok else 'FAILS'}")
    return ok


# ----------------------------------------------------------------------------------------------------------------- facts
def check_facts():
    setprec()
    P = STATE["P"]
    a = P.w * P.w / 4
    # r_k <= k + 1 for k >= 8: (k + 1)^2 (k + 3/4) - a (2 k^2 + 3 k + 5/4) - a^2 has positive coefficients in j = k - 8
    from flint import arb_poly
    k = arb_poly([8, 1])
    pol = (k + 1) ** 2 * (k + arb(3) / 4) - a * (2 * k * k + 3 * k + arb(5) / 4) - a * a
    co = [pol[i] for i in range(pol.degree() + 1)]
    ok1 = all(bool(x > 0) for x in co)
    c2 = arb("1.81") ** 2
    ok2 = bool(P.k0 > c2)
    xi = arb("1.81") / P.k0.sqrt()
    print(f"facts: r_k <= k+1 for k >= 8: coefficients {[float(x.mid()) for x in co]} > 0: {ok1}; kappa0 = {P.k0.str(10, radius=False)} > c^2 = 3.2761: {ok2}; xi = c/sqrt(kappa0) = {xi.str(10, radius=False)}; theta = 1/xi = {(1/xi).str(8, radius=False)}")
    t = R.tvec(1500, P.w)
    ok3 = all(bool((t[j + 1] / t[j]) <= j + 1) for j in range(8, 1499))
    print(f"  t_(j+1)/t_j <= j + 1 for 8 <= j < 1499 (the table's own values): {ok3}")
    return ok1 and ok2 and ok3


# ----------------------------------------------------------------------------------------------------------------- slots and Lemma 1
def tables(nu):
    """float64 logs of t_l, lgamma and the constants for the order nu"""
    P = STATE["P"]
    L0nu = int(ceil(C * nu))
    NL = L0nu + 3
    t = R.tvec(NL, P.w)
    logt = np.array([float(x.log().mid()) for x in t])
    lk0 = float(P.k0.log().mid())
    gam = float((2 / (arb(nu) * P.w + 1)).mid())
    lut = log(1.02)
    lg = np.array([lgamma(l + 1) for l in range(NL + 1)])
    return dict(nu=nu, L0nu=L0nu, L=L0nu - 1, logt=logt, lk0=lk0, gam=gam, lut=lut, lg=lg, ls=np.arange(L0nu + 1))


def logamp(m):
    P = STATE["P"]
    return float((P.C * P.q.sqrt() ** m * (arb(99) / m) ** 2).log().mid())     # C q^(m/2) w_m: no u~ (the template T_m carries u~, the cut tail U_m t_l does not)


_UM = {}


def lnUm(m):
    if m not in _UM:
        _UM[m] = float(Um_arb(m).log().mid())
    return _UM[m]


def slot_s(T, m):
    ls = T["ls"][:T["L"] + 1]
    return T["lut"] + ls * (T["lk0"] + 2 * log(m) + T["gam"]) - T["lg"][:T["L"] + 1]


def cut_c(T, m):
    L = T["L"]
    ls = T["ls"][:L + 1]
    L0m = int(ceil(C * m))
    v = lnUm(m) + T["logt"][:L + 1] - logamp(m) + T["gam"] * ls
    return np.where(ls >= L0m, v, -np.inf)


def check_slots(nus=(553, 1437)):
    ok = True
    for nu in nus:
        T = tables(nu)
        L, ls = T["L"], T["ls"][:T["L"] + 1]
        slotnu = T["lut"] + ls * (T["lk0"] + 2 * log(nu) + T["gam"]) - T["lg"][:L + 1]
        print(f"slots: nu = {nu}")
        for m in (101, 103, 151, 201, 301, 351, 353, 501, 1001):
            if m > nu - 101:
                continue
            L0m = int(ceil(C * m))
            cut = cut_c(T, m)
            sm = slot_s(T, m)
            y = m / nu
            idx = np.arange(L0m, L)
            ref = sm if MUT == "slot" else slotnu                                       # the false step claims the slot of order m
            worst_ref = float((cut[L0m:L] - ref[L0m:L]).max())
            first_m = next((int(l) for l in idx if cut[l] > sm[l]), None)
            # Lemma 1: eps(l) <= 10^-9.65 y^(2 L0) (l!/L0!)^2 (kappa0 nu^2)^(L0 - l), eps = cut / slot_nu
            eps = cut[L0m:L] - slotnu[L0m:L]
            bound = EPS0 + 2 * L0m * log(y) + 2 * (T["lg"][L0m:L] - T["lg"][L0m]) + (L0m - idx) * (T["lk0"] + 2 * log(nu))
            w1 = float((eps - bound).max())
            good = worst_ref <= 0 and w1 <= 1e-9
            ok &= good
            print(f"  m = {m:4d}: max ln cut/slot_{'m' if MUT == 'slot' else 'nu'} = {worst_ref:9.2f}; first l with cut > slot_m: {first_m}; Lemma 1: max ln(eps/bound) = {w1:.4g} {'' if good else ' FAILS'}")
    return ok


# ----------------------------------------------------------------------------------------------------------------- Lemma E: branch and bound
def lemmaE_run(ylo, yhi, maxbox=300000):
    setprec(200)
    P = STATE["P"]
    c = arb("1.81")
    xi = c / P.k0.sqrt()
    mut_rest = MUT == "rest"

    def zlogz_neg_upper(z):
        if z.lower() > 0:
            return -(z * z.log())
        zu = z.upper()
        e1 = arb(1) / arb(1).exp()
        if zu >= e1:
            return arb(0).union(e1)
        return arb(0).union(zu * (1 + (1 / zu).log()))

    def Tf(y):
        return -xi * y * ((1 / y).log() + (1 - y) / 2)

    def Vb(y, x):                 # sup over X >= x of E, in closed form (E is concave in X; maximizer x / (y (2 - y)))
        cand = []
        if x.upper() >= y.lower():
            cand.append(x * (x * x / (y * (2 - y))).log() - 2 * x + 2 * y)
        if x.lower() < y.upper():
            cand.append(x * (y / (2 - y)).log())
        r = cand[0]
        for v in cand[1:]:
            r = r.union(v)
        return r

    def Ecap(y, x):               # E at X = xi (the cap), lambda = min(x, y)
        z = xi - x
        def base(lam):
            t = xi * xi.log() + x * x.log() + zlogz_neg_upper(z) - 2 * lam * lam.log() - 2 * x + 2 * lam + 2 * lam * y.log()
            return t if mut_rest else t + 2 * z * (1 - y).log()
        cand = []
        if x.upper() >= y.lower():
            cand.append(base(y))
        if x.lower() < y.upper():
            cand.append(base(x))
        r = cand[0]
        for v in cand[1:]:
            r = r.union(v)
        return r

    stack = [(arb(ylo), arb(yhi), arb(0), arb(1))]
    nb = 0
    while stack:
        ya, yb, sa, sb = stack.pop()
        nb += 1
        if nb > maxbox:
            return False, (ya, yb, sa, sb), nb
        y = ya.union(yb)
        s = sa.union(sb)
        x = xi * (y + (1 - y) * s)          # x runs over [xi y, xi]
        Tb = Tf(y)
        ok = False
        if not mut_rest:
            if (Vb(y, x) - Tb).upper() < 0:
                ok = True
        if not ok and x.lower() >= xi * y.upper() * (2 - y.lower()):       # capped on the whole box: the maximum over X is at X = xi
            if (Ecap(y, x) - Tb).upper() < 0:
                ok = True
        if mut_rest and not ok and x.lower() < xi * y.upper() * (2 - y.lower()):
            # without the rest's factor E increases in X: the maximum is at the cap everywhere
            if (Ecap(y, x) - Tb).upper() < 0:
                ok = True
        if ok:
            continue
        if (yb - ya) < arb("1e-12") and (sb - sa) < arb("1e-12"):
            return False, (ya, yb, sa, sb), nb
        if (yb - ya) >= (sb - sa) * arb("0.3"):
            m = (ya + yb) / 2
            stack += [(ya, m, sa, sb), (m, yb, sa, sb)]
        else:
            m = (sa + sb) / 2
            stack += [(ya, yb, sa, m), (ya, yb, m, sb)]
    return True, None, nb


def check_lemmaE():
    ok = True
    t0 = time.time()
    for a, b in (("1e-8", "1e-6"), ("1e-6", "1e-4"), ("1e-4", "1e-2"), ("1e-2", "0.1"), ("0.1", "0.5"), ("0.5", "0.9"), ("0.9", "0.999")):
        r, box, nb = lemmaE_run(a, b)
        ok &= r
        print(f"lemmaE: y in [{a}, {b}]: E - T(y) < 0 on all of {nb} boxes: {r}" + ("" if r else f"; first box that fails: y in {box[0].str(6, radius=False)}..{box[1].str(6, radius=False)}, s in {box[2].str(4, radius=False)}..{box[3].str(4, radius=False)}"), flush=True)
        if not r and MUT == "rest":
            break
    # information, float: without the rest's factor (1 - y)^2 the exponent turns positive (the statement itself fails) from some y
    xi = float(arb("1.81") / STATE["P"].k0.sqrt())
    xlx = lambda z: z * math.log(z) if z > 0 else 0.0
    first = None
    for i in range(1, 100):
        y = i / 100
        e = max(xlx(xi) + xlx(x) - xlx(xi - x) - 2 * xlx(min(x, y)) - 2 * x + 2 * min(x, y) + 2 * min(x, y) * math.log(y)
                for x in (xi * y + (xi - xi * y) * j / 400 for j in range(401)))
        if e > 0 and first is None:
            first = y
    print(f"  without the factor (1 - y)^2 the exponent (X = xi, its maximizer then) is positive from y = {first}: the bound (not the group) exceeds the slot there (sketch step 4)")
    print(f"  ({time.time() - t0:.0f} s)")
    return ok


def check_stirling(trials=200000, seed=5):
    """Lemma 3 on random integers (float): ln of the summand of (L2) <= q E + ln(q/Lambda) + 0.001, and E <= T(y)"""
    import random
    random.seed(seed)
    P = STATE["P"]
    kap = float(P.k0.mid())
    sq = math.sqrt(kap)
    xi = C / sq
    xlx = lambda z: z * math.log(z) if z > 0 else 0.0
    w1, w2 = -1e9, -1e9
    for _ in range(trials):
        nu = random.choice([203, 553, 1437, 5001, 100001])
        m = random.randrange(101, nu - 100)
        y = m / nu
        q = sq * nu
        Lam = int(ceil(C * m))
        Lmax = int(ceil(C * nu)) - 1
        if Lam > Lmax:
            continue
        L = random.randint(Lam, Lmax)
        l = random.randint(Lam, L)
        ex = (2 * Lam * log(y) + lgamma(L + 1) - lgamma(l + 1) - lgamma(L - l + 1) + 2 * (lgamma(l + 1) - lgamma(Lam + 1))
              + (Lam - l) * log(kap * nu ** 2) + (L - l) * 2 * log(1 - y))
        x, X, lam = l / q, L / q, Lam / q
        En = xlx(X) + xlx(x) - xlx(X - x) - 2 * xlx(lam) - 2 * x + 2 * lam + 2 * lam * log(y) + 2 * (X - x) * log(1 - y)
        Tv = -xi * y * (log(1 / y) + (1 - y) / 2)
        w1 = max(w1, ex - (q * En + log(q / Lam) + 0.001))
        w2 = max(w2, En - Tv)
    ok = w1 < 0 and w2 < 0
    print(f"stirling: {trials} random (nu, m, Lambda, l, L): max [ln summand - (q E + ln(q/Lambda) + 0.001)] = {w1:.4g}; max (E - T(y)) = {w2:.4g}: {'ok' if ok else 'FAILS'}")
    return ok


# ----------------------------------------------------------------------------------------------------------------- the scalar inequality (F)
def F_margin(nu, k, mS):
    """ln of [saving - cost] of the proof for a cut set of k tails of total order mS, nu an int, mS an int, in arb (the caller sets the precision)"""
    c = arb("1.81")
    P = STATE["P"]
    q = P.k0.sqrt() * nu
    T = nu - mS
    n = k + T // 101
    nuA, mA, TA = arb(nu), arb(mS), arb(T)
    saving = -EPS0 * k + c * mA * ((nuA / mA).log() + TA / (2 * nuA))
    delta = arb(202) * (nuA - 101) / (nuA * nuA)
    z = 1 - ((1 - delta).log() * c * mA).exp()                                  # Phi(Lambda) >= this, Lambda >= c mS
    cost = ((c * TA + 1).log() + (q / (c * mA)).log() + arb("0.001") + (k - 1) * ((c * nuA + k) / (c * mA)).log()
            + arb(n).log() + arb(n + 1).lgamma() - arb(k + 1).lgamma() - arb(n - k + 1).lgamma() - z.log())
    return saving - cost


def check_closed():
    ok = True
    best = {}
    t0 = time.time()
    # exhaustive at small nu: every (k, mS)
    for nu in (203, 553, 737, 1437):
        setprec(300)
        mn, arg = None, None
        for k in range(1, nu // 101 + 1):
            for mS in range(101 * k, nu):
                T = nu - mS
                if k == 1 and T < 101:
                    continue                              # one tail cut and nothing else: n = 1
                v = F_margin(nu, k, mS).lower()
                if mn is None or v < mn:
                    mn, arg = v, (k, mS)
        good = bool(mn > 0)
        ok &= good
        print(f"closed: nu = {nu}: every (k, mS): min margin {float(mn.mid()):.3f} at (k, mS) = {arg}: {'ok' if good else 'FAILS'}", flush=True)
    # lattices: nu up to 10^6 and then 10^k (the margin is flat in nu)
    nus = [3001, 10001, 30001, 100001, 300001, 1000001] + [10 ** e + 1 for e in (9, 12, 18, 30, 60, 100, 200, 300)]
    for nu in nus:
        setprec(max(300, 4 * int(math.log2(nu)) + 300))
        nmax = nu // 101
        ks = sorted(set([k for k in (1, 2, 3, 4, 5, 6, 8, 10, 20, 50, 100, 300, 1000, 3000, 10000, 30000) if k <= nmax] + [nmax, max(1, nmax - 1), max(1, nmax // 2)]))
        mn, arg = None, None
        for k in ks:
            lo, hi = 101 * k, nu - 1
            if lo > hi:
                continue
            pts = {lo, lo + 1, hi, hi - 1, nu - 101, nu - 102, nu - 103, nu - 202, nu - 203}
            if hi > lo + 2:
                # geometric lattice in mS and in T
                for j in range(160):
                    pts.add(int(lo * (hi / lo) ** (j / 159)) if nu < 10 ** 15 else int(math.exp(math.log(lo) + (math.log(hi) - math.log(lo)) * j / 159)))
                    pts.add(nu - max(1, int((nu - lo) ** (j / 159))))
            for mS in sorted(p for p in pts if lo <= p <= hi):
                T = nu - mS
                if k == 1 and T < 101:
                    continue
                v = F_margin(nu, k, mS).lower()
                if mn is None or v < mn:
                    mn, arg = v, (k, mS)
        good = bool(mn > 0)
        ok &= good
        print(f"closed: nu = {nu if nu < 10 ** 7 else '10^%d + 1' % round(math.log10(nu))}: lattice of {len(ks)} k's: min margin {float(mn.mid()):.3f} at (k, T = nu - mS) = ({arg[0]}, {nu - arg[1]}): {'ok' if good else 'FAILS'}", flush=True)
    # the margin at S = both tails is the gate alone: with the true sum of squares (s2 = y1^2 + y2^2 in place of y_S^2) it is larger
    for nu in (553, 1437, 10 ** 6 + 1, 10 ** 30 + 1):
        setprec(600)
        m1, m2 = 101, nu - 102
        yS = arb(m1 + m2) / nu
        s2 = (arb(m1) / nu) ** 2 + (arb(m2) / nu) ** 2
        gain = arb("1.81") * (m1 + m2) * (yS * yS / s2).log()
        v = F_margin(nu, 2, m1 + m2)
        print(f"closed: nu = {nu if nu < 10 ** 7 else '10^30 + 1'}, S = both tails (101, nu - 102): margin {float(v.mid()):.2f}, with the true sum of squares {float((v + gain).mid()):.1f}")
    print(f"  ({time.time() - t0:.0f} s)")
    return ok


# ----------------------------------------------------------------------------------------------------------------- the group itself
def lse(x):
    mx = x.max()
    return mx + math.log(np.exp(x - mx).sum()) if np.isfinite(mx) else -np.inf


def prof(T, m):
    L0m = int(ceil(C * m))
    return np.where(T["ls"][:T["L"] + 1] < L0m, slot_s(T, m), cut_c(T, m))


def conv_at(fa, fb, Lq):
    return lse(fa[:Lq + 1] + fb[Lq::-1][:Lq + 1])


def conv_full(fa, fb, L):
    return np.array([conv_at(fa, fb, Lq) for Lq in range(L + 1)])


def lnD_S(T, S, rest_sq, L):
    """ln of the proof's bound for the cut set S (orders), rest slots of total square rest_sq: 10^-9.65^k sum_l Phi_k(l) a_S(l); relative to u~^n (K nu^2)^L / L!"""
    nu = T["nu"]
    k = len(S)
    Lam = sum(int(ceil(C * m)) for m in S)
    if L < Lam:
        return -np.inf
    s2 = sum((m / nu) ** 2 for m in S)
    rho = rest_sq / nu ** 2
    if MUT == "rest":
        rho = 1.0
    ll = np.arange(Lam, L + 1)
    lg = T["lg"]
    x = (EPS0 * k + Lam * log(s2) + lg[L] - lg[ll] - lg[L - ll] + 2 * (lg[ll] - lg[Lam]) + (Lam - ll) * (T["lk0"] + 2 * log(nu)))
    for i in range(1, k):
        x = x + np.log(ll + i) - log(Lam + i)
    if L - Lam > 0 or rho > 0:
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(L - ll == 0, 0.0, (L - ll) * (log(rho) if rho > 0 else -np.inf))
        x = x + r
    return lse(x)


def config_bound(T, ms, L, parts=False):
    """ln of the proof's total bound: rho^L + sum over nonempty S of D_S (relative to the group slot); parts=True also returns ln(sum of the D_S) - ln(1 - rho^L), the cut part against the gap"""
    nu = T["nu"]
    n = len(ms)
    tot2 = sum(m * m for m in ms)
    lr = L * log(tot2 / nu ** 2)
    terms = [lr]
    cuts = []
    for mask in range(1, 2 ** n):
        S = [ms[i] for i in range(n) if mask >> i & 1]
        rest = sum(ms[i] ** 2 for i in range(n) if not mask >> i & 1)
        cuts.append(lnD_S(T, S, rest, L))
    terms += cuts
    tot = lse(np.array(terms))
    if not parts:
        return tot
    lcut = lse(np.array(cuts))
    lgap = math.log(-math.expm1(lr)) if lr < 0 else -np.inf
    return tot, lcut - lgap


def direct_cut_config(args):
    """the cut part of the group, subset by subset, against (L2): for each nonempty S the convolution of the cut tails of S with the slots of the rest (no cancellation: every term is
    positive), relative to the group slot, against D_S; returns max over S and the sampled L of ln(true / D_S) (the bound must hold) and of ln(true) - ln(1 - rho^L)"""
    nu, ms = args
    T = STATE["T"][nu]
    n = len(ms)
    L = T["L"]
    ls = T["ls"][:L + 1]
    slot = n * T["lut"] + ls * (T["lk0"] + 2 * log(nu) + T["gam"]) - T["lg"][:L + 1]
    Ls = sample_Ls(T, ms)
    tot2 = sum(m * m for m in ms)
    worst, worst_gap, arg = -1e300, -1e300, None
    for mask in range(1, 2 ** n):
        fs = [cut_c(T, ms[i]) if mask >> i & 1 else slot_s(T, ms[i]) for i in range(n)]
        S = [ms[i] for i in range(n) if mask >> i & 1]
        rest = sum(ms[i] ** 2 for i in range(n) if not mask >> i & 1)
        g = fs[0]
        for f in fs[1:-1]:
            g = conv_full(g, f, L)
        for Lq in Ls:
            if Lq < sum(int(ceil(C * m)) for m in S):
                continue
            tr = conv_at(g, fs[-1], Lq) - slot[Lq]
            if not np.isfinite(tr):
                continue
            d = lnD_S(T, S, rest, Lq)
            if tr - d > worst:
                worst, arg = tr - d, (tuple(S), Lq)
            lr = Lq * log(tot2 / nu ** 2)
            worst_gap = max(worst_gap, tr - math.log(-math.expm1(lr)))
    return (worst, worst_gap, ms, arg)


def sample_Ls(T, ms):
    Lmax = T["L"]
    Ls = set(range(150, Lmax + 1, max(1, Lmax // 50))) | {Lmax, Lmax - 1, Lmax - 2}
    for m in ms:
        L0m = int(ceil(C * m))
        Ls |= {L0m - 1, L0m, L0m + 1, L0m + 2, (L0m + Lmax) // 2}
    return sorted(l for l in Ls if 0 <= l <= Lmax)


def direct_config(args):
    nu, ms = args
    T = STATE["T"][nu]
    n = len(ms)
    fs = [prof(T, m) for m in ms]
    L = T["L"]
    ls = T["ls"][:L + 1]
    slot = n * T["lut"] + ls * (T["lk0"] + 2 * log(nu) + T["gam"]) - T["lg"][:L + 1]
    if n == 2:
        Ls = sample_Ls(T, ms)
        true = {Lq: conv_at(fs[0], fs[1], Lq) for Lq in Ls}
    else:
        g = fs[0]
        for f in fs[1:-1]:
            g = conv_full(g, f, L)
        Ls = sample_Ls(T, ms)
        true = {Lq: conv_at(g, fs[-1], Lq) for Lq in Ls}
    w_true, w_bound, w_gap, w_cut = -1e300, -1e300, -1e300, -1e300
    arg = None
    for Lq in Ls:
        a = true[Lq] - slot[Lq]
        b, cg = config_bound(T, ms, Lq, parts=True)
        if a > w_true:
            w_true, arg = a, Lq
        w_bound = max(w_bound, b)
        w_gap = max(w_gap, a - b)
        w_cut = max(w_cut, cg)
    return (w_true, w_bound, w_gap, ms, arg, w_cut)


def check_direct(table, crude, nus=(553, 737, 1437), procs=4):
    ok = True
    for nu in nus:
        t0 = time.time()
        T = tables(nu)
        STATE.setdefault("T", {})[nu] = T
        odd = [m for m in range(101, nu - 100, 2)]
        pairs = [(a, b) for a in odd for b in odd if a <= b and a + b <= nu - 1]
        grid = [m for m in odd if m in (101, 103, 107, 151, 201, 251, 301, 351, 353, 401, 451, 551, 701, 901, 1101) and m <= nu - 202]
        trip = [(a, b, c) for i, a in enumerate(grid) for j, b in enumerate(grid) if j >= i for c in grid if c >= b and a + b + c <= nu]
        quad = [(a, b, c, d) for a in grid[:6] for b in grid[:8] if b >= a for c in grid[:8] if c >= b for d in grid[:8] if d >= c and a + b + c + d <= nu]
        for name, cfgs in (("n=2 (every composition)", pairs), ("n=3 (coarse grid)", trip), ("n=4 (coarse grid)", quad)):
            if not cfgs:
                continue
            with Pool(procs, initializer=_init, initargs=(table, crude, nu, MUT, EPS0)) as pool:
                res = pool.map(direct_config, [(nu, c) for c in cfgs], chunksize=max(1, len(cfgs) // (procs * 8)))
            wt = max(r[0] for r in res)
            wb = max(r[1] for r in res)
            wg = max(r[2] for r in res)
            wc = max(r[5] for r in res)
            worst = max(res, key=lambda r: r[0])
            good = (wt < 0) and (wb < 0) and (wg <= 1e-9) and (wc < 0)
            ok &= good
            print(f"direct: nu = {nu} {name}: {len(cfgs)} configurations, L sampled in [150, L0(nu) - 1] (below L0(101) = 183 no tail is cut: the group is the all-slot sum); max ln(group / slot) = {wt:.4g} at {worst[3]}, L = {worst[4]}; max ln(bound / slot) = {wb:.4g}; "
                  f"max ln(group / bound) = {wg:.4g}; max ln(cut part of the bound / (1 - rho^L)) = {wc:.4g}: {'ok' if good else 'FAILS'}  [{time.time() - t0:.0f} s]", flush=True)
    return ok


def check_direct_cut(table, crude, procs=4):
    """the cut part against D_S, subset by subset (see direct_cut_config): n = 2 every composition at nu = 553, 737, 1437; n = 3 on the coarse grid at nu = 553 and 737; n = 4 at 553"""
    ok = True
    for nu, ns in ((553, (2, 3, 4)), (737, (2, 3)), (1437, (2,))):
        t0 = time.time()
        T = tables(nu)
        STATE.setdefault("T", {})[nu] = T
        odd = list(range(101, nu - 100, 2))
        grid = [m for m in odd if m in (101, 103, 107, 151, 201, 251, 301, 351, 353, 401, 451, 551) and m <= nu - 202]
        for n in ns:
            if n == 2:
                cfgs = [(a, b) for a in odd for b in odd if a <= b and a + b <= nu - 1]
            elif n == 3:
                cfgs = [(a, b, c) for i, a in enumerate(grid) for j, b in enumerate(grid) if j >= i for c in grid if c >= b and a + b + c <= nu]
            else:
                g4 = grid[:8]
                cfgs = [(a, b, c, d) for a in g4[:5] for b in g4 if b >= a for c in g4 if c >= b for d in g4 if d >= c and a + b + c + d <= nu]
            with Pool(procs, initializer=_init, initargs=(table, crude, nu, MUT, EPS0)) as pool:
                res = pool.map(direct_cut_config, [(nu, c) for c in cfgs], chunksize=max(1, len(cfgs) // (procs * 8)))
            w = max(res, key=lambda r: r[0])
            wg = max(r[1] for r in res)
            good = w[0] <= 1e-9 and wg < 0
            ok &= good
            print(f"direct_cut: nu = {nu}, n = {n}: {len(cfgs)} configurations, every nonempty S, sampled L: max ln(true r_S / D_S) = {w[0]:.4g} at {w[2]}, S, L = {w[3]}; max ln(r_S / (1 - rho^L)) = {wg:.4g}: {'ok' if good else 'FAILS'}  [{time.time() - t0:.0f} s]", flush=True)
            if MUT and not good:
                return ok
    return ok


def _init(table, crude, nu, mut, eps0):
    global MUT, EPS0                          # workers may be spawned or forked (the default is forkserver from Python 3.14): pass the mutation on
    MUT, EPS0 = mut, eps0
    load(table, crude)
    STATE.setdefault("T", {})[nu] = tables(nu)


# ----------------------------------------------------------------------------------------------------------------- driver
def main(argv):
    global MUT, EPS0
    args = []
    procs = 4
    for a in argv:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        elif a.startswith("--procs="):
            procs = int(a.split("=", 1)[1])
        else:
            args.append(a)
    if MUT == "gate":
        EPS0 = math.log(1e9)
    if MUT == "tight":
        EPS0 = -9.70 * LN10                  # a gate the data do not give: G(101) = 9.65026
    if MUT not in ("", "slot", "rest", "gate", "tight"):
        print("unknown mutation", MUT)
        return 2
    if not args:
        print(__doc__)
        return 2
    mode = args[0]
    ok = True
    if mode == "--all":
        load(args[1], args[2])
        for name, f in (("facts", check_facts), ("gate", check_gate), ("slots", check_slots), ("stirling", check_stirling), ("lemmaE", check_lemmaE), ("closed", check_closed),
                        ("direct", lambda: check_direct(args[1], args[2], procs=procs)),
                        ("direct_cut", lambda: check_direct_cut(args[1], args[2], procs=procs))):
            r = f()
            ok &= bool(r)
            print(f"== {name}: {'ok' if r else 'FAILS'}", flush=True)
            if MUT and not r:                     # a mutated run has shown what it should: stop at the first check that fails
                break
    elif mode in ("--gate", "--facts", "--slots", "--lemmaE", "--closed"):
        load(args[1], args[2])
        ok = {"--gate": check_gate, "--facts": check_facts, "--slots": check_slots, "--lemmaE": check_lemmaE, "--closed": check_closed}[mode]()
    elif mode == "--direct_cut":
        load(args[1], args[2])
        ok = check_direct_cut(args[1], args[2], procs=procs)
    elif mode == "--direct":
        load(args[2], args[3])
        ok = check_direct(args[2], args[3], nus=(int(args[1]),), procs=procs)
    else:
        print(__doc__)
        return 2
    print(f"exit {0 if ok else 1}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
