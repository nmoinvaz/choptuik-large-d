#!/usr/bin/env python3
"""P6 route 3: the end terms of the tuned increments with their signs kept (notes/P6_route3.md section 10.14, #361).

QUESTION.  10.13 showed that no induction in absolute values bounds the tuned constants f_nu: the end terms of order nu cancel,
and absolute values throw that away.  This script finds the structure of the cancellation on the exact tables and tests the
bounds that keep it.  Notation of 10.12.1: nu odd, the first tuned order, rho_j = T^1_j / T^nu_j, u_m(l) = x_{m,l} / T^1_l,
q_m = q_1 G_{m-1}, G = exp(P), E = exp(-P) = 1 / G, P_k = 2 g_1^(k) / (i k w).

THE IDENTITIES (hand proofs in 10.14.1; this script checks each to 1e-30, with a control that must fail)
  I1  tails.   theta_m(l) := u_m(l) + sum_{k>=2} E_k u_{m-k}(l) = R^{(m)}_l / (K_m rho^{(m)}_l)  (m >= 3),  theta_1 := q_1.
              In series in eps: E(eps) U(eps, l) = Theta(eps, l), so U = G Theta, i.e. u_m(l) = sum_{m'<=m} G_{m-m'} theta_{m'}(l).
              (L6's proof says the same in the other direction.)  G_0 = 1.
  I2  dem.     sum_k E_k u_{nu-k}(l) = theta_nu(l) - u_nu(l) = -q_nu - sum_{m'<=nu-2, m'>=3} G_{nu-m'} theta_{m'}(l) (exact),  so
              dem_j = -q_nu (rho_{j+1} - rho_j) - sum_{m'>=3} G_{nu-m'} [rho_{j+1} theta_{m'}(j+1) - rho_j theta_{m'}(j)]
              (a discrete derivative: summation by parts removes sum_k E_k x_{m,0}/T_0 from the formula of x_{nu,0} exactly).
  I3  near.    near_j = -(rho_j / a^nu_j) sum_k g_1^(k) [Phi_j(m) u_m(j-1) - c_j sigma_m(j-1) / a^1_{j-1} + u_m(j)], and, since
              k g_1^(k) = (i w / 2) k^2 P_k,  S0(l) := sum_k g_1^(k) u_{nu-k}(l) = (i w / 2) sum_{m'<=nu-2} (nu-m') G_{nu-m'} theta_{m'}(l),
              S1(l) := sum_k k g_1^(k) u_{nu-k}(l) = (i w / 2) sum_{m'<=nu-2} H_{nu-m'} theta_{m'}(l),  H = (D^2 P) G = D^2 G - (DG)^2 E, D = eps d/d eps.
              sigma_m(l) = Ss_{m,l} / T^1_l is the only input not a tail (the i >= 2 part of the lapse sum).
  I4  cancel.  In near + dem, the theta_{m'} part with the weight k'G_{k'} (k' = nu - m') cancels at order 1/j:  M2 + M3 carries
              (nu - 1) - (m' - 1) = k', not nu - 1, and N carries -k', so the 1/j coefficient of theta is 0 for every m' (this is
              10.9's identity A_j = 0, one order down).  What is left is  -G_{k'} (T^{m'}_{j+1} / T^nu_{j+1}) DR^{(m')}_j  plus terms
              of relative size 1/j.

THE PLAIN RECURSION (10.14.2).  x_{nu,l+1} = a^nu_l x_{nu,l} - b_l with b_j = c_j Ss_j + Sd_{j+1} (the near end and the rest): no de-mixing term.  The
tuned table is the minimal solution, so x_{nu,l} = (x_{nu,l+1} + b_l) / a^nu_l backwards from l = L0, and x_{nu,0} = -sum_{j<j1}(near_j + rest_j) +
rho_{j1} u_nu(j1) for every j1.  Replacing every table by a nonnegative majorant gives the recursion of class Maj, which has no cancellation to lose.

MODES (F, F17: dumps of route3_open.py --dump, K = 13 / J = 800 and K = 17 / J = 300)
    --structure F      I1 to I3 and the telescoping sum on the dump: max relative defect, nu = 5..13 (--mutate=flip_dem fails)
    --sums F           x_nu0 = R_J - B_J - sum near - sum rest; the size of each sum against abs(x_nu0)  (--mutate=flip_sum fails)
    --lemmaS F         Lemma S: N2 + N3 + M2 + M3 = sum [alpha rho theta + beta DR_j + gamma DR_{j-1}] exactly, and how much of it is Y = sum beta DR_j
                       (--mutate=drop_gamma, flip_beta, drop_H fail)
    --gbar F17         the first inequality that fails for the route that keeps the tails' signs: Gbar(1/r_max) > 2   (--mutate=gbar_small fails)
    --majorant F17 N   the plain majorant: one step from the exact tables, then self-contained from m0 = K to nu = N; the reader (--mutate=maj_dropk2 fails)
    --self F17 N       the same from x_1 alone; --self_arb N the same in arb balls (200 bits), with per-step upper bounds (--mutate=arb_gate fails)
    --h1 F17           hypothesis H1 (the late level) against the tables, and its slack   (--mutate=h1_small fails)
    --planted          the series reader on planted series: pole at 116.79, branch point at 60, both, a second pole at 90   (--mutate=nobranch fails)
    --planted_scale F17  the majorant is exactly homogeneous in the seed amplitude: X_nu -> A^nu X_nu   (--mutate=scale_off fails)
Exit 0 when the mode passes, 1 when a gate fails.  Floats are float64 (numpy) except where a mode says arb.
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp                                                    # noqa: E402
from flint import acb, arb, ctx                                        # noqa: E402

import la                                                               # noqa: E402
import route3_late as RL                                               # noqa: E402
import route3_open as RO                                               # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
BAR = 1e-30


def fl(z):
    return RL.fl(z)


class Sg:
    """the signed objects of one dump: G, H, tails theta_m(l), and the exact sums of 10.14"""

    def __init__(self, path):
        self.tab = RO.Tab(path)
        self.K, self.J = self.tab.K, self.tab.J
        self.I = acb(0, 1)
        self.w = self.tab.wacb
        self.O = {nu: RO.Order(self.tab, nu) for nu in range(3, self.K + 1, 2)}
        O = self.O[self.K]
        self.ks = list(range(2, self.K, 2))
        self.P = O.P
        self.E = O.E
        # G = exp(P):  k G_k = sum_m m P_m G_{k-m}
        G = {0: acb(1)}
        for k in self.ks:
            G[k] = sum((m * self.P[m] * G[k - m] for m in range(2, k + 1, 2)), acb(0)) / k
        self.G = G
        # H = (D^2 P) G
        self.H = {n: sum((k * k * self.P[k] * G[n - k] for k in range(2, n + 1, 2)), acb(0)) for n in self.ks}
        self.q = O.q
        self.u_ = {}

    def u(self, m, l):
        key = (m, l)
        if key not in self.u_:
            self.u_[key] = self.tab.x[m][l] / self.tab.T1[l]
        return self.u_[key]

    def theta(self, m, l):
        """theta_m(l) = u_m(l) + sum_{k>=2} E_k u_{m-k}(l);  theta_1 = q_1 = u_1"""
        if m == 1:
            return self.u(1, l)
        v = self.u(m, l)
        for k in range(2, m, 2):
            v = v + self.E[k] * self.u(m - k, l)
        return v

    def sigma(self, m, l):
        return self.O[self.K].theta(m, l) if m >= 3 else acb(0)

    def rho(self, nu, j):
        return self.O[nu].rho(j)


def rel(a, b):
    return RL.fl(a - b) / max(RL.fl(b), 1e-300)


def structure(path):
    S = Sg(path)
    tab, I, w = S.tab, S.I, S.w
    print(f"identities of 10.14.1 on {path}: K = {S.K}, J = {S.J}")
    print("| nu | I1 (theta = R/(K rho)) | I2 dem in tails | I3 S0 | I3 S1 | I3 near in tails | telescoping sum dem | verdict |")
    print("|---|---|---|---|---|---|---|---|")
    ok = True
    for nu in range(5, S.K + 1, 2):
        O = S.O[nu]
        w1 = w2 = w3 = w4 = w5 = w6 = 0.0
        sgn = -1 if MUT == "flip_dem" else 1
        for j in range(2, min(200, S.J - 3)):
            # I1: theta_nu(l) = R_l / (K rho_l), R_l / K = (x_nu + sum E x_m)_l / T^nu_l
            th = S.theta(nu, j)
            Rl = (tab.x[nu][j] + sum((O.E[k] * tab.x[nu - k][j] for k in O.ks), acb(0))) / O.Tn[j]
            w1 = max(w1, rel(th, Rl / O.rho(j)))
            # I2
            qn = S.q[nu]
            dem_t = -qn * (O.rho(j + 1) - O.rho(j))
            for mp_ in range(3, nu - 1, 2):
                kp = nu - mp_
                dem_t = dem_t - S.G[kp] * (O.rho(j + 1) * S.theta(mp_, j + 1) - O.rho(j) * S.theta(mp_, j))
            w2 = max(w2, rel(sgn * dem_t, O.dem(j)))
            # I3: S0, S1 at l = j
            for l in (j, j - 1):
                s0 = sum((O.g1[k] * S.u(nu - k, l) for k in O.ks), acb(0))
                s1 = sum((k * O.g1[k] * S.u(nu - k, l) for k in O.ks), acb(0))
                t0 = I * w / 2 * sum(((nu - mm) * S.G[nu - mm] * S.theta(mm, l) for mm in range(1, nu - 1, 2)), acb(0))
                t1 = I * w / 2 * sum((S.H[nu - mm] * S.theta(mm, l) for mm in range(1, nu - 1, 2)), acb(0))
                w3 = max(w3, rel(t0, s0))
                w4 = max(w4, rel(t1, s1))
            # near from the u form, then from the tail form
            anu, a1m = O.a(nu, j), O.a(1, j - 1)
            cj = O.c(j)
            Phi_nu = cj * (2 * j - 1 + I * nu * w) / a1m
            s0m, s0j = [sum((O.g1[k] * S.u(nu - k, l) for k in O.ks), acb(0)) for l in (j - 1, j)]
            s1m = sum((k * O.g1[k] * S.u(nu - k, j - 1) for k in O.ks), acb(0))
            sig = sum((O.g1[k] * O.theta(nu - k, j - 1) for k in O.ks), acb(0))
            near_u = -(O.rho(j) / anu) * (Phi_nu * s0m - I * w * cj / a1m * s1m - cj * sig / a1m + s0j)
            w5 = max(w5, rel(near_u, O.near(j)))
        # telescoping: sum_{j<J'} dem_j = sum_k E_k x_{m,J'}/T_J' - sum_k E_k x_{m,0}/T_0
        J1 = min(150, S.J - 5)
        lhs = sum((O.dem(j) for j in range(J1)), acb(0))
        rhs = sum((O.E[k] * tab.x[nu - k][J1] / O.Tn[J1] - O.E[k] * tab.x[nu - k][0] / O.Tn[0] for k in O.ks), acb(0))
        w6 = rel(lhs, rhs)
        good = max(w1, w2, w3, w4, w5, w6) <= BAR
        ok &= good
        print(f"| {nu} | {w1:.1e} | {w2:.1e} | {w3:.1e} | {w4:.1e} | {w5:.1e} | {w6:.1e} | {'ok' if good else 'FAILS'} |")
    print("each entry: max over 2 <= j < 200 of |lhs - rhs| / |rhs|; bar %.0e" % BAR)
    return ok


def kernels(S, nu, j, mp_):
    """(alpha, beta, gamma) of Lemma S for the tail of order m' at step j >= 3:
       N2 + N3 + M2 + M3 = sum_{m'} [ alpha rho_j theta_{m'}(j) + beta DR^{(m')}_j + gamma DR^{(m')}_{j-1} ]   (DR = increment / K_{m'})
       k' = nu - m', G, H the series of exp(P) and (D^2 P) exp(P); lam_{m'}(l) = T^{m'}_l / T^nu_l; rho^{m'}_l = T^1_l / T^{m'}_l"""
    O, Om = S.O[nu], S.O[mp_]
    I, w = S.I, S.w
    kp = nu - mp_
    G, H = S.G[kp], S.H[kp]
    anu, am, a1m = O.a(nu, j), O.a(mp_, j - 1), O.a(1, j - 1)
    cj = O.c(j)
    Phi = cj * (2 * j - 1 + I * nu * w) / a1m
    inner = I * w / 2 * (Phi * kp * G - I * w * cj * H / a1m)                    # coefficient of theta(j-1) in S-sum, times anu
    alpha = -G * (O.a(mp_, j) - anu) / anu - (inner * a1m / am + I * w / 2 * kp * G) / anu
    lam1 = Om.Tn[j + 1] / O.Tn[j + 1]
    beta = -G * lam1
    gamma = O.rho(j) / (anu * Om.rho(j - 1)) * inner
    if MUT == "drop_gamma":
        gamma = acb(0)
    if MUT == "flip_beta":
        beta = -beta
    if MUT == "drop_H":
        alpha = alpha + (I * w * cj * H / a1m * a1m / am) / anu
    return alpha, beta, gamma


def lemma_S(path, nus=(5, 7, 9, 11, 13)):
    """the exact decomposition of Lemma S against the tables' N2 + N3 + M2 + M3; and how much of it the leading term Y = sum beta DR_j is"""
    S = Sg(path)
    tab = S.tab
    print(f"Lemma S on {path}: N2 + N3 + M2 + M3 = sum_m' [alpha rho theta(j) + beta DR_j + gamma DR_(j-1)], 3 <= j < J - 4")
    print("| nu | max rel defect of the identity | j^2 abs(alpha) max over j >= j0 and m' | abs(Y) / abs(N2..M3) at j0, 200, J-5 | abs(N2..M3 - Y)/abs(N2..M3) at j0, 200, J-5 | verdict |")
    print("|---|---|---|---|---|---|")
    ok = True
    for nu in nus:
        if nu > S.K:
            continue
        O = S.O[nu]
        j0 = max(2 * nu, 10)
        worst, a2 = 0.0, 0.0
        for j in range(3, min(200, S.J - 4)):
            ls = O.listsum(j)
            tot = ls["N2"] + ls["N3"] + ls["M2"] + ls["M3"]
            v = acb(0)
            Y = acb(0)
            for mp_ in range(3, nu - 1, 2):
                al, be, ga = kernels(S, nu, j, mp_)
                v = v + al * O.rho(j) * S.theta(mp_, j) + be * tab.dR[mp_][j - 2] + ga * tab.dR[mp_][j - 3]
                Y = Y + be * tab.dR[mp_][j - 2]
                if j >= j0:
                    a2 = max(a2, j * j * fl(al))
            worst = max(worst, rel(v, tot))
        pts = [j0, 200, S.J - 5]
        rr, rd = [], []
        for j in pts:
            if j >= S.J - 4 or j < j0:
                continue
            ls = O.listsum(j)
            tot = ls["N2"] + ls["N3"] + ls["M2"] + ls["M3"]
            Y = sum((kernels(S, nu, j, mp_)[1] * tab.dR[mp_][j - 2] for mp_ in range(3, nu - 1, 2)), acb(0))
            rr.append(f"{fl(Y) / fl(tot):.3f}")
            rd.append(f"{fl(tot - Y) / fl(tot):.2e}")
        good = worst <= BAR
        ok &= good
        print(f"| {nu} | {worst:.1e} | {a2:.3g} | {', '.join(rr)} | {', '.join(rd)} | {'ok' if good else 'FAILS'} |")
    return ok


def sums(path, nus=(3, 5, 7, 9, 11, 13)):
    """item 1 and 2: which sums cancel, against what, how much.  x_{nu,0} = R_J - B_J - sum near - sum rest  (J = table end),
       B_J = sum_k E_k x_{m,J} / T_J, from  x_{nu,0} = R_0 - sum E x_{m,0}  and  R_J = R_0 + sum_{j<J} DR_j  (DR = near + dem + rest),
       sum_{j<J} dem_j = B_J - sum E x_{m,0}  (telescoping)"""
    S = Sg(path)
    tab = S.tab
    J = S.J - 1
    sgn = -1 if MUT == "flip_sum" else 1
    print(f"sums on {path}, J' = {J}; every column over |x_nu,0| unless it says otherwise")
    print("| nu | abs(x_nu,0) | abs(sum E x_m,0) | abs(sum_j dem) | abs(sum_j near) | abs(sum_j rest) | abs(B_J) | abs(R_J) | identity defect | sum abs(near) | sum abs(rest) | sum abs(dem) | abs(sum near + B_J) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    ok = True
    for nu in nus:
        if nu > S.K:
            continue
        O = S.O[nu]
        x0 = tab.x[nu][0]
        sEx = sum((O.E[k] * tab.x[nu - k][0] for k in O.ks), acb(0)) / O.Tn[0]
        rest = O.rest_all()
        sn = sr = sd = acb(0)
        an = ar = ad = 0.0
        for j in range(J):
            n_, d_, r_ = O.near(j), O.dem(j), rest[j]
            sn, sd, sr = sn + n_, sd + d_, sr + r_
            an, ad, ar = an + fl(n_), ad + fl(d_), ar + fl(r_)
        BJ = sum((O.E[k] * tab.x[nu - k][J] / O.Tn[J] for k in O.ks), acb(0))
        RJ = (tab.x[nu][J] + sum((O.E[k] * tab.x[nu - k][J] for k in O.ks), acb(0))) / O.Tn[J]
        ident = x0 - (RJ - sgn * BJ - sn - sr)                       # x_nu0 = R_J - B_J - sum near - sum rest, with T_0 = 1
        defect = fl(ident) / fl(x0)
        good = defect <= 1e-30
        ok &= good
        a = fl(x0)
        print(f"| {nu} | {a:.3e} | {fl(sEx) / a:.3g} | {fl(sd) / a:.3g} | {fl(sn) / a:.3g} | {fl(sr) / a:.3g} | {fl(BJ) / a:.3g} | {fl(RJ) / a:.2g} | "
              f"{defect:.1e}{'' if good else ' FAILS'} | {an / a:.3g} | {ar / a:.3g} | {ad / a:.3g} | {fl(sn + BJ) / a:.3g} |")
    print("T_0 = 1.  The identity is exact; its defect is the rounding of the 75-digit tables.")
    return ok


# ---------------------------------------------------------------------------------------------- the plain majorant

import numpy as np                                                     # noqa: E402


class Maj:
    """The absolute-value majorant of the plain recursion (10.14.2).  Order nu's table solves x_{l+1} = a^nu_l x_l - b_l with b_j = c_j Ss_j +
    Sd_{j+1} from the lower orders (no de-mixing term), and the tuned solution is the minimal one, so  x_l = (x_{l+1} + b_l) / a_l
    backwards from l = J1.  Everything below is the same recursion with every table replaced by a nonnegative majorant:
        X_nu(l) = (X_nu(l+1) + beta_nu(l)) / |a^nu_l|,   X_nu(J1) = Xb t_{J1}   (the boundary, hypothesis H1 of the peak)
        beta_nu(j) = sum_k [ |c_j| sum_{i=1}^{j} gh^(k)_i Sh_{nu-k}(j-i) + sum_{i=1}^{j+1} gh^(k)_i X_{nu-k}(j+1-i) ]
        Sh_m(l) = |2l + 1 + i m w| X_m(l) + sum_k sum_{i=1}^{l} gh^(k)_i Sh_{m-k}(l-i)
        eh^(k)_{n+1} = (1/4) sum_{k1 odd} (X_{k1} * X_{k-k1})_n,   gh^(k)_i = (eh^(k)_i + sum_{k1 even} (gh^(k1) * eh^(k-k1))_i) / (2 i)
    Orders m <= m0 can be taken from the exact tables (abs of the dump), or built the same way from m = 1 (X_1 = t_l exactly)."""

    def __init__(self, w, L0=60, scale=1.0):
        self.w, self.L0 = float(w), L0
        self.N = L0 + 3
        l = np.arange(self.N + 1, dtype=np.float64)
        w2 = (self.w / 2) ** 2
        a1 = np.sqrt((l + .5) ** 2 + w2) * np.sqrt((l + 1) ** 2 + w2) / (l + 1)
        self.t = np.exp(np.concatenate([[0.0], np.cumsum(np.log(a1[:-1]))]))[: self.N + 1]
        self.X, self.Sh, self.gh, self.eh = {}, {}, {}, {}
        self.bnd = {}
        self.scale = scale

    def amod(self, nu, l):
        w2 = (nu * self.w / 2) ** 2
        return np.sqrt((l + .5) ** 2 + w2) * np.sqrt((l + 1) ** 2 + w2) / (l + 1)

    def cmod(self, nu, j):
        return np.sqrt((2 * j + 2) ** 2 + (nu * self.w) ** 2) / (4 * (j + 1))

    def start(self):
        N = self.N
        self.X[1] = self.t[:N].copy()
        self.Sh[1] = np.array([np.hypot(2 * l + 1, self.w) for l in range(N)]) * self.X[1]

    def set_exact(self, m, absx, abss):
        self.X[m] = np.array(absx[: self.N], dtype=np.float64)
        self.Sh[m] = np.array(abss[: self.N], dtype=np.float64) if abss is not None else None

    def build_lapse(self, k):
        """eh^(k), gh^(k) from the majorants of the odd orders below k"""
        N = self.N
        e = np.zeros(N)
        for k1 in range(1, k, 2):
            c = np.convolve(self.X[k1], self.X[k - k1])[: N - 1]
            e[1:] += c / 4
        self.eh[k] = e
        nest = np.zeros(N)
        for k1 in range(2, k - 1, 2):
            nest += np.convolve(self.gh[k1], self.eh[k - k1])[:N]
        g = np.zeros(N)
        g[1:] = (e[1:] + nest[1:]) / (2 * np.arange(1, N))
        self.gh[k] = g

    def build_S(self, m):
        N = self.N
        ls = np.arange(N)
        Sh = np.hypot(2 * ls + 1, m * self.w) * self.X[m]
        for k in range(2, m, 2):
            Sh = Sh + np.convolve(self.gh[k], self.Sh[m - k])[:N]
        self.Sh[m] = Sh

    def step(self, nu, Xb, beta=None):
        """X_nu(l), l < L0 + 2, for the boundary level Xb (a multiple of t); returns X, and beta (which does not depend on Xb)"""
        L0, N = self.L0, self.N
        J1 = L0
        if beta is None:
            beta = self.beta(nu)
        Xn = np.zeros(N)
        Xn[J1] = Xb * self.t[J1]
        for l in range(J1 - 1, -1, -1):
            Xn[l] = (Xn[l + 1] + beta[l]) / self.amod(nu, l)
        Xn[J1 + 1:] = Xb * self.t[J1 + 1:N]
        return Xn, beta

    def beta(self, nu):
        J1 = self.L0
        beta = np.zeros(J1 + 1)
        for k in range(2, nu, 2):
            if MUT == "maj_dropk2" and k == 2:
                continue
            m = nu - k
            g, S, X = self.gh[k], self.Sh[m], self.X[m]
            for j in range(J1):
                c = self.cmod(nu, j)
                i1 = np.arange(1, j + 1)
                v = c * float(np.dot(g[i1], S[j - i1])) if j >= 1 else 0.0
                i2 = np.arange(1, j + 2)
                v += float(np.dot(g[i2], X[j + 1 - i2]))
                beta[j] += v
        return beta

    def chan_shares(self, nu):
        """share of X_nu(0) from each channel k (sum_j beta_k(j) W(0, j) / X_nu(0)), from the built lower orders"""
        J1 = self.L0
        W = np.zeros(J1)
        acc = 1.0
        for j in range(J1):
            acc /= self.amod(nu, j)
            W[j] = acc
        out = {}
        for k in range(2, nu, 2):
            m = nu - k
            g, S, X = self.gh[k], self.Sh[m], self.X[m]
            tot = 0.0
            for j in range(J1):
                c = self.cmod(nu, j)
                i1 = np.arange(1, j + 1)
                v = c * float(np.dot(g[i1], S[j - i1])) if j >= 1 else 0.0
                i2 = np.arange(1, j + 2)
                v += float(np.dot(g[i2], X[j + 1 - i2]))
                tot += v * W[j]
            out[k] = tot
        return out

    def add_order(self, nu):
        """X_nu with the boundary level Xb found by iteration (Xb = max_l X_nu(l) / t_l, a fixed point); builds Sh_nu and the lapse of k = nu - 1"""
        ks = list(range(2, nu, 2))
        if nu - 1 >= 2 and (nu - 1) not in self.gh:
            self.build_lapse(nu - 1)
        for k in ks:
            if k not in self.gh:
                self.build_lapse(k)
        beta = self.beta(nu)

        def pk(xb):
            return float(np.max(self.step(nu, xb, beta)[0][: self.L0] / self.t[: self.L0]))
        hi = pk(0.0) or 1e-300
        while pk(hi) > hi:
            hi *= 2
        lo = 0.0
        for _ in range(80):
            mid = (lo + hi) / 2
            if pk(mid) <= mid:
                hi = mid
            else:
                lo = mid
        Xb = hi * (1 + 1e-9)
        Xn, beta = self.step(nu, Xb, beta)
        self.X[nu] = Xn
        self.bnd[nu] = Xb * self.t[self.L0] / float(np.prod([self.amod(nu, l) for l in range(self.L0)])) if nu >= 3 else 0.0
        self.build_S(nu)
        return Xn


def majorant(path, nmax=99, L0=60, m0=None):
    """item 4: the all-abs plain majorant against the tables (nu = 3..K, one step from the exact lower tables, then self-contained from m0)"""
    tab = RO.Tab(path)
    K = tab.K
    m0 = m0 or K
    w = float(tab.w)
    M = Maj(w, L0)
    M.start()
    I = acb(0, 1)
    print(f"all-abs plain majorant on {path} (K = {K}, J = {tab.J}), L0 = {L0}; exact tables for m <= m0 = {m0}")
    # exact abs tables for m <= m0, and their lapse
    absx = {m: [fl(z) for z in tab.x[m][: M.N]] for m in range(1, K + 1, 2)}
    abss = {m: [fl(z) for z in tab.s[m][: M.N]] for m in range(1, K - 1, 2)}
    absg = {k: [fl(z) for z in tab.g[k][: M.N]] for k in range(2, K, 2)}
    rows = []
    print("| nu | abs(x_nu,0) table | one step, exact abs lower tables and exact abs lapse | one step, lapse rebuilt from the abs tables | ratio (rebuilt) | X_nu(1) / abs(x_nu,1) | X_nu(2) / abs(x_nu,2) | X_nu(5) / abs(x_nu,5) | boundary term (absolute) |")
    print("|---|---|---|---|---|---|---|---|---|")
    ok = True
    mut = MUT == "maj_small"
    for nu in range(3, K + 1, 2):
        # (a) exact abs of everything below
        Me = Maj(w, L0)
        for m in range(1, nu - 1, 2):
            Me.set_exact(m, absx[m], abss.get(m))
        for k in range(2, nu, 2):
            Me.gh[k] = np.array(absg[k], dtype=np.float64)
        Xb = float(max(absx[nu - 2][l] / Me.t[l] for l in range(L0 + 1)))
        Xn_a, _ = Me.step(nu, Xb)
        # (b) lapse rebuilt from the majorants
        Mb = Maj(w, L0)
        for m in range(1, nu - 1, 2):
            Mb.set_exact(m, absx[m], abss.get(m))
        for k in range(2, nu, 2):
            Mb.build_lapse(k)
        for m in range(3, nu - 1, 2):
            Mb.build_S(m)
        Xn_b = Mb.add_order(nu)
        if mut:
            Xn_b = Xn_b / 1e3
        # the lapse and s majorants against the dump's tables (exact abs), for every k < nu and i, l < 60
        gk = 0.5 if MUT == "lapse_small" else 1.0
        for k in range(2, nu, 2):
            ok &= all(gk * Mb.gh[k][i] >= absg[k][i] * (1 - 1e-9) for i in range(0, 60))
        for m in range(3, nu - 1, 2):
            ok &= all(Mb.Sh[m][l] >= abss[m][l] * (1 - 1e-9) for l in range(0, 60))
        x0 = absx[nu][0]
        rr = [Xn_b[l] / absx[nu][l] for l in (1, 2, 5)]
        good = Xn_a[0] >= x0 * (1 - 1e-12) and Xn_b[0] >= x0 * (1 - 1e-12) and all(Xn_b[l] >= absx[nu][l] * (1 - 1e-9) for l in range(0, 20))
        ok &= good
        print(f"| {nu} | {x0:.4e} | {Xn_a[0]:.4e} ({Xn_a[0] / x0:.4f}) | {Xn_b[0]:.4e} | {Xn_b[0] / x0:.4f}{'' if good else ' BELOW'} | {rr[0]:.3f} | {rr[1]:.3f} | {rr[2]:.3f} | {Mb.bnd[nu]:.1e} |")
    # self-contained from m0
    for m in range(1, m0 + 1, 2):
        M.set_exact(m, absx[m], abss.get(m))
    for k in range(2, m0, 2):
        M.build_lapse(k)
    for m in range(3, m0 - 1, 2):
        M.build_S(m)
    if m0 == K:
        M.Sh[m0] = None
        M.build_S(m0)
    prev = M.X[m0][0]
    print(f"\nself-contained from m0 = {m0}: X_nu(0), per-step factor, per-unit rate (the plain majorant; exact abs tables below m0)")
    print("| nu | X_nu(0) | per step | per unit | boundary share | peak X_nu/t |")
    print("|---|---|---|---|---|---|")
    hist = {m0: prev}
    for nu in range(m0 + 2, nmax + 1, 2):
        Xn = M.add_order(nu)
        hist[nu] = Xn[0]
        step = Xn[0] / hist[nu - 2]
        if nu in (m0 + 2, m0 + 4, m0 + 6, 25, 31, 41, 51, 71, 99) or nu == nmax:
            print(f"| {nu} | {Xn[0]:.4e} | {step:.5f} | {math.sqrt(step):.5f} | {M.bnd[nu]:.1e} | {np.max(Xn[:L0 + 1] / M.t[:L0 + 1]):.3e} |")
    return ok, hist


G_BAR = 0.02                                                           # |g - 1| below this reads as a simple pole


def read_series(c, lo, hi):
    """Domb-Sykes reading of c_n over n = lo..hi (c_n ~ x*^-n n^(g-1)): ratio c_n / c_{n-1} = (1 + (g-1)/n) / x*, a line in 1/n.
    Returns (x*, g, worst residual of the line in relative terms).  The mutation `nobranch` ignores the 1/n term (reads the last ratio)."""
    ns = np.arange(lo, hi + 1)
    r = np.array([c[n] / c[n - 1] for n in ns])
    if MUT == "nobranch":
        return 1.0 / r[-1], 1.0, 0.0
    A = np.vstack([np.ones(len(ns)), 1.0 / ns]).T
    sol = la.lstsq(A, r, cov=False, rtol=1e-6).x
    res = max(abs(sol[0] + sol[1] / n - rn) / rn for n, rn in zip(ns, r))
    return 1.0 / sol[0], 1.0 + sol[1] / sol[0], res


def planted(verbose=True):
    """the reader on planted series with known answers (x = eps^2; c_n the coefficient of x^n): a pole at 116.79; a branch point at 60
    (c_n ~ 60^-n n^-1/2, g = 1/2); a branch point at 60 beside the pole at 116.79; a second pole at 90 beside the pole at 116.79"""
    n = np.arange(0, 80)
    x0 = 116.79
    cases = {
        "pole at 116.79": (x0 ** -n.astype(float), 116.79, 1.0, "pole"),
        "branch point at 60 (g = 1/2)": (np.array([60.0 ** -k * (k + 1) ** -0.5 for k in n]), 60.0, 0.5, "branch"),
        "branch point at 60 + pole at 116.79": (np.array([60.0 ** -k * (k + 1) ** -0.5 + 0.5 * x0 ** -k for k in n]), 60.0, 0.5, "branch"),
        "second pole at 90 + pole at 116.79": (np.array([90.0 ** -k + 3.0 * x0 ** -k for k in n]), 90.0, 1.0, "pole"),
    }
    ok = True
    print("planted series (windows n = 50..79; bar |g - 1| < %.2f for a pole, x* within 1%%)" % G_BAR)
    for name, (c, xs, g, cls) in cases.items():
        xr, gr, res = read_series(c, 50, 79)
        got = "pole" if abs(gr - 1) < G_BAR else "branch"
        good = got == cls and abs(xr / xs - 1) < 0.01
        ok &= good
        print(f"  {name}: read x* = {xr:.3f}, g = {gr:.3f} ({got}); expected x* = {xs}, {cls} {'ok' if good else 'FAILS'}")
    return ok


def gbar(path):
    """the first inequality that fails for the route that keeps the signs of the tails (Lemma S): its majorant is b = (Gbar - 1) b + s with
    Gbar = exp(Pbar), Pbar_k = (1/(k w)) sum |F_k1| |F_k2|; its radius is the root eps* of Gbar(eps) = 2, and the rate 1/eps* must be at most
    r_max = 0.19317 per unit of nu.  One term of Pbar already decides: Pbar_2 = 1/(8 w), so Gbar(1/r_max) >= exp(1 / (8 w r_max^2))."""
    tab = RO.Tab(path)
    ctx.prec = 200
    w = tab.wacb.real
    rmax = arb("0.19317")
    P2 = 1 / (8 * w)
    e2 = P2 / (rmax * rmax)
    g_low = la.exp(e2)
    root_low = (8 * w * la.log(arb(2))).sqrt()
    print(f"omega = {w.str(15, radius=False)}; Pbar_2 = 1/(8 w) = {P2.str(8, radius=False)}")
    print(f"Pbar_2 / r_max^2 = {e2.str(8, radius=False)} against ln 2 = {la.log(arb(2)).str(8, radius=False)};  Gbar(1/r_max) >= {g_low.str(8, radius=False)} > 2 (arb: {'yes' if g_low > 2 else 'NO'})")
    print(f"eps* <= sqrt(8 w ln 2) = {root_low.str(8, radius=False)}, so the rate of the majorant is >= {(1 / root_low).str(8, radius=False)} per unit against r_max = 0.19317")
    # the full Pbar from the tables (nu <= K) and theta_inf beyond (an extrapolation, named)
    K = tab.K
    f = {1: mp.mpf(1)}
    for m in range(3, K + 1, 2):
        f[m] = mp.mpf(abs(complex(float(tab.x[m][0].real.mid().str(25, radius=False)), float(tab.x[m][0].imag.mid().str(25, radius=False)))))
    th = f[K] / f[K - 2]
    for m in range(K + 2, 80, 2):
        f[m] = f[m - 2] * th
    mp.mp.dps = 30
    wf = mp.mpf(tab.w)
    F = {m: f[m] / 2 for m in f}

    def Pb(e):
        out = mp.mpf(0)
        for k in range(2, 78, 2):
            out += sum(F[a] * F[k - a] for a in range(1, k, 2)) / (k * wf) * mp.mpf(e) ** k
        return out
    root = mp.findroot(lambda e: Pb(e) - mp.log(2), 4.4)
    print(f"full Pbar (tables to nu = {K}, then theta = {mp.nstr(th, 8)} per step, an extrapolation): eps* = {mp.nstr(root, 8)}, rate {mp.nstr(1 / root, 6)}; Gbar(1/r_max) = {mp.nstr(mp.exp(Pb(1 / mp.mpf('0.19317'))), 6)}")
    ok = g_low > 2
    if MUT == "gbar_small":
        ok = (g_low / 10) > 2
    return ok


def planted_scale(path):
    """an exact planted truth for the majorant: every table is homogeneous in the seed amplitude (x_m -> A^m x_m, s_m -> A^m s_m, g^(k) -> A^k g^(k)),
    so the majorant recursion must give X_nu(0) -> A^nu X_nu(0) and the per-step factor A^2 times"""
    tab = RO.Tab(path)
    K, w = tab.K, float(tab.w)
    A = 1.7
    res = []
    for scale in (1.0, A):
        M = Maj(w, 60)
        M.start()
        M.X[1] = M.X[1] * scale
        M.Sh[1] = M.Sh[1] * scale
        for m in range(3, K + 1, 2):
            M.set_exact(m, [fl(z) * scale ** m for z in tab.x[m][: M.N]], [fl(z) * scale ** m for z in tab.s[m][: M.N]] if m <= K - 2 else None)
        for k in range(2, K, 2):
            M.build_lapse(k)
        for m in range(3, K - 1, 2):
            M.build_S(m)
        M.Sh[K] = None
        M.build_S(K)
        out = {}
        for nu in range(K + 2, 61, 2):
            out[nu] = M.add_order(nu)[0]
        res.append(out)
    worst = max(abs(res[1][nu] / res[0][nu] / A ** int(nu) - 1) for nu in res[0])
    good = worst < 1e-9
    if MUT == "scale_off":
        good = abs(res[1][59] / res[0][59] / A ** int(59) * 1.001 - 1) < 1e-9
    print(f"planted scale A = {A}: max over nu = {K + 2}..59 of |X_nu(0; A) / (A^nu X_nu(0; 1)) - 1| = {worst:.2e}  {'ok' if good else 'FAILS'}")
    return good


def selfcontained(path, nmax=99, L0=25):
    """the majorant from x_1 alone (no table below nu = 99): every order from the majorants of the orders below, so the one-step losses compound"""
    tab = RO.Tab(path)
    K, w = tab.K, float(tab.w)
    M = Maj(w, L0)
    M.start()
    print(f"self-contained majorant from x_1 (L0 = {L0}); against the tables of {path} (K = {K})")
    print("| nu | X_nu(0) | abs(x_nu,0) table | ratio | per step | per unit | boundary share |")
    print("|---|---|---|---|---|---|---|")
    ok, prev = True, None
    hist = {1: M.X[1][0]}
    for nu in range(3, nmax + 1, 2):
        Xn = M.add_order(nu)
        hist[nu] = Xn[0]
        x0 = fl(tab.x[nu][0]) if nu <= K else None
        good = x0 is None or Xn[0] >= x0 * (1 - 1e-12)
        ok &= good
        if nu <= K or nu in (21, 31, 51, 71, 99):
            step = Xn[0] / prev if prev else float("nan")
            print(f"| {nu} | {Xn[0]:.4e} | {'' if x0 is None else format(x0, '.4e')} | {'' if x0 is None else format(Xn[0] / x0, '.3f') + ('' if good else ' BELOW')} | {step:.5f} | {math.sqrt(step):.5f} | {M.bnd[nu] / Xn[0]:.1e} |")
        prev = Xn[0]
    c = {(nu - 1) // 2: v for nu, v in hist.items()}
    xr, gr, res = read_series(c, 10, max(c))
    print(f"\nreader on X_nu(0), n = 10..{max(c)}: x* = {xr:.3f} (1/x* = {1 / xr:.6f} per step), g = {gr:+.4f} ({'pole' if abs(gr - 1) < G_BAR else 'branch'}), line residual {res:.1e}")
    return ok


class MajA:
    """Maj in arb balls (200 bits), from x_1 alone: the same recursions, every operation on nonnegative balls, upper endpoints kept.  omega is
    2 pi / 1.64389375 as a ball.  The boundary level Xb is the upper endpoint of the peak of X / t over l <= L0, raised by 1e-9 and then
    checked for consistency (the peak of the recomputed X / t must not exceed it)."""

    def __init__(self, L0=25):
        ctx.prec = 200
        self.L0, self.N = L0, L0 + 3
        self.w = 2 * arb.pi() / arb("1.64389375")
        self.w2 = (self.w / 2) ** 2
        t = [arb(1)]
        for l in range(self.N):
            t.append(t[-1] * self.amod(1, l))
        self.t = t
        self.X, self.Sh, self.gh, self.eh, self.bnd = {}, {}, {}, {}, {}
        self.X[1] = [t[l] for l in range(self.N)]
        self.Sh[1] = [((2 * l + 1) ** 2 + self.w * self.w).sqrt() * t[l] for l in range(self.N)]

    def amod(self, nu, l):
        w2 = (nu * self.w / 2) ** 2
        return (((l + arb(1) / 2) ** 2 + w2) * ((l + 1) ** 2 + w2)).sqrt() / (l + 1)

    def cmod(self, nu, j):
        return (((2 * j + 2) ** 2) + (nu * self.w) ** 2).sqrt() / (4 * (j + 1))

    def conv(self, a, b, n, shift=0):
        out = [arb(0)] * n
        for i in range(len(a)):
            if i + shift >= n:
                break
            for j in range(len(b)):
                if i + j + shift >= n:
                    break
                out[i + j + shift] = out[i + j + shift] + a[i] * b[j]
        return out

    def build_lapse(self, k):
        N = self.N
        e = [arb(0)] * N
        for k1 in range(1, k, 2):
            c = self.conv(self.X[k1], self.X[k - k1], N - 1)
            for n in range(N - 1):
                e[n + 1] = e[n + 1] + c[n] / 4
        self.eh[k] = e
        nest = [arb(0)] * N
        for k1 in range(2, k - 1, 2):
            c = self.conv(self.gh[k1], self.eh[k - k1], N)
            nest = [a + b for a, b in zip(nest, c)]
        self.gh[k] = [arb(0)] + [(e[i] + nest[i]) / (2 * i) for i in range(1, N)]

    def build_S(self, m):
        N = self.N
        Sh = [((2 * l + 1) ** 2 + (m * self.w) ** 2).sqrt() * self.X[m][l] for l in range(N)]
        for k in range(2, m, 2):
            c = self.conv(self.gh[k], self.Sh[m - k], N)
            Sh = [a + b for a, b in zip(Sh, c)]
        self.Sh[m] = Sh

    def beta(self, nu):
        J1 = self.L0
        beta = [arb(0)] * (J1 + 1)
        for k in range(2, nu, 2):
            m = nu - k
            g, S, X = self.gh[k], self.Sh[m], self.X[m]
            for j in range(J1):
                v = arb(0)
                if j >= 1:
                    v = self.cmod(nu, j) * sum((g[i] * S[j - i] for i in range(1, j + 1)), arb(0))
                v = v + sum((g[i] * X[j + 1 - i] for i in range(1, j + 2)), arb(0))
                beta[j] = beta[j] + v
        return beta

    def step(self, nu, Xb, beta):
        J1 = self.L0
        Xn = [arb(0)] * self.N
        Xn[J1] = Xb * self.t[J1]
        for l in range(J1 - 1, -1, -1):
            Xn[l] = (Xn[l + 1] + beta[l]) / self.amod(nu, l)
        for l in range(J1 + 1, self.N):
            Xn[l] = Xb * self.t[l]
        return Xn

    def peak(self, nu, Xb, beta):
        Xn = self.step(nu, Xb, beta)
        return Xn, max((Xn[l] / self.t[l]).upper() for l in range(self.L0))

    def add_order(self, nu):
        """X_nu with the smallest boundary level Xb found by bisection on peak(Xb) <= Xb (peak(Xb) is affine-increasing with slope < 1 in Xb), then
        raised by 1e-9 and re-checked in arb"""
        for k in range(2, nu, 2):
            if k not in self.gh:
                self.build_lapse(k)
        beta = self.beta(nu)
        hi = float(self.peak(nu, arb(0), beta)[1].mid().str(15, radius=False)) or 1e-300
        while True:
            Xn, pk = self.peak(nu, arb(hi), beta)
            if pk <= arb(hi):
                break
            hi *= 2
        lo = 0.0
        for _ in range(80):
            mid = (lo + hi) / 2
            Xn, pk = self.peak(nu, arb(mid), beta)
            if pk <= arb(mid):
                hi = mid
            else:
                lo = mid
        Xb = arb(hi) * (1 + arb(10) ** -9)
        Xn, pk = self.peak(nu, Xb, beta)
        if not pk <= Xb:
            raise RuntimeError("boundary level is not self-consistent")
        self.X[nu] = Xn
        self.bnd[nu] = Xb
        self.build_S(nu)
        return Xn


def self_arb(nmax=99, L0=25):
    """the self-contained majorant in arb: X_nu(0) enclosures, and per-step ratios as upper(X_nu) / lower(X_{nu-2}); gate: every ratio <= 0.0373 for nu >= 21"""
    M = MajA(L0)
    print(f"arb (200 bits) self-contained majorant from x_1, L0 = {L0}; omega = {M.w.str(15, radius=False)}")
    print("| nu | X_nu(0) (upper) | radius / value | per step (upper) | per unit (upper) |")
    print("|---|---|---|---|---|")
    ok, prev = True, None
    worst = 0.0
    for nu in range(3, nmax + 1, 2):
        Xn = M.add_order(nu)
        x0 = Xn[0]
        if prev is not None:
            st = x0.upper() / prev.lower()
            sto = float(st.mid().str(12, radius=False))
            if nu >= 21:
                worst = max(worst, sto)
            if nu in (5, 9, 13, 17, 21, 31, 51, 71, 99):
                print(f"| {nu} | {x0.upper().str(8, radius=False)} | {float((x0.rad() / x0.mid()).mid().str(5, radius=False)):.1e} | {sto:.6f} | {math.sqrt(sto):.6f} |")
        prev = x0
    gate = 0.0373 if MUT != "arb_gate" else 0.005
    ok = worst <= gate
    print(f"largest per-step upper bound over nu = 21..{nmax}: {worst:.6f} against the gate {gate} (= r_max^2): {'ok' if ok else 'FAILS'}")
    return ok


def h1_test(path, L0=25):
    """hypothesis H1 on the tables: the late level of the majorant (Xb t_l) against the true |x_{nu,l}| for L0 <= l < J, nu <= K; and the slack, the factor
    by which the true late peak may exceed Xb before the boundary term moves X_nu(0) by 1% (0.01 / boundary share)"""
    tab = RO.Tab(path)
    K, w = tab.K, float(tab.w)
    M = Maj(w, L0)
    M.start()
    print(f"H1 on {path}: max over L0 <= l < J of abs(x_nu,l) / (Xb_nu t_l), Xb_nu the self-consistent late level of the self-contained majorant")
    print("| nu | Xb_nu | true late peak / Xb | boundary share of X_nu(0) | slack (0.01 / share) |")
    print("|---|---|---|---|---|")
    ok = True
    for nu in range(3, K + 1, 2):
        Xn = M.add_order(nu)
        Xb = max(Xn[:L0] / M.t[:L0])
        pk = max(fl(tab.x[nu][l] / tab.T1[l]) for l in range(L0, tab.J))                       # abs(u_nu(l)) = abs(x / T^1), in arb
        if MUT == "h1_small":
            Xb = Xb / 1e30
        share = M.bnd[nu] / Xn[0]
        good = pk <= Xb
        ok &= good
        print(f"| {nu} | {Xb:.3e} | {pk / Xb:.2e}{'' if good else ' ABOVE'} | {share:.1e} | {0.01 / share:.1e} |")
    return ok


def parts(path, nus=(5, 7, 9, 11, 13)):
    """where the end terms go: DR = N1M1 + (N2..M3) + N4 + rest exactly, with (N2..M3) = Y + Lambda.  Values j^2 abs(term) / abs(rho_j) (the unit of
    (H2')'s j^-2 form).  Gate: the identity DR = sum of the parts to 1e-30 of abs(DR) for j <= 200 (the dump's digits)."""
    S = Sg(path)
    tab = S.tab
    print("| nu | j | DR | N1+M1 | Y = sum beta DR_j | Lambda = N2..M3 - Y | N4 | rest | Y / DR | rest / DR |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    ok = True
    for nu in nus:
        if nu > S.K:
            continue
        O = S.O[nu]
        rest = O.rest_all()
        for j in (max(2 * nu, 10), 100, 400, S.J - 5):
            if j >= S.J - 4:
                continue
            ls = O.listsum(j)
            sc = j * j / fl(O.rho(j))
            n1m1 = O.rho(j) * O.S_end(j)
            tot = ls["N2"] + ls["N3"] + ls["M2"] + ls["M3"]
            Y = sum((kernels(S, nu, j, mp_)[1] * tab.dR[mp_][j - 2] for mp_ in range(3, nu - 1, 2)), acb(0))
            dr = tab.dR[nu][j - 2]
            if j <= 200:
                ok &= rel(n1m1 + tot + ls["N4"] + rest[j] * (acb(1) + (acb(1) / 100 if MUT == "parts_off" else acb(0))), dr) <= BAR
            print(f"| {nu} | {j} | {fl(dr) * sc:.3e} | {fl(n1m1) * sc:.3e} | {fl(Y) * sc:.3e} | {fl(tot - Y) * sc:.3e} | {fl(ls['N4']) * sc:.3e} | {fl(rest[j]) * sc:.3e} | {fl(Y) / fl(dr):.2f} | {fl(rest[j]) / fl(dr):.2f} |")
    return ok


def shares(path, nus=(19, 31, 51, 99), L0=60):
    """which channels carry X_nu(0): the shares of k = 2, k = nu - 1, k = 4, 6 and of the middle channels 4 <= k <= nu - 3 (majorant from the exact
    tables below K).  Gate: the shares add to 1 (a check of the split, not of the physics)."""
    tab = RO.Tab(path)
    K, w = tab.K, float(tab.w)
    M = Maj(w, L0)
    M.start()
    for m in range(1, K + 1, 2):
        M.set_exact(m, [fl(z) for z in tab.x[m][: M.N]], [fl(z) for z in tab.s[m][: M.N]] if m <= K - 2 else None)
    for k in range(2, K, 2):
        M.build_lapse(k)
    for m in range(3, K - 1, 2):
        M.build_S(m)
    M.Sh[K] = None
    M.build_S(K)
    print("| nu | k = 2 | k = nu - 1 | k = 4 | k = 6 | middle 4 <= k <= nu - 3 | sum of all channels (should be 1) |")
    print("|---|---|---|---|---|---|---|")
    ok = True
    for nu in range(K + 2, max(nus) + 1, 2):
        if nu in nus:
            for k in range(2, nu, 2):
                if k not in M.gh:
                    M.build_lapse(k)
            sh = M.chan_shares(nu)
            tot = sum(sh.values())
            mid = sum(v for k, v in sh.items() if 4 <= k <= nu - 3)
            allc = (sh[2] + (0.0 if MUT == "shares_off" else sh[nu - 1]) + mid) / tot
            ok &= abs(allc - 1) < 1e-12
            print(f"| {nu} | {sh[2] / tot:.4f} | {sh[nu - 1] / tot:.4f} | {sh[4] / tot:.4f} | {sh[6] / tot:.4f} | {mid / tot:.4f} | {allc:.6f} |")
        M.add_order(nu)
    return ok


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if args[:1] == ["--shares"]:
        return shares(args[1])
    if args[:1] == ["--parts"]:
        return parts(args[1])
    if args[:1] == ["--h1"]:
        return h1_test(args[1])
    if args[:1] == ["--self_arb"]:
        return self_arb(int(args[1]) if len(args) > 1 else 99)
    if args[:1] == ["--self"]:
        return selfcontained(args[1])
    if args[:1] == ["--gbar"]:
        return gbar(args[1])
    if args[:1] == ["--planted_scale"]:
        return planted_scale(args[1])
    if args[:1] == ["--planted"]:
        return planted()
    if args[:1] == ["--majorant"]:
        L0 = next((int(a[5:]) for a in sys.argv if a.startswith("--L0=")), 60)
        args = [a for a in args if not a.startswith("--L0=")]
        ok, hist = majorant(args[1], int(args[2]) if len(args) > 2 else 99, L0=L0)
        c = {(nu - 1) // 2: v for nu, v in hist.items()}
        lo = max(n for n in c if n <= 17) + 3
        xr, gr, res = read_series(c, lo, max(c))
        cls = "pole" if abs(gr - 1) < G_BAR else "branch"
        print(f"\nreader on the majorant series X_nu(0), n = (nu - 1)/2 = {lo}..{max(c)}: x* = {xr:.3f} (1/x* = {1 / xr:.6f} per step), g = {gr:+.4f} ({cls}), line residual {res:.1e}")
        return ok
    if args[:1] == ["--sums"]:
        return sums(args[1])
    if args[:1] == ["--structure"]:
        return structure(args[1])
    if args[:1] == ["--lemmaS"]:
        return lemma_S(args[1])
    print(__doc__)
    return True


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
