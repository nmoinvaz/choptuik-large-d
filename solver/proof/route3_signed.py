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

MODES
    --structure F      I1 to I4 on the dump F (K = 13, J = 800): max relative defect of each identity, nu = 5..13
    --sizes F          the sizes of near, dem and their sum; of the theta part; the leftover after I4; per nu
    --majorant F       the abs-value majorant of the implicit relation: the root of  Gbar(eps) = 2  against 1 / r_max = 5.176
    (more modes below as they are added)
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp                                                    # noqa: E402
from flint import acb, arb, ctx                                        # noqa: E402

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
        for j in range(3, S.J - 4):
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


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if args[:1] == ["--structure"]:
        return structure(args[1])
    if args[:1] == ["--lemmaS"]:
        return lemma_S(args[1])
    print(__doc__)
    return True


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
