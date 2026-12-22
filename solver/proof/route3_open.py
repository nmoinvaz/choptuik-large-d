#!/usr/bin/env python3
"""P6 route 3: the two parts of (H2') that no bound covered, in the unit of (H2') (notes/P6_route3.md section 10.12, #361).

UNIT OF (H2').  U_nu = nu Xbar_{nu-2}, Xbar_mu = sup_l |x_{mu,l}| / |T^mu_l| (section 10.4, (H1); attained at l = 0, so
Xbar_mu = |x_{mu,0}|; Xbar_1 = 1).  (H2') asks |Delta R_j / K_nu| <= C_2(nu) U_nu / j^2 for j >= j0 = max(2 nu, 10), with C_2(nu)
growing by at most 4.36 = e^{2 x 0.736} per step of 2 in nu.  Every table of this script is in this unit unless its caption says
"late" (U = nu Xlate, the late maximum of the same ratio over [J/2, J]) or "local".  Heads are sums over j < j0 of
|Delta R_j / K_nu|, divided by U_nu.

THE EXACT LIST (written before any computation; items below are definitions, the identity is what --identity tests)
Setting of section 10.10.1: nu odd >= 3, the first tuned order (nu, nu), T = T^nu, rho_j = T^1_j / T^nu_j, K = K_nu.  Inputs: the
top-degree tables x_m, s_m (m odd <= nu - 2), the lapses g^(k) (k even <= nu - 1, g_0 = 0), channel (k, m = nu - k), the
de-mixing constants E_k = E^(k)[k] (E = exp(-P), P_k = 2 g_1^(k) / (i k w)), c_j = (2j + 2 + i nu w) / (4 (j + 1)), no psi term.
Per channel, with Ss_{m,l} = sum_{k'} sum_{i=1}^{l} g^(k')_i s_{m',l-i}, s_{m,l} = (2l + 1 + i m w) x_{m,l} - Ss_{m,l}:
    Delta R_j / K = near_j + dem_j + rest_j                                                           (exact, all j >= 0)
    near_j = -(1/T_{j+1}) sum_k g^(k)_1 (c_j s_{m,j-1} + x_{m,j})        the i = 1 terms of Ss_j and Sd_{j+1} (s_{m,-1} := 0, j = 0)
    dem_j  = sum_k E_k (x_{m,j+1}/T_{j+1} - x_{m,j}/T_j)                  the de-mixing
    rest_j = -(1/T_{j+1}) sum_k [c_j sum_{i=2}^{j} g_i s_{m,j-i} + sum_{i=2}^{j+1} g_i x_{m,j+1-i}]       i >= 2: section 10.10's rest
Late form u_m(l) = x_{m,l} / T^1_l, q_m = q_1 [e^{m-1}] e^P exact (q_1 = -i), delta_m(l) = u_m(l) - q_m, Theta_m(l) = Ss_{m,l} / T^1_l,
a^lam_j = (j + alpha)(j + beta)/(j + 1), alpha = (1 + i lam w)/2, beta = (2 + i lam w)/2, P_j = (a^1_j - a^nu_j)/a^nu_j,
Phi_j(m) = c_j (2j - 1 + i m w) / a^1_{j-1}, nu1_j(m) = (Phi_j(m) + 1)/a^nu_j - 2/j, mu1_j = P_j - i w (1 - nu)/j.
  (1/j part)  A_j = (rho_j / j) [ -2 sum_k g_1^(k) q_m + i w (1 - nu) sum_k E_k q_m ]  = near lead + dem lead, and = 0 (section 10.9)
  (rest)      rest_j, bounded by B8, B8s, B9 (section 10.10) for j >= j0
  (the list)  the six terms no bound covers, together near_j + dem_j - A_j, per channel:
    N1_j = - rho_j g_1 q_m nu1_j(m)                           the rational part of the near end (exact q_m, no delta)
    N2_j = - rho_j g_1 Phi_j(m) delta_m(j-1) / a^nu_j         the 1/l correction of u at j - 1
    N3_j = - rho_j g_1 delta_m(j) / a^nu_j                    the 1/l correction of u at j
    N4_j = + rho_j g_1 c_j Theta_m(j-1) / (a^1_{j-1} a^nu_j)  the i >= 2 part of Ss at the near end
    M1_j = + rho_j E_k q_m mu1_j                              the rational part of the de-mixing
    M2_j = + rho_j E_k P_j delta_m(j+1)                       the cross term of the de-mixing
    M3_j = + rho_j E_k (u_m(j+1) - u_m(j))                    the difference of u: the q'_m part (section 10.9.6 item 2)
  Identity (j >= 1):  Delta R_j / K = A_j + rest_j + sum_k (N1 + N2 + N3 + N4 + M1 + M2 + M3)_k.
  The first five N, M terms and M3 are "the i = 1 near-end and de-mixing j^-2 terms" of the issue; N1, M1 are rational in j times
  the exact constants; N2, N3, M2 need delta_m = O(1/l); M3 needs u_m(l+1) - u_m(l) = O(l^-2); N4 needs |Theta_m| bounded (B8s).
  Nothing else: there is no far end beyond rest (i = j + 1 of Sd is in rest), no psi term, no i = 2 near end outside rest.
  Counting twice or dropping: --mutate=drop_N4, drop_M2, dup_N3, rest_i1 (rest from i = 1, double-counting the near end),
  drop_Ldem (the de-mixing lead left out of A_j).  Each must make --identity exit 1.

MODES
    --dump F K J     tables (x, s, g, dR) of amp_flint_par (phys fit, 640 bits, K = 13, J = 800) with 75-digit strings
    --identity F     item 1: the identity above against the dump's Delta R_j (route3_tuned's exact recursion), nu = 3..11, 2 <= j <= 200;
                     near + dem + rest against R_{j+1}/K - R_j/K from the table x_nu for 0 <= j <= 200; A_j = 0
    --lemmas         the hand inequalities of section 10.12 at small numbers (nu = 3, 5; j = 1, 5, 10), directions named
    --bound F        item 2: majorants of the list for j >= j0, constants C^end_nu in the unit of (H2'), their per-step factors
    --head F         item 3: the head j < j0 (truth, the bound the lemmas give as they stand, the bound with the early coefficients)
    --truth F        item 4: the actual sums and maxima of every part, nu = 3..13, J = 800, in the unit of (H2')
    --verdict F      item 5: the table of the parts, bounds, truths and per-step factors against 4.36; --csv=data/route3_open.csv writes it
    --planted        the readers (per-step factor, slope) on synthetic data with known answers
    --all F          --bound, --head, --truth and --verdict on one analysis of F

RULES (written before any run)
 1. Identity (gating).  For every odd nu = 3..11 and 2 <= j <= 200: |Delta R_j(dump) - [A + rest + list]| <= 10^-30 |Delta R_j(dump)|.
    The same for near + dem + rest.  For 0 <= j <= 200 near + dem + rest equals the increment of R_j/K = (x_nu + sum E x_m)_j / T^nu_j
    to 10^-30 of |Delta R_j| (j = 0, 1 are not in the dump's Delta R).  |A_j| <= 10^-30 |near lead|.  Tables at 200 bits from 75 digits.
 2. Envelopes are named hypotheses, measured: eps_m(nu) = max_{l >= j0-1} (l+1) |delta_m(l)|, d_m(nu) = max_{l >= j0-1} (l+1)(l+2) |u_m(l+1) - u_m(l)|
    over l < J; they are valid by construction on l < J.  Gate: the max over l < J/2 is at least 0.9 of the max over l < J (the two-part form
    has settled), else the row is flagged and not read.  Theta_m is bounded by varsigma_m of B8s (proved), not measured.
 3. Majorants of the list for j0 <= j < J (rho-bar = |rho_{j0}|, |rho_j| <= rho-bar by B2(i)); each bound must be >= the exact |term| at
    every (nu, j) (gating; violation: |actual| > bound (1 + 1e-9)):
       |N1 + M1|  <= rho-bar | sum_k g_1 q nu1_j(m) - sum_k E_k q mu1_j | (exact complex sums over k first, then the modulus; a bound, not an estimate)
       |N2| <= rho-bar sum |g_1| |Phi_j(m)| eps_m / (j |a^nu_j|),   |N3| <= rho-bar sum |g_1| eps_m / ((j+1) |a^nu_j|),
       |N4| <= rho-bar sum |g_1| |c_j| varsigma_m / (|a^1_{j-1}| |a^nu_j|),
       |M2| <= rho-bar sum |E_k| |P_j| eps_m / (j + 2),   |M3| <= rho-bar sum |E_k| d_m / ((j+1)(j+2)).
    C^end_nu = max over j0 <= j < J of j^2 (sum of these bounds) / U_nu.  j >= J is a named gap: the scaled bound at j = J - 2 against its
    maximum is printed.
 4. Per-step factors f(nu) = c(nu) / c(nu - 2) at nu = 7, 9, 11, 13 (c a constant in the unit of (H2')), read against 4.36.  A part passes if
    every step is at most 4.36.  Slope s of ln c on nu over nu = 5..13 is printed (c = e^{2s} per step).  The late unit is printed beside it.
 5. Head: the three numbers truth (exact), H_X (B8, B8s, B9 per-j form and B7h with the peak X_m; every lemma holds for every j as stated, with
    exact finite sums for U_j, V'_j, V_j: proved in 10.12) and H_e (the same with the envelope that keeps the first 16 coefficients exact,
    section 10.11's L2e, which is a hypothesis).  Rule 12 below adds H_L.  A bound below the truth is a defect (gating).
 6. Small numbers (printed, directions named): nu = 3, 5 and j = 1, 5, 10: exact |near|, |dem|, |rest| against their bounds.
 7. Planted: synthetic parts with a known C_2(nu) fixed / growing like 5^(nu/2) / falling; the reader must give bounded / growing / falling.
 8. Controls (each exits 1): the identity mutations of the list above; --mutate=eps_small (eps/3: rule 3 fires), d_small (d/3), var_small
    (varsigma/20: N4 fires), plant (3 x the bound added to the exact list at five j), hsmall (the head bounds / 100: rule 5 fires),
    --planted --mutate=nonu (the reader forgets the 1/nu of the unit).
 9. Every number quoted comes from this script's output; times from `date -u`; the dump of the run is written to ~/out361g.
 10. Status words as in AGENTS.md.  Directions of every inequality are named in section 10.12 and tested in --lemmas.
ADDED AFTER THE FIRST LOOK AT THE TABLES (the identity, the gates and the first --bound, --head, --verdict runs had been read; none of these changes a gate)
 11. Rule 3: the maximum of j^2 (bound) / U sat at the last j of the table (the pieces rise to a limit), so the sup over j > J is read from probes at
     j = 1600 .. 1.6e6 (N1 + M1 is exact in j; eps, d are the table's); the constants use the larger of the table's maximum and the probes.
 12. Rule 5: H_X fails the unit, so --head also prints H_L: |u_m(l)| exact for l < L, the peak X_m beyond, L = 1, 2, 3, 5, 8, to find how many early
     coefficients the repair needs; H_3 enters the repaired whole sum.  The share of the background input's de-mixing in the head is printed too.
 13. --lemmas also tests Proposition D (the envelopes eps_m, d_m from the lower increments' bounds B_m), and the telescoping identity.
 14. The stretch run (K = 17, J = 300) tests theta_nu at nu = 15, 17 and is read with --verdict only (forecast in forecast.md, written before it started).
FORECASTS: ~/out361g/forecast.md (written before the runs).
"""
import csv
import json
import math
import os
import sys
import time

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp                                                    # noqa: E402
import numpy as np                                                     # noqa: E402
from flint import acb, acb_poly, arb, ctx                              # noqa: E402

import la                                                               # noqa: E402
import route3_late as RL                                               # noqa: E402
import route3_rest as RR                                               # noqa: E402

STEP_BAR = math.exp(2 * 0.736)                                         # 4.36
DIGITS = 75
HEAD_L = (1, 2, 3, 5, 8)                                               # exact |u_m(l)| for l < L, the peak X_m beyond


# ---------------------------------------------------------------------------------------------- the dump

def run_dump(K, J, out):
    import route3_tuned as RT
    t0 = time.time()
    mp.mp.dps = 80
    A = RT.Seq(1.0, K, J, prec=640, dps=80, fit="phys")
    A.run(verbose=False)
    print(f"[{time.time() - t0:.0f} s] expansion", flush=True)
    H = A.H

    def cs(z):
        v = RT.AF.to_mp(z)
        return [mp.nstr(v.real, DIGITS), mp.nstr(v.imag, DIGITS)]
    rec = {"K": K, "J": J, "w": mp.nstr(A.wmp, 80), "digits": DIGITS}
    rec["x"] = {m: [cs(row[H + m]) for row in A.d[m]] for m in range(1, K + 1, 2) if m in A.d}
    rec["s"] = {m: [cs(row[H + m]) for row in A.s[m]] for m in range(1, K - 1, 2) if m in A.s}
    rec["g"] = {k: [cs(row[H + k]) for row in A.g[k]] for k in range(2, K, 2) if k in A.g}
    rec["dR"] = {}
    for nu in range(3, K + 1, 2):
        ys, invK, errs = A.R_seq(nu, nu)
        inc = [(ys[j - 1] - ys[j - 2]) * invK for j in range(2, len(ys) + 1)]       # index j - 2: DR_j / K_nu, j = 2..J-1
        rec["dR"][nu] = [[mp.nstr(z.real, DIGITS), mp.nstr(z.imag, DIGITS)] for z in inc]
    json.dump(rec, open(out, "w"))
    print(f"[{time.time() - t0:.0f} s] wrote {out}")
    return True


# ---------------------------------------------------------------------------------------------- tables and one order

def cx(z):
    """python complex of an acb (its midpoint)"""
    return complex(float(z.real.mid().str(20, radius=False)), float(z.imag.mid().str(20, radius=False)))


class Tab(RL.Tab):
    """route3_late's tables at 256 bits (the dump has 75 digits)"""

    def __init__(self, path, prec=256):
        D = json.load(open(path))
        ctx.prec = prec
        self.J, self.K = D["J"], D["K"]
        mp.mp.dps = 70
        self.w = mp.mpf(D["w"])
        self.wf = float(self.w)
        self.x = {int(m): [RL.accx(p) for p in v] for m, v in D["x"].items()}
        self.s = {int(m): [RL.accx(p) for p in v] for m, v in D["s"].items()}
        self.g = {int(k): [RL.accx(p) for p in v] for k, v in D["g"].items()}
        self.dR = {int(n): [RL.accx(p) for p in v] for n, v in D["dR"].items()}
        N = self.J + 4
        self.logt, self.r = self.log_kummer(1, N)
        self.t1 = math.exp(self.logt[1])
        self.wacb = acb(arb(D["w"]))
        self.T1 = self.kummer_acb(1, N, self.wacb)


class Order:
    """the first tuned order (nu, nu): near, dem, rest, the 1/j part and the list of the module docstring, as acb"""

    def __init__(self, tab, nu):
        self.tab, self.nu = tab, nu
        self.J = tab.J
        self.w = tab.wacb
        self.I = acb(0, 1)
        self.ks = list(range(2, nu, 2))
        self.Tn = tab.kummer_acb(nu, tab.J + 4, self.w)
        self.T1 = tab.T1
        self.g1 = {k: tab.g[k][1] for k in self.ks}
        P = {k: 2 * self.g1[k] / (self.I * k * self.w) for k in self.ks}
        self.P = P
        E = {0: acb(1)}
        for k in self.ks:
            E[k] = -sum((m * P[m] * E[k - m] for m in range(2, k + 1, 2)), acb(0)) / k
        self.E = E
        q = {1: -self.I}
        for m in range(3, nu + 1, 2):
            q[m] = -sum((E[m - mm] * q[mm] for mm in range(1, m, 2) if m - mm in E), acb(0))
        self.q = q
        self._rest = None

    def a(self, lam, j):
        al, be = (1 + self.I * lam * self.w) / 2, (2 + self.I * lam * self.w) / 2
        return (j + al) * (j + be) / (j + 1)

    def c(self, j):
        return (2 * j + 2 + self.I * self.nu * self.w) / (4 * (j + 1))

    def rho(self, j):
        return self.T1[j] / self.Tn[j]

    def u(self, m, l):
        return self.tab.x[m][l] / self.T1[l]

    def theta(self, m, l):
        """Ss_{m,l} / T^1_l"""
        return ((2 * l + 1 + self.I * m * self.w) * self.tab.x[m][l] - self.tab.s[m][l]) / self.T1[l]

    def rest_all(self, from_i1=False):
        """rest_j, j = 0..J-1 (from_i1: the control that starts the lapse at i = 1)"""
        if self._rest is not None and not from_i1:
            return self._rest
        tab, J = self.tab, self.J
        out = [acb(0)] * J
        for k in self.ks:
            m = self.nu - k
            gg = [acb(0), tab.g[k][1] if from_i1 else acb(0)] + tab.g[k][2:J + 1]
            SS, SD = RL.cv(gg, tab.s[m], J), RL.cv(gg, tab.x[m], J)
            for j in range(J):
                out[j] = out[j] - (self.c(j) * SS[j] + SD[j + 1]) / self.Tn[j + 1]
        if not from_i1:
            self._rest = out
        return out

    def near(self, j):
        tab = self.tab
        v = acb(0)
        for k in self.ks:
            m = self.nu - k
            t = tab.x[m][j]
            if j >= 1:
                t = t + self.c(j) * tab.s[m][j - 1]
            v = v - self.g1[k] * t / self.Tn[j + 1]
        return v

    def dem(self, j):
        v = acb(0)
        for k in self.ks:
            m = self.nu - k
            x = self.tab.x[m]
            v = v + self.E[k] * (x[j + 1] / self.Tn[j + 1] - x[j] / self.Tn[j])
        return v

    def lead(self, j):
        """(near lead, dem lead) of the 1/j part A_j, j >= 1"""
        rj = self.rho(j)
        sg = sum((self.g1[k] * self.q[self.nu - k] for k in self.ks), acb(0))
        se = sum((self.E[k] * self.q[self.nu - k] for k in self.ks), acb(0))
        return -2 * rj / j * sg, rj * self.I * self.w * (1 - self.nu) / j * se

    def chan(self, k, j):
        """the seven list terms of channel k at j >= 1, as acb"""
        nu, I, w = self.nu, self.I, self.w
        m = nu - k
        rj = self.rho(j)
        anu, a1m, a1 = self.a(nu, j), self.a(1, j - 1), self.a(1, j)
        cj = self.c(j)
        phi = cj * (2 * j - 1 + I * m * w) / a1m
        nu1 = (phi + 1) / anu - 2 / acb(j)
        Pj = (a1 - anu) / anu
        mu1 = Pj - I * w * (1 - nu) / j
        q = self.q[m]
        dl = lambda l: self.u(m, l) - q
        g1, Ek = self.g1[k], self.E[k]
        return {"N1": -rj * g1 * q * nu1, "N2": -rj * g1 * phi * dl(j - 1) / anu, "N3": -rj * g1 * dl(j) / anu,
                "N4": rj * g1 * cj * self.theta(m, j - 1) / (a1m * anu), "M1": rj * Ek * q * mu1,
                "M2": rj * Ek * Pj * dl(j + 1), "M3": rj * Ek * (self.u(m, j + 1) - self.u(m, j))}


    def S_end(self, j):
        """(N1 + M1) / rho_j: the exact rational part of the list, a complex sum over the channels"""
        nu, I, w = self.nu, self.I, self.w
        v = acb(0)
        for k in self.ks:
            m = nu - k
            anu, a1m, a1 = self.a(nu, j), self.a(1, j - 1), self.a(1, j)
            phi = self.c(j) * (2 * j - 1 + I * m * w) / a1m
            nu1 = (phi + 1) / anu - 2 / acb(j)
            mu1 = (a1 - anu) / anu - I * w * (1 - nu) / j
            v = v - self.g1[k] * self.q[m] * nu1 + self.E[k] * self.q[m] * mu1
        return v

    def bound_pieces(self, j, rbar, eps, dd, vs):
        """the six bounds of rule 3 at j (floats); eps, dd, vs: dicts over m"""
        nu = self.nu
        out = dict.fromkeys(("N1M1", "N2", "N3", "N4", "M2", "M3"), 0.0)
        out["N1M1"] = rbar * RL.fl(self.S_end(j))
        anu = abs(cx(self.a(nu, j)))
        a1m = abs(cx(self.a(1, j - 1)))
        cj = abs(cx(self.c(j)))
        Pj = abs(cx((self.a(1, j) - self.a(nu, j)) / self.a(nu, j)))
        for k in self.ks:
            m = nu - k
            g1, Ek = abs(cx(self.g1[k])), abs(cx(self.E[k]))
            phi = abs(cx(self.c(j) * (2 * j - 1 + self.I * m * self.w) / self.a(1, j - 1)))
            out["N2"] += rbar * g1 * phi * eps[m] / (j * anu)
            out["N3"] += rbar * g1 * eps[m] / ((j + 1) * anu)
            out["N4"] += rbar * g1 * cj * vs[m] / (a1m * anu)
            out["M2"] += rbar * Ek * Pj * eps[m] / (j + 2)
            out["M3"] += rbar * Ek * dd[m] / ((j + 1) * (j + 2))
        return out

    def listsum(self, j, mut=""):
        tot = {n: acb(0) for n in ("N1", "N2", "N3", "N4", "M1", "M2", "M3")}
        for k in self.ks:
            for n, v in self.chan(k, j).items():
                tot[n] = tot[n] + v
        if mut == "dup_N3":
            tot["N3"] = 2 * tot["N3"]
        if mut == "drop_N4":
            tot["N4"] = acb(0)
        if mut == "drop_M2":
            tot["M2"] = acb(0)
        return tot


def relerr(a, b):
    """|a - b| / |b| as a float"""
    d = RL.fl(a - b)
    return d / max(RL.fl(b), 1e-300)


# ---------------------------------------------------------------------------------------------- item 1: the identity

def identity(path, nus=(3, 5, 7, 9, 11), J1=200):
    tab = Tab(path)
    ok = True
    print(f"identity of the exact list against the dump's Delta R_j (route3_tuned's exact recursion), 2 <= j <= {J1}, tables at 256 bits")
    print("| ν | max abs(ΔR − (near + dem + rest)) / abs(ΔR) | max abs(ΔR − (A + rest + list)) / abs(ΔR) | max abs(A) / abs(near lead) | "
          "near + dem + rest against R_{j+1} − R_j from x_ν, 0 ≤ j ≤ %d | |" % J1)
    print("|---|---|---|---|---|---|")
    for nu in nus:
        O = Order(tab, nu)
        rest = O.rest_all(from_i1=(MUT == "rest_i1"))
        w1 = w2 = wa = w3 = 0.0
        for j in range(1, J1 + 1):
            nr, dm, rs = O.near(j), O.dem(j), rest[j]
            tot1 = nr + dm + rs
            ln, ld = O.lead(j)
            if MUT == "drop_Ldem":
                ld = acb(0)
            ls = O.listsum(j, MUT)
            tot2 = ln + ld + rs + sum(ls.values(), acb(0))
            if j >= 2:
                dr = tab.dR[nu][j - 2]
                w1 = max(w1, relerr(tot1, dr))
                w2 = max(w2, relerr(tot2, dr))
            else:
                w2 = max(w2, relerr(tot2, tot1))
            wa = max(wa, RL.fl(ln + ld) / RL.fl(ln))
        # R_j from the table x_nu: exact increments at every j >= 0, including j = 0, 1
        def Rj(j):
            return (tab.x[nu][j] + sum((O.E[k] * tab.x[nu - k][j] for k in O.ks), acb(0))) / O.Tn[j]
        for j in range(0, J1 + 1):
            tot = O.near(j) + O.dem(j) + rest[j]
            w3 = max(w3, relerr(tot, Rj(j + 1) - Rj(j)))
        good = max(w1, w2, w3) <= 1e-30 and wa <= 1e-30
        ok &= good
        print(f"| {nu} | {w1:.2e} | {w2:.2e} | {wa:.2e} | {w3:.2e} | {'ok' if good else 'FAILS'} |")
    print("A_j is the sum of the near lead and the dem lead (exact q_m from e^P); it is 0 to rounding, so its ratio is rounding.")
    return ok


# ---------------------------------------------------------------------------------------------- items 2, 3, 4: the parts

def tseq(tab, N):
    """t_l = |T^1_l| and r_l = t_{l+1} / t_l as float64 arrays, l < N (cumulative logs; t_l leaves float64 near l = 170)"""
    return np.exp(tab.logt[:N]), tab.r[:N]


def bad(actual, bound):
    return actual > bound * (1 + 1e-9) + 1e-300


def head_terms(R, tab, O, nu, j, t, r, rho, sb, builds=None):
    """the bounds of near_j, dem_j, rest_j for any j >= 0: (H_X: peak X_m, B8, B8s, B9 per-j form, B7h; H_e: the L2e envelope's ladder)"""
    wf = tab.wf
    vs = {m: float(R["vs"][m]) for m in R["vs"]}
    Xm = {m: R["X"][m] for m in range(1, nu - 1, 2)}
    Gk = {k: float(R["G"][k]) for k in O.ks}
    gam = {k: float(R["gam"][k]) for k in O.ks}
    xi, (eps_, ghat, shat) = builds if builds is not None else R["builds"]["L2e"]
    hx, he = {"near": 0.0, "dem": 0.0, "rest": 0.0}, {"near": 0.0, "dem": 0.0, "rest": 0.0}
    cj = abs(cx(O.c(j)))
    Uj = sum(t[i - 1] * t[j - i] * (2 * (j - i) + 1) / (i * t[j + 1]) for i in range(2, j + 1))
    Vp = sum(t[i - 1] * t[j - i] / (i * t[j + 1]) for i in range(2, j + 1))
    Vj = sum(t[i - 1] * t[j + 1 - i] / (i * t[j + 1]) for i in range(2, j + 2))
    for k in O.ks:
        m = nu - k
        g1e, Ek = abs(cx(O.g1[k])), abs(cx(O.E[k]))
        hx["rest"] += rho[j + 1] * Gk[k] * (cj * (Xm[m] * (Uj + m * wf * Vp) + vs[m] * Vp) + Xm[m] * Vj)
        hx["near"] += rho[j + 1] * gam[k] * ((cj * ((2 * j - 1 + m * wf) * Xm[m] + vs[m]) / (r[j - 1] * r[j]) if j >= 1 else 0.0) + Xm[m] / r[j])
        hx["dem"] += Ek * Xm[m] * (rho[j + 1] + rho[j])
        he["near"] += rho[j + 1] * g1e * ((cj * shat[m][j - 1] / (r[j - 1] * r[j]) if j >= 1 else 0.0) + xi[m][j] / r[j])
        he["dem"] += Ek * (xi[m][j + 1] * rho[j + 1] + xi[m][j] * rho[j])
    he["rest"] = rho[j + 1] * sb[j] if j >= 1 else 0.0
    if MUT == "hsmall":
        hx = {k: v / 100 for k, v in hx.items()}
        he = {k: v / 100 for k, v in he.items()}
    return hx, he


def collect(R, tab, verbose=True):
    """per nu = 3..13: the end terms (exact, bounds, gates), the rest, the head (truth, H_X, H_e), in float64.  R is route3_late.analyze."""
    J, K = tab.J, tab.K
    t, r = tseq(tab, 2 * K + 4)[0], tab.r
    out, ok = {}, True
    wf = tab.wf
    for nu in range(3, K + 1, 2):
        d = R["nu"][nu]
        j0 = d["j0"]
        U, Ul = nu * d["Xpeak"], nu * d["Xlate"]
        O = Order(tab, nu)
        rest = O.rest_all()
        rho = d["rho"]
        rbar = rho[j0]
        mono = bool(np.all(np.diff(rho[j0:J + 2]) <= 1e-12 * rho[j0]))
        vs = {m: float(R["vs"][m]) for m in R["vs"]}
        # envelopes of the late form of the inputs, from l >= j0 - 1 (hypotheses 2 of the docstring)
        eps, dd, conv = {}, {}, {}
        for k in O.ks:
            m = nu - k
            dl = np.array([RL.fl(O.u(m, l) - O.q[m]) for l in range(J + 1)])
            df = np.array([RL.fl(O.u(m, l + 1) - O.u(m, l)) for l in range(J)])
            ll = np.arange(J + 1)
            e_all = (ll + 1) * dl
            d_all = (ll[:J] + 1) * (ll[:J] + 2) * df
            eps[m] = e_all[j0 - 1:].max() / (3 if MUT == "eps_small" else 1)
            dd[m] = d_all[j0 - 1:].max() / (3 if MUT == "d_small" else 1)
            conv[m] = 1.0 if m == 1 else min(e_all[j0 - 1:J // 2].max() / max(e_all[j0 - 1:].max(), 1e-300), d_all[j0 - 1:J // 2].max() / max(d_all[j0 - 1:].max(), 1e-300)) if J // 2 > j0 else 0.0
        # exact end terms and their bounds, j0 <= j <= J - 2
        names = ("N1M1", "N2", "N3", "N4", "M2", "M3")
        ex = {n: np.zeros(J + 1) for n in names}
        bd = {n: np.zeros(J + 1) for n in names}
        exlist = np.zeros(J + 1)
        exA = np.zeros(J + 1)
        gate = {n: (0.0, 0) for n in names}
        for j in range(j0, J - 1):
            ls = O.listsum(j)
            ex["N1M1"][j] = RL.fl(ls["N1"] + ls["M1"])
            for n in ("N2", "N3", "N4", "M2", "M3"):
                ex[n][j] = RL.fl(ls[n])
            tot = sum(ls.values(), acb(0))
            exlist[j] = RL.fl(tot)
            ln, ld = O.lead(j)
            exA[j] = RL.fl(ln + ld)
            vsv = {m: vs[m] / (20 if MUT == "var_small" else 1) for m in vs}
            for n_, v_ in O.bound_pieces(j, rbar, eps, dd, vsv).items():
                bd[n_][j] = v_
        jj = np.arange(j0, J - 1)
        floor = 1e-30 * ex["N1M1"]                                      # rounding of terms that vanish exactly (delta_1 = 0, Theta_1 = 0)
        planted = MUT == "plant"
        for n in names:
            v = ex[n].copy()
            if planted:
                for jp in (j0, j0 + 3, j0 + 10, j0 + 50, J - 3):
                    v[jp] = v[jp] + 3 * bd[n][jp]
            q = v[jj] / (bd[n][jj] + floor[jj])
            gate[n] = (q.max(), j0 + int(q.argmax()))
        Bsum = sum(bd[n] for n in names)
        # the sum of the exact list against the sum of the bounds
        sgate = (exlist[jj] / (Bsum[jj] + floor[jj])).max()
        c_end_b = (jj ** 2 * Bsum[jj]).max() / U
        c_end_t = (jj ** 2 * exlist[jj]).max() / U
        cpart_b = {n: (jj ** 2 * bd[n][jj]).max() / U for n in names}
        cpart_t = {n: (jj ** 2 * ex[n][jj]).max() / U for n in names}
        end_tail = (J - 2) ** 2 * Bsum[J - 2] / U
        probes = {}
        for jp in (1600, 6400, 25600, 102400, 409600, 1638400):
            vsv = {m: vs[m] / (20 if MUT == "var_small" else 1) for m in vs}
            probes[jp] = jp ** 2 * sum(O.bound_pieces(jp, rbar, eps, dd, vsv).values()) / U
        # rest (pointwise, j >= j0): truth, B9's L0, the ladder L2e
        b_rest_t = RL.stage(R, nu, "rest")
        c_rest_t = (jj ** 2 * b_rest_t[jj]).max() / U
        c_L0 = d["rho_bar"] * R["Lam"][nu] / U
        b_L2e = RL.stage(R, nu, "L2e")
        c_L2e = (jj ** 2 * b_L2e[jj]).max() / U
        b_tot = np.array([RL.fl(rest[j] + O.near(j) + O.dem(j)) if j < J else 0.0 for j in range(J)] + [0.0])
        c_whole_t = (jj ** 2 * b_tot[jj]).max() / U
        # the head j < j0
        h_parts = {"near": np.zeros(j0), "dem": np.zeros(j0), "rest": np.zeros(j0), "all": np.zeros(j0)}
        for j in range(j0):
            nr, dm, rs = O.near(j), O.dem(j), rest[j]
            h_parts["near"][j], h_parts["dem"][j], h_parts["rest"][j] = RL.fl(nr), RL.fl(dm), RL.fl(rs)
            h_parts["all"][j] = RL.fl(nr + dm + rs)
        Xm_ = R["X"]
        # H_X: B8, B8s, B9 per-j form, B7h, with the peak X_m (every lemma holds for every j; 10.12)
        hx = {"near": np.zeros(j0), "dem": np.zeros(j0), "rest": np.zeros(j0)}
        he = {"near": np.zeros(j0), "dem": np.zeros(j0), "rest": np.zeros(j0)}
        sb = R["M"].sbar(nu, R["builds"]["L2e"][0], R["builds"]["L2e"][1][1], R["builds"]["L2e"][1][2], 1, J)
        for j in range(j0):
            a_, b_ = head_terms(R, tab, O, nu, j, t, r, rho, sb)
            for p_ in hx:
                hx[p_][j], he[p_][j] = a_[p_], b_[p_]
        HL = {}
        for L1 in HEAD_L:
            xiL = {m: np.concatenate([np.abs(np.array(tab.u(m)))[:L1], np.full(J + 1 - L1, Xm_[m])]) for m in range(1, tab.K - 1, 2)} if True else None
            bL = R["M"].build(xiL, RL.eps_plain(R["M"], tab.K), tab.K)
            sbL = R["M"].sbar(nu, xiL, bL[1], bL[2], 1, J)
            tot_ = 0.0
            for j in range(j0):
                _, hL = head_terms(R, tab, O, nu, j, t, r, rho, sbL, builds=(xiL, bL))
                tot_ += sum(hL.values())
            HL[L1] = tot_
        hgate = {}
        for nm, hb in (("H_X", hx), ("H_e", he)):
            hgate[nm] = max((hb[p][j] and h_parts[p][j] / hb[p][j]) if hb[p][j] > 0 else (0 if h_parts[p][j] == 0 else 9e99)
                            for p in ("near", "dem", "rest") for j in range(j0))
        dem_bg = abs(cx(O.E[nu - 1])) * sum(RL.fl(O.rho(j + 1) - O.rho(j)) for j in range(j0))      # the background input's de-mixing: u_1 = -i exactly
        H_t = h_parts["all"].sum()
        H_X = sum(hx[p].sum() for p in hx)
        H_e = sum(he[p].sum() for p in he)
        # the tuned-head identity: sum_{j < J} DR_j = R_J / K - R_0 / K, and R_0 / K = x_{nu,0} + sum E x_{m,0}
        R0 = tab.x[nu][0] + sum((O.E[k] * tab.x[nu - k][0] for k in O.ks), acb(0))
        RJ = (tab.x[nu][J] + sum((O.E[k] * tab.x[nu - k][J] for k in O.ks), acb(0))) / O.Tn[J]
        out[nu] = {"j0": j0, "U": U, "Ulate": Ul, "rho_bar": rbar, "Xpeak": d["Xpeak"], "Xlate": d["Xlate"], "mono": mono, "Xpk1": R["X"].get(nu - 2, 1.0),
                   "eps_last": eps.get(nu - 2, 0.0), "d_last": dd.get(nu - 2, 0.0), "conv": conv, "gate": gate, "sgate": sgate,
                   "c_end_b": c_end_b, "c_end_t": c_end_t, "cpart_b": cpart_b, "cpart_t": cpart_t, "end_tail": end_tail, "probes": probes,
                   "c_rest_t": c_rest_t, "c_L0": c_L0, "c_L2e": c_L2e, "c_whole_t": c_whole_t,
                   "c_A": float(exA[jj].max()) * 0 + max(float((jj ** 2 * exA[jj]).max()), 0.0) / U,
                   "H_t": H_t, "dem_bg": dem_bg, "Enu1": abs(cx(O.E[nu - 1])), "H_X": H_X, "H_e": H_e, "H_L": HL, "hgate": hgate, "head_parts": {p: float(h_parts[p].sum()) for p in ("near", "dem", "rest")},
                   "head_all": [float(v) for v in h_parts["all"]],
                   "R0": RL.fl(R0), "RJ": RL.fl(RJ), "x0": RL.fl(tab.x[nu][0]), "xnu_lo": RL.fl(tab.x[nu - 2][0]) if nu > 3 else 1.0,
                   "Edem": RL.fl(sum((O.E[k] * tab.x[nu - k][0] for k in O.ks), acb(0)))}
        if verbose:
            print(f"  nu = {nu}: end terms and head done", flush=True)
    return out


def steps(cs, nus):
    """f(nu) = c(nu) / c(nu - 2)"""
    return {n: cs[n] / cs[n - 2] for n in nus if n - 2 in cs and cs[n - 2] > 0}


def slope(cs, lo=5):
    ns = [n for n in sorted(cs) if n >= lo and cs[n] > 0]
    return float(la.polyfit(np.array(ns, float), np.log([cs[n] for n in ns]), 1)[0])


def fmt(v):
    return f"{v:.4g}"


def read_steps(name, cs, nus=None, late=None):
    nus = sorted(n for n in cs if n >= 7) if nus is None else nus
    f = steps(cs, nus)
    good = all(v <= STEP_BAR for v in f.values())
    return good, f"{name}: " + ", ".join(f"{n}: {fmt(v)}" for n, v in f.items()) + f"; slope s = {slope(cs):.3f} (e^(2s) = {math.exp(2 * slope(cs)):.4g} per step); {'passes' if good else 'FAILS'} 4.36"


def bound_mode(path, C=None, R=None):
    if C is None:
        R = RL.analyze(path, verbose=False)
        C = collect(R, Tab(path))
    ok = True
    print("\nItem 2: the end terms for j >= j0 = max(2 nu, 10), in the unit of (H2'): U = nu Xbar_{nu-2}, Xbar the sup of |x_l| / |T^{nu-2}_l| (peak, at l = 0)")
    print("| ν | j0 | ρ̄ = abs(ρ_{j0}) | Xbar_{ν−2} | ε_{ν−2} | d_{ν−2} | ε, d settled (max over l < J/2 / max over l < J) | ρ monotone |\n|---|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        cv_ = min(c["conv"].values()) if c["conv"] else 1.0
        good = c["mono"] and (nu == 3 or cv_ >= 0.9 or MUT != "")
        ok &= good
        print(f"| {nu} | {c['j0']} | {fmt(c['rho_bar'])} | {fmt(c['Xpeak'])} | {fmt(c['eps_last'])} | {fmt(c['d_last'])} | {cv_:.3f} | {'yes' if c['mono'] else 'NO'}{'' if good else ' FLAG'} |")
    print("\nRule 3, the gate: worst exact abs(term) / bound over j0 <= j <= J - 2 (violation: above 1), at j")
    print("| ν | N1 + M1 | N2 | N3 | N4 | M2 | M3 | whole list / sum of bounds |\n|---|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        g = c["gate"]
        bad_ = any(bad(g[n][0], 1.0) for n in g) or bad(c["sgate"], 1.0)
        ok &= not bad_
        print(f"| {nu} | " + " | ".join(f"{g[n][0]:.3g} ({g[n][1]})" for n in ("N1M1", "N2", "N3", "N4", "M2", "M3")) + f" | {c['sgate']:.3g}{' VIOLATION' if bad_ else ''} |")
    print("\nThe constants of the end terms, in the unit of (H2'), max over j0 <= j <= J - 2 of j^2 (term) / (ν Xbar_{ν−2}): bound | exact")
    print("| ν | N1 + M1 | N2 | N3 | N4 | M2 | M3 | sum of bounds | exact list | bound / exact | scaled bound at j = J−2 / its max |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        cb, ct = c["cpart_b"], c["cpart_t"]
        print(f"| {nu} | " + " | ".join(f"{fmt(cb[n])} \\| {fmt(ct[n])}" for n in ("N1M1", "N2", "N3", "N4", "M2", "M3"))
              + f" | {fmt(c['c_end_b'])} | {fmt(c['c_end_t'])} | {fmt(c['c_end_b'] / c['c_end_t'])} | {fmt(c['end_tail'] / c['c_end_b'])} |")
    print("\nj > J (the named gap of rule 3): the bound's scaled value j^2 (sum of the six bounds) / U at j = 1600 ... 1.6e6, against its maximum over j0 <= j <= J - 2")
    print("| ν | max over table range | j = 1600 | 6400 | 25600 | 102400 | 409600 | 1638400 | sup (table and probes) / table max |\n|---|---|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        pr = c["probes"]
        sup = max([c["c_end_b"]] + list(pr.values()))
        print(f"| {nu} | {fmt(c['c_end_b'])} | " + " | ".join(fmt(pr[k]) for k in sorted(pr)) + f" | {sup / c['c_end_b']:.4f} |")
        c["c_end_b"] = sup
    cb = {nu: c["c_end_b"] for nu, c in C.items()}
    ct = {nu: c["c_end_t"] for nu, c in C.items()}
    print()
    g1_, l1 = read_steps("C^end bound, unit of (H2')", cb)
    g2_, l2 = read_steps("C^end exact, unit of (H2')", ct)
    print(l1)
    print(l2)
    cl = {nu: c["c_end_b"] * c["U"] / c["Ulate"] for nu, c in C.items()}
    print(read_steps("C^end bound, late unit (not (H2')'s)", cl)[1])
    return ok


def head_mode(path, C=None, R=None):
    if C is None:
        R = RL.analyze(path, verbose=False)
        C = collect(R, Tab(path))
    ok = True
    print("\nItem 3: the tuned head, sum over 0 <= j < j0 of abs(Delta R_j / K_nu), in the unit of (H2'): divided by U = nu Xbar_{nu-2}")
    print("| ν | j0 | truth / U | near | dem | rest (each / U) | H_X / U | H_e / U | H_X / truth | H_e / truth | worst exact / bound, H_X, H_e |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        hp = c["head_parts"]
        g = c["hgate"]
        bad_ = bad(g["H_X"], 1.0) or bad(g["H_e"], 1.0) or c["H_X"] < c["H_t"] or c["H_e"] < c["H_t"]
        ok &= not bad_
        print(f"| {nu} | {c['j0']} | {fmt(c['H_t'] / c['U'])} | {fmt(hp['near'] / c['U'])} | {fmt(hp['dem'] / c['U'])} | {fmt(hp['rest'] / c['U'])} | "
              f"{fmt(c['H_X'] / c['U'])} | {fmt(c['H_e'] / c['U'])} | {fmt(c['H_X'] / c['H_t'])} | {fmt(c['H_e'] / c['H_t'])} | {g['H_X']:.3g}, {g['H_e']:.3g}{' VIOLATION' if bad_ else ''} |")
    print()
    for nm, key in (("truth", "H_t"), ("H_X (the lemmas as they stand, peak X_m)", "H_X"), ("H_e (first 16 coefficients exact)", "H_e")):
        cs = {nu: c[key] / c["U"] for nu, c in C.items()}
        print(read_steps("head " + nm + ", unit of (H2')", cs)[1])
    print("\nThe peak against the tuned constant: X_{ν−2} = max_l abs(u_{ν−2}(l)) and Xbar_{ν−2} = abs(x_{ν−2,0})")
    print("| ν | X_{ν−2} (peak) | Xbar_{ν−2} | ratio |\n|---|---|---|---|")
    for nu, c in C.items():
        print(f"| {nu} | {fmt(c['Xpk1'])} | {fmt(c['Xpeak'])} | {fmt(c['Xpk1'] / c['Xpeak'])} |")
    print("\nHow many exact early coefficients make the peak envelope pass: H_L = the head bound with |u_m(l)| exact for l < L and the peak X_m for l >= L (ladder with exact weighted sums), / U")
    print("| ν | H_X (L = 0) / U | " + " | ".join(f"L = {L}" for L in HEAD_L) + " | truth / U |\n|---|---|" + "---|" * (len(HEAD_L) + 1))
    for nu, c in C.items():
        print(f"| {nu} | {fmt(c['H_X'] / c['U'])} | " + " | ".join(fmt(c["H_L"][L] / c["U"]) for L in HEAD_L) + f" | {fmt(c['H_t'] / c['U'])} |")
    for L in HEAD_L:
        print(read_steps(f"head H_L, L = {L}", {nu: c["H_L"][L] / c["U"] for nu, c in C.items()})[1])
    print("\nThe de-mixing of the background input alone (channel k = ν−1, m = 1, u_1 = −i exactly): head = abs(E_{ν−1}) sum_{j<j0} abs(ρ_{j+1} − ρ_j), against the whole head")
    print("| ν | abs(E_{ν−1}) | abs(E_{ν−1}) / Xbar_{ν−2} | that head / U | share of the whole head |\n|---|---|---|---|---|")
    for nu, c in C.items():
        print(f"| {nu} | {fmt(c['Enu1'])} | {fmt(c['Enu1'] / c['Xpeak'])} | {fmt(c['dem_bg'] / c['U'])} | {c['dem_bg'] / c['H_t']:.4f} |")
    print(read_steps("abs(E_{ν−1}) / Xbar_{ν−2}", {nu: c["Enu1"] / c["Xpeak"] for nu, c in C.items()})[1])
    print("\nThe tuned head identity (exact): sum_{j<J} Delta R_j / K = R_J / K - R_0 / K, with R_0 / K = x_{nu,0} + sum_m E_{nu-m} x_{m,0}; tuning makes R_J tiny")
    print("| ν | abs(R_0 / K) | abs(R_J / K) | abs(x_{ν,0}) | abs(sum E x_{m,0}) | abs(x_{ν,0}) / Xbar_{ν−2} | abs(sum E x_{m,0}) / Xbar_{ν−2} |\n|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        print(f"| {nu} | {fmt(c['R0'])} | {fmt(c['RJ'])} | {fmt(c['x0'])} | {fmt(c['Edem'])} | {c['x0'] / c['Xpeak']:.7f} | {fmt(c['Edem'] / c['Xpeak'])} |")
    return ok


def truth_mode(path, C=None, R=None):
    if C is None:
        R = RL.analyze(path, verbose=False)
        C = collect(R, Tab(path))
    print("\nItem 4: the actual maxima of j^2 abs(P_j) / U over j0 <= j <= J - 2 (J = 800), U = nu Xbar_{nu-2}: the unit of (H2')")
    print("| ν | rest | the list (end terms) | 1/j part A | whole increment | the list / whole | late unit: whole (U late = ν Xlate) |\n|---|---|---|---|---|---|---|")
    for nu, c in C.items():
        print(f"| {nu} | {fmt(c['c_rest_t'])} | {fmt(c['c_end_t'])} | {c['c_A']:.2e} | {fmt(c['c_whole_t'])} | {fmt(c['c_end_t'] / c['c_whole_t'])} | {fmt(c['c_whole_t'] * c['U'] / c['Ulate'])} |")
    print()
    for nm, key in (("rest", "c_rest_t"), ("list", "c_end_t"), ("whole", "c_whole_t")):
        print(read_steps(f"truth, {nm}, unit of (H2')", {nu: c[key] for nu, c in C.items()})[1])
    print(read_steps("truth, whole, late unit", {nu: c["c_whole_t"] * c["U"] / c["Ulate"] for nu, c in C.items()})[1])
    return True


def parts_table(C):
    """the rows of item 5: part, bound, truth, per-step factors; the Darboux sum in the unit of (H2')"""
    rows = []
    nus = sorted(C)
    def row(name, bkey, tkey, bfun=None, tfun=None):
        cb = {nu: (bfun(C[nu]) if bfun else C[nu][bkey]) for nu in nus}
        ct = {nu: (tfun(C[nu]) if tfun else C[nu][tkey]) for nu in nus}
        return {"part": name, "bound": cb, "truth": ct, "sb": steps(cb, tuple(range(5, nus[-1] + 1, 2))), "st": steps(ct, tuple(range(5, nus[-1] + 1, 2)))}
    rows.append(row("1/j part A_j (j >= j0)", None, None, lambda c: 0.0, lambda c: max(c["c_A"], 1e-300)))
    rows.append(row("rest, B9 (L0)", "c_L0", "c_rest_t"))
    rows.append(row("rest, ladder L2e", "c_L2e", "c_rest_t"))
    rows.append(row("end list N1..M3", "c_end_b", "c_end_t"))
    rows.append(row("head sum, H_X (lemmas as they stand)", None, None, lambda c: c["H_X"] / c["U"], lambda c: c["H_t"] / c["U"]))
    rows.append(row("head sum, H_3 (first 3 coefficients exact, peak beyond)", None, None, lambda c: c["H_L"][3] / c["U"], lambda c: c["H_t"] / c["U"]))
    rows.append(row("head sum, H_e (first 16 exact, two-part tail)", None, None, lambda c: c["H_e"] / c["U"], lambda c: c["H_t"] / c["U"]))
    # the Darboux sum of the whole increment: head + (rest + list) / (j0 - 1), unit of (H2')
    rows.append(row("whole sum, B9 + end + H_X", None, None,
                    lambda c: c["H_X"] / c["U"] + (c["c_L0"] + c["c_end_b"]) / (c["j0"] - 1),
                    lambda c: c["H_t"] / c["U"] + c["c_whole_t"] / (c["j0"] - 1)))
    rows.append(row("whole sum, B9 + end + H_3", None, None,
                    lambda c: c["H_L"][3] / c["U"] + (c["c_L0"] + c["c_end_b"]) / (c["j0"] - 1),
                    lambda c: c["H_t"] / c["U"] + c["c_whole_t"] / (c["j0"] - 1)))
    return rows


def verdict_mode(path, C=None, R=None):
    if C is None:
        R = RL.analyze(path, verbose=False)
        C = collect(R, Tab(path))
    rows = parts_table(C)
    ok = True
    print("\nItem 5. Each part of C_2(nu) in the unit of (H2'): U = nu Xbar_{nu-2}; pointwise parts are max over j >= j0 of j^2 abs(P_j) / U, heads and whole sums are sums / U.")
    print("Per-step factors c(nu)/c(nu-2) against 4.36 = e^(2 x 0.736). ν = 5 steps from ν = 3 (no tuned input) are printed; the pass columns read ν >= 7.")
    cols = [n for n in sorted(C) if n >= 5]
    print("| part | " + " | ".join(f"ν = {n}" for n in cols) + " | factors of the bound, ν = " + " / ".join(map(str, cols)) + " | factors of the truth | bound passes | truth passes |")
    print("|---|" + "---|" * (len(cols) + 4))
    for r in rows:
        bp = all(v <= STEP_BAR for n, v in r["sb"].items() if n >= 7)
        tp = all(v <= STEP_BAR for n, v in r["st"].items() if n >= 7) or r["part"].startswith("1/j")
        f = lambda d: " / ".join(f"{d[n]:.3g}" if n in d else "—" for n in cols)
        print(f"| {r['part']} | " + " | ".join(f"{r['bound'][n]:.3g} \\| {r['truth'][n]:.3g}" for n in cols) + f" | {f(r['sb'])} | {f(r['st'])} | {'yes' if bp else 'NO'} | {'yes' if tp else 'NO'} |")
    csvp = next((a[6:] for a in sys.argv if a.startswith("--csv=")), None)
    if csvp:
        with open(csvp, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["part", "nu", "bound", "truth", "bound_per_step", "truth_per_step"])
            for r in rows:
                for n in sorted(C):
                    w.writerow([r["part"], n] + [f"{r[k][n]:.6e}" if n in r[k] else "" for k in ("bound", "truth", "sb", "st")])
    # the induction numbers of the conjecture
    print("\nThe closure of an induction in ν (conjecture of 10.12.5): x_{ν,0} = -sum_m E_{ν-m} x_{m,0} - sum_j Delta R_j / K_ν, so θ_ν = abs(x_{ν,0}) / Xbar_{ν−2} <= abs(sum E x)/Xbar + S_ν/Xbar")
    print("| ν | θ_ν measured | abs(sum E x_{m,0}) / Xbar | S_ν / Xbar, exact sum of abs(ΔR_j) (head + j >= j0, j < J) | bound of S_ν / Xbar (B9 + end + H_3) |\n|---|---|---|---|---|")
    for nu, c in C.items():
        Sx = rows[-1]["truth"][nu] * nu
        Sb = rows[-1]["bound"][nu] * nu
        print(f"| {nu} | {fmt(c['x0'] / c['Xpeak'])} | {fmt(c['Edem'] / c['Xpeak'])} | {fmt(Sx)} | {fmt(Sb)} |")
    return ok


def lemmas(path):
    R = RL.analyze(path, verbose=False)
    tab = Tab(path)
    t, r = tseq(tab, 2 * tab.K + 4)[0], tab.r
    ok = True
    print("Small numbers for the hand inequalities of 10.12 (nu = 3, 5; j = 1, 5, 10). 'exact' <= 'bound' is the direction of every row.")
    print("| ν | j | abs(ρ_j) | abs(ρ_{j+1}) (<= abs(ρ_j), B2(i)) | abs(near_j) | H_X near | H_e near | abs(dem_j) | H_X dem | H_e dem | abs(rest_j) | H_X rest | H_e rest | abs(ΔR − (near+dem+rest)) |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for nu in (3, 5):
        O = Order(tab, nu)
        rho = R["nu"][nu]["rho"]
        rest = O.rest_all()
        sb = R["M"].sbar(nu, R["builds"]["L2e"][0], R["builds"]["L2e"][1][1], R["builds"]["L2e"][1][2], 1, tab.J)
        for j in (1, 5, 10):
            hx, he = head_terms(R, tab, O, nu, j, t, r, rho, sb)
            nr, dm, rs = RL.fl(O.near(j)), RL.fl(O.dem(j)), RL.fl(rest[j])
            good = (rho[j + 1] <= rho[j]) and nr <= hx["near"] and nr <= he["near"] and dm <= hx["dem"] and dm <= he["dem"] and rs <= hx["rest"] * (1 + 1e-9) and rs <= he["rest"] * (1 + 1e-9)
            idn = RL.fl(tab.dR[nu][j - 2] - (O.near(j) + O.dem(j) + rest[j])) if j >= 2 else None
            ok &= good
            print(f"| {nu} | {j} | {rho[j]:.4g} | {rho[j + 1]:.4g} | {nr:.4g} | {hx['near']:.4g} | {he['near']:.4g} | {dm:.4g} | {hx['dem']:.4g} | {he['dem']:.4g} | {rs:.4g} | {hx['rest']:.4g} | {he['rest']:.4g} | {'n/a (j = 1 is not in the dump)' if idn is None else format(idn, '.1e')}{'' if good else ' VIOLATION'} |")
    print("\nThe end pieces at j = j0 = 10 (the first j of the range), nu = 3, 5: exact abs(term) <= bound of rule 3 (L5), with eps, d measured for l >= j0 - 1 and varsigma of B8s")
    print("| ν | term | exact | bound | exact <= bound |\n|---|---|---|---|---|")
    J = tab.J
    vs = {m: float(R["vs"][m]) for m in R["vs"]}
    for nu in (3, 5):
        O = Order(tab, nu)
        j0 = 10
        eps, dd = {}, {}
        for k in O.ks:
            m = nu - k
            eps[m] = max((l + 1) * RL.fl(O.u(m, l) - O.q[m]) for l in range(j0 - 1, J + 1))
            dd[m] = max((l + 1) * (l + 2) * RL.fl(O.u(m, l + 1) - O.u(m, l)) for l in range(j0 - 1, J))
        rbar = abs(cx(O.rho(j0)))
        bp = O.bound_pieces(j0, rbar, eps, dd, vs)
        ls = O.listsum(j0)
        exv = {"N1M1": RL.fl(ls["N1"] + ls["M1"]), **{n: RL.fl(ls[n]) for n in ("N2", "N3", "N4", "M2", "M3")}}
        for n in ("N1M1", "N2", "N3", "N4", "M2", "M3"):
            good = exv[n] <= bp[n] * (1 + 1e-9) + 1e-30 * exv["N1M1"]
            ok &= good
            print(f"| {nu} | {n} | {exv[n]:.4g} | {bp[n]:.4g} | {'yes' if good else 'VIOLATION'} |")
        tot = RL.fl(sum(ls.values(), acb(0)))
        print(f"| {nu} | sum | {tot:.4g} | {sum(bp.values()):.4g} | {'yes' if tot <= sum(bp.values()) * (1 + 1e-9) + 1e-30 * exv['N1M1'] else 'VIOLATION'} |")
    print("\nProposition D (envelopes of the inputs from the increments below, 10.12.4): for odd m = 3..11, with B_m = max over i >= j0(m) of i^2 abs(ΔR^{(m)}_i/K) / abs(ρ^{(m)}_i) (measured),")
    print("  eps_m <= sum_m' abs(E_{m-m'}) eps_m' + B_m (j0+1)/(j0-1)  and  d_m <= sum_m' abs(E_{m-m'}) d_m' + B_m sup_l (l+1)(l+2) [abs(a^m_l/a^1_l)/l^2 + abs(a^m_l/a^1_l - 1)/(l-1)],  l >= j0(m); eps, d measured for l >= j0(m) below J")
    print("| m | j0(m) | B_m | eps_m (measured) | bound | d_m (measured) | bound |\n|---|---|---|---|---|---|---|")
    J = tab.J
    epsd, dd_ = {1: 0.0}, {1: 0.0}
    for m in range(3, tab.K, 2):
        O = Order(tab, m)
        j0 = max(2 * m, 10)
        rho = [RL.fl(O.rho(i)) for i in range(J + 1)]
        Bm = max(i * i * RL.fl(tab.dR[m][i - 2]) / rho[i] for i in range(j0, J))
        dl = [RL.fl(O.u(m, l) - O.q[m]) for l in range(J + 1)]
        df = [RL.fl(O.u(m, l + 1) - O.u(m, l)) for l in range(J)]
        epsd[m] = max((l + 1) * dl[l] for l in range(j0, J + 1))
        dd_[m] = max((l + 1) * (l + 2) * df[l] for l in range(j0, J))
        Es = {k: abs(cx(O.E[k])) for k in O.ks}
        be = sum(Es[m - mm] * epsd[mm] for mm in range(1, m, 2) if m - mm in Es) + Bm * (j0 + 1) / (j0 - 1)
        gl = max((l + 1) * (l + 2) * (abs(cx(O.a(m, l) / O.a(1, l))) / l ** 2 + abs(cx(O.a(m, l) / O.a(1, l) - 1)) / (l - 1)) for l in range(j0, 5000))
        bd_ = sum(Es[m - mm] * dd_[mm] for mm in range(1, m, 2) if m - mm in Es) + Bm * gl
        good = epsd[m] <= be * (1 + 1e-9) and dd_[m] <= bd_ * (1 + 1e-9)
        ok &= good
        print(f"| {m} | {j0} | {Bm:.4g} | {epsd[m]:.4g} | {be:.4g} | {dd_[m]:.4g} | {bd_:.4g}{'' if good else ' VIOLATION'} |")

    print("\nThe forward recursion of the tuned table, x_{nu,j+1} = a^nu_j x_{nu,j} - b_j with b_j = -T_{j+1}(near_j + rest_j) (B7's proof; no de-mixing in it): relative defect abs(x_{j+1} - a x_j + b_j)/abs(x_{j+1})")
    print("| ν | j = 0 | 1 | 2 | 5 | 10 | abs(a^ν_0), abs(a^ν_1) |\n|---|---|---|---|---|---|---|")
    for nu in (3, 5, 7, 9):
        O = Order(tab, nu)
        rest = O.rest_all()
        row = []
        for j in (0, 1, 2, 5, 10):
            bj = -O.Tn[j + 1] * (O.near(j) + rest[j])
            d = tab.x[nu][j + 1] - O.a(nu, j) * tab.x[nu][j] + bj
            row.append(RL.fl(d) / RL.fl(tab.x[nu][j + 1]))
        ok &= max(row) <= 1e-30
        print(f"| {nu} | " + " | ".join(f"{v:.2e}" for v in row) + f" | {RL.fl(O.a(nu, 0)):.4g}, {RL.fl(O.a(nu, 1)):.4g} |")
    print("\nThe tuning identity Σ_{j<J} ΔR_j/K + R_0/K = R_J/K (telescoping, exact), nu = 3, 5:")
    for nu in (3, 5):
        O = Order(tab, nu)
        rest = O.rest_all()
        S = sum((O.near(j) + O.dem(j) + rest[j] for j in range(tab.J)), acb(0))
        R0 = tab.x[nu][0] + sum((O.E[k] * tab.x[nu - k][0] for k in O.ks), acb(0))
        RJ = (tab.x[nu][tab.J] + sum((O.E[k] * tab.x[nu - k][tab.J] for k in O.ks), acb(0))) / O.Tn[tab.J]
        d = RL.fl(S + R0 - RJ)
        print(f"  nu = {nu}: abs(sum DR + R_0 - R_J) = {d:.2e} (R_0 = {RL.fl(R0):.4g}, R_J = {RL.fl(RJ):.2e})")
        ok &= d < 1e-40
    return ok


def reader(raw, nus, nonu=False):
    """raw: nu -> sup j^2 abs(P_j) / Xbar; divide by nu to get the constant in the unit of (H2')"""
    cs = {n: raw[n] / (1 if nonu else n) for n in nus}
    return steps(cs, nus[1:])


def planted():
    nus = [3, 5, 7, 9, 11, 13]
    ok = True
    print("planted per-step factors, read back through the unit (data = c(nu) nu): each must read as planted and classify against 4.36")
    for R_, want in ((3.0, True), (6.0, False), (1.0, True), (4.35, True), (4.37, False), (0.01, True)):
        raw = {n: R_ ** ((n - 3) / 2) * n for n in nus}
        f = reader(raw, nus, nonu=(MUT == "nonu"))
        good = all(abs(v - R_) <= 1e-9 * R_ for v in f.values()) and all((v <= STEP_BAR) == want for v in f.values())
        ok &= good
        print(f"  planted R = {R_}: read {', '.join(f'{v:.4g}' for v in f.values())}; {'passes' if all(v <= STEP_BAR for v in f.values()) else 'fails'} 4.36: {'as planted' if good else 'MISREAD'}")
    return ok


def main():
    arg = lambda f: sys.argv[sys.argv.index(f) + 1]
    if "--dump" in sys.argv:
        i = sys.argv.index("--dump")
        return run_dump(int(sys.argv[i + 2]), int(sys.argv[i + 3]), sys.argv[i + 1])
    if "--identity" in sys.argv:
        return identity(arg("--identity"))
    if "--planted" in sys.argv:
        return planted()
    if "--lemmas" in sys.argv:
        return lemmas(arg("--lemmas"))
    for flag, fn in (("--bound", bound_mode), ("--head", head_mode), ("--truth", truth_mode), ("--verdict", verdict_mode)):
        if flag in sys.argv:
            return fn(arg(flag))
    if "--all" in sys.argv:
        path = arg("--all")
        R = RL.analyze(path, verbose=False)
        C = collect(R, Tab(path))
        ok = True
        for fn in (bound_mode, head_mode, truth_mode, verdict_mode):
            ok &= bool(fn(path, C) if fn is bound_mode else fn(path, C, R))
        return ok
    raise SystemExit(__doc__)


if __name__ == "__main__":
    good = main()
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
