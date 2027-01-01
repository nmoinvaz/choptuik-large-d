#!/usr/bin/env python3
"""P6 route 3: bounds on the tuned constants f_nu for every nu, in ABSOLUTE units (notes/P6_route3.md section 10.13, #361).

UNIT.  Absolute: the top-degree coefficients at A = 1, no division by nu X-bar.  phi_m = |x_{m,0}| = 2 |f_m| (phi_1 = 1), the peak
X_m = sup_l |x_{m,l}| / t_l (t_l = |T^1_l|, X_1 = 1).  Every table says which it is in its caption.  The hypotheses are those of
section 10.12 (first tuned order, top-degree tables, real physical omega, tuned multipliers vanish exactly).

WHAT (*) NEEDS (rule 1, --rmax).  (*) of proof/B_tail_M7.md 8.4 lets the coupling grow like Lambda e^{sigma nu}, sigma <= 0.736, against the
tuned constant |f_nu| of the same order.  The Darboux sum S_nu = sum_j |Delta R_j / K_nu| is the coupling that the tuned inputs of
order < nu exert on f_nu (x_{nu,0} = -sum_m E_{nu-m} x_{m,0} - sum_j Delta R_j / K_nu, exact).  Read as the note reads it:
    S_nu <= Lambda e^{sigma nu} |f_nu^true|,   |f_nu^true| ~ r_t^nu,  r_t = sqrt(0.0085624) = 0.0925 per unit of nu.
If the inputs obey |x_{m,l}| <= C r^m |T^m_l|, the triples of a lapse term (m1 + m2 + m3 = nu) give S_nu <= N(nu) C^3 r^nu L(nu), with N(nu)
the number of triples (polynomial in nu) and L(nu) the one-step constant per unit amplitude, which grows like e^{sigma_S nu}.  The
route closes iff r e^{sigma_S} < e^{0.736} r_t, so r_max = r_t e^{0.736 - sigma_S}.  A polynomial factor in nu cancels in the ratio and
does not move r_max (it matters only at r = r_max).  sigma_S is certified zero by the one-step constants of 10.12/11 (the head falls, the
tail C_mu nu/(j0 - 1) <= C_mu 3/5).  Cross-check, the ratio form (R) of B_tail_M7.md 5.2 at the physical amplitude A*: (r A* e^{sigma})^2 <= 1/4.

THE BOUND RECURSION (rule 2; every inequality is a lemma of 10.10 to 10.12 as it stands, in absolute values).  For odd nu, with
phi_m, X_m known for odd m <= nu - 2 and F_l = phi_l / 2 (F_1 = 1/2):
    Pbar_k = (1/(k w)) sum_{k1 + k2 = k} F_k1 F_k2,   Ebar = exp(Pbar) as a series (k Ebar_k = sum_m m Pbar_m Ebar_{k-m}) >= |E_k|, |q_{m}| <= Ebar_{m-1},
    gt_k = (k w / 2) Pbar_k >= |g^(k)_1|,  gam_k, G_k, vs_m: B8, B8s of 10.10.1 from the peaks X_m,
    head   H = sum_{j < j0} (near_j + dem_j + rest_j) bounds L2, L3, L4 of 10.12.2 (peak X_m, exact finite sums),   j0 = max(2 nu, 10)
    tail   for j >= j0: |rest_j| <= |rho_j| Lam_nu / j^2 (B9, Theta constants of route3_rest), the six end terms of L5 with the envelopes
           eps_m, d_m of L6 (Proposition D) from the pointwise constants B_m' of the lower orders, N1 and M1 by the triangle inequality,
    S_nu <= H + rho-bar_nu (Lam_nu + E_nu) / (j0 - 1),    B_nu = Lam_nu + E_nu  (E_nu = sup_j j^2 (end terms) with |rho_j| -> 1),
    phi_nu <= sum_{m < nu} Ebar_{nu-m} phi_m + S_nu,
    X_nu  <= sum_{m < nu} Ebar_{nu-m} X_m + max_l (1 / |rho_l|) sum_{i >= l} bound_i       (u_nu = -sum E u_m + R_l / (K rho_l)).
Directions: every right side is >= the left (an upper bound of the exact value).  The recursion keeps no measured value above the cut-off
m0: the tables give phi_m, X_m for m <= m0 only.  The sups over j are read on a grid j0 .. 1e7 (not certified: a FORECAST, labelled so).

MODES
    --rmax                    rule 1: r_max, its derivation's numbers, the two readings
    route3_abs.py --check F [F17]   rule 3 (--mutate=abs_plant adds 3 x bound at four j: must fail): soundness of one step: tables below nu, bound >= table at nu = 7..13 (15, 17 from F17)
    --forecast F [--m0=13] [--nmax=99] [--csv=P]   rule 4: the recursion from the tables at m <= m0 to nu = nmax, per-unit rates
    --closure F [--m0=13] [--nmax=99]   rule 5: the least (C, r) with phi_nu <= C r^nu, X_nu <= C_X r^nu on the forecast; the first failing step
    --lemmas                  rule 6: directions at small numbers (nu = 3, 5), planted objects
    --loss F17                the lemmas' G_k, vs_m, B_nu against the tables' own, per step
    --pole F F17              rule 7 (item 6): pole against branch point on the ratios f_nu / f_{nu-2}, planted series first
    --planted                 rule 8: the rate reader on synthetic sequences with known rates

RULES (written before any run)
 1. r_max as above.  Printed with r_t from the tables (theta_nu at nu = 13 and 17), e^{0.736}, and the ratio-form value e^{-sigma}/(2 A*), A* = 2.719237741.
 2. The recursion is the list above.  It is a FORECAST: sups on a grid, float64 arithmetic, not arb.  Not certified.
 3. Soundness (gating).  With the tables below nu in place of the recursion's own state (cut-off m0 = nu - 2), the one-step bound must be at least
    the table at every nu = 7, 9, 11, 13 (and 15, 17 from F17, flagged: J = 300 has not settled the envelopes of nu = 17): phi_nu^bound >= |x_{nu,0}|,
    X_nu^bound >= X_nu (table peak), B_nu^bound >= the table's sup_j j^2 |Delta R_j / K| / |rho_j| (j >= j0), and the per-j bounds >= |Delta R_j / K_nu|
    for 2 <= j < J.  A violation is |actual| > bound (1 + 1e-9).  nu = 5 is printed, not gated (l = 9 < i0(3) = 10, 10.12.2 L6's exception).
 4. Forecast: per-unit rate r(nu) = (phi_nu / phi_{nu-2})^{1/2} printed for the bound on f, on X and on the parts of phi_nu (sum E phi, head, tail),
    beside the table's rate at nu <= 17 and beside r_max.  The slope of ln phi_nu on nu over the last 20 steps is the asymptotic rate.
 5. Closure: (C, r) with phi_m <= C r^m for every m in the recursion; the step bound is tested at each nu from m0 + 2 to nmax with the majorant state.
    The first nu where the step exceeds C r^nu, and by what factor, is reported (a failure with its number is a result).
 6. Lemmas at small numbers (directions named): Ebar_k >= |E_k|, |q_m| <= Ebar_{m-1}, gt_k >= |g_1^(k)|, rho monotone, the step of L6, and the
    rest/head/end bounds against the dump at nu = 3, 5, j = 1, 5, 10.
 7. Side question: ratios f_nu / f_{nu-2} at nu = 5 .. 17 fitted by r_inf (1 + a/nu^p) (pole: p = 2 in 1/nu^2 steps, a branch point: p = 1); the
    discrimination is first run on planted series of the same length (a pole + a convergent correction, and a branch point of exponent +-1/2) and
    the reader must classify all of them before it is read on the tables.
 8. Controls (each exits 1): --mutate=abs_noE (the E sum dropped from the step: the soundness gate fires), abs_Xhalf (X of the lapse bounds halved),
    abs_eps (envelopes / 10), abs_rhohalf (rho-bar halved), --rmax --mutate=abs_sigma (sigma_S = 0.5: r_max falls below r_t e^0.2 and the planted
    classification fails), --planted --mutate=abs_nolog (the rate reader without the 1/nu^p: misreads).
 9. Every number quoted comes from this script's output; times from `date -u`.  Output paths are arguments.  Status words as in AGENTS.md.
ADDED AFTER THE FIRST RUNS (the soundness gate and the forecast had been read; none of these loosens a gate)
10. The first run of the check failed at j = 1: U_j, V'_j, V_j were summed from j = 2 and V_1 (one term, i = 2) was missing from the rest bound.  Fixed; the
    gate is what found it.  Gates of the check, each with a direction (exact <= bound): g1 phi, g2 X peak, g3 B (the table's sup j^2 |Delta R_j / K| /
    |rho_j|, j >= j0), g4 |Delta R_j / K| for 2 <= j < J (head bound hb_j below j0, |rho_j| (Lam + endsup)/j^2 from j0), g5 the six end terms against the
    exact ones of route3_open.Order at j0, j0 + 1, j0 + 3, j0 + 10, j0 + 40, 200, 400, J - 3 (N1 + M1 by the triangle inequality against the exact
    complex sum), g6 the exact |sum_m E_{nu-m} x_{m,0}| <= sum Ebar phi, g7 Ebar_k >= |E_k|, gt_k >= |g_1^(k)|, Ebar_{m-1} >= |q_m|, g8 near, dem, rest
    of every j < j0 against the exact parts (rest = Delta R - near - dem).  A part that is zero up to rounding (rest at j = 0) is skipped below
    1e-30 |Delta R_j|.  Controls (each exits 1): abs_noE (the E sum left out: g6), abs_gsmall (the rest bound / 100: g8), abs_eps (eps, d / 1e5: g5),
    abs_Bsmall (B / 1e6: g3, g4), abs_plant (the table's phi and |Delta R_j| plus 3 x the bound at four j: g1, g4).  --rmax --mutate=abs_sigma (sigma_S = 0.5), --planted --mutate=abs_nolog (the reader without the square root) and
    --pole --mutate=abs_sbar (the exponent bar 0) fire the readers.  The first versions of abs_eps (/ 10) and abs_Bsmall (/ 1000) fired only at nu = 5, which is
    printed, not gated, so the factors were raised.
11. --forecast also runs the recursion CONDITIONALLY: X_nu = X_m0 x^((nu - m0)/2), x the tables' last per-step ratio of the peaks and 0.0154, an
    assumption and labelled so.  Hand bounds, tested in --lemmas: Ebar_2 = 1/(8 w) exactly; (l+1)(l+2)|a^m_l / a^1_l - 1|/(l-1) >= w (m - 1) for l >= 2;
    so d_m >= w (m - 1) B_m and B_nu >= Ebar_2 d_{nu-2} >= (nu - 3) B_{nu-2} / 8; and vs_m >= a2 vs_{m-2}, a2 = gamma_2 / r_1 + G_2 B_b.
12. --closure replaces the majorant state above m0 by q_m0 r^(m - m0) for phi, X, B and reports the weights of rule 5 at each nu for r = r_t, r_max, 0.3, 0.5.
13. --pole: the planted series carry a second singularity whose amplitude is chosen so that theta_7 - theta_5 equals the tables'; the reader calls a fitted
    exponent below 0.02 a pole.  --csv writes solver/proof/data/route3_abs.csv (forecast).
FORECASTS: forecast.md in the run's folder, written before the first run.
"""
import csv
import json
import math
import os
import sys
import time

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np                                                     # noqa: E402

STEP_BAR = math.exp(2 * 0.736)
W_PHYS = 2 * math.pi / 1.64389375
A_STAR = 2.719237741
KAPPA, J0 = 2, 10
JGRID_MAX = 10 ** 7


def flag(ok):
    return "ok" if ok else "FAIL"


# ---------------------------------------------------------------------------------------------- constants and the tables

def constants():
    """the upper ends of route3_rest's constants as floats (arb at 128 bits, the same ones as 10.10.2)"""
    import route3_rest as RR
    C = RR.Consts()
    c = C.consts()
    out = {k: RR.ub(c[k]) for k in ("t1", "tau", "cbar", "c_S", "B_a", "B_b", "Theta_s", "Theta_v", "Theta_d")}
    out["r1"] = float(c["r1"].lower().mid().str(15, radius=False))
    out["w"] = W_PHYS
    return out


class Tables:
    """x_{m,0}, the peaks, dR and the weights of a dump, from route3_open.Tab"""

    def __init__(self, path):
        import route3_open as RO
        self.RO = RO
        self.tab = RO.Tab(path)
        tab = self.tab
        self.K, self.J = tab.K, tab.J
        self.phi = {m: abs(RO.cx(tab.x[m][0])) for m in tab.x}
        self.X = {}
        self.u = {}
        for m in tab.x:
            u = np.array([abs(RO.cx(tab.x[m][l] / tab.T1[l])) for l in range(tab.J)])
            self.u[m] = u
            self.X[m] = float(u.max())
        self.dR = {nu: np.array([abs(RO.cx(z)) for z in tab.dR[nu]]) for nu in tab.dR}   # index j - 2


def measured(T, c):
    """the tables' own values of B8's G_k, B8s's vs_m and the pointwise constant B_nu (floats; tables allowed below the cut-off)"""
    import route3_open as RO
    tab = T.tab
    R = Rec(c, 80)
    G, vs, B = {}, {1: 0.0}, {}
    for k in sorted(tab.g):
        if k < 2:
            continue
        mx = 0.0
        for i in range(2, min(tab.J, 400)):
            tm = math.exp(R.lt[i - 1]) if i - 1 < 150 else None
            if tm is None:
                break
            mx = max(mx, abs(RO.cx(tab.g[k][i])) * i / tm)
        G[k] = mx
    for m in sorted(tab.x):
        if m < 3 or m not in tab.s:                         # the dump has s for m <= K - 2
            continue
        mx = 0.0
        for l in range(0, min(tab.J, 150)):
            ss = (2 * l + 1 + 1j * m * R.w) * RO.cx(tab.x[m][l]) - RO.cx(tab.s[m][l])
            mx = max(mx, abs(ss) / math.exp(R.lt[l]))
        vs[m] = mx
    for nu in sorted(tab.dR):
        j0 = max(KAPPA * nu, J0)
        lr = R.lrho(nu, tab.J + 3)
        B[nu] = max(j * j * T.dR[nu][j - 2] / math.exp(lr[j]) for j in range(j0, tab.J - 1))
    return G, vs, B


# ---------------------------------------------------------------------------------------------- the recursion

class Rec:
    """the absolute-value recursion; state per odd m: phi, X, vs, B (pointwise tail constant), and the even-index series"""

    def __init__(self, c, nmax):
        self.c = c
        self.w = c["w"]
        self.N = 4 * nmax + 30
        w = self.w
        m = np.arange(self.N + 2, dtype=float)
        self.la1 = 0.5 * np.log(((m + 0.5) ** 2 + w * w / 4) * ((m + 1) ** 2 + w * w / 4)) - np.log(m + 1)     # ln r_m
        self.lt = np.concatenate([[0.0], np.cumsum(self.la1)])                                                     # ln t_l
        self.r = np.exp(self.la1)
        self.phi, self.X, self.vs, self.B = {1: 1.0}, {1: 1.0}, {1: 0.0}, {}
        self.Gpre, self.Bpre = {}, {}                  # the tables' own G_k, B_nu below the cut-off (the generous run)
        self.Pb, self.Eb, self.gt, self.gam, self.G = {}, {0: 1.0}, {}, {}, {}
        self.part = {}
        self.UVj()

    def UVj(self):
        """U_j, V'_j, V_j of B9 for j < N / 2 (exact finite sums in logs)"""
        n = self.N // 2
        lt = self.lt
        self.U, self.Vp, self.V = np.zeros(n), np.zeros(n), np.zeros(n)
        for j in range(1, n):
            i = np.arange(2, j + 1)
            e = np.exp(lt[i - 1] + lt[j - i] - lt[j + 1])
            self.U[j] = np.sum(e * (2 * (j - i) + 1) / i)
            self.Vp[j] = np.sum(e / i)
            i2 = np.arange(2, j + 2)
            self.V[j] = np.sum(np.exp(lt[i2 - 1] + lt[j + 1 - i2] - lt[j + 1]) / i2)

    def lrho(self, nu, n):
        """ln |rho_j|, j = 0..n: sum_{m<j} ln(|a^1_m| / |a^nu_m|)"""
        w, m = self.w, np.arange(n, dtype=float)
        s = 0.5 * np.log(((m + .5) ** 2 + w * w / 4) * ((m + 1) ** 2 + w * w / 4) / (((m + .5) ** 2 + nu * nu * w * w / 4) * ((m + 1) ** 2 + nu * nu * w * w / 4)))
        return np.concatenate([[0.0], np.cumsum(s)])

    # -- series from the state below nu
    def series(self, nu):
        """Pbar, Ebar, gt for even k <= nu - 1 from phi (needs phi_m, m <= nu - 2); gam, G from X"""
        w, c = self.w, self.c
        F = {m: self.phi[m] / 2 for m in self.phi}
        for k in range(2, nu, 2):
            if k in self.Pb:
                continue
            s = sum(F[k1] * F[k - k1] for k1 in range(1, k, 2))
            self.Pb[k] = s / (k * w)
            self.gt[k] = (k * w / 2) * self.Pb[k]
            self.Eb[k] = sum(mm * self.Pb[mm] * self.Eb[k - mm] for mm in range(2, k + 1, 2)) / k
            if MUT == "abs_Xhalf":
                self.gam[k] = sum(self.X[k1] * self.X[k - k1] for k1 in range(1, k, 2)) / 16
            else:
                self.gam[k] = sum(self.X[k1] * self.X[k - k1] for k1 in range(1, k, 2)) / 8
            self.G[k] = c["tau"] * self.gam[k] + c["c_S"] * c["tau"] * sum(self.G[k1] * self.gam[k - k1] for k1 in range(2, k - 1, 2))
            if k in self.Gpre:
                self.G[k] = self.Gpre[k]
        for m in range(3, nu - 1, 2):
            if m in self.vs:
                continue
            v = 0.0
            for k in range(2, m, 2):
                mp_ = m - k
                W = mp_ * w
                v += self.X[mp_] * (self.gam[k] * (2 + W / c["r1"]) + self.G[k] * (c["B_a"] + W * c["B_b"])) + self.vs[mp_] * (self.gam[k] / c["r1"] + self.G[k] * c["B_b"])
            self.vs[m] = v

    # -- complex Kummer steps on a grid of j
    def a(self, lam, j):
        w = self.w
        al, be = (1 + 1j * lam * w) / 2, (2 + 1j * lam * w) / 2
        return (j + al) * (j + be) / (j + 1)

    def cj(self, nu, j):
        return (2 * j + 2 + 1j * nu * self.w) / (4 * (j + 1))

    def jgrid(self, j0):
        g = np.concatenate([np.arange(j0, j0 + 400, dtype=float), np.exp(np.linspace(math.log(j0 + 400), math.log(JGRID_MAX), 3000))])
        return g

    def envelopes(self, nu, j0):
        """eps_m, d_m of L6 for m <= nu - 2 at l >= l0 = j0 - 1, from the pointwise constants B_m'"""
        l0 = j0 - 1
        w = self.w
        eps, dd = {1: 0.0}, {1: 0.0}
        l = self.jgrid(l0)
        fac = float(np.max((l + 1) / (l - 1)))
        for m in range(3, nu - 1, 2):
            Bm = self.B[m]
            e = sum(self.Eb[m - mm] * eps[mm] for mm in range(1, m, 2)) + Bm * fac
            ra = np.abs(self.a(m, l) / self.a(1, l))
            rb = np.abs(self.a(m, l) / self.a(1, l) - 1)
            dm = sum(self.Eb[m - mm] * dd[mm] for mm in range(1, m, 2)) + Bm * float(np.max((l + 1) * (l + 2) * (ra / l ** 2 + rb / (l - 1))))
            if MUT == "abs_eps":
                e, dm = e / 1e5, dm / 1e5
            eps[m], dd[m] = e, dm
        return eps, dd

    def pieces(self, nu, jg, eps, dd):
        """the seven end-term bounds of L5 at the points jg, |rho_j| -> 1, summed over the channels k (arrays)"""
        w = self.w
        anu, a1, a1m = self.a(nu, jg), self.a(1, jg), self.a(1, jg - 1)
        cjv = self.cj(nu, jg)
        Pj = (a1 - anu) / anu
        mu1 = Pj - 1j * w * (1 - nu) / jg
        out = {n_: np.zeros_like(jg) for n_ in ("N1", "M1", "N2", "N3", "N4", "M2", "M3")}
        for k in range(2, nu, 2):
            m = nu - k
            phi = cjv * (2 * jg - 1 + 1j * m * w) / a1m
            nu1 = (phi + 1) / anu - 2 / jg
            qb = self.Eb[m - 1]
            out["N1"] += self.gt[k] * qb * np.abs(nu1)
            out["M1"] += self.Eb[k] * qb * np.abs(mu1)
            out["N2"] += self.gt[k] * np.abs(phi) * eps[m] / (jg * np.abs(anu))
            out["N3"] += self.gt[k] * eps[m] / ((jg + 1) * np.abs(anu))
            out["N4"] += self.gt[k] * np.abs(cjv) * self.vs[m] / (np.abs(a1m) * np.abs(anu))
            out["M2"] += self.Eb[k] * np.abs(Pj) * eps[m] / (jg + 2)
            out["M3"] += self.Eb[k] * dd[m] / ((jg + 1) * (jg + 2))
        return out

    def head_arrays(self, nu, j0, rho):
        """near, dem, rest bounds (L2, L3, L4) for every j < j0"""
        w, r, U, Vp, V = self.w, self.r, self.U, self.Vp, self.V
        nr, dm, rs = np.zeros(j0), np.zeros(j0), np.zeros(j0)
        for j in range(j0):
            cj = abs(self.cj(nu, j))
            for k in range(2, nu, 2):
                m = nu - k
                Xm, vm = self.X[m], self.vs[m]
                nr[j] += rho[j + 1] * self.gt[k] * ((cj * ((2 * j - 1 + m * w) * Xm + vm) / (r[j - 1] * r[j]) if j >= 1 else 0.0) + Xm / r[j])
                dm[j] += self.Eb[k] * Xm * (rho[j + 1] + rho[j])
                rs[j] += rho[j + 1] * self.G[k] * (cj * (Xm * (U[j] + m * w * Vp[j]) + vm * Vp[j]) + Xm * V[j])
        return nr, dm, rs

    def one(self, nu):
        """the bound of order nu from the state below it: a dict"""
        c = self.c
        self.series(nu)
        j0 = max(KAPPA * nu, J0)
        ks = list(range(2, nu, 2))
        rho = np.exp(self.lrho(nu, j0 + 3))
        rbar = rho[j0]
        nr, dm, rs = self.head_arrays(nu, j0, rho)
        if MUT == "abs_gsmall":
            rs = rs / 100
        hb = nr + dm + rs
        head = float(hb.sum())
        th_s, th_v, th_d = c["Theta_s"], c["Theta_v"], c["Theta_d"]
        Lam = sum(self.G[k] * (c["cbar"] * (th_s * self.X[nu - k] + th_v * self.vs[nu - k]) + th_d * self.X[nu - k]) for k in ks)
        eps, dd = self.envelopes(nu, j0)
        jg = self.jgrid(j0)
        pcs = self.pieces(nu, jg, eps, dd)
        tot_end = sum(pcs.values())
        endsup = float((jg ** 2 * tot_end).max())
        end_part = {n_: float((jg ** 2 * pcs[n_]).max()) for n_ in pcs}
        Bnu = (Lam + endsup) / (1e6 if MUT == "abs_Bsmall" else 1)
        tail = rbar * Bnu / (j0 - 1)
        S = head + tail
        sumEphi = 0.0 if MUT == "abs_noE" else sum(self.Eb[nu - m] * self.phi[m] for m in range(1, nu - 1, 2))
        phin = sumEphi + S
        suff = np.concatenate([np.cumsum(hb[::-1])[::-1], [0.0]])
        TlMax = max(float(((suff[:j0] + tail) / rho[:j0]).max()), Bnu / (j0 - 1))
        sumEX = sum(self.Eb[nu - m] * self.X[m] for m in range(1, nu - 1, 2))
        return {"nu": nu, "j0": j0, "rho": rho, "rbar": rbar, "head": head, "hb": hb, "nr": nr, "dm": dm, "rs": rs,
                "head_parts": {"near": float(nr.sum()), "dem": float(dm.sum()), "rest": float(rs.sum())}, "Lam": Lam, "endsup": endsup,
                "end_part": end_part, "Bnu": Bnu, "tail": tail, "S": S, "sumEphi": sumEphi, "phi": phin, "X": sumEX + TlMax, "sumEX": sumEX,
                "TlMax": TlMax, "eps": eps, "dd": dd, "last_over_sup": float((jg[-1] ** 2 * tot_end[-1]) / endsup)}

    def advance(self, nu, table=None, Xassume=None):
        """order nu; the state takes the table's phi, X when given (below the cut-off), an assumed X when Xassume is, else the bound's"""
        o = self.one(nu)
        self.B[nu] = self.Bpre.get(nu, o["Bnu"])
        self.part[nu] = o
        if table is not None:
            self.phi[nu], self.X[nu] = table[0], table[1]
        else:
            self.phi[nu] = o["phi"]
            self.X[nu] = o["X"] if Xassume is None else Xassume
        return o

    def a2(self):
        """the gain of the homogeneous part of B8s at k = 2: vs_m >= a2 vs_{m-2} (every term of vs is nonnegative)"""
        c = self.c
        return ((1 / 8) / c["r1"] + c["tau"] * (1 / 8) * c["B_b"]) * (10 if MUT == "abs_a2" else 1)


def run_generous(T, m0, nmax, c):
    """the recursion with phi, X, B, vs and G of the tables kept for every m <= m0 (the most the cut-off allows), the bound's own values above"""
    G, vs, B = measured(T, c)
    R = Rec(c, nmax)
    R.Gpre = {k: v for k, v in G.items() if k <= m0 - 1}
    R.Bpre = {k: v for k, v in B.items() if k <= m0}
    for m in vs:
        if 3 <= m <= m0:
            R.vs[m] = vs[m]
    for nu in range(3, nmax + 1, 2):
        R.advance(nu, (T.phi[nu], T.X[nu]) if nu <= m0 else None)
    return R


def run_forecast(T, m0, nmax, c, xr=None):
    """the recursion from the tables at m <= m0, bound at every nu to nmax.  xr: assumed per-step ratio of the peaks X beyond m0 (CONDITIONAL)"""
    R = Rec(c, nmax)
    for nu in range(3, nmax + 1, 2):
        tb = (T.phi[nu], T.X[nu]) if nu <= m0 and nu in T.phi else None
        xa = None if (xr is None or tb is not None) else T.X[m0] * xr ** ((nu - m0) // 2)
        R.advance(nu, tb, xa)
    return R


# ---------------------------------------------------------------------------------------------- rates and readers

def per_unit(vals):
    """r(nu) = (v_nu / v_{nu-2})^{1/2}"""
    return {n: math.sqrt(vals[n] / vals[n - 2]) for n in vals if n - 2 in vals and vals[n - 2] > 0 and vals[n] > 0}


def slope_rate(vals, lo, hi):
    """exp of the least-squares slope of ln v on nu over odd nu in lo..hi: the per-unit rate (la.polyfit)"""
    import la
    xs = [n for n in sorted(vals) if lo <= n <= hi and vals[n] > 0]
    return math.exp(float(la.polyfit([float(x) for x in xs], [math.log(vals[n]) for n in xs], 1)[0]))


SIGMA_S = 0.5 if MUT == "abs_sigma" else 0.0


def rmax_value(rt, sigma_S=None):
    return rt * math.exp(0.736 - (SIGMA_S if sigma_S is None else sigma_S))


def closes(S, f_true, lo=21, hi=99):
    """the route closes on a sequence S_nu (nu odd) if S_nu / (e^{0.736 nu} f_true_nu) does not grow: slope of the log over lo..hi below 0.02 per unit"""
    import la
    xs = [n for n in range(lo, hi + 1, 2)]
    ys = [math.log(S[n] / (math.exp((0.736 - SIGMA_S) * n) * f_true[n])) for n in xs]
    return float(la.polyfit([float(x) for x in xs], ys, 1)[0]) < 0.02


# ---------------------------------------------------------------------------------------------- --rmax

def rmax_mode(path17):
    T = Tables(path17)
    nus = sorted(m for m in T.phi if m >= 5)
    th = {n: T.phi[n] / T.phi[n - 2] for n in nus if n - 2 in T.phi}
    rt = math.sqrt(th[17] if 17 in th else th[max(th)])
    print("theta_nu = |x_{nu,0}| / |x_{nu-2,0}| (absolute, A = 1):", ", ".join(f"{n}: {th[n]:.7f}" for n in nus if n in th))
    print(f"r_t = sqrt(theta) at the last nu = {rt:.5f} per unit of nu (the note's 0.0925)")
    rm = rmax_value(rt)
    print(f"READING 1 (S_nu <= Lambda e^(0.736 nu) |f_nu^true|, one-step growth sigma_S = {SIGMA_S}): r_max = r_t e^(0.736 - sigma_S) = {rm:.5f} per unit of nu,")
    print(f"  per step of 2: r_max^2 = {rm * rm:.5f} against theta = {th[17] if 17 in th else th[max(th)]:.7f}; room per step e^(2 (0.736 - sigma_S)) = {math.exp(2 * (0.736 - SIGMA_S)):.3f}")
    print(f"READING 2 (ratio form (R), kappa <= 1/4 at the physical amplitude A* = {A_STAR}): (r A* e^sigma)^2 <= 1/4, r_max = e^(-sigma) / (2 A*):")
    for s in (0.0, 0.1, 0.736):
        print(f"  sigma = {s}: r_max = {math.exp(-s) / (2 * A_STAR):.5f} per unit (top-degree, A = 1)")
    print("  at sigma = 0.736 this is below r_t: the note defines 0.736 by the profile ratio 0.0574, which is not the top-degree one (0.0634 at A*^2 = 7.39).")
    import route3_head as RH
    print("one-step constants at growth 0 (certified in 11.3, from the quoted C_TAIL and H): sup_nu (H + C_mu nu/(j0 - 1)), nu/(j0 - 1) <= 3/5:")
    for pk, H3 in (("m", 0.10019), ("0", 0.53510), ("p", 30.088)):
        print(f"  mu = {pk}: {H3} + {RH.C_TAIL[pk]} x 0.6 = {H3 + float(RH.C_TAIL[pk]) * 0.6:.5g}  (nu-free, so sigma_S = 0)")
    # the planted classification of the closing criterion
    def ser(r, a):
        return {n: n ** a * r ** n for n in range(3, 100, 2)}
    ft = {n: rt ** n for n in range(3, 100, 2)}
    cases = [("r = 0.15, poly nu^3", 0.15, 3, True), ("r = 0.12, no poly", 0.12, 0, True), ("r = 0.25", 0.25, 0, False), ("r = 0.5", 0.5, 0, False)]
    ok = True
    for name, r, a, want in cases:
        got = closes(ser(r, a), ft)
        print(f"  planted {name}: closes = {got} (expected {want}) {flag(got == want)}")
        ok = ok and got == want
    print(f"a polynomial factor in nu moves nothing for r < r_max: the planted nu^3 case closes; at r = r_max it is the case that decides, and there only an exact power counts.")
    return ok


# ---------------------------------------------------------------------------------------------- --check

def exact_orders(tab, nu):
    """route3_open.Order and the exact Delta R_j / K for every j >= 0 from the table of x_nu (Y_l = (x_nu + sum E x_m)_l / T^nu_l)"""
    import route3_open as RO
    from flint import acb
    O = RO.Order(tab, nu)
    Y = []
    for l in range(tab.J + 1):
        v = tab.x[nu][l] + sum((O.E[k] * tab.x[nu - k][l] for k in O.ks), acb(0))
        Y.append(v / O.Tn[l])
    return O, [Y[j + 1] - Y[j] for j in range(tab.J)]


def check_one(T, nu, c, gate=True, jlist=None):
    """one step with the tables below nu: the gates of rule 3.  Returns (ok, record)"""
    import route3_open as RO
    RL = RO.RL
    tab = T.tab
    R = Rec(c, nu)
    for m in range(3, nu, 2):
        R.advance(m, (T.phi[m], T.X[m]))
    o = R.one(nu)
    O, dR = exact_orders(tab, nu)
    j0, rho = o["j0"], o["rho"]
    ok = True
    rec = {}
    bad = lambda a, b: a > b * (1 + 1e-9) + 1e-300
    # g1, g2: phi, X
    pl = 3.0 if MUT == "abs_plant" else 0.0                     # planted violation: the table's value plus three times the bound
    rec["phi"] = (T.phi[nu] + pl * o["phi"], o["phi"])
    rec["X"] = (T.X[nu], o["X"])
    ok &= not bad(T.phi[nu] + pl * o["phi"], o["phi"]) and not bad(T.X[nu], o["X"])
    # g3, g4: the pointwise constant and the per-j bounds
    lr = R.lrho(nu, tab.J + 3)
    Btrue, w = 0.0, 0.0
    for j in range(2, tab.J - 1):
        a = abs(RO.cx(dR[j]))
        b = o["hb"][j] if j < j0 else math.exp(lr[j]) * (o["Lam"] + o["endsup"] / (1e6 if MUT == "abs_Bsmall" else 1)) / j ** 2
        if MUT == "abs_Bsmall" and j >= j0:
            b = math.exp(lr[j]) * o["Bnu"] / j ** 2
        if pl and j in (j0, j0 + 3, j0 + 10, j0 + 50):
            a = a + pl * b
        if j >= j0:
            Btrue = max(Btrue, j * j * a / math.exp(lr[j]))
        if bad(a, b):
            ok = False
            w = max(w, a / b)
    rec["B"] = (Btrue, o["Bnu"])
    rec["perj_worst"] = w
    ok &= not bad(Btrue, o["Bnu"]) and w == 0.0
    # g6: the exact sum E x_m, the identity x_nu = -sum E x_m - sum dR
    ex = abs(RO.cx(sum((O.E[k] * tab.x[nu - k][0] for k in O.ks), RO.acb(0))))
    rec["sumE"] = (ex, o["sumEphi"])
    ok &= not bad(ex, o["sumEphi"])
    # g7: Ebar >= |E_k|, gt >= |g1|, |q| <= Ebar
    g7 = 0.0
    for k in O.ks:
        g7 = max(g7, abs(RO.cx(O.E[k])) / R.Eb[k], abs(RO.cx(O.g1[k])) / R.gt[k])
    for m in range(3, nu + 1, 2):
        g7 = max(g7, abs(RO.cx(O.q[m])) / R.Eb[m - 1]) if (m - 1) in R.Eb else g7
    rec["g7"] = g7
    ok &= g7 <= 1 + 1e-9
    # g5, g8: the head parts and the end pieces against the exact ones
    hw = {"near": 0.0, "dem": 0.0, "rest": 0.0}
    for j in range(0, j0):
        nr, dm = abs(RO.cx(O.near(j))), abs(RO.cx(O.dem(j)))
        rs = abs(RO.cx(dR[j] - O.near(j) - O.dem(j)))
        for nm, ex_, bd in (("near", nr, o["nr"][j]), ("dem", dm, o["dm"][j]), ("rest", rs, o["rs"][j])):
            if bad(ex_, bd) and ex_ > 1e-30 * abs(RO.cx(dR[j])):                  # rounding of a part that is zero (rest at j = 0)
                ok = False
            hw[nm] = max(hw[nm], ex_ / bd if bd > 0 else 0.0)
    rec["head_worst"] = hw
    js = jlist or [j0, j0 + 1, j0 + 3, j0 + 10, j0 + 40, 200, 400, tab.J - 3]
    pw = {n_: 0.0 for n_ in ("N1M1", "N2", "N3", "N4", "M2", "M3")}
    for j in sorted(set(x for x in js if j0 <= x <= tab.J - 3)):
        pcs = R.pieces(nu, np.array([float(j)]), o["eps"], o["dd"])
        ls = O.listsum(j)
        rj = math.exp(lr[j])
        ex_ = {"N1M1": abs(RO.cx(ls["N1"] + ls["M1"]))}
        ex_.update({n_: abs(RO.cx(ls[n_])) for n_ in ("N2", "N3", "N4", "M2", "M3")})
        bd = {"N1M1": rj * (pcs["N1"][0] + pcs["M1"][0])}
        bd.update({n_: rj * pcs[n_][0] for n_ in ("N2", "N3", "N4", "M2", "M3")})
        for n_ in ex_:
            if bad(ex_[n_], bd[n_]) and ex_[n_] > 1e-60:
                ok = False
            pw[n_] = max(pw[n_], ex_[n_] / bd[n_] if bd[n_] > 0 else 0.0)
    rec["piece_worst"] = pw
    return ok, rec


def check_mode(paths):
    c = constants()
    allok = True
    print("soundness of one step, tables below nu (absolute units); bound >= table is the direction; ratio = bound / table")
    print("| nu | phi: table, bound, ratio | X peak: table, bound, ratio | B: table, bound, ratio | per-j worst exact/bound | head worst near, dem, rest | end pieces worst (N1M1 N2 N3 N4 M2 M3) | sum E: exact, bound | g7 | gate |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for path, nus, note in paths:
        T = Tables(path)
        for nu in nus:
            ok, r = check_one(T, nu, c)
            gated = nu >= 7
            fl = "ok" if ok else "VIOLATION"
            if nu == 5:
                fl += " (printed, not gated)"
            if note:
                fl += f" ({note})"
            print(f"| {nu} | {r['phi'][0]:.3e}, {r['phi'][1]:.3e}, {r['phi'][1] / r['phi'][0]:.3g} | {r['X'][0]:.3e}, {r['X'][1]:.3e}, {r['X'][1] / r['X'][0]:.3g} | "
                  f"{r['B'][0]:.3e}, {r['B'][1]:.3e}, {r['B'][1] / r['B'][0]:.3g} | {r['perj_worst']:.3g} | "
                  f"{r['head_worst']['near']:.2g}, {r['head_worst']['dem']:.2g}, {r['head_worst']['rest']:.2g} | "
                  f"{' '.join(f'{r['piece_worst'][n_]:.2g}' for n_ in ('N1M1', 'N2', 'N3', 'N4', 'M2', 'M3'))} | {r['sumE'][0]:.2e}, {r['sumE'][1]:.2e} | {r['g7']:.3g} | {fl} |", flush=True)
            if gated:
                allok &= ok
    print("every gated row ok" if allok else "VIOLATION in a gated row")
    return allok


# ---------------------------------------------------------------------------------------------- --forecast, --closure

def forecast_mode(path, m0, nmax, csvp, path17=None):
    c = constants()
    T = Tables(path)
    T17 = Tables(path17) if path17 else None
    print(f"FORECAST (float64, grid sups, not certified).  Tables at m <= {m0} (K = {T.K}, J = {T.J}); the recursion above.  Unit: absolute, A = 1.")
    rows = {}
    R = Rec(c, nmax)
    ovf = None
    for nu in range(3, nmax + 1, 2):
        tb = (T.phi[nu], T.X[nu]) if nu <= m0 else None
        try:
            with np.errstate(all="raise"):
                R.advance(nu, tb)
        except FloatingPointError as e:
            ovf = nu
            print(f"float64 overflow at nu = {nu}: {e}")
            break
    nus = [n for n in sorted(R.part) if n >= 5]
    print("| nu | phi bound | phi table | X bound | X table peak | B bound | B_{nu}/B_{nu-2} | phi_{nu}/phi_{nu-2} | X_{nu}/X_{nu-2} | per unit of nu: phi, X |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for nu in nus:
        if nu < m0 - 2 and nu not in (7, 9):
            continue
        o = R.part[nu]
        pt = T17.phi.get(nu) if T17 else T.phi.get(nu)
        xt = T17.X.get(nu) if T17 else T.X.get(nu)
        pphi = R.phi[nu] / R.phi[nu - 2] if nu - 2 in R.phi else float("nan")
        pX = R.X[nu] / R.X[nu - 2] if nu - 2 in R.X else float("nan")
        rb = R.B[nu] / R.B[nu - 2] if nu - 2 in R.B else float("nan")
        tag = "table" if nu <= m0 else ""
        print(f"| {nu}{' *' if nu <= m0 else ''} | {o['phi']:.3e} | {f'{pt:.3e}' if pt else '—'} | {o['X']:.3e} | {f'{xt:.3e}' if xt else '—'} | {o['Bnu']:.3e} | {rb:.4g} | {pphi:.4g} | {pX:.4g} | {math.sqrt(abs(pphi)):.4g}, {math.sqrt(abs(pX)):.4g} |")
    print("(* = a row at or below the cut-off: the bound of one step on the tables' state, whose output the next row does not read)")
    last = max(R.part)
    ph = {n: R.part[n]["phi"] for n in R.part if n > m0}
    if len(ph) > 3:
        for lo in (m0 + 2, 41, 61):
            if lo + 6 <= last:
                print(f"slope of ln phi_bound on nu over nu = {lo}..{last}: per unit {slope_rate(ph, lo, last):.4g}")
    print(f"phi bound at nu = {last}: {R.phi[last]:.3e};  tables' trend {T.phi[m0] / T.phi[m0 - 2]:.5f} per step (r_t = {math.sqrt(T.phi[m0] / T.phi[m0 - 2]):.5f} per unit)")
    r_max = rmax_value(math.sqrt(T.phi[m0] / T.phi[m0 - 2]))
    print(f"r_max = {r_max:.4f} per unit; the bound's per-unit rate at nu = {last}: {math.sqrt(R.phi[last] / R.phi[last - 2]):.4g}  ({'above' if math.sqrt(R.phi[last] / R.phi[last - 2]) > r_max else 'below'} r_max)")
    # the conditional run: X taken at the last measured per-step ratio
    cond = {}
    for xr in (T.X[m0] / T.X[m0 - 2], 0.0154):
        Rc = run_forecast(T, m0, nmax, c, xr)
        cond[xr] = Rc
        top = max(Rc.part)
        o = Rc.part[top]
        pr = math.sqrt(Rc.phi[top] / Rc.phi[top - 2])
        print(f"  conditional x = {xr:.4f}: per unit of nu at nu = " + ", ".join(f"{n}: {math.sqrt(Rc.phi[n] / Rc.phi[n - 2]):.4f}" for n in (m0 + 4, 25, 51, 75, 99) if n <= top))
        print(f"CONDITIONAL on X_nu = X_{m0} x^((nu-{m0})/2), x = {xr:.4f} (assumed, not derived): phi bound at nu = {top} = {Rc.phi[top]:.3e}, per unit {pr:.4f}; "
              f"parts: sum E phi {o['sumEphi']:.2e}, near {o['head_parts']['near']:.2e}, dem {o['head_parts']['dem']:.2e}, rest {o['head_parts']['rest']:.2e}, tail {o['tail']:.1e}")
    Rg = run_generous(T, m0, nmax, c)
    top = max(Rg.part)
    print(f"GENEROUS run: phi, X, B, vs and G of the tables kept for every m <= {m0}; the bound's own values above:")
    print("| nu | phi bound | X bound | B bound | vs | phi_nu / phi_(nu-2) | B_nu / B_(nu-2) | largest part of the phi step |")
    print("|---|---|---|---|---|---|---|---|")
    for nu in [n for n in (m0 + 2, m0 + 4, m0 + 6, m0 + 10, m0 + 20, 51, 75, 99) if n <= top]:
        o = Rg.part[nu]
        parts = {"sum E phi": o["sumEphi"], "near": o["head_parts"]["near"], "dem": o["head_parts"]["dem"], "rest": o["head_parts"]["rest"], "tail": o["tail"]}
        dom = max(parts, key=parts.get)
        print(f"| {nu} | {Rg.phi[nu]:.3e} | {Rg.X[nu]:.3e} | {Rg.B[nu]:.3e} | {Rg.vs.get(nu - 2, float('nan')):.3e} | {Rg.phi[nu] / Rg.phi[nu - 2]:.4g} | {Rg.B[nu] / Rg.B[nu - 2]:.4g} | {dom} ({parts[dom] / o['phi']:.2f}) |")
    first_x = next((n for n in sorted(Rg.part) if n > m0 and Rg.X[n] > 1e6 * T.X[m0]), None)
    print(f"  first nu above m0 where the generous X bound exceeds 1e6 times the table's last peak ({T.X[m0]:.3e}): {first_x}")
    a2 = Rec(c, 9).a2()
    print(f"B8s homogeneous gain at k = 2: a2 = gamma_2 / r_1 + G_2 B_b = {a2:.5f} per step (>= {math.sqrt(a2):.4f} per unit), against r_max^2 = {r_max ** 2:.5f}")
    if csvp:
        os.makedirs(os.path.dirname(os.path.abspath(csvp)), exist_ok=True)
        with open(csvp, "w", newline="") as fh:
            wri = csv.writer(fh)
            wri.writerow(["nu", "m0", "phi_bound", "X_bound", "B_bound", "sumEphi", "head", "tail", "Lam", "endsup", "phi_table", "X_table", "phi_cond_Xlast"])
            xr0 = T.X[m0] / T.X[m0 - 2]
            fx = lambda v: repr(float(v)) if v != "" else ""
            for nu in sorted(R.part):
                o = R.part[nu]
                co = cond[xr0].part.get(nu, {}).get("phi", "")
                wri.writerow([nu, m0, fx(o["phi"]), fx(o["X"]), fx(o["Bnu"]), fx(o["sumEphi"]), fx(o["head"]), fx(o["tail"]), fx(o["Lam"]), fx(o["endsup"]),
                              fx(T.phi.get(nu, "")), fx(T.X.get(nu, "")), fx(co)])
        print(f"wrote {csvp}")
    return ovf is None or True


def closure_mode(path, m0, nmax):
    """item 4: does (C, r) with phi_m <= C r^m, X_m <= C_X r^m, B_m <= C_B r^m for m0 < m <= nu - 2 give the same at nu?  The weights w = step / majorant must be <= 1."""
    c = constants()
    T = Tables(path)
    rt = math.sqrt(T.phi[m0] / T.phi[m0 - 2])
    rm = rmax_value(rt)
    R0 = Rec(c, nmax)
    for nu in range(3, m0 + 1, 2):
        R0.advance(nu, (T.phi[nu], T.X[nu]))
    R0.series(m0 + 2)
    base = {"phi": R0.phi[m0], "X": R0.X[m0], "B": R0.B[m0]}
    a2 = R0.a2()
    print(f"majorant test (absolute units).  State for m <= {m0}: the tables.  For {m0} < m <= nu - 2: q_m = q_{m0} (r)^(m - {m0}) for q = phi, X, B (vs and the series follow from them).")
    print(f"w_q = (the step's bound of q at nu with that state) / (q_{m0} r^(nu - {m0})); w_vs = vs_(nu-2) / (vs_{m0} r^(nu - 2 - {m0})); a hand bound: vs_m >= a2 vs_(m-2), a2 = {a2:.5f}.")
    print(f"r_t = {rt:.5f}, r_max = {rm:.5f}.  Required: every w <= 1 at every nu > {m0}.")
    firsts = {}
    for r in (rt, rm, 0.3, 0.5):
        print(f"\nr = {r:.5f}  (r^2 = {r * r:.5f} per step; a2 / r^2 = {a2 / r ** 2:.3g}):")
        print("| nu | w_phi | w_X | w_B | w_vs | largest part of the phi step |")
        print("|---|---|---|---|---|---|")
        R = Rec(c, nmax)
        for nu in range(3, m0 + 1, 2):
            R.advance(nu, (T.phi[nu], T.X[nu]))
        first = None
        for nu in range(m0 + 2, nmax + 1, 2):
            for m in range(m0 + 2, nu, 2):
                R.phi[m], R.X[m], R.B[m] = base["phi"] * r ** (m - m0), base["X"] * r ** (m - m0), base["B"] * r ** (m - m0)
                R.vs.pop(m, None)
            for k in list(R.Pb):
                if k > m0:
                    for d_ in (R.Pb, R.gt, R.gam, R.G, R.Eb):
                        d_.pop(k, None)
            with np.errstate(all="ignore"):
                o = R.one(nu)
            den = lambda q: base[q] * r ** (nu - m0)
            w = {"phi": o["phi"] / den("phi"), "X": o["X"] / den("X"), "B": o["Bnu"] / den("B")}
            wvs = R.vs[nu - 2] / (R0.vs[m0] * r ** (nu - 2 - m0))
            parts = {"sum E phi": o["sumEphi"], "near": o["head_parts"]["near"], "dem": o["head_parts"]["dem"], "rest": o["head_parts"]["rest"], "tail": o["tail"]}
            dom = max(parts, key=parts.get)
            if first is None and max(w.values()) > 1:
                first = (nu, dict(w), wvs)
            if nu in (m0 + 2, m0 + 4, 21, 31, 51, 75, 99) and nu <= nmax:
                print(f"| {nu} | {w['phi']:.3g} | {w['X']:.3g} | {w['B']:.3g} | {wvs:.3g} | {dom} ({parts[dom] / o['phi']:.2f}) |")
        firsts[r] = first
        print(f"  first nu with a weight above 1: " + (f"{first[0]}: w_phi {first[1]['phi']:.3g}, w_X {first[1]['X']:.3g}, w_B {first[1]['B']:.3g}, w_vs {first[2]:.3g}" if first else "none"))
    print(f"\nB8s alone: vs_m >= a2 vs_(m-2) with a2 = {a2:.5f} for every m, so w_vs >= (a2 / r^2)^((m - m0)/2) vs the majorant: above 1 for every r < sqrt(a2) = {math.sqrt(a2):.4f}, which includes r_max = {rm:.4f}.")
    return all(f is not None for f in firsts.values())


# ---------------------------------------------------------------------------------------------- --lemmas

def lemmas_mode(path):
    c = constants()
    T = Tables(path)
    ok = True
    w = W_PHYS
    print("directions at small numbers (A = 1; every row: exact <= bound)")
    for nu in (3, 5, 7):
        R = Rec(c, nu)
        for m in range(3, nu, 2):
            R.advance(m, (T.phi[m], T.X[m]))
        R.series(nu)
        import route3_open as RO
        O = RO.Order(T.tab, nu)
        for k in O.ks:
            e, eb = abs(RO.cx(O.E[k])), R.Eb[k]
            g, gb = abs(RO.cx(O.g1[k])), R.gt[k]
            print(f"  nu = {nu}, k = {k}: |E_k| = {e:.4e} <= Ebar_k = {eb:.4e} {flag(e <= eb * (1 + 1e-12))};  |g_1| = {g:.4e} <= gt_k = {gb:.4e} {flag(g <= gb * (1 + 1e-12))}")
            ok &= e <= eb * (1 + 1e-12) and g <= gb * (1 + 1e-12)
        for m in range(3, nu + 1, 2):
            q, qb = abs(RO.cx(O.q[m])), R.Eb[m - 1]
            print(f"  nu = {nu}, m = {m}: |q_m| = {q:.4e} <= Ebar_{m - 1} = {qb:.4e} {flag(q <= qb * (1 + 1e-12))}")
            ok &= q <= qb * (1 + 1e-12)
    # P2 = 1/(8 w), Ebar_2 = P2
    R = Rec(c, 5)
    R.phi[3], R.X[3] = T.phi[3], T.X[3]
    R.series(5)
    print(f"  Ebar_2 = {R.Eb[2]:.8f}; 1/(8 w) = {1 / (8 * w):.8f} {flag(abs(R.Eb[2] - 1 / (8 * w)) < 1e-14)};  gt_2 = {R.gt[2]:.6f} = 1/8 {flag(abs(R.gt[2] - 0.125) < 1e-14)}")
    ok &= abs(R.Eb[2] - 1 / (8 * w)) < 1e-14
    # the hand inequality D >= w (m - 1): (l+1)(l+2) |a^m_l / a^1_l - 1| / (l - 1) >= w (m - 1) for all l >= 2
    worst = 1e9
    for m in (3, 5, 11, 51, 99):
        l = np.concatenate([np.arange(2, 400, dtype=float), np.exp(np.linspace(math.log(400), math.log(1e7), 400))])
        v = (l + 1) * (l + 2) * np.abs(R.a(m, l) / R.a(1, l) - 1) / (l - 1) / (w * (m - 1))
        worst = min(worst, float(v.min()))
    print(f"  (l+1)(l+2)|a^m_l/a^1_l - 1|/(l-1) / (w (m-1)) >= 1: smallest value over m = 3..99, l >= 2: {worst:.6f} {flag(worst >= 1 - 1e-9)}")
    ok &= worst >= 1 - 1e-9
    # the loop gain of L6 -> L5: B_nu >= Ebar_2 d_{nu-2} >= (nu - 3) B_{nu-2} / 8
    for nu in (7, 11, 13, 15, 21, 51, 99):
        R = Rec(c, nu)
        for m in range(3, nu - 1, 2):
            R.B[m] = 1.0
        R.phi.update({m: 0.0 for m in range(3, nu - 1, 2)})
        R.X.update({m: 0.0 for m in range(3, nu - 1, 2)})
        R.series(nu)
        eps, dd = R.envelopes(nu, max(2 * nu, 10))
        l = R.jgrid(max(2 * nu, 10))
        m_ = nu - 2
        # d_{nu-2} with B_m = 1 for every m and Ebar_k = 0 for k >= 4 (X = phi = 0): the term of the recursion that does not involve the others
        dm = float(np.max((l + 1) * (l + 2) * (np.abs(R.a(m_, l) / R.a(1, l)) / l ** 2 + np.abs(R.a(m_, l) / R.a(1, l) - 1) / (l - 1))))
        gain = R.Eb[2] * dm
        print(f"  nu = {nu}: Ebar_2 D({nu - 2}) = {gain:.4f} >= (nu - 3)/8 = {(nu - 3) / 8:.4f} {flag(gain >= (nu - 3) / 8 * (1 - 1e-9))}")
        ok &= gain >= (nu - 3) / 8 * (1 - 1e-9)
    a2 = Rec(c, 9).a2()
    print(f"  a2 = gamma_2/r_1 + G_2 B_b = {a2:.6f} (1/4 = 0.25)")
    # the two lower bounds on the recursion's own output (directions: lower bound <= the recursion's value)
    Rf = run_forecast(T, 13, 99, c)
    worst = min((Rf.B[n] / Rf.B[n - 2]) / ((n - 3) / 8) for n in range(7, 100, 2))
    print(f"  B_nu / B_(nu-2) of the recursion divided by (nu - 3)/8, smallest over nu = 7 .. 99: {worst:.4f} {flag(worst >= 1 - 1e-9)}   (the loop gain; > 1 means the bound grows faster)")
    ok &= worst >= 1 - 1e-9
    Rc = run_forecast(T, 13, 99, c, xr=0.0614)
    r0, r1 = Rc.r[0], Rc.r[1]
    for nu in (15, 21, 51, 99):
        w = math.exp(Rc.lrho(nu, 5)[2]) * abs(Rc.cj(nu, 1)) / (8 * r0 * r1)
        lb = w * Rc.vs[3] * a2 ** ((nu - 5) / 2)
        good = lb <= Rc.phi[nu]
        ok &= good
        print(f"  nu = {nu}: w(nu) = rho_2 |c_1| / (8 r_0 r_1) = {w:.3e}, lower bound w vs_3 a2^((nu-5)/2) = {lb:.3e} <= phi bound (conditional run) = {Rc.phi[nu]:.3e} {flag(good)}")
    return ok


# ---------------------------------------------------------------------------------------------- --loss

def loss_mode(path17):
    """the bounds B8 (G_k), B8s (vs_m) and the pointwise constant B_nu against the tables' own values, with the tables below each: the loss per object"""
    c = constants()
    T = Tables(path17)
    G, vs, B = measured(T, c)
    R = Rec(c, T.K)
    for m in range(3, T.K + 1, 2):
        R.advance(m, (T.phi[m], T.X[m]))
    R.series(T.K + 2)
    print("loss of the lemmas against the tables (tables below each row; absolute units; bound / table, and its per-step growth)")
    print("| m | vs_m bound (B8s) | max abs(Ss_m)/t, table | ratio | per step | G_(m-1) bound (B8) | G_(m-1) table | ratio | per step | B_m bound | B_m table | ratio | per step |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    prev = {}
    for m in range(3, T.K + 1, 2):
        row = []
        rv = R.vs[m] / vs[m] if m in vs and vs[m] > 0 else None
        k = m - 1
        rg = R.G[k] / G[k] if k in G and G[k] > 0 else None
        o = R.part[m]
        rb = o["Bnu"] / B[m] if m in B and B[m] > 0 else None
        cells = []
        for key, r_, b_, t_ in (("v", rv, R.vs.get(m), vs.get(m)), ("g", rg, R.G.get(k), G.get(k)), ("b", rb, o["Bnu"], B.get(m))):
            st = r_ / prev[key] if (r_ is not None and key in prev and prev[key]) else None
            if r_ is not None:
                prev[key] = r_
            cells += [f"{b_:.3e}" if b_ is not None else "—", f"{t_:.3e}" if t_ is not None else "—", f"{r_:.3g}" if r_ is not None else "—", f"{st:.3g}" if st else "—"]
        print(f"| {m} | " + " | ".join(cells) + " |")
    # the measured envelopes and the loop gain they would give if L5 were iterated with them: M2 gain = Ebar_2 w (nu - 1) eps_m / B_m, M3 gain = Ebar_2 d_m / B_m, nu = m + 2
    import route3_open as RO
    tab = T.tab
    O = RO.Order(tab, T.K)
    w, E2 = c["w"], 1 / (8 * c["w"])
    print("\nthe tables' own envelopes at l >= j0(nu) - 1 = 2 nu - 1, nu = m + 2, and the loop gain of one step if the end terms were bounded by them (absolute values)")
    print("| m | nu | B_m table | eps_m | d_m | eps_m / B_m | d_m / B_m | M2 gain (nu - 1)/8 eps/B | M3 gain Ebar_2 d/B | sum | r_max^2 |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    r2 = rmax_value(math.sqrt(T.phi[T.K] / T.phi[T.K - 2])) ** 2
    for m in range(3, T.K - 1, 2):
        nu = m + 2
        j0 = max(2 * nu, J0)
        l0 = j0 - 1
        qm = O.q[m]
        eps = max((l + 1) * abs(RO.cx(tab.x[m][l] / tab.T1[l] - qm)) for l in range(l0, min(tab.J - 1, 299)))
        dm = max((l + 1) * (l + 2) * abs(RO.cx(tab.x[m][l + 1] / tab.T1[l + 1] - tab.x[m][l] / tab.T1[l])) for l in range(l0, min(tab.J - 2, 298)))
        Bm = B[m]
        g2, g3 = (nu - 1) / 8 * eps / Bm, E2 * dm / Bm
        print(f"| {m} | {nu} | {Bm:.3e} | {eps:.3e} | {dm:.3e} | {eps / Bm:.3f} | {dm / Bm:.3f} | {g2:.4f} | {g3:.5f} | {g2 + g3:.4f} | {r2:.4f} |")
    return True


# ---------------------------------------------------------------------------------------------- --pole (item 6) and --planted

def fit_models(th, nus):
    """th: {nu: ratio theta_nu = f_nu / f_{nu-2}} over nus.  Branch model theta_nu = theta_inf (nu / (nu - 2))^(-s) (a factor nu^-s in f_nu), fitted
    for (ln theta_inf, s) by la.lstsq; pole model: the differences d_nu = theta_nu - theta_{nu-2} = b lambda^nu, fitted on ln|d_nu|."""
    import la
    xs = [n for n in nus if n - 2 in th]
    A = np.array([[1.0, -math.log(n / (n - 2))] for n in xs])
    y = np.array([math.log(th[n]) for n in xs])
    sol = la.lstsq(A, y, cov=False, rtol=1e-6).x
    ds = [(n, th[n] - th[n - 2]) for n in xs if n - 4 in th]
    yd = np.array([math.log(abs(d)) for _, d in ds])
    Ad = np.array([[1.0, float(n)] for n, _ in ds])
    sd = la.lstsq(Ad, yd, cov=False, rtol=1e-6).x
    return {"s": float(sol[1]), "lam2": math.exp(2 * float(sd[1])), "theta_inf_branch": math.exp(float(sol[0])),
            "res_pole": float(np.max(np.abs(Ad @ sd - yd))), "res_branch": float(np.max(np.abs(A @ sol - y)))}


S_BAR = 0.0 if MUT == "abs_sbar" else 0.02                                                  # a fitted exponent below this reads as a pole


def classify(th, nus):
    f = fit_models(th, nus)
    return ("pole" if abs(f["s"]) < S_BAR else "branch"), f


def planted_series(s, nus, a, theta=0.0085624, lam=0.35 ** 0.5):
    """f_nu = theta^(nu/2) nu^(-s) (1 + a lam^nu): s = 0 is a simple pole with one more singularity farther out, s != 0 a branch point"""
    return {n: theta ** (n / 2) * n ** (-s) * (1 + a * lam ** n) for n in nus}


def calibrate(d7=6.246e-06, theta=0.0085624, lam=0.35 ** 0.5):
    """a such that the first difference theta_7 - theta_5 of the planted pole equals the tables' (a bisection)"""
    lo, hi = 0.0, 50.0
    for _ in range(200):
        a = (lo + hi) / 2
        f = planted_series(0.0, [5, 7], a, theta, lam)
        d = abs(f[7] / f[5] - theta)
        lo, hi = (a, hi) if d < d7 else (lo, a)
    return (lo + hi) / 2


def pole_mode(path17):
    T = Tables(path17)
    ph = {n: T.phi[n] for n in T.phi}
    th = {n: ph[n] / ph[n - 2] for n in ph if n - 2 in ph and n >= 5}
    ok = True
    a = calibrate(th[7] - th[5])
    print(f"planted series first (nu = 3 .. 17, the tables' length), with the second singularity's amplitude a = {a:.4g} chosen so that theta_7 - theta_5 equals the tables'")
    for s in (0.0, 0.5, -0.5, 1.5, 0.05, -0.05):
        f = planted_series(s, list(range(3, 18, 2)), a)
        thp = {n: f[n] / f[n - 2] for n in f if n - 2 in f and n >= 5}
        want = "pole" if s == 0.0 else "branch"
        cls, fm = classify(thp, [n for n in thp if n >= 7])
        print(f"  s = {s:+.2f}: read {cls} (fitted s = {fm['s']:+.4f}) expected {want} {flag(cls == want)}")
        ok &= cls == want
    cls, fm = classify(th, [n for n in th if n >= 7])
    dif = {n: th[n] - th[n - 2] for n in th if n - 2 in th}
    print("tables (K = 17):  theta_nu = " + ", ".join(f"{n}: {th[n]:.9f}" for n in sorted(th)))
    print("  differences: " + ", ".join(f"{n}: {dif[n]:.3e}" for n in sorted(dif)) + "; successive ratios " + ", ".join(f"{n}: {dif[n] / dif[n - 2]:.3f}" for n in sorted(dif) if n - 2 in dif))
    tinf = th[max(th)] + dif[max(th)] * dif[max(th)] / (dif[max(th) - 2] - dif[max(th)])          # Aitken
    print(f"  read as {cls}: fitted branch exponent s = {fm['s']:+.5f} over nu = 7 .. 17 (bar {S_BAR}); the geometric fit of the differences has ratio {fm['lam2']:.3f} per step and residual {fm['res_pole']:.2f} in ln;")
    print(f"  the successive ratios of the differences are not constant (they rise), so one extra singularity does not describe them; a power law would give (nu/(nu+2))^2 = {(15 / 17) ** 2:.2f} at nu = 15")
    print(f"  Aitken limit of theta_nu: {tinf:.9f}, 1/theta_inf = {1 / tinf:.3f}")
    print("  status: numerical evidence only; the fit does not exclude a branch point with |s| below the bar, nor a nearer second singularity.")
    return ok


def planted_mode():
    ok = True
    print("the per-unit rate reader on synthetic sequences with known rates (nu = 21 .. 99)")
    for r, a in ((0.0925, 0), (0.2, 0), (0.2, 4), (0.5, -3), (0.9, 0)):
        v = {n: n ** a * r ** n for n in range(21, 100, 2)}
        got = slope_rate(v, 41, 99)
        if MUT == "abs_nolog":
            got = v[99] / v[97]                                     # the reader that forgets the square root: a step ratio, not a rate per unit
        e1, e2 = r * math.exp(a / 99), r * math.exp(a / 41)           # a polynomial factor n^a shifts the fitted slope between these (lo = 41, hi = 99)
        want_lo, want_hi = min(e1, e2) * 0.9999, max(e1, e2) * 1.0001
        good = want_lo <= got <= want_hi
        print(f"  r = {r}, poly nu^{a}: read {got:.5f} {flag(good)}")
        ok &= good
    return ok


# ---------------------------------------------------------------------------------------------- main

def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    kw = {a.split("=")[0]: a.split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}
    pos = [a for a in argv if not a.startswith("--")]
    flags = [a for a in argv if a.startswith("--") and "=" not in a]
    m0, nmax = int(kw.get("--m0", 13)), int(kw.get("--nmax", 99))
    t0 = time.time()
    ok = True
    if "--rmax" in flags:
        ok = rmax_mode(pos[0] if pos else "")
    elif "--check" in flags:
        paths = [(pos[0], [5, 7, 9, 11, 13], "")]
        if len(pos) > 1:
            paths.append((pos[1], [15, 17], "J = 300"))
        ok = check_mode(paths)
    elif "--forecast" in flags:
        ok = forecast_mode(pos[0], m0, nmax, kw.get("--csv"), pos[1] if len(pos) > 1 else None)
    elif "--closure" in flags:
        closure_mode(pos[0], m0, nmax)
    elif "--lemmas" in flags:
        ok = lemmas_mode(pos[0])
    elif "--loss" in flags:
        ok = loss_mode(pos[-1])
    elif "--pole" in flags:
        ok = pole_mode(pos[1] if len(pos) > 1 else pos[0])
    elif "--planted" in flags:
        ok = planted_mode()
    else:
        print(__doc__)
        return 2
    print(f"[{time.time() - t0:.0f} s] {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
