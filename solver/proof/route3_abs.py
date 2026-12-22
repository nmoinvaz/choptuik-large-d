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
    --check F [F17]           rule 3: soundness of one step: tables below nu, bound >= table at nu = 7..13 (15, 17 from F17)
    --forecast F [--m0=13] [--nmax=99] [--csv=P]   rule 4: the recursion from the tables at m <= m0 to nu = nmax, per-unit rates
    --closure F [--m0=13] [--nmax=99]   rule 5: the least (C, r) with phi_nu <= C r^nu, X_nu <= C_X r^nu on the forecast; the first failing step
    --lemmas                  rule 6: directions at small numbers (nu = 3, 5), planted objects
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
FORECASTS: ~/out361h/forecast.md, written before the first run.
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


# ---------------------------------------------------------------------------------------------- the recursion

class Rec:
    """the absolute-value recursion; state per odd m: phi, X, vs, B (pointwise tail constant), and the even-index series"""

    def __init__(self, c, nmax):
        self.c = c
        self.w = c["w"]
        self.N = 2 * nmax + 12
        w = self.w
        m = np.arange(self.N + 2, dtype=float)
        self.la1 = 0.5 * np.log(((m + 0.5) ** 2 + w * w / 4) * ((m + 1) ** 2 + w * w / 4)) - np.log(m + 1)     # ln r_m
        self.lt = np.concatenate([[0.0], np.cumsum(self.la1)])                                                     # ln t_l
        self.r = np.exp(self.la1)
        self.phi, self.X, self.vs, self.B = {1: 1.0}, {1: 1.0}, {1: 0.0}, {}
        self.Pb, self.Eb, self.gt, self.gam, self.G = {}, {0: 1.0}, {}, {}, {}
        self.part = {}
        self.UVj()

    def UVj(self):
        """U_j, V'_j, V_j of B9 for j < N / 2 (exact finite sums in logs)"""
        n = self.N // 2
        lt = self.lt
        self.U, self.Vp, self.V = np.zeros(n), np.zeros(n), np.zeros(n)
        for j in range(2, n):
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
                e, dm = e / 10, dm / 10
            eps[m], dd[m] = e, dm
        return eps, dd

    def one(self, nu, with_pointwise=False):
        """the bound of order nu from the state below it: a dict"""
        c, w = self.c, self.w
        self.series(nu)
        j0 = max(KAPPA * nu, J0)
        ks = list(range(2, nu, 2))
        lr = self.lrho(nu, j0 + 3)
        rho = np.exp(lr)
        rbar = rho[j0]
        # head, per j < j0
        r, U, Vp, V = self.r, self.U, self.Vp, self.V
        hb = np.zeros(j0)
        parts = {"near": 0.0, "dem": 0.0, "rest": 0.0}
        for j in range(j0):
            cj = abs(self.cj(nu, j))
            nr = dm = rs = 0.0
            for k in ks:
                m = nu - k
                Xm, vm = self.X[m], self.vs[m]
                nr += rho[j + 1] * self.gt[k] * ((cj * ((2 * j - 1 + m * w) * Xm + vm) / (r[j - 1] * r[j]) if j >= 1 else 0.0) + Xm / r[j])
                dm += self.Eb[k] * Xm * (rho[j + 1] + rho[j])
                rs += rho[j + 1] * self.G[k] * (cj * (Xm * (U[j] + m * w * Vp[j]) + vm * Vp[j]) + Xm * V[j])
            hb[j] = nr + dm + rs
            parts["near"] += nr
            parts["dem"] += dm
            parts["rest"] += rs
        head = float(hb.sum())
        # tail constants, j >= j0
        th_s, th_v, th_d = c["Theta_s"], c["Theta_v"], c["Theta_d"]
        Lam = sum(self.G[k] * (c["cbar"] * (th_s * self.X[nu - k] + th_v * self.vs[nu - k]) + th_d * self.X[nu - k]) for k in ks)
        eps, dd = self.envelopes(nu, j0)
        jg = self.jgrid(j0)
        anu, a1, a1m = self.a(nu, jg), self.a(1, jg), self.a(1, jg - 1)
        cjv = self.cj(nu, jg)
        Pj = (a1 - anu) / anu
        mu1 = Pj - 1j * w * (1 - nu) / jg
        end = np.zeros_like(jg)
        pieces = dict.fromkeys(("N1", "M1", "N2", "N3", "N4", "M2", "M3"), np.zeros_like(jg))
        for k in ks:
            m = nu - k
            phi = cjv * (2 * jg - 1 + 1j * m * w) / a1m
            nu1 = (phi + 1) / anu - 2 / jg
            qb = self.Eb[m - 1]
            p = {"N1": self.gt[k] * qb * np.abs(nu1), "M1": self.Eb[k] * qb * np.abs(mu1),
                 "N2": self.gt[k] * np.abs(phi) * eps[m] / (jg * np.abs(anu)), "N3": self.gt[k] * eps[m] / ((jg + 1) * np.abs(anu)),
                 "N4": self.gt[k] * np.abs(cjv) * self.vs[m] / (np.abs(a1m) * np.abs(anu)), "M2": self.Eb[k] * np.abs(Pj) * eps[m] / (jg + 2),
                 "M3": self.Eb[k] * dd[m] / ((jg + 1) * (jg + 2))}
            for n_ in p:
                pieces[n_] = pieces[n_] + p[n_]
        tot_end = sum(pieces.values())
        endsup = float((jg ** 2 * tot_end).max())
        end_part = {n_: float((jg ** 2 * pieces[n_]).max()) for n_ in pieces}
        Bnu = Lam + endsup
        if MUT == "abs_rhohalf":
            rbar = rbar / 2
        tail = rbar * Bnu / (j0 - 1)
        S = head + tail
        sumEphi = sum(self.Eb[nu - m] * self.phi[m] for m in range(1, nu - 1, 2))
        phin = sumEphi if MUT == "abs_noE" else sumEphi
        phin = (0.0 if MUT == "abs_noE" else sumEphi) + S
        # X: max over l < j0 of (1/rho_l) (sum_{i = l}^{j0-1} hb_i + tail), and the l >= j0 value
        suff = np.concatenate([np.cumsum(hb[::-1])[::-1], [0.0]])
        Tl = (suff[:j0] + tail) / rho[:j0]
        TlMax = max(float(Tl.max()), Bnu / (j0 - 1))
        sumEX = sum(self.Eb[nu - m] * self.X[m] for m in range(1, nu - 1, 2))
        Xn = sumEX + TlMax
        out = {"nu": nu, "j0": j0, "rbar": rbar, "head": head, "head_parts": parts, "Lam": Lam, "endsup": endsup, "end_part": end_part, "Bnu": Bnu,
               "tail": tail, "S": S, "sumEphi": sumEphi, "phi": phin, "X": Xn, "sumEX": sumEX, "TlMax": TlMax, "eps": eps, "dd": dd,
               "Eb_nu1": self.Eb[nu - 1], "gt_nu1": self.gt[nu - 1], "G_nu1": self.G[nu - 1], "last_over_sup": float((jg[-1] ** 2 * tot_end[-1]) / endsup)}
        if with_pointwise:
            out["hb"] = hb
            out["rho"] = rho
            out["jg"], out["endpt"], out["Lam_pt"] = jg, tot_end, Lam
        return out

    def advance(self, nu, table=None):
        """compute order nu; keep the table's phi, X when given (below the cut-off), else the bound's"""
        o = self.one(nu)
        self.B[nu] = o["Bnu"]
        self.part[nu] = o
        if table is not None:
            self.phi[nu], self.X[nu] = table[0], table[1]
        else:
            self.phi[nu], self.X[nu] = o["phi"], o["X"]
        return o


def run_forecast(T, m0, nmax, c, verbose=True):
    """the recursion from the tables at m <= m0 (phi_m, X_m of the tables), bound at every nu from 3 to nmax"""
    R = Rec(c, nmax)
    rows = []
    for nu in range(3, nmax + 1, 2):
        tb = (T.phi[nu], T.X[nu]) if nu <= m0 and nu in T.phi else None
        o = R.advance(nu, tb)
        rows.append(o)
    return R, rows


# ---------------------------------------------------------------------------------------------- rates and readers

def per_unit(vals):
    """r(nu) = (v_nu / v_{nu-2})^{1/2}"""
    return {n: math.sqrt(vals[n] / vals[n - 2]) for n in vals if n - 2 in vals and vals[n - 2] > 0 and vals[n] > 0}


def slope_rate(vals, lo, hi):
    """exp of the least-squares slope of ln v on nu over lo..hi (odd nu), the per-unit rate"""
    xs = [n for n in sorted(vals) if lo <= n <= hi and vals[n] > 0]
    ys = [math.log(vals[n]) for n in xs]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return math.exp(sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs))


def rmax_value(sigma_S=0.0):
    return 0.0925 * math.exp(0.736 - sigma_S)
