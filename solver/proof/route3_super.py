#!/usr/bin/env python3
"""P6 route 3: the plain majorant for every order nu, a super-solution and the late level (notes/P6_route3.md section 10.15, #361).

WHAT IT CHECKS (and what it does not).  Everything is about the plain majorant X_nu(l) of 10.14.3 (Lemma M), which is conditional on H1 (the late level).
It does NOT prove the majorant's per-step ratio for every nu.  It certifies a finite range and shows where the infinite range would have to be closed.
H1 (the late level) is checked on exact tables of the tuned orders to nu = 151 (--exact, 10.17) and, by the crude induction of 10.17 (--crude), certified
for a finite range of nu at each L0 (not for every nu).

MODES (python-flint arb, 200 bits, omega = 2 pi / 1.64389375 as a ball, unless the mode says float)
    --referee DUMP     the referee checks of Lemma P and Lemma M on a route3_open dump (float64 on 75-digit tables; acb for the recursion):
                       (a) x_{l+1} = a^nu_l x_l - b_l with b built from the DUMPED g and s (no E term), defect <= 1e-60, nu = 3..K, l < 120;
                       (b) the dump's g and s equal the recursions of 10.10.1 (route3_late.true_tables), defect <= 1e-60;
                       (c) the self-contained majorant (float, L0 = 25) dominates |x_{nu,l}| for every l < 25, nu <= K.
                       --mutate=flip_b (b of the wrong sign) and --mutate=drop_k2 (the k = 2 channel left out of the majorant) exit 1.
    --table N          arb majorant from x_1 alone to nu = N (L0 = 25): per-step upper bound sup over nu = 21..N against the bar r_max^2 = 0.0373.
                       --mutate=level_big (every level X_b taken 1e30 times larger) and --mutate=grow (seed amplitude A with A^2 chosen so the
                       table grows at 0.04 per step) exit 1.
    --template N0 N1 Q P INFL
                       arb: the template X_m(l) <= x_{N0} Q^((m-N0)/2) (N0/m)^P u_l m^(2l)  (m > N0, u_l the sup over the exact table nu = 61..N0 of
                       X_m(l)/(x_m m^(2l)) times INFL) closes for every odd nu in (N0, N1]: the majorant of order nu built from the exact table and
                       the templates below nu, with the late level X_b t_{L0} := template(L0), is at most template(l) for every l < L0.  Finite range
                       only.  --mutate=q_low (Q = 0.009, below the majorant's own rate 0.00923) and --mutate=grow exit 1.
    --h1scan DUMP N L0...
                       float: the H1 level that moves X_nu(0) by 1 percent (Ymax = 0.01 X_nu(0)[no boundary] t_{L0}/prod|a|, in units of t_{L0}),
                       against the fixed-point level X_b and, for nu <= K, the true |x_{nu,L0}|/t_{L0} of the dump.  Gate: the true value is at most
                       Ymax for every nu <= K and every L0 given.  --mutate=level_big (level 1e30 X_b against Ymax) exits 1.
    --lemmaz N0 Q P INFL RHO NU0 NU1 [DIRECT...]
                       Lemma Z of 10.16 (the tail of the template): for every odd nu >= NU1 and l < L0, beta_nu(l) <= |a^nu_l| T_nu(l) - T_nu(l+1).  The orders <= N0 are
                       the exact table, scaled by (RHO q^(-1/2))^order and summed with the total order dropped, the orders above N0 one aggregated tail factor
                       (T3: no tail factor, one, two or more).  Gate 1: the one-tail and the two-or-more parts, over the margin D_l, are below 1 at NU0 and at larger
                       nu, nonincreasing (they are polynomials in 1/nu with nonnegative coefficients).  Gate 3: the same with the no-tail part, from NU1 on.
                       With DIRECT orders: gate 2, the bound dominates the direct beta_nu(l) of the template run, and gate 2b, the one-tail kernel dominates the direct
                       linear response (the tails scaled by 1e-6).  --mutate=lz_qlow (q = 0.009), lz_wexp0 (p = 0), lz_dropslot (the tail left out of all three slots: the
                       direct factor, the lapse, S-hat's base; gates 2 and 2b fail), lz_dropE, lz_dropB and lz_dropS (one slot each, which the slack of gate 2 of
                       about 8 absorbs) are the controls.
    --rho L0 NU...     log10 |T^nu_L0 / T^1_L0| = log10 (1 / |rho_L0|), the unit change of 10.16.4 (float64).
    --exact_check DUMP N PREC NMAX
                       10.17 step 2.  Rebuilds the tuned tables x_nu, nu <= NMAX, in the model of 10.10.4 from x_1 = -i T^1 alone (class Model: lapses and s by the
                       recursions of 10.10.1, the plain recursion x_{l+1} = a^nu_l x_l - b_l, and the constant c of x = x^p + c T^nu from the limit of
                       R_J / T^nu_J, which is c_J = c - rho_J theta_J with theta_J a series in 1/J: exact interpolation through 21 points of J, ten apart,
                       at the top of the N-long table), and compares x_{nu,0} and the whole table with the dump (nu <= 17).  Gate: relative difference
                       of x_{nu,0} below 1e-20.  --mutate=ex_notune (c = 0) and ex_plainfit (c_J as a plain series in 1/J) exit 1.
    --exact N PREC NMAX OUT [STEP NRICH]
                       the same tables to NMAX, and per nu the row of data/route3_h1_exact.csv: |x_{nu,0}|, |q_nu|, the peak of |u_nu| = |x_nu / T^1| and where,
                       the spread of the extrapolation (two orders of the fit), the distance of u_nu(top) from q_nu, the backward check (the plain recursion run
                       down from the top with the crude start x = q T^1, which uses no c: the error shrinks by rho_top / rho_l going down), |u_nu(L0)| and
                       Ymax(L0) and their ratio (the slack) for L0 = 25, 100 and nu.  No 80-bit np.longdouble is used (arb and float64 only), so it runs on ARM Macs.
                       Written with `python3 route3_super.py --exact 420 2200 151 data/route3_h1_exact.csv 10 20` (about 9 min).
    --uniform NU0 ND K,K,..
                       10.18 Part A: the nu-uniform growth lemma.  For each K, the hypothesis X_m <= xh K^m m^-2, vs_m <= vh K^m m^-1, eps_m <= eh K^m m^-1 (Crude's X, vs, eps) is closed by
                       induction from NU0 on with uniform constants (pair sums exact to ND and bounded beyond), and every derived bound is checked against Crude to nu = 251.  Exit 1 when a K
                       does not close.  --mutate=uni_kappa (kernel constants / 10), uni_w1 (weights <= 1: the head sum costs 2 nu), uni_psi (Psi / 10), uni_theta (theta = 0.4), uni_gb (Gb bound / 10) and uni_pair (closed pair-sum bound / 2) must fail.
    --lemmaz_big L0 MU NU,NU,.. [Q]
                       10.18 Part B, a finite check: the bound of Lemma Z (10.16.1) at l up to L0 > 25 (exact majorant table of the orders <= 99 at that L0, the template shape falling like MU w^2 / (4 (l + 1))
                       beyond l = 25), per nu the worst (B0 + B1 + B2)/D in windows of l.  Gate: < 1 for every l < min(L0, 1.8 nu).  --mutate=lzb_mu1 (shape rising 1% faster than |a|) must fail.
    --uniform_direct K NU0 N
                       10.18 Part A, a second evaluation (float64): the induction step by direct convolution at every odd nu in [NU0, N] with no closed pair-sum constants; shares the recursions and kernel constants.
    --levelscan K MU,MU,.. Q,Q,.. NU,NU,..
                       10.18 Part B: log10 of (template level T_nu(L0) / t_L0) / (the bound of --uniform at K) at the best L0 for each nu, mu (the template's shape ratio beyond l = 25 against the
                       lower bound of |a^nu_l|) and q.  H1 at the template level needs a nonnegative entry for every nu >= 251.  Exit 1 when no (mu, q) pair does (mu = 0.54, q = 1/50 is the 10.16 template).
    --uniform_at K NU,NU,.. [EXACT_CSV]
                       10.18 item 5: the bound of --uniform (K = 4.2, 4.5, 5 or 6) at the listed nu against Crude's X_nu and, where the CSV has the row, the exact sup_l |u_nu(l)|.  Exit 1 if below.
    --lemmaz_cross L0 MU NU [Q]
                       10.18 Part B: B0/D, B1/D, B2/D of --lemmaz_big per l at one large nu, and the first l with B2/D >= 1 (exit 1 if it is below L0).
    --template_big L0 MU N0 N1 [Q]
                       10.18 Part B, the direct template run of --template with the late level at L0 > 25 and the shape falling like MU w^2 / (4 (l + 1)) beyond l = 25 (finite range).
    --exact_hi N PREC NMAX OUT [STEP NRICH]
                       10.18: the same tables to a large NMAX (N - 20 > 2 NMAX), one CSV row per nu written at once (|x_{nu,0}|, peak of |u_nu|, |u_nu(l)| at l = ceil(1.5 nu), 2 nu, nu).
    --crude NMAX EXACT_CSV|- OUT
                       10.17 step 3 (class Crude): the crude induction in the unit u_nu = x_nu / T^1 from x_1 alone, in arb.  X_nu >= sup_l |u_nu(l)|,
                       eps_nu >= sup_{l >= 2 nu + 3} (l + 1) |u_nu(l) - q_nu|, Q_nu >= |q_nu|, vs_nu of B8s, from the same constants of the orders <= nu - 2.
                       Per nu the bound at l = L0 against Ymax(L0), L0 = 25, 100, nu (H1 is certified at nu when the ratio is <= 1), and against the exact
                       |u_nu(L0)| of EXACT_CSV.  Written with `python3 route3_super.py --crude 151 data/route3_h1_exact.csv data/route3_h1_crude.csv` (about 6 min).
    --crude_check N PREC NMAX
                       every inequality of Crude against the exact tables of Model (nu <= NMAX, l < N - 20): B8, B8s, |q| <= Q, |u| <= X(l), the pointwise bound of
                       zeta_j for j < j0 and C2 for j >= j0, (E1), the decomposition of the near end, Lam, Psi.  Each ratio actual / bound must be <= 1.
                       --mutate=crude_notune (the q part of zeta dropped), crude_gam (gamma_k / 1000), crude_lam (Lam / 1000) and crude_t1 (beta over T^nu
                       where T^1 belongs) exit 1.
    --exact_cmp CSV1 CSV2   the worst relative difference per column of two runs of --exact with other N, fit points and precision; exit 1 above 1e-12 (--mutate=cmp_perturb plants 1e-9 in one column)
    --table_crude N L0 NMODEL
                       the arb majorant table from x_1 alone at L0 with the late level of every order the proved bound X^bd_nu(L0) of Crude (not --table's fixed point):
                       per-step ratios against 0.0373, the share of the level in X_nu(0), and (nu <= NMODEL) X_nu(l) >= |x_{nu,l}| against the exact tables of Model.
                       --mutate=tc_nolevel (level 0) exits 1.
    --crude_cache N OUT
                       10.19: Crude's pointwise bound X^bd_nu(l) for odd nu <= N (cached as integer tuples; the exact majorant below and the level gates read it).
    --exact_fast N0 LMAX CRUDE OUT
                       10.19: the exact majorant of the orders <= N0 at L0 = LMAX with Crude's levels, by arb_poly products (class FM; --fm_check compares it with MajC);
                       pickled as OUT (written with `--exact_fast 99 2910 crude351.pkl exf99_2910.pkl`, about 10 min).
    --fm_check N0 L0 CRUDE
                       FM against MajC on the same levels, worst relative difference of every X_nu(l) at most 1e-40.  --mutate=fm_perturb (one level times 1 + 1e-30) fails.
    --level_run N0 LMAX CRUDE N1 MU Q CL [OUT|-  [TABLE]]
                       10.19 the direct template run with the cut: the exact orders <= N0 (from TABLE cut to LMAX if given), odd nu in (N0, N1] with L0 = ceil(CL nu), the template
                       T_nu(l) = x_N0 q^((nu - N0)/2) (N0/nu)^2 1.02 kappa0^l nu^(2l) / l!, kappa0 = MU w^2 / 4, for l < L0 and U_nu t_l beyond (Crude's sup for nu <= 351, Lemma
                       U above).  Gates: X_nu(l) <= T_nu(l) for l < L0; the level T_nu(L0)/t_L0 >= U_nu.  --mutate=lvl_q (q = 0.009), lvl_u (U times 1e60) fail; nocut drops the
                       late region (a diagnostic: the share of X_nu(0) beyond the cut).
    --lz_level TABLE NU,NU,.. CL MU Q RHO N0
                       10.19 Lemma Z at L0 = ceil(CL nu): (B0 + B1 + B2)/D' for every l < L0, D' the margin with the true |a^nu_l| >= (nu^2 w^2/4 + (l + 1/2)^2)/(l + 1); B2 by the multinomial
                       identity (two_tail_R).  --mutate=lzl_old (the old B2, 2^l) and lzl_plain (D instead of D') fail.
    --family TABLE N0 MU Q RHO CL NU0 RATIO N [I]
                       10.19 the family in l: the grid nu_i = NU0 RATIO^i, B/D' at nu_i for every l < L0(nu_(i+1)) (row I only if given).
    --second_eval TABLE NU,.. CL MU Q RHO N0
                       10.19 a second evaluation of B0/D, B1/D, B2/D in np.longdouble (80 bits; stops without), written as kernels with the product rule, no unit-world trick; gate 1e-12.
    --planted_pair TABLE NU MA MB
                       10.19 planted two-tail case: only the tail orders MA, MB (weight 1), the pair part of the direct beta (three runs, a quadratic in the scale) against the bound.
    --level_closed MU Q CL NU0
                       10.19 H1 at the template level for every odd nu >= NU0 from Lemma U: the three steps of its docstring.  --mutate=lc_q, lc_c fail.
    --tk_build TABLE N0 LK OUT [RHO]
                       10.20: the unit-tail kernels (nu-free) of the exact majorant table of the orders <= N0 (rho = 13/10): H, Sb, E, G (lapse), R = (1 - G)^-1, Sa, Eb, Gb, GbSa, kSL, kH, bS, bH, to
                       index LK (arb 200 bits, pickled; `--tk_build exf99_2910.pkl 99 2890 tk2890.pkl 13/10`, 10 s).
    --tk_all KERNELS CRUDE TABLE
                       10.20: the facts F1 to F5, the envelope constants of every kernel past the table (u_i <= uh t_i (i + 1), i >= N = 500, by the convolution lemma and the recursion lemma, closed
                       from the table below I0 + 2 = 1003) and their gate on (I0, 2890), B0 + B1 + B2' at nu = 1437 for every odd nu >= 1437 and 2598 <= l < 1.81 nu (every factor nonincreasing
                       in nu), the planted over-scale of the envelope constants, the refined one-tail bound against the direct B1/D' of lz_eval, the Taylor bounds against the direct two-tail kernel.
                       --mutate=tk_env_small (kSL envelope / 10), tk_taylor_d (D = j' + 1 factors H_0), tk_wt_low (weighted bound / 100), tk_b1_half (refined bound / 2), tk_fact (F1 broken),
                       tk_deg (F5 with degree 2 j + 1), tk_b1_cold (c at the kernel index: B1/D' = 112), tk_kern (kSL x (1 + 1e-6)) exit 1; tk_b1_nos (the slot term dropped) is absorbed by the slack (exit 0).
    --tk_oos KERNELS CRUDE TABLE
                       10.20: the envelope of a table with fewer orders and a longer range (`--exact_fast 21 6000 ...`, `--tk_build ... 21 5900`): constants from the table below 1003, gate on (1003, 5900).
                       --mutate=tk_env_small, tk_h_small (H envelope / 10) fail the gate.
    --tk_second KERNELS CRUDE TABLE NU,NU,.. [direct]
                       10.20 step 5: B1/D' at l = ceil(1.81 nu) - 1, -2, -3 by the tables (arb) and by forward-mode dual numbers in mpmath (no resolvent, no convolution identity), gate 1e-30; with
                       `direct` also by the direct lz_eval where the table reaches l (bound / direct in [1, 3]).  --mutate=tk_second (second evaluation times 1.0001) fails.
    --tk_b2old TABLE NU,NU,..
                       10.20: B2/D' of 10.19 (weights W^n) on the diagonal l = ceil(1.81 nu) - 1: it grows like nu^2 and reaches 1 near nu = 6.5e13.  --tk_facts: F1 to F5 alone.
                       None of the 10.20 modes needs an 80-bit np.longdouble.
    --crude_consts     the explicit constants of Crude (10.10.2's, and Psi at nu = 5, 21, 99)
    --l0window NMAX NU,NU,.. MULT,MULT,..
                       the crude bound at l = L0 = MULT * nu over Ymax(L0), L0 <= 150.
Exit 0 when the mode passes, 1 when a gate fails.
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np                                                     # noqa: E402
from flint import acb, acb_mat, acb_poly, arb, arb_poly, ctx                                        # noqa: E402

import route3_late as RL                                               # noqa: E402
import route3_open as RO                                               # noqa: E402
import route3_signed as RS                                             # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
BAR = 0.0373                                                           # r_max^2 (10.14)
W = 2 * math.pi / 1.64389375


def fl(z):
    return RL.fl(z)


# ------------------------------------------------------------------------------------------------------------------------ the referee modes
def referee(path):
    tab = RO.Tab(path)
    K, J = tab.K, tab.J
    I, w = acb(0, 1), tab.wacb
    ok = True

    def a_(lam, j):
        al, be = (1 + I * lam * w) / 2, (2 + I * lam * w) / 2
        return (j + al) * (j + be) / (j + 1)

    sgn = -1 if MUT == "flip_b" else 1
    print(f"(a) x_{{l+1}} = a_l x_l - b_l with b from the dumped g, s (no E), {path}, K = {K}")
    worst = 0.0
    for nu in range(3, K + 1, 2):
        wc = 0.0
        for l in range(0, min(J - 2, 120)):
            c = (2 * l + 2 + I * nu * w) / (4 * (l + 1))
            b = acb(0)
            for k in range(2, nu, 2):
                m = nu - k
                for i in range(1, l + 1):
                    b += c * tab.g[k][i] * tab.s[m][l - i]
                for i in range(1, l + 2):
                    b += tab.g[k][i] * tab.x[m][l + 1 - i]
            res = tab.x[nu][l + 1] - a_(nu, l) * tab.x[nu][l] + sgn * b
            sc = max(fl(tab.x[nu][l + 1]), fl(a_(nu, l) * tab.x[nu][l]), fl(b))
            wc = max(wc, fl(res) / sc if sc > 0 else 0.0)
        worst = max(worst, wc)
    good = worst <= 1e-60
    ok &= good
    print(f"    worst relative defect over nu = 3..{K}, l < 120: {worst:.2e} ({'ok' if good else 'FAILS'}, bar 1e-60)")

    print("(b) the dump's g and s against the recursions of 10.10.1")
    x = {m: tab.x[m][:60] for m in range(1, K - 1, 2)}
    g, _, s = RL.true_tables(x, K, 50, w)
    wd = max(fl(g[k][i] - tab.g[k][i]) / max(fl(tab.g[k][i]), 1e-300) for k in g for i in range(1, 50))
    ws = max(fl(s[m][l] - tab.s[m][l]) / max(fl(tab.s[m][l]), 1e-300) for m in s for l in range(50))
    good = max(wd, ws) <= 1e-60
    ok &= good
    print(f"    g: {wd:.2e}, s: {ws:.2e} ({'ok' if good else 'FAILS'}, bar 1e-60)")

    print("(c) the self-contained majorant (float, L0 = 25) against the true |x_nu,l|, l < 25")
    M = RS.Maj(float(tab.w), 25)
    M.start()
    wmin = 1e300
    for nu in range(3, K + 1, 2):
        M.add_order(nu)
        r = min(M.X[nu][l] / fl(tab.x[nu][l]) for l in range(25))
        wmin = min(wmin, r)
        print(f"    nu = {nu:2d}: min over l of X/|x| = {r:.4f}")
    good = wmin >= 1.0
    ok &= good
    print(f"    smallest ratio {wmin:.4f} ({'ok' if good else 'FAILS'}, bar 1)")
    return ok


# ------------------------------------------------------------------------------------------------------------------------------ the arb table
class MajB(RS.MajA):
    """MajA with the late level in closed form.  The backward recursion is affine in the level: X(l) = Xbeta(l) + Xb B(l), B(l) = t_L0 / prod_{i=l}^{L0-1}
    |a_i|, so the smallest level with max_{l<L0} X(l)/t_l <= Xb is Xb* = max_l [Xbeta(l)/t_l] / (1 - B(l)/t_l) (every B(l)/t_l < 1 is asserted).  No float
    enters, so the level can fall below 1e-308 (nu > 450).  The level used is Xb* raised by 2^-100, and the peak is re-checked in arb."""

    def add_order(self, nu):
        for k in range(2, nu, 2):
            if k not in self.gh:
                self.build_lapse(k)
        beta = self.beta(nu)
        L0 = self.L0
        Xz = self.step(nu, arb(0), beta)
        pk = arb(0)
        prod = arb(1)
        Bt = [None] * L0
        for l in range(L0 - 1, -1, -1):
            prod = prod * self.amod(nu, l)
            Bt[l] = self.t[L0] / (self.t[l] * prod)
        for l in range(L0):
            d = 1 - Bt[l]
            if not d.lower() > 0:
                raise RuntimeError("B(l)/t_l >= 1: no consistent level")
            pk = max(pk, (Xz[l] / self.t[l] / d).upper())
        Xb = pk * (1 + arb(2) ** -100)
        if MUT == "level_big":
            Xb = Xb * arb(10) ** 30
        Xn, peak = self.peak(nu, Xb, beta)
        if MUT != "level_big" and not peak <= Xb:
            raise RuntimeError("late level is not self-consistent")
        self.X[nu] = Xn
        self.bnd[nu] = Xb
        self.build_S(nu)
        return Xn


def make_arb(L0=25, seed=None):
    M = MajB(L0)
    if seed is not None:
        M.X[1] = [seed * v for v in M.X[1]]
        M.Sh[1] = [seed * v for v in M.Sh[1]]
    return M


def seed_for_growth(rate=0.04):
    return arb(rate / 0.009226).sqrt()

class MajC(RS.MajA):
    """MajA with the late level given from outside: X_nu(l) = (X_nu(l+1) + beta_nu(l)) / |a^nu_l| backward from X_nu(L0) = Y t_{L0}, Y an upper bound of |u_nu(L0)|"""

    def add_order_level(self, nu, Y):
        for k in range(2, nu, 2):
            if k not in self.gh:
                self.build_lapse(k)
        beta = self.beta(nu)
        Xn = self.step(nu, Y, beta)
        Xz = self.step(nu, arb(0), beta)
        self.X[nu] = Xn
        self.bnd[nu] = Y
        self.build_S(nu)
        return Xn, 1 - Xz[0] / Xn[0]


def table_crude(N, L0, nmodel):
    """10.17 step 3b: the arb majorant table from x_1 alone at L0, with the late level of every order the PROVED bound Y_nu = X^bd_nu(L0) of Crude (not the fixed
    point X_b of --table): Lemma M then holds for every order <= N with no hypothesis but the model.  Per-step ratios X_nu(0) / X_{nu-2}(0) (upper / lower) against
    the bar r_max^2 = 0.0373 and the share of the level in X_nu(0).  If nmodel > 0 the majorant is also checked against the exact tables of Model (nu <= nmodel,
    l < L0): X_nu(l) >= |x_{nu,l}| for every l.  --mutate=tc_nolevel (Y = 0) must fail the domination gate."""
    Cr = Crude(N)
    ctx.prec = 200
    M = MajC(L0)
    Mo = Model(max(L0 + 60, 340), 700) if nmodel else None
    ctx.prec = 200
    print(f"arb 200 bits, majorant from x_1 alone at L0 = {L0}, level Y_nu = X^bd_nu(L0) of Crude, nu <= {N}")
    print("| nu | Y_nu | X_nu(0) (upper) | level share of X_nu(0) | per step (upper/lower) | min over l < L0 of X_nu(l) / \\|x_{nu,l}\\| |")
    print("|---|---|---|---|---|---|")
    ok, prev, worst, wnu, maxshare = True, None, 0.0, 0, 0.0
    for nu in range(3, N + 1, 2):
        Cr.add_order(nu)
        Y = xbd_at(Cr, nu, L0).upper()
        if MUT == "tc_nolevel":
            Y = arb(0)
        Xn, share = M.add_order_level(nu, arb(Y))
        sh = float(share.upper().mid().str(8, radius=False))
        maxshare = max(maxshare, sh)
        st = None
        if prev is not None:
            st = float((Xn[0].upper() / prev.lower()).mid().str(12, radius=False))
            if nu >= 21 and st > worst:
                worst, wnu = st, nu
        prev = Xn[0]
        dom = ""
        if Mo is not None and nu <= nmodel:
            ctx.prec = 700
            Mo.add_order(nu)
            ratios = [float((Xn[l].lower() / abs(Mo.x[nu][l]).upper()).mid().str(10, radius=False)) for l in range(L0)]
            ctx.prec = 200
            r = min(ratios)
            ok &= r >= 1.0
            dom = f"{r:.3f}{'' if r >= 1.0 else ' FAILS'}"
        if nu in (3, 5, 9, 13, 17, 21, 31, 41, 51, 61, 71, 81, 91, 99) or nu == N:
            print(f"| {nu} | {float(Y.mid().str(5, radius=False)):.3e} | {Xn[0].upper().str(6, radius=False)} | {sh:.1e} | {'' if st is None else format(st, '.6f')} | {dom} |", flush=True)
    good = worst <= 0.0373
    ok &= good
    print(f"largest per-step upper bound over nu = 21..{N}: {worst:.7f} (at nu = {wnu}) against r_max^2 = 0.0373: {'ok' if good else 'FAILS'}; largest level share {maxshare:.2e}")
    return ok



def table(N):
    seed = seed_for_growth() if MUT == "grow" else None
    M = make_arb(25, seed)
    print(f"arb 200 bits, plain majorant from x_1 alone, L0 = 25, nu <= {N}; omega = {M.w.str(15, radius=False)}")
    prev, worst, wnu = None, 0.0, 0
    rows = []
    for nu in range(3, N + 1, 2):
        Xn = M.add_order(nu)
        x0 = Xn[0]
        if prev is not None and nu >= 21:
            rr = x0.upper() / prev.lower()
            st = float(rr.mid().str(12, radius=False)) if rr.is_finite() else float('inf')
            if st > worst:
                worst, wnu = st, nu
            if nu in (21, 31, 51, 99, 151, 201, 301, 401, 501, 701, 1001) or nu == N:
                rows.append((nu, x0.upper().str(8, radius=False), st))
        prev = x0
    print("| nu | X_nu(0) (upper) | per step (upper/lower) |")
    print("|---|---|---|")
    for nu, v, st in rows:
        print(f"| {nu} | {v} | {st:.7f} |")
    ok = worst <= BAR
    print(f"largest per-step bound over nu = 21..{N}: {worst:.7f} (at nu = {wnu}) against {BAR} (= r_max^2): {'ok' if ok else 'FAILS'}")
    return ok


# --------------------------------------------------------------------------------------------------------------------------- the template
def parse_q(s):
    if "/" in s:
        a, b = s.split("/")
        return arb(int(a)) / int(b)
    return arb(s)


def template(N0, N1, Qs, P, infl, hook=None):
    Q = parse_q(Qs)
    if MUT == "q_low":
        Q = arb("0.009")
    seed = seed_for_growth() if MUT == "grow" else None
    M = make_arb(25, seed)
    L0, N = M.L0, M.N
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    xN = M.X[N0][0].upper()
    ls = range(N)
    u = []
    for l in ls:
        v = max(float((M.X[m][l] / (M.X[m][0] * arb(m) ** (2 * l))).upper().str(17, radius=False)) for m in range(61, N0 + 1, 2))
        u.append(arb(v * infl))
    print(f"template: N0 = {N0}, N1 = {N1}, Q = {Q.str(8, radius=False)}, P = {P}, INFL = {infl}; x_N0 = {xN.str(8, radius=False)}; u_0..4 = "
          + ", ".join(v.str(6, radius=False) for v in u[:5]))
    worst0, worstS, first, worstZ = 0.0, 0.0, None, 0.0
    for nu in range(N0 + 2, N1 + 1, 2):
        T = [xN * Q ** ((nu - N0) // 2) * (arb(N0) / nu) ** P * u[l] * arb(nu) ** (2 * l) for l in ls]
        for k in range(2, nu, 2):
            if k not in M.gh:
                M.build_lapse(k)
        beta = M.beta(nu)
        if hook is not None:
            hook(nu, T, beta, M, u, xN)
        Xb = T[L0] / M.t[L0]
        Xn = M.step(nu, Xb, beta)
        r0 = float((Xn[0].upper() / T[0].lower()).mid().str(10, radius=False))
        rs = max(float((Xn[l].upper() / T[l].lower()).mid().str(10, radius=False)) for l in range(L0))
        zr = max(float((beta[l] / (M.amod(nu, l) * T[l] - T[l + 1]).lower()).upper().str(10, radius=False)) for l in range(L0))
        worst0, worstS = max(worst0, r0), max(worstS, rs)
        worstZ = max(worstZ, zr)
        if (max(r0, rs) > 1.0) and first is None:
            first = (nu, r0, rs)
        if nu in (N0 + 2, N0 + 4, N0 + 22, N0 + 102, N0 + 202, 301, 401, 501, 1001, 2001, 3001, 4001) or nu == N1:
            print(f"  nu = {nu}: X_nu(0)/template = {r0:.5g}, worst X(l)/template(l) over l < {L0} = {rs:.5g}, "
                  f"worst beta(l)/(|a|T(l)-T(l+1)) = {zr:.5g}", flush=True)
        M.X[nu] = T
        M.build_S(nu)
    ok = first is None
    print(f"worst X(0)/template over the range: {worst0:.5g}; worst shape ratio: {worstS:.5g}; worst beta/margin: {worstZ:.5g}"
          + ("" if ok else f"; FIRST FAILURE at nu = {first[0]} (X0 ratio {first[1]:.5g}, shape ratio {first[2]:.5g})"))
    print(("closes" if ok else "does not close") + f" for every odd nu in ({N0}, {N1}] (finite range; conditional on H1 at L0 = {L0} with the level template(L0))")
    return ok


# --------------------------------------------------------------------------------------------------------------------------------- H1 scan
def h1scan(path, N, L0s):
    tab = RO.Tab(path)
    K, J = tab.K, tab.J
    ok = True
    for L0 in L0s:
        M = RS.Maj(float(tab.w), L0)
        M.start()
        print(f"L0 = {L0}: Ymax = level (units of t_L0) that moves X_nu(0) by 1%; Xb = the fixed point; true = |x_nu,L0| / t_L0 (dump, nu <= {K})")
        print("| nu | X_nu(0) | Ymax | Xb | Ymax/Xb | true | true/Ymax |")
        print("|---|---|---|---|---|---|---|")
        for nu in range(3, N + 1, 2):
            M.add_order(nu)
            beta = M.beta(nu)
            Xz = M.step(nu, 0.0, beta)[0][0]
            B = M.t[L0] / float(np.prod([M.amod(nu, l) for l in range(L0)]))
            Ymax = 0.01 * Xz / B
            Xb = float(max(M.X[nu][:L0] / M.t[:L0])) * (1e30 if MUT == "level_big" else 1.0)
            tr = fl(tab.x[nu][L0] / tab.T1[L0]) if nu <= K and L0 < J else None
            good = Xb <= Ymax and (tr is None or tr <= Ymax)
            ok &= good
            if nu in (3, 9, 17, 21, 41, 61, 81, 99) or nu == N:
                print(f"| {nu} | {Xz:.3e} | {Ymax:.3e} | {Xb:.3e} | {Ymax / Xb:.2e}{'' if good else ' FAILS'} | {'' if tr is None else format(tr, '.3e')} | {'' if tr is None else format(tr / Ymax, '.1e')} |")
    return ok


def l0drift(N, L0s):
    """the self-contained float majorant at several L0: the per-step ratio and the drift of X_nu(0) and of the late levels (10.15, item 3)"""
    ok = True
    print("| L0 | max per-step ratio nu = 21..N | X_3(0) | X_N(0) | Xb_3 | Xb_5 |")
    print("|---|---|---|---|---|---|")
    for L0 in L0s:
        with np.errstate(all="ignore"):
            M = RS.Maj(W, L0)
            M.start()
            for nu in range(3, N + 1, 2):
                M.add_order(nu)
            r = max(M.X[nu][0] / M.X[nu - 2][0] for nu in range(21, N + 1, 2))
            xb3 = float(max(M.X[3][:L0] / M.t[:L0]))
            xb5 = float(max(M.X[5][:L0] / M.t[:L0]))
        good = bool(np.isfinite(r)) and r <= BAR
        ok &= good
        print(f"| {L0} | {r:.7f}{'' if good else ' FAILS'} | {M.X[3][0]:.6e} | {M.X[N][0]:.6e} | {xb3:.4f} | {xb5:.4f} |")
    return ok


def peak(path):
    """where the true u_nu(l) = x_{nu,l} / T^1_l peaks, against the arb run's L0 = 25 (item 4)"""
    tab = RO.Tab(path)
    M = RS.Maj(float(tab.w), 25)
    M.start()
    print("| nu | true peak l* | peak / Xb | u(25) / Xb | u(J-1) / Xb | majorant peak l |")
    print("|---|---|---|---|---|---|")
    for nu in range(3, tab.K + 1, 2):
        M.add_order(nu)
        Xb = float(max(M.X[nu][:25] / M.t[:25]))
        u = np.array([fl(tab.x[nu][l] / tab.T1[l]) for l in range(tab.J)])
        ls = int(np.argmax(u))
        print(f"| {nu} | {ls} | {u[ls] / Xb:.3g} | {u[25] / Xb:.3g} | {u[-1] / Xb:.3g} | {int(np.argmax(M.X[nu][:25] / M.t[:25]))} |")
    return True


def linshare(N0, N1, Qs, P, infl):
    """numerical evidence for 10.15.2: the template-level order nu (late level 0) split by the number of tail factors: none (lam = 0), exactly one
    (the slope at lam = 1e-3), two or more (the rest at lam = 1); the tail inputs (orders > N0) scaled by lam"""
    Q = parse_q(Qs)
    res = {}
    for lam in (arb(0), arb(1) / 1000, arb(1)):
        M = make_arb(25)
        L0, N = M.L0, M.N
        for nu in range(3, N0 + 1, 2):
            M.add_order(nu)
        xN = M.X[N0][0].upper()
        u = [arb(max(float((M.X[m][l] / (M.X[m][0] * arb(m) ** (2 * l))).upper().str(17, radius=False)) for m in range(61, N0 + 1, 2)) * infl) for l in range(N)]
        for nu in range(N0 + 2, N1 + 1, 2):
            T = [xN * Q ** ((nu - N0) // 2) * (arb(N0) / nu) ** P * u[l] * arb(nu) ** (2 * l) for l in range(N)]
            for k in range(2, nu, 2):
                if k not in M.gh:
                    M.build_lapse(k)
            val = M.step(nu, arb(0), M.beta(nu))[0]
            if nu in (101, 201, 501, 1001, N1):
                res[(float(lam.mid().str(3, radius=False)), nu)] = (val, T[0])
            M.X[nu] = [lam * v for v in T]
            M.build_S(nu)
    print("| nu | no tail factor | exactly one | two or more | (shares of the template value x^T_nu) |")
    print("|---|---|---|---|---|")
    ok = True
    for nu in sorted({k[1] for k in res}):
        v0, T0 = res[(0.0, nu)]
        v1, _ = res[(0.001, nu)]
        vf, _ = res[(1.0, nu)]
        lin = (v1 - v0) / (arb(1) / 1000)
        quad = vf - v0 - lin
        f = lambda z: float((z / T0).mid().str(6, radius=False))
        print(f"| {nu} | {f(v0):.3e} | {f(lin):.3e} | {f(quad):.3e} | |")
        if nu >= 201:
            ok &= f(quad) <= 1e-9 * f(lin) and f(v0) <= 1e-9 * f(lin)
    return ok


def tailconst(N0, Qs):
    """the constants of the tail bound of 10.15.2: C = x_N0 Q^(-N0/2), ||h||_1 = sum_{m <= N0} X_m(0) Q^(-m/2), and ||h||_1^50 (pigeonhole, n = 51 factors)"""
    Q = parse_q(Qs)
    M = make_arb(25)
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    rq = Q.sqrt()
    C = M.X[N0][0] * rq ** (-N0)
    h = sum((M.X[m][0] * rq ** (-m) for m in range(1, N0 + 1, 2)), arb(0))
    print(f"Q = {Q.str(6, radius=False)}: C = {C.upper().str(6, radius=False)}, ||h||_1 = {h.upper().str(6, radius=False)}, ||h||_1^50 = {(h ** 50).upper().str(4, radius=False)}")
    return True


# ----------------------------------------------------------------------------------------------------------------------------- Lemma Z
class T3:
    """a + lam b + R for lam = T3.lam > 0: a, b, R >= 0 arb balls, R = the part of degree >= 2 in lam, evaluated at lam.  Every operation keeps the three
    parts nonnegative (no subtraction), so there is no cancellation: a = the value with no tail factor, b = the coefficient of exactly one tail factor,
    R = what two or more tail factors add."""
    lam = arb(0)

    def __init__(self, a, b=None, r=None):
        self.a = a
        self.b = arb(0) if b is None else b
        self.r = arb(0) if r is None else r

    def __add__(self, o):
        return T3(self.a + o.a, self.b + o.b, self.r + o.r)

    def __mul__(self, o):
        if not isinstance(o, T3):
            return T3(self.a * o, self.b * o, self.r * o)
        lam = T3.lam
        return T3(self.a * o.a, self.a * o.b + o.a * self.b,
                  self.a * o.r + o.a * self.r + lam * lam * self.b * o.b + lam * self.b * o.r + lam * o.b * self.r + self.r * o.r)


def lz_sum(xs):
    out = T3(arb(0))
    for x in xs:
        out = out + x
    return out


def lz_eval(M, u, nu, eps, lam, N0):
    """beta_nu(j), j < L0, as T3: the recursion of Maj.beta with every order summed at once and scaled by eps^order (the total order is dropped, so
    every monomial of beta_nu with the exact orders <= N0 is counted, times eps^(its exact order)), the odd tables being the exact table plus one
    'tail' table lam * tau, tau(l) = u_l nu^(2l) (the template without C q^(m/2) w_m), and the nu-dependent factors c_j, |2l+1+i m w| (tail m <= nu)
    replaced by their upper bounds at nu.  H = sum of odd X, E = (H*H)/4 shifted, G = lapse (all even orders), Sh = S-hat."""
    T3.lam = lam
    L, w = M.L0, M.w
    nuA = arb(nu)
    pw = {r: eps ** r for r in range(1, N0 + 1, 2)}
    tau = [u[l] * nuA ** (2 * l) for l in range(L + 1)]
    tail_mod = 1 if MUT not in ("lz_dropslot", "lz_dropS") else 0
    H, Sb = [], []
    for l in range(L + 1):
        hx = sum((M.X[r][l] * pw[r] for r in range(1, N0 + 1, 2)), arb(0))
        sx = sum((((2 * l + 1) ** 2 + (r * w) ** 2).sqrt() * M.X[r][l] * pw[r] for r in range(1, N0 + 1, 2)), arb(0))
        H.append(T3(hx, tau[l] if MUT != "lz_dropslot" else arb(0)))
        Sb.append(T3(sx, tau[l] * (2 * l + 1 + w * nuA) * tail_mod))
    E = [None] * (L + 1)
    G = [None] * (L + 1)
    for i in range(1, L + 1):
        Hl = [T3(h.a) for h in H] if MUT == "lz_dropE" else H
        E[i] = lz_sum(Hl[a] * Hl[i - 1 - a] for a in range(i)) * (arb(1) / 4)
        G[i] = (E[i] + lz_sum(G[a] * E[i - a] for a in range(1, i))) * (arb(1) / (2 * i))
    Sa = []
    for l in range(L + 1):
        Sa.append(Sb[l] + lz_sum(G[i] * Sa[l - i] for i in range(1, l + 1)))
    out = []
    for j in range(L):
        c = (2 * j + 2 + nuA * w) / (4 * (j + 1))
        v = lz_sum(G[i] * Sa[j - i] for i in range(1, j + 1)) * c + lz_sum(G[i] * (T3(H[j + 1 - i].a) if MUT == "lz_dropB" else H[j + 1 - i]) for i in range(1, j + 2))
        out.append(v)
    return out


def lz_consts(M, N0, Qs, P, infl):
    Q = parse_q(Qs)
    if MUT == "lz_qlow":
        Q = arb("0.009")
    xN = M.X[N0][0].upper()
    u = [arb(max(float((M.X[m][l] / (M.X[m][0] * arb(m) ** (2 * l))).upper().str(17, radius=False)) for m in range(61, N0 + 1, 2)) * infl)
         for l in range(M.N)]
    C = xN * Q.sqrt() ** (-N0)
    return Q, xN, u, C


def lz_Sw(nu, rho, P):
    """sum over the exact order s = 2, 4, .. nu - 101 of rho^-s ((nu)/(nu - s))^P; for P = 0 it is the sum of rho^-s"""
    tot = arb(0)
    for s in range(2, nu - 100, 2):
        tot += arb(rho) ** (-s) * (arb(nu) / (nu - s)) ** P
    return tot


def lz_bound(M, u, C, Q, N0, P, nu, rho, eps, W, Sw=None):
    """for odd nu: the bound on beta_nu(l)/(C q^(nu/2) w_nu nu^(2l+2)) from one tail factor (B1) and from two or more (B2), and the margin D_l
    = (w^2/(4(l+1))) u_l - u_{l+1} (|a^nu_l| >= nu^2 w^2 / (4 (l+1)))"""
    L = M.L0
    lam = C * W
    bt = lz_eval(M, u, nu, eps, lam, N0)
    Sw = lz_Sw(nu, rho, P) if Sw is None else Sw
    wnu = (arb(N0) / nu) ** P
    B1, B2, D = [], [], []
    for l in range(L):
        den = arb(nu) ** (2 * l + 2)
        B1.append(Sw * bt[l].b / den)
        B2.append(bt[l].r / (C * wnu * den))
        D.append(M.w * M.w * u[l] / (4 * (l + 1)) - u[l + 1])
    B0 = [bt[l].a * arb(rho) ** (-nu) / (C * wnu * arb(nu) ** (2 * l + 2)) for l in range(L)]
    return B1, B2, D, bt, Sw, B0


def direct_lin(N0, nus, Qs, P, infl, mu):
    """the one-tail linear response of beta_nu(l), from the direct recursion: the template orders above N0 scaled by lam (0 and mu), the lower
    orders by the same recursion; returns {nu: [(beta(mu) - beta(0)) / mu for l < L0]} for nu in nus (the same construction as linshare)"""
    Q = parse_q(Qs)
    if MUT == "lz_qlow":
        Q = arb("0.009")
    out = {}
    base = {}
    for lam in (arb(0), mu):
        M = make_arb(25)
        L0, N = M.L0, M.N
        for nu in range(3, N0 + 1, 2):
            M.add_order(nu)
        xN = M.X[N0][0].upper()
        u = [arb(max(float((M.X[m][l] / (M.X[m][0] * arb(m) ** (2 * l))).upper().str(17, radius=False)) for m in range(61, N0 + 1, 2)) * infl) for l in range(N)]
        for nu in range(N0 + 2, max(nus) + 1, 2):
            T = [xN * Q ** ((nu - N0) // 2) * (arb(N0) / nu) ** P * u[l] * arb(nu) ** (2 * l) for l in range(N)]
            for k in range(2, nu, 2):
                if k not in M.gh:
                    M.build_lapse(k)
            if nu in nus:
                beta = M.beta(nu)
                if lam == 0:
                    base[nu] = beta
                else:
                    out[nu] = [(beta[l] - base[nu][l]) / mu for l in range(L0)]
            M.X[nu] = [lam * v for v in T]
            M.build_S(nu)
    return out


def lemmaz(N0, Qs, P, infl, rho_s, nu0_s, nu1, directs):
    rho = parse_q(rho_s)
    nu0 = int(nu0_s)
    P = int(P)
    if MUT == "lz_wexp0":
        P = 0
    M = make_arb(25)
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    Q, xN, u, C = lz_consts(M, N0, Qs, P, infl)
    eps = rho * Q.sqrt() ** (-1)
    ok = True
    print(f"Lemma Z: N0 = {N0}, Q = {Q.str(8, radius=False)}, P = {P}, INFL = {infl}, rho = {rho.str(6, radius=False)} (scale eps = rho q^(-1/2) = "
          f"{eps.str(8, radius=False)}), nu0 = {nu0}; C = x_N0 q^(-N0/2) = {C.str(8, radius=False)}")
    # (1) the shape margin D_l > 0 and the constants
    fr = [1 - 4 * (l + 1) * u[l + 1] / (M.w * M.w * u[l]) for l in range(M.L0)]
    lmin = min(range(M.L0), key=lambda l: float(fr[l].mid().str(8, radius=False)))
    print(f"shape margin D_l = (w^2/(4(l+1))) u_l - u_(l+1): D_l/((w^2/(4(l+1))) u_l) is at least {float(fr[lmin].str(6, radius=False)):.4g} (at l = {lmin}) over l < {M.L0}"
          f"{'' if fr[lmin] > 0 else ' FAILS'}")
    ok &= bool(fr[lmin] > 0)
    W = (arb(N0) ** 2 / (2 * N0)) if P > 1 else arb(nu0) / 2
    print(f"W = sum over odd m > N0 of w_m <= {W.str(8, radius=False)}" + ("" if P > 1 else "  (P <= 1: the sum of w_m grows like nu: W = nu0/2, not uniform)"))
    Sinf = 4 / (rho * rho - 1)
    # (2) the bound at nu0 and at larger nu: B1 and B2 are polynomials in 1/nu with nonnegative coefficients, so the value at nu0 bounds every nu >= nu0
    Sinf = 4 / (rho * rho - 1)
    tiny = arb(nu0) ** 3 * rho ** (-(nu0 // 2)) / (2 * 101 ** 2)
    print(f"S_w(nu) <= 4/(rho^2 - 1) + nu^3 rho^(-nu/2)/(2 101^2) for every nu (hand: nu/(nu - s) <= 2 for s <= nu/2); the last term at nu0 is "
          f"{float(tiny.str(3, radius=False)):.2e} and falls with nu")
    ok &= bool(tiny < arb(10) ** -50)
    prev = None
    nus = [nu0, 2 * nu0 + 1, 4 * nu0 + 1, 10 * nu0 + 1, 10 ** 5 + 1, 10 ** 6 + 1, 10 ** 8 + 1, 10 ** 12 + 1]
    print("| nu | max_l B1/D | max_l B2/D | max_l (B1+B2)/D (at l) | S_w used |")
    print("|---|---|---|---|---|")
    for nu in nus:
        Wn = W if P > 1 else arb(nu) / 2
        B1, B2, D, bt, Sw, B0 = lz_bound(M, u, C, Q, N0, P, nu, rho, eps, Wn, Sw=arb(Sinf) + arb(10) ** -50)
        assert all(d.lower() > 0 for d in D), "shape margin D_l <= 0"
        rat = [((B1[l] + B2[l]) / D[l]).upper() for l in range(M.L0)]
        r1 = max((B1[l] / D[l]).upper() for l in range(M.L0))
        r2 = max((B2[l] / D[l]).upper() for l in range(M.L0))
        lmax = max(range(M.L0), key=lambda l: float(rat[l].mid().str(8, radius=False)))
        rm = rat[lmax]
        print(f"| {nu} | {float(r1.str(6, radius=False)):.4g} | {float(r2.str(6, radius=False)):.4g} | {float(rm.str(6, radius=False)):.4g} ({lmax}) | "
              f"{float(Sw.str(6, radius=False)):.5g} |")
        good = bool(rm < 1) and (prev is None or bool(rm <= prev * (1 + arb(10) ** -9)))
        ok &= good
        prev = rm
    print(f"gate 1: (B1 + B2)/D < 1 at every checked nu and nonincreasing in nu: {'ok' if ok else 'FAILS'}")
    # (2b) with the no-tail part B0 too: nothing is assumed about the counting, and the range starts lower.  S_w <= Sinf + tiny(nu), both falling with nu.
    print("| nu | max_l B0/D (no tail factor) | max_l B1/D | max_l B2/D | max_l (B0 + B1 + B2)/D (at l), S_w <= 4/(rho^2-1) + nu^3 rho^(-nu/2)/(2 101^2) |")
    print("|---|---|---|---|---|")
    prev = None
    for nu in sorted({201, 301, 401, 501, 1001, 2001, 3001, 5101, 10 ** 5 + 1, 10 ** 8 + 1}):
        Wn = W if P > 1 else arb(nu) / 2
        S_ = arb(Sinf) + arb(nu) ** 3 * rho ** (-(nu // 2)) / (2 * 101 ** 2)
        B1, B2, D, bt, Sw, B0 = lz_bound(M, u, C, Q, N0, P, nu, rho, eps, Wn, Sw=S_)
        r0 = max((B0[l] / D[l]).upper() for l in range(M.L0))
        rat = [((B0[l] + B1[l] + B2[l]) / D[l]).upper() for l in range(M.L0)]
        lmax = max(range(M.L0), key=lambda l: float(rat[l].mid().str(8, radius=False)))
        r1 = max((B1[l] / D[l]).upper() for l in range(M.L0))
        r2 = max((B2[l] / D[l]).upper() for l in range(M.L0))
        print(f"| {nu} | {r0.str(4, radius=False)} | {r1.str(4, radius=False)} | {r2.str(4, radius=False)} | {rat[lmax].str(4, radius=False)} ({lmax}) |")
        if nu >= nu1:
            good = bool(rat[lmax] < 1) and (prev is None or bool(rat[lmax] <= prev * (1 + arb(10) ** -9)))
            ok &= good
            prev = rat[lmax]
    print(f"gate 3: (B0 + B1 + B2)/D < 1 at nu1 = {nu1} and at every larger nu listed, nonincreasing: {'ok' if ok else 'FAILS'}")
    # (3) domination of the direct table
    if directs:
        res = {}
        res2 = {}

        def hook(nu, T, beta, M2, u2, xN2):
            if nu not in directs:
                return
            Wn = W if P > 1 else arb(nu) / 2
            lam = C * Wn
            bt = lz_eval(M, u, nu, eps, lam, N0)
            Sw = lz_Sw(nu, rho, P)
            wnu = (arb(N0) / nu) ** P
            qn = Q ** ((nu) // 2) * Q.sqrt()
            a0 = [bt[l].a * eps ** (-nu) for l in range(M.L0)]
            ub = [a0[l] + C * qn * wnu * Sw * bt[l].b + qn * bt[l].r for l in range(M.L0)]
            res[nu] = [(ub[l] / beta[l]).lower() for l in range(M.L0)]

        template(N0, max(directs), Qs, P, infl, hook=hook)
        mu = arb(1) / 10 ** 6
        lin = direct_lin(N0, [d for d in directs if d >= 201], Qs, P, infl, mu)
        for nu in sorted(lin):
            Wn = W if P > 1 else arb(nu) / 2
            bt = lz_eval(M, u, nu, eps, C * Wn, N0)
            Sw = lz_Sw(nu, rho, P)
            wnu = (arb(N0) / nu) ** P
            qn = Q ** (nu // 2) * Q.sqrt()
            res2[nu] = [(C * qn * wnu * Sw * bt[l].b / lin[nu][l]).lower() for l in range(M.L0)]
        print("| nu | min_l bound(l)/direct beta(l) | at l | bound/direct at l = 0 |")
        print("|---|---|---|---|")
        for nu in sorted(res):
            mn = min(range(M.L0), key=lambda l: float(res[nu][l].mid().str(8, radius=False)))
            good = bool(res[nu][mn] >= 1)
            ok &= good
            print(f"| {nu} | {float(res[nu][mn].str(6, radius=False)):.4g}{'' if good else ' FAILS'} | {mn} | {float(res[nu][0].str(6, radius=False)):.4g} |")
        print(f"gate 2: the bound dominates the direct beta_nu(l) for every l < {M.L0} at each nu above: {'ok' if ok else 'FAILS'}")
        print("| nu | min_l (one-tail kernel bound C q^(nu/2) w_nu S_w b_l) / (direct linear response) | at l |")
        print("|---|---|---|")
        for nu in sorted(res2):
            mn = min(range(M.L0), key=lambda l: float(res2[nu][l].mid().str(8, radius=False)))
            good = bool(res2[nu][mn] >= 1)
            ok &= good
            print(f"| {nu} | {float(res2[nu][mn].str(6, radius=False)):.4g}{'' if good else ' FAILS'} | {mn} |")
        print(f"gate 2b: the one-tail kernel dominates the direct linear response (mu = 1e-6) for every l: {'ok' if ok else 'FAILS'}")
    return ok


def rho_size(L0, nus):
    """log10 of 1/|rho_L0| = |T^nu_L0 / T^1_L0| (the unit change from theta = R/(K rho) to u = x/T^1 in 10.16.4), float64 sums of logs"""
    print("| L0 | nu | log10 \\|T^nu_L0 / T^1_L0\\| |")
    print("|---|---|---|")

    def lg(nu):
        w2 = (nu * W / 2) ** 2
        return sum(0.5 * math.log10(((i + .5) ** 2 + w2) * ((i + 1) ** 2 + w2)) - math.log10(i + 1) for i in range(L0))
    for nu in nus:
        print(f"| {L0} | {nu} | {lg(nu) - lg(1):.1f} |")
    return True

# ---------------------------------------------------------------------------------------------------------- the exact tuned tables (10.17)
def _cv(A, B, N):
    c = (A * B).coeffs()
    return (c + [acb(0)] * N)[:N]


def fit_c(pts, n_use):
    """c = lim c_J, with c_J = c - rho_J (a_1/J + a_2/J^2 + ... + a_n/J^n): R_J/T^nu_J = rho_J theta_J, theta_J a series in 1/J (the phase of rho_J turns with J,
    so c_J itself has no series in 1/J).  Exact interpolation through the n_use + 1 points (J, c_J, rho_J) with the largest J; returns c"""
    P = pts[-(n_use + 1):]
    n = len(P)
    J0, r0 = P[-1][0], P[-1][2]
    M = acb_mat(n, n)
    for i, (J, cj, rj) in enumerate(P):
        M[i, 0] = 1
        h = arb(J0) / J
        hk = h
        for k in range(1, n):
            M[i, k] = -(rj / r0) * hk
            hk = hk * h
    y = acb_mat([[cj] for _, cj, _ in P])
    return M.solve(y, algorithm="approx")[0, 0]


class Model:
    """The tuned tables x_nu (nu odd) of the model of 10.10.4, from x_1 = -i T^1 alone: the lapses and s by the recursions of 10.10.1, the plain
    recursion x_{l+1} = a^nu_l x_l - b_l, and the constant c of x = x^p + c T^nu from the limit of R_J / T^nu_J = (x_J + sum E x_{m,J}) / T^nu_J (the
    tuning of 10.9.3 step 3), by Richardson in 1/J.  acb at prec bits; table length N (l = 0 .. N-1)."""

    def __init__(self, N, prec, step=10, nrich=20):
        ctx.prec = prec
        self.N, self.prec, self.step, self.nrich = N, prec, step, nrich
        self.w = acb(2 * arb.pi() / arb("1.64389375"))
        self.I = acb(0, 1)
        self.T1 = RL.Tab.kummer_acb(1, N, self.w)
        x1 = [acb(0, -1) * t for t in self.T1[:N]]
        self.x = {1: x1}
        self.xp = {1: acb_poly(x1)}
        self.s = {1: [(2 * l + 1 + self.I * self.w) * x1[l] for l in range(N)]}
        self.sp = {1: acb_poly(self.s[1])}
        self.g, self.e, self.gp, self.ep = {}, {}, {}, {}
        self.P, self.E, self.q = {}, {0: acb(1)}, {1: acb(0, -1)}
        self.cerr, self.bcheck, self.b = {}, {}, {}

    def add_lapse(self, k):
        N, zero = self.N, acb(0)
        acc = [zero] * N
        for k1 in range(1, k, 2):
            c = _cv(self.xp[k1], self.xp[k - k1], N)
            for n in range(N - 1):
                acc[n + 1] = acc[n + 1] + c[n] / 4
        nest = [zero] * N
        for k1 in range(2, k - 1, 2):
            c = _cv(self.gp[k1], self.ep[k - k1], N)
            nest = [a + b for a, b in zip(nest, c)]
        self.e[k], self.ep[k] = acc, acb_poly(acc)
        g = [zero] + [(acc[i] + nest[i]) / (2 * i) for i in range(1, N)]
        self.g[k], self.gp[k] = g, acb_poly(g)
        self.P[k] = 2 * g[1] / (self.I * k * self.w)
        self.E[k] = -sum((m * self.P[m] * self.E[k - m] for m in range(2, k + 1, 2)), acb(0)) / k

    def add_s(self, m):
        N = self.N
        Ss = [acb(0)] * N
        for k in range(2, m, 2):
            c = _cv(self.gp[k], self.sp[m - k], N)
            Ss = [a + b for a, b in zip(Ss, c)]
        s = [(2 * l + 1 + self.I * m * self.w) * self.x[m][l] - Ss[l] for l in range(N)]
        self.s[m], self.sp[m] = s, acb_poly(s)

    def add_order(self, nu):
        """x_nu, using the lapses k <= nu - 1 and s_m, m <= nu - 2.  Returns x_{nu,0}; self.cerr[nu] is the spread of the extrapolation (two orders)"""
        N, I, w = self.N, self.I, self.w
        self.add_lapse(nu - 1)
        if nu - 2 >= 3:
            self.add_s(nu - 2)
        A = [acb(0)] * N
        B = [acb(0)] * N
        for k in range(2, nu, 2):
            m = nu - k
            ca = _cv(self.gp[k], self.sp[m], N)
            cb = _cv(self.gp[k], self.xp[m], N)
            A = [a + b for a, b in zip(A, ca)]
            B = [a + b for a, b in zip(B, cb)]
        al, be = (1 + I * nu * w) / 2, (2 + I * nu * w) / 2
        Tn = RL.Tab.kummer_acb(nu, N, w)
        xq = [acb(0)]
        bl = []
        for l in range(N - 1):
            b = (2 * l + 2 + I * nu * w) / (4 * (l + 1)) * A[l] + B[l + 1]
            bl.append(b)
            xq.append((l + al) * (l + be) / (l + 1) * xq[l] - b)
        self.b[nu] = bl
        Rp = [xq[l] + sum((self.E[nu - m] * self.x[m][l] for m in range(1, nu - 1, 2)), acb(0)) for l in range(N)]
        cJ = [-Rp[l] / Tn[l] for l in range(N)]
        top = N - 1
        pts = [(top - self.step * i, cJ[top - self.step * i], self.T1[top - self.step * i] / Tn[top - self.step * i]) for i in range(self.nrich, -1, -1)]
        if MUT == "ex_plainfit":                            # c_J as a plain series in 1/J: the phase of rho_J is ignored
            pts = [(J, cj, acb(1)) for J, cj, _ in pts]
        c1 = fit_c(pts, self.nrich)
        c2 = fit_c(pts, self.nrich - 4)
        if MUT == "ex_notune":                              # the tuning constant left out
            c1 = acb(0)
        self.cerr[nu] = abs(c1 - c2)
        x = [xq[l] + c1 * Tn[l] for l in range(N)]
        self.x[nu], self.xp[nu] = x, acb_poly(x)
        self.q[nu] = -sum((self.E[nu - m] * self.q[m] for m in range(1, nu - 1, 2)), acb(0))
        # the other way: backward from the top with the crude start x = q T^1 (the error shrinks by rho_top / rho_l going down; no c is used)
        y = [None] * N
        y[N - 1] = self.q[nu] * self.T1[N - 1]
        for l in range(N - 2, -1, -1):
            b = (2 * l + 2 + I * nu * w) / (4 * (l + 1)) * A[l] + B[l + 1]
            y[l] = (y[l + 1] + b) / ((l + al) * (l + be) / (l + 1))
        self.bcheck[nu] = {l: fl((y[l] - x[l]) / abs(x[l])) for l in (0, 25, 50, 100)}
        return x[0]

    def u(self, nu, l):
        return self.x[nu][l] / self.T1[l]


def exact_check(path, N, prec, nmax):
    """build the tables from x_1 alone and compare x_{nu,0} and the whole table with the dump (nu <= K)"""
    import time
    tab = RO.Tab(path)
    t0 = time.time()
    Mo = Model(N, prec)
    print(f"N = {N}, prec = {prec}; dump K = {tab.K}, J = {tab.J}; omega: model {Mo.w.real.str(25, radius=False)}, dump {tab.wacb.real.str(25, radius=False)}")
    print("| nu | x_{nu,0} model | rel diff to dump x_{nu,0} | worst rel diff over l < J | spread of the extrapolation / \\|x_{nu,0}\\| | \\|u_nu(top) - q_nu\\| |")
    print("|---|---|---|---|---|---|")
    ok = True
    for nu in range(3, nmax + 1, 2):
        x0 = Mo.add_order(nu)
        top = N - 1
        d0 = ""
        dw = ""
        if nu <= tab.K:
            d0f = fl(x0 - tab.x[nu][0]) / fl(tab.x[nu][0])
            dwf = max(fl(Mo.x[nu][l] - tab.x[nu][l]) / fl(tab.x[nu][l]) for l in range(tab.J))
            d0, dw = f"{d0f:.2e}", f"{dwf:.2e}"
            ok &= d0f < 1e-20
        sp = fl(Mo.cerr[nu]) / max(fl(x0), 1e-300)
        qe = fl(Mo.u(nu, top) - Mo.q[nu])
        print(f"| {nu} | {fl(x0.real):.6e}{fl(x0.imag):+.3e}i | {d0} | {dw} | {sp:.1e} | {qe:.2e} |", flush=True)
    print(f"[{time.time() - t0:.0f} s]")
    return ok


def exact_tables(N, prec, nmax, out, L0s=(25, 100), step=10, nrich=20):
    """10.17 step 2: the tuned orders nu = 3 .. nmax from x_1 alone (Model), and for each: |x_{nu,0}|, |q_nu|, the peak of |u_nu| = |x_nu / T^1| and where,
    |u_nu(L0)| and the slack Ymax(L0) / |u_nu(L0)| (Ymax of --h1scan: the level that moves the float majorant's X_nu(0) by 1%, in units of t_L0), and
    the fixed-point level X_b of the majorant with |u_nu(L0)| / X_b (H1 as stated in 10.14.3).
    Writes the CSV `out` (solver/proof/data/route3_h1_exact.csv)."""
    import time
    t0 = time.time()
    Mo = Model(N, prec, step, nrich)
    Ms = {}
    for L0 in L0s:
        Ms[L0] = RS.Maj(W, L0)
        Ms[L0].start()
    cols = ["nu", "abs_x0", "abs_q", "peak_abs_u", "peak_l", "spread_rel", "qerr_top_rel", "back_rel_l0", "back_rel_l25", "back_rel_l100"]
    for L0 in L0s:
        cols += [f"abs_u{L0}", f"ymax{L0}", f"slack{L0}", f"xb{L0}", f"u_over_xb{L0}"]
    cols += ["abs_u_at_nu", "ymax_at_nu", "slack_at_nu"]
    rows = []
    print("| " + " | ".join(cols) + " |")
    print("|" + "---|" * len(cols))
    for nu in range(3, nmax + 1, 2):
        x0 = Mo.add_order(nu)
        u = [fl(Mo.u(nu, l)) for l in range(N - 20)]
        pk = max(range(len(u)), key=lambda l: u[l])
        row = [nu, fl(x0), fl(Mo.q[nu]), float(u[pk]), pk, fl(Mo.cerr[nu]) / fl(x0), fl(Mo.u(nu, N - 1) - Mo.q[nu]) / fl(Mo.q[nu]),
               Mo.bcheck[nu][0], Mo.bcheck[nu][25], Mo.bcheck[nu][100]]
        for L0 in L0s:
            ym = ymax_at(Ms[L0], nu, L0)
            with np.errstate(all="ignore"):
                xb = float(max(Ms[L0].X[nu][:L0] / Ms[L0].t[:L0]))
            row += [u[L0], ym, ym / u[L0], xb, u[L0] / xb]
        Mn = RS.Maj(W, nu)
        Mn.start()
        for n2 in range(3, nu + 1, 2):
            ym = ymax_at(Mn, n2, nu)
        row += [u[nu], ym, ym / u[nu]]
        rows.append(row)
        print("| " + " | ".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in row) + " |", flush=True)
    with open(out, "w") as fh:
        fh.write(",".join(cols) + "\n")
        for r in rows:
            fh.write(",".join(repr(float(v)) if isinstance(v, (float, np.floating)) else str(v) for v in r) + "\n")
    print(f"[{time.time() - t0:.0f} s] wrote {out}")
    return True


def exact_hi(N, prec, nmax, out, step=10, nrich=20):
    """10.18 item 5: the tuned orders of Model to nmax with the quantities the late level needs at large nu, written row by row (so a restart keeps the rows):
    |x_{nu,0}|, |q_nu|, the peak of |u_nu| and where, the spread of the extrapolation, |u_nu(top) - q_nu| / |q_nu|, and |u_nu(l)| at l = ceil(1.5 nu), 2 nu, nu.
    Needs N - 20 > 2 nmax.  No np.longdouble (arb and float64 only)."""
    import time
    t0 = time.time()
    assert N - 20 > 2 * nmax, "N too short for l = 2 nu"
    Mo = Model(N, prec, step, nrich)
    cols = ["nu", "abs_x0", "abs_q", "peak_abs_u", "peak_l", "spread_rel", "qerr_top_rel", "abs_u_1p5nu", "abs_u_2nu", "abs_u_nu", "back_rel_l0", "back_rel_l25", "seconds"]
    with open(out, "w") as fh:
        fh.write(",".join(cols) + "\n")
        for nu in range(3, nmax + 1, 2):
            x0 = Mo.add_order(nu)
            u = [fl(Mo.u(nu, l)) for l in range(N - 20)]
            pk = max(range(len(u)), key=lambda l: u[l])
            row = [nu, fl(x0), fl(Mo.q[nu]), float(u[pk]), pk, fl(Mo.cerr[nu] / abs(x0)), fl(Mo.u(nu, N - 1) - Mo.q[nu]) / fl(Mo.q[nu]),
                   u[math.ceil(1.5 * nu)], u[2 * nu], u[nu], Mo.bcheck[nu][0], Mo.bcheck[nu][25], time.time() - t0]
            fh.write(",".join(repr(float(v)) if isinstance(v, (float, np.floating)) else str(v) for v in row) + "\n")
            fh.flush()
            if nu % 10 == 1:
                print(f"[{time.time() - t0:.0f} s] nu = {nu} |x0| = {row[1]:.3e} spread {row[5]:.1e} qerr {row[6]:.1e}", flush=True)
    print(f"[{time.time() - t0:.0f} s] wrote {out}")
    return True


# ---------------------------------------------------------------------------------------------------- the crude induction (10.17)
class Crude:
    """The induction of 10.17 in the unit u_nu = x_nu / T^1, with no table of the tuned orders: only x_1 = -i T^1.  For each odd nu it computes, in arb,
      X_nu >= sup_l |u_nu(l)|, vs_nu >= sup_l |Ss_{nu,l}| / t_l, eps_nu >= sup_{l >= 2 nu + 3} (l + 1) |u_nu(l) - q_nu|, Q_nu >= |q_nu|
    from the same constants of the orders m <= nu - 2.  The pieces (hand proofs in 10.17.1):
      u_l = r_l (u_{l+1} + beta_l), r_l = a^1_l / a^nu_l, beta_l = b_l / T^1_{l+1};  u_l - q = delta_l = sum_{j >= l} (rho_j / rho_l) zeta_j,
      zeta_j = (r_j - 1) q + r_j beta_j, |rho_j / rho_l| = prod_{i=l}^{j-1} |a^1_i / a^nu_i| <= 1 (B2).
      j < j0 = max(2 nu, 10): |zeta_j| <= |r_j - 1| Q + |r_j| Bz_j, Bz_j the triangle-inequality bound of beta_j from B8, B8s, B9 per-j (L2 and L4 of 10.12).
      j >= j0: |zeta_j| <= C2 / j^2: the i = 1 terms with u = q + delta (the q part cancels to O(1/j^2) by sum_k g_1 q_m = (i w / 2) (nu - 1) q_nu), delta by
      (E1) of the orders m <= nu - 2, Theta by vs_m, the i >= 2 terms by B9's Lam_nu.
    mutate: crude_notune (the q part of zeta dropped), crude_gam (gamma_k / 1000), crude_lam (Lam_nu / 1000), crude_t1 (beta_j divided by T^nu_{j+1}, not T^1)."""

    def __init__(self, Nmax):
        import route3_rest as RR
        self.RR = RR
        C = RR.Consts()
        c = C.consts()
        ctx.prec = 200
        self.C, self.c = C, c
        self.Nmax = Nmax
        self.w = C.w
        self.I = acb(0, 1)
        self.t, self.r = C.t, C.r
        self.tau, self.cS, self.r1 = c["tau"], c["c_S"], c["r1"]
        self.Ba, self.Bb = c["B_a"], c["B_b"]
        self.cbar = c["cbar"]
        self.Ths, self.Thv, self.Thd = c["Theta_s"], c["Theta_v"], c["Theta_d"]
        self.JM = 2 * Nmax + 4
        self.U = [arb(0)] + [C.S(j, j + 1, "a") for j in range(1, self.JM)]
        self.Vp = [arb(0)] + [C.S(j, j + 1, "b") for j in range(1, self.JM)]
        self.V = [arb(0)] + [C.S(j + 1, j + 1, "b") for j in range(1, self.JM)]
        self.X, self.vs, self.eps, self.Q = {1: arb(1)}, {1: arb(0)}, {1: arb(0)}, {1: arb(1)}
        self.gam, self.G, self.Pb, self.Gb = {}, {}, {}, {0: arb(1)}
        self.Xl, self.parts = {}, {}

    def aabs(self, kap, j):
        w2 = (kap * self.w / 2) ** 2
        return (((arb(j) + arb(1) / 2) ** 2 + w2) * ((arb(j) + 1) ** 2 + w2)).sqrt() / (j + 1)

    def acx(self, kap, j):
        I, w = self.I, self.w
        return (j + (1 + I * kap * w) / 2) * (j + (2 + I * kap * w) / 2) / (j + 1)

    def cj(self, nu, j):
        return abs((2 * j + 2 + self.I * nu * self.w) / (4 * (j + 1)))

    def psi_bound(self, nu, j0):
        """Psi >= sup_{j >= j0} j^2 |(r_j - 1) + r_j (z / 2)(A0_j + B_j)|, z = i w (nu - 1): the numerator N(j) of the combined fraction is a polynomial of
        degree <= 2 (its j^3 coefficient vanishes exactly), the denominator |P^nu(j) P^1(j-1)| >= j^4 / (1 + 1 / j) ... >= j^4 (asserted below)"""
        I, w = self.I, self.w
        z = I * w * (nu - 1)

        def P(kap):
            c0 = (2 + 3 * I * kap * w - kap * kap * w * w) / 4
            return acb_poly([c0, acb(3) / 2 + I * kap * w, 1])

        def Pm(kap):
            c0 = (2 + 3 * I * kap * w - kap * kap * w * w) / 4
            b = acb(3) / 2 + I * kap * w
            return acb_poly([c0 - b + 1, b - 2, 1])
        Ng = (P(1) - P(nu) + acb_poly([z / 2, z / 2])) * Pm(1) + acb_poly([0, -z / 8 * 1 + 0, 0]) * 0
        extra = acb_poly([2 + I * nu * w, 2]) * acb_poly([-1, 2]) * acb_poly([0, 1]) * (z / 8)
        Np = Ng + extra
        co = Np.coeffs() + [acb(0)] * 4
        n3 = abs(co[3])
        assert n3.lower() <= 0 and all(abs(x).lower() <= 0 for x in co[4:]), (nu, n3)      # the j^3 coefficient is zero by hand: -z/2 + z/2
        n0, n1, n2 = (abs(co[i]) for i in range(3))
        x0 = arb(1) / j0
        return n2 + n1 * x0 + n0 * x0 * x0

    def add_order(self, nu):
        w, c, r, t = self.w, self.c, self.r, self.t
        tau, cS, r1, cbar = self.tau, self.cS, self.r1, self.cbar
        k = nu - 1
        X, vs, eps, Q, gam, G = self.X, self.vs, self.eps, self.Q, self.gam, self.G
        gam[k] = sum((X[k1] * X[k - k1] for k1 in range(1, k, 2)), arb(0)) / (8000 if MUT == "crude_gam" else 8)
        G[k] = tau * gam[k] + cS * tau * sum((G[k1] * gam[k - k1] for k1 in range(2, k - 1, 2)), arb(0))
        self.Pb[k] = 2 * gam[k] / (k * w)
        self.Gb[k] = sum((m * self.Pb[m] * self.Gb[k - m] for m in range(2, k + 1, 2)), arb(0)) / k
        Qn = self.Gb[k]
        v = arb(0)
        for kk in range(2, nu, 2):
            m = nu - kk
            W = m * w
            v += X[m] * (gam[kk] * (2 + W / r1) + G[kk] * (self.Ba + W * self.Bb)) + vs[m] * (gam[kk] / r1 + G[kk] * self.Bb)
        vs[nu] = v
        Q[nu] = Qn
        j0 = max(2 * nu, 10)
        ks = list(range(2, nu, 2))
        lam = sum((G[kk] * (cbar * (self.Ths * X[nu - kk] + self.Thv * vs[nu - kk]) + self.Thd * X[nu - kk]) for kk in ks), arb(0))
        if MUT == "crude_lam":
            lam = lam / 1000
        S1b = sum((gam[kk] * (nu - kk) * Q[nu - kk] for kk in ks), arb(0))
        f = arb(j0) ** 2 / (arb(j0) ** 2 - arb(1) / 4)
        psi = self.psi_bound(nu, j0)
        a1b = cbar * w * f
        tail_q = psi * Qn + S1b * a1b
        if MUT == "crude_notune":
            tail_q = arb(0)
        tail_d = sum((gam[kk] * (eps[nu - kk] * (cbar * (2 + w / 2) * f + 1) + vs[nu - kk] * cbar * f) for kk in ks), arb(0))
        C2 = tail_q + tail_d + lam
        # head: pointwise bound of zeta_j, j < j0
        absa1 = [r[j] for j in range(j0 + 1)]
        absan = [self.aabs(nu, j) for j in range(j0 + 1)]
        rho = [arb(1)]
        for j in range(j0):
            rho.append(rho[-1] * absa1[j] / absan[j])
        ZB = []
        for j in range(j0):
            rj = self.acx(1, j) / self.acx(nu, j)
            if j == 0:
                bz = sum((gam[kk] * X[nu - kk] / r[0] for kk in ks), arb(0))
            else:
                cc = self.cj(nu, j)
                bz = arb(0)
                for kk in ks:
                    m = nu - kk
                    bz += gam[kk] * (cc * ((2 * j - 1 + m * w) * X[m] + vs[m]) / (r[j - 1] * r[j]) + X[m] / r[j])
                    bz += G[kk] * (cc * (X[m] * (self.U[j] + m * w * self.Vp[j]) + vs[m] * self.Vp[j]) + X[m] * self.V[j])
            zq = abs(rj - 1) * Qn
            if MUT == "crude_notune":
                zq = arb(0)
            if MUT == "crude_t1":
                bz = bz * rho[j + 1]                    # beta over T^nu_{j+1} where T^1_{j+1} belongs: the unit mistake
            ZB.append(zq + abs(rj) * bz)
        # X_nu(l) for l < j0, then the sup
        Xl = []
        for l in range(j0):
            tot = Qn + rho[j0] / rho[l] * C2 / (j0 - 1)
            for j in range(l, j0):
                tot += rho[j] / rho[l] * ZB[j]
            Xl.append(tot)
        Xtail = Qn + C2 / (j0 - 1)
        X[nu] = max([x for x in Xl] + [Xtail], key=lambda a: a.upper())
        lo = max(2 * nu + 4, 10) - 1                    # the orders above use eps at l >= j0(nu + 2) - 1; below j0(nu) (nu = 3 only) the head bound
        e0 = max(lo, j0)
        eps[nu] = C2 * (e0 + 1) / (e0 - 1)
        for l in range(lo, j0):
            eps[nu] = eps[nu] + (l + 1) * (Xl[l] - Qn)
        self.Xl[nu] = Xl
        self.parts[nu] = dict(C2=C2, tail_q=tail_q, tail_d=tail_d, lam=lam, Q=Qn, j0=j0, ZB=ZB, rho=rho, psi=psi)
        return X[nu]


def ymax_at(M, nu, L0):
    """the level (units of t_L0) that moves the float majorant's X_nu(0) by 1 percent, as in --h1scan; M is an RS.Maj at L0 with the orders < nu added.
    Ymax = 0.01 X_nu(0) prod_{l < L0} |a^nu_l| / t_L0, the product summed in logs (it overflows a float64 from nu about 113 at L0 = 100); inf only past 1e308"""
    with np.errstate(all="ignore"):
        M.add_order(nu)
        beta = M.beta(nu)
        Xz = float(M.step(nu, 0.0, beta)[0][0])
    lg = sum(math.log(float(M.amod(nu, l))) for l in range(L0)) - math.log(float(M.t[L0]))
    lv = math.log(0.01 * Xz) + lg
    return math.exp(lv) if lv < 709 else float("inf")


def xbd_at(Cr, nu, l):
    P = Cr.parts[nu]
    return Cr.Xl[nu][l] if l < P["j0"] else P["Q"] + P["C2"] / (l - 1)


def crude_table(nmax, exact_csv, out):
    """10.17 step 3: Crude to nu = nmax, and at L0 = 25, 100 and nu the bound at l = L0 against Ymax (H1 closes at nu when the ratio is <= 1) and against the exact
    |u_nu(L0)| of the CSV of --exact (the bound dominates by the last column).  Writes the CSV `out` (solver/proof/data/route3_h1_crude.csv)."""
    import re
    import csv
    ex = {}
    if exact_csv:
        for r in csv.DictReader(open(exact_csv)):
            ex[int(r["nu"])] = {k: float(re.sub(r"np\.float64\((.*)\)", r"\1", v)) for k, v in r.items()}
    Cr = Crude(nmax)
    Ms = {L0: RS.Maj(W, L0) for L0 in (25, 100)}
    for M in Ms.values():
        M.start()
    cols = ["nu", "X_bound", "eps_bound", "Q_bound", "C2", "exact_peak"]
    for tag in ("25", "100", "nu"):
        cols += [f"xbd_L{tag}", f"ymax_L{tag}", f"ratio_L{tag}", f"dominates_by_L{tag}"]
    print("| " + " | ".join(cols) + " |")
    print("|" + "---|" * len(cols))
    rows = []
    ok = True
    for nu in range(3, nmax + 1, 2):
        Cr.add_order(nu)
        fx = lambda a: float(a.upper().mid().str(15, radius=False))
        row = [nu, fx(Cr.X[nu]), fx(Cr.eps[nu]), fx(Cr.Q[nu]), fx(Cr.parts[nu]["C2"]), ex[nu]["peak_abs_u"] if nu in ex else float("nan")]
        for tag in ("25", "100", "nu"):
            L0 = nu if tag == "nu" else int(tag)
            if tag == "nu":
                M = RS.Maj(W, L0)
                M.start()
                for n2 in range(3, nu + 1, 2):
                    ym = ymax_at(M, n2, L0)
            else:
                ym = ymax_at(Ms[L0], nu, L0)
            xb = fx(xbd_at(Cr, nu, L0))
            u = ex[nu].get(f"abs_u{L0}", float("nan")) if (nu in ex and tag != "nu") else (ex[nu].get("abs_u_at_nu", float("nan")) if nu in ex else float("nan"))
            row += [xb, float(ym), xb / ym, xb / u if u == u and u > 0 else float("nan")]
        rows.append(row)
        if nu in (3, 5, 9, 13, 21, 31, 41, 61, 81, 99, 101, 121, 151) or nu == nmax:
            print("| " + " | ".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in row) + " |", flush=True)
    with open(out, "w") as fh:
        fh.write(",".join(cols) + "\n")
        for r in rows:
            fh.write(",".join(repr(float(v)) if isinstance(v, (float, np.floating)) else str(v) for v in r) + "\n")
    first = {}
    for r in rows:
        for i, tag in enumerate(("25", "100", "nu")):
            if r[8 + 4 * i] > 1 and tag not in first:
                first[tag] = r[0]
    print("first nu where the bound exceeds Ymax:", first or "none up to " + str(nmax))
    print(f"wrote {out}")
    return True


def l0window(nus, mults, nmax_crude):
    """10.17 item 4: for each nu the crude bound at l = L0 over Ymax(L0), L0 = mult * nu (float Maj: L0 <= 150 only), and log10 of 1 / |rho_inf|,
    the limit of the amplification 1 / |rho_L0| = |T^nu_L0 / T^1_L0| as L0 grows (the sum of ln(1 + (nu w / 2)^2 / l^2) is pi nu w / 2 for the integral)"""
    Cr = Crude(max(nus))
    for nu in range(3, max(nus) + 1, 2):
        Cr.add_order(nu)
    print("| nu | L0 | crude bound at L0 | Ymax(L0) | ratio (<= 1 closes) |")
    print("|---|---|---|---|---|")
    ok = True
    for nu in nus:
        for mult in mults:
            L0 = int(round(mult * nu))
            if L0 > 150:
                continue
            M = RS.Maj(W, L0)
            M.start()
            for n2 in range(3, nu + 1, 2):
                ym = ymax_at(M, n2, L0)
            xb = float(xbd_at(Cr, nu, L0).upper().mid().str(15, radius=False))
            print(f"| {nu} | {L0} | {xb:.3e} | {ym:.3e} | {xb / ym:.3e} |", flush=True)
    return ok


def crude_consts():
    """the explicit constants of Crude (upper ends; r_1 the lower end), and the polynomial N(j) of Psi at nu = 5, 21, 99"""
    Cr = Crude(10)
    up = lambda a: a.upper().str(8, radius=False)
    print("constants of 10.10.2 (arb 128 bits, kappa = 2, J0 = 10):")
    for k in ("t1", "tau", "cbar", "c_S", "B_a", "B_b", "Theta_s", "Theta_v", "Theta_d"):
        print(f"  {k:8s} = {up(Cr.c[k])}")
    print(f"  r_1      = {Cr.r1.lower().str(8, radius=False)} (lower end)")
    print(f"  omega    = {Cr.w.str(15, radius=False)}")
    for nu in (5, 21, 99):
        print(f"Psi at nu = {nu}, j0 = {max(2 * nu, 10)}: {up(Cr.psi_bound(nu, max(2 * nu, 10)))}")
    return True


def exact_cmp(a, b):
    """two CSVs of --exact (different table lengths, fit points and precisions): the worst relative difference per column over the common nu"""
    import csv
    ra = {int(r["nu"]): r for r in csv.DictReader(open(a))}
    rb = {int(r["nu"]): r for r in csv.DictReader(open(b))}
    common = sorted(set(ra) & set(rb))
    print(f"{a} against {b}, odd nu = {common[0]} .. {common[-1]}")
    ok = True
    for c in ("abs_x0", "abs_q", "peak_abs_u", "abs_u25", "abs_u100", "abs_u_at_nu", "abs_u_1p5nu", "abs_u_2nu", "abs_u_nu"):
        if c not in ra[common[0]] or c not in rb[common[0]]:
            continue
        w, wn = 0.0, 0
        for nu in common:
            x, y = float(ra[nu][c]), float(rb[nu][c])
            if MUT == "cmp_perturb" and c == "abs_x0":
                y *= 1 + 1e-9                                 # a planted difference: must exit 1
            if x != y:
                d = abs(x - y) / max(abs(x), abs(y))
                if d > w:
                    w, wn = d, nu
        print(f"  {c}: worst relative difference {w:.2e} (at nu = {wn})")
        ok &= w < 1e-12
    pl = all(ra[nu]["peak_l"] == rb[nu]["peak_l"] for nu in common)
    print(f"  peak_l equal for every nu: {pl}")
    return ok and pl



def crude_check(N, prec, nmax):
    """10.17 gates: every inequality of Crude against the exact tables of Model (nu <= nmax, l < N - 20), each a ratio actual / bound that must be <= 1"""
    import time
    t0 = time.time()
    Mo = Model(N, prec)
    Cr = Crude(nmax)
    ctx.prec = prec
    I, w = Mo.I, Mo.w
    worst = {}

    def note(name, actual, bound, where):
        r = actual / bound
        if name not in worst or r > worst[name][0]:
            worst[name] = (r, where)

    ok = True
    for nu in range(3, nmax + 1, 2):
        Mo.add_order(nu)
        ctx.prec = 200
        Cr.add_order(nu)
        ctx.prec = prec
        k = nu - 1
        ub = lambda a: float(a.upper().mid().str(15, radius=False))
        # B8 and the lapse
        note("B8 |g_1| <= gamma", fl(Mo.g[k][1]), ub(Cr.gam[k]), (nu, 1))
        for i in range(1, N):
            note("B8 |g_i| <= G t_{i-1} / i", fl(Mo.g[k][i]) / float(Cr.t[i - 1].mid().str(15, radius=False)) * i, ub(Cr.G[k]), (nu, i))
        note("|q_nu| <= Q", fl(Mo.q[nu]), ub(Cr.Q[nu]), (nu,))
        if nu >= 3:
            # B8s for s_{nu}: Ss = (2l+1+i nu w) x - s
            m = nu - 2
            if m >= 3:
                for l in range(0, N - 20):
                    note("B8s |Ss| <= vs t", fl((2 * l + 1 + I * m * w) * Mo.x[m][l] - Mo.s[m][l]) / float(Cr.t[l].mid().str(15, radius=False)), ub(Cr.vs[m]), (m, l))
        j0 = Cr.parts[nu]["j0"]
        Xl = Cr.Xl[nu]
        for l in range(0, N - 20):
            u = fl(Mo.u(nu, l))
            b = ub(Xl[l]) if l < j0 else ub(Cr.parts[nu]["Q"] + Cr.parts[nu]["C2"] / (j0 - 1))
            note("|u_nu(l)| <= X_nu(l)", u, b, (nu, l))
        note("sup |u| <= X_nu", max(fl(Mo.u(nu, l)) for l in range(N - 20)), ub(Cr.X[nu]), (nu,))
        # zeta_j from the exact tables
        q = Mo.q[nu]
        P = Cr.parts[nu]
        def a(kap, j):
            return (j + (1 + I * kap * w) / 2) * (j + (2 + I * kap * w) / 2) / (j + 1)
        for j in range(0, N - 22):
            r_ = a(1, j) / a(nu, j)
            zeta = (r_ - 1) * q + r_ * Mo.b[nu][j] / Mo.T1[j + 1]
            if j < j0:
                note("|zeta_j| <= ZB_j (j < j0)", fl(zeta), ub(P["ZB"][j]), (nu, j))
            else:
                note("j^2 |zeta_j| <= C2 (j >= j0)", fl(zeta) * j * j, ub(P["C2"]), (nu, j))
        # the decomposition of the near end and the bound of Psi, against the tables
        if nu in (5, 9, 21, nmax):
            ks = list(range(2, nu, 2))
            S0 = sum((Mo.g[kk][1] * Mo.q[nu - kk] for kk in ks), acb(0))
            S1 = sum((Mo.g[kk][1] * (nu - kk) * Mo.q[nu - kk] for kk in ks), acb(0))
            z = I * w * (nu - 1)
            note("S0 = (i w / 2)(nu - 1) q_nu (rel, bar 1e-100)", fl(S0 - z / 2 * Mo.q[nu]) / fl(z / 2 * Mo.q[nu]), 1e-100, (nu,))
            for j in range(1, min(N - 22, 150)):          # past l = 150 the tables of nu >= 61 carry the fit's error times 1 / |rho_l|
                a1j, a1m = a(1, j), a(1, j - 1)
                cj = (2 * j + 2 + I * nu * w) / (4 * (j + 1))
                A0, A1 = cj * (2 * j - 1) / (a1m * a1j), cj * I * w / (a1m * a1j)
                Bj, Cj = 1 / a1j, cj / (a1m * a1j)
                near = acb(0)
                dec = S0 * (A0 + Bj) + S1 * A1
                for kk in ks:
                    m = nu - kk
                    near += Mo.g[kk][1] * (cj * Mo.s[m][j - 1] + Mo.x[m][j]) / Mo.T1[j + 1]
                    Th = (2 * (j - 1) + 1 + I * m * w) * Mo.u(m, j - 1) - Mo.s[m][j - 1] / Mo.T1[j - 1]
                    dec += Mo.g[kk][1] * (A0 * 0 + (A0 + m * A1) * (Mo.u(m, j - 1) - Mo.q[m]) + Bj * (Mo.u(m, j) - Mo.q[m]) - Cj * Th)
                note("near end = its decomposition (rel)", fl(near - dec) / fl(near), 1e-30, (nu, j))
                beta = Mo.b[nu][j] / Mo.T1[j + 1]
                rest = beta - near
                if j >= j0:
                    note("j^2 |rest^u_j| <= Lam (j >= j0)", fl(rest) * j * j, ub(P["lam"]), (nu, j))
                rj = a1j / a(nu, j)
                psi_d = (rj - 1) + rj * (z / 2) * (A0 + Bj)
                if j >= j0:
                    note("j^2 |psi_j| <= Psi (j >= j0)", fl(psi_d) * j * j, ub(P["psi"]), (nu, j))
        # (E1)
        for l in range(2 * nu + 3, N - 20):
            note("(l+1)|u - q| <= eps (l >= 2 nu + 3)", (l + 1) * fl(Mo.u(nu, l) - q), ub(Cr.eps[nu]), (nu, l))
    print(f"gates of the crude induction against the exact tables, nu <= {nmax}, l < {N - 20} (Model at {prec} bits, Crude at 200): actual / bound, must be <= 1")
    print("| inequality | worst actual / bound | at |")
    print("|---|---|---|")
    for name, (r, wh) in worst.items():
        good = r <= 1.0 + 1e-12
        ok &= good
        print(f"| {name} | {r:.3e}{'' if good else ' FAILS'} | {wh} |")
    print(f"[{time.time() - t0:.0f} s]")
    return ok



# ---------------------------------------------------------------------------------------------------- the nu-uniform growth lemma (10.18, Part A)
def _zpar(par, s):
    """sum of k^-s over k in the class par: 'a' all k >= 1, 'e' even k >= 2, 'o' odd k >= 1 (s > 1)"""
    z = arb(s).zeta()
    return z if par == "a" else (z / arb(2) ** s if par == "e" else z * (1 - arb(2) ** (-s)))


def _pair_exact(al, be, pe, pm, nu, inv):
    """sum over k in class pe, m = nu - k in class pm (m >= 1) of k^-al m^-be; inv[s][k] = k^-s as arb"""
    tot = arb(0)
    for k in range(1 if pe == "o" else 2, nu, 2):
        m = nu - k
        assert (m % 2 == 1) == (pm == "o")
        tot += inv[al][k] * inv[be][m]
    return tot


def _pair_an(al, be, pe, pm, Nd):
    """upper bound of nu^min(al, be) sum_{k + m = nu} k^-al m^-be for every nu >= Nd, (al, be) = (2, 2) or (2, 1).  Every pair has k <= nu / 2 or m < nu / 2,
    and (1 - s)^-b <= 1 + (2^b - 1) 2 s on [0, 1/2] (convexity), so with H = 1 + ln(nu / 2) >= sum_{k <= nu / 2} 1 / k:
    (2, 2): Z(pe, 2) + Z(pm, 2) + 12 H / nu;  (2, 1): Z(pe, 2) + (3 H + 3) / nu.  Both fall with nu."""
    H = 1 + (arb(Nd) / 2).log()
    if (al, be) == (2, 2):
        return _zpar(pe, 2) + _zpar(pm, 2) + 12 * H / Nd
    assert (al, be) == (2, 1)
    return _zpar(pe, 2) + (3 * H + 3) / Nd


def _pairsup(al, be, pe, pm, lo, Nd, inv):
    """sup over every nu >= lo (of the class the parities give) of nu^min(al, be) sum k^-al m^-be: the exact value for lo <= nu <= Nd, the closed bound beyond"""
    par = 0 if pe == pm else 1
    best = _pair_an(al, be, pe, pm, Nd)
    for nu in range(lo, Nd + 1):
        if nu % 2 != par:
            continue
        v = _pair_exact(al, be, pe, pm, nu, inv) * arb(nu) ** min(al, be)
        if v.upper() > best.upper():
            best = v
    best = best.upper()
    if MUT == "uni_pair":                                            # the closed bound halved: the gate below must fire
        best = best / 2
    for mult in (1, 2, 5, 20):                                       # the closed bound against the exact sum far beyond N_d
        nu = (Nd + 1) * mult
        nu += (nu % 2 != par)
        inv2 = {s_: [None] + [1 / arb(k) ** s_ for k in range(1, nu + 1)] for s_ in (1, 2)}
        if _pair_exact(al, be, pe, pm, nu, inv2) * arb(nu) ** min(al, be) > best:
            raise RuntimeError(f"closed pair-sum bound {best} below the exact sum at nu = {nu}")
    return best


def _psi_co(Cr, nu):
    """the coefficients of the numerator N(j) of Psi (as Crude.psi_bound builds it), for a number nu"""
    I, w = Cr.I, Cr.w
    z = I * w * (nu - 1)

    def P(kap):
        return acb_poly([(2 + 3 * I * kap * w - kap * kap * w * w) / 4, acb(3) / 2 + I * kap * w, 1])

    def Pm(kap):
        c0 = (2 + 3 * I * kap * w - kap * kap * w * w) / 4
        b = acb(3) / 2 + I * kap * w
        return acb_poly([c0 - b + 1, b - 2, 1])
    Ng = (P(1) - P(nu) + acb_poly([z / 2, z / 2])) * Pm(1)
    extra = acb_poly([2 + I * nu * w, 2]) * acb_poly([-1, 2]) * acb_poly([0, 1]) * (z / 8)
    return ((Ng + extra).coeffs() + [acb(0)] * 5)[:5]


def psi_const(Cr, nu0):
    """psi1 with Psi_nu <= psi1 nu for every nu >= nu0 (j0 = 2 nu).  n_i(nu), the coefficient of j^i in N, is a polynomial of degree <= 2 in nu: fitted exactly on nu = 1, 2, 3
    and checked at nu = 5, 9, 41 (to 1e-25, the radius of the 128-bit constants).  Psi_nu = |n2| + |n1| / (2 nu) + |n0| / (4 nu^2) <= sum of the absolute coefficients times powers of nu, falling in nu once divided by nu."""
    cs = {n: _psi_co(Cr, acb(n)) for n in (1, 2, 3)}
    al = {}
    for i in range(3):
        a2 = (cs[3][i] - 2 * cs[2][i] + cs[1][i]) / 2
        a1 = cs[2][i] - cs[1][i] - 3 * a2
        a0 = cs[1][i] - a1 - a2
        al[i] = (a0, a1, a2)
    for n in (5, 9, 41):
        co = _psi_co(Cr, acb(n))
        for i in range(3):
            assert abs(co[i] - (al[i][0] + al[i][1] * n + al[i][2] * n * n)) < arb("1e-25"), (n, i)
        assert abs(co[3]).upper() < arb("1e-25"), n
    a22 = abs(al[2][2])
    assert a22.upper() < arb("1e-25"), a22                  # n2 has no nu^2: Psi is of order nu
    ab = {(i, c): abs(al[i][c]) for i in range(3) for c in range(3)}
    n0 = arb(nu0)
    psi1 = (ab[2, 1] + ab[2, 0] / n0
            + (ab[1, 2] + ab[1, 1] / n0 + ab[1, 0] / n0 ** 2) / 2
            + (ab[0, 2] / n0 + ab[0, 1] / n0 ** 2 + ab[0, 0] / n0 ** 3) / 4)
    return psi1.upper(), {k: v.upper() for k, v in ab.items()}


def theta_bound(w, nu0, pieces=400):
    """theta >= |a^1_j / a^nu_j| for every nu >= nu0 and j < 2 nu: the ratio is increasing in j, so j = 2 nu - 1; with x = 1 / nu in [0, 1 / nu0] (split in pieces, ball arithmetic)
    |r|^2 <= F1 F2, F1 = ((2 - x/2)^2 + w^2 x^2 / 4) / ((2 - x/2)^2 + w^2 / 4), F2 = (4 + w^2 x^2 / 4) / (4 + w^2 / 4)"""
    best = arb(0)
    for i in range(pieces):
        x = (arb(i) / (pieces * nu0)).union(arb(i + 1) / (pieces * nu0))
        A = (2 - x / 2) ** 2
        F1 = (A + w * w * x * x / 4) / (A + w * w / 4)
        F2 = (4 + w * w * x * x / 4) / (4 + w * w / 4)
        v = (F1 * F2).sqrt().upper()
        if v > best:
            best = v
    return best


def kernel_consts(Cr, nu0, theta):
    """kappa1..kappa4 for nu >= nu0 (m <= nu), all j in 1..2nu - 1; E_j = cc_j / |a^nu_j| <= (j + 1) / ((2j + 1) sqrt((j + 1/2)^2 + w_nu^2)), w_nu = nu w / 2:
      kappa1 >= sup_j E_j (2j - 1 + m w) / r_{j-1} + 1 / |a^nu_j|, with E_j (2j - 1 + m w) <= 2 sqrt2 (j + 1) / (2j + 1) and 1 / |a^nu_j| <= 1 / (2 w_nu) + 1 / (2 w_nu^2);
      kappa2 >= nu sup_j E_j / r_{j-1}       <= (2 / w) sup_j (j + 1) / ((2j + 1) r_{j-1});
      kappa3 >= sup_j |r_j| (cc_j (U_j + m w V'_j) + V_j) <= (4/3) (B_a / (nu0 w) + B_b) + theta B_b   (r_j U_j <= B_a, r_j V'_j <= B_b, V_j <= B_b, (j + 1) / (2j + 1) <= 2/3);
      kappa4 >= nu sup_j |r_j| cc_j V'_j      <= (2 / w)(2 / 3) B_b.
    r_{j-1} for j <= J0 = 200 from the exact table (lower ends), beyond it r_{j-1} >= j - 1/2 (B1 of 10.10.2)."""
    w = Cr.w
    w0 = nu0 * w / 2
    J0 = 200
    s2 = arb(2).sqrt() * 2
    k1 = k2 = arb(0)
    for j in range(1, J0 + 1):
        rl = Cr.r[j - 1].lower()
        k1 = max(k1, (s2 * (j + 1) / (2 * j + 1) / rl).upper())
        k2 = max(k2, ((j + 1) / (arb(2 * j + 1) * rl)).upper())
    far = (s2 * arb(2) / 3 / (J0 + arb(1) / 2)).upper()
    k1 = max(k1, far) + (1 / (2 * w0) + 1 / (2 * w0 * w0)).upper()
    k2 = max(k2, (arb(2) / 3 / (J0 + arb(1) / 2)).upper()) * 2 / w
    k3 = (arb(4) / 3 * (Cr.Ba / (nu0 * w) + Cr.Bb) + theta * Cr.Bb).upper()
    k4 = (arb(4) / (3 * w) * Cr.Bb).upper()
    return k1.upper(), k2.upper(), k3, k4


def uniform_lemma(K, nu0=151, Nd=1500, nugate=251, quiet=False):
    """Part A of 10.18.  Hypothesis H(K): for every odd m, X_m <= xh K^m m^-2, vs_m <= vh K^m m^-1, eps_m <= eh K^m m^-1 (the quantities of Crude; X_1 = 1, vs_1 = eps_1 = 0).
    Base: the orders m <= nu0 - 2 from Crude, in arb.  Step (nu >= nu0 odd): from H for the orders <= nu - 2 and the uniform constants, the bounds of gamma_k, G_k, Gb_n, Q_nu,
    S1, Lam, C2 (a = 2, pair sums of class (2,2) and (2,1)) give X_nu, vs_nu, eps_nu at most F(xh, vh, eh) K^nu nu^-2, K^nu nu^-1, K^nu nu^-1; F has nonnegative
    coefficients, so xh, vh, eh with F <= (xh, vh, eh), base <= (xh, vh, eh) close the induction.  Returns (ok, dict)."""
    t0 = time.time()
    ctx.prec = 200
    Cr = Crude(max(nugate, nu0))
    for nu in range(3, max(nugate, nu0) + 1, 2):
        Cr.add_order(nu)
    K = arb(K) if not isinstance(K, arb) else K
    w, tau, cS, cb = Cr.w, Cr.tau.upper(), Cr.cS.upper(), Cr.cbar.upper()
    Ba, Bb, Ths, Thv, Thd = Cr.Ba.upper(), Cr.Bb.upper(), Cr.Ths.upper(), Cr.Thv.upper(), Cr.Thd.upper()
    r1l = Cr.r1.lower()
    inv = {1: [None] + [1 / arb(k) for k in range(1, Nd + 2)], 2: [None] + [1 / arb(k) ** 2 for k in range(1, Nd + 2)]}
    P_g = _pairsup(2, 2, "o", "o", 2, Nd, inv)                     # k^2 sum over odd k1 of (k1 (k - k1))^-2, k even >= 2
    P_ee = _pairsup(2, 2, "e", "e", 4, Nd, inv)
    T1 = _pairsup(2, 2, "e", "o", nu0, Nd, inv)
    T2 = _pairsup(2, 1, "e", "o", nu0, Nd, inv)
    T2e = _pairsup(2, 1, "e", "e", nu0 - 1, Nd, inv)
    theta = theta_bound(w, nu0)
    k1, k2, k3, k4 = kernel_consts(Cr, nu0, theta)
    if MUT == "uni_kappa":                                          # a kernel constant ten times too small
        k1, k3 = k1 / 10, k3 / 10
    psi1, _ = psi_const(Cr, nu0)
    if MUT == "uni_psi":                                            # Psi / 10
        psi1 = psi1 / 10
    if MUT == "uni_theta":                                          # the weight ratio bound 0.4 instead of 0.5228
        theta = arb("0.4")
    f0 = (arb(2 * nu0) ** 2 / (arb(2 * nu0) ** 2 - arb(1) / 4)).upper()
    ke = (arb(2 * nu0 + 4) / (2 * nu0 + 2)).upper()
    c1 = (cb * (2 + w / 2) * f0 + 1).upper()
    a1b = (cb * w * f0).upper()
    wsum = 1 / (1 - theta)
    if MUT == "uni_w1":                                             # the weights |rho_j / rho_l| <= 1 only: the sum over j < 2 nu costs 2 nu (nu = 10^5)
        wsum = arb(2 * 10 ** 5)
    # base
    Xb = {m: Cr.X[m].upper() for m in range(1, nu0 - 1, 2)}
    y0 = [max(Xb[m] * arb(m) ** 2 / K ** m for m in Xb),
          max((Cr.vs[m].upper() * arb(m) / K ** m for m in Xb)),
          max((Cr.eps[m].upper() * arb(m) / K ** m for m in Xb))]
    y0[0] = max(y0[0], 1 / K)
    y0 = [v.upper() for v in y0]

    def F(y):
        xh, vh, eh = y
        gh = xh * xh / 8 * P_g
        den = 1 - cS * tau * gh * P_ee
        if not den.lower() > 0:
            return None
        gG = tau * gh / den
        den2 = 1 - gh * P_ee / w
        if not den2.lower() > 0:
            return None
        gb = gh / w / den2
        if MUT == "uni_gb":                                         # Gb bound / 10
            gb = gb / 10
        qh = gb * (arb(nu0) / (nu0 - 1)) ** 2 / K
        lam = gG * xh * T1 * (cb * Ths + Thd) / nu0 + gG * cb * Thv * vh * T2
        s1 = (arb(nu0) / (nu0 - 1)) / K * gh * (1 / arb(nu0 - 1) + arb(3) / 2 * gb * T2e)
        c2 = psi1 * qh + a1b * s1 + gh * T2 * (c1 * eh + cb * f0 * vh) + lam
        vn = xh * T1 * (gh * (2 / arb(nu0) + w / r1l) + gG * (Ba / nu0 + w * Bb)) + vh * T2 * (gh / r1l + gG * Bb)
        en = ke * c2
        xn = qh * (1 + (1 + theta) * wsum) + c2 * arb(nu0) / (2 * nu0 - 1) + wsum * (xh * T1 * (gh * k1 + gG * k3) + vh * T2 * (gh * k2 + gG * k4))
        return [xn.upper(), vn.upper(), en.upper()], dict(gh=gh, gG=gG, gb=gb, qh=qh, c2=c2, lam=lam, s1=s1)
    y = y0
    ok = False
    for it in range(400):
        r = F(y)
        if r is None:
            break
        yn = [max(a, b) for a, b in zip(y0, r[0])]
        if all(a <= b for a, b in zip(r[0], y)):
            ok = True
            break
        y = yn
        if y[0] > 1e20:
            break
    out = dict(K=K, xh=y[0], vh=y[1], eh=y[2], ok=ok, theta=theta, k=(k1, k2, k3, k4), psi1=psi1, P=(P_g, P_ee, T1, T2, T2e), y0=y0)
    if not ok:
        return False, out
    # gates against the computed orders (every odd nu <= nugate): the hypothesis dominates Crude, and so do the derived bounds
    xh, vh, eh = y
    r = F(y)
    d = r[1]
    out.update(d)
    good = True
    worst = {}

    def gate(name, actual, bound):
        nonlocal good
        q = (actual / bound).upper()
        worst[name] = max(worst.get(name, arb(0)), q)
        if not q <= 1 + arb("1e-9"):                              # equality cases (X_1 = 1, gamma_2) carry the rounding
            good = False
    for nu in range(3, nugate + 1, 2):
        gate("X", Cr.X[nu].upper(), xh * K ** nu / arb(nu) ** 2)
        if nu >= 3:
            gate("vs", Cr.vs[nu].upper(), vh * K ** nu / nu)
            gate("eps", Cr.eps[nu].upper(), eh * K ** nu / nu)
        if nu >= nu0:
            gate("Q", Cr.Q[nu].upper(), d["qh"] * K ** nu / arb(nu) ** 2)
    for k in range(2, nugate, 2):
        gate("gamma", Cr.gam[k].upper(), d["gh"] * K ** k / arb(k) ** 2)
        gate("G", Cr.G[k].upper(), d["gG"] * K ** k / arb(k) ** 2)
        gate("Gb", Cr.Gb[k].upper(), d["gb"] * K ** k / arb(k) ** 2)
    for nu in range(max(nu0, 5), nugate + 1, 2):
        gate("Psi", Cr.parts[nu]["psi"].upper(), psi1 * nu)
        gate("C2", Cr.parts[nu]["C2"].upper(), d["c2"] * K ** nu / nu)
    # the step of the induction with the ACTUAL lower orders of Crude in place of the hypothesis: X_nu, vs_nu, eps_nu against the right-hand sides built from U3 to U5 (kernels, weights, Psi, f, ke)
    for nu in range(max(nu0, 5), nugate + 1, 2):
        ks = range(2, nu, 2)
        X, vs, ep, gam, G, Gb = Cr.X, Cr.vs, Cr.eps, Cr.gam, Cr.G, Cr.Gb
        Qn = Cr.Q[nu]
        P_ = Cr.parts[nu]
        sk = sum((gam[k] * (k1 * X[nu - k] + k2 * vs[nu - k] / nu) + G[k] * (k3 * X[nu - k] + k4 * vs[nu - k] / nu) for k in ks), arb(0))
        gate("step X", X[nu].upper(), (Qn * (1 + (1 + theta) * wsum) + P_["C2"] / (2 * nu - 1) + wsum * sk).upper())
        sv = sum((X[nu - k] * (gam[k] * (2 / arb(nu) + w / r1l) * nu + G[k] * (Ba / arb(nu) + w * Bb) * nu) + vs[nu - k] * (gam[k] / r1l + G[k] * Bb) for k in ks), arb(0))
        gate("step vs", vs[nu].upper(), sv.upper())
        S1 = sum((gam[k] * (nu - k) * Cr.Q[nu - k] for k in ks), arb(0))
        c2 = psi1 * nu * Qn + a1b * S1 + sum((gam[k] * (c1 * ep[nu - k] + cb * f0 * vs[nu - k]) for k in ks), arb(0)) + P_["lam"]
        gate("step eps", ep[nu].upper(), (ke * c2).upper())
    # the kernel constants and theta against the actual kernels of Crude.add_order at nu = 11, 51, 151, 251 (every j < 2 nu, m = nu, the largest)
    kw = Cr.w
    for nu in (11, 51, 151, 251):
        a1 = a2 = a3 = a4 = arb(0)
        for j in range(1, 2 * nu):
            an = Cr.aabs(nu, j)
            cc = Cr.cj(nu, j)
            rj = Cr.r[j] / an
            gate("theta", rj.upper(), theta)
            g1 = rj * (cc * (2 * j - 1 + nu * kw) / (Cr.r[j - 1] * Cr.r[j]) + 1 / Cr.r[j])
            g2 = rj * cc / (Cr.r[j - 1] * Cr.r[j]) * nu
            g3 = rj * (cc * (Cr.U[j] + nu * kw * Cr.Vp[j]) + Cr.V[j])
            g4 = rj * cc * Cr.Vp[j] * nu
            gate("kappa1", g1.upper(), k1)
            gate("kappa2", g2.upper(), k2)
            gate("kappa3", g3.upper(), k3)
            gate("kappa4", g4.upper(), k4)
    out["gates"] = {k: float(v.upper().mid().str(6, radius=False)) for k, v in worst.items()}
    out["gates_ok"] = good
    out["seconds"] = time.time() - t0
    return ok and good, out


def lemmaz_big(L0, mu_s, nus, N0=99, Qs="1/50", P=2, infl=1.02, rho_s="6/5", lcut=25):
    """10.18 Part B (a finite check, not a proof): the Lemma Z bound of 10.16.1 at l up to L0 > 25.  The exact table of the orders <= N0 is the majorant with L0 = L0 (so X_r(l) is
    the table at every l < L0).  The template shape is u_l of 10.16 for l < lcut and u_(l+1) = mu (w^2 / (4 (l + 1))) u_l beyond, so D_l = (1 - mu)(w^2 / (4 (l + 1))) u_l for
    l >= lcut.  Per nu: max over windows of l of B0/D, B1/D, B2/D and (B0 + B1 + B2)/D, S_w = 4/(rho^2 - 1) + nu^3 rho^(-nu/2) / (2 101^2), W = N0/2.
    Gate: (B0 + B1 + B2)/D < 1 for every l < min(L0, 1.8 nu)."""
    t0 = time.time()
    mu = parse_q(mu_s)
    rho = parse_q(rho_s)
    M = make_arb(L0)
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    print(f"[{time.time() - t0:.0f} s] exact majorant table of the orders <= {N0} at L0 = {L0}")
    Q, xN, u, C = lz_consts(M, N0, Qs, P, infl)
    for l in range(lcut, M.N - 1):
        u[l + 1] = mu * M.w * M.w / (4 * (l + 1)) * u[l]
    if MUT == "lzb_mu1":
        for l in range(lcut, M.N - 1):
            u[l + 1] = (M.w * M.w / (4 * (l + 1)) * u[l]) * (1 + arb(1) / 100)       # D_l < 0 beyond lcut
    eps = rho * Q.sqrt() ** (-1)
    W = arb(N0) ** 2 / (2 * N0)
    Sinf = 4 / (rho * rho - 1)
    ok = True
    wins = [(0, 25), (25, 100), (100, 250), (250, 500), (500, 750), (750, 1000), (1000, 2000)]
    print(f"mu = {mu_s}, q = {Qs}, rho = {rho_s}; the shape u_l falls like mu w^2 / (4 (l + 1)) beyond l = {lcut}")
    print("| nu | l window | max B0/D | max B1/D | max B2/D | max (B0 + B1 + B2)/D at l |")
    print("|---|---|---|---|---|---|")
    for nu in nus:
        S_ = Sinf + arb(nu) ** 3 * rho ** (-(nu // 2)) / (2 * 101 ** 2)
        B1, B2, D, bt, Sw, B0 = lz_bound(M, u, C, Q, N0, P, nu, rho, eps, W, Sw=S_)
        lim = min(M.L0, int(1.8 * nu))
        for (a, b) in wins:
            if a >= lim:
                break
            b = min(b, lim)
            idx = range(a, b)
            if any(not D[l].lower() > 0 for l in idx):
                print(f"| {nu} | [{a}, {b}) | D_l <= 0 |||| FAILS")
                ok = False
                continue
            rat = [((B0[l] + B1[l] + B2[l]) / D[l]).upper() for l in idx]
            lm = max(idx, key=lambda l: float(rat[l - a].mid().str(8, radius=False)))
            fm = lambda v: v.str(4, radius=False)
            r0 = max((B0[l] / D[l]).upper() for l in idx)
            r1 = max((B1[l] / D[l]).upper() for l in idx)
            r2 = max((B2[l] / D[l]).upper() for l in idx)
            good = bool(rat[lm - a] < 1)
            ok &= good
            print(f"| {nu} | [{a}, {b}) | {fm(r0)} | {fm(r1)} | {fm(r2)} | {fm(rat[lm - a])} ({lm}){'' if good else ' FAILS'} |", flush=True)
        print(f"[{time.time() - t0:.0f} s] nu = {nu} done", flush=True)
    print(f"gate: (B0 + B1 + B2)/D < 1 for every l < min(L0, 1.8 nu) at every nu listed: {'ok' if ok else 'FAILS'}")
    return ok


def template_big(L0, mu_s, N0, N1, Qs="1/50", P=2, infl=1.02, lcut=25, step=100):
    """10.18 Part B, the direct run of 10.15.2 with a late level at L0 > 25: the exact table of the orders <= N0 is the majorant at that L0, the template shape is u_l of --template for
    l < lcut and u_(l+1) = mu (w^2 / (4 (l + 1))) u_l beyond, the template of each odd nu in (N0, N1] is built from them, and X_nu(l) of the majorant built from the exact table and the templates
    below nu with the level template(L0) is compared with template(l) for every l < L0 (a finite range, as --template).  Prints the worst ratio and where it is; also the level
    template(L0) / t_L0 per nu against the bound x_h K^nu / nu^2 of --uniform at K = 4.2 (xh = 0.27018)."""
    t0 = time.time()
    mu = parse_q(mu_s)
    Q = parse_q(Qs)
    M = make_arb(L0)
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    N = M.N
    xN = M.X[N0][0].upper()
    u = [arb(max(float((M.X[m][l] / (M.X[m][0] * arb(m) ** (2 * l))).upper().str(17, radius=False)) for m in range(61, N0 + 1, 2)) * infl) for l in range(lcut + 1)]
    for l in range(lcut, N - 1):
        u.append(mu * M.w * M.w / (4 * (l + 1)) * u[l])
    print(f"[{time.time() - t0:.0f} s] table to {N0} at L0 = {L0}; mu = {mu_s}, q = {Qs}, p = {P}; x_N0 = {xN.str(8, radius=False)}")
    ok, worst, wnu = True, 0.0, 0
    for nu in range(N0 + 2, N1 + 1, 2):
        T = [xN * Q ** ((nu - N0) // 2) * (arb(N0) / nu) ** P * u[l] * arb(nu) ** (2 * l) for l in range(N)]
        for k in range(2, nu, 2):
            if k not in M.gh:
                M.build_lapse(k)
        beta = M.beta(nu)
        Xb = T[L0] / M.t[L0]
        Xn = M.step(nu, Xb, beta)
        rat = [(Xn[l].upper() / T[l].lower()).upper() for l in range(L0)]
        lw = max(range(L0), key=lambda l: float(rat[l].mid().str(10, radius=False)))
        rw = float(rat[lw].mid().str(10, radius=False))
        if rw > worst:
            worst, wnu = rw, nu
        good = rw <= 1.0
        ok &= good
        lvl = float((T[L0] / M.t[L0]).upper().log().mid().str(8, radius=False)) / math.log(10)
        mar = lvl - (math.log10(0.27018) + nu * math.log10(4.2) - 2 * math.log10(nu))        # level against the bound of --uniform at K = 4.2
        if nu in (N0 + 2, N0 + 22) or nu % step == 1 or nu == N1 or not good:
            print(f"  nu = {nu}: worst X_nu(l)/T(l) = {rw:.5g} at l = {lw}; log10 [template(L0)/t_L0] = {lvl:.2f}, minus log10 of the K = 4.2 bound {mar:.2f}"
                  f"{'' if good else '   FAILS'}   [{time.time() - t0:.0f} s]", flush=True)
        if not good:
            break
        M.X[nu] = T
        M.build_S(nu)
    print(f"worst X_nu(l)/T(l) over the range: {worst:.5g} (nu = {wnu}); " + ("closes" if ok else "FAILS") + f" for odd nu in ({N0}, {nu}]")
    return ok


def uniform_at(K, nus, exact_csv=None, nu0=151, Nd=600):
    """10.18 item 5: the bound of --uniform at K, x_h K^nu / nu^2, against Crude's X_nu (every odd nu up to max(nus)) and, where EXACT_CSV (--exact_hi or --exact) has the row, against the exact
    sup_l |u_nu(l)| (peak_abs_u).  Exit 1 when the bound is below Crude's X_nu or the exact peak anywhere."""
    import csv
    ok, o = uniform_lemma(arb(K), nu0, Nd)
    if not ok:
        print(f"K = {K} does not close")
        return False
    Cr = Crude(max(nus))
    ex, ex15 = {}, {}
    if exact_csv:
        for r in csv.DictReader(open(exact_csv)):
            cl = lambda v: float(v.replace("np.float64(", "").replace(")", ""))
            ex[int(r["nu"])] = cl(r["peak_abs_u"])
            ex15[int(r["nu"])] = cl(r["abs_u_1p5nu"]) if "abs_u_1p5nu" in r else None
    print(f"K = {K}: x_h = {o['xh'].str(6, radius=False)}, v_h = {o['vh'].str(6, radius=False)}, e_h = {o['eh'].str(6, radius=False)}")
    print("| nu | log10 bound x_h K^nu / nu^2 | log10 Crude X_nu | bound / X_nu | log10 exact sup_l \\|u_nu(l)\\| | bound / exact | log10 exact \\|u_nu(ceil(1.5 nu))\\| |")
    print("|---|---|---|---|---|---|---|")
    good = True
    lg = lambda a: float(a.log().mid().str(10, radius=False)) / math.log(10)
    for nu in range(3, max(nus) + 1, 2):
        Cr.add_order(nu)
        if nu in nus:
            b = o["xh"] * arb(K) ** nu / arb(nu) ** 2
            X = Cr.X[nu].upper()
            good &= bool(b >= X)
            e = ex.get(nu)
            if e is not None:
                good &= bool(b.lower() >= e)
            print(f"| {nu} | {lg(b):.2f} | {lg(X):.2f} | {lg(b) - lg(X):.2f} (log10) | {'' if e is None else f'{math.log10(e):.2f}'} | "
                  f"{'' if e is None else f'{lg(b) - math.log10(e):.2f} (log10)'} | {'' if ex15.get(nu) is None else f'{math.log10(ex15[nu]):.2f}'} |", flush=True)
    return good


def levelscan(K_s, mus, qs, nus, N0=99, P=2, infl=1.02):
    """10.18 Part B: the best level of a template at the late index.  For the template T_nu(l) = x_N0 q^((nu - N0)/2) (N0/nu)^P u_l nu^(2l) with u_l of --template for l <= 25 and
    u_(l+1) = mu (w^2 / (4 (l + 1))) u_l beyond, ln [T_nu(L0) / t_L0] is maximal near L0 = w sqrt(mu) nu / 2 (rate q^(1/2) e^(w sqrt(mu)) per unit of nu).  H1 at L0 needs T_nu(L0) / t_L0 >=
    the bound x_h K^nu / nu^2 of --uniform.  Prints log10 (level / bound) at the best L0 (L0 / nu), L0 <= 6000.  Exit 1 if no (mu, q) in the list reaches 0 at every nu >= 251 listed."""
    ok, o = uniform_lemma(parse_q(K_s) if "/" in K_s else arb(K_s))
    if not ok:
        print("K does not close")
        return False
    K, xh = float(o["K"].mid().str(10, radius=False)), float(o["xh"].upper().mid().str(10, radius=False))
    M = make_arb(30)
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    lxN = float(M.X[N0][0].upper().log().mid().str(15, radius=False))
    u25 = max(float((M.X[m][25] / (M.X[m][0] * arb(m) ** 50)).upper().str(17, radius=False)) for m in range(61, N0 + 1, 2)) * infl
    w = W
    top = 6000
    lt = [0.0]
    for j in range(top):
        lt.append(lt[-1] + 0.5 * math.log(((j + .5) ** 2 + w * w / 4) * ((j + 1) ** 2 + w * w / 4)) - math.log(j + 1))
    print(f"K = {K_s}, x_h = {xh:.5f}; ln x_{N0} = {lxN:.3f}, u_25 = {u25:.4e}")
    print("| mu | q | rate q^(1/2) e^(w sqrt mu) | " + " | ".join(f"nu = {n}" for n in nus) + " |")
    print("|---|---|---|" + "---|" * len(nus))
    any_ok = False
    for mu in mus:
        for q in qs:
            lu = [math.log(u25)]
            for i in range(25, top):
                lu.append(lu[-1] + math.log(mu * w * w / (4 * (i + 1))))
            row, allpos = [], True
            for nu in nus:
                best, bl = -1e300, 0
                for L0 in range(26, min(top - 1, 3 * nu)):
                    v = (lxN + (nu - N0) / 2 * math.log(q) + P * math.log(N0 / nu) + lu[L0 - 25] + 2 * L0 * math.log(nu) - lt[L0]
                         - (math.log(xh) + nu * math.log(K) - 2 * math.log(nu)))
                    if v > best:
                        best, bl = v, L0
                row.append(f"{best / math.log(10):.1f} ({bl / nu:.2f})")
                if nu >= 251 and best < 0:
                    allpos = False
            any_ok |= allpos
            print(f"| {mu} | {q} | {math.sqrt(q) * math.exp(w * math.sqrt(mu)):.3f} | " + " | ".join(row) + " |")
    return any_ok


def uniform_direct(K, nu0, N, a=2.0):
    """10.18 Part A, a second evaluation of the induction step with no closed pair-sum constants: float64, the hypothesis sequences X_m = xh m^-a (the K^m stripped, every term of the step has total
    order nu so K^nu factors out) are put through the recursions of Crude by direct convolution at every odd nu in [nu0, N], with the kernel constants, theta, Psi (the table value) of --uniform.
    The base is Crude's table (nu0 - 2 and below).  Shares with --uniform: the recursions, the kernel constants, theta, f, ke.  Exit 0 when (xh, vh, eh) closes (fixed point), 1 when it runs away."""
    ok0, o = uniform_lemma(arb(K), nu0, 600, quiet=True)
    Cr = Crude(nu0)
    for nu in range(3, nu0 + 1, 2):
        Cr.add_order(nu)
    fl_ = lambda x: float(x.upper().mid().str(15, radius=False))
    w, tau, cS, cb = fl_(Cr.w), fl_(Cr.tau), fl_(Cr.cS), fl_(Cr.cbar)
    Ths, Thv, Thd, Ba, Bb, r1 = (fl_(Cr.Ths), fl_(Cr.Thv), fl_(Cr.Thd), fl_(Cr.Ba), fl_(Cr.Bb), float(Cr.r1.lower().mid().str(15, radius=False)))
    k1, k2, k3, k4 = (fl_(v) for v in o["k"])
    th = fl_(o["theta"])
    y0 = [max(1 / K, max(fl_(Cr.X[m]) * m ** a / K ** m for m in range(3, nu0 - 1, 2))),
          max(fl_(Cr.vs[m]) * m ** (a - 1) / K ** m for m in range(3, nu0 - 1, 2)),
          max(fl_(Cr.eps[m]) * m ** (a - 1) / K ** m for m in range(3, nu0 - 1, 2))]
    y = list(y0)
    for it in range(200):
        xh, vh, eh = y
        hx = {m: xh * m ** -a for m in range(1, N + 1, 2)}
        hv = {m: vh * m ** (1 - a) for m in range(3, N + 1, 2)}
        hv[1] = 0.0
        he = {m: eh * m ** (1 - a) for m in range(3, N + 1, 2)}
        he[1] = 0.0
        gam, G, Gb = {}, {}, {0: 1.0}
        for k in range(2, N, 2):
            gam[k] = sum(hx[k1_] * hx[k - k1_] for k1_ in range(1, k, 2)) / 8
            G[k] = tau * gam[k] + cS * tau * sum(G[k1_] * gam[k - k1_] for k1_ in range(2, k - 1, 2))
            Gb[k] = sum(2 / w * gam[m] * Gb[k - m] for m in range(2, k + 1, 2)) / k
        worst = [0.0, 0.0, 0.0]
        for nu in range(nu0, N + 1, 2):
            ks = range(2, nu, 2)
            j0 = 2 * nu
            f = j0 * j0 / (j0 * j0 - 0.25)
            Qn = Gb[nu - 1]
            vs = sum(hx[nu - k] * (gam[k] * (2 + (nu - k) * w / r1) + G[k] * (Ba + (nu - k) * w * Bb)) + hv[nu - k] * (gam[k] / r1 + G[k] * Bb) for k in ks)
            lam = sum(G[k] * (cb * (Ths * hx[nu - k] + Thv * hv[nu - k]) + Thd * hx[nu - k]) for k in ks)
            S1 = sum(gam[k] * (nu - k) * (1.0 if nu - k == 1 else Gb[nu - k - 1]) for k in ks)
            td = sum(gam[k] * (he[nu - k] * (cb * (2 + w / 2) * f + 1) + hv[nu - k] * cb * f) for k in ks)
            psi = fl_(Cr.psi_bound(nu, j0))
            C2 = psi * Qn + S1 * cb * w * f + td + lam
            hd = sum(gam[k] * (k1 * hx[nu - k] + k2 * hv[nu - k] / nu) + G[k] * (k3 * hx[nu - k] + k4 * hv[nu - k] / nu) for k in ks)
            xn = Qn * (1 + (1 + th) / (1 - th)) + C2 / (j0 - 1) + hd / (1 - th)
            worst = [max(worst[0], xn * nu ** a), max(worst[1], vs * nu ** (a - 1)), max(worst[2], C2 * (j0 + 4) / (j0 + 2) * nu ** (a - 1))]
        yn = [max(a_, b_) for a_, b_ in zip(y0, worst)]
        if all(b_ <= a_ * (1 + 1e-12) for a_, b_ in zip(y, worst)):
            print(f"K = {K}: closes by direct convolution for nu0 = {nu0} <= nu <= {N}: (xh, vh, eh) = ({y[0]:.6g}, {y[1]:.6g}, {y[2]:.6g}); --uniform gives "
                  f"({fl_(o['xh']):.6g}, {fl_(o['vh']):.6g}, {fl_(o['eh']):.6g})")
            return True
        y = yn
        if y[0] > 1e30:
            break
    print(f"K = {K}: runs away (xh > 1e30)")
    return False


def lemmaz_cross(L0, mu_s, nu, Qs="1/50", N0=99, P=2, infl=1.02, rho_s="6/5", lcut=25):
    """10.18 Part B: B0/D, B1/D, B2/D of --lemmaz_big at single l (every 10) for one large nu (ball arithmetic; B2/D is the nu -> infinity value to a few percent when nu >= 1e5), and the
    first l where B2/D >= 1.  Exit 1 when it exists below L0."""
    mu = parse_q(mu_s)
    rho = parse_q(rho_s)
    M = make_arb(L0)
    for n in range(3, N0 + 1, 2):
        M.add_order(n)
    Q, xN, u, C = lz_consts(M, N0, Qs, P, infl)
    for l in range(lcut, M.N - 1):
        u[l + 1] = mu * M.w * M.w / (4 * (l + 1)) * u[l]
    eps = rho * Q.sqrt() ** (-1)
    W_ = arb(N0) ** 2 / (2 * N0)
    S_ = 4 / (rho * rho - 1) + arb(nu) ** 3 * rho ** (-(nu // 2)) / (2 * 101 ** 2)
    B1, B2, D, bt, Sw, B0 = lz_bound(M, u, C, Q, N0, P, nu, rho, eps, W_, Sw=S_)
    f = lambda v, l: float((v / D[l]).upper().mid().str(5, radius=False))
    print(f"nu = {nu}, mu = {mu_s}, q = {Qs}: | l | B0/D | B1/D | B2/D |")
    for l in list(range(20, L0, 10)) + [L0 - 1]:
        print(f"| {l} | {f(B0[l], l):.4g} | {f(B1[l], l):.4g} | {f(B2[l], l):.4g} |")
    first = next((l for l in range(L0) if (B2[l] / D[l]).lower() >= 1), None)
    print(f"B2/D >= 1 first at l = {first}")
    return first is None


def uniform_report(Ks, nu0, Nd):
    ok_all = True
    print("| K | closes | xh | vh | eh | theta | kappa1..4 | psi1 | gates (worst actual / bound) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for K in Ks:
        ok, o = uniform_lemma(arb(K), nu0, Nd)
        up = lambda a: a.upper().str(6, radius=False)
        g = o.get("gates", {})
        print(f"| {K} | {ok} | {up(o['xh'])} | {up(o['vh'])} | {up(o['eh'])} | {up(o['theta'])} | {', '.join(up(k) for k in o['k'])} | {up(o['psi1'])} | "
              f"{', '.join(f'{k} {v:.3f}' for k, v in g.items())} |", flush=True)
        ok_all &= ok
    return ok_all


# ------------------------------------------------------------------------------------------------------- 10.19: Lemma Z at the level L0 = c nu (#361)
import pickle                                                          # noqa: E402


def a2t(v):
    m, e = v.mid().man_exp()
    r, re = v.rad().man_exp()
    return (int(m), int(e), int(r), int(re))


def t2a(t):
    m, e, r, re = t
    mid = arb(m) * arb(2) ** e
    rad = arb(r) * arb(2) ** re
    return arb(mid.mid(), rad.mid()) if False else mid + arb(0, rad)


def exact_table(N0, Lmax, out):
    t0 = time.time()
    Cr = Crude(N0)
    ctx.prec = 200
    M = MajC(Lmax)
    X = {}
    for nu in range(3, N0 + 1, 2):
        Cr.add_order(nu)
        Y = xbd_at(Cr, nu, Lmax).upper()
        Xn, share = M.add_order_level(nu, arb(Y))
        X[nu] = [a2t(v) for v in Xn]
        if nu % 10 == 1 or nu == N0:
            print(f"[{time.time() - t0:.0f} s] nu = {nu}, X(0) = {Xn[0].upper().str(6, radius=False)}, level share {float(share.upper().mid().str(5, radius=False)):.1e}", flush=True)
    with open(out, "wb") as f:
        pickle.dump({"N0": N0, "Lmax": Lmax, "X": X, "prec": 200}, f)
    return True


def load_table(path, N0=None):
    """the cached exact majorant as an MajC with X[r] for odd r <= N0 (Sh and lapses are not rebuilt: only X is read by lz_eval)"""
    ctx.prec = 200
    d = pickle.load(open(path, "rb"))
    M = MajC(d["Lmax"])
    for r, v in d["X"].items():
        if N0 is None or r <= N0:
            M.X[r] = [t2a(t) for t in v]
    M.N0 = max(d["X"])
    return M


class Par:
    """template parameters: shape u_l = ut kappa0^l / l! with kappa0 = mu w^2 / 4 (pure exponential: the multinomial identity below), rate q, weight (N0/nu)^2"""

    def __init__(self, M, mu_s="9/10", q_s="35/1000", rho_s="6/5", N0=99, ut=arb("1.02"), lmax=None):
        self.N0, self.P = N0, 2
        self.mu, self.q, self.rho = parse_q(mu_s), parse_q(q_s), parse_q(rho_s)
        self.w = M.w
        self.k0 = self.mu * self.w * self.w / 4
        self.ut = ut
        L = M.L0 if lmax is None else lmax
        self.u = [ut]
        for l in range(L + 6):
            self.u.append(self.u[-1] * self.k0 / (l + 1))
        x0 = M.X[N0]
        self.xN = (x0.coeffs()[0] if hasattr(x0, 'coeffs') else x0[0]).upper()
        self.C = self.xN * self.q.sqrt() ** (-N0)
        self.eps = self.rho / self.q.sqrt()
        self.W = arb(N0) ** 2 / (2 * N0)
        self.Sinf = 4 / (self.rho * self.rho - 1)

    def S(self, nu):
        return self.Sinf + arb(nu) ** 3 * self.rho ** (-(nu // 2)) / (2 * (self.N0 + 2) ** 2)


def two_tail_R(M, par, nu, L):
    """R(l) for l < L: the part of beta_nu(l) with two or more tail factors, the tail's m^(2 l') kept with m^2 summed, not replaced by nu^2 per factor.
    A tail of order m is C q^(m/2) w_m u_l' m^(2 l'); its S-hat slot carries (2 l' + 1 + nu w) <= (nu w + 1) e^(g l'), g = 2 / (nu w + 1).  All tails are then
    at most (C q^(m/2) w_m) ut (k0 e^g m^2)^l' / l'!, and n of them convolve to ut^(n-1) (k0 e^g (m_1^2 + .. + m_n^2))^L / L! <= ut^(n-1) ... nu^(2L) since
    sum m_i <= nu: the multinomial identity.  The algebra (a + k theta, theta^2 = ut theta) is a product of two copies of the series ring, so one pass
    with the tail replaced by the unit tail at l' = 0 (lam = C W ut) gives the kernel; R(l) = sum_l1 (k0 e^g nu^2)^l1 / l1! r_unit(l - l1)."""
    nuA = arb(nu)
    g = 2 / (nuA * par.w + 1)
    unit = [arb(1)] + [arb(0)] * (M.L0)
    bt = lz_eval(M, unit, nu, par.eps, par.C * par.W * par.ut, par.N0)
    ker = [(par.k0 * g.exp() * nuA * nuA) ** j / arb(math.factorial(j)) for j in range(L)]
    out = []
    for l in range(L):
        out.append(sum((ker[l1] * bt[l - l1].r for l1 in range(l + 1)), arb(0)))
    return out


def old_parts(M, par, nu, L):
    """B0 (no tail), B1 (one tail) as in 10.16.1 with the pure exponential shape; the old two-or-more part B2 (2^l) for comparison"""
    lam = par.C * par.W
    bt = lz_eval(M, par.u, nu, par.eps, lam, par.N0)
    return bt


def bounds(M, par, nu, L=None):
    L = M.L0 if L is None else L
    nuA = arb(nu)
    bt = old_parts(M, par, nu, L)
    R2 = two_tail_R(M, par, nu, L)
    wnu = (arb(par.N0) / nu) ** 2
    Sw = par.S(nu)
    rows = []
    for l in range(L):
        den = nuA ** (2 * l + 2)
        D = par.w * par.w * par.u[l] / (4 * (l + 1)) - par.u[l + 1]
        B0 = bt[l].a * par.rho ** (-nu) / (par.C * wnu * den)
        B1 = Sw * bt[l].b / den
        B2o = bt[l].r / (par.C * wnu * den)
        B2 = R2[l] / (par.C * wnu * den)
        Dp = par.u[l] * ((1 - par.mu) * par.w * par.w / 4 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA)) / (l + 1)
        rows.append((l, B0 / D, B1 / D, B2o / D, B2 / D, (B0 + B1 + B2) / Dp))
    return rows


# ------------------------------------------------------------------------------------------- second evaluation: kernels, np.longdouble, direct convolution
import numpy as np                                                      # noqa: E402

LD = np.longdouble


def need_ld():
    """80-bit np.longdouble (x86-64 Linux): ARM Macs have 64 bits and the exponent range 1e+-308 is too small for l ~ 600"""
    if np.finfo(LD).nmant < 63:
        print("this mode needs an 80-bit np.longdouble (x86-64 Linux); stopping")
        sys.exit(2)


def ld(v):
    """arb ball -> longdouble (midpoint), through its decimal string"""
    return LD(v.mid().str(22, radius=False))


class K3:
    """(a, b, r) as arrays over l, in the unit of theta^-l (theta = nu^2): a, the exact part; b, the kernel of one tail factor (coefficient of lam); r, the
    kernel of two or more, lam included.  A tail convolves as tau (x) kernel; two tails multiply as ut tau (x) ... (the multinomial identity), so the product
    is  a' = a a, b' = a b + b a, r' = a r + r a + ut (lam b + r) * (lam b + r)."""
    ut = None
    lam = None

    def __init__(self, a, b, r):
        self.a, self.b, self.r = a, b, r

    def __add__(self, o):
        return K3(self.a + o.a, self.b + o.b, self.r + o.r)

    def sc(self, c):
        return K3(self.a * c, self.b * c, self.r * c)


def kconv(x, y, n):
    return np.convolve(x, y)[:n]


def kmul(X, Y, n):
    t = K3.lam * X.b + X.r
    u = K3.lam * Y.b + Y.r
    return K3(kconv(X.a, Y.a, n), kconv(X.a, Y.b, n) + kconv(Y.a, X.b, n),
              kconv(X.a, Y.r, n) + kconv(Y.a, X.r, n) + K3.ut * kconv(t, u, n))


def bounds_ld(Xld, par, nu, L, w, real=False):
    """B0-type a, and R(l) = sum_l1 tau^g(l1) r(l - l1) of two_tail_R, from direct longdouble convolution of the kernels (no unit-world trick).  Xld[r] = X_r(l)
    as longdouble, l <= L.  Returns (a_part, R) arrays over j < L in the unscaled unit (multiplied back by theta^j)."""
    need_ld()
    th = LD(nu) ** 2
    nuL = LD(nu)
    wl = LD(w.mid().str(22, radius=False))
    eps = ld(par.eps)
    K3.ut = LD(0) if real else ld(par.ut)
    K3.lam = ld(par.C * par.W)
    n = L + 1
    hx = np.zeros(n, dtype=LD)
    sx = np.zeros(n, dtype=LD)
    ls = np.arange(n, dtype=LD)
    for r in range(1, par.N0 + 1, 2):
        xr = Xld[r][:n]                                                 # already in the unit theta^-l (scaled in arb: theta^-l underflows a longdouble past l ~ 900)
        hx += xr * eps ** r
        sx += np.sqrt((2 * ls + 1) ** 2 + (r * wl) ** 2) * xr * eps ** r
    d0 = np.zeros(n, dtype=LD)
    d0[0] = 1
    z = np.zeros(n, dtype=LD)
    if real:
        uu = np.array([ld(par.u[l]) for l in range(n)], dtype=LD)               # tau_hat(l) = u_l nu^(2l) / theta^l = u_l
        H = K3(hx, uu.copy(), z.copy())
        Sb = K3(sx, (2 * ls + 1 + nuL * wl) * uu, z.copy())
    else:
        H = K3(hx, d0.copy(), z.copy())
        Sb = K3(sx, (nuL * wl + 1) * d0, z.copy())

    def sh(X):
        # one step of the index: f(l) -> f(l - 1) in the scaled unit is f_hat(l-1) / theta
        return K3(np.concatenate(([LD(0)], X.a[:-1])) / th, np.concatenate(([LD(0)], X.b[:-1])) / th, np.concatenate(([LD(0)], X.r[:-1])) / th)

    HH = kmul(H, H, n)
    E = sh(HH)                                                          # E_i = (1/4) sum_a H_a H_(i-1-a)
    E = E.sc(LD(1) / 4)
    G = K3(z.copy(), z.copy(), z.copy())
    for i in range(1, n):
        acc = K3(E.a[i:i + 1].copy(), E.b[i:i + 1].copy(), E.r[i:i + 1].copy())
        if i > 1:
            ga = K3(G.a[1:i], G.b[1:i], G.r[1:i])
            ee = K3(E.a[i - 1:0:-1], E.b[i - 1:0:-1], E.r[i - 1:0:-1])      # E_(i-a), a = 1..i-1
            t = K3.lam * ga.b + ga.r
            u = K3.lam * ee.b + ee.r
            acc = K3(acc.a + (ga.a * ee.a).sum(keepdims=True),
                     acc.b + (ga.a * ee.b).sum(keepdims=True) + (ee.a * ga.b).sum(keepdims=True),
                     acc.r + (ga.a * ee.r).sum(keepdims=True) + (ee.a * ga.r).sum(keepdims=True) + K3.ut * (t * u).sum(keepdims=True))
        G.a[i], G.b[i], G.r[i] = acc.a[0] / (2 * i), acc.b[0] / (2 * i), acc.r[0] / (2 * i)
    # the product G_a E_(i-a) is a product of index sequences with a plain sum over a: the tails of G and E carry their own index, so the kernel of the product is the sum.
    # S-hat: Sa = Sb + G * Sa
    Sa = K3(z.copy(), z.copy(), z.copy())
    for l in range(n):
        acc = K3(Sb.a[l:l + 1].copy(), Sb.b[l:l + 1].copy(), Sb.r[l:l + 1].copy())
        if l >= 1:
            ga = K3(G.a[1:l + 1], G.b[1:l + 1], G.r[1:l + 1])
            sa = K3(Sa.a[l - 1::-1][:l], Sa.b[l - 1::-1][:l], Sa.r[l - 1::-1][:l])
            t = K3.lam * ga.b + ga.r
            u = K3.lam * sa.b + sa.r
            acc = K3(acc.a + (ga.a * sa.a).sum(keepdims=True),
                     acc.b + (ga.a * sa.b).sum(keepdims=True) + (sa.a * ga.b).sum(keepdims=True),
                     acc.r + (ga.a * sa.r).sum(keepdims=True) + (sa.a * ga.r).sum(keepdims=True) + K3.ut * (t * u).sum(keepdims=True))
        Sa.a[l], Sa.b[l], Sa.r[l] = acc.a[0], acc.b[0], acc.r[0]
    A = np.zeros(L, dtype=LD)
    Bk = np.zeros(L, dtype=LD)
    Rk = np.zeros(L, dtype=LD)
    for j in range(L):
        cj = (2 * j + 2 + nuL * wl) / (4 * (j + 1))
        tot_a, tot_r, tot_b = LD(0), LD(0), LD(0)
        if j >= 1:
            ga = K3(G.a[1:j + 1], G.b[1:j + 1], G.r[1:j + 1])
            sa = K3(Sa.a[j - 1::-1][:j], Sa.b[j - 1::-1][:j], Sa.r[j - 1::-1][:j])
            tot_a += cj * (ga.a * sa.a).sum()
            tot_b += cj * ((ga.a * sa.b).sum() + (sa.a * ga.b).sum())
            tot_r += cj * ((ga.a * sa.r).sum() + (sa.a * ga.r).sum() + K3.ut * ((K3.lam * ga.b + ga.r) * (K3.lam * sa.b + sa.r)).sum())
        ga = K3(G.a[1:j + 2], G.b[1:j + 2], G.r[1:j + 2])
        hh = K3(H.a[j::-1][:j + 1], H.b[j::-1][:j + 1], H.r[j::-1][:j + 1])
        # sum_i G_i H_(j+1-i) = theta^(j+1) sum G_hat H_hat: in the unit theta^-j it is theta times the hat sum
        tot_a += th * (ga.a * hh.a).sum()
        tot_b += th * ((ga.a * hh.b).sum() + (hh.a * ga.b).sum())
        tot_r += th * ((ga.a * hh.r).sum() + (hh.a * ga.r).sum() + K3.ut * ((K3.lam * ga.b + ga.r) * (K3.lam * hh.b + hh.r)).sum())
        A[j], Rk[j], Bk[j] = tot_a, tot_r, tot_b
    g = 2 / (nuL * wl + 1)
    k0 = ld(par.k0)
    tau = np.zeros(L, dtype=LD)
    tau[0] = K3.ut
    for j in range(1, L):
        tau[j] = tau[j - 1] * k0 * np.exp(g) / j
    R = np.convolve(tau, Rk)[:L]                                         # beta_R(j) / theta^j
    return A, R, Bk, th


class View:
    """what lz_eval reads from a majorant: L0, w and X as lists"""

    def __init__(self, F, X):
        self.L0, self.w, self.X, self.N = F.L0, F.w, X, F.N


def planted_pair(path, nu, ma, mb, Ls=(0, 1, 2, 3, 4)):
    """Planted two-tail case.  The only tail orders are MA and MB (MA + MB < nu: the pair fits once, no tail fits twice), both of weight w = 1 (amplitude s C q^(m/2) w
    u_l m^(2l), scale s), so the direct beta_nu(l) is exactly a polynomial a + b s + c s^2 in s and the pair part is c s^2, from three direct runs (s = 0, 1, 2).  The bound
    is the code of the real run with W = 2 w (R of two_tail_R).  The pair has (m1^2 + m2^2) / nu^2 = 1 - 2 MA MB / nu^2 per index step (0.82 at nu = 1001, MA = 101),
    so the identity loses (1/0.82)^l, the per-tail replacement would lose 2^l or more.  Gate: pair bound / pair direct >= 1 and <= 10 (3/2)^l for every l in Ls (W^2 counts the pairs (MA, MA) and (MB, MB) too, a factor 2, and the
    identity loses 1/0.82 per step; the shift-invariant kernel of the lapse recursion 1/(2 i) adds more: measured growth 1.9, 1.7, 1.5, 1.5 per step at l = 1 to 4).
    --mutate=pl_old: the old two-or-more part (nu^(2 l') per tail); --mutate=pl_half: R / 100 (the bound falls under the direct)."""
    M = load_table(path)
    par = Par(M)
    w = arb(1)
    direct = {}
    for sc in (0, 1, 2):
        F = FM(M.L0)
        F.start()
        for r in range(3, 100, 2):
            F.put(r, M.X[r])
        for m in range(101, nu, 2):
            F.put(m, [(sc * par.C * par.q.sqrt() ** m * w * par.u[l] * arb(m) ** (2 * l) if m in (ma, mb) else arb(0)) for l in range(F.N)])
        for k in range(2, nu, 2):
            if k not in F.gh:
                F.lapse(k)
        direct[sc] = F.beta(nu)
        if sc == 1:
            V = View(F, {r: F.X[r].coeffs() + [arb(0)] * F.N for r in range(1, 100, 2)})
    par.W = 2 * w
    L = max(Ls) + 1
    R2 = two_tail_R(V, par, nu, L)
    qn = par.q.sqrt() ** nu
    ok = True
    print(f"planted pair: nu = {nu}, tail orders {ma} and {mb}, weight 1; | l | pair part of the direct beta (s^2 coefficient) | pair bound | bound / direct | one-tail part / pair |")
    for l in Ls:
        pair = (direct[2][l] - 2 * direct[1][l] + direct[0][l]) / 2
        one = direct[1][l] - direct[0][l] - pair
        rr = V and (R2[l] if MUT != "pl_old" else lz_old_r(V, par, nu, l))
        if MUT == "pl_half":
            rr = rr / 100
        ub = qn * rr
        rt = ub / pair
        good = bool(rt.lower() >= 1) and bool(rt.upper() <= 10 * arb(3) ** l / arb(2) ** l)
        ok &= good
        print(f"| {l} | {pair.upper().str(5, radius=False)} | {ub.upper().str(5, radius=False)} | {float(rt.mid().str(6, radius=False)):.4g}{'' if good else ' FAILS'} | {float((one / pair).mid().str(4, radius=False)):.3g} |")
    return ok


def lz_old_r(V, par, nu, l):
    bt = lz_eval(V, par.u, nu, par.eps, par.C * par.W, par.N0)
    return bt[l].r


def planted(path, nus, lam_s, L=None, lcheck=None):
    """Gate: the bound dominates the direct beta_nu(l) of the template run with every tail scaled by LAM (planted: two-or-more tails dominate), and is within a
    factor 10 of the direct value where the pair structure is attained (l <= lcheck).  Direct: arb convolutions of the exact table and the templates
    LAM C q^(m/2) w_m u_l m^(2l), 101 <= m < nu.  Bound: a eps^-nu + LAM C q^(nu/2) w_nu S_w b + q^(nu/2) R with the new R (lam = LAM C W)."""
    M = load_table(path)
    par = Par(M)
    Lam = parse_q(lam_s)
    L = M.L0 if L is None else L
    for r in range(3, par.N0 + 1, 2):
        for k in range(2, r, 2):
            if k not in M.gh:
                M.build_lapse(k)
        M.build_S(r)
    par.C = par.C * Lam
    ok = True
    todo = sorted(nus)
    w2 = lambda m: (arb(par.N0) / m) ** 2
    print(f"planted: tails scaled by {lam_s}; table L0 = {M.L0}; | nu | l | direct beta | bound | bound/direct |")
    for m in range(par.N0 + 2, todo[-1] + 1, 2):
        for k in range(2, m, 2):
            if k not in M.gh:
                M.build_lapse(k)
        if m in todo:
            beta = M.beta(m)
            bt = lz_eval(M, par.u, m, par.eps, par.C * par.W, par.N0)
            R2 = two_tail_R(M, par, m, L)
            qn = par.q ** (m // 2) * par.q.sqrt()
            Sw = lz_Sw(m, par.rho, 2)
            wnu = w2(m)
            worst_lo, worst_hi = None, None
            for l in range(L):
                ub = bt[l].a * par.eps ** (-m) + par.C * qn * wnu * Sw * bt[l].b + qn * R2[l]
                ratio = (ub / beta[l])
                lo = float(ratio.lower().mid().str(8, radius=False)) if hasattr(ratio, "lower") else 0
                good = bool(ratio.lower() >= 1)
                ok &= good
                if lcheck is None or l <= lcheck:
                    worst_hi = lo if worst_hi is None else max(worst_hi, lo)
                worst_lo = lo if worst_lo is None else min(worst_lo, lo)
                if l in (0, 2, 5, 10, 20, L - 1):
                    print(f"| {m} | {l} | {beta[l].upper().str(5, radius=False)} | {ub.upper().str(5, radius=False)} | {lo:.4g}{'' if good else ' FAILS'} |")
            print(f"  nu = {m}: min bound/direct over l < {L}: {worst_lo:.4g}; max over l <= {lcheck}: {worst_hi:.4g}")
            if lcheck is not None and worst_hi is not None:
                ok &= worst_hi <= 10.0
        qm = par.q.sqrt() ** m
        M.X[m] = [par.C * qm * w2(m) * par.u[l] * arb(m) ** (2 * l) for l in range(M.N)]
        M.build_S(m)
    return ok


# -------------------------------------------------------------------------------------------------------------------- the majorant with polynomial products
class FM:
    """The majorant of route3_signed.MajA / route3_super.MajC with every convolution an arb_poly product (the same recursions, the same balls up to rounding):
    X_nu(l) = (X_nu(l+1) + beta_nu(l)) / |a^nu_l| backward from X_nu(L0) = Y t_L0, beta from the lapses g^(k) (even k) and S-hat; l < N = L0 + 3."""

    def __init__(self, L0):
        ctx.prec = 200
        self.L0, self.N = L0, L0 + 3
        self.w = 2 * arb.pi() / arb("1.64389375")
        t = [arb(1)]
        for l in range(self.N):
            t.append(t[-1] * self.amod(1, l))
        self.t = t
        self.X, self.Sh, self.gh, self.eh = {}, {}, {}, {}
        self.X[1] = arb_poly(t[:self.N])
        self.Sh[1] = arb_poly([((2 * l + 1) ** 2 + self.w * self.w).sqrt() * t[l] for l in range(self.N)])
        self.shell = {}

    def amod(self, nu, l):
        w2 = (nu * self.w / 2) ** 2
        return (((l + arb(1) / 2) ** 2 + w2) * ((l + 1) ** 2 + w2)).sqrt() / (l + 1)

    def cmod(self, nu, j):
        return (((2 * j + 2) ** 2) + (nu * self.w) ** 2).sqrt() / (4 * (j + 1))

    def tr(self, p):
        return p.truncate(self.N)

    def lapse(self, k):
        """eh[k], gh[k] (even k) from the odd X below k and the lower lapses"""
        N = self.N
        acc = arb_poly([0])
        for k1 in range(1, k, 2):
            acc = acc + self.tr(self.X[k1] * self.X[k - k1])
        c = acc.coeffs()
        e = [arb(0)] + [c[n] / 4 if n < len(c) else arb(0) for n in range(N - 1)]
        self.eh[k] = arb_poly(e)
        nest = arb_poly([0])
        for k1 in range(2, k - 1, 2):
            nest = nest + self.tr(self.gh[k1] * self.eh[k - k1])
        nc = nest.coeffs()
        nc += [arb(0)] * (N - len(nc))
        self.gh[k] = arb_poly([arb(0)] + [(e[i] + nc[i]) / (2 * i) for i in range(1, N)])

    def build_S(self, m):
        N = self.N
        xc = self.X[m].coeffs()
        xc += [arb(0)] * (N - len(xc))
        acc = arb_poly([((2 * l + 1) ** 2 + (m * self.w) ** 2).sqrt() * xc[l] for l in range(N)])
        for k in range(2, m, 2):
            acc = acc + self.tr(self.gh[k] * self.Sh[m - k])
        self.Sh[m] = self.tr(acc)

    def beta(self, nu):
        L0 = self.L0
        P1, P2 = arb_poly([0]), arb_poly([0])
        for k in range(2, nu, 2):
            m = nu - k
            P1 = P1 + self.gh[k] * self.Sh[m]
            P2 = P2 + self.gh[k] * self.X[m]
        c1, c2 = P1.coeffs(), P2.coeffs()
        c1 += [arb(0)] * (L0 + 2 - len(c1))
        c2 += [arb(0)] * (L0 + 2 - len(c2))
        return [(self.cmod(nu, j) * c1[j] if j >= 1 else arb(0)) + c2[j + 1] for j in range(L0)]

    def step(self, nu, Xb, beta):
        L0, N = self.L0, self.N
        Xn = [arb(0)] * N
        Xn[L0] = Xb * self.t[L0]
        for l in range(L0 - 1, -1, -1):
            Xn[l] = (Xn[l + 1] + beta[l]) / self.amod(nu, l)
        for l in range(L0 + 1, N):
            Xn[l] = Xb * self.t[l]
        return Xn

    def put(self, nu, Xn):
        """X_nu given; builds the lapse of order nu + 1 and S-hat_nu"""
        self.X[nu] = arb_poly(Xn)
        self.build_S(nu)
        if nu + 1 not in self.gh:
            self.lapse(nu + 1)

    def start(self):
        self.lapse(2)

    def add_level(self, nu, Y):
        beta = self.beta(nu)
        Xn = self.step(nu, Y, beta)
        Xz = self.step(nu, arb(0), beta)
        self.put(nu, Xn)
        return Xn, 1 - Xz[0] / Xn[0]


def load_crude(path):
    d = pickle.load(open(path, "rb"))
    out = {}
    for nu, v in d.items():
        out[nu] = {"j0": v["j0"], "Q": t2a(v["Q"]), "C2": t2a(v["C2"]), "Xl": [t2a(x) for x in v["Xl"]]}
    return out


def xbd(Cd, nu, l):
    P = Cd[nu]
    return P["Xl"][l] if l < P["j0"] else P["Q"] + P["C2"] / (l - 1)


def exact_fast(N0, Lmax, crude_path, out):
    """the exact majorant of the orders <= N0 at L0 = Lmax, levels Y_nu = X^bd_nu(Lmax) of Crude (cached), by arb_poly products; pickled as exact_table"""
    t0 = time.time()
    Cd = load_crude(crude_path)
    F = FM(Lmax)
    F.start()
    X = {}
    for nu in range(3, N0 + 1, 2):
        Y = xbd(Cd, nu, Lmax).upper()
        Xn, share = F.add_level(nu, arb(Y))
        X[nu] = [a2t(v) for v in Xn]
        if nu % 20 == 1 or nu == N0:
            print(f"[{time.time() - t0:.0f} s] nu = {nu}, X(0) = {Xn[0].upper().str(6, radius=False)}, level share {float(share.upper().mid().str(5, radius=False)):.1e}", flush=True)
    with open(out, "wb") as f:
        pickle.dump({"N0": N0, "Lmax": Lmax, "X": X, "prec": 200}, f)
    return True


XH, KU = arb("0.27018"), arb("4.2")                                       # Lemma U (10.18.1): sup_l |u_nu(l)| <= XH KU^nu / nu^2


def u_bound(nu):
    return XH * KU ** nu / (arb(nu) * nu)


def ub_sup(Cd, nu, L0):
    """sup over l >= L0 of Crude's pointwise bound X^bd_nu(l) (nu in the cache): the list below j0 = 2 nu, Q + C2/(l - 1) from j0 on (falling in l)"""
    P = Cd[nu]
    j0 = P["j0"]
    best = P["Q"] + P["C2"] / (max(L0, j0) - 1)
    for l in range(L0, j0):
        best = max(best, P["Xl"][l])
    return best.upper()


def level_run(N0, Lmax, crude_path, N1, mu_s, q_s, cl_s, tab_out=None, tab_in=None):
    """The direct template run with the cut.  Orders <= N0: the exact majorant at L0 = Lmax (Crude's levels).  Odd nu in (N0, N1]: L0 = ceil(cl nu), the template
    T_nu(l) = x_N0 q^((nu - N0)/2) (N0/nu)^2 ut kappa0^l nu^(2l) / l!  for l < L0 and U_nu t_l (Lemma U) for l >= L0, the majorant X_nu from beta of the orders below
    (exact, or the cut template) and the level T_nu(L0).  Gates: X_nu(l) <= T_nu(l) for every l < L0; the level T_nu(L0) / t_L0 >= U_nu (H1 by Lemma U)."""
    t0 = time.time()
    mu, q, cl = parse_q(mu_s), parse_q(q_s), parse_q(cl_s)
    if MUT == "lvl_q":
        q = arb("0.009")
    Cd = load_crude(crude_path)
    F = FM(Lmax)
    F.start()
    Xs = {}
    big = pickle.load(open(tab_in, "rb")) if tab_in else None
    for nu in range(3, N0 + 1, 2):
        if big is not None:
            # the exact majorant of a longer table, cut to l < N (the lapses and S-hat are causal in l, so the cut loses nothing below N)
            F.put(nu, [t2a(t) for t in big["X"][nu][:F.N]])
            continue
        Y = xbd(Cd, nu, Lmax).upper()
        Xn, _ = F.add_level(nu, arb(Y))
        Xs[nu] = [a2t(v) for v in Xn]
    print(f"[{time.time() - t0:.0f} s] exact orders <= {N0} at L0 = {Lmax}", flush=True)
    if tab_out:
        with open(tab_out, "wb") as f:
            pickle.dump({"N0": N0, "Lmax": Lmax, "X": Xs, "prec": 200}, f)
    par = Par(F, mu_s=mu_s, q_s=q_s, N0=N0, lmax=Lmax)
    par.q = q
    xN = F.X[N0].coeffs()[0].upper()
    k0 = par.k0
    N = F.N
    u = par.u
    ok, worst, wnu, lvl_min = True, 0.0, 0, 1e300
    for nu in range(N0 + 2, N1 + 1, 2):
        L0 = int(math.ceil(float((cl * nu).mid())))
        assert L0 + 2 <= Lmax, "Lmax too small"
        beta = F.beta(nu)
        qn = q.sqrt() ** (nu - N0)
        pre = xN * qn * (arb(N0) / nu) ** 2
        T = [pre * u[l] * arb(nu) ** (2 * l) for l in range(L0 + 1)]
        Xb = T[L0] / F.t[L0]
        Ub = ub_sup(Cd, nu, L0) if nu in Cd else u_bound(nu)
        if MUT == "lvl_u":
            Ub = Ub * arb(10) ** 60
        lv = float((Xb / Ub).mid().log().mid().str(8, radius=False)) / math.log(10) if Xb > 0 else -1e300
        good_lv = bool(Xb >= Ub)
        Xn = [arb(0)] * (L0 + 1)
        Xn[L0] = T[L0]
        for l in range(L0 - 1, -1, -1):
            Xn[l] = (Xn[l + 1] + beta[l]) / F.amod(nu, l)
        rat = [(Xn[l].upper() / T[l].lower()).upper() for l in range(L0)]
        lw = max(range(L0), key=lambda l: float(rat[l].mid().str(10, radius=False)))
        rw = float(rat[lw].mid().str(10, radius=False))
        r0 = float(rat[0].mid().str(10, radius=False))
        good = rw <= 1.0
        ok &= good and good_lv
        lvl_min = min(lvl_min, lv)
        if rw > worst:
            worst, wnu = rw, nu
        if nu <= N0 + 6 or nu % 50 == 1 or nu == N1 or not (good and good_lv):
            print(f"  nu = {nu}: L0 = {L0}, X(0)/T(0) = {r0:.12g}, worst X(l)/T(l) = {rw:.5g} at l = {lw}; log10 [level / bound] = {lv:.2f}{'' if good_lv else ' FAILS'}"
                  f"{'' if good else ' X > T FAILS'}   [{time.time() - t0:.0f} s]", flush=True)
        if not (good and good_lv):
            break
        Tt = [T[l] for l in range(L0)] + [(arb(0) if MUT == "nocut" else Ub * F.t[l]) for l in range(L0, N)]
        F.put(nu, Tt)
    print(f"worst X_nu(l)/T_nu(l) over odd nu in ({N0}, {nu}]: {worst:.5g} (nu = {wnu}); smallest log10 [level/bound] {lvl_min:.2f}; " + ("closes" if ok else "FAILS"))
    return ok


def lz_level(path, nus, Ls, mu_s, q_s, rho_s, N0, quiet=False):
    """Lemma Z at the level L0 = Ls[nu]: the bound B = B0 + B1 + B2 (one tail with S_w, two or more by the multinomial identity) over D'_l, the margin with the
    true |a^nu_l| >= (nu^2 w^2 / 4 + (l + 1/2)^2) / (l + 1), for every l < Ls[nu], per odd nu.  Gate: max_l B / D' < 1."""
    M = load_table(path, N0)
    par = Par(M, mu_s=mu_s, q_s=q_s, rho_s=rho_s, N0=N0)
    ok = True
    out = {}
    f = lambda v: float(v.upper().mid().str(6, radius=False))
    for nu, L in zip(nus, Ls):
        rows = bounds(M, par, nu, L)
        nuA = arb(nu)
        sc = [par.w * par.w * par.u[r[0]] / (4 * (r[0] + 1)) - par.u[r[0] + 1] for r in rows]
        dp = [par.u[r[0]] * ((1 - par.mu) * par.w * par.w / 4 + (arb(r[0]) + arb(1) / 2) ** 2 / (nuA * nuA)) / (r[0] + 1) for r in rows]
        if MUT == "lzl_plain":                        # D instead of D' (the plain margin: B1 / D reaches 6.7 at nu = 553, l = 1102)
            dp = sc
        m = [max(f(r[k] * sc[i] / dp[i]) for i, r in enumerate(rows)) for k in (1, 2, 4)]
        tot = [((r[1] + r[2] + (r[3] if MUT == "lzl_old" else r[4])) * sc[i] / dp[i], i) for i, r in enumerate(rows)]
        top = max(tot, key=lambda t: f(t[0]))
        good = bool(top[0].upper() < 1)
        ok &= good
        out[nu] = (m, f(top[0]), top[1])
        if not quiet:
            print(f"| {nu} | {L} | {m[0]:.3g} | {m[1]:.4g} | {m[2]:.3g} | {f(top[0]):.4g} (l = {top[1]}){'' if good else ' FAILS'} |", flush=True)
    return ok, out


def second_eval(path, nus, cl, mu_s, q_s, rho_s, N0, tol=1e-12):
    """The second evaluation of B0/D, B1/D, B2/D (np.longdouble, np.convolve, K3 kernels with the product rule written out: no unit-world trick, no T3) against
    the first (arb T3 + the unit world), per nu over l < ceil(cl nu): the worst relative difference.  Shares the exact table, the formulas of 10.16.1 and the
    constants (w, C, W, eps, S_w).  Gate: <= TOL.  --mutate=se_perturb scales the S-hat tail slot by 1.001 in the second evaluation."""
    need_ld()
    M = load_table(path, N0)
    par = Par(M, mu_s=mu_s, q_s=q_s, rho_s=rho_s, N0=N0)
    ok = True
    print("| nu | L | worst rel diff B0/D | B1/D | B2/D |")
    print("|---|---|---|---|---|")
    for nu in nus:
        L = int(math.ceil(cl * nu))
        rows = bounds(M, par, nu, L)
        Xld = {r: np.array([ld(M.X[r][l] / arb(nu) ** (2 * l)) for l in range(L + 1)], dtype=LD) for r in range(1, N0 + 1, 2)}
        if MUT == "se_perturb":
            par_u = par.ut
            par.ut = par.ut * arb("1.001")
        A, _, Bk, th = bounds_ld(Xld, par, nu, L, M.w, real=True)
        _, Rk, _, th = bounds_ld(Xld, par, nu, L, M.w, real=False)
        if MUT == "se_perturb":
            par.ut = par_u
        rho = ld(par.rho)
        C, wnu, Sw = ld(par.C), LD(par.N0) ** 2 / LD(nu) ** 2, ld(par.S(nu))
        worst = [0.0, 0.0, 0.0]
        skipped = [0, 0, 0]
        for l in range(L):
            B0 = A[l] * rho ** (-nu) / (C * wnu * th)
            B1 = Sw * Bk[l] / th
            B2 = Rk[l] / (C * wnu * th)
            for k, (v, ref) in enumerate(((B0, rows[l][1]), (B1, rows[l][2]), (B2, rows[l][4]))):
                D = ld(par.w * par.w * par.u[l] / (4 * (l + 1)) - par.u[l + 1])
                rv = ld(ref)
                if rv == 0 or not np.isfinite(rv) or abs(rv) < LD("1e-4000"):          # beyond the longdouble range: not compared
                    skipped[k] += 1
                    continue
                worst[k] = max(worst[k], float(abs(v / D / rv - 1)))
        good = max(worst) <= tol
        ok &= good
        print(f"| {nu} | {L} | {worst[0]:.2e} ({L - skipped[0]} of {L} l compared) | {worst[1]:.2e} | {worst[2]:.2e}{'' if good else ' FAILS'} |", flush=True)
    return ok


def family(path, N0, mu_s, q_s, rho_s, cl, nu0, ratio, n, only=None):
    """The family in l.  For each l the claim at every nu >= nu_min(l) follows from the inequality at one nu (B01 nu^2 nonincreasing, B2 nonincreasing, D' = u_l [(1 - mu) w^2 / 4 +
    (l + 1/2)^2 / nu^2] / (l + 1), and B2 <= D_l): so grid nu_i = nu0 ratio^i (odd) and check B / D' < 1 at nu_i for every l < L0(nu_(i+1)), which covers every l in
    [L0(nu_i), L0(nu_(i+1))) and every nu >= nu_i (and the l < L0(nu_i) below).  Prints the worst ratio and its l per grid point."""
    grid = []
    v = float(nu0)
    for i in range(n + 1):
        g = int(v)
        g += 1 - g % 2
        grid.append(g)
        v *= ratio
    Ls = [int(math.ceil(cl * grid[i + 1])) for i in range(n)]
    print(f"grid {grid}; l < {Ls}")
    print("| nu_i | l range | max B0/D' | max B1/D' | max B2/D' | max (B0 + B1 + B2)/D' (at l) |")
    print("|---|---|---|---|---|---|")
    ok = True
    sel = range(n) if only is None else [only]
    for i in sel:
        okk, out = lz_level(path, [grid[i]], [Ls[i]], mu_s, q_s, rho_s, N0, quiet=True)
        m, tot, lt = out[grid[i]]
        ok &= okk
        print(f"| {grid[i]} | [0, {Ls[i]}) | {m[0]:.3g} | {m[1]:.4g} | {m[2]:.3g} | {tot:.4g} ({lt}){'' if okk else ' FAILS'} |", flush=True)
    return ok


def fm_check(N0, L0, crude_path, tol="1e-40"):
    """FM (arb_poly products) against route3_super.MajC (python loops) on the same levels Y: the worst relative difference of every X_nu(l), nu <= N0, l < L0 + 3, at most TOL.
    --mutate=fm_perturb multiplies one level by 1 + 1e-30 in FM only (the gate then fails)."""
    Cd = load_crude(crude_path)
    ctx.prec = 200
    F = FM(L0)
    F.start()
    S = MajC(L0)
    worst = arb(0)
    for nu in range(3, N0 + 1, 2):
        Y = xbd(Cd, nu, L0).upper()
        Xf, _ = F.add_level(nu, arb(Y) * (arb(1) + arb(10) ** -30 if (MUT == "fm_perturb" and nu == 7) else 1))
        Xs, _ = S.add_order_level(nu, arb(Y))
        for l in range(F.N):
            d = abs(Xf[l].mid() - Xs[l].mid()) / abs(Xs[l].mid())
            worst = max(worst, d)
    ok = bool(worst < arb(tol))
    print(f"FM against MajC, nu <= {N0}, L0 = {L0}: worst relative difference of the midpoints {worst.str(3, radius=False)} (gate {tol}): {'ok' if ok else 'FAILS'}")
    return ok


def level_closed(mu_s, q_s, cl_s, nu0, nu1=801):
    """H1 at the template level for every odd nu >= NU0, by Lemma U.  With f(nu) = T_nu(L0(nu)) / t_L0 over U_nu = xh K^nu / nu^2 (L0 = ceil(cl nu)):
    (1) f(NU0) >= 1 (arb); (2) the template over t rises in l up to L0(nu + 2): kappa0 (nu + 2)^2 >= (l + 1) |a^1_l| for L0(nu) <= l < L0(nu + 2), checked for odd nu <= NU1 and
    by (l + 1)^2 + w^2 / 4 <= kappa0 nu^2 beyond (hand: l + 1 < cl nu + 2, so it is enough that (kappa0 - cl^2) nu^2 > 4 cl nu + 4 + w^2 / 4, and 0.0108 nu^2 > 7.24 nu + 7.7 with 0.0108 <= kappa0 - cl^2 = 0.010863); (3) at fixed L the level gains q ((nu + 2)/nu)^(2L - 2) >= q h(NU0), h(nu) = (1 + 2/nu)^(2 cl nu - 2)
    (increasing), against the bound's gain K^2 nu^2 / (nu + 2)^2 <= K^2: q h(NU0) >= K^2.  Then f(nu + 2) >= f(nu) for every odd nu >= NU0.  --mutate=lc_q (q = 0.009) fails (3), --mutate=lc_c (0.0112 for 0.0108, above kappa0 - cl^2) fails (2)."""
    mu, q, cl = parse_q(mu_s), parse_q(q_s), parse_q(cl_s)
    if MUT == "lc_q":
        q = arb("0.009")
    w = 2 * arb.pi() / arb("1.64389375")
    k0 = mu * w * w / 4
    ok = True
    # (1) f(NU0) from the template with x_N0 of any table: f is proportional to x_N0 q^(-N0/2): taken from the cached 2910-long table by the caller; here the pure ratio part
    # (2)
    bad = None
    for nu in range(nu0, nu1 + 1, 2):
        L0 = int(math.ceil(float((cl * nu).mid())))
        L1 = int(math.ceil(float((cl * (nu + 2)).mid())))
        for l in range(L0, L1):
            a1 = (((l + arb(1) / 2) ** 2 + w * w / 4) * ((l + 1) ** 2 + w * w / 4)).sqrt()
            if not (k0 * (nu + 2) ** 2 >= a1):
                bad = (nu, l)
                break
        if bad:
            break
    nuB = nu1 + 2
    c_hand = arb("0.0112") if MUT == "lc_c" else arb("0.0108")
    hand = bool(c_hand <= k0 - cl * cl) and bool(c_hand * nuB * nuB > arb("7.24") * nuB + arb("7.7")) and bool(2 * c_hand * nuB > arb("7.24")) and bool(4 + w * w / 4 <= arb("7.7"))
    ok &= (bad is None) and hand
    print(f"(2) template / t_l nondecreasing up to L0(nu + 2) for odd nu in [{nu0}, {nu1}]: {'ok' if bad is None else 'FAILS at ' + str(bad)}; hand step above {nu1}: {'ok' if hand else 'FAILS'}")
    # (3)
    h0 = (1 + arb(2) / nu0) ** (2 * cl * nu0 - 2)
    gain = q * h0
    K2 = KU * KU
    g3 = bool(gain >= K2)
    ok &= g3
    print(f"(3) q h(NU0) = {gain.str(6, radius=False)} against K^2 = {K2.str(6, radius=False)}: {'ok' if g3 else 'FAILS'}")
    return ok


def crude_cache(N, out, lcap=1400):
    """Crude's pointwise bound X^bd_nu(l) for odd nu <= N (l < j0: Xl[nu][l]; l >= j0: Q + C2/(l - 1)), cached as integer tuples for load_crude"""
    t0 = time.time()
    Cr = Crude(N)
    ctx.prec = 200
    d = {}
    for nu in range(3, N + 1, 2):
        Cr.add_order(nu)
        P = Cr.parts[nu]
        d[nu] = {"j0": P["j0"], "Q": a2t(P["Q"].upper()), "C2": a2t(P["C2"].upper()), "Xl": [a2t(v.upper()) for v in Cr.Xl[nu][:min(P["j0"], lcap)]]}
        if nu % 20 == 1 or nu == N:
            print(f"[{time.time() - t0:.0f} s] nu = {nu}, j0 = {P['j0']}", flush=True)
    with open(out, "wb") as f:
        pickle.dump(d, f)
    return True


# ------------------------------------------------------------------------------------------- 10.20: kernels past the table, envelope, Lemma Z for every l
KSEQ = ("H", "Sb", "E", "G", "R", "Sa", "Eb", "Gb", "GbSa", "kSL", "kH", "bS", "bH")


def tk_build(path, N0, Lk, out, rho_s="13/10"):
    """The unit-tail kernels of 10.20 (nu-free) from the exact majorant table of the orders <= N0 (index l <= Lk + 1), in arb at 200 bits:
    H = sum eps^r X_r, Sb = sum |2l+1+i r w| eps^r X_r, E = (H*H)/4 shifted, G = lapse (1/(2i) at the absolute index), R = (1 - G)^-1, Sa = R*Sb,
    Eb = H/2 shifted and Gb the same recursions with one tail at index 0 (the b part), kSL = R*(Gb*Sa) (the tail through a lapse, S part),
    kH = Gb*H + G (the tail through a lapse or the direct factor, H part), bS = G*Sa, bH = G*H (the exact beta = c_j bS + bH).  Written as a pickle."""
    t0 = time.time()
    M = load_table(path, N0)
    par = Par(M, N0=N0, rho_s=rho_s)
    w, eps = M.w, par.eps
    L = Lk + 2
    rs = list(range(1, N0 + 1, 2))
    H = [sum((M.X[r][l] * eps ** r for r in rs), arb(0)) for l in range(L)]
    Sb = [sum((((2 * l + 1) ** 2 + (r * w) ** 2).sqrt() * M.X[r][l] * eps ** r for r in rs), arb(0)) for l in range(L)]
    print(f"[{time.time() - t0:.0f} s] H, Sb", flush=True)

    def conv(a, b, n):
        pa, pb = arb_poly(a[:n]), arb_poly(b[:n])
        c = (pa * pb).coeffs()[:n]
        return c + [arb(0)] * (n - len(c))

    HH = conv(H, H, L)
    E = [arb(0)] + [HH[i - 1] / 4 for i in range(1, L)]
    Eb = [arb(0)] + [H[i - 1] / 2 for i in range(1, L)]
    G = [arb(0)] * L
    Gb = [arb(0)] * L
    for i in range(1, L):
        G[i] = (E[i] + sum((G[a] * E[i - a] for a in range(1, i)), arb(0))) / (2 * i)
        Gb[i] = (Eb[i] + sum((Gb[a] * E[i - a] + G[a] * Eb[i - a] for a in range(1, i)), arb(0))) / (2 * i)
        if i % 500 == 0:
            print(f"[{time.time() - t0:.0f} s] G, Gb at {i}", flush=True)
    R = [arb(1)] + [arb(0)] * (L - 1)
    for j in range(1, L):
        R[j] = sum((G[i] * R[j - i] for i in range(1, j + 1)), arb(0))
    Sa = conv(R, Sb, L)
    GbSa = [arb(0)] + conv(Gb, Sa, L)[1:]          # Gb[0] = 0, so the product has no i = 0 term
    kSL = conv(R, GbSa, L)
    GbH = conv(Gb, H, L + 1) if False else None
    GH = conv(G, H, L)
    GbH = conv(Gb, H, L)
    bS = conv(G, Sa, L)
    kH = [GbH[j + 1] + G[j + 1] if j + 1 < L else None for j in range(L)]
    bH = [GH[j + 1] if j + 1 < L else None for j in range(L)]
    n = L - 1
    d = {"N0": N0, "Lk": Lk, "L": n, "eps": a2t(eps), "w": a2t(w)}
    for nm, v in (("H", H), ("Sb", Sb), ("E", E), ("G", G), ("R", R), ("Sa", Sa), ("Eb", Eb), ("Gb", Gb), ("GbSa", GbSa), ("kSL", kSL), ("kH", kH), ("bS", bS), ("bH", bH)):
        d[nm] = [a2t(x) for x in v[:n]]
    with open(out, "wb") as f:
        pickle.dump(d, f)
    print(f"[{time.time() - t0:.0f} s] wrote {out}: {n} indices", flush=True)
    return True


class TK:
    """Envelope of the kernels of tk_build past the table (10.20).  A sequence u has the envelope  u_i <= uh t_i (i + 1)  for every i >= N, t_i = |T^1_i|.  Facts
    used (each proved in 10.20): t_{m-a}/t_m <= (m - a + 1/2)^-a (r_m = |a^1_m| >= m + 1/2); r_m increases for m >= 1 (log t is convex there), so
    t_a t_{m-a} <= t_N t_{m-N} for N <= a <= m - N.  For m >= I0 = 2N + 1 the convolution (f g)_m splits into a < N (f table, g envelope), m - a < N (g table, f envelope),
    and both >= N, which gives  (f g)_m <= t_m (m + 1) [gh Lam(f) + fh Lam(g) + fh gh kC],  Lam(f) = sum_{a<N} f_a zeta_a, zeta_a = (I0 - a + 1/2)^-a, kC = max_m (m - 2N + 1)
    t_N (m + 2)^2 (m - N + 1/2)^-N / (4 (m + 1)) (falling in m).  A recursion u_m = d (s_m + sum P_a u_{m-a}) closes when d (Lam1(P) + ph kC) < 1."""

    def __init__(self, d, N=500, I0=None, scale=None):
        ctx.prec = 200
        self.N = N
        self.I0 = 2 * N + 1 if I0 is None else I0
        self.L = d["L"]
        self.w = t2a(d["w"])
        w2 = (self.w / 2) ** 2
        t = [arb(1)]
        for l in range(self.L + 2):
            t.append(t[-1] * (((l + arb(1) / 2) ** 2 + w2) * ((l + 1) ** 2 + w2)).sqrt() / (l + 1))
        self.t = t
        self.K = {k: [t2a(x) for x in d[k]] for k in KSEQ}
        self.scale = {} if scale is None else scale           # mutation hook: factor on an envelope constant
        N, I0 = self.N, self.I0
        self.zeta = [arb(1) if a == 0 else (arb(I0 - a) + arb(1) / 2) ** (-a) for a in range(N)]
        m = I0
        self.kC = (m - 2 * N + 1) * t[N] * (m + 2) ** 2 / (4 * (m + 1)) * (arb(m - N) + arb(1) / 2) ** (-N)
        self.h = {}

    def Lam(self, f, lo=0):
        return sum((f[a] * self.zeta[a] for a in range(lo, self.N)), arb(0))

    def tabmax(self, u, hi, shift=0):
        """max over N <= i <= hi of u_i / (t_{i+shift} (i + shift + 1))"""
        best = arb(0)
        for i in range(self.N, hi + 1):
            best = max(best, (u[i] / (self.t[i + shift] * (i + shift + 1))).upper())
        return best

    def conv_bound(self, fh, f, gh, g, lo_f=0, lo_g=0):
        return gh * self.Lam(f, lo_f) + fh * self.Lam(g, lo_g) + fh * gh * self.kC

    def rec_bound(self, d, sh, Ph, P, uh_other, u):
        """closing constant of  u_m = d (s_m + sum_{a>=1} P_a u_{m-a}), s_m <= sh t_m (m+1); u table below N, envelope above (the u_0 term in Lam0)"""
        den = 1 - d * (self.Lam(P, 1) + Ph * self.kC)
        self.contr = getattr(self, "contr", []) + [(1 - den).upper()]
        if not den.lower() > 0:
            raise RuntimeError("recursion does not close")
        return d * (sh + Ph * self.Lam(u)) / den

    def put(self, name, u, hi_tab, hat):
        """the envelope constant: table max over [N, hi_tab] and the closed bound hat, times the mutation scale"""
        tab = self.tabmax(u, hi_tab)
        hat = hat.upper()
        v = (tab if tab >= hat else hat) * self.scale.get(name, 1)
        self.h[name] = (v.upper(), tab, hat)
        return self.h[name][0]


def tk_envelope(d, crude_path, table_path, N=500, scale=None, quiet=False):
    """The envelope constants of H, Sb, E, G, R, Sa, Gb, GbSa, kSL, (G*H), (Gb*H + G) and bS (index-shifted ones as sequences in their own index), in the order of the
    dependence; returns (TK, dict of constants).  Every constant is an upper endpoint of an arb ball."""
    if MUT == "tk_env_small":
        scale = {"kSL": arb("0.1")}
    if MUT == "tk_h_small":
        scale = {"H": arb("0.1")}
    T = TK(d, N=N, scale=scale)
    N, I0, L = T.N, T.I0, T.L
    K, t = T.K, T.t
    # H beyond the table: Crude's pointwise bound at l = 2910 is the sup for l >= 2910 (it falls like Q + C2/(l - 1) from j0 = 2 nu on)
    M = load_table(table_path, d["N0"])
    Cd = load_crude(crude_path)
    eps = t2a(d["eps"])
    Lmax = M.L0
    HY = arb(0)
    for r in range(1, d["N0"] + 1, 2):
        Yr = (M.X[r][Lmax] / M.t[Lmax]).upper()
        if r > 1:
            P = Cd[r]
            assert P["j0"] <= Lmax                                  # Crude's pointwise bound Q + C2/(l - 1) falls in l from j0 = 2 nu on: its value at Lmax is the sup beyond
            Yc = (P["Q"] + P["C2"] / (Lmax - 1)).upper()
            assert Yr <= Yc * (1 + arb("1e-12"))                    # the table level is Crude's value up to 1e-16 (a float in the cache)
            Yr = max(Yr, Yc)
        HY += eps ** r * Yr
    HY = HY.upper()
    T.HY = HY
    # step 1 of 10.20: X_r(l) <= Y_r t_l for every l >= N and r <= N0 (the table below Lmax, Crude's pointwise bound from Lmax on), and the first l from which it holds
    Ys = {}
    for r in range(1, d["N0"] + 1, 2):
        Yr = (M.X[r][Lmax] / M.t[Lmax]).upper()
        if r > 1:
            Yr = max(Yr, (Cd[r]["Q"] + Cd[r]["C2"] / (Lmax - 1)).upper())
        Ys[r] = Yr
    worst, lstar = arb(0), 0
    for r, Yr in Ys.items():
        for l in range(Lmax, 0, -1):
            v = (M.X[r][l] / (M.t[l] * Yr)).upper()
            if v > 1 + arb("1e-12"):
                lstar = max(lstar, l + 1)
                break
        vs = [(M.X[r][l] / (M.t[l] * Yr)).upper() for l in range(N, Lmax + 1)]
        mx = max(vs)
        if mx > worst:
            worst, T.envY_at = mx, (r, N + vs.index(mx))
    T.envY = worst
    T.lstar = lstar
    Hh = T.put("H", K["H"], L - 1, HY / (Lmax + 1))
    Sbh = T.put("Sb", K["Sb"], L - 1, 2.13 * HY)
    Eh = T.put("E", K["E"], I0 + 1, arb(1) / 4 * T.conv_bound(Hh, K["H"], Hh, K["H"]))
    d_g = arb(1) / (2 * (I0 + 1))
    Gh = T.put("G", K["G"], I0 + 1, T.rec_bound(d_g, Eh, Eh, K["E"], None, K["G"]))
    Rh = T.put("R", K["R"], I0 + 1, T.rec_bound(arb(1), arb(0), Gh, K["G"], None, K["R"]))
    Sah = T.put("Sa", K["Sa"], I0 + 1, T.conv_bound(Rh, K["R"], Sbh, K["Sb"]))
    Ebh = Hh / 2
    GEb = T.conv_bound(Gh, K["G"], Ebh, K["Eb"])                       # (G * Eb) in the source of Gb
    Gbh = T.put("Gb", K["Gb"], I0 + 1, T.rec_bound(d_g, Ebh + GEb, Eh, K["E"], None, K["Gb"]))
    GbSah = T.put("GbSa", K["GbSa"], I0 + 1, T.conv_bound(Gbh, K["Gb"], Sah, K["Sa"]))
    kSLh = T.put("kSL", K["kSL"], I0 + 1, T.conv_bound(Rh, K["R"], GbSah, K["GbSa"]))
    bSh = T.put("bS", K["bS"], I0 + 1, T.conv_bound(Gh, K["G"], Sah, K["Sa"]))
    # index-shifted: kH_j = (Gb H)_{j+1} + G_{j+1}, bH_j = (G H)_{j+1}: as sequences in i = j + 1
    kHs = [arb(0)] + K["kH"]
    GH1 = [arb(0)] + K["bH"]
    kHh = T.put("kHs", kHs, I0 + 1, T.conv_bound(Gbh, K["Gb"], Hh, K["H"]) + Gh)
    bHh = T.put("bHs", GH1, I0 + 1, T.conv_bound(Gh, K["G"], Hh, K["H"]))
    if not quiet:
        for k, v in T.h.items():
            print(f"  {k:5s} env {float(v[0].mid()):.4e}   table max {float(v[1].mid()):.4e}   closed {float(v[2].mid()):.4e}", flush=True)
        print(f"  kC = {float(T.kC.mid()):.3e} (log10 {float(T.kC.log().mid()) / math.log(10):.1f}); contractions d (Lam1 + Ph kC) of the recursions G, R, Gb: " + ", ".join(f"{float(x.mid()):.3g}" for x in T.contr), flush=True)
    return T


def tk_gate(T, quiet=False):
    """every envelope against the table on (I0, L): u_i <= uh t_i (i + 1); returns the worst ratio per sequence"""
    K, t = T.K, T.t
    seqs = {"H": K["H"], "Sb": K["Sb"], "E": K["E"], "G": K["G"], "R": K["R"], "Sa": K["Sa"], "Gb": K["Gb"], "GbSa": K["GbSa"], "kSL": K["kSL"], "bS": K["bS"],
            "kHs": [arb(0)] + K["kH"], "bHs": [arb(0)] + K["bH"]}
    ok = True
    if not quiet:
        print(f"  sup over l >= {T.N}, r <= 99 of X_r(l)/(Y_r t_l) = {float(T.envY.mid()):.4g} (r = {T.envY_at[0]}, l = {T.envY_at[1]}); X_r(l) <= Y_r t_l holds for every r from l = {T.lstar} on (Crude beyond Lmax)")
    worst = {}
    for nm, u in seqs.items():
        wr = max(float((u[i] / (t[i] * (i + 1) * T.h[nm][0])).upper().mid()) for i in range(T.I0 + 2, T.L))
        worst[nm] = wr
        ok &= wr <= 1
    if not quiet:
        print("  gate: worst table / envelope on (I0, L): " + ", ".join(f"{k} {v:.3g}" for k, v in worst.items()), flush=True)
    return ok, worst

def tk_degree(J):
    """F5: beta_j (j < J) is a polynomial in h = H_0 and S_0 with positive coefficients, of degree 2 j + 3 in h and 1 in S_0 (exact rational arithmetic, the other H_i, Sb_i small integers)"""
    import random
    from fractions import Fraction as Fr
    rnd = random.Random(1)

    def padd(a, b):
        r = dict(a)
        for k, v in b.items():
            r[k] = r.get(k, 0) + v
        return r

    def pmul(a, b):
        r = {}
        for (k1, m1), v1 in a.items():
            for (k2, m2), v2 in b.items():
                r[(k1 + k2, m1 + m2)] = r.get((k1 + k2, m1 + m2), 0) + v1 * v2
        return r

    sc = lambda a, c: {k: v * c for k, v in a.items()}
    n = J + 2
    H = [{(1, 0): Fr(1)}] + [{(0, 0): Fr(rnd.randint(1, 9))} for _ in range(n)]
    Sb = [{(0, 1): Fr(1)}] + [{(0, 0): Fr(rnd.randint(1, 9))} for _ in range(n)]
    E, G = [{}] * (n + 1), [{}] * (n + 1)
    for i in range(1, n + 1):
        acc = {}
        for a in range(i):
            acc = padd(acc, pmul(H[a], H[i - 1 - a]))
        E[i] = sc(acc, Fr(1, 4))
        acc = E[i]
        for a in range(1, i):
            acc = padd(acc, pmul(G[a], E[i - a]))
        G[i] = sc(acc, Fr(1, 2 * i))
    Sa = []
    for m in range(n + 1):
        acc = Sb[m]
        for i in range(1, m + 1):
            acc = padd(acc, pmul(G[i], Sa[m - i]))
        Sa.append(acc)
    ok = True
    top = (lambda j: 2 * j + 3) if MUT != "tk_deg" else (lambda j: 2 * j + 1)
    for j in range(J):
        p_ = {}
        for i in range(1, j + 1):
            p_ = padd(p_, pmul(G[i], Sa[j - i]))
        for i in range(1, j + 2):
            p_ = padd(p_, pmul(G[i], H[j + 1 - i]))
        ok &= max(k for k, m in p_) <= top(j) and max(m for k, m in p_) <= 1 and min(p_.values()) > 0
    return ok


def tk_b2old(table_path, nus, J=14):
    """B2/D' of 10.19 (the two-or-more part with W^n, unit-world r of lz_eval at lam = C W u-tilde, j' < J) on the diagonal l = ceil(1.81 nu) - 1; it grows like nu^2 (1/w_nu) and
    reaches 1 at the nu printed: the weakness that tk_B2w removes"""
    Z = LZP(table_path)
    M = Z.M
    M.L0 = J
    w = Z.w
    lam = Z.C * Z.W * Z.ut
    prev = None
    print("| nu | l | B2/D' (W^n, 10.19) | local exponent |")
    print("|---|---|---|---|")
    for nu in nus:
        unit = [arb(1)] + [arb(0)] * (J + 3)
        bt = lz_eval(M, unit, nu, Z.par.eps, lam, 99)
        l = int(math.ceil(1.81 * nu)) - 1
        nuA = arb(nu)
        g = 2 / (nuA * w + 1)
        D = Z.D0 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA)
        wnu = (arb(99) / nu) ** 2
        pref = (arb(l) + 1) * (g * l).exp() / (Z.ut * D * Z.C * wnu * nuA ** 2)
        tot, ff = arb(0), arb(1)
        for jp in range(J):
            tot += ff * bt[jp].r
            ff = ff * (l - jp) / (Z.k0 * g.exp() * nuA * nuA)
        v = float((pref * tot).mid())
        e = "" if prev is None else f"{math.log(v / prev[1]) / math.log(nu / prev[0]):.3f}"
        print(f"| {nu} | {l} | {v:.4g} | {e} |", flush=True)
        prev = (nu, v)
    cross = prev[0] / prev[1] ** 0.5
    print(f"  B2/D' = 1 at nu = {cross:.3g} (from the last row, exponent 2)")
    return True


def tk_facts(N=500, quiet=False):
    """the elementary facts of 10.20.1, in arb: (F1) r_m = |a^1_m| increases for m >= 1 (the polynomial P(1 + s) has positive coefficients), (F2) r_m <= m + 1 for m >= 8,
    (F3) kC(m) falls for m >= 2N + 1 (the quadratic (N - 3) u^2 + (3N - 2.5) u - N (N - 1/2)(N + 3/2) is positive from u = N + 3/2), (F4) r_m >= m + 1/2."""
    ctx.prec = 200
    w = (2 * arb.pi() / arb("1.64389375") / 2) ** 2                 # (omega / 2)^2
    s_ = arb_poly([0, 1])
    m = 1 + s_
    P = (m + arb(1) / 2) * (m + 1) * ((m + 1) * (m + 1) + w) - w * ((m + arb(1) / 2) * (m + arb(1) / 2) + w)
    f1 = all(c.lower() > 0 for c in P.coeffs()) and MUT != "tk_fact"
    m = 8 + s_
    Q = (m + 1) * (m + 1) * (m + arb(3) / 4) - w * (2 * m * m + 3 * m + arb(5) / 4) - w * w
    f2 = all(c.lower() > 0 for c in Q.coeffs())
    u0 = N + arb(3) / 2
    q = (N - 3) * u0 * u0 + (3 * N - arb(5) / 2) * u0 - N * (N - arb(1) / 2) * (N + arb(3) / 2)
    f3 = bool(q.lower() > 0) and N >= 4
    f4 = all((((l + arb(1) / 2) ** 2 + w) * ((l + 1) ** 2 + w) / (l + 1) ** 2 - (l + arb(1) / 2) ** 2).lower() > 0 for l in range(0, 30))
    f5 = tk_degree(9)
    if not quiet:
        print(f"  facts: F1 r increasing for m >= 1 {f1}; F2 r_m <= m + 1 for m >= 8 {f2}; F3 kC falling {f3}; F4 r_m >= m + 1/2 {f4}; F5 degrees {f5}")
    return f1 and f2 and f3 and f4 and f5


def tk_gate_b1(T, Z, nu, L, quiet=False):
    """the refined one-tail bound (exact (l)_{j'}, c and the slot at the tail's index l - j', kernels from the tables) against the direct B1/D' of lz_eval, per l < L
    (the table's shape is the exact beta of --lz_level): bound / direct must be >= 1; returns (ok, min, max)."""
    M, par = Z.M, Z.par
    M.L0 = L
    rows = bounds(M, par, nu, L)
    K, w, k0 = T.K, Z.w, Z.k0
    nuA = arb(nu)
    lo, hi = None, None
    for l in range(L):
        D = par.w * par.w * par.u[l] / (4 * (l + 1)) - par.u[l + 1]
        Dp = par.u[l] * (Z.D0 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA)) / (l + 1)
        dirb = rows[l][2] * D / Dp
        tot = arb(0)
        ff = arb(1)
        for jp in range(l + 1):
            lp = l - jp
            cb = (2 * lp + 2 + nuA * w) / (4 * (lp + 1))
            sb = 2 * lp + 1 + nuA * w
            slot = sb * K["R"][jp] if (jp >= 1 and MUT != "tk_b1_nos") else arb(0)
            tot += ff * (cb * (K["kSL"][jp] + slot) + K["kH"][jp])
            ff = ff * (l - jp) / (Z.k0 * nuA * nuA)
        bnd = Z.S(nu) * (arb(l) + 1) / (nuA * nuA * (Z.D0 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA))) * tot
        r = float((bnd / dirb).mid()) * (0.5 if MUT == "tk_b1_half" else 1)
        lo = r if lo is None else min(lo, r)
        hi = r if hi is None else max(hi, r)
    if not quiet:
        print(f"  refined bound / direct B1/D' at nu = {nu}, l < {L}: min {lo:.4g} max {hi:.4g}")
    return lo >= 1 - 1e-30, lo, hi


def tk_gate_taylor(T, Z, nus, L=40, quiet=False):
    """the Taylor bounds against the unit-world two-or-more kernel r(j') of lz_eval, j' < L: tk_taylor / r >= 1; the n^3-weighted bound against r_w = 8 A + 27 B, where
    A = lam^2 F_2, B = lam^3 F_3 come from r(lam), r(2 lam) (the n >= 4 terms are below 1e-26 of these)"""
    M = Z.M
    M.L0 = L
    ok = True
    lam = Z.C * Z.W * Z.ut
    for nu in nus:
        unit = [arb(1)] + [arb(0)] * (L + 3)
        b1 = lz_eval(M, unit, nu, Z.par.eps, lam, 99)
        b2 = lz_eval(M, unit, nu, Z.par.eps, 2 * lam, 99)
        tb = tk_taylor(T, Z, nu, L)
        tw = tk_taylor_w(T, Z, nu, L)
        m1 = min(float((tb[j] / b1[j].r).mid()) for j in range(L))
        mw = 1e300
        for j in range(L):
            B = (b2[j].r - 4 * b1[j].r) / 4
            A = b1[j].r - B
            mw = min(mw, float((tw[j] / (8 * A + 27 * B)).mid()))
        ok &= m1 >= 1 and mw >= 1
        if not quiet:
            print(f"  Taylor / r at nu = {nu}, j' < {L}: min {m1:.4g}; weighted / r_w: min {mw:.4g}")
    return ok


class LZP:
    """constants of the template (10.19): mu = 9/10, q = 35/1000, rho = 13/10, c = 181/100, N0 = 99; kappa0, C, W, u-tilde from the exact table"""

    def __init__(self, table_path, N0=99, mu_s="9/10", q_s="35/1000", rho_s="13/10", cl="181/100"):
        M = load_table(table_path, N0)
        self.par = Par(M, mu_s=mu_s, q_s=q_s, rho_s=rho_s, N0=N0)
        P = self.par
        self.w, self.k0, self.mu, self.q, self.rho, self.C, self.W, self.ut = M.w, P.k0, P.mu, P.q, P.rho, P.C, P.W, P.ut
        self.c = parse_q(cl)
        self.D0 = (1 - self.mu) * self.w * self.w / 4
        self.S = P.S
        self.M = M


def tk_B1(T, Z, nu, Jt=1200, quiet=True):
    """The bound on B1/D' for every pair (nu', l) with nu' >= nu odd and 1.81 (nu' - 2) <= l < 1.81 nu', l >= 2598, as an upper endpoint, evaluated at nu (every factor is
    nonincreasing in nu).  j' <= Jt from the table, j' > Jt by the envelope and the term ratio (l - j') (j' + 1) / (kappa0 nu^2) <= 0.2494."""
    c, w, k0 = Z.c, Z.w, Z.k0
    nuA = arb(nu)
    x = c / (k0 * nuA)
    Dlo = Z.D0 + (c - (c * 2 - arb(1) / 2) / nuA) ** 2        # (l + 1/2)/nu >= c - (2c - 1/2)/nu
    pref = Z.S(nu) * (c * nuA + 1) / (nuA * nuA * Dlo)
    sbar = (2 * c + w) * nuA + 1
    K, h = T.K, T.h
    s1 = arb(0)
    for jp in range(Jt + 1):
        cb = arb(1) / 2 + nuA * w / (4 * (c * nuA - 2 * c - jp + 1)) if MUT != "tk_b1_cold" else arb(1) / 2 + nuA * w / (4 * (jp + 1))
        Rm = K["R"][jp] if jp >= 1 else arb(0)
        s1 += x ** jp * (cb * (K["kSL"][jp] + sbar * Rm) + K["kH"][jp])
    c0 = arb(1) / 2 + nuA * w / 4
    Kh = c0 * (h["kSL"][0] + sbar * h["R"][0]) + h["kHs"][0]
    ratio = ((c * nuA + 1) / 2) ** 2 / (k0 * nuA * nuA)
    assert ratio.upper() < arb("0.2495")                       # times (j' + 3)/(j' + 1) <= 1.0017 for j' > 1200: below 0.26
    rr = arb("0.26")
    t8 = T.t[8]
    V8 = x ** 8 * t8 * 9 * 10
    s2 = Kh * V8 * rr ** (Jt - 7) / (1 - rr)
    tot = (pref * (s1 + s2)).upper()
    if not quiet:
        print(f"  nu = {nu}: pref {float(pref.mid()):.4g}  sum(j' <= {Jt}) {float(s1.mid()):.4g}  sum(j' > {Jt}) {float(s2.mid()):.3g}  B1/D' <= {float(tot.mid()):.4g}")
    return tot, pref.upper(), s1.upper(), s2.upper()


def tk_B0(T, Z, nu):
    """B0/D' <= ... for every pair (nu', l) as in tk_B1: the exact beta^a(l) <= Th t_l (l + 1)(l + 2) from the envelopes of bS and (G H); t_l l! (l + 1)^2 (l + 2) / (kappa0 nu^2)^l falls in l
    (ratio <= (l + 2)(l + 3)/(kappa0 nu^2) < 1), so the bound is its value at l = 2598 and the smallest admissible nu (1435)."""
    c, w, k0 = Z.c, Z.w, Z.k0
    h = T.h
    c1 = arb(1) / 2 + w / (4 * c) + w / 2000                    # c_l <= 1/2 + nu w / (4 (l + 1)), nu < l / c + 2, l >= 2598
    Th = c1 * h["bS"][0] + h["bHs"][0]
    l0, nu0 = 2598, 1435
    nuA = arb(nu0)
    assert ((c * nuA + 2) * (c * nuA + 3) / (k0 * nuA * nuA)).upper() < 1
    Zl = T.t[l0] * arb(math.factorial(l0)) * (l0 + 1) ** 2 * (l0 + 2) / (k0 * nuA * nuA) ** l0
    Dlo = Z.D0 + (c - (c * 2 - arb(1) / 2) / nuA) ** 2
    return (Th * Zl * Z.rho ** (-nu0) / (Z.C * 99 ** 2 * Z.ut * Dlo)).upper()


def tk_taylor(T, Z, nu, J):
    """the Taylor bound on the unit-world two-or-more kernel r(j'), j' < J: r <= e^{D x} [D^2 x^2 a(j')/2 + D x lam (1 + nu w) c_j' R_j'], D = 2 j' + 3 (the number of factors H_0), x = lam/H_0,
    lam = C W ut, a(j') = c_j' bS + bH the exact beta (the polynomial is nonnegative in H_0 and S_0, and linear in S_0)"""
    K, w = T.K, Z.w
    lam = Z.C * Z.W * Z.ut
    x = lam / K["H"][0].lower()
    out = []
    for jp in range(J):
        cj = (2 * jp + 2 + nu * w) / (4 * (jp + 1))
        a = cj * K["bS"][jp] + K["bH"][jp]
        D = 2 * jp + 3 if MUT != "tk_taylor_d" else jp + 1
        S0 = lam * (1 + nu * w) * cj * (K["R"][jp] if jp >= 1 else arb(0))
        out.append(((D * x).exp() * (arb(D) ** 2 * x * x * a / 2 + D * x * S0)).upper())
    return out


def tk_B2(T, Z, nu, numax, Jt=1200, quiet=True):
    """B2/D' <= A nu'^2 for every pair (nu', l) with nu <= nu' <= numax, l as in tk_B1: the sum over j' of (l)_{j'} (kappa0 e^g nu^2)^-j' times the Taylor bound, the factors that grow in nu
    (c_j', 1 + nu w, the prefactor) evaluated as polynomials in nu, so that the bound over nu^2 is nonincreasing; returns A (the value at nu over nu^2, with e^{D x} at numax)."""
    c, w, k0 = Z.c, Z.w, Z.k0
    K, h = T.K, T.h
    nuA = arb(nu)
    lam = Z.C * Z.W * Z.ut
    H0 = K["H"][0].lower()
    x0 = lam / H0
    x2 = c / (k0 * nuA)
    Dlo = Z.D0 + (c - (c * 2 - arb(1) / 2) / nuA) ** 2
    pref = (c * nuA + 1) * (2 * c / w).exp() / (Z.ut * Dlo * Z.C * 99 ** 2)
    eD = ((2 * c * arb(numax) + 3) * x0).exp()
    s1 = arb(0)
    for jp in range(Jt + 1):
        cj = arb(1) / 2 + nuA * w / (4 * (jp + 1))
        a = cj * K["bS"][jp] + K["bH"][jp]
        D = 2 * jp + 3
        S0 = lam * (1 + nuA * w) * cj * (K["R"][jp] if jp >= 1 else arb(0))
        s1 += x2 ** jp * (arb(D) ** 2 * x0 * x0 * a / 2 + D * x0 * S0)
    c0 = arb(1) / 2 + nuA * w / 4
    Tha = c0 * h["bS"][0] + h["bHs"][0]
    Kh = 2 * x0 * x0 * Tha * 1 + 2 * x0 * lam * (1 + nuA * w) * c0 * h["R"][0]     # r <= t (j'+1)(j'+2)^3 [2 x0^2 Tha + 2 x0 lam (1 + nu w) c0 R^] (D <= 2 (j' + 2))
    rr = arb("0.26")
    V8 = x2 ** 8 * T.t[8] * 9 * 10 * 10 ** 3
    s2 = Kh * V8 * rr ** (Jt - 7) / (1 - rr)
    val = (eD * pref * (s1 + s2)).upper()
    if not quiet:
        print(f"  nu = {nu}: B2/D' <= {float(val.mid()):.4g} = {float((val / nuA ** 2).mid()):.4g} nu^2")
    return val / nuA ** 2


def tk_gfac(D, x0):
    """G(D) = e^{D x0} (4 + D x0) (1 + 3 D x0 + (D x0)^2): the n^3-weighted Taylor factor (10.20.4)"""
    u = D * x0
    return u.exp() * (4 + u) * (1 + 3 * u + u * u)


def tk_taylor_w(T, Z, nu, J):
    """the n^3-weighted bound on r_w(j') = sum_{n>=2} n^3 lam^n F_n(j'), j' < J, from the monomials (k, m): sum_{n>=2} n^3 C(k, n) x^n <= k^2 x^2 e^{kx} (4 + kx), and for the S_0 slot
    8 y k x e^{kx} (1 + 3 k x + k^2 x^2), k <= D = 2 j' + 3 (the same polynomial in H_0 and S_0 as tk_taylor)"""
    K, w = T.K, Z.w
    lam = Z.C * Z.W * Z.ut
    x = lam / K["H"][0].lower()
    out = []
    for jp in range(J):
        cj = (2 * jp + 2 + nu * w) / (4 * (jp + 1))
        a = cj * K["bS"][jp] + K["bH"][jp]
        D = 2 * jp + 3
        u = D * x
        S0 = lam * (1 + nu * w) * cj * (K["R"][jp] if jp >= 1 else arb(0))
        f = 1 if MUT != "tk_wt_low" else arb("0.01")
        out.append((f * u.exp() * (arb(D) ** 2 * x * x * (4 + u) * a + 8 * u * (1 + 3 * u + u * u) * S0)).upper())
    return out


def tk_B2w(T, Z, nu, Jt=1200, quiet=True, scale=1):
    """B2'/D' for every pair (nu', l), nu' >= nu, l as in tk_B1, with the tail orders' weights bounded by n^3 W^(n-1) w_M (M = nu - s, the largest of n orders is >= M/n) and
    rho^-s (nu/(nu - s))^2 <= 4: the n-th term of the two-or-more part gets 4 n^3 w_nu/W instead of 1, and 1/w_nu is gone from B2.  Returns the bound (nonincreasing in nu:
    (prefactor nu) times (sum / nu), both nonincreasing)."""
    c, w, k0 = Z.c, Z.w, Z.k0
    K, h = T.K, T.h
    nuA = arb(nu)
    lam = Z.C * Z.W * Z.ut
    x0 = lam / K["H"][0].lower()
    x2 = c / (k0 * nuA)
    Dlo = Z.D0 + (c - (c * 2 - arb(1) / 2) / nuA) ** 2
    pref = 4 * (c * nuA + 1) * (2 * c / w).exp() / (Z.ut * Dlo * Z.C * Z.W * nuA * nuA)
    s1 = arb(0)
    for jp in range(Jt + 1):
        cj = arb(1) / 2 + nuA * w / (4 * (jp + 1))
        a = cj * K["bS"][jp] + K["bH"][jp]
        D = 2 * jp + 3
        u = D * x0
        S0 = lam * (1 + nuA * w) * cj * (K["R"][jp] if jp >= 1 else arb(0))
        s1 += x2 ** jp * u.exp() * (arb(D) ** 2 * x0 * x0 * (4 + u) * a + 8 * u * (1 + 3 * u + u * u) * S0)
    c0 = arb(1) / 2 + nuA * w / 4
    Tha = c0 * h["bS"][0] + h["bHs"][0]
    Kw = 4 * (x0 * x0 * Tha + x0 * lam * (1 + nuA * w) * c0 * h["R"][0])
    rr = arb("0.26")
    V8 = x2 ** 8 * T.t[8] * 9 * 10 * 10 ** 3
    g1 = tk_gfac(2 * Jt + 5, x0)
    s2 = Kw * g1 * V8 * rr ** (Jt - 7) / (1 - rr)
    val = (scale * pref * (s1 + s2)).upper()
    if not quiet:
        print(f"  nu = {nu}: B2'/D' <= {float(val.mid()):.4g}  (prefactor {float(pref.mid()):.3g}, sum {float(s1.mid()):.3g}, tail {float(s2.mid()):.3g})")
    return val


def tk_scan(T, Z, nu, quiet=False):
    """the planted over-scale: every envelope constant times 10^e; the exponent at which the j' > Jt part of B1/D' reaches the room 1 - (the rest)"""
    tot, pref, s1, s2 = tk_B1(T, Z, nu)
    room = 1 - (pref * s1).upper() - tk_B0(T, Z, nu) - tk_B2w(T, Z, nu)
    e = float((room / (pref * s2)).log().mid()) / math.log(10) if s2 > 0 else float("inf")
    return e


def tk_B1_exact(T, Z, nu, l, J=60):
    """B1/D' at (nu, l) from the refined kernel sum, j' <= min(l, J) (the terms fall by (l - j')(j' + 1)/(kappa0 nu^2) <= 1/4 from j' = 8 on, and by 1/nu at the start)"""
    K, w = T.K, Z.w
    nuA = arb(nu)
    tot, ff = arb(0), arb(1)
    for jp in range(min(l, J) + 1):
        lp = l - jp
        cb = (2 * lp + 2 + nuA * w) / (4 * (lp + 1))
        sb = 2 * lp + 1 + nuA * w
        tot += ff * (cb * (K["kSL"][jp] + (sb * K["R"][jp] if jp >= 1 else arb(0))) + K["kH"][jp])
        ff = ff * (l - jp) / (Z.k0 * nuA * nuA)
    return Z.S(nu) * (arb(l) + 1) / (nuA * nuA * (Z.D0 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA))) * tot


def tk_dual(table_path, N0, nu, l, J=24, dps=60):
    """the second evaluation of B1/D' at (nu, l): kernels by forward-mode differentiation (mpmath, dual numbers a + b eps) of the plain recursions H -> E -> G -> S-hat -> beta, one
    run with eps on H(0) (kSL = d beta_S, kH = d beta_H) and one with eps on S-hat's source at 0 (R = d beta_S); no resolvent, no convolution identities of tk_build.  Shares the exact
    table, eps, omega and the constants of the template."""
    import mpmath as mp
    mp.mp.dps = dps
    Z = LZP(table_path, N0=N0)
    M = Z.M
    fm = lambda v: mp.mpf(v.mid().str(dps + 5, radius=False))
    w, eps = fm(Z.w), fm(Z.par.eps)
    rs = list(range(1, N0 + 1, 2))
    n = J + 3
    H0 = [sum(fm(M.X[r][i]) * eps ** r for r in rs) for i in range(n)]
    Sb0 = [sum(mp.sqrt((2 * i + 1) ** 2 + (r * w) ** 2) * fm(M.X[r][i]) * eps ** r for r in rs) for i in range(n)]

    def run(tailH, tailS):
        H = [(H0[i], mp.mpf(1) if (i == 0 and tailH) else mp.mpf(0)) for i in range(n)]
        Sb = [(Sb0[i], mp.mpf(1) if (i == 0 and tailS) else mp.mpf(0)) for i in range(n)]
        mul = lambda x, y: (x[0] * y[0], x[0] * y[1] + x[1] * y[0])
        add = lambda x, y: (x[0] + y[0], x[1] + y[1])
        sc = lambda x, c: (x[0] * c, x[1] * c)
        z = (mp.mpf(0), mp.mpf(0))
        E = [z] * n
        G = [z] * n
        for i in range(1, n):
            acc = z
            for a in range(i):
                acc = add(acc, mul(H[a], H[i - 1 - a]))
            E[i] = sc(acc, mp.mpf(1) / 4)
            acc = E[i]
            for a in range(1, i):
                acc = add(acc, mul(G[a], E[i - a]))
            G[i] = sc(acc, mp.mpf(1) / (2 * i))
        Sa = []
        for m in range(n):
            acc = Sb[m]
            for i in range(1, m + 1):
                acc = add(acc, mul(G[i], Sa[m - i]))
            Sa.append(acc)
        bS, bH = [], []
        for j in range(J):
            acc = z
            for i in range(1, j + 1):
                acc = add(acc, mul(G[i], Sa[j - i]))
            bS.append(acc[1])
            acc = z
            for i in range(1, j + 2):
                acc = add(acc, mul(G[i], H[j + 1 - i]))
            bH.append(acc[1])
        return bS, bH
    kSL, kH = run(True, False)
    Rr, _ = run(False, True)
    k0 = fm(Z.k0)
    nuM = mp.mpf(nu)
    tot, ff = mp.mpf(0), mp.mpf(1)
    for jp in range(min(l, J - 1) + 1):
        lp = l - jp
        cb = (2 * lp + 2 + nuM * w) / (4 * (lp + 1))
        sb = 2 * lp + 1 + nuM * w
        tot += ff * (cb * (kSL[jp] + (sb * Rr[jp] if jp >= 1 else 0)) + kH[jp])
        ff = ff * (l - jp) / (k0 * nuM * nuM)
    D0 = fm(Z.D0)
    Sw = fm(Z.S(nu))
    return Sw * (l + 1) / (nuM * nuM * (D0 + (mp.mpf(l) + mp.mpf(1) / 2) ** 2 / (nuM * nuM))) * tot


def tk_second(kpath, crude_path, table_path, nus, direct=False):
    """step 5: B1/D' at nu = 1501, 3001, 10001 (or the given), l = ceil(1.81 nu) - 1, -2, -3, by the tables (arb), by dual numbers (mpmath), and, where the table reaches l and DIRECT is
    set, by the direct lz_eval of --lz_level; gate: the two evaluations agree to 1e-30, direct <= first <= 3 direct, and first <= the relaxed bound of tk_B1 at nu"""
    d = pickle.load(open(kpath, "rb"))
    T = tk_envelope(d, crude_path, table_path, quiet=True)
    Z = LZP(table_path, N0=d["N0"])
    ok = True
    print("| nu | l | tables (arb) | dual numbers (mpmath) | rel diff | direct lz_eval | relaxed bound |")
    print("|---|---|---|---|---|---|---|")
    for nu in nus:
        L = int(math.ceil(1.81 * nu))
        rel = tk_B1(T, Z, nu)[0]
        dirrows = None
        if direct and L <= d["L"]:
            Z.M.L0 = L
            dirrows = bounds(Z.M, Z.par, nu, L)
        for l in (L - 1, L - 2, L - 3):
            a = tk_B1_exact(T, Z, nu, l)
            b = tk_dual(table_path, d["N0"], nu, l)
            af = float(a.mid())
            diff = abs(float((a - arb(str(b))).mid())) / af if af else 0
            if MUT == "tk_second":
                diff = abs(float((a - arb(str(b)) * arb("1.0001")).mid())) / af
            good = diff < 1e-30 and a.upper() <= rel
            dcol = ""
            if dirrows is not None:
                nuA = arb(nu)
                D = Z.par.w * Z.par.w * Z.par.u[l] / (4 * (l + 1)) - Z.par.u[l + 1]
                Dp = Z.par.u[l] * (Z.D0 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA)) / (l + 1)
                dv = dirrows[l][2] * D / Dp
                dcol = f"{float(dv.mid()):.5g}"
                good &= bool(dv.upper() <= a.lower()) and bool(a.upper() <= 3 * dv.lower())
            ok &= good
            print(f"| {nu} | {l} | {af:.10g} | {float(b):.10g} | {diff:.1e} | {dcol} | {float(rel.mid()):.4g}{'' if good else ' FAILS'} |", flush=True)
    return ok


def tk_oos(kpath, crude_path, table_path):
    """the envelope of a table with fewer orders and a longer range (10.20 gate): constants from the table below I0 + 2 and the closed bounds, the gate on (I0 + 1, L)"""
    d = pickle.load(open(kpath, "rb"))
    T = tk_envelope(d, crude_path, table_path)
    ok, worst = tk_gate(T)
    print(f"  out-of-sample: N0 = {d['N0']}, indices up to {d['L']}, envelope from N = {T.N}, I0 = {T.I0}: {'PASS' if ok else 'FAIL'}")
    return ok


def tk_gate_kernels(T, Z, nu=553, J=60):
    """the kernels of tk_build against the plain lz_eval (T3) at the unit tail: the a part c_j bS + bH, and the b part c_j (kSL + (1 + nu w) R) + kH with c at the kernel index; relative
    difference <= 1e-40.  --mutate=tk_kern scales kSL by 1 + 1e-6."""
    M = Z.M
    M.L0 = J
    unit = [arb(1)] + [arb(0)] * (J + 3)
    ba = lz_eval(M, unit, nu, Z.par.eps, arb(0), 99)
    bb = lz_eval(M, unit, nu, Z.par.eps, arb(1), 99)
    K, w = T.K, Z.w
    wa = wb = 0.0
    for j in range(J):
        c = (2 * j + 2 + nu * w) / (4 * (j + 1))
        a = c * K["bS"][j] + K["bH"][j]
        ksl = K["kSL"][j] * (1 + arb("1e-6") if MUT == "tk_kern" else 1)
        b = c * (ksl + ((1 + nu * w) * K["R"][j] if j >= 1 else arb(0))) + K["kH"][j]
        wa = max(wa, abs(float(((a / ba[j].a) - 1).mid())))
        wb = max(wb, abs(float(((b / bb[j].b) - 1).mid())))
    print(f"  kernels against lz_eval at nu = {nu}, j < {J}: a part {wa:.2e}, b part {wb:.2e}")
    return max(wa, wb) < 1e-40


def tk_all(kpath, crude_path, table_path):
    """10.20: facts, kernels, envelope and its gate, the three gates of the bounds, B0 + B1 + B2' at nu = 1437 (valid for every odd nu >= 1437), the scan"""
    t0 = time.time()
    d = pickle.load(open(kpath, "rb"))
    ok = tk_facts()
    T = tk_envelope(d, crude_path, table_path)
    g, worst = tk_gate(T)
    ok &= g
    Z = LZP(table_path)
    b1 = [tk_B1(T, Z, nu)[0] for nu in (1437, 1501, 3001, 10001, 100001)]
    b2 = [tk_B2w(T, Z, nu) for nu in (1437, 1501, 3001, 10001, 100001, 10 ** 13 + 1)]
    b0 = tk_B0(T, Z, 1437)
    b0e = float(b0.log().mid()) / math.log(10)
    mono = all(b1[i + 1] <= b1[i] for i in range(len(b1) - 1)) and all(b2[i + 1] <= b2[i] * (1 + arb(2) ** -50) for i in range(len(b2) - 1))
    print(f"  B1/D' at nu = 1437, 1501, 3001, 10001, 100001: " + ", ".join(f"{float(x.mid()):.4g}" for x in b1))
    print(f"  B2'/D' at nu = 1437, 1501, 3001, 10001, 100001, 1e13: " + ", ".join(f"{float(x.mid()):.4g}" for x in b2) + f"; B0/D' <= 10^{b0e:.0f}; nonincreasing: {mono}")
    tot = (b1[0] + b2[0] + b0).upper()
    print(f"  (B0 + B1 + B2)/D' <= {float(tot.mid()):.4g} for every odd nu >= 1437 and 2598 <= l < 1.81 nu  ->  {'closes' if tot < 1 else 'FAILS'}")
    ok &= bool(tot < 1) and mono
    print(f"  planted over-scale: the j' > 1200 part of B1 stays below the room up to envelope constants 10^{tk_scan(T, Z, 1437):.0f} times the computed ones")
    for nu, L in ((553, 300), (1437, 120)):
        okb, lo, hi = tk_gate_b1(T, Z, nu, L)
        ok &= okb
    ok &= tk_gate_taylor(T, Z, (553, 1437))
    ok &= tk_gate_kernels(T, Z)
    print(f"  [{time.time() - t0:.0f} s] {'PASS' if ok else 'FAIL'}")
    return ok


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if args[:1] == ["--tk_b2old"]:
        return tk_b2old(args[1], [int(a) for a in args[2].split(",")])
    if args[:1] == ["--tk_second"]:
        return tk_second(args[1], args[2], args[3], [int(a) for a in args[4].split(",")], direct=len(args) > 5 and args[5] == "direct")
    if args[:1] == ["--tk_oos"]:
        return tk_oos(args[1], args[2], args[3])
    if args[:1] == ["--tk_all"]:
        return tk_all(args[1], args[2], args[3])
    if args[:1] == ["--tk_facts"]:
        return tk_facts()
    if args[:1] == ["--tk_build"]:
        return tk_build(args[1], int(args[2]), int(args[3]), args[4], *args[5:6])
    if args[:1] == ["--second_eval"]:
        return second_eval(args[1], [int(a) for a in args[2].split(",")], float(args[3]), args[4], args[5], args[6], int(args[7]))
    if args[:1] == ["--level_closed"]:
        return level_closed(args[1], args[2], args[3], int(args[4]))
    if args[:1] == ["--fm_check"]:
        return fm_check(int(args[1]), int(args[2]), args[3])
    if args[:1] == ["--family"]:
        return family(args[1], int(args[2]), args[3], args[4], args[5], float(args[6]), int(args[7]), float(args[8]), int(args[9]), int(args[10]) if len(args) > 10 else None)
    if args[:1] == ["--lz_level"]:
        nus = [int(a) for a in args[2].split(",")]
        cl = float(args[3])
        print("| nu | L0 | max B0/D' | max B1/D' | max B2/D' | max (B0 + B1 + B2)/D' |")
        print("|---|---|---|---|---|---|")
        return lz_level(args[1], nus, [int(math.ceil(cl * n)) for n in nus], args[4], args[5], args[6], int(args[7]))[0]
    if args[:1] == ["--level_run"]:
        return level_run(int(args[1]), int(args[2]), args[3], int(args[4]), args[5], args[6], args[7], tab_out=args[8] if len(args) > 8 and args[8] != "-" else None,
                         tab_in=args[9] if len(args) > 9 else None)
    if args[:1] == ["--exact_fast"]:
        return exact_fast(int(args[1]), int(args[2]), args[3], args[4])
    if args[:1] == ["--crude_cache"]:
        return crude_cache(int(args[1]), args[2])
    if args[:1] == ["--planted_pair"]:
        return planted_pair(args[1], int(args[2]), int(args[3]), int(args[4]))
    if args[:1] == ["--planted"]:
        return planted(args[1], [int(a) for a in args[2].split(",")], args[3], lcheck=int(args[4]) if len(args) > 4 else None)
    if args[:1] == ["--exact_table"]:
        return exact_table(int(args[1]), int(args[2]), args[3])
    if args[:1] == ["--exact_cmp"]:
        return exact_cmp(args[1], args[2])
    if args[:1] == ["--crude_consts"]:
        return crude_consts()
    if args[:1] == ["--l0window"]:
        return l0window([int(a) for a in args[2].split(",")], [float(a) for a in args[3].split(",")], int(args[1]))
    if args[:1] == ["--crude"]:
        return crude_table(int(args[1]), args[2] if args[2] != "-" else None, args[3])
    if args[:1] == ["--crude_check"]:
        return crude_check(int(args[1]), int(args[2]), int(args[3]))
    if args[:1] == ["--exact"]:
        return exact_tables(int(args[1]), int(args[2]), int(args[3]), args[4], step=int(args[5]) if len(args) > 5 else 10,
                            nrich=int(args[6]) if len(args) > 6 else 20)
    if args[:1] == ["--uniform_direct"]:
        return uniform_direct(float(args[1]), int(args[2]), int(args[3]))
    if args[:1] == ["--levelscan"]:
        return levelscan(args[1], [float(a) for a in args[2].split(",")], [float(a) for a in args[3].split(",")], [int(a) for a in args[4].split(",")])
    if args[:1] == ["--uniform_at"]:
        return uniform_at(args[1], [int(a) for a in args[2].split(",")], args[3] if len(args) > 3 else None)
    if args[:1] == ["--lemmaz_cross"]:
        return lemmaz_cross(int(args[1]), args[2], int(args[3]), args[4] if len(args) > 4 else "1/50")
    if args[:1] == ["--template_big"]:
        return template_big(int(args[1]), args[2], int(args[3]), int(args[4]), args[5] if len(args) > 5 else "1/50")
    if args[:1] == ["--lemmaz_big"]:
        return lemmaz_big(int(args[1]), args[2], [int(a) for a in args[3].split(",")], Qs=args[4] if len(args) > 4 else "1/50")
    if args[:1] == ["--uniform"]:
        return uniform_report([a for a in args[3].split(",")], int(args[1]), int(args[2]))
    if args[:1] == ["--exact_hi"]:
        return exact_hi(int(args[1]), int(args[2]), int(args[3]), args[4], step=int(args[5]) if len(args) > 5 else 10,
                        nrich=int(args[6]) if len(args) > 6 else 20)
    if args[:1] == ["--exact_check"]:
        return exact_check(args[1], int(args[2]), int(args[3]), int(args[4]))
    if args[:1] == ["--rho"]:
        return rho_size(int(args[1]), [int(a) for a in args[2:]])
    if args[:1] == ["--lemmaz"]:
        return lemmaz(int(args[1]), args[2], args[3], float(args[4]), args[5], args[6], int(args[7]), [int(a) for a in args[8:]])
    if args[:1] == ["--linshare"]:
        return linshare(int(args[1]), int(args[2]), args[3], int(args[4]), float(args[5]))
    if args[:1] == ["--tailconst"]:
        return tailconst(int(args[1]), args[2])
    if args[:1] == ["--l0drift"]:
        return l0drift(int(args[1]), [int(a) for a in args[2:]])
    if args[:1] == ["--peak"]:
        return peak(args[1])
    if args[:1] == ["--referee"]:
        if MUT == "drop_k2":
            RS.MUT = "maj_dropk2"
        return referee(args[1])
    if args[:1] == ["--table_crude"]:
        return table_crude(int(args[1]), int(args[2]), int(args[3]))
    if args[:1] == ["--table"]:
        return table(int(args[1]))
    if args[:1] == ["--template"]:
        return template(int(args[1]), int(args[2]), args[3], int(args[4]), float(args[5]))
    if args[:1] == ["--h1scan"]:
        return h1scan(args[1], int(args[2]), [int(a) for a in args[3:]])
    print(__doc__)
    return True


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
