#!/usr/bin/env python3
"""P6 route 3: the plain majorant for every order nu, a super-solution and the late level (notes/P6_route3.md section 10.15, #361).

WHAT IT CHECKS (and what it does not).  Everything is about the plain majorant X_nu(l) of 10.14.3 (Lemma M), which is conditional on H1 (the late level).
It does NOT prove the majorant's per-step ratio for every nu, and it does NOT prove H1 above nu = 17.  It certifies a finite range and shows where the
infinite range would have to be closed.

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
Exit 0 when the mode passes, 1 when a gate fails.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np                                                     # noqa: E402
from flint import acb, arb, ctx                                        # noqa: E402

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
    for nu in sorted({201, 301, 401, 501, 1001, 5101, 4 * nu1 + 1, 10 * nu1 + 1, 10 ** 5 + 1, 10 ** 8 + 1}):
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


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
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
