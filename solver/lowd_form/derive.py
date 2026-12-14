#!/usr/bin/env python3
"""Symbolic checks of the low-D forms (notes/LOW_D_FORM_S.md, section 3), against solver/dss.py's equations.

With n = D - 2 and eps = n - 1 = D - 3, solver/dss.py's equations are
  a_x = a [(p^2 + m^2) + eps (1 - a^2)] / (2x),   c_x = c eps (a^2 - 1) / x,
  p_tau + (x - c) p_x =  c_x p - c p / x + n c (p + m) / (2x),
  m_tau + (x + c) m_x = -c_x m + c m / x - n c (p + m) / (2x).
Checks (each exits non-zero when it fails; --mutate=NAME breaks check NAME on purpose and must make it fail):
  1 B_form   B = eps a^2: x B_x = B (p^2 + m^2 - B + eps), x c_x = c (B - eps); symbolically from the docstring's
             equations and numerically against DSS.rhs (the code) at random states. Mutation: the + eps dropped.
  2 W_form   W = 1 / a^2: x W_x = eps - (p^2 + m^2 + eps) W, linear in W for given p, m. Mutation: eps W dropped.
  3 limit    the B form's right-hand sides are polynomials in eps (no 1/eps), so eps -> 0 at fixed B is regular, and
             at eps = 0 the system keeps the coupling c_x = c B / x. Mutation: B = a^2 (no eps), which leaves 1/eps.
  4 inner    at n = 1 with c = c0(tau) (x-independent), p = r (phi_r + phi_T), m = r (phi_r - phi_T) of any solution
             of the flat 2+1 radial wave equation phi_TT = phi_rr + phi_r / r in (T, r), with r = x e^-tau, t = -e^-tau
             and dT/dt = c0, satisfy the p and m equations. Mutation: the 3+1 wave equation (phi_rr + 2 phi_r / r).
  5 source   phi = ln(u + sqrt(u^2 - r^2)), u = T* - T, solves the 2+1 equation; it is the regular solution with
             centre value ln(2u) (the mean over directions, (1/pi) int g(T + r s) / sqrt(1 - s^2) ds, at 30 digits);
             phi_T has a simple pole at u = 0 for r = 0 and inverse square roots at u = +-r for r > 0.
             Mutation: the 3+1 equation again.
  6 cone     the p equation's exponent at the light cone, p ~ u^s e^{i k theta}, u = 1 - x:
             s = -1 + (n/2 - i omega k) / (1 - G1), G1 = B_h - eps; it equals form S's (N - 1 + g - i lam) / (1 - g)
             (notes/FACTORED_FORM_S.md 2) and at n = 1, B_h = 0 gives notes/LOW_D.md 6's -1/2 - i omega k.
             Its eps -> 0 limit at fixed B_h is finite. Mutation: n in place of n/2.

    python3 solver/lowd_form/derive.py [--mutate=NAME]
"""
import os
import sys

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from dss import DSS  # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
results = []


def report(name, ok, detail=""):
    results.append(ok)
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {detail}")


x, n, p, m, a, c, B, W = sp.symbols("x n p m a c B W", positive=True)
eps = n - 1
ax = a * ((p**2 + m**2) + eps * (1 - a**2)) / (2 * x)
cx = c * eps * (a**2 - 1) / x


def check_B():
    Bx = sp.diff(eps * a**2, a) * ax                       # B = eps a^2 along the solution
    want = (B * (p**2 + m**2 - B + (0 if MUT == "B_form" else eps)) / x).subs(B, eps * a**2)
    d1 = sp.simplify(Bx - want)
    d2 = sp.simplify(cx - (c * (B - eps) / x).subs(B, eps * a**2))
    # the code: DSS.rhs at random states, a from B
    rng = np.random.default_rng(5)
    S = DSS(n=1.011, N=16)
    om = np.array([3.0])
    worst = 0.0
    for _ in range(5):
        pv, mv = rng.standard_normal((2, 1, 16))
        Bv = 0.05 + rng.random((1, 16))
        cv = 0.1 + rng.random((1, 16))
        xv = 0.05 + 0.9 * rng.random()
        e = S.n - 1
        av = np.sqrt(Bv / e)
        r = S.rhs(xv, np.stack([pv, mv, av, cv]), om)
        Bx_code = 2 * e * av * r[2]
        Bx_form = Bv * (pv**2 + mv**2 - Bv + (0 if MUT == "B_form" else e)) / xv
        cx_form = cv * (Bv - e) / xv
        worst = max(worst, float(np.max(np.abs(Bx_code - Bx_form) / (np.abs(Bx_code) + 1))),
                    float(np.max(np.abs(r[3] - cx_form) / (np.abs(r[3]) + 1))))
    report("1 B_form", d1 == 0 and d2 == 0 and worst < 1e-12,
           f"symbolic differences {d1}, {d2}; DSS.rhs against the B form, largest relative difference {worst:.1e}")


def check_W():
    Wx = sp.diff(1 / a**2, a) * ax
    want = ((eps - (p**2 + m**2 + (0 if MUT == "W_form" else eps)) * W) / x).subs(W, 1 / a**2)
    d = sp.simplify(Wx - want)
    lin = sp.diff((eps - (p**2 + m**2 + eps) * W) / x, W, 2) == 0
    report("2 W_form", d == 0 and lin, f"symbolic difference {d}; second W-derivative zero: {lin}")


def check_limit():
    e = sp.symbols("e")
    Bdef = e * a**2 if MUT != "limit" else a**2           # the mutation: the unscaled a^2 as the variable
    # right-hand sides in (p, m, B, c), with a^2 = B / e (or B, mutated), eps = e
    a2 = B / e if MUT != "limit" else B
    rhs_a2 = a2 * ((p**2 + m**2) + e * (1 - a2)) / x           # (a^2)_x = 2 a a_x
    rhs_B = sp.simplify(sp.diff(Bdef, a) / (2 * a) * rhs_a2)    # d Bdef / d(a^2) times (a^2)_x
    rhs_c = c * e * (a2 - 1) / x
    rhs = [sp.together(sp.expand(rhs_B)), sp.together(sp.expand(rhs_c))]
    poly = all(sp.denom(sp.together(r)).free_symbols.isdisjoint({e}) for r in rhs)
    lim = [sp.simplify(r.subs(e, 0)) for r in rhs] if poly else None
    report("3 limit", poly and lim[1] == c * B / x and sp.simplify(lim[0] - B * (p**2 + m**2 - B) / x) == 0,
           f"right-hand sides polynomial in eps: {poly}; at eps = 0: B_x = {lim[0] if lim else '-'}, "
           f"c_x = {lim[1] if lim else '-'}")


def check_inner():
    tau, X, c0 = sp.symbols("tau X c0", positive=True)
    fT, fr, fTT, fTr, frr = sp.symbols("phi_T phi_r phi_TT phi_Tr phi_rr")
    r = X * sp.exp(-tau)
    Tdot = c0 * sp.exp(-tau)                               # dT/dtau = (dT/dt)(dt/dtau) = c0 e^-tau
    rdot, rx = -r, sp.exp(-tau)                            # dr/dtau at fixed x, dr/dx at fixed tau
    dim = 2 if MUT == "inner" else 1                       # the 2+1 wave equation (dim 1) or 3+1 (dim 2)
    wave = {fTT: frr + dim * fr / r}

    def field(sign):
        # q = r (phi_r + sign phi_T), with tau and x derivatives by the chain rule
        q = r * (fr + sign * fT)
        q_tau = rdot * (fr + sign * fT) + r * ((fTr + sign * fTT) * Tdot + (frr + sign * fTr) * rdot)
        q_x = rx * (fr + sign * fT) + r * (frr + sign * fTr) * rx
        return q, q_tau.subs(wave), q_x.subs(wave)

    P, P_t, P_x = field(+1)
    Mm, M_t, M_x = field(-1)
    one = sp.Integer(1)
    eq_p = P_t + (X - c0) * P_x - (-c0 * P / X + one * c0 * (P + Mm) / (2 * X))
    eq_m = M_t + (X + c0) * M_x - (c0 * Mm / X - one * c0 * (P + Mm) / (2 * X))
    d = [sp.simplify(sp.expand(eq_p)), sp.simplify(sp.expand(eq_m))]
    report("4 inner", d == [0, 0], f"residuals of the p and m equations at n = 1, c = c0(tau): {d}")


def check_source():
    T, r, Ts = sp.symbols("T r Ts")
    u = Ts - T
    phi = sp.log(u + sp.sqrt(u**2 - r**2))
    dim = 2 if MUT == "source" else 1
    res = sp.diff(phi, T, 2) - sp.diff(phi, r, 2) - dim * sp.diff(phi, r) / r
    d = sp.simplify(res)
    # regular solution: the mean over directions of the centre value g(T) = ln(2 (Ts - T)), at 30 digits
    mp.mp.dps = 30
    worst = mp.mpf(0)
    for Tv, rv, Tsv in (('0.1', '0.05', ('0.4', '0.02')), ('-0.3', '0.2', ('0.1', '0.05')), ('0', '0.01', ('0', '0.003'))):
        Tv, rv, Tsv = mp.mpf(Tv), mp.mpf(rv), mp.mpc(*Tsv)                # exact decimals: rv**2 of a float is f64
        g = lambda s: mp.log(2 * (Tsv - (Tv + rv * s)))  # noqa: E731
        mean = mp.quad(lambda th: g(mp.cos(th)), mp.linspace(0, mp.pi, 9), maxdegree=12) / mp.pi
        closed = mp.log(2 * ((Tsv - Tv) + mp.sqrt((Tsv - Tv) ** 2 - rv**2)) / 2)
        worst = max(worst, abs(mean - closed))
    phiT = sp.diff(phi, T)
    centre = sp.simplify(phiT.subs(r, 0))
    # exponent of phi_T at u = r: phi_T (u - r)^(1/2) has a finite nonzero limit
    U = sp.symbols("U", positive=True)
    rr = sp.symbols("rr", positive=True)
    lead = sp.limit((-1 / sp.sqrt(U**2 - rr**2)) * sp.sqrt(U - rr), U, rr, "+")
    same = sp.simplify(phiT - (-1 / sp.sqrt(u**2 - r**2))) == 0
    report("5 source", d == 0 and worst < mp.mpf(10) ** -25 and same and lead != 0,
           f"2+1 residual {d}; mean over directions against the closed form {mp.nstr(worst, 3)}; phi_T at r = 0: "
           f"{centre} (simple pole); phi_T = -1/sqrt(u^2 - r^2): {same}, (u - r)^(1/2) phi_T -> {lead}")


def check_cone():
    u, k, om, G1, sig, Bh = sp.symbols("u k omega G1 sigma B_h")
    nn = sp.symbols("nn", positive=True)
    half = nn if MUT == "cone" else nn / 2
    # p equation near x = 1 with frozen theta-coefficients: x (x - c) p_x = -omega x p_theta + (G - c + half c) p
    # (+ (n/2) c m, which does not enter the exponent); c = 1 - G1 u, G = G1, x = 1 - u, p = u^sigma e^{i k theta}
    X = 1 - u
    C = 1 - G1 * u
    pf = u**sig
    lhs = X * (X - C) * (-sp.diff(pf, u))
    rhs = -om * X * sp.I * k * pf + (G1 - C + half * C) * pf
    lead = sp.simplify(sp.limit(sp.simplify((lhs - rhs) / pf), u, 0))
    s = sp.solve(sp.Eq(lead, 0), sig)[0]
    want = -1 + (nn / 2 - sp.I * om * k) / (1 - G1)
    N, g, lam = sp.symbols("N g lam")
    forms = sp.simplify(((N - 1 + g - sp.I * lam) / (1 - g)) - (-1 + (N - sp.I * lam) / (1 - g))) == 0
    low = sp.simplify(s.subs({nn: 1, G1: 0}) - (-sp.Rational(1, 2) - sp.I * om * k))
    e = sp.symbols("e")
    lim = sp.limit(s.subs({nn: 1 + e, G1: Bh - e}), e, 0)
    ok = sp.simplify(s - want) == 0 and forms and low == 0
    report("6 cone", ok, f"s = {sp.simplify(s)}; equals form S's exponent: {forms}; n = 1, B_h = 0 minus "
                         f"(-1/2 - i omega k): {low}; eps -> 0 at fixed B_h: {sp.simplify(lim)}")


for fn in (check_B, check_W, check_limit, check_inner, check_source, check_cone):
    fn()
print("PASS" if all(results) else "FAIL", f"({sum(results)}/{len(results)})", f"mutate={MUT}" if MUT else "")
sys.exit(0 if all(results) else 1)
