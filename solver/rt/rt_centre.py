"""The centre xi = 0 of the RT equations (issue #424): which terms are singular there, the Frobenius exponents and the
order-by-order Taylor recursion of a smooth solution (sympy), and the planted checks of the centre rows of rt_model.py
(`centre=Kc`).

    python3 solver/rt/rt_centre.py symbolic [STATE.npz] [--mutate=coef|omega4]
    python3 solver/rt/rt_centre.py exponents STATE.npz [STATE.npz ...]
    python3 solver/rt/rt_centre.py planted --raw RAW [--Kc 1] [--mutate=taylor|forcing] [--out LOG.jsonl]

symbolic. The equations are EEG's Eq. (5) as rt_eqs_check.py transcribes and checks them (rt_horizon.Omegas, a copy;
Omega_5 copied from rt_eqs_check.py). In the parity-extended form the unknowns are m_i = omega_i^- on [-1, 1] (i = 2, 3,
4), omega_i^+(t, xi) = -m_i(t, -xi), and omega_1 odd in xi; the rows are (1 + P) Omega_1^+ / xi on xi > 0 and
Omega_{2,3,4}^+ / xi. Write m_i = e_i + o_i with e_i even and o_i odd in xi, so omega_i^+ = o_i - e_i.
  A. Parity forms. The even and odd parts in xi of each row, from the values at +xi and -xi. The script checks that
     every 1/xi term acts on an odd combination only: mu ((D - 3) omega_1 + 2 o_2) in Omega_2^+ / xi, -mu (D - 3)(D - 2)
     omega_1 / 2 in Omega_3^+ / xi, mu (D - 2) o_4 in Omega_4^+ / xi, none in (1 + P) Omega_1^+ / xi (whose omega_1'
     carries the factor 2 mu xi: characteristic at xi = 0). So for a polynomial (smooth) state the division by xi is
     exact, and the collocated rows' (m(xi) - m(-xi)) / xi is exactly the polynomial o / xi.
  B. Frobenius exponents at xi = 0. The linearization at a background with e_i(0) = eps_i (o_i and omega_1 vanish at
     xi = 0), on o_i ~ C_i xi^r, omega_1 ~ B xi^r, d_t -> i k: the leading coefficients of the three even parts
     (order xi^(r - 1)) and of (1 + P) Omega_1^+ / xi (order xi^r) form M(r) C = 0. det M(r) factors into
     (r + 2) [o_2], (r + D - 2) [o_4] and mu r^2 + (mu + i k + eps_2 - eps_3) r - eps_2 (D - 3)(D - 2) [omega_1 with
     o_3]. The even parts have exponent 0 (the free data e_i(0, t)). With a t-dependent background the scalar
     operator on omega_1's coefficient is first order in t, so its Floquet exponent takes the means <eps_j>.
  C. The Taylor recursion (orders 0..T - 1 of the rows, fields to order T, coefficients functions of t): order 0 of each
     Omega_i^+ vanishes identically (exact division); at order n of Omega_i^+ / xi the top coefficient is m_{i, n+1}
     with mu (n + 1 + sigma_i [n + 1 odd]), sigma = (2, 0, D - 2), and omega_1's b_{n+1} with mu (D - 3) (i = 2) and
     -mu (D - 3)(D - 2) / 2 (i = 3); at order n + 1 (n even) of (1 + P) Omega_1^+ / xi the top terms are
     2 b_{n+1}' + (2 mu (n + 2) + 2 (c_{2,0} - c_{3,0})) b_{n+1} - 4 c_{2,0} c_{3,n+1} + 4 c_{4,0} c_{4,n+1}.
     Eliminating c_{3,n+1} leaves 2 d_t + (2 / (n + 1)) P(n + 1) on b_{n+1}, with P(r) the k = 0 quadratic of B: the
     recursion is B's indicial polynomial at r = n + 1, so the smooth solution is fixed order by order by e_i(0, t)
     unless n + 1 is a root (a resonance).
  D. The code: rt_model.centre_series (f64) against C's coefficients for t-dependent polynomial coefficients (harmonics
     1 and 1/2, exact for both), D = 50.007491, mu = 0.13: max relative difference below 1e-12.
  E. With a state: the centre values eps_j(t) = omega_j^-(t, 0) (barycentric), their means, Omega_5^+(t, 0) =
     -2 mu (eps_2 - eps_3) (checked symbolically), and the exponents of B per harmonic.
Fails (exit 1) when any of A-D does not hold. --mutate=coef runs D with rt_model's coefficient (D - 3)(D - 2)/2 of
Omega_3 scaled by 1 + 1e-3, and --mutate=omega4 scales sympy's mu (D - 2)/2 of Omega_4 by 1 + 1e-3 (the equations
mutated on the code side and on the symbolic side): each must exit 1.

exponents. For each state, the centre values and the roots r of B for k = 0..N_t / 2 (k = N_t / 2 is the periodic
fields' Nyquist mode, whose discrete d_t is 0).

planted (criteria written before the first run, here and in the README of the raw folder of #424):
  (a) At a manufactured analytic state (rt_horizon.manufactured: Chebyshev degree <= 9 in xi, harmonics <= 2 and 5/2,
      mu = 0.13, D = 50.007491, on 16 x 41), the unscaled centre rows (orders 0..2 Kc - 1; (1 + P) Omega_1^+ / xi at
      odd orders) of rt_model (f64) and rt_mp (arb, 192 bits) equal sympy's Taylor coefficients at xi = 0 of the rows of
      the closed forms at three t: relative error below 1e-30 in arb, and in f64 the rows as scaled in the residual
      within 1e-12 of N.
  (b) Through newton_mp with the LUdd preconditioner (rt_run.py's path), the forced system F_c(z) - F_c(z*) = 0, with z*
      the D = 50.007491 root of I145-mac resampled to 32 x 41 and the centre rows Kc, started from z* plus 1e-6 of a
      smooth perturbation, returns z* to max|z - z*| < 1e-30 within 10 Newton steps.
  (c) Each centre row equals the Taylor coefficient at xi = 0 of the polynomial through the collocated rows (unchanged
      formulas; exact here, since the manufactured rows have degree < N) to 1e-30 relative (arb).
--mutate=taylor scales the coefficient 2 (D - 1) of Omega_2 in the centre series by 1 + 1e-3; (a) and (c) must then fail
and the script exit 1. (b) passes under it, as it must: the forced system of the mutated rows still has the root z*.
--mutate=forcing, (b)'s control (added after the first runs), forms F_c(z*) without the centre rows, so that z* is no
root of the system solved; (b) must then fail and the script exit 1.
"""
import os
for _v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import sys
import json
import argparse
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_horizon import Omegas, t, X, mu, manufactured

DTEST = 50.007491


def omega5_plus(w2p, w3p, w4p, Dw2p):
    """EEG Eq. (5e) for s = +1, copied from rt_eqs_check.py (RT's Omega_2#)."""
    return X * (Dw2p + mu * w2p) + 2 * mu * (w2p - w3p) + X * (2 * w3p * w2p - w2p ** 2 - w4p ** 2)


def equations(Dn, mutate=None):
    """EEG's Omega_i^+ (i = 1..4) on generic pointwise symbols: M_j = omega_j^-, P_j = omega_j^+, DM_j = D^+ M_j, W =
    omega_1, DW = D^+ omega_1. --mutate=omega4 scales the centre coefficient mu (D - 2)/2 of Omega_4."""
    M = {j: sp.Symbol(f"M{j}") for j in (2, 3, 4)}
    P = {j: sp.Symbol(f"P{j}") for j in (2, 3, 4)}
    DM = {j: sp.Symbol(f"DM{j}") for j in (2, 3, 4)}
    W, DW = sp.Symbol("W"), sp.Symbol("DW")
    lut = {M[j]: DM[j] for j in (2, 3, 4)}
    lut[W] = DW

    def Dop(s, f):
        assert s == 1
        return lut[f]

    O = Omegas(1, W, {1: P[2], -1: M[2]}, {1: P[3], -1: M[3]}, {1: P[4], -1: M[4]}, Dop, Dn)
    if mutate == "omega4":
        O[3] = O[3] + sp.Rational(1, 1000) * mu / 2 * (Dn - 2) * (P[4] + M[4])
    return O, M, P, DM, W, DW


# ------------------------------------------------------------------------------------------------ A and B
def parity_and_frobenius(Dn, mutate):
    fails = []
    O, M, P, DM, W, DW = equations(Dn, mutate)
    J = (2, 3, 4)
    e = {j: sp.Symbol(f"e{j}") for j in J}
    o = {j: sp.Symbol(f"o{j}") for j in J}
    ex = {j: sp.Symbol(f"ex{j}") for j in J}           # d_xi e_j (odd), d_xi o_j (even)
    ox = {j: sp.Symbol(f"ox{j}") for j in J}
    et = {j: sp.Symbol(f"et{j}") for j in J}
    ot = {j: sp.Symbol(f"ot{j}") for j in J}
    w, wx, wt = sp.symbols("w wx wt")
    plus = {W: w, DW: wt + mu * (1 + X) * wx}
    minus = {W: -w, DW: -wt + mu * (1 - X) * wx}
    for j in J:
        plus.update({M[j]: e[j] + o[j], P[j]: o[j] - e[j], DM[j]: et[j] + ot[j] + mu * (1 + X) * (ex[j] + ox[j])})
        minus.update({M[j]: e[j] - o[j], P[j]: -e[j] - o[j], DM[j]: et[j] - ot[j] + mu * (1 - X) * (-ex[j] + ox[j])})
    Op = [sp.expand(Oi.subs(plus, simultaneous=True)) for Oi in O]
    Om = [sp.expand(Oi.subs(X, -X).subs(minus, simultaneous=True)) for Oi in O]
    rows = {"E1": sp.expand((Op[0] + Om[0]) / X)}
    for i in J:
        rows[f"E{i}e"] = sp.expand((Op[i - 1] / X - Om[i - 1] / X) / 2)
        rows[f"E{i}o"] = sp.expand((Op[i - 1] / X + Om[i - 1] / X) / 2)
    # E(-xi) = O(-xi) / (-xi): the even part is (E(xi) + E(-xi)) / 2 = (O(xi) - O(-xi)) / (2 xi)
    want_sing = {"E2e": mu * ((Dn - 3) * w + 2 * o[2]), "E3e": -mu * (Dn - 3) * (Dn - 2) * w / 2,
                 "E4e": mu * (Dn - 2) * o[4], "E2o": 0, "E3o": 0, "E4o": 0, "E1": 0}
    evens = set(e.values()) | set(ex.values()) | set(et.values())
    print("  A. the 1/xi terms of each row (coefficient of xi^-1), in the even and odd parts:")
    okA = True
    for name, R in rows.items():
        poly = sp.expand(R * X)
        lowest = min(sp.Poly(poly, X).monoms())[0] if poly != 0 else 0
        c = poly.subs(X, 0)
        good = lowest >= 0 and sp.simplify(c - want_sing[name]) == 0 and not (c.free_symbols & evens)
        print(f"     {name}: {sp.factor(c) if c != 0 else 0}  ({'ok' if good else 'FAIL'})")
        okA &= good
    # the coefficient of d_xi on each part: mu on the odd and even parts of m_j, 2 mu xi on omega_1 (characteristic)
    cx = {f"E{j}e": (ox[j], mu) for j in J}
    cx.update({f"E{j}o": (ex[j], mu) for j in J})
    cx["E1"] = (wx, 2 * mu * X)
    for name, (sym, want) in cx.items():
        good = sp.simplify(sp.diff(rows[name], sym) - want) == 0
        okA &= good
        if not good:
            print(f"     d_xi coefficient in {name}: {sp.diff(rows[name], sym)} (want {want}) FAIL")
    print(f"  A: every 1/xi acts on an odd part, d_xi has the coefficients mu (m_j) and 2 mu xi (omega_1): "
          f"{'ok' if okA else 'FAIL'}")
    if not okA:
        fails.append("A parity forms")

    # B. Frobenius: linearize at the centre background, perturbation ~ xi^r
    r, k = sp.symbols("r k")
    eps = {j: sp.Symbol(f"eps{j}") for j in J}
    C = {j: sp.Symbol(f"C{j}") for j in J}
    A = {j: sp.Symbol(f"A{j}") for j in J}
    Bc = sp.Symbol("B")
    bg = {w: 0, wx: 0, wt: 0}
    for j in J:
        bg.update({e[j]: eps[j], o[j]: 0, ex[j]: 0, ox[j]: 0, et[j]: 0, ot[j]: 0})
    # delta s = coefficient * xi^(r + shift): (coefficient, shift)
    pert = {w: (Bc, 0), wx: (r * Bc, -1), wt: (sp.I * k * Bc, 0)}
    for j in J:
        pert.update({o[j]: (C[j], 0), ox[j]: (r * C[j], -1), ot[j]: (sp.I * k * C[j], 0),
                     e[j]: (A[j], 1), ex[j]: ((r + 1) * A[j], 0), et[j]: (sp.I * k * A[j], 1)})

    def lead(R, power):
        """Coefficient of xi^(r + power) in the linearization of R at the background."""
        tot = 0
        for s_, (cf, sh) in pert.items():
            d = sp.diff(R, s_)
            if d == 0:
                continue
            tot += sp.expand(d.subs(bg, simultaneous=True) * cf * X ** (sh - power))
        tot = sp.expand(tot)
        low = [m[0] for m in sp.Poly(sp.expand(tot * X ** 4), X).monoms()] if tot != 0 else []
        return sp.expand(tot.subs(X, 0)) if (not low or min(low) >= 4) else None

    Lrows = [lead(rows["E2e"], -1), lead(rows["E3e"], -1), lead(rows["E4e"], -1), lead(rows["E1"], 0)]
    okB = all(L is not None for L in Lrows)
    unk = [C[2], C[3], C[4], Bc]
    Mr = sp.Matrix(4, 4, lambda a, b: sp.diff(Lrows[a], unk[b]) if okB else 0)
    print("  B. M(r) on (C_2, C_3, C_4, B), rows: even parts of Omega_{2,3,4}^+/xi at xi^(r-1), "
          "(1+P)Omega_1^+/xi at xi^r:")
    for a in range(4):
        print("     [" + ",  ".join(str(sp.factor(Mr[a, b])) for b in range(4)) + "]")
    det = sp.factor(Mr.det())
    quad = mu * r ** 2 + (mu + sp.I * k + eps[2] - eps[3]) * r - eps[2] * (Dn - 3) * (Dn - 2)
    want = (r + 2) * (r + Dn - 2) * quad
    ratio = sp.simplify(det / want)
    okdet = okB and ratio.free_symbols <= {mu} and ratio != 0
    print(f"     det M(r) = {det}")
    print(f"     = {ratio} (r + 2)(r + D - 2)(mu r^2 + (mu + i k + eps2 - eps3) r - eps2 (D - 3)(D - 2)): "
          f"{'ok' if okdet else 'FAIL'}")
    # the even parts: e_j ~ A_j xi^rho alone, odd parts of the rows at xi^(rho - 1)
    rho = sp.Symbol("rho")
    okE = True
    for j in J:
        Rj = rows[f"E{j}o"]
        tot = sp.expand(sp.diff(Rj, ex[j]).subs(bg, simultaneous=True) * rho * A[j])
        okE &= sp.simplify(tot - mu * rho * A[j]) == 0
    print(f"     even parts: mu rho A_j at xi^(rho - 1), exponent 0 (the free data e_j(0, t)): "
          f"{'ok' if okE else 'FAIL'}")
    if not (okdet and okE):
        fails.append("B exponents")
    return fails, quad, (r, k, eps)


# ------------------------------------------------------------------------------------------------ C
def recursion(Dn, mutate, quad, rke, T=6):
    fails = []
    r, k, eps = rke
    J = (2, 3, 4)
    c = {j: [sp.Function(f"c{j}_{n}")(t) for n in range(T + 1)] for j in J}
    b = {n: sp.Function(f"b_{n}")(t) for n in range(1, T + 1, 2)}
    m = {j: sum(c[j][n] * X ** n for n in range(T + 1)) for j in J}
    p = {j: -m[j].subs(X, -X) for j in J}
    w1 = sum(b[n] * X ** n for n in b)
    Dop = lambda s, f: s * sp.diff(f, t) + mu * (1 + s * X) * sp.diff(f, X)
    O = Omegas(1, w1, {1: p[2], -1: m[2]}, {1: p[3], -1: m[3]}, {1: p[4], -1: m[4]}, Dop, Dn)
    if mutate == "omega4":
        O[3] = O[3] + sp.Rational(1, 1000) * mu / 2 * (Dn - 2) * (p[4] + m[4])
    O = [sp.expand(Oi) for Oi in O]
    ok0 = all(sp.expand(O[i - 1].subs(X, 0)) == 0 for i in J)
    E1full = sp.expand(O[0] + O[0].subs(X, -X))
    ok0 &= sp.expand(E1full.subs(X, 0)) == 0
    print(f"  C. order 0 of Omega_{{2,3,4}}^+ and of (1 + P) Omega_1^+ vanishes identically (exact division by xi): "
          f"{'ok' if ok0 else 'FAIL'}")
    co = lambda E, n: sp.expand(E).coeff(X, n)
    E = {i: (lambda n, i=i: co(O[i - 1], n + 1)) for i in J}     # order n of Omega_i^+ / xi
    E1 = lambda n: co(E1full, n + 1)
    sigma = {2: 2, 3: 0, 4: Dn - 2}
    bco = {2: mu * (Dn - 3), 3: -mu * (Dn - 3) * (Dn - 2) / 2, 4: 0}
    okC = ok0
    higher = lambda n: [c[j][mm] for j in J for mm in range(n + 2, T + 1)] + [b[mm] for mm in b if mm > n + 1]
    for n in range(T - 1):
        odd = (n + 1) % 2 == 1
        for i in J:
            En = E[i](n)
            for j in J:
                want = mu * (n + 1 + (sigma[i] if odd else 0)) if i == j else 0
                okC &= sp.simplify(sp.diff(En, c[j][n + 1]) - want) == 0
            if odd:
                okC &= sp.simplify(sp.diff(En, b[n + 1]) - bco[i]) == 0
            okC &= all(sp.diff(En, h) == 0 for h in higher(n))
        if odd:
            R1 = E1(n + 1)
            d_b = sp.diff(R1, b[n + 1])
            d_bt = sp.diff(R1, sp.Derivative(b[n + 1], t))
            okC &= sp.simplify(d_b - (2 * mu * (n + 2) + 2 * (c[2][0] - c[3][0]))) == 0 and d_bt == 2
            okC &= sp.simplify(sp.diff(R1, c[3][n + 1]) + 4 * c[2][0]) == 0
            okC &= sp.simplify(sp.diff(R1, c[4][n + 1]) - 4 * c[4][0]) == 0
            okC &= sp.diff(R1, c[2][n + 1]) == 0
            okC &= all(sp.diff(R1, h) == 0 for h in higher(n + 1) if h is not b.get(n + 1))
            # eliminate c_{3,n+1} with the order-n row of Omega_3: the operator on b_{n+1}
            red = sp.simplify(d_b + sp.diff(R1, c[3][n + 1]) * (-bco[3]) / (mu * (n + 1)))
            P = quad.subs({k: 0, eps[2]: c[2][0], eps[3]: c[3][0]}).subs(r, n + 1)
            okC &= sp.simplify(red - 2 * P / (n + 1)) == 0
    print(f"  C. orders 0..{T - 2}: top coefficients mu (n + 1 + sigma_i [n + 1 odd]), sigma = (2, 0, D - 2), "
          f"omega_1's "
          f"b_(n+1) as stated, and the operator on b_(n+1) equal to 2 d_t + (2 / (n + 1)) P(n + 1) with B's quadratic: "
          f"{'ok' if okC else 'FAIL'}")
    if not okC:
        fails.append("C recursion")
    return fails, O, E1full, (c, b, T)


# ------------------------------------------------------------------------------------------------ D
def code_check(Dn, O, E1full, cb, coef_mut):
    """rt_model.centre_series (f64) against the sympy coefficients for t-dependent coefficients."""
    from rt_model import RT, centre_series
    c, b, T = cb
    rng = np.random.default_rng(424)
    Nt = 8
    rt = RT(DTEST, Nt, 21, coef_mut=coef_mut)
    tg = rt.t
    mu_v = 0.13
    # coefficient functions: a + b cos t + g sin t (periodic), a cos t/2 + b sin t/2 (antiperiodic)
    amp = {}
    subs = {}
    for j in (2, 3, 4):
        for n in range(T + 1):
            A_, B_, G_ = (sp.Rational(int(v), 64) for v in rng.integers(-64, 65, 3))
            f = A_ * sp.cos(t / 2) + B_ * sp.sin(t / 2) if j == 4 else A_ + B_ * sp.cos(t) + G_ * sp.sin(t)
            subs[c[j][n]] = f
            amp[(j, n)] = np.array([float(f.subs(t, tv)) for tv in tg])
    for n in b:
        A_, B_, G_ = (sp.Rational(int(v), 64) for v in rng.integers(-64, 65, 3))
        f = A_ + B_ * sp.cos(t) + G_ * sp.sin(t)
        subs[b[n]] = f
        amp[(1, n)] = np.array([float(f.subs(t, tv)) for tv in tg])
    arr = lambda j: np.stack([amp.get((j, n), np.zeros(Nt)) for n in range(T + 1)], axis=-1)[None]
    w1a = np.stack([amp[(1, n)] if n in b else np.zeros(Nt) for n in range(T + 1)], axis=-1)[None]
    R = centre_series(w1a, arr(2), arr(3), arr(4), np.array(mu_v)[None, None, None], DTEST, coef_mut, rt.dt)
    worst = 0.0
    vals = {mu: sp.Rational(13, 100), Dn: sp.Rational(DTEST)}
    for idx, (name, Oi) in enumerate((("E1", E1full), ("E2", O[1]), ("E3", O[2]), ("E4", O[3]))):
        Oi = sp.expand(Oi)
        for n in range(T):
            ex_ = Oi.coeff(X, n + 1).subs(subs).doit().subs(vals)
            f = sp.lambdify(t, ex_, "mpmath")
            for a_, tv in enumerate(tg):
                ref = float(f(tv))
                got = R[idx][0, a_, n]
                worst = max(worst, abs(got - ref) / (1 + abs(ref)))
    ok = worst < 1e-12
    print(f"  D. rt_model.centre_series against C (orders 0..{T - 1}, all four rows, {Nt} t, D = {DTEST}, mu = 0.13, "
          f"coef_mut {coef_mut}): max relative difference {worst:.1e} (< 1e-12: {'ok' if ok else 'FAIL'})")
    return [] if ok else ["D code vs symbolic"]


# ------------------------------------------------------------------------------------------------ E
def centre_values(path):
    from rt_model import RT
    d = np.load(path)
    z = d["zh"] if "zh" in d else d["z"]
    D, Nt, N = float(d["D"]), int(d["Nt"]), int(d["N"])
    rt = RT(D, Nt, N)
    w1, w2, w3, w4, muv = rt.unpack(z)
    mv = float(muv[0, 0, 0])
    e2, e3, e4 = (f[0] @ rt.r0 for f in (w2, w3, w4))
    d0, _ = rt.delta(z)
    return dict(D=D, Nt=Nt, N=N, mu=mv, Delta=float(d0), e2=e2, e3=e3, e4=e4)


def exponent_table(v, out=print):
    D, mv = v["D"], v["mu"]
    nu2, nu3 = v["e2"].mean(), v["e3"].mean()
    d23 = (v["e2"] - v["e3"]).mean()
    out(f"  D {D}, {v['Nt']}x{v['N']}: mu {mv:.15f}, Delta {v['Delta']:.15f}; <eps2> = <omega_2^-(t,0)> {nu2:.15f}, "
        f"<eps3> {nu3:.15f} (mu - Delta/(4 pi) = {mv - v['Delta'] / (4 * np.pi):.15f}), <eps2 - eps3> {d23:.2e}, "
        f"max_t |eps2 - eps3| {np.abs(v['e2'] - v['e3']).max():.2e} (Omega_5^+(t, 0) = -2 mu (eps2 - eps3): "
        f"{2 * mv * np.abs(v['e2'] - v['e3']).max():.2e})")
    sign = ("negative, so the k = 0 roots are complex with Re r = -1/2" if nu2 < 0
            else "positive: one real root r > 0, a bounded branch")
    out(f"  <eps2>/mu = {nu2 / mv:.6f}: {sign}")
    out("  | k | r_1 | r_2 | max Re r |")
    out("  |---|---|---|---|")
    worst = -np.inf
    for kk in range(v["Nt"] // 2 + 1):
        ke = 0 if kk == v["Nt"] // 2 else kk           # Nyquist of the periodic fields: discrete d_t = 0
        rts = np.roots([mv, mv + 1j * ke + d23, -nu2 * (D - 3) * (D - 2)])
        worst = max(worst, rts.real.max())
        out(f"  | {kk}{' (Nyquist, d_t = 0)' if kk == v['Nt'] // 2 else ''} | {rts[0]:.4f} | {rts[1]:.4f} | "
            f"{rts.real.max():+.4f} |")
    out(f"  the largest Re r over the harmonics: {worst:+.4f}; o_2: -2; o_4: -(D - 2) = {-(D - 2):.4f}")
    return worst


def omega5_centre():
    """Omega_5^+ at xi = 0 equals -2 mu (eps2 - eps3) for every parity-extended state."""
    e2, e3, e4, o2, o3, o4, D2 = sp.symbols("e2 e3 e4 o2 o3 o4 D2")
    O5 = omega5_plus(o2 - e2, o3 - e3, o4 - e4, D2)
    return sp.simplify(O5.subs({X: 0, o2: 0, o3: 0, o4: 0}) + 2 * mu * (e2 - e3)) == 0


def symbolic(state=None, mutate=None):
    Dn = sp.Symbol("D")
    fails, quad, rke = parity_and_frobenius(Dn, mutate)
    f2, O, E1full, cb = recursion(Dn, mutate, quad, rke)
    fails += f2
    fails += code_check(Dn, O, E1full, cb, 1.0 + 1e-3 if mutate == "coef" else 1.0)
    ok5 = omega5_centre()
    print(f"  E. Omega_5^+(t, 0) = -2 mu (omega_2^-(t, 0) - omega_3^-(t, 0)) for a parity-extended state: "
          f"{'ok' if ok5 else 'FAIL'}")
    if not ok5:
        fails.append("E Omega_5 at the centre")
    if state:
        exponent_table(centre_values(state))
    return fails


# ------------------------------------------------------------------------------------------------ planted
def planted(raw, Kc=1, mutate=None, out=None):
    import flint
    from rt_model import RT
    from rt_mp import RTmp, interp_matrix
    import rt_mpsolve as mps
    arb = flint.arb
    flint.ctx.prec = 192
    cm = 1 + 1e-3 if mutate == "taylor" else 1.0
    D = DTEST
    rng = np.random.default_rng(163)
    rt = RT(D, 16, 41, centre=Kc, centre_mut=cm)
    exprs, mu_s, xs, vals, valm = manufactured(rt, rng)
    z = rt.pack(vals["w1"], vals["w2"], vals["w3"], vals["w4"], float(mu_s))
    # sympy: the rows of the closed forms, Taylor coefficients at xi = 0 on three t
    w = {nm: exprs[nm].subs(xs, X) for nm in exprs}
    refl = lambda e_: -e_.subs(X, -X)
    W2, W3, W4 = ({1: refl(w[nm]), -1: w[nm]} for nm in ("w2", "w3", "w4"))
    Dop = lambda s, f: s * sp.diff(f, t) + mu * (1 + s * X) * sp.diff(f, X)
    O = Omegas(1, w["w1"], W2, W3, W4, Dop, sp.Rational(D))
    T2 = 2 * Kc
    want = {}
    for idx, Oi in enumerate((O[0] + O[0].subs(X, -X), O[1], O[2], O[3])):
        for a in (1, 6, 11):
            e_ = sp.expand(Oi.subs({mu: mu_s, t: 2 * sp.pi * a / rt.Nt}))
            poly = sp.Poly(e_, X)
            want[(idx, a)] = [sp.N(poly.coeff_monomial(X ** (n + 1)), 70) for n in range(T2)]
    Rf = rt.centre_rows(z[None, :])
    rm = RTmp(D, 16, 41, prec=192, centre=Kc, centre_mut=cm)
    zo = rt.pack(valm["w1"], valm["w2"], valm["w3"], valm["w4"], flint.arb(mu_s.p) / mu_s.q)
    w1m, w2m, w3m, w4m, mum = rm.unpack_m(zo)
    Rm = rm.centre_rows_m(w1m, w2m, w3m, w4m, mum)
    ea = ef = 0.0
    for idx in range(4):
        for a in (1, 6, 11):
            for n in range(T2):
                if idx == 0 and n % 2 == 0:
                    continue                              # (1 + P) Omega_1^+ / xi is odd: its rows are odd orders
                ref = float(want[(idx, a)][n])
                scale = max(1.0, abs(ref))
                refm = arb(str(want[(idx, a)][n]))
                ea = max(ea, abs(float((Rm[idx][a, n] - refm).mid())) / scale)
                ef = max(ef, abs(Rf[idx][0, a, n] - ref) * rt.cscale[n] / rt.N)
    ca, cf = ea < 1e-30, ef < 1e-12
    print(f"(a) centre rows against sympy's Taylor coefficients at xi = 0 (orders 0..{T2 - 1}, three t): arb {ea:.1e} "
          f"(< 1e-30: {ca}), f64 rows as scaled in the residual, relative to N {ef:.1e} (< 1e-12: {cf})")
    # (c) against the Taylor coefficients of the polynomial through the collocated rows (unchanged formulas)
    r0 = RTmp(D, 16, 41, prec=192)
    F0 = r0.residual_m(zo)
    nf, n1, N, Nt = rt.nf, rt.n1, rt.N, rt.Nt
    TCm = rm.TCmT                                        # (N + 1, 2 Kc + 1): f -> Taylor coefficients at 0
    e0 = 0.0
    half = len(rt.pos)
    for idx in range(4):
        for a in range(Nt):
            if idx == 0:
                v = F0[a * half:(a + 1) * half]
                full = np.empty(N + 1, dtype=object)
                full[rt.pos] = v
                full[rt.rev[rt.pos]] = [-x_ for x_ in v]  # (1 + P) Omega_1^+ / xi is odd
            else:
                full = F0[n1 + (idx - 1) * nf + a * (N + 1): n1 + (idx - 1) * nf + (a + 1) * (N + 1)]
            tc = full.dot(TCm)
            for n in range(T2):
                if idx == 0 and n % 2 == 0:
                    continue
                ref = tc[n]
                e0 = max(e0, abs(float((Rm[idx][a, n] - ref).mid())) / max(1.0, abs(float(ref.mid()))))
    cc = e0 < 1e-30
    print(f"(c) centre rows against the Taylor coefficients at xi = 0 of the collocated rows' polynomial: {e0:.1e} "
          f"(< 1e-30: {cc})")
    # (b) Newton through newton_mp on the forced system, from the D = 50 root resampled to 32 x 41
    d = np.load(os.path.join(raw, "I145-mac", "cont", "cont_32x101_D50.0075_32x101.npz"))
    src = RT(float(d["D"]), int(d["Nt"]), int(d["N"]))
    rtb = RT(D, 32, 41, centre=Kc, centre_mut=cm)
    rmb = RTmp(D, 32, 41, prec=192, centre=Kc, centre_mut=cm)
    zs = src.resample_to(d["zh"], rtb)
    zso = mps.obj(zs)
    # --mutate=forcing (the control of (b)): the forcing from the rows without the centre rows, so z* is no root
    fstar = (RTmp(D, 32, 41, prec=192) if mutate == "forcing" else rmb).residual_m(zso)
    resid = lambda x: rmb.residual_m(x) - fstar
    co = RT(D, 8, 11)
    T8, X8 = np.meshgrid(co.t, co.xi, indexing="ij")
    pf = co.pack(np.sin(np.pi * X8 / 2) * np.cos(T8), np.cos(T8) * X8 ** 2, np.sin(T8) * (1 - X8),
                 np.cos(T8 / 2) * (1 + X8 ** 3), 0.3)
    pert = 1e-6 * co.resample_to(pf, rtb)
    J = rtb.jacobian(zs + pert)
    P = mps.LUdd(J, overwrite=True)
    x, ok, info = mps.newton_mp(None, mps.obj(zs + pert), P, tol=1e-50, it_max=10, residual=resid, max_products=120,
                                log=print, full_below=1e-4, stall_any=False)
    err = mps.amax(mps.mids(x - zso))
    steps = len(info["res"]) - 1
    cb_ = err < 1e-30 and steps <= 10
    print(f"(b) forced system at D = {D} on 32x41 with Kc = {Kc}: max|z - z*| {err:.1e} after {steps} Newton steps "
          f"(< 1e-30 within 10: {cb_}); products {info['products']}")
    passed = ca and cf and cb_ and cc
    if out:
        with open(out, "a") as f:
            f.write(json.dumps(dict(test="planted_centre", mutate=mutate, Kc=Kc, err_arb=ea, err_f64=ef,
                                    err_colloc=e0, err_newton=err, steps=steps, products=info["products"],
                                    crit=[bool(ca), bool(cf), bool(cb_), bool(cc)])) + "\n")
    print("PASS" if passed else "FAIL")
    return passed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["symbolic", "exponents", "planted"])
    ap.add_argument("states", nargs="*")
    ap.add_argument("--mutate", default=None, choices=["coef", "omega4", "taylor", "forcing"])
    ap.add_argument("--Kc", type=int, default=1)
    ap.add_argument("--out", default=None)
    ap.add_argument("--raw", default=None, help="planted: the raw-data repository (its I145-mac/cont state at D 50.01)")
    a = ap.parse_args()
    if a.what == "symbolic":
        fails = symbolic(a.states[0] if a.states else None, a.mutate)
        print("exit", 1 if fails else 0, fails)
        sys.exit(1 if fails else 0)
    if a.what == "exponents":
        for path in a.states:
            exponent_table(centre_values(path))
        sys.exit(0)
    if not a.raw:
        ap.error("planted needs --raw")
    sys.exit(0 if planted(a.raw, a.Kc, a.mutate, a.out) else 1)


if __name__ == "__main__":
    main()
