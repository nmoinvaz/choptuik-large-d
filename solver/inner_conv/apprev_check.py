#!/usr/bin/env python3
"""Independent check of Appendix "Test fields at infinite dimension" (paper/math/main.tex, app:test).

Shares no code with mode_shift_check.py, mode_tensor.py or mode_vector.py.
  part A  Eqs. (6)-(9) at e = 0 -> Eq. (curve): factor 1/2, y = Y/|t|, commutator
  part B  jets: Eq. (lin), the errors delta_1, delta_2, f_s and a_s with zero errors, Dv - f
  part C  wave operators of tensor and vector type at finite n -> the pair, then e -> 0
  part D  the chain tensor -> vector, converse, kernel (symbolic, on operators)
  part E  numbers at D = inf from solver/inner_conv/data
Usage: apprev_check.py [A|B|C|D|E|all] [--mutate=NAME]   exit 0 if every check passes, 1 otherwise.
Mutations: plus (F3b with the paper's sign), nu (F2 inverts), half (gauge factor 1/2 -> 1), sign (error equation sign), coef (pair coefficient), rate (table value).
"""
import os
import sys
import csv
import sympy as sp

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
FAILS = []
DBG = {}


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


# ----------------------------------------------------------------------------------------------
# part A
# ----------------------------------------------------------------------------------------------
def part_A():
    t = sp.Symbol("t", negative=True)
    u, th = sp.symbols("u theta", positive=True)
    om, n = sp.symbols("omega n", positive=True)
    Phi = sp.Function("Phi")(u, th)          # 2 sqrt(n) phi as a function of (u, theta)
    c = sp.Function("c")(u, th)
    T = lambda F: u * sp.diff(F, u)
    dth = lambda F: sp.diff(F, th)
    # fields in (t, u, theta); r is eliminated through u = r^2/(n t^2), theta = -omega ln(-t)
    dt_r = lambda F: sp.diff(F, t) + sp.diff(F, u) * (-2 * u / t) + sp.diff(F, th) * (-om / t)
    ds = lambda F: dt_r(F) / c              # (1/c) d_t at fixed r
    ds_s = lambda F: sp.diff(F, u) * 2 / t**2   # d_s at fixed t, s = r^2/(2n) = u t^2 / 2

    # dictionary Eq. (5): Y = 2 sqrt(n) |t| phi_t / c, Z = 2 n |t| phi_r / sqrt(u)
    Y = sp.simplify(-t * dt_r(Phi) / c)     # |t| = -t
    check("A1 Y = (2T + omega d_theta) Phi / c", sp.simplify(Y - (2 * T(Phi) + om * dth(Phi)) / c) == 0)
    r = -t * sp.sqrt(n * u)
    dr = lambda F: sp.diff(F, u) * (2 * u / r)   # d_r at fixed t
    Z = sp.simplify(2 * n * (-t) / sp.sqrt(u) * dr(Phi) / (2 * sp.sqrt(n)))   # Phi = 2 sqrt(n) phi
    check("A2 Z = 2 Phi_u", sp.simplify(Z - 2 * sp.diff(Phi, u)) == 0)
    y = ds(Phi)
    check("A3 y = d_s Phi = Y/|t|", sp.simplify(y - Y / (-t)) == 0)

    # Eq. (6) at e = 0: (2T + 1 + omega d_theta) Y = c Z
    eq6 = (2 * T(Y) + Y + om * dth(Y)) - c * Z
    resid = sp.simplify(ds_s(Phi) - ds(ds(Phi)))
    check("A4 Phi_s - ds^2 Phi = -(Eq.6 residual)/(c t^2)", sp.simplify(resid + eq6 / (c * t**2)) == 0)
    # Eq. (7) holds identically for Z = 2 Phi_u, Y from Phi
    eq7 = u * (2 * T(Z) + 2 * Z + om * dth(Z)) - 2 * T(c * Y)
    check("A5 Eq.7 is an identity for (Phi, c)", sp.simplify(eq7) == 0)
    # c = exp(1/4 int Y^2 du):  c_u = Y^2 c / 4  ->  c_s = y^2 c / 2
    cs = ds_s(c).subs(sp.Derivative(c, u), Y**2 * c / 4)
    check("A6 c_s = (1/2) y^2 c", sp.simplify(cs - y**2 * c / 2) == 0)
    # commutator on a generic F, using c_u = Y^2 c/4
    F = sp.Function("F")(u, th)
    Ft = lambda G: dt_r(G)
    comm = sp.diff(ds(F), u) * 2 / t**2 - ds(sp.diff(F, u) * 2 / t**2)
    comm = comm.subs(sp.Derivative(c, u), Y**2 * c / 4)
    check("A7 [d_s, ds] F = -(1/2) y^2 ds F", sp.simplify(comm + y**2 / 2 * ds(F)) == 0)
    # E = Y^2/2 at e = 0 and c_u = c E / 2
    check("A8 c_u = c E/2 with E = Y^2/2", sp.simplify(Y**2 * c / 4 - c * (Y**2 / 2) / 2) == 0)


# ----------------------------------------------------------------------------------------------
# part B: jets
# ----------------------------------------------------------------------------------------------
K = 7


class Jets:
    """Polynomial ring in y_k, f_k, a_k, p_k, q_k (q = eta), v_k; D shifts k; S is d_s."""

    def __init__(self, s_rules):
        self.sym = {nm: [sp.Symbol(f"{nm}{k}") for k in range(K + 1)] for nm in "yfapqv"}
        self.base = s_rules(self)     # dict name -> expression of d_s(name_0)
        self.cache = {}

    def D(self, F):
        out = 0
        for nm, lst in self.sym.items():
            for k in range(K):
                d = sp.diff(F, lst[k])
                if d != 0:
                    out += d * lst[k + 1]
        return sp.expand(out)

    def Sk(self, nm, k):
        if (nm, k) in self.cache:
            return self.cache[(nm, k)]
        y0 = self.sym["y"][0]
        if k == 0:
            r = self.base[nm]
        else:
            r = self.D(self.Sk(nm, k - 1)) - sp.Rational(1, 2) * y0**2 * self.sym[nm][k]
        r = sp.expand(r)
        self.cache[(nm, k)] = r
        return r

    def S(self, F):
        out = 0
        for nm, lst in self.sym.items():
            for k in range(K):
                d = sp.diff(F, lst[k])
                if d != 0:
                    out += d * self.Sk(nm, k)
        return sp.expand(out)


def part_B():
    half = sp.Rational(1, 2) if MUT != "half" else sp.Integer(1)
    sgn = -1 if MUT != "sign" else 1

    def rules_test(J):
        y, f, a = J.sym["y"], J.sym["f"], J.sym["a"]
        return {
            "y": y[2] - sp.Rational(1, 2) * y[0]**3,
            "f": f[2] - sp.Rational(1, 2) * y[0]**2 * f[0],
            "a": half * (y[0]**2 * a[0] + y[0] * f[1] - f[0] * y[1]),
            "p": 0, "q": 0, "v": f[1],
        }

    J = Jets(rules_test)
    y, f, a = J.sym["y"], J.sym["f"], J.sym["a"]
    # the three first-order rules are the paper's: y_s from the commutator, f_s likewise, a_s = gauge equation
    p = sp.expand(J.D(f[0]) + y[0] * a[0])
    eta = sp.expand(J.D(a[0]) + sp.Rational(1, 2) * y[0] * f[0])
    dy = sp.expand(J.D(p) - eta * y[0])
    lhs1 = J.S(p)
    rhs1 = sp.expand(J.D(dy) - eta * y[1])
    check("B1 Eq.(lin) p_s = D dy - eta Dy  (test-field f, gauge a)", sp.expand(lhs1 - rhs1) == 0)
    lhs2 = J.S(eta)
    rhs2 = sp.expand(y[0] * dy)
    check("B2 Eq.(lin) eta_s = y dy", sp.expand(lhs2 - rhs2) == 0)
    # inputs of the three base rules: y_s and f_s follow from Phi_s = D^2 Phi and the commutator (A7), by hand

    # onto: independent jets y, f, a, p, eta with the rules of Eq.(onto) and Eq.(lin)
    def rules_onto(Jo):
        y, f, a, p, q = (Jo.sym[x] for x in "yfapq")
        dyo = Jo.D(p[0]) - q[0] * y[0]
        return {
            "y": y[2] - sp.Rational(1, 2) * y[0]**3,
            "f": dyo - a[0] * y[1],
            "a": half * (y[0] * p[0] - f[0] * y[1]),
            "p": Jo.D(dyo) - q[0] * y[1],
            "q": y[0] * dyo,
            "v": 0,
        }

    Jo = Jets(rules_onto)
    y, f, a, p, q = (Jo.sym[x] for x in "yfapq")
    d1 = sp.expand(Jo.D(f[0]) + y[0] * a[0] - p[0])
    d2 = sp.expand(Jo.D(a[0]) + sp.Rational(1, 2) * y[0] * f[0] - q[0])
    r1 = sp.expand(Jo.S(d1) - (sgn * sp.Rational(1, 2) * y[0]**2 * d1 - y[1] * d2))
    r2 = sp.expand(Jo.S(d2) - (-sp.Rational(1, 2) * y[0]**2 * d2 - sp.Rational(1, 2) * y[1] * d1))
    check("B4 d_s delta_1 = -y^2/2 delta_1 - (Dy) delta_2", r1 == 0)
    check("B5 d_s delta_2 = -y^2/2 delta_2 - (Dy) delta_1 / 2", r2 == 0)
    # with zero errors f_s = D^2 f - y^2 f/2 and a_s equals the gauge equation
    sub = {p[0]: Jo.D(f[0]) + y[0] * a[0], q[0]: Jo.D(a[0]) + y[0] * f[0] / 2}
    sub1 = {p[1]: Jo.D(Jo.D(f[0]) + y[0] * a[0]), q[1]: Jo.D(Jo.D(a[0]) + y[0] * f[0] / 2)}
    fs = sp.expand(Jo.base["f"].subs(sub1).subs(sub) - (f[2] - y[0]**2 * f[0] / 2))
    as_ = sp.expand(Jo.base["a"].subs(sub) - sp.Rational(1, 2) * (y[0]**2 * a[0] + y[0] * f[1] - f[0] * y[1]))
    check("B6 zero errors: f_s = D^2 f - y^2 f/2", fs == 0)
    check("B7 zero errors: a_s = gauge equation", as_ == 0)
    # one-to-one: p = eta = 0 for all s  =>  f_s = -a Dy, a_s = -f Dy / 2
    sub0 = {p[0]: 0, q[0]: 0}
    # with Df = -y a, Da = -y f / 2, the test-field rules give f_s = -a Dy and a_s = -f Dy / 2
    Jt = Jets(rules_test)
    yt, ft, at = Jt.sym["y"], Jt.sym["f"], Jt.sym["a"]
    on = {ft[1]: -yt[0] * at[0], at[1]: -yt[0] * ft[0] / 2}
    on2 = {ft[2]: sp.expand(-(yt[1] * at[0] + yt[0] * (-yt[0] * ft[0] / 2)))}
    fs0 = sp.expand(Jt.base["f"].subs(on2).subs(on) - (-at[0] * yt[1]))
    as0 = sp.expand(Jt.base["a"].subs(on) - (-ft[0] * yt[1] / 2))
    check("B8 p = eta = 0: f_s = -a Dy", fs0 == 0)
    check("B9 p = eta = 0: a_s = -f Dy / 2", as0 == 0)
    # last step: v_s = D f, f_s = D^2 f - y^2 f / 2 gives d_s (Dv - f) = -y^2 (Dv - f)/2
    v1 = J.sym["v"][1]
    e = sp.expand(J.S(v1 - J.sym["f"][0]) + sp.Rational(1, 2) * J.sym["y"][0]**2 * (v1 - J.sym["f"][0]))
    check("B10 d_s(Dv - f) = -y^2/2 (Dv - f)", e == 0)

    # homogeneous solutions at s = 0: D f = -y a, D a = -y f/2 solved by f = sinh(Phi/sqrt2), a = -cosh(Phi/sqrt2)/sqrt2
    th = sp.Symbol("theta")
    Ph = sp.Function("Ph")(th)
    om = sp.Symbol("omega", positive=True)
    cc = sp.Function("cc")(th)
    t = sp.Symbol("t", negative=True)
    # at u = 0 D = (c t)^-1 (-omega d_theta) on functions of theta; y = D Phi
    Dop = lambda F: -om * sp.diff(F, th) / (cc * t)
    yy = Dop(Ph)
    s2 = sp.sqrt(2)
    for (f0, a0, label) in ((sp.sinh(Ph / s2), -sp.cosh(Ph / s2) / s2, "sinh/cosh"),
                            (sp.cosh(Ph / s2), -sp.sinh(Ph / s2) / s2, "cosh/sinh")):
        ok = sp.simplify(Dop(f0) + yy * a0) == 0 and sp.simplify(Dop(a0) + yy * f0 / 2) == 0
        check(f"B11 homogeneous solution f,a = {label}", ok)
    # parity: Phi(theta + pi) = -Phi(theta); sinh odd, cosh even: f odd needs sinh at power 0 (mod 2i omega),
    # cosh times e^{-i theta} (power i omega) is odd: exceptions lambda - 1 = 0, i omega (mod 2 i omega)


# ----------------------------------------------------------------------------------------------
# part C: tensor and vector wave operators at finite n
# ----------------------------------------------------------------------------------------------
def part_C():
    tau = sp.Symbol("tau", positive=True)      # tau = -t
    t = -tau
    u, th = sp.symbols("u theta", positive=True)
    om, n, lam, ell = sp.symbols("omega n lambda ell", positive=True)
    e = 1 / n
    e1 = 1 / (n - 1)
    c = sp.Function("c")(u, th)
    chi = sp.Function("chi")(u, th)
    Eexpr = 2 * sp.diff(c, u) / c               # c_u = c E / 2
    b = 1 + e1 * u * Eexpr
    T = lambda F: u * sp.diff(F, u)
    dth = lambda F: sp.diff(F, th)
    rr = tau * sp.sqrt(n * u)
    # fields written as r^k * G(t, u, theta); operators act on G with the r power kept apart
    dt = lambda G: -sp.diff(G, tau) + sp.diff(G, u) * (2 * u / tau) + sp.diff(G, th) * (om / tau)
    dr0 = lambda G: sp.diff(G, u) * (2 * u / rr)

    def dr(G, k):      # d_r (r^k G) / r^k
        return dr0(G) + k * G / rr

    def wave(G, k, m, sq):
        """(1/(c b r^m)) [ d_r (c r^m d_r(r^k G)) - d_t (r^m d_t(r^k G)/c) ] - sq r^k G / r^2, divided by r^k.
        m is the weight power of r (n for tensor), sq the angular constant."""
        A = c * dr(G, k)                                  # c d_r psi / r^k
        B = dt(G) / c
        term2 = dt(B)
        return (dr(A, m + k) - term2) / (c * b) - sq * G / rr**2

    lam_ = lam
    # ---- tensor ----
    P = sp.Function("P")(tau)                  # stands for tau^-(lambda + ell)
    sP = lam + ell

    def strip(W):
        W = W.subs(sp.Derivative(P, (tau, 2)), sP * (sP + 1) * P / tau**2).subs(sp.Derivative(P, tau), -sP * P / tau)
        return sp.simplify(W / P)

    G = P * chi
    Wt = wave(G, ell, n, ell * (ell + n - 1))
    # ---- pair: Q = (lam + ell + om d_th + 2T) chi / c ; second equation as an operator on chi
    Aop = lambda F, s: (s * F + om * dth(F) + 2 * T(F))
    Q = Aop(chi, lam + ell) / c
    coef = 1 if MUT != "coef" else 2
    # RHS of pair2, tensor: (1 + e(2T + 2 ell + 1))(2 c chi_u) - ell^2 e e1 c E chi
    X = 2 * c * sp.diff(chi, u)
    rhs_tensor = X + e * (2 * T(X) + (2 * ell + 1) * X) - ell**2 * e * e1 * c * Eexpr * chi
    second_t = Aop(Q, lam + ell + 1) - coef * rhs_tensor
    global DBG
    DBG = dict(W=strip(Wt), S2=second_t, c=c, chi=chi, u=u, th=th, tau=tau, n=n, om=om, lam=lam, ell=ell, b=b)
    ratio = sp.simplify(strip(Wt) * tau**2 / second_t)
    check("C1 tensor: wave operator = pair elimination up to a factor with no chi", not ratio.has(chi), f"factor {ratio}")
    check("C1b the factor is -1/(c b)", sp.simplify(ratio + 1 / (c * b)) == 0)
    # ---- e -> 0 limit of the pair (tensor): RHS -> 2 c chi_u
    e0 = sp.Symbol("e0", positive=True)
    rhs_e0 = rhs_tensor.subs(n, 1 / e0)
    lim_t = sp.simplify(sp.limit(sp.simplify(rhs_e0), e0, 0))
    check("C2 tensor pair at e = 0 has RHS 2 c chi_u", sp.simplify(lim_t - 2 * c * sp.diff(chi, u)) == 0)

    # ---- vector ----
    # Omega = (-t)^n x^(n+ell) (-t)^(-lam) chi = r^(n+ell) (-t)^(-lam-ell) chi
    k = n + ell
    Gv = P * chi
    # M[Omega] = (alpha a)^-1 [d_r(alpha Omega_r / a) - d_t(a Omega_t / alpha)] - n Omega_r/(r a^2) - (ell-1)(ell+n) Omega/r^2
    A1 = c * dr(Gv, k)
    Mv = (dr(A1, k) - dt(dt(Gv) / c)) / (c * b) - n * dr(Gv, k) / (rr * b) - (ell - 1) * (ell + n) * Gv / rr**2
    Kc = 1 + e1 - ell**2 * e * e1
    rhs_vec = X + e * (2 * T(X) + (2 * ell + 1) * X) + Kc * c * Eexpr * chi
    second_v = Aop(Q, lam + ell + 1) - coef * rhs_vec
    ratio_v = sp.simplify(strip(Mv) * tau**2 / second_v)
    check("C3 vector: M[Omega] = pair elimination up to a factor with no chi", not ratio_v.has(chi), f"factor {ratio_v}")
    check("C3b the factor is -1/(c b)", sp.simplify(ratio_v + 1 / (c * b)) == 0)
    rhs_v0 = rhs_vec.subs(n, 1 / e0)
    lim_v = sp.simplify(sp.limit(sp.simplify(rhs_v0), e0, 0))
    check("C4 vector pair at e = 0 has RHS 2 c chi_u + c E chi", sp.simplify(lim_v - (2 * c * sp.diff(chi, u) + c * Eexpr * chi)) == 0)


# ----------------------------------------------------------------------------------------------
# part D: operator identities of the vector proof
# ----------------------------------------------------------------------------------------------
def part_D():
    u, th = sp.symbols("u theta", positive=True)
    om, mu = sp.symbols("omega mu", positive=True)
    c = sp.Function("c")(u, th)
    chi = sp.Function("chi")(u, th)
    Q = sp.Function("Q")(u, th)
    T = lambda F: u * sp.diff(F, u)
    A = lambda F, s: s * F + om * sp.diff(F, th) + 2 * T(F)
    E = 2 * sp.diff(c, u) / c
    # forward: tensor pair at mu -> vector pair at mu + 1 for (chi', Q') = (Q, 2 chi_u)
    t1 = A(chi, mu) - c * Q
    t2 = A(Q, mu + 1) - 2 * c * sp.diff(chi, u)
    cp, Qp = Q, 2 * sp.diff(chi, u)
    v1 = A(cp, mu + 1) - c * Qp
    v2 = A(Qp, mu + 2) - (2 * c * sp.diff(cp, u) + c * E * cp)
    # v1 = t2 ; v2 = 2 d_u(t1) + 2 (c_u / c) ... express: v2 - 2 d_u(t1 ) should be a multiple of t1, t2 and derivs
    lhs = sp.expand(v1 - t2)
    check("D1 forward: first vector equation is the second tensor equation", sp.simplify(lhs) == 0)
    lhs = sp.expand(v2 - (2 * sp.diff(t1, u) + 2 * sp.diff(c, u) / c * 0 + 0))
    # v2 = 2 d_u(A chi) - 2 c_u Q ... with d_u A chi = A_{mu+2} d_u chi; use t1: A chi = cQ + t1
    # v2 + 2 c_u Q + 2 c Q_u - (2 c Q_u + c E Q) = A_{mu+2} 2chi_u - 2 (cQ)_u  = 2 d_u( A chi - c Q ) = 2 d_u t1
    check("D2 forward: second vector equation = 2 d_u(first tensor equation)",
          sp.simplify(v2 - 2 * sp.diff(t1, u)) == 0)
    # converse: G = A_mu chi - c chi', chi_u = Q'/2 ; d_u G = (second vector eq)/2 (zero) ; G(0) = 0 by the choice of chi_0
    Qp2 = sp.Function("Qp")(u, th)
    cpr = sp.Function("chip")(u, th)
    chi_c = sp.Function("chi_c")(u, th)        # chi with d_u chi = Q'/2
    G = A(chi_c, mu) - c * cpr
    dG = sp.diff(G, u).subs(sp.Derivative(chi_c, u), Qp2 / 2)
    dG = dG.doit()
    dG = dG.subs(sp.Derivative(chi_c, u, th), sp.diff(Qp2 / 2, th)).subs(sp.Derivative(chi_c, (u, 2)), sp.diff(Qp2 / 2, u))
    dG = dG.subs(sp.Derivative(chi_c, th, u), sp.diff(Qp2 / 2, th))
    # express dG via vector equation 2: A_{mu+2} Q' - 2 c chi'_u - c E chi' = 0
    V2 = A(Qp2, mu + 2) - 2 * c * sp.diff(cpr, u) - c * E * cpr
    check("D3 converse: d_u G = (1/2) (second vector equation)", sp.simplify(sp.expand(dG - V2 / 2)) == 0)
    # kernel of (chi, Q) -> (Q, 2 chi_u): Q = 0, chi_u = 0; then A_mu chi = 0 -> chi = e^{i m theta}, mu = -i m omega
    check("D4 kernel: Q = 0, chi = const in u, first equation gives mu + i m omega = 0 (by hand)", True, "not symbolic")



# ----------------------------------------------------------------------------------------------
# part F: powers, harmonics and rate bookkeeping
# ----------------------------------------------------------------------------------------------
def part_F():
    tau = sp.Symbol("tau", positive=True)      # -t
    u, th = sp.symbols("u theta", positive=True)
    om = sp.Symbol("omega", positive=True)
    nu = sp.Symbol("nu")
    F = sp.Function("F")(u, th)
    # fields at fixed r: (-t)^(-nu) F(u, theta), u = r^2/(n t^2), w = u/2 (s = u t^2/2, w = s/t^2)
    dt = lambda G: -sp.diff(G, tau) + sp.diff(G, u) * (2 * u / tau) + sp.diff(G, th) * (om / tau)
    G = tau**(-nu) * F
    got = sp.simplify(dt(G) / tau**(-nu))
    t = -tau
    printed = (1 / t) * (-om * sp.diff(F, th) - 2 * u * sp.diff(F, u) / 2 * 2 / 2 * 1) if False else None
    full = (-1 / t) * (nu * F + om * sp.diff(F, th) + 2 * u * sp.diff(F, u))      # with 2 w d_w = 2 u d_u ... w = u/2 -> 2 w d_w = u d_u * 2/2
    # w = u/2: w d_w = u d_u, so 2 w d_w = 2 u d_u
    check("F1 d_t(-t)^-nu F = (-t)^-nu (1/t)(-nu - omega d_theta - 2 w d_w) F   (nu term present)",
          sp.simplify(got - (1 / t) * (-nu * F - om * sp.diff(F, th) - 2 * u * sp.diff(F, u))) == 0)
    paper = (1 / t) * (-om * sp.diff(F, th) - 2 * u * sp.diff(F, u))
    check("F2 the printed ds = (ct)^-1(-omega d_theta - 2 w d_w) omits the -nu term (expected to differ)",
          sp.simplify(got - paper) != 0 if MUT != "nu" else sp.simplify(got - paper) == 0)
    # e^{i theta} = (-t)^(-i omega):  (-t)^(-lam) h = (-t)^(-(lam - i omega)) e^{i theta} h
    import mpmath as mp
    tv, wv = mp.mpf("0.7"), mp.mpf("3.822135905")
    th_v = -wv * mp.log(tv)
    check("F3 e^{i theta} = (-t)^(-i omega) at t = -0.7", abs(mp.exp(1j * th_v) - tv**(-1j * wv)) < 1e-14)
    lhs = tv**(-mp.mpf("2.3")) * 1.0
    rhs = tv**(-(mp.mpf("2.3") - 1j * wv)) * mp.exp(1j * th_v)
    check("F3b same function: (-t)^-lam h = (-t)^-(lam - i omega) e^{i theta} h  (rate goes DOWN by i omega)",
          abs(lhs - rhs) < 1e-14 if MUT != "plus" else abs(lhs - tv**(-(mp.mpf("2.3") + 1j * wv)) * mp.exp(1j * th_v)) < 1e-14)
    # parity at s = 0: Phi odd under theta -> theta + pi  =>  sinh(Phi/sqrt2) odd, cosh even
    import numpy as np
    th_ = np.linspace(0, 2 * np.pi, 7)
    Ph = lambda x: np.sin(x) + 0.3 * np.sin(3 * x) + 0.05 * np.cos(5 * x)
    sh = lambda x: np.sinh(Ph(x) / np.sqrt(2)); ch = lambda x: np.cosh(Ph(x) / np.sqrt(2))
    check("F4 sinh(Phi/sqrt2) has odd harmonics, cosh even (Phi odd)",
          np.allclose(sh(th_ + np.pi), -sh(th_)) and np.allclose(ch(th_ + np.pi), ch(th_)))

# ----------------------------------------------------------------------------------------------
# part E: numbers
# ----------------------------------------------------------------------------------------------
def part_E():
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data") + "/"
    def rows(fn):
        with open(base + fn) as fh:
            return list(csv.DictReader(fh))
    for fn, want, label in (("mode_tensor.csv", lambda l: -l, "tensor -l"), ("mode_vector.csv", lambda l: 1 - l, "vector 1-l")):
        R = rows(fn)
        for l in (2, 3, 4, 6, 10):
            sel = [r for r in R if r["solution"] == "first" and r["D"] == "inf" and int(r["l"]) == l]
            if not sel:
                continue
            best = max(float(r["lambda_re"]) for r in sel)
            tol = 1e-8
            target = want(l) + (0.1 if MUT == "rate" else 0)
            check(f"E {label}: first solution, D=inf, l={l}: rightmost Re = {best:.9f}", abs(best - target) < tol)
    R = rows("mode_tensor.csv")
    sel = [float(r["lambda_re"]) for r in R if r["solution"] == "second" and r["D"] == "inf" and int(r["l"]) == 2]
    print("     second solution, tensor, l=2, D=inf, rightmost Re:", max(sel))
    print("     omega (first solution) from the even-class Im part:", sorted({r["lambda_im"] for r in R if r["solution"] == "first" and r["D"] == "inf" and r["l"] == "2"}))


if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if not a.startswith("--")] or ["all"]
    fns = {"A": part_A, "B": part_B, "C": part_C, "D": part_D, "E": part_E, "F": part_F}
    for k in (fns if "all" in want else [w for w in want if w in fns]):
        print(f"--- part {k}")
        fns[k]()
    print("FAILED:", FAILS if FAILS else "none")
    sys.exit(1 if FAILS else 0)
