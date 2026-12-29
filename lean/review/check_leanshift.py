#!/usr/bin/env python3
"""check_leanshift.py: the formulas of lean/DSS/ModeShift*.lean on an explicit series solution, with exact rationals
and no Lean (proof/A_all_modes_shift.md).

The background is the series in s of kappa and c with kappa(0, t) = 1/t, c(0, t) = 1, from c_s = sigma kappa^2 c,
kappa_s = D^2 kappa - sigma kappa^3, D = (1/c) d_t, sigma = 1/4. It scales exactly: kappa(mu^2 s, mu t) = kappa / mu.
The test field u has u(0, t) = t^-3 and u_s = D^2 u. The checks use only these series, not the jets of
solver/inner_conv/mode_shift_check.py.

    check_leanshift.py [--mutate=sign|gauge|coef|rate]   the Proposition (Lin) and the power of the pair (3 + 2)
    check_leanshift.py converse [--mutate=drift|metric]   the error equations, from a start that does not solve E = 0
    check_leanshift.py volterra [--mutate=weight|index]   the coefficient recursion of `Series.volterra` against the
                                                          exact solution of e^2 x' = M x + r (e = 2, M and r constant)
    check_leanshift.py ode0 [--mutate=sign]               the kernel psi of `ode0` (smooth functions of tau, sigma = s^2)
                                                          solves the pair at s = 0 for a generic phi
    check_leanshift.py back [--mutate=eps|weight|sign]    `Back.exists_of_data`: the recursion in z from phi_0 = cos tau,
                                                          a_0 = e^-tau (h = pi, eps = -1) solves phi_s = D^2 phi and
                                                          a_s = -sigma (a D phi)^2 a, and every coefficient has the
                                                          period (T phi_n = eps phi_n, l T a_n = a_n)
    check_leanshift.py conv [--mutate=Q]                  `coeff_bound`: the recursion with coefficients A q^i stays
                                                          under K Q^n, Q = max 1 (max q (3 c0 A)); the mutant drops 3 c0 A
    check_leanshift.py surj [--mutate=xi|nokappa|gauge|kernel|equiv]  (kernel plants a constant at level 0, ker xi_0)
                                                          `Phi_exists`, `Phi_unique`, `Phi_tri`, `Phi_S` at e = 0 on the
                                                          cos background of `back`: a planted u* gives p = Phi u* (with
                                                          a(0) = 0), and the level by level inversion of xi_n^2 recovers
                                                          u* from p alone; Phi (T u) = l^2 T (Phi u). e = 0 only: the
                                                          finite-e background has no stored series here.
    check_leanshift.py bg [--mutate=bgsE|bgdiag|bgmom|bgeps]  `exists_FBack` at e = 1/2 (e1 = 1, h = 1/2) from
                                                          phi_0 = cos tau, a_0 = e^-tau (h = pi, eps = -1): the level by
                                                          level recursion solves wave, ds a = -E a and metric, and the
                                                          momentum constraint, which is not imposed, holds too (orders
                                                          0..2); T phi_n = eps phi_n, l T a_n = a_n; kappa != 0
"""
import sys

import sympy as sp

mutate = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
assert mutate in (None, "sign", "gauge", "coef", "rate", "drift", "metric", "weight", "index", "Q", "eps", "xi", "nokappa", "kernel", "equiv", "bgsE", "bgdiag", "bgmom", "bgeps")
s, t = sp.symbols("s t"); N = 5; sg = sp.Rational(1, 4); lam = 3


def tr(e):
    e = sp.expand(e)
    return sum(e.coeff(s, n) * s ** n for n in range(N + 1))


def integ(e): return sum(sp.expand(e).coeff(s, n) * s ** (n + 1) / (n + 1) for n in range(N))


def inv(c):
    r = 1; x = 1 - c
    for _ in range(N): r = tr(1 + x * r)
    return r


def solve():
    kap, c = 1 / t, sp.Integer(1)
    for _ in range(N + 2):
        ci = inv(c); D = lambda e: tr(ci * sp.diff(e, t))
        kap, c = tr(1 / t + integ(D(D(kap)) - sg * kap ** 3)), tr(1 + integ(sg * kap ** 2 * c))
    return kap, c, inv(c)


kap, c, ci = solve(); D = lambda e: tr(ci * sp.diff(e, t)); ds = lambda e: sp.diff(e, s)
# the background's own equations hold to order N - 1
for what, e in (("kappa_s - (D^2 kappa - sigma kappa^3)", ds(kap) - D(D(kap)) + sg * kap ** 3), ("c_s - sigma kappa^2 c", ds(c) - sg * kap ** 2 * c)):
    for n in range(N): assert sp.simplify(sp.expand(e).coeff(s, n)) == 0, (what, n)


def cont(start, src):
    """x = start + int_0^s src(x) ds, by iteration"""
    x = start
    for _ in range(N + 2): x = tr(start + integ(src(x)))
    return x


def zero(e, what):
    bad = [n for n in range(N) if sp.simplify(sp.expand(e).coeff(s, n)) != 0]
    print(f"  [{'ok' if not bad else 'FAIL'}] {what}" + (f": orders {bad}" if bad else "")); return not bad


ok = True
if not any(m in sys.argv[1:] for m in ("converse", "volterra", "ode0", "conv", "back", "surj", "bg")):
    u = cont(t ** -lam, lambda u: D(D(u))); f = D(u)
    a0 = sp.integrate(-sg * sp.expand(kap.coeff(s, 0) * f.coeff(s, 0)), t)
    last = 0 if mutate == "gauge" else 1
    a = cont(a0, lambda a: sg * (kap ** 2 * a + kap * D(f) - last * f * D(kap)))
    p = (2 if mutate == "coef" else 1) * D(f) + kap * a; g = D(a) + (-sg if mutate == "sign" else sg) * kap * f
    dk = tr(D(p) - g * kap)
    ok &= zero(ds(p) - (D(dk) - g * D(kap)), "d_s dphi = D dkappa - g D kappa")
    ok &= zero(ds(g) - 2 * sg * kap * dk, "d_s g = 2 sigma kappa dkappa")
    ok &= zero(ds(u) - D(D(u)), "u_s = D^2 u")
    pw = lam + (1 if mutate == "rate" else 2)
    for nm, e in (("dphi", p), ("g", g)):
        bad = [n for n in range(N) if sp.simplify(sp.expand(e).coeff(s, n) * t ** (pw + 2 * n)).has(t)]
        print(f"  [{'ok' if not bad else 'FAIL'}] {nm} is homogeneous of degree -{pw}: the s^n coefficient is a multiple of t^-{pw}-2n" + (f", not at n = {bad}" if bad else ""))
        ok &= not bad
elif "ode0" in sys.argv[1:]:
    tau, A_, B_, sv = sp.symbols("tau A B s"); al = 1 + tau ** 2; ph = sp.Function("phi")(tau); k = sp.diff(ph, tau)
    Em, Ep = sp.exp(-sv * ph), sp.exp(sv * ph)
    f = (A_ * Em + B_ * Ep) / 2; a = sv * (A_ * Em + (1 if mutate == "sign" else -1) * B_ * Ep) / 2
    for nm, e in (("alpha (f' + k a) = 0", al * (sp.diff(f, tau) + k * a)), ("alpha (a' + sigma k f) = 0", al * (sp.diff(a, tau) + sv ** 2 * k * f))):
        z = sp.simplify(e) == 0
        print(f"  [{'ok' if z else 'FAIL'}] {nm}"); ok &= z
elif "back" in sys.argv[1:]:
    # E = e^{i tau}, X = e^{-tau}: every function here is a Laurent polynomial in E, X, so zero tests are exact
    E_, X_, z = sp.symbols("E X z"); Nz = 3; eps = 1 if mutate == "eps" else -1
    dtau = lambda x: sp.expand(sp.I * E_ * sp.diff(x, E_) - X_ * sp.diff(x, X_))
    ccf = lambda x, n: sp.expand(x).coeff(z, n)
    Tzf = lambda x: sp.expand(dtau(x) - 2 * z * sp.diff(x, z))
    wt = lambda n: (1 if mutate == "weight" else X_ ** -2) / (n + 1)
    ph0, a0 = (E_ + 1 / E_) / 2, X_
    ph, a = ph0, a0
    for _ in range(Nz + 1):
        r1 = sp.expand(a * Tzf(a * Tzf(ph))); r2 = sp.expand((1 if mutate == "sign" else -1) * sg * (a * Tzf(ph)) ** 2 * a)
        ph, a = (ph0 + sum(wt(n) * ccf(r1, n) * z ** (n + 1) for n in range(Nz)),
                 a0 + sum(wt(n) * ccf(r2, n) * z ** (n + 1) for n in range(Nz)))
    dsz = lambda x: sp.expand(X_ ** 2 * sp.diff(x, z))
    r1 = sp.expand(a * Tzf(a * Tzf(ph))); r2 = sp.expand(-sg * (a * Tzf(ph)) ** 2 * a)
    for nm, e in (("phi_s = D^2 phi", dsz(ph) - r1), ("a_s = -sigma (a D phi)^2 a", dsz(a) - r2)):
        bad = [n for n in range(Nz) if sp.expand(ccf(e, n)) != 0]
        print(f"  [{'ok' if not bad else 'FAIL'}] {nm}, orders 0..{Nz - 1}" + (f": fails at {bad}" if bad else "")); ok &= not bad
    # T x(tau) = x(tau + pi): E -> -E, X -> e^{-pi} X; l = e^{pi}
    Tsh = lambda x: sp.expand(x.subs({E_: -E_, X_: sp.exp(-sp.pi) * X_}, simultaneous=True))
    bp = [n for n in range(Nz + 1) if sp.expand(Tsh(ccf(ph, n)) - eps * ccf(ph, n)) != 0]
    ba = [n for n in range(Nz + 1) if sp.expand(sp.exp(sp.pi) * Tsh(ccf(a, n)) - ccf(a, n)) != 0]
    print(f"  [{'ok' if not bp else 'FAIL'}] T phi_n = eps phi_n, eps = {eps}" + (f": fails at {bp}" if bp else "")); ok &= not bp
    print(f"  [{'ok' if not ba else 'FAIL'}] l T a_n = a_n" + (f": fails at {ba}" if ba else "")); ok &= not ba
    nz = ccf(ph, 1) != 0 and ccf(a, 1) != 0
    print(f"  [{'ok' if nz else 'FAIL'}] phi and a depend on z (the background is not the trivial one)"); ok &= nz
elif "bg" in sys.argv[1:]:
    Ec, X_, z = sp.symbols("Ec X z"); Nz = 3; eps = 1 if mutate == "bgeps" else -1
    e0, h0, e10 = sp.Rational(1, 2), sp.Rational(1, 2), 1
    dtau = lambda x: sp.expand(sp.I * Ec * sp.diff(x, Ec) - X_ * sp.diff(x, X_))
    ccf = lambda x, n: sp.expand(x).coeff(z, n)
    trz = lambda x: sum(ccf(x, n) * z ** n for n in range(Nz + 1))
    Tzf = lambda x: sp.expand(dtau(x) - 2 * z * sp.diff(x, z))
    dsz = lambda x: sp.expand(X_ ** 2 * sp.diff(x, z))
    sE = z / X_ ** 2
    ph0, a0 = (Ec + 1 / Ec) / 2, X_
    ph, a, Em = ph0, a0, sp.Integer(0)
    d1 = 2 if mutate == "bgdiag" else 1 + e0
    for _ in range(Nz + 2):
        kp, zt = sp.expand(a * Tzf(ph)), dsz(ph)
        r1 = sp.expand(a * Tzf(a * Tzf(ph)) - (0 if mutate == "bgsE" else 2 * e0) * sE * Em * zt)
        ph_n = ph0 + sum(ccf(r1, n) / (X_ ** 2 * (n + 1) * (d1 + 2 * e0 * n)) * z ** (n + 1) for n in range(Nz))
        a_n = a0 + sum(-ccf(Em * a, n) / (X_ ** 2 * (n + 1)) * z ** (n + 1) for n in range(Nz))
        kp, zt = sp.expand(a_n * Tzf(ph_n)), dsz(ph_n)
        S = kp ** 2 + 2 * e0 * sE * zt ** 2
        rhs = sp.expand(h0 * S + 2 * e10 * sE * Em * (h0 * S - Em))
        Em_n = sum(ccf(rhs, n) / (1 + 2 * e10 * (n + 1)) * z ** n for n in range(Nz + 1))
        ph, a, Em = trz(ph_n), trz(a_n), trz(Em_n)
    kp, zt = sp.expand(a * Tzf(ph)), dsz(ph)
    S = kp ** 2 + 2 * e0 * sE * zt ** 2
    mom_c = (1 + e0 if mutate == "bgmom" else 1 - e0)
    res = (("wave", a * Tzf(a * Tzf(ph)) - ((1 + e0) * zt + 2 * e0 * sE * dsz(zt) + 2 * e0 * sE * Em * zt)),
           ("comm ds a = -E a", dsz(a) + Em * a),
           ("metric", Em + 2 * e10 * (Em + sE * dsz(Em)) - h0 * S - 2 * e10 * sE * Em * (h0 * S - Em)),
           ("mom D E = kappa zeta (1 - e + 2 e s E)", a * Tzf(Em) - kp * zt * (mom_c + 2 * e0 * sE * Em)))
    for nm, e in res:
        bad = [n for n in range(Nz) if sp.expand(ccf(sp.expand(e), n)) != 0]
        print(f"  [{'ok' if not bad else 'FAIL'}] {nm}, orders 0..{Nz - 1}" + (f": fails at {bad}" if bad else "")); ok &= not bad
    Tsh = lambda x: sp.expand(x.subs({Ec: -Ec, X_: sp.exp(-sp.pi) * X_}, simultaneous=True))
    bp = [n for n in range(Nz + 1) if sp.expand(Tsh(ccf(ph, n)) - eps * ccf(ph, n)) != 0]
    ba = [n for n in range(Nz + 1) if sp.expand(sp.exp(sp.pi) * Tsh(ccf(a, n)) - ccf(a, n)) != 0]
    print(f"  [{'ok' if not bp else 'FAIL'}] T phi_n = eps phi_n, eps = {eps}" + (f": fails at {bp}" if bp else "")); ok &= not bp
    print(f"  [{'ok' if not ba else 'FAIL'}] l T a_n = a_n" + (f": fails at {ba}" if ba else "")); ok &= not ba
    nz = all(ccf(x, 1) != 0 for x in (ph, a, Em)) and ccf(kp, 0) != 0
    print(f"  [{'ok' if nz else 'FAIL'}] phi, a, E depend on z and kappa(0) != 0 (the background is not the trivial one)"); ok &= nz
elif "surj" in sys.argv[1:]:
    E_, X_, z = sp.symbols("E X z"); Nz = 4; NL = 3
    dtau = lambda x: sp.expand(sp.I * E_ * sp.diff(x, E_) - X_ * sp.diff(x, X_))
    ccf = lambda x, n: sp.expand(x).coeff(z, n)
    trz = lambda x: sum(ccf(x, n) * z ** n for n in range(Nz))
    Tzf = lambda x: sp.expand(dtau(x) - 2 * z * sp.diff(x, z))
    ph0, a0 = (E_ + 1 / E_) / 2, X_
    ph, ab = ph0, a0
    for _ in range(Nz + 1):
        r1 = sp.expand(ab * Tzf(ab * Tzf(ph))); r2 = sp.expand(-sg * (ab * Tzf(ph)) ** 2 * ab)
        ph, ab = (ph0 + sum(X_ ** -2 / (n + 1) * ccf(r1, n) * z ** (n + 1) for n in range(Nz - 1)),
                  a0 + sum(X_ ** -2 / (n + 1) * ccf(r2, n) * z ** (n + 1) for n in range(Nz - 1)))
    Db = lambda x: trz(sp.expand(ab * Tzf(x)))
    kp = Db(ph)

    def amap(u, a_start=0):
        """the a of the momentum map: a_s = sigma (kappa^2 a + kappa D^2 u - D u D kappa), a(0) = a_start"""
        f = Db(u); rhs0 = sp.expand(kp * Db(f) - f * Db(kp)); a = a_start
        for n in range(NL):
            rn = ccf(sp.expand(sg * (kp ** 2 * a) + sg * rhs0), n)
            a = a + X_ ** -2 / (n + 1) * rn * z ** (n + 1)
        return trz(sp.expand(a))

    def Phi(u, a_start=0): return trz(sp.expand(Db(Db(u)) + kp * amap(u, a_start)))

    def inv_xi(y, n):
        """xi_n^-1 on Laurent polynomials, xi_n x = X (d_tau x - 2 n x); None when a monomial is in the kernel"""
        m = n + 1 if mutate == "xi" else n
        out = 0
        for tm in sp.Add.make_args(sp.expand(y)):
            if tm == 0: continue
            cst, mon = tm.as_independent(E_, X_); pw = mon.as_powers_dict()
            k, j = pw.get(E_, 0), pw.get(X_, 0)
            den = sp.I * k - (j - 1) - 2 * m
            if sp.simplify(den) == 0: return None
            out += cst * E_ ** k * X_ ** (j - 1) / den
        return sp.expand(out)

    ustar = sum(E_ ** (n + 1) * X_ ** (n + 1) * (1 + X_) * z ** n for n in range(NL))
    if mutate == "kernel": ustar = ustar + 1
    a_pl = X_ if mutate == "gauge" else 0
    p = Phi(ustar, a_pl)
    pk = sp.expand(sum(ccf(kp * amap(ustar, a_pl), n) * z ** n for n in range(NL)))
    nzk = any(ccf(pk, n) != 0 for n in range(1, NL))
    print(f"  [{'ok' if nzk else 'FAIL'}] kappa a contributes below the top level (the map is not just D^2)"); ok &= nzk
    u = 0; sing = None
    for n in range(NL):
        d = sp.expand(ccf(p, n) - ccf(Phi(u) if mutate != "nokappa" else Db(Db(u)), n))
        x = inv_xi(d, n)
        x = None if x is None else inv_xi(x, n)
        if x is None: sing = n; break
        u = u + x * z ** n
    if sing is not None:
        print(f"  [FAIL] level {sing}: xi_n^2 is singular on the planted data (kernel monomial)"); ok = False
    else:
        bad = [n for n in range(NL) if sp.expand(ccf(u, n) - ccf(ustar, n)) != 0]
        print(f"  [{'ok' if not bad else 'FAIL'}] the inversion of p = Phi u* recovers u*, levels 0..{NL - 1}" + (f": fails at {bad}" if bad else "")); ok &= not bad
        bad = [n for n in range(NL) if sp.expand(ccf(Phi(u, 0), n) - ccf(p, n)) != 0] if mutate != "gauge" else []
        print(f"  [{'ok' if not bad else 'FAIL'}] Phi of the recovered u is p, levels 0..{NL - 1}" + (f": fails at {bad}" if bad else "")); ok &= not bad
    for n in range(NL):
        w = E_ ** (n + 1) * X_ ** 2
        xi = lambda y: X_ * (dtau(y) - 2 * n * y)
        lo = ccf(Phi(w * z ** n), n); ex = sp.expand(xi(xi(w)))
        bad = sp.expand(lo - ex) != 0
        print(f"  [{'ok' if not bad else 'FAIL'}] level {n}: the lowest coefficient of Phi(z^n w) is xi_n(xi_n(w))"); ok &= not bad
    # T x(tau) = x(tau + pi): E -> -E, X -> e^-pi X; l = e^pi, eps = -1
    Tsh = lambda x: sp.expand(x.subs({E_: -E_, X_: sp.exp(-sp.pi) * X_}, simultaneous=True))
    lp = sp.exp(sp.pi) ** (1 if mutate == "equiv" else 2)
    uu = sum(E_ ** (n + 1) * X_ ** (n + 2) * z ** n for n in range(NL))
    bad = [n for n in range(NL) if sp.simplify(ccf(Phi(Tsh(uu)), n) - lp * Tsh(ccf(Phi(uu), n))) != 0]
    print(f"  [{'ok' if not bad else 'FAIL'}] Phi (T u) = l^2 T (Phi u), levels 0..{NL - 1}" + (f": fails at {bad}" if bad else "")); ok &= not bad
elif "conv" in sys.argv[1:]:
    from fractions import Fraction as Fr
    A0, q, K, c0 = Fr(10), Fr(2), Fr(1), Fr(1)
    Q = max(Fr(1), q) if mutate == "Q" else max(Fr(1), q, 3 * c0 * A0)
    # worst case: every coefficient of M and r is exactly A q^i, e = 1, so w_n = 1 / (n + 1)
    mc = lambda i: A0 * q ** i
    X, Y = [K], [K]
    for n in range(60):
        sx = sum(mc(i) * X[n - i] + mc(i) * Y[n - i] for i in range(n + 1)) + mc(n)
        X.append(sx / (n + 1)); Y.append(sx / (n + 1))
    bad = [n for n in range(61) if X[n] > K * Q ** n]
    print(f"  [{'ok' if not bad else 'FAIL'}] every coefficient of the recursion is at most K Q^n, Q = {Q}" + (f", not at n = {bad[:5]}" if bad else ""))
    ok &= not bad
elif "volterra" in sys.argv[1:]:
    from fractions import Fraction as Fr
    e2 = Fr(4); M = [[Fr(1), Fr(2)], [Fr(-3), Fr(5, 2)]]; r = [Fr(1, 3), Fr(-2)]; x0 = [Fr(1), Fr(-1, 2)]
    # the recursion of the Lean proof: x_{n+1} = e^-2 / (n + 1) * (M x_n + r_n), r a constant series (r_n = 0 for n > 0)
    xs = [x0]
    for n in range(N + 3):
        rn = r if n == 0 else [Fr(0), Fr(0)]
        w = (Fr(1) if mutate == "weight" else 1 / e2) / (n + (2 if mutate == "index" else 1))
        xs.append([w * (M[i][0] * xs[n][0] + M[i][1] * xs[n][1] + rn[i]) for i in range(2)])
    # exact: x(X) = exp(M X / e^2) (x0 + M^-1 r) - M^-1 r, with exp summed as a series of exact matrices
    Mm = sp.Matrix(M); Ms = Mm / 4; rv = sp.Matrix(r); v0 = sp.Matrix(x0); Minv_r = Mm.inv() * rv
    for i in range(2):
        co = [((Ms ** n / sp.factorial(n)) * (v0 + Minv_r))[i] - (Minv_r[i] if n == 0 else 0) for n in range(N + 3)]
        bad = [n for n in range(N + 3) if co[n] != sp.Rational(Fr(xs[n][i]).numerator, Fr(xs[n][i]).denominator)]
        print(f"  [{'ok' if not bad else 'FAIL'}] component {i}: the recursion's coefficients are those of the exact solution" + (f", not at n = {bad}" if bad else ""))
        ok &= not bad
else:
    u = cont(t ** -lam, lambda u: D(D(u))); f = D(u)
    a0 = sp.integrate(-sg * sp.expand(kap.coeff(s, 0) * f.coeff(s, 0)), t)
    a = cont(a0, lambda a: sg * (kap ** 2 * a + kap * D(f) - f * D(kap)))
    p = D(f) + kap * a; g = D(a) + sg * kap * f
    if mutate == "metric": g = g + s
    dk = tr(D(p) - g * kap)
    # start of (f, a) at s = 0 off the solution: f0 + t^-2, a0 - t^-1, so that E is not 0
    F0 = f.coeff(s, 0) + t ** -2; A0 = a.coeff(s, 0) - 1 / t
    F, A = F0, A0
    for _ in range(N + 3):
        F, A = (tr(F0 + integ(dk - A * D(kap) * (0 if mutate == "drift" else 1))), tr(A0 + integ(sg * (kap * p - F * D(kap)))))
    E1 = D(F) + kap * A - p; E2 = D(A) + sg * kap * F - g
    ok &= zero(ds(E1) + sg * kap ** 2 * E1 + D(kap) * E2, "d_s E1 = -sigma kappa^2 E1 - D kappa E2")
    ok &= zero(ds(E2) + sg * kap ** 2 * E2 + sg * D(kap) * E1, "d_s E2 = -sigma kappa^2 E2 - sigma D kappa E1")
    nz = sp.expand(E1).coeff(s, 0) != 0 or sp.expand(E2).coeff(s, 0) != 0
    print(f"  [{'ok' if nz else 'FAIL'}] the start has E != 0 (so the equations are not vacuous)"); ok &= nz
print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
