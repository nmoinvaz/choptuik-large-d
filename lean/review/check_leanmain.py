#!/usr/bin/env python3
"""Check of lean/DSS/MainEchoFree.lean (#1329, FORMAL.md rows 104 and 105), by sympy and mpmath. It shares only the statement
with the Lean: the equations of `EinsteinScalar` are compared with the covariant equations Ric = dphi dphi, box phi = 0 on
the metric ds^2 = -al^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2 written out for n = 2, 3, 4, and a solution made here from the
centre's series (own recursion) is run through them, with the drift of the file.

  1. cov:   the four equations imply every component of Ric - dphi dphi (n = 2, 3, 4 by brute-force curvature of the metric
            written out, and for a symbolic n by the warped-product formulas, which reproduce the brute-force Ricci tensors at
            n = 2, 3, 4), and each equation is a component of G - T (G_tt, G_rr), R_tr, box phi (exact factors).
  2. chain: E1-E4, M = 0 and the first integral K = const (in x) give the four equations in (t, r) (chain rule).
  3. sol:   a solution from the centre series (n = 5/2 and 3, a = 1/4, order 10) satisfies the four equations in (t, r) at
            sample points, with drift = sqrt(2 n) a > 0 and drift^2 = n (1 - n/(2N)) < n.
  4. wrong: the planted field (flat metric, phi = r) and the flat metric with phi = drift log(-t) fail the equations.

  python3 check_leanmain.py                    exit 0 when all pass
  python3 check_leanmain.py --mutate=NAME      exit 1; NAME in ra_sign ral_sign ta_factor wave_n fp delta kfac drift_sign
"""
import sys
import sympy as sp

t = sp.Symbol('t', negative=True)
r = sp.Symbol('r', positive=True)
x = sp.Symbol('x', positive=True)
MUT = None
for arg in sys.argv[1:]:
    if arg.startswith('--mutate='):
        MUT = arg.split('=', 1)[1]
FAILS = []


def report(label, ok):
    print(('ok   ' if ok else 'FAIL ') + label)
    if not ok:
        FAILS.append(label)


# --------------------------------------------------------------------------------------------- the four equations
def four(nn, a, al, ph):
    """The residuals (lhs - rhs) of the four equations of `EinsteinScalar` for a(t,r), al(t,r), ph(t,r)."""
    Phi = sp.diff(ph, r)
    Pi = a * sp.diff(ph, t) / al
    ra = a * (-(nn - 1) * (a ** 2 - 1) / (2 * r) + r * (Phi ** 2 + Pi ** 2) / (2 * nn))
    if MUT == 'ra_sign':
        ra = a * ((nn - 1) * (a ** 2 - 1) / (2 * r) + r * (Phi ** 2 + Pi ** 2) / (2 * nn))
    ral = al * ((nn - 1) * (a ** 2 - 1) / (2 * r) + r * (Phi ** 2 + Pi ** 2) / (2 * nn))
    if MUT == 'ral_sign':
        ral = al * (-(nn - 1) * (a ** 2 - 1) / (2 * r) + r * (Phi ** 2 + Pi ** 2) / (2 * nn))
    ta = r * a * sp.diff(ph, t) * sp.diff(ph, r) / nn
    if MUT == 'ta_factor':
        ta = 2 * ta
    e = nn + 1 if MUT == 'wave_n' else nn
    wave = sp.diff(a * sp.diff(ph, t) / al, t) - r ** (-e) * sp.diff(r ** e * al * sp.diff(ph, r) / a, r)
    return {'hamiltonian': sp.diff(a, r) - ra, 'slicing': sp.diff(al, r) - ral, 'momentum': sp.diff(a, t) - ta, 'wave': wave}


# --------------------------------------------------------------------------------------------- 1. covariant
def ricci_diag(X, g):
    D = len(X)
    ginv = [1 / gi for gi in g]
    Gam = [[[0] * D for _ in range(D)] for _ in range(D)]
    for l in range(D):
        for m in range(D):
            for k in range(D):
                v = 0
                if l == m:
                    v += sp.diff(g[l], X[k])
                if l == k:
                    v += sp.diff(g[l], X[m])
                if m == k:
                    v -= sp.diff(g[m], X[l])
                Gam[l][m][k] = sp.simplify(ginv[l] * v / 2)
    Ric = sp.zeros(D, D)
    for m in range(D):
        for k in range(m, D):
            s = 0
            for l in range(D):
                s += sp.diff(Gam[l][m][k], X[l]) - sp.diff(Gam[l][m][l], X[k])
                for q in range(D):
                    s += Gam[l][l][q] * Gam[q][m][k] - Gam[l][k][q] * Gam[q][m][l]
            Ric[m, k] = Ric[k, m] = s
    return Ric


def covariant(nn):
    a = sp.Function('a')(t, r)
    al = sp.Function('al')(t, r)
    ph = sp.Function('ph')(t, r)
    th = sp.symbols('th1:%d' % (nn + 1), real=True)
    X = [t, r] + list(th)
    g = [-al ** 2, a ** 2, r ** 2]
    for k in range(1, nn):
        g.append(r ** 2 * sp.prod([sp.sin(th[j]) ** 2 for j in range(k)]))
    Ric = ricci_diag(X, g)
    D = len(X)
    dph = [sp.diff(ph, y) for y in X]
    eqs = four(nn, a, al, ph)
    Ea, Eal, Et, Ew = eqs['hamiltonian'], eqs['slicing'], eqs['momentum'], eqs['wave']
    ph_tt = sp.solve(Ew, sp.diff(ph, t, 2))[0]
    rule_a_r = sp.diff(a, r) - Ea
    rule_al_r = sp.diff(al, r) - Eal
    rule_a_t = sp.diff(a, t) - Et

    def red(e):
        for _ in range(40):
            changed = False
            for d in sorted(e.atoms(sp.Derivative), key=lambda d: -d.derivative_count):
                cnt = dict(d.variable_count)
                i, j = cnt.get(t, 0), cnt.get(r, 0)
                new = None
                if d.expr == a:
                    base, rest = (rule_a_r, (i, j - 1)) if j > 0 else (rule_a_t, (i - 1, 0))
                    new = base
                    if rest[0]:
                        new = sp.diff(new, t, rest[0])
                    if rest[1]:
                        new = sp.diff(new, r, rest[1])
                elif d.expr == al and j > 0:
                    new = rule_al_r
                    if i:
                        new = sp.diff(new, t, i)
                    if j - 1:
                        new = sp.diff(new, r, j - 1)
                elif d.expr == ph and j == 0 and i == 2:
                    new = ph_tt
                if new is not None:
                    e = e.subs(d, new).doit()
                    changed = True
                    break
            if not changed:
                break
        return e

    for name, (i, j) in {'tt': (0, 0), 'tr': (0, 1), 'rr': (1, 1), 'angular': (2, 2)}.items():
        res = sp.simplify(red((Ric[i, j] - dph[i] * dph[j]).doit()))
        report(f'cov n={nn}: Ric_{name} - dphi dphi = 0 from the four equations', res == 0)
    # necessity: G - T has the four equations as components (exact factors)
    Rs = sum(Ric[i, i] / g[i] for i in range(D))
    dph2 = sum(dph[i] ** 2 / g[i] for i in range(D))
    H = [sp.simplify(Ric[i, i] / g[i] - Rs / 2 - (dph[i] ** 2 / g[i] - dph2 / 2)) for i in (0, 1)]
    sq = al * a * r ** nn
    box = sum(sp.diff(sq * sp.diff(ph, y) / g[i], y) for i, y in enumerate(X)) / sq
    report(f'cov n={nn}: G^t_t - T^t_t = -n/(r a^3) * hamiltonian', sp.simplify(H[0] + nn / (r * a ** 3) * Ea) == 0)
    report(f'cov n={nn}: G^r_r - T^r_r = n/(r a^2 al) * slicing', sp.simplify(H[1] - nn / (r * a ** 2 * al) * Eal) == 0)
    report(f'cov n={nn}: R_tr - phi_t phi_r = n/(r a) * momentum',
           sp.simplify(Ric[0, 1] - dph[0] * dph[1] - nn / (r * a) * Et) == 0)
    report(f'cov n={nn}: box phi = -wave/(a al)', sp.simplify(box + Ew / (a * al)) == 0)


def warped_ricci(nn, a, al):
    """Ricci of ds^2 = -al^2 dt^2 + a^2 dr^2 + r^2 dOmega_n (any n): R_ab = R2_ab - n Hess_ab(r)/r on (t, r) and
    R_ij = ((n - 1)(1 - |dr|^2) - r box2 r) gamma_ij on the unit sphere; returns R_tt, R_tr, R_rr and the coefficient of gamma_ij."""
    X = [t, r]
    g = sp.diag(-al ** 2, a ** 2)
    gi = g.inv()
    Gam = [[[sum(gi[l, q] * (sp.diff(g[q, m], X[k]) + sp.diff(g[q, k], X[m]) - sp.diff(g[m, k], X[q])) for q in range(2)) / 2
             for k in range(2)] for m in range(2)] for l in range(2)]
    def R2(m, k):
        s = 0
        for l in range(2):
            s += sp.diff(Gam[l][m][k], X[l]) - sp.diff(Gam[l][m][l], X[k])
            for q in range(2):
                s += Gam[l][l][q] * Gam[q][m][k] - Gam[l][k][q] * Gam[q][m][l]
        return s
    hess = lambda m, k: -Gam[1][m][k]
    Rab = {(m, k): R2(m, k) - nn * hess(m, k) / r for m in range(2) for k in range(2)}
    box = sum(gi[m, k] * hess(m, k) for m in range(2) for k in range(2))
    ang = (nn - 1) * (1 - gi[1, 1]) - r * box
    return Rab, ang


def covariant_general():
    """The reduction of cov(n), for a symbolic n, with the warped-product formulas; they reproduce the brute-force Ricci tensors."""
    nn = sp.Symbol('n', positive=True)
    a = sp.Function('a')(t, r)
    al = sp.Function('al')(t, r)
    ph = sp.Function('ph')(t, r)
    eqs = four(nn, a, al, ph)
    Ea, Eal, Et, Ew = eqs['hamiltonian'], eqs['slicing'], eqs['momentum'], eqs['wave']
    ph_tt = sp.solve(Ew, sp.diff(ph, t, 2))[0]
    rules = {'a_r': sp.diff(a, r) - Ea, 'al_r': sp.diff(al, r) - Eal, 'a_t': sp.diff(a, t) - Et}
    def red(e):
        for _ in range(40):
            changed = False
            for d in sorted(e.atoms(sp.Derivative), key=lambda d: -d.derivative_count):
                cnt = dict(d.variable_count)
                i, j = cnt.get(t, 0), cnt.get(r, 0)
                new = None
                if d.expr == a:
                    base, rest = (rules['a_r'], (i, j - 1)) if j > 0 else (rules['a_t'], (i - 1, 0))
                    new = base
                    if rest[0]:
                        new = sp.diff(new, t, rest[0])
                    if rest[1]:
                        new = sp.diff(new, r, rest[1])
                elif d.expr == al and j > 0:
                    new = rules['al_r']
                    if i:
                        new = sp.diff(new, t, i)
                    if j - 1:
                        new = sp.diff(new, r, j - 1)
                elif d.expr == ph and j == 0 and i == 2:
                    new = ph_tt
                if new is not None:
                    e = e.subs(d, new).doit()
                    changed = True
                    break
            if not changed:
                break
        return e
    Rab, ang = warped_ricci(nn, a, al)
    dt_, dr_ = sp.diff(ph, t), sp.diff(ph, r)
    comp = {'tt': Rab[(0, 0)] - dt_ * dt_, 'tr': Rab[(0, 1)] - dt_ * dr_, 'rr': Rab[(1, 1)] - dr_ * dr_, 'angular': ang}
    for name, e in comp.items():
        res = sp.simplify(red(e.doit()))
        report(f'cov symbolic n: Ric_{name} - dphi dphi = 0 from the four equations (warped-product formulas)', res == 0)
    # the warped formulas are the brute-force Ricci tensors at n = 2, 3, 4 (same metric, same fields)
    for n0 in (2, 3, 4):
        th = sp.symbols('th1:%d' % (n0 + 1), real=True)
        Xs = [t, r] + list(th)
        gg = [-al ** 2, a ** 2, r ** 2]
        for k in range(1, n0):
            gg.append(r ** 2 * sp.prod([sp.sin(th[j]) ** 2 for j in range(k)]))
        Ric = ricci_diag(Xs, gg)
        Rw, angw = warped_ricci(sp.Integer(n0), a, al)
        ok = all(sp.simplify(Ric[m, k] - Rw[(m, k)]) == 0 for m in range(2) for k in range(2))
        ok = ok and sp.simplify(Ric[2, 2] - angw) == 0
        report(f'cov symbolic n: the warped-product Ricci tensor is the brute-force one at n = {n0}', ok)


# --------------------------------------------------------------------------------------------- 2. chain rule
def chain(nn):
    b, c, p, m = [sp.Function(s)(x) for s in 'bcpm']
    Dr = lambda e: sp.diff(e, r) + sp.diff(e, x) / (-t)
    Dt = lambda e: sp.diff(e, t) + sp.diff(e, x) * x / (-t)
    G = (nn - 1) * c * (b - 1)
    rules = {sp.diff(c, x): G / x,
             sp.diff(b, x): (b * (p ** 2 + m ** 2) - (nn - 1) * b * (b - 1)) / x,
             sp.diff(p, x): (G * p - c * p + nn / 2 * c * (p + m)) / (x * (x - c)),
             sp.diff(m, x): (-G * m + c * m - nn / 2 * c * (p + m)) / (x * (x + c))}
    kf = sp.sqrt(nn / 2) * (1 if MUT != 'kfac' else 2)
    fp = kf * (p + m) / x * (2 if MUT == 'fp' else 1)
    delta = -kf * ((c - x) * p - (c + x) * m) / x * (-1 if MUT == 'delta' else 1)
    A = sp.sqrt(b)
    a_, al_ = A, A * c
    phr = fp / (-t)
    pht = delta / t + fp * x / (-t)
    E = four_x(nn, a_, al_, phr, pht, Dr, Dt)
    bsol = 1 + (p ** 2 + m ** 2 - c / x * (p ** 2 - m ** 2)) / (nn - 1)
    for name, e in E.items():
        for _ in range(3):
            e = e.subs(rules)
        e = e.subs(r, -t * x).subs(b, bsol)
        report(f'chain n={nn}: {name} in (t, r) from E1-E4, M = 0, K constant', sp.simplify(sp.together(e)) == 0)
    # K = c (p - m)/x - (p + m) is constant along E1-E4
    K = c * (p - m) / x - (p + m)
    dK = sp.diff(K, x)
    for _ in range(3):
        dK = dK.subs(rules)
    report(f'chain n={nn}: dK/dx = 0 along E1-E4', sp.simplify(sp.together(dK)) == 0)


def four_x(nn, a_, al_, phr, pht, Dr, Dt):
    """The same four equations, with phi_r and phi_t given as profiles (chain rule applied by hand)."""
    Phi, Pi = phr, a_ * pht / al_
    return {
        'hamiltonian': Dr(a_) - a_ * (-(nn - 1) * (a_ ** 2 - 1) / (2 * r) + r * (Phi ** 2 + Pi ** 2) / (2 * nn)),
        'slicing': Dr(al_) - al_ * ((nn - 1) * (a_ ** 2 - 1) / (2 * r) + r * (Phi ** 2 + Pi ** 2) / (2 * nn)),
        'momentum': Dt(a_) - r * a_ * pht * phr / nn,
        'wave': Dt(a_ * pht / al_) - r ** (-nn) * Dr(r ** nn * al_ * phr / a_)}


# --------------------------------------------------------------------------------------------- 3. a solution
def centre_series(nn, aa, order):
    """Taylor coefficients of b, c, p, m at x = 0 (b0 = c0 = 1, p1 = a, m1 = -a), solved order by order from E1-E4."""
    bs = sp.symbols('b0:%d' % (order + 1))
    cs = sp.symbols('c0:%d' % (order + 1))
    ps = sp.symbols('p0:%d' % (order + 1))
    ms = sp.symbols('m0:%d' % (order + 1))
    sub = {bs[0]: 1, cs[0]: 1, ps[0]: 0, ms[0]: 0, bs[1]: 0, cs[1]: 0, ps[1]: aa, ms[1]: -aa}
    poly = lambda co: sum(co[i] * x ** i for i in range(order + 1))
    b, c, p, m = poly(bs), poly(cs), poly(ps), poly(ms)
    G = (nn - 1) * c * (b - 1)
    E = [x * sp.diff(c, x) - G,
         x * sp.diff(b, x) - b * (p ** 2 + m ** 2) + (nn - 1) * b * (b - 1),
         x * (x - c) * sp.diff(p, x) - (G * p - c * p + nn / 2 * c * (p + m)),
         x * (x + c) * sp.diff(m, x) - (-G * m + c * m - nn / 2 * c * (p + m))]
    Ep = [sp.expand(e) for e in E]
    for j in range(2, order + 1):
        eqs = [sp.expand(e.subs(sub)).coeff(x, j) for e in Ep]
        unk = [bs[j], cs[j], ps[j], ms[j]]
        sol = sp.solve(eqs, unk, dict=True)
        assert len(sol) == 1, (j, sol)
        sub.update({u: sp.nsimplify(sol[0][u]) for u in unk})
    return [sp.expand(poly(co).subs(sub)) for co in (bs, cs, ps, ms)]


def solution(nn, aa, order=10, label=''):
    nnr, aar = sp.Rational(nn), sp.Rational(aa)
    b, c, p, m = centre_series(nnr, aar, order)
    N = nnr / (2 * (1 - 2 * aar ** 2))
    drift = sp.sqrt(2 * nnr) * aar
    if MUT == 'drift_sign':
        drift = -drift
    kf = -sp.sqrt(nnr / 2)
    fp = sp.expand(sp.cancel(kf * (p + m) / x))
    f = sp.integrate(fp, x)
    A = sp.sqrt(b)
    ex = r / (-t)
    a_ = A.subs(x, ex)
    al_ = (A * c).subs(x, ex)
    ph_ = drift * sp.log(-t) + f.subs(x, ex)
    res = four(nnr, a_, al_, ph_)
    pts = [(-1, sp.Rational(1, 25)), (-sp.Rational(3, 2), sp.Rational(2, 25)), (-2, sp.Rational(1, 20))]
    worst = 0
    for name, e in res.items():
        for (tv, rv) in pts:
            val = abs(sp.N(e.subs({t: tv, r: rv}), 30))
            worst = max(worst, val)
    report(f'sol n={nn} a={aa}: four equations at {len(pts)} points, worst residual {float(worst):.2e} < 1e-9', worst < 1e-9)
    report(f'sol n={nn} a={aa}: drift = sqrt(2n) a > 0 and drift^2 = n (1 - n/(2N)) < n',
           sp.simplify(drift ** 2 - nnr * (1 - nnr / (2 * N))) == 0 and drift > 0 and drift ** 2 < nnr)
    Kx = sp.Poly(sp.expand((c - x) * p - (c + x) * m), x)
    ok = all(Kx.coeff_monomial(x ** j) == (2 * aar if j == 1 else 0) for j in range(order + 1))
    report(f'sol n={nn} a={aa}: (c-x)p-(c+x)m = 2 a x through the order {order}', ok)


def wrong():
    for nn in (2, 3):
        res = four(sp.Integer(nn), sp.Integer(1) + 0 * t, sp.Integer(1) + 0 * t, r + 0 * t)
        report(f'wrong n={nn}: flat metric with phi = r fails the wave equation', sp.simplify(res['wave']) != 0)
        res = four(sp.Integer(nn), sp.Integer(1) + 0 * t, sp.Integer(1) + 0 * t, sp.Rational(1, 2) * sp.log(-t))
        report(f'wrong n={nn}: flat metric with phi = log(-t)/2 fails the momentum or the hamiltonian equation',
               sp.simplify(res['hamiltonian']) != 0 or sp.simplify(res['momentum']) != 0)
        res = four(sp.Integer(nn), sp.Integer(1) + 0 * t, sp.Integer(1) + 0 * t, sp.Integer(0) + 0 * t)
        report(f'wrong n={nn}: flat metric with phi = 0 solves all four', all(sp.simplify(v) == 0 for v in res.values()))


if __name__ == '__main__':
    if MUT in (None, 'ra_sign', 'ral_sign', 'ta_factor', 'wave_n'):
        for nn in (2, 3, 4):
            covariant(nn)
        covariant_general()
    if MUT in (None, 'ra_sign', 'ral_sign', 'ta_factor', 'wave_n', 'fp', 'delta', 'kfac'):
        chain(sp.Rational(5, 2))
    if MUT in (None, 'ra_sign', 'ral_sign', 'ta_factor', 'wave_n', 'drift_sign'):
        solution(sp.Rational(5, 2), sp.Rational(1, 4))
        solution(3, sp.Rational(1, 4))
    wrong()
    print('FAILED: ' + str(len(FAILS)) if FAILS else 'all checks passed')
    sys.exit(1 if FAILS else 0)
