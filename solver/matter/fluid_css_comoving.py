"""A second derivation of the linear modes of the self-similar perfect fluid p = k rho, in a different gauge and different variables.

Shares no code with fluid_css.py (brute, similarity, claimed), fluid_css_modes.py or struct_common.py: the Einstein tensor, the stress
tensor, the divergence, the self-similar reduction, the linearization and the collocation are written here.  The only thing read from the
earlier steps is the stored background (fluid_css_modes.build / Background: w, V, z, q and their l-derivatives at x).

Gauge.  Comoving coordinates (t, y): the fluid is at rest, ds^2 = -N^2 dt^2 + L^2 dy^2 + R^2 dOmega^2, N, L, R, rho functions of (t, y)
(R, the areal radius, is a field).  Remaining coordinate freedom: t -> g(t) and y -> f(y).  It is used up by
    n R^2 L = y^2   (n = rho^(1/(1+k)) the rest-mass density of a barotropic fluid: y^3 is the rest mass inside, up to 4 pi / 3)
    N(t, 0) = 1     (t is the proper time of the centre)
so the only gauge mode left is the translation of t (kappa = 1).  Variables: R, rho, U = D_t R = R_t / N, the Misner-Sharp mass m, N.

Equations used (D1 of fluid_css_comoving_check.py shows in sympy that each is, with coefficients free of second derivatives, a combination
of the residuals of G_ab = 8 pi T_ab and div T = 0, and that G_tt, G_ty, G_yy follow from them where R_y != 0; Gamma = R_y / L):
    e1  R_t - N U = 0                                            (definition of U)
    e2  Gamma^2 - (1 + U^2 - 2 m / R) = 0                       (definition of m)
    e3  m_y - 4 pi R^2 rho R_y = 0                              (a combination of G_tt and G_ty)
    e4  N_y / N + p_y / (rho + p) = 0                           (div T, y)
    e5  U_t + N [Gamma p_y / (L (rho + p)) + m / R^2 + 4 pi R p] = 0   (G_yy with e4)
    e6  m_t + 4 pi R^2 p R_t = 0                                (a combination of G_ty and G_yy: redundant, the residual that is checked)
    e7  rho_t + (rho + p)(L_t / L + 2 R_t / R) = 0              (div T, t: an identity in this gauge)

Self-similar reduction.  s = -t, tau = -ln s, x = y s^(-gamma) with gamma = (1 + 3k) / (3 (1 + k)),
    R = s x r,  m = s x^3 mu,  rho = P / s^2,  U = x u,  N = nu,  L = s^(1-gamma) / (P^(1/(1+k)) r^2)
(r, mu, P, u, nu functions of (tau, x)); perturbation f = f0(x) + eps e^(kappa tau) f1(x).

Numerics.  The background comes from the stored solution (polar-areal w, V, z, q): the comoving time is t_c = t h(x) with
d ln h / d ln x = z V / (1 + z V), the label x_c from the rest mass between slices (a quadrature), the other fields in closed form
(_conversion_exprs).  The five equations e1..e5 (rows scaled to be regular at the centre) are collocated on Chebyshev nodes in x with
x_c-derivatives (1 / J) d/dx, unknown (r1, mu1, P1, u1, nu1); the pencil M0 y = kappa M1 y is solved by QZ.  At the centre node nu1 = 0
replaces e4, every background derivative is 0 (even functions) and the term P1' / x of e5 is the second derivative.
"""
import sympy as sp

kk = sp.Symbol('k', positive=True)
GAM = (1 + 3 * kk) / (3 * (1 + kk))
PI = sp.pi


# ------------------------------------------------------------------------------------------ Einstein tensor, T, divergence
def comoving_tensors():
    """G_ab - 8 pi T_ab (tt, ty, yy, thth), the divergence of T (t and y components) and the divergence of G (y), for generic
    N, L, R, rho of (t, y).  Own Christoffel symbols, Riemann tensor, Ricci tensor."""
    t, y, th, ph = sp.symbols('t y theta phi', real=True)
    X = [t, y, th, ph]
    N, L, R, rho = [sp.Function(n)(t, y) for n in ('N', 'L', 'R', 'rho')]
    p = kk * rho
    g = sp.diag(-N ** 2, L ** 2, R ** 2, R ** 2 * sp.sin(th) ** 2)
    gi = g.inv()
    Ga = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                            for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]

    def Riem(a, b, c, d):
        e = sp.diff(Ga[a][b][d], X[c]) - sp.diff(Ga[a][b][c], X[d])
        return e + sum(Ga[a][c][f] * Ga[f][b][d] - Ga[a][d][f] * Ga[f][b][c] for f in range(4))
    Ric = sp.Matrix(4, 4, lambda b, d: sp.simplify(sum(Riem(a, b, a, d) for a in range(4))))
    Rs = sp.simplify(sum(gi[a, a] * Ric[a, a] for a in range(4)))
    G = sp.simplify(Ric - Rs * g / 2)
    u_dn = [-N, 0, 0, 0]                               # u_a for u^a = (1/N, 0, 0, 0)
    T = sp.Matrix(4, 4, lambda a, b: (rho + p) * u_dn[a] * u_dn[b] + p * g[a, b])
    Tup = gi * T * gi

    def div(Mup, b):
        sq = N * L * R ** 2 * sp.sin(th)
        e = sum(sp.diff(sq * Mup[a, b], X[a]) for a in range(4)) / sq
        return e + sum(Ga[b][a][c] * Mup[a, c] for a in range(4) for c in range(4))
    E = G - 8 * PI * T
    Eup = gi * E * gi
    # coefficient of the theta-theta residual in div(E)^y for an arbitrary symmetric E (E^tt, E^ty, E^yy, E^thth = E^phph sin^2 theta free)
    et, ety, eyy, eth = [sp.Function(n)(t, y) for n in ('Ett_', 'Ety_', 'Eyy_', 'Eth_')]
    Eg = sp.Matrix([[et, ety, 0, 0], [ety, eyy, 0, 0], [0, 0, eth, 0], [0, 0, 0, eth / sp.sin(th) ** 2]])
    dEy = sp.simplify(div(Eg, 1))
    theta_coeff = sp.simplify(sp.diff(dEy, eth))
    out = dict(t=t, y=y, N=N, L=L, R=R, rho=rho, p=p, G=G, E=E, theta_coeff=theta_coeff,
               Ett=sp.simplify(E[0, 0]), Ety=sp.simplify(E[0, 1]), Eyy=sp.simplify(E[1, 1]), Eth=sp.simplify(E[2, 2]),
               Ft=sp.simplify(div(Tup, 0)), Fy=sp.simplify(div(Tup, 1)),
               bianchi_y=sp.simplify(div(gi * G * gi, 1)))
    return out


def ms_residuals(tt, mutate=None):
    """e1..e7 of the module docstring written with the definitions U = R_t/N, Gamma = R_y/L, m = R (1 + U^2 - Gamma^2) / 2
    (so e1 and e2 hold identically); returns a dict of sympy expressions of the jets of N, L, R, rho."""
    t, y, N, L, R, rho, p = tt['t'], tt['y'], tt['N'], tt['L'], tt['R'], tt['rho'], tt['p']
    U = sp.diff(R, t) / N
    Gm = sp.diff(R, y) / L
    m = R * (1 + U ** 2 - Gm ** 2) / 2
    s3 = {'e3': 1, 'e4': 1, 'e5': 1, 'e6': 1}
    if mutate:
        if mutate not in ('e3sign', 'e4sign', 'e5sign', 'e6sign', 'e5factor'):
            raise SystemExit('unknown mutation ' + mutate)
    c3 = -1 if mutate == 'e3sign' else 1
    c4 = -1 if mutate == 'e4sign' else 1
    c5 = -1 if mutate == 'e5sign' else 1
    c6 = -1 if mutate == 'e6sign' else 1
    cf = 2 if mutate == 'e5factor' else 1
    e3 = sp.diff(m, y) - c3 * 4 * PI * R ** 2 * rho * sp.diff(R, y)
    e4 = sp.diff(N, y) / N + c4 * sp.diff(p, y) / (rho + p)
    e5 = sp.diff(U, t) + N * (c5 * Gm * sp.diff(p, y) / (L * (rho + p)) + m / R ** 2 + cf * 4 * PI * R * p)
    e6 = sp.diff(m, t) + c6 * 4 * PI * R ** 2 * p * sp.diff(R, t)
    e7 = sp.diff(rho, t) + (rho + p) * (sp.diff(L, t) / L + 2 * sp.diff(R, t) / R)
    return dict(U=U, Gamma=Gm, m=m, e3=e3, e4=e4, e5=e5, e6=e6, e7=e7)


# ------------------------------------------------------------------------------------------ self-similar reduction
def equations(mutate=None):
    """e3, e4, e5, e6 (and e1, e2, e7) in the self-similar variables, as sympy expressions of
    (s, tau, x) and functions r, mu, P, u, nu of (tau, x).  Returns a dict with the symbols and the expressions
    (each already divided by its power of s)."""
    s, tau, x = sp.symbols('s tau x', positive=True)
    fn = {n: sp.Function(n, positive=(n in ('r', 'P', 'nu')))(tau, x) for n in ('r', 'mu', 'P', 'u', 'nu')}
    gam = GAM
    n_exp = 1 / (1 + kk)
    R = s * x * fn['r']
    m = s * x ** 3 * fn['mu']
    rho = fn['P'] / s ** 2
    U = x * fn['u']
    N = fn['nu']
    L = s ** (1 - gam) / (fn['P'] ** n_exp * fn['r'] ** 2)
    p = kk * rho

    def d_s(E):       # d/ds at fixed y: (s, tau, x) explicit, tau = -ln s, x = y s^(-gam)
        return sp.diff(E, s) - sp.diff(E, tau) / s - gam * x * sp.diff(E, x) / s

    def Dt(E):
        return -d_s(E)

    def Dy(E):
        return s ** (-gam) * sp.diff(E, x)
    Gm = Dy(R) / L
    c = {'e3sign': (-1, 1, 1, 1, 1), 'e4sign': (1, -1, 1, 1, 1), 'e5sign': (1, 1, -1, 1, 1), 'e6sign': (1, 1, 1, -1, 1),
         'e5factor': (1, 1, 1, 1, 2), None: (1, 1, 1, 1, 1)}[mutate]
    e1 = Dt(R) - N * U
    e2 = Gm ** 2 - (1 + U ** 2 - 2 * m / R)
    e3 = Dy(m) - c[0] * 4 * PI * R ** 2 * rho * Dy(R)
    e4 = Dy(N) / N + c[1] * Dy(p) / (rho + p)
    e5 = Dt(U) + N * (c[2] * Gm * Dy(p) / (L * (rho + p)) + m / R ** 2 + c[4] * 4 * PI * R * p)
    e6 = Dt(m) + c[3] * 4 * PI * R ** 2 * p * Dt(R)
    # n R^2 L = y^2 is built in; e7 is rho_t + (rho + p)(L_t/L + 2 R_t/R) and vanishes identically
    e7 = Dt(rho) + (rho + p) * (Dt(L) / L + 2 * Dt(R) / R)
    out = dict(s=s, tau=tau, x=x, fn=fn)
    # weights: e1 ~ s^0, e2 ~ s^0, e3 ~ s^(1-gam) ... divide by the s power so that s drops out
    for name, e, w in (('e1', e1, 0), ('e2', e2, 0), ('e3', e3, 1 - gam), ('e4', e4, -gam), ('e5', e5, -1), ('e6', e6, 0),
                       ('e7', e7, -3)):
        e = sp.simplify(sp.powsimp(sp.expand_power_base(e * s ** (-w), force=True), force=True))
        out[name] = e
    return out


def check_s_free(eqs):
    """Each equation must not depend on s after the division (self-similarity of the ansatz)."""
    s = eqs['s']
    bad = []
    for n in ('e1', 'e2', 'e3', 'e4', 'e5', 'e6', 'e7'):
        if sp.simplify(sp.diff(eqs[n], s)) != 0:
            bad.append(n)
    return bad


# ------------------------------------------------------------------------------------------ linearization
ROWS = ('e1', 'e2', 'e3', 'e4', 'e5')
SCALE = {'e1': 1, 'e2': 0, 'e3': 2, 'e4': 0, 'e5': 1, 'e6': 3}     # power of x divided out of each row (regular at the centre)
FIELDS = ('r', 'mu', 'P', 'u', 'nu')
_cache = {}


def linearize(mutate=None):
    """Background residuals and linear mode coefficients.  Returns a dict with sympy expressions in the symbols
    x, k, f0 (value) and d f0 (x-derivative) of the background and f1, df1 of the mode, for f in FIELDS:
       bg[row]   = residual of the background equation (eps^0),
       A, B, C   = 5 x 5 matrices (rows e1..e5): the linear equation is  A.df1 + B.f1 + kappa C.f1 = 0."""
    key = ('lin', mutate)
    if key in _cache:
        return _cache[key]
    eq = equations(mutate)
    tau, x = eq['tau'], eq['x']
    eps, kap = sp.symbols('eps kappa')
    f0 = {n: sp.Function(n + '0', positive=(n in ('r', 'P', 'nu')))(x) for n in FIELDS}
    f1 = {n: sp.Function(n + '1')(x) for n in FIELDS}
    sub = {eq['fn'][n]: f0[n] + eps * sp.exp(kap * tau) * f1[n] for n in FIELDS}
    S0 = {n: sp.Symbol(n + '0') for n in FIELDS}
    dS0 = {n: sp.Symbol('d' + n + '0') for n in FIELDS}
    S1 = {n: sp.Symbol(n + '1') for n in FIELDS}
    dS1 = {n: sp.Symbol('d' + n + '1') for n in FIELDS}
    back = {}
    for n in FIELDS:
        back[sp.Derivative(f0[n], x)] = dS0[n]
        back[sp.Derivative(f1[n], x)] = dS1[n]
    plain = {f0[n]: S0[n] for n in FIELDS}
    plain.update({f1[n]: S1[n] for n in FIELDS})
    bg, lin = {}, {}
    for row in ROWS + ('e6',):
        e = eq[row].subs(sub).doit() / x ** SCALE[row]
        e0 = e.subs(eps, 0)
        e1 = sp.diff(e, eps).subs(eps, 0) / sp.exp(kap * tau)
        e1 = sp.simplify(e1)
        e0 = sp.simplify(e0)
        bg[row] = e0.subs(back).subs(plain)
        lin[row] = e1.subs(back).subs(plain)
        assert not lin[row].has(tau), row
    A = sp.Matrix([[sp.diff(lin[r], dS1[n]) for n in FIELDS] for r in ROWS])
    B0 = sp.Matrix([[sp.diff(lin[r], S1[n]).subs(kap, 0) for n in FIELDS] for r in ROWS])
    C = sp.Matrix([[sp.diff(lin[r], kap, S1[n]) if False else sp.diff(sp.diff(lin[r], S1[n]), kap) for n in FIELDS] for r in ROWS])
    # the linear part must be linear in kappa: check by the second derivative
    for r in ROWS:
        assert sp.simplify(sp.diff(lin[r], kap, 2)) == 0
    c6 = [sp.diff(lin['e6'], dS1[n]) for n in FIELDS], [sp.diff(lin['e6'], S1[n]).subs(kap, 0) for n in FIELDS], \
        [sp.diff(sp.diff(lin['e6'], S1[n]), kap) for n in FIELDS]
    out = dict(x=x, kap=kap, S0=S0, dS0=dS0, S1=S1, dS1=dS1, bg=bg, lin=lin, A=A, B=B0, C=C, e6=c6)
    _cache[key] = out
    return out


def lambdified(mutate=None):
    """Numerical functions of (x, k, f0 (5 values), df0 (5 values, with dP0 replaced by QP = dP0 / x)):
       bgres  -> the residuals of e1..e5, e6 of the background,
       coef   -> (A, B, C, e6 row a, b, c, A4P) as numpy arrays, with A[e5, P1'] taken out into A4P = x A[e5, P1'] (the equation e5
                 holds p_y / x, and P1' / x is the second derivative at the centre),
       qp0    -> QP at the centre from e5 at x = 0 (second derivative of the background density; no cancellation)."""
    key = ('lam', mutate)
    if key in _cache:
        return _cache[key]
    import numpy as np
    d = linearize(mutate)
    x = d['x']
    QP = sp.Symbol('QP')
    toQ = {d['dS0']['P']: x * QP}
    args = [x, kk] + [d['S0'][n] for n in FIELDS] + [QP if n == 'P' else d['dS0'][n] for n in FIELDS]

    def red(e):
        return sp.simplify(e.subs(toQ))
    bgx = [red(d['bg'][r]) for r in ROWS + ('e6',)]
    A = d['A'].subs(toQ).applyfunc(sp.simplify)
    A4P = sp.simplify(x * A[4, 2])
    A[4, 2] = 0
    B = d['B'].subs(toQ).applyfunc(sp.simplify)
    C = d['C'].subs(toQ).applyfunc(sp.simplify)
    e6 = [sp.Matrix([[sp.simplify(v.subs(toQ)) for v in row]]) for row in d['e6']]
    fbg = sp.lambdify(args, bgx, 'numpy')
    # size of the terms of each background equation: sum_j |d e / d v_j * v_j| over the 5 values and 5 derivatives (a scale for relative residuals)
    vs = args[2:]
    bgsize = [sum(sp.Abs(sp.diff(e, v) * v) for v in vs) for e in bgx]
    fsz = sp.lambdify(args, bgsize, 'numpy')
    fco = sp.lambdify(args, [A, B, C] + e6 + [A4P], 'numpy')
    e5at0 = sp.simplify(bgx[4].subs(x, 0).subs({d['dS0'][n]: 0 for n in FIELDS if n != 'P'}))
    qsol = sp.solve(e5at0, QP)
    assert len(qsol) == 1, qsol
    fq = sp.lambdify([kk] + [d['S0'][n] for n in FIELDS], qsol[0], 'numpy')

    def bgres(*a, size=False):
        if size:
            return np.array([float(v) for v in fsz(*a)])
        return np.array([float(v) for v in fbg(*a)])

    def coef(*a):
        out = fco(*a)
        return [np.array(m, dtype=float) for m in out[:-1]] + [float(out[-1])]

    def qp0(*a):
        return float(fq(*a))
    _cache[key] = (bgres, coef, qp0)
    return bgres, coef, qp0


# ------------------------------------------------------------------------------------------ background in comoving variables
def _conversion_exprs():
    """sympy expressions of the comoving background fields and their x-derivatives (x the polar-areal radius over the proper time left)
    in terms of the stored background (w, V, z, q and their l = ln x derivatives) and two quadratures H = ln h, X3 = x_c^3 / 3:
       the comoving time is t_c = t h(x):  d ln h / d ln x = z V / (1 + z V)   (u_a = -N d_a t_c with u from the stored fluid velocity),
       the label:  d X3 / dx = P^(1/(1+k)) x^2 a sqrt(1 - V^2) / ((1 + z V) h^3)   (rest mass between neighbouring slices t_c = const)."""
    if 'conv' in _cache:
        return _cache['conv']
    x, w, V, z, q, Lw, LV, Lz, Lq, H, X3, OM = sp.symbols('x w V z q Lw LV Lz Lq H X3 OM', real=True)
    h = sp.exp(H)
    a = sp.sqrt(q)
    zV = z * V
    sq = sp.sqrt(1 - V ** 2)
    Pe = w * h ** 2 / (4 * PI * x ** 2)
    xc = (3 * X3) ** sp.Rational(1, 3)
    dH = zV / ((1 + zV) * x)
    dX3 = Pe ** (1 / (1 + kk)) * x ** 2 * a * sq / ((1 + zV) * h ** 3)
    fields = dict(
        r=x / (h * xc),
        mu=(x / h) * OM / (2 * xc ** 3),             # OM = 1 - 1/q = 2 m / R (given as an argument: it cancels near the centre)
        P=Pe,
        u=V / (sq * a * xc),
        nu=a * x * (1 + zV) / (z * sq * h))

    def D(f):
        return (sp.diff(f, x) + sp.diff(f, w) * Lw / x + sp.diff(f, V) * LV / x + sp.diff(f, z) * Lz / x + sp.diff(f, q) * Lq / x
                + sp.diff(f, OM) * Lq / (q ** 2 * x)
                + sp.diff(f, H) * dH + sp.diff(f, X3) * dX3)
    J = dX3 / xc ** 2                         # d x_c / d x
    args = [x, kk, w, V, z, q, Lw, LV, Lz, Lq, H, X3, OM]
    names = list(fields)
    val = sp.lambdify(args, [fields[n] for n in names] + [xc, J, dH, dX3], 'numpy')
    dval = sp.lambdify(args, [D(fields[n]) / J for n in names], 'numpy')
    # d ln x_c / d ln x two ways: the quadrature, and the fluid worldline (y = x_c (s h)^gamma constant, s the polar-areal time left)
    gam_chk = sp.lambdify(args, [J * x / xc, GAM * z * (1 - V ** 2) / ((z + V) * (1 + zV))], 'numpy')
    out = (names, val, dval, gam_chk)
    _cache['conv'] = out
    return out


class Comoving:
    """The stored background of a solution in the comoving variables, on given polar-areal nodes xn (ascending)."""

    def __init__(self, bgobj, xn):
        import numpy as np
        from scipy.integrate import solve_ivp
        names, val, dval, gchk = _conversion_exprs()
        self.bg, self.k = bgobj, bgobj.k
        self.names = names
        xs = bgobj.xs
        x0 = 1e-9 * xs
        ev0 = bgobj.eval(x0)
        Pc = ev0[0] / (4 * np.pi * x0 ** 2)
        k = self.k

        def rhs(x, Y):
            w, V, z, q, Lw, LV, Lz, Lq = bgobj.eval(x)
            H, X3 = Y
            h = np.exp(H)
            zV = z * V
            Pe = w * h ** 2 / (4 * np.pi * x ** 2)
            return [zV / ((1 + zV) * x), Pe ** (1 / (1 + k)) * x ** 2 * np.sqrt(q) * np.sqrt(1 - V ** 2) / ((1 + zV) * h ** 3)]
        sol = solve_ivp(rhs, (x0, xn[-1]), [0.0, Pc ** (1 / (1 + k)) * x0 ** 3 / 3], method='DOP853', rtol=1e-13, atol=[1e-17, 1e-32],
                        t_eval=np.asarray(xn), dense_output=False)
        assert sol.success and len(sol.t) == len(xn), sol.message
        self.xn = np.asarray(xn)
        self.H, self.X3 = sol.y
        n = len(xn)
        self.f = {nm: np.zeros(n) for nm in names}
        self.df = {nm: np.zeros(n) for nm in names}
        self.xc = np.zeros(n)
        self.J = np.zeros(n)
        self.gchk = np.zeros((n, 2))
        for j, x in enumerate(self.xn):
            ev = bgobj.eval(x)
            w_, V_, z_, q_ = ev[:4]
            om_dir = 1 - 1 / q_
            om_con = 2 * w_ * ((1 + k * V_ ** 2) + (1 + k) * V_ / z_) / (1 - V_ ** 2)      # momentum constraint: no cancellation
            if x >= 0.03 * xs:
                self.om_gap = max(getattr(self, 'om_gap', 0.0), abs(om_dir - om_con) / abs(om_con))
            om = om_dir if x >= 0.1 * xs else om_con
            a = (x, k) + tuple(ev) + (self.H[j], self.X3[j], om)
            v = val(*a)
            dv = dval(*a)
            for i, nm in enumerate(names):
                self.f[nm][j] = v[i]
                self.df[nm][j] = dv[i]
            self.xc[j], self.J[j] = v[len(names)], v[len(names) + 1]
            self.gchk[j] = gchk(*a)
        # the centre node: every field is an even function of x_c (u = U / x_c included), so the derivatives are 0 and x_c = 0
        # (a derivative through w / x^2 loses 1 / x^2 digits near x = 0)
        for nm in names:
            self.df[nm][0] = 0.0
        self.xc[0] = 0.0
        bgres, coef, qp0 = lambdified()
        self.QP = np.zeros(n)
        self.QP[1:] = self.df['P'][1:] / self.xc[1:]
        self.QP[0] = qp0(k, *[self.f[nm][0] for nm in FIELDS])

    def background_residuals(self, mutate=None, relative=False):
        """The background equations e1..e5 (and e6) of the comoving system at every node, with the converted background, and the
        relative size of the largest term for scale (returned as residual / max(1, |terms|))."""
        import numpy as np
        bgres, coef, qp0 = lambdified(mutate)
        res = []
        for j in range(len(self.xn)):
            a = (self.xc[j], self.k) + tuple(self.f[n][j] for n in FIELDS) + tuple(self.QP[j] if n == 'P' else self.df[n][j] for n in FIELDS)
            r_ = bgres(*a)
            if relative:
                r_ = r_ / np.maximum(bgres(*a, size=True), 1e-300)
            res.append(r_)
        return np.array(res)


# ------------------------------------------------------------------------------------------ collocation
def cheb(N):
    """Chebyshev-Lobatto points t_j = cos(pi j / N) and the first-derivative matrix (own code)."""
    import numpy as np
    j = np.arange(N + 1)
    t = np.cos(np.pi * j / N)
    c = np.where((j == 0) | (j == N), 2.0, 1.0) * (-1.0) ** j
    T = np.tile(t, (N + 1, 1)).T
    dT = T - T.T
    D = np.outer(c, 1 / c) / (dT + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return t, D


def assemble(bgobj, N, mutate=None):
    """Pencil M0 y = kappa M1 y for the 5 unknowns (r1, mu1, P1, u1, nu1) at N + 1 nodes of [0, x_s] (polar-areal x, j = 0 the centre
    here, j = N the sonic point); rows e1..e5 at every node; at the centre the row e4 is replaced by nu1 = 0 (t is the central proper
    time).  Derivatives with respect to the label x_c are (1 / J) times those in x.  Returns (M0, M1, comoving background, nodes)."""
    import numpy as np
    bgres, coef, qp0 = lambdified(mutate)
    t, D = cheb(N)
    xs = bgobj.xs
    xn = xs * (1 - t) / 2                      # ascending: xn[0] = 0 (centre), xn[N] = x_s (sonic point)
    Dx = D * (-2 / xs)                         # d/dx at the ascending nodes
    xe = xn.copy()
    xe[0] = 1e-6 * xs                          # where the background is read at the centre node
    cmv = Comoving(bgobj, xe)
    n = N + 1
    Dc = Dx / cmv.J[:, None]                   # d/dx_c  (row j scaled by 1 / J_j)
    D2c = (Dx @ Dx)[0] / cmv.J[0] ** 2         # second derivative with respect to x_c at the centre
    M0 = np.zeros((5 * n, 5 * n))
    M1 = np.zeros((5 * n, 5 * n))
    k = cmv.k
    for j in range(n):
        a = (cmv.xc[j], k) + tuple(cmv.f[nm][j] for nm in FIELDS) + tuple(cmv.QP[j] if nm == 'P' else cmv.df[nm][j] for nm in FIELDS)
        A, B, C, _, _, _, A4P = coef(*a)
        for i in range(5):                         # row block i, node j
            row = i * n + j
            for c_, nm in enumerate(FIELDS):
                M0[row, c_ * n:(c_ + 1) * n] += A[i, c_] * Dc[j, :]
                M0[row, c_ * n + j] += B[i, c_]
                M1[row, c_ * n + j] -= C[i, c_]
        # e5: p_y / x term, P1' / x_c (the second derivative at the centre)
        row = 4 * n + j
        if j == 0:
            M0[row, 2 * n:3 * n] += A4P * D2c
        else:
            M0[row, 2 * n:3 * n] += A4P * Dc[j, :] / cmv.xc[j]
    # centre: nu1(0) = 0 replaces the e4 row
    row = 3 * n + 0
    M0[row, :] = 0
    M1[row, :] = 0
    M0[row, 4 * n + 0] = 1.0
    return M0, M1, cmv, xn


def eigenvalues(bgobj, N, mutate=None, want_vectors=False):
    import numpy as np
    import scipy.linalg as sl
    M0, M1, cmv, xn = assemble(bgobj, N, mutate)
    sc = np.maximum(np.abs(M0).max(axis=1), np.abs(M1).max(axis=1))
    sc[sc == 0] = 1.0
    M0 = M0 / sc[:, None]
    M1 = M1 / sc[:, None]
    if want_vectors:
        w, vr = sl.eig(M0, M1)
        return w, vr, cmv, xn
    w = sl.eig(M0, M1, right=False)
    return w, None, cmv, xn
