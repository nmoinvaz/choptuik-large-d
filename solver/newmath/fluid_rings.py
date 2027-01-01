"""Light rings in the critical collapse of a perfect fluid p = k rho (Evans and Coleman's solution at k = 1/3), D = 4.

    fluid_rings.py solve  [--k=1/3] [--mutate=NAME]   float64 solve: sonic point, centre, matching; checks
    (more commands below as they are added)

Equations and notation: solver/matter/fluid_css.py (w, v, z, q; L = x d/dx; x = r / s, s the central proper time left).
The ring function is V = -xi^2 / r^2 = q (1 - z^2) / z^2 with xi = t d_t + r d_r the scaling field.
Float64 only; no np.longdouble. Needs numpy, scipy, sympy.
"""
import os
import sys
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'matter'))
import fluid_css as fcss   # noqa: E402  the symbolic equations, checked against G = 8 pi T there

ks_, ws_, vs_, zs_, qs_ = fcss.k, fcss.w, fcss.V, fcss.z, fcss.q


class Ser:
    """Truncated power series with float coefficients: the operators that sympy's lambdify code needs."""
    __slots__ = ('a',)

    def __init__(self, a):
        self.a = np.asarray(a, float)

    def _c(self, o):
        return o.a if isinstance(o, Ser) else None

    def __add__(self, o):
        r = self.a.copy()
        if isinstance(o, Ser):
            r += o.a
        else:
            r[0] += o
        return Ser(r)
    __radd__ = __add__

    def __neg__(self):
        return Ser(-self.a)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, Ser):
            return Ser(np.convolve(self.a, o.a)[:len(self.a)])
        return Ser(self.a * o)
    __rmul__ = __mul__

    def __truediv__(self, o):
        return Ser(self.a / o)

    def __pow__(self, n):
        if n == 0:
            r = np.zeros_like(self.a)
            r[0] = 1.0
            return Ser(r)
        r = self
        for _ in range(int(n) - 1):
            r = r * self
        return r


def build(mutate=None):
    """The claimed system as numerical functions. Returns a dict of callables (w, v, z, q, k)."""
    c = fcss.claimed(mutate)
    args = (ws_, vs_, zs_, qs_, ks_)
    out = {}
    for name in ('Nw', 'NV', 'Dt', 'Lq', 'Lz', 'invq'):
        out[name] = sp.lambdify(args, c[name], modules=[{}, 'math'], cse=True)
    # three-variable form: q from the momentum constraint
    q3 = 1 / c['invq']
    sub = {qs_: q3}
    G = [c['Nw'].subs(sub), c['NV'].subs(sub) / (2 * (1 + ks_)), (c['Dt'] * c['Lz']).subs(sub)]
    a3 = (ws_, vs_, zs_, ks_)
    out['G3'] = sp.lambdify(a3, G, modules='math', cse=True)
    out['Dt3'] = sp.lambdify(a3, c['Dt'], modules='math', cse=True)
    out['Lz3'] = sp.lambdify(a3, c['Lz'].subs(sub), modules='math', cse=True)
    out['q3'] = sp.lambdify(a3, q3, modules='math', cse=True)
    JG = sp.Matrix(G).jacobian([ws_, vs_, zs_])
    out['JG'] = sp.lambdify(a3, JG, modules='numpy', cse=True)
    gDt = [sp.diff(c['Dt'], s) for s in (ws_, vs_, zs_)]
    out['gDt'] = sp.lambdify(a3, gDt, modules='math', cse=True)
    gq = [sp.diff(q3, s) for s in (ws_, vs_, zs_)]
    out['gq'] = sp.lambdify(a3, gq, modules='math', cse=True)
    return out


_cache = {}


def fns(mutate=None):
    if mutate not in _cache:
        _cache[mutate] = build(mutate)
    return _cache[mutate]


def rhs3(l, u, k, f):
    """d(w, v, z)/dl on the constraint surface (q from the momentum constraint)."""
    w, v, z = u
    G = f['G3'](w, v, z, k)
    Dt = f['Dt3'](w, v, z, k)
    Lz = f['Lz3'](w, v, z, k)
    return [G[0] / Dt, G[1] / Dt, Lz]


# ---------------------------------------------------------------------------------------------- series solves
def d_centre(s):
    """L = x d/dx on a series in x."""
    return Ser(s.a * np.arange(len(s.a)))


def d_shift(s):
    """d/d(eps) on a series in eps = l - l_0."""
    a = np.zeros_like(s.a)
    a[:-1] = s.a[1:] * np.arange(1, len(s.a))
    return Ser(a)


def residuals4(S, k, f, d):
    """Series residuals of the four equations (polynomial form, no division) for Ser objects S = (w, v, z, q);
    d is the derivative operator of the series variable."""
    w, v, z, q = S
    Dt = f['Dt'](w, v, z, q, k)
    Nw = f['Nw'](w, v, z, q, k)
    NV = f['NV'](w, v, z, q, k)
    Lz = f['Lz'](w, v, z, q, k)
    om = 1 - v * v
    r1 = Dt * d(w) - Nw
    r2 = 2 * (1 + k) * Dt * d(v) - NV
    r3 = d(z) - Lz
    r4 = om * d(q) - (om * q * (1 - q) + 2 * q * q * w * (1 + k * v * v))
    return r1, r2, r3, r4


def centre_series(k, R0, M=12, mutate=None):
    """Coefficients (w, v, z, q) in x at the regular centre: w = R0 x^2 + ..., v = v1 x + ..., z = x + ..., q = 1 + ...
    Each is a float array of length M + 1. The operator L = x d/dx multiplies the order-n coefficient by n.
    Solved one order at a time: order n of the equations is linear in the order-n coefficients. Returns the
    coefficients and the largest residual of any equation at any order."""
    f = fns(mutate)
    a = np.zeros((4, M + 1))            # rows w, v, z, q
    a[0, 2] = R0
    a[2, 1] = 1.0
    a[3, 0] = 1.0

    def resid(n):
        r = residuals4(tuple(Ser(a[i]) for i in range(4)), k, f, d_centre)
        return [ri.a[n] for ri in r]

    for n in range(1, M + 1):
        if n == 1:
            unk, eqs = [1], [1]             # v1 from the v equation
        elif n == 2:
            unk, eqs = [3], [3]             # q2 from the q equation; the w equation is then a check
        elif n % 2 == 1:
            unk, eqs = [1, 2], [1, 2]
        else:
            unk, eqs = [0, 3], [0, 3]

        def fun(c):
            for row, val in zip(unk, c):
                a[row, n] = val
            rr = resid(n)
            return np.array([rr[e] for e in eqs])
        c0 = np.zeros(len(unk))
        r0 = fun(c0)
        J = np.column_stack([fun(np.eye(len(unk))[i]) - r0 for i in range(len(unk))])
        c = np.linalg.solve(J, -r0)
        fun(c)
    big = 0.0
    r = residuals4(tuple(Ser(a[i]) for i in range(4)), k, f, d_centre)
    for i, ri in enumerate(r):
        big = max(big, float(np.max(np.abs(ri.a[1:M + 1]))))
    return (a[0], a[1], a[2], a[3]), big


def ev(coef, x):
    return np.polyval(coef[::-1], x)


# ---------------------------------------------------------------------------------------------- sonic point
def sonic_point(k, zs, f, sigma=1, w_guess=None):
    """(w, v, z, q) at the sonic point with z = zs: Dt = 0 gives v, Nw = 0 gives w, the constraint gives q.
    sigma = +1 or -1 picks the root of (v + z)^2 = k (1 + v z)^2. Returns None when no w > 0 with q > 1 is found."""
    sk = math.sqrt(k)
    v = (sigma * sk - zs) / (1 - sigma * sk * zs)
    sols = []
    ws = np.linspace(1e-4, 3.0, 3001)
    vals = np.array([f['G3'](w, v, zs, k)[0] for w in ws])
    for i in range(len(ws) - 1):
        if vals[i] * vals[i + 1] < 0:
            try:
                wr = brentq(lambda w: f['G3'](w, v, zs, k)[0], ws[i], ws[i + 1], xtol=1e-15, rtol=1e-15)
                q = f['q3'](wr, v, zs, k)
            except ZeroDivisionError:
                continue
            if q > 1:
                sols.append((wr, v, zs, q))
    return sols


def slopes(k, u, f):
    """First-order slopes (dw, dv, dz, dq)/dl at a sonic point u = (w, v, z, q): the eigenvectors of the Jacobian of
    G = Dt u' with the z component fixed to Lz. Returns a list of (slope vector, eigenvalue)."""
    w, v, z, q = u
    J = np.array(f['JG'](w, v, z, k), float)
    Lz = f['Lz3'](w, v, z, k)
    ev_, E = np.linalg.eig(J)
    gq = np.array(f['gq'](w, v, z, k))
    out = []
    for i in range(3):
        if abs(ev_[i].imag) > 1e-9 * (1 + abs(ev_[i])) or abs(E[2, i]) < 1e-9:
            continue
        e = E[:, i].real
        u1 = e * Lz / e[2]
        out.append((np.array([u1[0], u1[1], u1[2], gq @ u1]), float(ev_[i].real)))
    return out


def sonic_series(k, u, u1, f, M=10):
    """Taylor coefficients (w, v, z, q) in eps = l - l_s, each of length M + 1, with the given slope."""
    def unpack(c):
        a = np.zeros((4, M + 1))
        a[:, 0] = u
        a[:, 1] = u1
        a[:, 2:] = c.reshape(4, M - 1)
        return a

    def res(c):
        a = unpack(c)
        r = residuals4(tuple(Ser(a[i]) for i in range(4)), k, f, d_shift)
        return np.concatenate([r[0].a[2:M + 1], r[1].a[2:M + 1], r[2].a[1:M], r[3].a[1:M]])

    # Dt vanishes at the sonic point: order n of the w and v equations fixes u_n (order 1 is the eigen-equation,
    # met by u1); order n of the z and q equations fixes u_{n+1}
    c0 = np.zeros(4 * (M - 1))
    sol = least_squares(res, c0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
    a = unpack(sol.x)
    r = res(sol.x)
    return a, float(np.max(np.abs(r)))


def sonic_valid(k, zs, f, sigma=1):
    """Sonic points at z = zs with a finite q, and their real slopes (a zero eigenvalue is the sonic line itself)."""
    out = []
    for u in sonic_point(k, zs, f, sigma):
        if u[3] > 1e3:
            continue
        sl = [s for s in slopes(k, u, f) if abs(s[1]) > 1e-7]
        sl.sort(key=lambda s: s[0][0])
        out.append((u, sl))
    return out


def eval_series(a, eps):
    return np.array([np.polyval(a[i][::-1], eps) for i in range(4)])


def shoot_in(k, a, f, za, eps0, ltol=1e-13, l_min=-12.0):
    """Integrate from eps = -eps0 (sonic series) inward until z = za. Returns (status, state at the event, l)."""
    u0 = eval_series(a, -eps0)

    def ev_z(l, u, k, f):
        return u[2] - za
    ev_z.terminal = True
    ev_z.direction = -1

    def ev_dt(l, u, k, f):
        return f['Dt3'](u[0], u[1], u[2], k) - 1e-9
    ev_dt.terminal = True
    ev_dt.direction = -1

    sol = solve_ivp(rhs3, [-eps0, l_min], u0[:3], args=(k, f), method='DOP853', rtol=ltol, atol=1e-16,
                    events=[ev_z, ev_dt])
    if sol.t_events[0].size:
        return 'reach', sol.y_events[0][0], sol.t_events[0][0]
    if sol.t_events[1].size:
        return 'dt0', sol.y_events[1][0], sol.t_events[1][0]
    return 'none', sol.y[:, -1], sol.t[-1]


def regular_at(k, R0, za, f, M=12, mutate=None):
    """x and (w, v, q) of the regular centre solution with central value R0 where z = za."""
    (cw, cv, cz, cq), res = centre_series(k, R0, M, mutate)
    x = brentq(lambda x: ev(cz, x) - za, 0.2 * za, 5 * za, xtol=1e-16)
    return x, ev(cw, x), ev(cv, x), ev(cq, x), res


def defect(k, zs, which, za=0.05, f=None, sigma=1, M=10, eps0=0.02, mutate=None):
    """d(z_s): v of the sonic-analytic trajectory at z = za minus v of the regular solution of equal w there."""
    f = f or fns(mutate)
    cand = sonic_valid(k, zs, f, sigma)
    if not cand:
        return dict(status='nosonic')
    u, sl = cand[0]
    if which >= len(sl):
        return dict(status='noslope')
    u1 = sl[which][0]
    a, ra = sonic_series(k, u, u1, f, M)
    st, ue, le = shoot_in(k, a, f, za, eps0)
    if st != 'reach':
        return dict(status=st, l=le)
    wt, vt = ue[0], ue[1]
    fR = lambda R0: regular_at(k, R0, za, f, M=12, mutate=mutate)[1] - wt   # noqa: E731
    lo, hi = wt / za ** 2 * 0.3, wt / za ** 2 * 3
    R0 = brentq(fR, lo, hi, xtol=1e-14, rtol=1e-14)
    x, wr, vr, qr, _ = regular_at(k, R0, za, f, 12, mutate)
    return dict(status='reach', d=vt - vr, R0=R0, xa=x, la=le, xs=x * math.exp(-le), sres=ra, u=u, u1=u1)
