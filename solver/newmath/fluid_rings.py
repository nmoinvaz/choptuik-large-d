"""Light rings in the critical collapse of a perfect fluid p = k rho (Evans and Coleman's solution at k = 1/3), D = 4.

    fluid_rings.py solve   [--k=1/3] [--mutate=NAME]  float64 solve: sonic point, centre, matching; checks
    fluid_rings.py profile [--k=1/3]                  V from the center to the similarity light cone; level points
    fluid_rings.py controls [--mutate=NAME]           flat space and the static black hole
    fluid_rings.py rays    [--k=1/3] [--mutate=NAME]  null rays in the computed metric; turns before light leaves
    fluid_rings.py track   --dir=up|down [--outdir=D] follow the solution in k from 1/3 (secant predictor, narrow windows in y)
    fluid_rings.py scan    --part=i/n [--indir=D --outdir=D]  rings and turns at every tracked k
    fluid_rings.py merge   [--indir=D]                join the parts of the scan into fluid_rings_scan.csv
    fluid_rings.py curves                             V against r at the k of the graph (plot_fluid_rings.py)

Equations and notation: solver/matter/fluid_css.py (w, v, z, q; L = x d/dx; x = r / s, s the central proper time left).
The ring function is V = -xi^2 / r^2 = q (1 - z^2) / z^2 with xi = t d_t + r d_r the scaling field.
Float64 only; no np.longdouble. Needs numpy, scipy, sympy.
"""
import os
import sys
import glob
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
    """Taylor coefficients (w, v, z, q) in eps = l - l_s, each of length M + 1, with the given slope.
    Dt vanishes at the sonic point: order n of the w and v equations and order n - 1 of the z and q equations are
    linear in the order-n coefficients (order 1 is the eigen-equation, met by u1), so each order is one 4 x 4 solve."""
    a = np.zeros((4, M + 1))
    a[:, 0] = u
    a[:, 1] = u1

    def resid(n):
        r = residuals4(tuple(Ser(a[i]) for i in range(4)), k, f, d_shift)
        return np.array([r[0].a[n], r[1].a[n], r[2].a[n - 1], r[3].a[n - 1]])

    for n in range(2, M + 1):
        def fun(c):
            a[:, n] = c
            return resid(n)
        r0 = fun(np.zeros(4))
        J = np.column_stack([fun(np.eye(4)[i]) - r0 for i in range(4)])
        fun(np.linalg.solve(J, -r0))
    r = residuals4(tuple(Ser(a[i]) for i in range(4)), k, f, d_shift)
    big = max(float(np.max(np.abs(r[0].a[2:M + 1]))), float(np.max(np.abs(r[1].a[2:M + 1]))),
              float(np.max(np.abs(r[2].a[1:M]))), float(np.max(np.abs(r[3].a[1:M]))))
    return a, big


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


K_ODE = 0.11


def za_of(k):
    """z where the sonic solution meets the regular centre solution; smaller where the centre goes by the ODE, which is faster."""
    return 0.05 if k >= K_ODE else 0.02


def centre_ode(k, R0, xa, f, mutate=None, zstop=None):
    """Regular centre solution for k below K_ODE, where R0 is large and the series in x is lost to rounding: a series of
    order 4 at x0 with R0 x0^2 = 1e-5, then the ODE in ln x out to xa, or to z = zstop if that comes first. Returns x0 and the dense
    solution in ln x."""
    x0 = math.sqrt(1e-5 / R0)
    (cw, cv, cz, cq), res = centre_series(k, R0, 4, mutate)
    def hit(l, u, k, f):
        return u[2] - zstop

    hit.terminal = True
    sol = solve_ivp(rhs3, [math.log(x0), math.log(xa)], [ev(cw, x0), ev(cv, x0), ev(cz, x0)], args=(k, f), method='DOP853',
                    rtol=1e-13, atol=1e-16, dense_output=True, events=hit if zstop else None)
    if sol.status < 0:
        raise ValueError("centre ODE failed")
    return x0, sol, res


def regular_at(k, R0, za, f, M=12, mutate=None):
    """x and (w, v, q) of the regular centre solution with central value R0 where z = za."""
    if k < K_ODE:
        x0, sol, res = centre_ode(k, R0, 5 * za, f, mutate, zstop=za)
        if not sol.t_events[0].size:
            raise ValueError("z_a not reached")
        lz = sol.t_events[0][0]
        w, v, z = sol.y_events[0][0]
        return math.exp(lz), w, v, f['q3'](w, v, z, k), res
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

    def fR(R0):
        try:
            return regular_at(k, R0, za, f, M=12, mutate=mutate)[1] - wt
        except (ValueError, np.linalg.LinAlgError):
            return float('nan')
    R0 = None
    lo, hi = wt / za ** 2 * 0.3, wt / za ** 2 * 3
    if k < K_ODE:
        cs = wt / za ** 2 * np.geomspace(0.3, 100, 60)
        fs = [fR(c) for c in cs]
        for c0, c1, f0, f1 in list(zip(cs[:-1], cs[1:], fs[:-1], fs[1:]))[::-1]:
            if f0 * f1 < 0:
                R0 = brentq(fR, c0, c1, xtol=1e-14, rtol=1e-14)
                break
    elif fR(lo) * fR(hi) < 0:
        R0 = brentq(fR, lo, hi, xtol=1e-14, rtol=1e-14)
    else:
        cs = wt / za ** 2 * np.geomspace(0.3, 3, 25)
        fs = [fR(c) for c in cs]
        for c0, c1, f0, f1 in zip(cs[:-1], cs[1:], fs[:-1], fs[1:]):
            if f0 * f1 < 0:
                R0 = brentq(fR, c0, c1, xtol=1e-14, rtol=1e-14)
                break
    if R0 is None:
        if za > 0.01:
            return defect(k, zs, which, za / 2, f, sigma, M, eps0, mutate)
        return dict(status='noR0')
    x, wr, vr, qr, _ = regular_at(k, R0, za, f, 12, mutate)
    return dict(status='reach', d=vt - vr, R0=R0, xa=x, la=le, xs=x * math.exp(-le), sres=ra, u=u, u1=u1, a=a)


# ---------------------------------------------------------------------------------------------- the whole solution
from scipy.interpolate import CubicSpline   # noqa: E402


def kha_check(k, u):
    """Relative differences of (q_s, q_s w_s) from the closed forms of Koike, Hara and Adachi (PRD 59, 104008,
    eqs 4.8, 4.9; gamma = 1 + k, their V is our v)."""
    g, V0 = 1 + k, u[1]
    sg = math.sqrt(g - 1)
    A0 = (g * g + 4 * g - 4 + 8 * sg ** 3 * V0 - (3 * g - 2) * (2 - g) * V0 ** 2) / (g * g * (1 - V0 * V0))
    w0 = 2 * sg * (sg - V0) * (1 + sg * V0) / (g * g * (1 - V0 * V0))
    return abs(u[3] / A0 - 1), abs(u[3] * u[0] / w0 - 1)


def find_root(k, ys, which=0, za=0.05, f=None, mutate=None, eps0=0.05):
    """Root y = z_s / sqrt(k) of the defect: scan ys for a sign change between two reached trajectories, then brentq.
    Returns (y, defect dict) or None."""
    f = f or fns(mutate)
    sk = math.sqrt(k)

    def dd(y):
        try:
            return defect(k, y * sk, which, za, f, eps0=eps0, mutate=mutate)
        except (ValueError, ZeroDivisionError, np.linalg.LinAlgError):
            return dict(status='err')
    prev = None
    for y in ys:
        r = dd(y)
        if r['status'] != 'reach':
            prev = None
            continue
        if prev is not None and prev[1] * r['d'] < 0:
            yr = brentq(lambda t: dd(t)['d'], prev[0], y, xtol=1e-14, rtol=1e-14)
            return yr, dd(yr)
        prev = (y, r['d'])
    return None


def profile(k, y, which=0, za=None, eps0=0.05, f=None, mutate=None, n=2500, xmin=1e-3):
    """The solution from the center to the similarity light cone (z = 1). Arrays in increasing x."""
    f = f or fns(mutate)
    za = za_of(k) if za is None else za
    r = defect(k, y * math.sqrt(k), which, za, f, eps0=eps0, mutate=mutate)
    a, xs, R0, xa = r['a'], r['xs'], r['R0'], r['xa']
    u0 = eval_series(a, -eps0)
    u1 = eval_series(a, eps0)

    def rhs4(l, u):
        d = rhs3(l, u[:3], k, f)
        return [d[0], d[1], d[2], f['Lq'](u[0], u[1], u[2], u[3], k)]

    def go(l0, u, l1, events=None):
        return solve_ivp(rhs4, [l0, l1], list(u[:3]) + [f['q3'](u[0], u[1], u[2], k)], method='DOP853', rtol=1e-13,
                         atol=1e-16, dense_output=True, events=events)
    s_in = go(-eps0, u0, r['la'])

    def cone(l, u):
        return u[2] - 1.0
    cone.terminal, cone.direction = True, 1
    s_out = go(eps0, u1, 40.0, [cone])
    lc = s_out.t_events[0][0]
    l_in = np.linspace(r['la'], -eps0, n)
    l_s = np.linspace(-eps0, eps0, 401)[1:-1]
    l_out = np.linspace(eps0, lc, n)
    U = []
    for lg, kind in ((l_in, 'in'), (l_s, 'ser'), (l_out, 'out')):
        for l in lg:
            if kind == 'in':
                st = s_in.sol(l)
            elif kind == 'out':
                st = s_out.sol(l)
            else:
                st = np.append(eval_series(a, l)[:3], 0.0)
            U.append(st)
    U = np.array(U)
    lall = np.concatenate([l_in, l_s, l_out])
    w, v, z = U[:, 0], U[:, 1], U[:, 2]
    q = np.array([f['q3'](w[i], v[i], z[i], k) for i in range(len(w))])
    drift = float(max(np.max(np.abs(s_in.y[3] - np.array([f['q3'](*s_in.y[:3, i], k) for i in range(s_in.y.shape[1])]))),
                      np.max(np.abs(s_out.y[3] - np.array([f['q3'](*s_out.y[:3, i], k) for i in range(s_out.y.shape[1])])))))
    ns = len(l_in)
    dser = np.array([np.polyval((a[i, 1:] * np.arange(1, a.shape[1]))[::-1], l_s) for i in range(3)]).T
    dW = np.array([rhs3(0, U[i, :3], k, f) if not (ns <= i < ns + len(l_s)) else dser[i - ns] for i in range(len(w))])
    dq = np.array([np.dot(f['gq'](w[i], v[i], z[i], k), dW[i]) for i in range(len(w))])
    # the centre: series in x below x_a
    xc = np.geomspace(xmin, xa * 0.999, 400)
    if k < K_ODE:
        x0, sol, _ = centre_ode(k, R0, xa * 0.999, f, mutate)
        (sw, sv, sz, sq), _ = centre_series(k, R0, 4, mutate)
        inn = xc < x0
        Uc = sol.sol(np.log(np.where(inn, x0, xc)))
        cw_x = np.where(inn, ev(sw, xc), Uc[0])
        cv_x = np.where(inn, ev(sv, xc), Uc[1])
        cz_x = np.where(inn, ev(sz, xc), Uc[2])
        cq_x = np.array([ev(sq, xc[i]) if inn[i] else f['q3'](Uc[0][i], Uc[1][i], Uc[2][i], k) for i in range(len(xc))])
        dz_c = np.array([(np.polyval((sz * np.arange(len(sz)))[::-1], xc[i]) if inn[i] else f['Lz3'](Uc[0][i], Uc[1][i], Uc[2][i], k))
                         for i in range(len(xc))])
        dq_c = np.array([(np.polyval((sq * np.arange(len(sq)))[::-1], xc[i]) if inn[i] else
                          np.dot(f['gq'](Uc[0][i], Uc[1][i], Uc[2][i], k), rhs3(0, Uc[:, i], k, f))) for i in range(len(xc))])
    else:
        (cw, cv, cz, cq), _ = centre_series(k, R0, 14, mutate)
        cw_x, cv_x, cz_x, cq_x = (ev(c, xc) for c in (cw, cv, cz, cq))
        dz_c = np.polyval((cz * np.arange(len(cz)))[::-1], xc)
        dq_c = np.polyval((cq * np.arange(len(cq)))[::-1], xc)
    x = np.concatenate([xc, xs * np.exp(lall)])
    W = np.concatenate([cw_x, w])
    Vv = np.concatenate([cv_x, v])
    Z = np.concatenate([cz_x, z])
    Q = np.concatenate([cq_x, q])
    DZ = np.concatenate([dz_c, dW[:, 2]])
    DQ = np.concatenate([dq_c, dq])
    V = Q * (1 - Z * Z) / (Z * Z)
    dV = DQ * (1 / (Z * Z) - 1) - 2 * Q * DZ / Z ** 3
    return dict(x=x, w=W, v=Vv, z=Z, q=Q, V=V, dVdl=dV, dq=DQ, dz=DZ, xs=xs, xc=xs * math.exp(lc), lc=lc, R0=R0, drift=drift, u=r['u'],
                y=y, k=k, root=r)


def levels(P):
    """Level points of V(x): zeros of dV/dl. Returns a list of dicts (x, V, 2m/r, kind) and the largest dV/dl."""
    lx = np.log(P['x'])
    cs = CubicSpline(lx, P['dVdl'])
    cq = CubicSpline(lx, P['q'])
    cV = CubicSpline(lx, P['V'])
    out = []
    d = P['dVdl']
    for i in range(len(d) - 1):
        if d[i] * d[i + 1] < 0:
            t = brentq(cs, lx[i], lx[i + 1], xtol=1e-14)
            out.append(dict(x=math.exp(t), V=float(cV(t)), m2r=1 - 1 / float(cq(t)), kind='dip' if d[i] < 0 else 'hump'))
    return out, float(np.max(d))


# ---------------------------------------------------------------------------------------------- rays
from scipy.interpolate import CubicHermiteSpline   # noqa: E402
from scipy.integrate import quad                   # noqa: E402


class Bg:
    """A metric for the rays: the ring function V(x), the factor g = alpha a of the angle integral, and for the
    self-similar ones alpha(x), a(x) and their x derivatives. x in [xlo, xhi]; xhi is where rays leave."""
    selfsimilar = True

    def __init__(self, x, V, dVdl, alpha, a, dlnalpha, dlna):
        lx = np.log(x)
        self.xlo, self.xhi = float(x[0]), float(x[-1])
        self._V = CubicHermiteSpline(lx, V, dVdl)
        self._la = CubicHermiteSpline(lx, np.log(a), dlna)
        self._lal = CubicHermiteSpline(lx, np.log(alpha), dlnalpha)

    def V(self, x):
        return self._V(np.log(x))

    def dV(self, x):
        return self._V(np.log(x), 1) / x

    def a(self, x):
        return math.exp(self._la(math.log(x)))

    def alpha(self, x):
        return math.exp(self._lal(math.log(x)))

    def da(self, x):
        return self.a(x) * self._la(math.log(x), 1) / x

    def dalpha(self, x):
        return self.alpha(x) * self._lal(math.log(x), 1) / x

    def g(self, x):
        return self.a(x) * self.alpha(x)

    def dg(self, x):
        return self.g(x) * (self._la(math.log(x), 1) + self._lal(math.log(x), 1)) / x


def bg_profile(P):
    x, q, z = P['x'], P['q'], P['z']
    a = np.sqrt(q)
    alpha = a * x / z
    dlna = P['dq'] / (2 * q)
    dlnal = dlna + 1 - P['dz'] / z
    return Bg(x, P['V'], P['dVdl'], alpha, a, dlnal, dlna)


def bg_flat(mutate=None):
    """Flat space in the scaled variables: alpha = a = 1, z = x, V = 1/x^2 - 1, light cone at x = 1."""
    x = np.geomspace(1e-3, 1.0, 4000)
    sgn = 1.0 if mutate == 'flat' else -1.0
    V = 1 / x ** 2 + sgn * 1.0
    dV = -2 / x ** 2
    one = np.ones_like(x)
    return Bg(x, V, dV, one, one, 0 * x, 0 * x)


def side_angle(bg, E, x0=None, nscan=6000):
    """Angle swept from x0 (default the cone) in to the turning point V = E^2 and the turning point."""
    x0 = bg.xhi if x0 is None else x0
    xg = np.geomspace(bg.xlo, x0, nscan)
    d = bg.V(xg) - E * E
    idx = np.nonzero(d > 0)[0]
    if len(idx) == 0:
        return math.nan, math.nan
    i = idx[-1]
    if i == len(xg) - 1:
        return 0.0, x0
    xt = brentq(lambda t: float(bg.V(t)) - E * E, xg[i], xg[i + 1], xtol=1e-15, rtol=1e-15)

    def integrand(sv):
        xx = xt + sv * sv
        den = E * E - float(bg.V(xx))
        if sv == 0.0 or den <= 0:
            return 2 * float(bg.g(xx)) / (xx * xx * math.sqrt(abs(float(bg.dV(xt)))))
        return 2 * sv * float(bg.g(xx)) / (xx * xx * math.sqrt(den))
    val, _ = quad(integrand, 0.0, math.sqrt(x0 - xt), epsabs=1e-13, epsrel=1e-12, limit=200)
    return val, xt


def hamilton_angle(bg, E, x0):
    """The angle of the same ray from the scaled Hamilton equations (no effective potential): starts at x0 going in
    and stops when it comes back to x0. Returns (angle, largest drift of E and of the null constraint, returned)."""
    al, a_ = bg.alpha(x0), bg.a(x0)
    A2 = 1 / a_ ** 2 - x0 ** 2 / al ** 2
    B2 = x0 * E / al ** 2
    C = 1 / x0 ** 2 - E * E / al ** 2
    b = B2
    disc = math.sqrt(max(b * b - A2 * C, 0.0))
    qq = -(b + math.copysign(disc, b))
    roots = np.array([qq / A2, C / qq])
    best = None
    for pr in roots:
        pr = float(np.real(pr))
        pt = x0 * pr - E
        if pr / a_ ** 2 - x0 * pt / al ** 2 < 0:
            best = (pt, pr)
    pt, pr = best

    def rhs(sg, y):
        x, ptt, prr, ph = y
        al, a_, dal, da_ = bg.alpha(x), bg.a(x), bg.dalpha(x), bg.da(x)
        B = ptt ** 2 * dal / al ** 3 - prr ** 2 * da_ / a_ ** 3
        return [prr / a_ ** 2 - x * ptt / al ** 2, ptt ** 2 / al ** 2 - x * B, ptt * prr / al ** 2 - B + 1 / x ** 3, 1 / x ** 2]

    def back(sg, y):
        return y[0] - x0
    back.terminal, back.direction = True, 1
    sol = solve_ivp(rhs, [0, 1e4], [x0, pt, pr, 0.0], method='DOP853', rtol=1e-13, atol=1e-15, events=[back],
                    dense_output=True)
    y = sol.y
    Ed = -y[1] + y[0] * y[2]
    nul = np.array([-y[1][i] ** 2 / bg.alpha(y[0][i]) ** 2 + y[2][i] ** 2 / bg.a(y[0][i]) ** 2 + 1 / y[0][i] ** 2
                    for i in range(y.shape[1])])
    return float(y[3][-1]), float(max(np.max(np.abs(Ed - E)), np.max(np.abs(nul)))), bool(sol.t_events[0].size)


def max_turns(bg, nE=120, Elo=1e-3, Ehi=1e3):
    """Most turns a ray from the cone makes before it leaves again: max over E of 2 x side angle / 2 pi."""
    Es = np.geomspace(Elo, Ehi, nE)
    tt = np.array([2 * side_angle(bg, E)[0] / (2 * math.pi) for E in Es])
    i = int(np.nanargmax(tt))
    return Es, tt, i


# ---------------------------------------------------------------------------------------------- commands
import csv   # noqa: E402

KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
KNOWN_MUTATIONS = (None, 'Nw', 'NV', 'Dt', 'Lz', 'q', 'flat', 'schw', 'planted', 'factor')
if MUT not in KNOWN_MUTATIONS:
    sys.exit(f"no mutation {MUT}: {', '.join(KNOWN_MUTATIONS[1:])}")
FMUT = MUT if MUT in ('Nw', 'NV', 'Dt', 'Lz', 'q') else None    # mutations of the fluid equations
BAD = []


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    if not ok:
        BAD.append(text)


def write(name, q, path=None, digits=10):
    if MUT:
        print(f"{len(q)} rows not written to {name} (mutated run)")
        return
    with open(path or os.path.join(KW.get("outdir", HERE), name), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(q[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{kk: f"{v:.{digits}g}" if isinstance(v, float) else v for kk, v in r.items()} for r in q])
    print(f"{len(q)} rows into {name}")


def kval():
    s = KW.get("k", "1/3")
    return float(eval(compile(s, "k", "eval"), {"__builtins__": {}})) if "/" in s else float(s)


CURVE_K = [0.05, 0.1, 0.2, 1 / 3, 0.5, 0.7, 0.88]


def ygrid():
    return np.arange(0.60, 1.20, 0.02)


def ec_row(k):
    with open(os.path.join(HERE, "..", "matter", "data", "fluid_css_ec_branch.csv")) as fh:
        for r in csv.DictReader(fh):
            if abs(float(r['k']) - k) < 1e-9 and int(r['slope_root']) == 0:
                return r
    return None


def arb_row(k):
    with open(os.path.join(HERE, "fluid_rings_arb.csv")) as fh:
        return next((r for r in csv.DictReader(fh) if abs(float(r['k']) - k) < 1e-9), None)


def cmd_solve():
    k = kval()
    res = find_root(k, ygrid(), mutate=FMUT)
    if res is None:
        verdict(False, f"k = {k:g}: no root of the defect in y = z_s / sqrt(k) over 0.60 to 1.18")
        return
    y, r = res
    u = r['u']
    dq, dw = kha_check(k, u)
    print(f"k = {k:g}: y = z_s/sqrt(k) = {y:.14f}, z_s = {y * math.sqrt(k):.14f}, R0 = {r['R0']:.12f}, x_s = {r['xs']:.13f}")
    print(f"  sonic point w, v, z, q = {u[0]:.13f}, {u[1]:.13f}, {u[2]:.13f}, {u[3]:.13f}")
    verdict(abs(r['d']) < 1e-10, f"defect at the root {r['d']:.2e} (matching at z = 0.05, centre series of 12 terms)")
    verdict(max(dq, dw) < 1e-12, f"sonic point against the closed forms of Koike, Hara and Adachi: q_s {dq:.1e}, q_s w_s {dw:.1e}")
    arb = arb_row(k)
    if arb is not None:
        dy, dR = abs(y - float(arb['y'])), abs(r['R0'] / float(arb['R0']) - 1)
        verdict(dy < 1e-11 and dR < 1e-9, f"root against the arb solver (fluid_css_solve.py, same equations, 128 bits): dy {dy:.1e}, dR0 {dR:.1e}")
    ref = ec_row(k)
    if ref is not None:
        dy, dR, dx = abs(y - float(ref['y_s_over_sqrtk'])), abs(r['R0'] / float(ref['R0']) - 1), abs(r['xs'] / float(ref['x_s']) - 1)
        verdict(dy < 1e-11 and dR < 1e-9 and dx < 1e-9, f"root against fluid_css_ec_branch.csv: dy {dy:.1e}, dR0 {dR:.1e}, dx_s {dx:.1e}")
    write("fluid_rings_solve.csv", [dict(k=k, y=y, z_s=y * math.sqrt(k), R0=r['R0'], x_s=r['xs'], w_s=u[0], v_s=u[1], q_s=u[3],
                                         kha_q=dq, kha_w=dw, defect=float(r['d']))])


def sub(P, n=700):
    lx = np.log(P['x'])
    idx = np.unique(np.round(np.linspace(0, len(lx) - 1, n)).astype(int))
    return idx


def cmd_profile():
    k = kval()
    sol = find_root(k, ygrid(), mutate=FMUT)
    if sol is None:
        verdict(False, f"k = {k:g}: no solution")
        return
    P = profile(k, sol[0], mutate=FMUT)
    L, mx = levels(P)
    z, q, V = P['z'], P['q'], P['V']
    verdict(P['drift'] < 1e-10, f"q from the constraint against q integrated along the trajectory: {P['drift']:.1e}")
    verdict(bool(np.all(np.isfinite(V))) and bool(np.all(np.diff(P['x']) > 0)), "V finite and x increasing along the profile")
    verdict(abs(z[-1] - 1) < 1e-9 and V[-1] < 1e-9, f"the profile ends on the similarity light cone at x_c = {P['xc']:.10f} (z = 1, V = {V[-1]:.1e})")
    bg = bg_profile(P)
    verdict(abs(bg.alpha(bg.xlo) - 1) < 1e-5, f"lapse at the center {bg.alpha(bg.xlo):.8f} (normalized to 1)")
    print(f"k = {k:g}: {len(L)} level point(s) of V on 0 < x < x_c = {P['xc']:.6f}; largest dV/d ln x = {mx:.6f}")
    for lv in L:
        print(f"  {lv['kind']:4s} at r/s = {lv['x']:.8f}, V = {lv['V']:.8f}, 2m/r = {lv['m2r']:.6f}")
    print(f"  largest 2m/r on the profile {np.max(1 - 1 / q):.6f} at r/s = {P['x'][int(np.argmax(1 - 1 / q))]:.5f}")
    idx = sub(P)
    write("fluid_rings_profile.csv", [dict(k=k, x=P['x'][i], w=P['w'][i], v=P['v'][i], z=z[i], q=q[i], V=V[i], dVdlnx=P['dVdl'][i],
                                           m2r=1 - 1 / q[i]) for i in idx])
    if L:
        write("fluid_rings_levels.csv", [dict(k=k, **lv) for lv in L])
    return P, L


def ray_ode(bg, x0, E2, sigma, fwd=True):
    """x(sigma) of the ray with E^2 and dx/dsigma = 0 at x0: x'' = -V'/(2F) - x'^2 F'/(2F), F = g^2."""
    def rhs(s, y):
        x, p = y
        F, dF = bg.g(x) ** 2, 2 * bg.g(x) * bg.dg(x)
        return [p, -bg.dV(x) / (2 * F) - p * p * dF / (2 * F)]

    def out(s, y):
        return min(y[0] - bg.xlo, bg.xhi - y[0])
    out.terminal = True
    sol = solve_ivp(rhs, [0, sigma], [x0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14, events=[out])
    return sol


def refine_turns(bg, Es, i):
    """(E, turns, turning radius) at the maximum of the turns of a ray that leaves through the cone."""
    from scipy.optimize import minimize_scalar
    lo, hi = math.log(Es[max(i - 1, 0)]), math.log(Es[min(i + 1, len(Es) - 1)])
    m = minimize_scalar(lambda t: -2 * side_angle(bg, math.exp(t))[0] / (2 * math.pi), bounds=(lo, hi), method='bounded',
                        options=dict(xatol=1e-9))
    Emax = math.exp(m.x)
    return Emax, -m.fun, side_angle(bg, Emax)[1]


def cmd_rays():
    k = kval()
    sol = find_root(k, ygrid(), mutate=FMUT)
    P = profile(k, sol[0], mutate=FMUT)
    bg = bg_profile(P)
    if MUT == 'factor':
        bg.g = lambda x: 1.0
        bg.dg = lambda x: 0.0
    x0 = 0.9 * bg.xhi
    rows = []
    worst = 0.0
    for E in (2.0, 3.6, 5.0, 10.0, 20.0, 50.0):
        a, xt = side_angle(bg, E, x0=x0)
        ah, drift, ok = hamilton_angle(bg, E, x0)
        worst = max(worst, abs(2 * a / ah - 1))
        rows.append(dict(k=k, E=E, x_turn=xt, angle_potential=2 * a, angle_hamilton=ah, drift=drift))
    verdict(worst < 1e-6, f"angle of a ray from x_c*0.9 in and out: effective potential against the Hamilton equations, worst relative difference {worst:.1e}")
    Es, tt, i = max_turns(bg, nE=80)
    Emax, tmax, xt = refine_turns(bg, Es, i)
    print(f"k = {k:g}: most turns before light leaves through the cone: {tmax:.6f} at E = {Emax:.5f} (turning point r/s = {xt:.5f}); "
          f"E -> infinity gives {tt[-1]:.4f}, E -> 0 gives {tt[0]:.2e}")
    L, mx = levels(P)
    print(f"  {len(L)} level point(s); largest dV/d ln x = {mx:.4f}")
    write("fluid_rings_rays.csv", [dict(k=k, E=float(E), turns=float(t)) for E, t in zip(Es, tt)])
    write("fluid_rings_rays_check.csv", rows)
    if not L:
        xr = [0.3 * bg.xhi, 0.6 * bg.xhi, 0.9 * bg.xhi]
        for x_ in xr:
            s = ray_ode(bg, x_, float(bg.V(x_)), 1e3)
            print(f"  at rest at r/s = {x_:.4f}: reaches the cone after sigma = {s.t[-1]:.4f}, monotone outward {bool(np.all(np.diff(s.y[0]) >= 0))}")
            verdict(bool(np.all(np.diff(s.y[0]) >= 0)) and s.t_events[0].size > 0, f"ray at rest at r/s = {x_:.3f} leaves monotonically")
    return tmax


def track_root(k, yp, schedule=((3e-6, 61), (3e-5, 121), (3e-4, 121), (6e-4, 75), (1.2e-3, 225), (2.4e-3, 243))):
    """Root y near the predicted yp: scan a tight window (half width, points), then wider ones.  The window in y that reaches
    the centre narrows with k (about 1e-4 wide at k = 0.85, under 1e-5 at k = 0.88) and the predictor is good to 1e-6 or better."""
    f = fns(FMUT)
    for half, n in schedule:
        r = find_root(k, np.linspace(yp - half, yp + half, n), za=za_of(k), f=f, eps0=0.02, mutate=FMUT)
        if r:
            return r
    return None


def predict(kk, yy, k):
    """y at k from the last solutions: below k = 0.15 a degree 7 polynomial in sqrt(k) through the last ten, else the quadratic
    through the last three, the secant through two, else a slope of 0.62."""
    if k < 0.15 and len(yy) >= 10:
        return float(np.polyval(np.polyfit(np.sqrt(kk[-10:]), yy[-10:], 7), math.sqrt(k)))
    if len(yy) >= 3:
        (k1, k2, k3), (y1, y2, y3) = kk[-3:], yy[-3:]
        return (y1 * (k - k2) * (k - k3) / ((k1 - k2) * (k1 - k3)) + y2 * (k - k1) * (k - k3) / ((k2 - k1) * (k2 - k3))
                + y3 * (k - k1) * (k - k2) / ((k3 - k1) * (k3 - k2)))
    return yy[-1] + ((yy[-1] - yy[-2]) / (kk[-1] - kk[-2]) if len(yy) > 1 else 0.62) * (k - kk[-1])


def chain(k0, y0, ks, done=(), save=None):
    """Roots along ks (ordered away from k0); done is earlier solutions of the chain, (k, y) nearest k0 first."""
    kk, yy, out = [k0] + [d[0] for d in done], [y0] + [d[1] for d in done], []
    for k in ks:
        yp = predict(kk, yy, k)
        r = track_root(k, yp)
        if r is None:
            print(f"k = {k:g}: no root near y = {yp:.6f}", flush=True)
            break
        y, d = r
        kk.append(k)
        yy.append(y)
        out.append(dict(k=k, y=y, R0=d['R0'], x_s=d['xs'], defect=float(d['d']), y_predicted=yp))
        print(f"k = {k:g}: y = {y:.13f} (predicted {yp:.6f}), R0 = {d['R0']:.10f}", flush=True)
        if save:
            save(out)
    return out


def klist(lo, hi, step):
    return [round(lo + i * step, 10) for i in range(int(round((hi - lo) / step)) + 1)]


def cmd_track():
    """--resume=1 goes on from the rows already in the output folder's file, and writes old and new rows together."""
    k0, y0 = 1 / 3, 0.86115261851204
    up = KW.get("dir", "up") == "up"
    name = "fluid_rings_track_up.csv" if up else "fluid_rings_track_down.csv"
    old = read_csv(os.path.join(KW.get("outdir", HERE), name)) if "resume" in KW else []
    old = sorted(old, key=lambda r: r['k'], reverse=not up)
    ks = klist(0.34, 0.88, 0.01) if up else klist(0.01, 0.33, 0.01)[::-1]
    ks = [k for k in ks if all(abs(k - r['k']) > 1e-9 for r in old)]
    ks = [k for k in ks if k <= float(KW.get('kmax', 1))]
    path = os.path.join(KW.get("outdir", HERE), name)

    def save(new):
        if not MUT:
            write(name, sorted(old + new, key=lambda r: r['k']), path, digits=16)

    new = chain(k0, y0, ks, [(r['k'], r['y']) for r in old], save)
    rows = sorted(old + new, key=lambda r: r['k'])
    if not new:
        save(new)
    for r in rows:
        ref = ec_row(round(r['k'], 4))
        if ref is not None:
            verdict(abs(r['y'] - float(ref['y_s_over_sqrtk'])) < 1e-9 and abs(r['R0'] / float(ref['R0']) - 1) < 1e-7,
                    f"k = {r['k']:g} against fluid_css_ec_branch.csv: dy {abs(r['y'] - float(ref['y_s_over_sqrtk'])):.1e}, "
                    f"dR0 {abs(r['R0'] / float(ref['R0']) - 1):.1e}")


def read_csv(path):
    with open(path) as fh:
        return [{kk: float(v) for kk, v in r.items()} for r in csv.DictReader(fh)]


def read_csv_text(path):
    with open(path) as fh:
        return [{kk: (float(v) if kk != 'kind' else v) for kk, v in r.items()} for r in csv.DictReader(fh)]


def track_rows():
    """k, y of every tracked solution: the start at 1/3 and the two chains."""
    rows = [dict(k=1 / 3, y=0.86115261851204)]
    for d in ("up", "down"):
        rows += read_csv(os.path.join(KW.get("indir", HERE), f"fluid_rings_track_{d}.csv"))
    return sorted(rows, key=lambda r: r['k'])


def analyze(k, y):
    """Level points of V, the largest slope of V against ln r, the largest 2m/r and the most turns of light for one k."""
    P = profile(k, y, mutate=FMUT)
    L, mx = levels(P)
    bg = bg_profile(P)
    Es, tt, i = max_turns(bg, nE=60)
    Emax, tmax, xt = refine_turns(bg, Es, i)
    m2 = 1 - 1 / P['q']
    row = dict(k=k, y=y, x_c=P['xc'], rings=len(L), dips=sum(lv['kind'] == 'dip' for lv in L),
               humps=sum(lv['kind'] == 'hump' for lv in L), max_dVdlnx=mx, max_2m_r=float(np.max(m2)),
               x_at_max_2m_r=float(P['x'][int(np.argmax(m2))]), turns_max=tmax, E_at_turns_max=Emax, x_turn=xt,
               turns_E_inf=float(tt[-1]), drift=P['drift'])
    return row, [dict(k=k, **lv) for lv in L], P


def cmd_scan():
    i, n = (int(t) for t in KW.get("part", "0/1").split("/"))
    rows, lv = [], []
    for j, r in enumerate(track_rows()):
        if j % n != i:
            continue
        try:
            row, L, _ = analyze(r['k'], r['y'])
        except Exception as e:      # noqa: BLE001
            print(f"k = {r['k']:g}: failed, {type(e).__name__}: {e}", flush=True)
            continue
        rows.append(row)
        lv += L
        print(f"k = {row['k']:g}: {row['rings']} level point(s), max dV/dlnx {row['max_dVdlnx']:.4f}, max 2m/r {row['max_2m_r']:.4f}, "
              f"turns {row['turns_max']:.4f} at E = {row['E_at_turns_max']:.3f}, x_c {row['x_c']:.4f}", flush=True)
    d = KW.get("outdir", HERE)
    write("scan part", rows, os.path.join(d, f"fluid_rings_scan_part{i}.csv"))
    if lv:
        write("scan levels part", lv, os.path.join(d, f"fluid_rings_scan_levels_part{i}.csv"))


def cmd_merge():
    """Join the parts of a scan (--indir, files fluid_rings_scan_part<i>.csv) into the tracked tables."""
    d = KW.get("indir", HERE)
    parts = sorted(glob.glob(os.path.join(d, "fluid_rings_scan_part[0-9]*.csv")))
    rows = sorted((r for p in parts for r in read_csv(p)), key=lambda r: r['k'])
    verdict(len(rows) > 0 and len({r['k'] for r in rows}) == len(rows), f"{len(rows)} rows from {len(parts)} parts, one per k")
    tr = track_rows()
    verdict(len(rows) == len(tr), f"every tracked k is scanned: {len(rows)} of {len(tr)}")
    write("fluid_rings_scan.csv", rows)
    write("fluid_rings_track.csv", [dict(k=r['k'], y=r['y'], R0=r.get('R0', float('nan')), x_s=r.get('x_s', float('nan')),
                                         defect=r.get('defect', float('nan'))) for r in tr])
    lv = sorted((r for p in glob.glob(os.path.join(d, "fluid_rings_scan_levels_part[0-9]*.csv")) for r in read_csv_text(p)),
                key=lambda r: r['k'])
    if lv:
        write("fluid_rings_levels_scan.csv", lv)
    else:
        print("no level point at any k")


def cmd_curves():
    """V against r/s along the solution for the k of the graph, read from the tracked solutions."""
    tr = {round(r['k'], 6): r for r in track_rows()}
    rows = []
    for k in CURVE_K:
        r = tr.get(round(k, 6))
        if r is None:
            verdict(False, f"k = {k:g} is not among the tracked solutions")
            continue
        P = profile(k, r['y'], mutate=FMUT)
        for i in sub(P, 160):
            rows.append(dict(k=k, x=P['x'][i], V=P['V'][i], dVdlnx=P['dVdl'][i], m2r=1 - 1 / P['q'][i]))
    write("fluid_rings_curves.csv", rows)


def pdict(x, V, dVdl, q):
    return dict(x=x, V=V, dVdl=dVdl, q=q)


def rest_test(bg, x_r, sigma):
    """Ray at rest at x_r: returns (largest distance from x_r relative to x_r, left the range)."""
    s = ray_ode(bg, x_r, float(bg.V(x_r)), sigma)
    return float(np.max(np.abs(s.y[0] - x_r)) / x_r), bool(s.t_events[0].size), s


def cmd_controls():
    # flat space: no level point, and the angle has a closed form
    bg = bg_flat(MUT)
    x = np.geomspace(1e-3, 1.0, 2000)
    L, mx = levels(pdict(x, 1 / x ** 2 - 1, -2 / x ** 2, np.ones_like(x)))
    verdict(len(L) == 0, f"flat space: {len(L)} level points of V = 1/x^2 - 1 (none expected)")
    worst = 0.0
    for E in (0.5, 2.0, 30.0):
        a, xt = side_angle(bg, E)
        worst = max(worst, abs(a - math.acos(1 / math.sqrt(1 + E * E))), abs(xt - 1 / math.sqrt(1 + E * E)))
    verdict(worst < 1e-8, f"flat space: angle and turning point against acos(1/sqrt(1+E^2)) and 1/sqrt(1+E^2): worst {worst:.1e}")
    a, xt = side_angle(bg, 300.0)
    verdict(abs(a - math.pi / 2) < 2 / 300.0, f"flat space: a ray with large E sweeps {a:.5f} on each side, pi/2 = {math.pi / 2:.5f}")
    ah, dr, ok = hamilton_angle(bg, 2.0, 0.9)
    verdict(abs(ah - 2 * side_angle(bg, 2.0, 0.9)[0]) < 1e-9 and ok, f"flat space: Hamilton equations against the effective potential, difference {abs(ah - 2 * side_angle(bg, 2.0, 0.9)[0]):.1e}")
    # the static black hole, M = 1
    x = np.geomspace(2.05, 200.0, 20000)
    sg = -1.0 if MUT == 'schw' else 1.0
    f_ = 1 - sg * 2 / x
    V = f_ / x ** 2
    dV = x * (sg * 2 / x ** 2 / x ** 2 - 2 * f_ / x ** 3)
    L, mx = levels(pdict(x, V, dV, 1 / f_))
    ok = len(L) == 1 and L[0]['kind'] == 'hump' and abs(L[0]['x'] - 3) < 1e-7 and abs(L[0]['V'] - 1 / 27) < 1e-12
    verdict(ok, f"static black hole: {len(L)} level point(s)" + (f", {L[0]['kind']} at r = {L[0]['x']:.9f} M, V = {L[0]['V']:.12f} (1/27 = {1 / 27:.12f})" if L else ""))
    one = np.ones_like(x)
    bgs = Bg(x, V, dV, one, one, 0 * x, 0 * x)
    bgs.xhi = 150.0
    if L:
        d0, left0, _ = rest_test(bgs, L[0]['x'], 20.0)
        verdict(d0 < 1e-6 and not left0, f"static black hole: a ray at rest at the level point stays (moves {d0:.1e} in sigma = 20)")
        d1, left1, s1 = rest_test(bgs, L[0]['x'] * 1.003, 400.0)
        verdict(d1 > 1.0 or left1, f"static black hole: a ray at rest 0.3% outside it leaves (moves {d1:.2f} in sigma = {s1.t[-1]:.0f})")
    # a planted dip and hump: rays rest on the dip's neighbourhood and leave the hump
    x = np.geomspace(0.3, 30.0, 6000)
    amp = 0.0 if MUT == 'planted' else 0.08
    V = 0.2 / x ** 2 + amp * np.sin(6 * np.log(x))
    dV = -0.4 / x ** 2 + 6 * amp * np.cos(6 * np.log(x))
    L, mx = levels(pdict(x, V, dV, np.ones_like(x)))
    kinds = [lv['kind'] for lv in L]
    verdict(len(L) >= 2 and kinds[0] != kinds[1], f"planted ripple: {len(L)} level points, kinds {kinds[:4]}")
    if len(L) >= 2:
        one = np.ones_like(x)
        bgp = Bg(x, V, dV, one, one, 0 * x, 0 * x)
        dip = next(lv for lv in L if lv['kind'] == 'dip')
        hump = next(lv for lv in L if lv['kind'] == 'hump')
        d2, left2, _ = rest_test(bgp, dip['x'] * 1.02, 300.0)
        verdict(d2 < 0.05 and not left2, f"planted ripple: a ray at rest beside the dip stays near it (largest excursion {d2:.3f} of r)")
        d3, left3, _ = rest_test(bgp, hump['x'] * 1.02, 300.0)
        verdict(d3 > 0.3 or left3, f"planted ripple: a ray at rest beside the hump leaves (moves {d3:.2f} of r)")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if "cmd_" + cmd not in globals():
        sys.exit(__doc__)
    globals()["cmd_" + cmd]()
    print("FAILED" if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
