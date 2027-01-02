#!/usr/bin/env python3
"""The solved field of the held states against the weight of loop_second_round.py along a closed curve, D 4 (notes/LOOP_SECOND_ROUND.md section 8, #1326).

The region lies in one rest: between a line after the last reversal and one before the next, from a curve ln(r/T) = z out to the light cone. W is r^(n/2) front(chi) times
(y - 1 at given r and phi, less the two exact reversals and their cross term). If W is a linear wave there, the flux round the region against phi = v^(-lam) (1 + O(v)), in units of the
tails' closed form, is
    curve + line at the end - line at the start = - c/c_t,
since the ray on which a held field is pushed runs through the region; c is the misfit that the push makes up for, 0 at a solution. The cone adds nothing: the integrals along the two
lines are finite parts there. So 1 + that sum is the gain again, from the field alone.

  loop_closed_curve.py front [--mutate=power|well]   the variable and its potential against the linearized field equations at one exact reversal, n = 1.4 to 6. Exits 1 on a miss
  loop_closed_curve.py planted [--mutate=sign|mass]  a smooth linear wave in place of the solved field: the sum must vanish. Exits 1 when it does not
  loop_closed_curve.py obeys DIR [NAME ...] [--cross=0]   the wave equation on the solved field itself, along lines at the distances 1.3, 1.6 and 2 from both reversals:
                                                     what is left of it, rms over the line, against the size of its potential term. cross=0: without the cross term of the two reversals
  loop_closed_curve.py run DIR [NAME ...] [--depths=1.5] [--cut=after,before] [--sub=80]   DIR/*.pkl, the 28 states of raw3 I1326-gainheld-mac; rows to loop_closed_curve.csv.
                                                     The farthest curve that fits is added. One to two minutes per state
  loop_closed_curve.py table [--mutate=swap]         what came back against the measured gain, also with the area w of each field in c_t. Exits 1: the bar of 0.03 is missed
Float64, one process."""
import csv
import glob
import math
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import loop_second_round as loop  # noqa: E402
import rest_gain_held as held  # noqa: E402
import rest_held as rh  # noqa: E402
import rest_length as rl  # noqa: E402
sys.argv = argv
CSV, S = os.path.join(HERE, "loop_closed_curve.csv"), rl.S4
A0 = math.atanh(1 / S)
CROSS = float(KW.get("cross", "1"))
CA, SA, R2 = math.cosh(A0), math.sinh(A0), math.sqrt(2)


def rays(q, sub):
    """every outgoing ray of a half period as (s, ln r, f = sqrt2 |phi| with the sign of this rest, y - 1), and the center's course and origin of the plane as in rest_gain_held"""
    from scipy.interpolate import CubicSpline
    up, h, out, edge, Gb = -np.sign(q.H[0][0]), q.h, [], [], []
    for j, fl in enumerate(q.f):
        H, g = q.H[j], fl.g
        x = np.r_[np.linspace(math.log(g.X1) - 2.5, 0, 900)]
        M = g.matrix(np.exp(x))
        for i in range(sub):
            if i:
                H = fl.evolve(H, h / q.S / sub, 1e-10)[0]
            s = (j + i / sub) * h / q.S
            _, G, gb = g.terms(H)
            f = up * R2 * (g.P @ H)
            out.append((s, x - s, M @ f, M @ (G / gb - 2)))
            edge.append(f[-1])
            Gb.append((gb[-1], f[0]))
    s, k, Gb = np.array([r[0] for r in out]), np.arange(-2, 4), np.array(Gb).T

    def periodic(v, sign):
        return CubicSpline(np.concatenate([s + j * h for j in k]), np.concatenate([sign ** abs(j) * np.array(v) for j in k]))
    e, gb, mid = periodic(edge, -1), periodic(Gb[0], 1), periodic(Gb[1], -1)
    z, t, y = np.linspace(-h / 2, h / 2, 10001), np.linspace(0, h, 6001), np.linspace(0, 2 * h, 24001)
    a = z[np.argmax(e(z, 1))]
    fixed = -a + e(a) + h * S / 2
    w = CubicSpline(y, 2 * np.exp(-y) / gb(y)).antiderivative()
    return out, mid(t), np.log(w(h) / (1 - math.exp(-h)) - w(t)) - fixed, fixed


def solved(path, sub):
    """points of the rest as functions: for a path g(X, T) = 0 its crossings with all rays, as X, T, y - 1"""
    rh.Held.P = tuple(map(float, pickle.load(open(path, "rb"))["P"]))
    q = rh.load(path)
    lines, f0, L0, fixed = rays(q, sub)
    h, d, R = q.h, q.h, []
    for k in (-1, 0):                                                              # the rest before the push belongs to the half period before it
        for s, lnr, f, y in lines:
            X, T = R2 * (lnr - k * h - fixed), R2 * f * (-1)**k + d * S / R2
            c0, c1 = T * CA - X * SA - d, d - T * CA - X * SA
            i = np.arange(X.size)
            a = np.argmin(np.where(i < X.size, c0, 9)) if c0.min() < 1.2 else 0
            b = a + np.argmin(c1[a:]) if c1[a:].min() < 1.2 else X.size - 1
            i = np.arange(a, b + 1)
            i = i[(c0[i] > 0.8) & (c1[i] > 0.8)]                                  # before and behind the reversals the two coordinates of the plane fold
            if i.size > 12:
                i = np.arange(i[0], i[-1] + 1)
                R.append(plain(X[i], T[i], y[i], c0[i], c1[i]))
    return h, q.A, (f0, L0), R


def cross(R, g):
    """where the rays cross g = 0, by a polynomial through eight points"""
    out = []
    for X, T, y in R:
        v = g(X, T)
        i = np.flatnonzero(v[:-1] * v[1:] <= 0)
        for k in i[:1]:
            a = min(max(0, k - 3), len(v) - 8)
            m = slice(a, a + 8)
            if len(v[m]) == 8 and np.all(np.diff(v[m]) * np.sign(v[k + 1] - v[k]) > 0):
                u = v[m] / abs(v[m]).max()
                out.append(np.linalg.solve(np.vander(u, 8), np.c_[X[m], T[m], y[m]])[-1])
    return np.ascontiguousarray(np.array(out).T)


def tail(c):
    u = 1 / np.cosh(c)**2
    return -2 * u / (2 + u)


def well(x, least):
    """the potential for y - 1 at fixed r and phi (`front`): 2/sinh^2 - 3/(4 cosh^2). Below the distance `least`, which the region does not reach, it levels off"""
    x = np.minimum(least + 0.15 * np.logaddexp(0, (x - least) / 0.15), 30)
    return 2 / np.sinh(x)**2 - 0.75 / np.cosh(x)**2


class Panel:
    """Chebyshev points between two values of v"""

    def __init__(o, a, b, N):
        k = np.pi * (np.arange(N) + 0.5) / N
        o.a, o.b, o.v, o.w = a, b, a + (b - a) * (1 - np.cos(k)) / 2, (-1.0)**np.arange(N) * np.sin(k)
        D = (o.w[None, :] / o.w[:, None]) / (o.v[:, None] - o.v[None, :] + np.eye(N))
        D -= np.diag(np.diag(D))
        o.D = D - np.diag(D.sum(1))

    def row(o, v):
        d = v - o.v
        k = np.abs(d) < 1e-14
        c = k.astype(float) if k.any() else o.w / d
        return c / c.sum()


class Weight:
    """phi = v^(-lam) g(U, v) with g = 1 on the cone, in the region alone: along U from given data on the ray where the region begins. Any data give the same flux for a wave"""

    def __init__(q, h, cut, Umax, vmax, lam=None, start=None, N=(12, 30), middle=1.3, sign=1.0, m2=1.5, tol=1e-10, cuts=None):
        import mpmath as mp
        from scipy.integrate import solve_ivp
        U0 = 2 * (h + cut[0]) * math.exp(-A0)
        base = loop.Dual(2.0, h, 1.05 * vmax * U0, m2=m2)
        q.d, q.R0, q.norm, q.lam = h, base.R0, base.norm, base.lam if lam is None else lam
        q.cut, q.sign, q.m2, q.near = cuts or cut, sign, m2, min(middle, vmax / 2)
        A, B = q.panels = Panel(0.0, q.near, N[0]), Panel(q.near, vmax, N[1])
        q.v, n = np.r_[A.v, B.v], sum(N)
        # v^lam int_0^v s^(-lam) f(s) ds: the finite part, exact for polynomials on the first panel, and a plain integral from there on
        with mp.workdps(50):
            x, L = [mp.mpf(float(v / q.near)) for v in A.v], mp.mpc(q.lam)
            V = mp.matrix([[a**j for j in range(N[0])] for a in x])
            J = mp.matrix([[a**(j + 1) / (j + 1 - L) for j in range(N[0])] for a in x + [mp.mpf(1)]])
            J = np.array((J * V**-1).tolist(), complex) * q.near
        q.J = np.zeros((n, n), complex)
        q.J[:N[0], :N[0]] = J[:-1]
        g, w = np.polynomial.legendre.leggauss(40)
        for i, v in enumerate(B.v):
            q.J[N[0] + i, :N[0]] = (v / q.near)**q.lam * J[-1]
            s, c = (q.near + v) / 2 + (v - q.near) / 2 * g, (v - q.near) / 2 * w
            q.J[N[0] + i, N[0]:] = sum(a * (v / b)**q.lam * B.row(b) for a, b in zip(c, s))
        g0 = base.parts(np.full(n, U0), q.v)[0] if start is None else start(q.v).astype(complex)
        q.sol = solve_ivp(q.slope, (U0 * 0.995, Umax), g0, method="DOP853", rtol=tol, atol=tol, dense_output=True).sol

    def V(q, c, k):
        return q.sign * well(c, 0.75 * q.cut[k])

    def slope(q, U, g):
        c0, c1 = (U * math.exp(A0) - q.v * math.exp(-A0)) / 2 - q.d, q.d - (U * math.exp(-A0) - q.v * math.exp(A0)) / 2
        return -0.25 * (q.J @ ((q.m2 + q.V(c0, 0) + q.V(c1, 1)) * g))

    def parts(q, U, v):
        out, n = [], q.panels[0].v.size
        for a, b in zip(np.broadcast_to(U, np.shape(v)), v):
            g = q.sol(a)
            s = q.slope(a, g)
            o, i = (q.panels[0], slice(0, n)) if b < q.near else (q.panels[1], slice(n, None))
            c = o.row(b)
            G = c @ g[i]
            H = b * (c @ (o.D @ g[i])) - q.lam * G
            out.append((G, H, a * (c @ s[i]) - H - q.lam * G))
        return np.array(out).T

    at = loop.Dual.at


def front(x):
    """(1 + sech^2/n)^2 / tanh: y - 1 at fixed r and phi, times r^(n/2) and this, obeys the wave equation with `well`, n = 2"""
    return (1 + 0.5 / np.cosh(x)**2)**2 / np.tanh(x)


def grown(x, k=4.5, terms=14):
    """e^(-k x) times the solution of f'' = (k^2 + well) f that grows like e^(k x): the next reversal's tail near the last one"""
    f = [1.0]
    for j in range(1, terms):
        f.append(sum(i * (8 + 3 * (-1)**i) * f[j - i] for i in range(1, j + 1)) / (-4 * j * (k - j)))
    return sum(a * np.exp(-2 * j * x) for j, a in enumerate(f))


def plain(X, T, y, c0, c1):
    """X, T on the flat plane, and W / r^(n/2) = front (y - 1 - both exact reversals - their cross term). c0, c1: distances on the plane of r and phi, ln(2 cosh) of the true ones"""
    x0, x1 = (np.arccosh(np.exp(c) / 2) for c in (c0, c1))
    m0, m1 = x0 - c0, x1 - c1

    def cross_term(c, x, m):
        return -4 * np.exp(-2 * c) * (np.exp(4.5 * m) * grown(x) / front(x) - 1)
    near = np.real(loop.rise((c1 - c0) / 0.5))
    both = near * cross_term(c1, x0, m0) + (1 - near) * cross_term(c0, x1, m1)
    return X + SA * (m0 + m1), T + CA * (m0 - m1), front(x0) * front(x1) * np.exp(-(m0 + m1) / 2) * (y - tail(x0) - tail(x1) - CROSS * both)


class Joined:
    """a polynomial near the cone, a spline farther in"""

    def __init__(o, near, far, at):
        o.near, o.far, o.at = (near, near.deriv()), far, at

    def __call__(o, v, slope=0):
        return np.where(v < o.at, o.near[slope](v), o.far(v, slope))


class Region:
    def __init__(o, h, wave, curve, cut, **kw):
        """wave(kind, offset): X, T and W / r^(n/2) on the curve (kind 2) or on a line (0 after the last reversal, 1 before the next), moved by offset across it"""
        o.h, o.d, o.cut, o.wave, o.curve = h, h, cut, wave, curve
        x, t = curve
        i = (t * CA - x * SA - h > cut[0] - 0.15) & (h - t * CA - x * SA > cut[1] - 0.15)
        o.q = Weight(h, cut, 1.01 * (t - x)[i].max(), 1.01 * (-x - t)[i].max(), **kw)

    def sides(o, degree=18, near=1.0):
        d, q, e = o.d, o.q, 0.01
        # the curve
        X, T, P = o.wave(2, 0.0)
        (Xa, Ta, Pa), (Xb, Tb, Pb) = o.wave(2, -e), o.wave(2, e)
        lo, hi = max(T.min(), Ta.min(), Tb.min()), min(T.max(), Ta.max(), Tb.max())
        from scipy.interpolate import CubicSpline, make_interp_spline

        def along(x, t, p):
            i = np.argsort(t)
            return CubicSpline(t[i], np.c_[x, p][i])
        C, Ca, Cb = along(X, T, P), along(Xa, Ta, Pa), along(Xb, Tb, Pb)
        from scipy.optimize import brentq
        ta = brentq(lambda t: t * CA - C(t)[0] * SA - d - o.cut[0], lo, hi)
        tb = brentq(lambda t: d - t * CA - C(t)[0] * SA - o.cut[1], lo, hi)
        g, w = np.polynomial.legendre.leggauss(300)
        t = (ta + tb) / 2 + (tb - ta) / 2 * g
        x, dx, xa, xb = C(t), C(t, 1), Ca(t), Cb(t)
        E = np.exp(x[:, 0] / R2)
        P, PX = x[:, 1] * E, ((xb[:, 1] - xa[:, 1]) / (xb[:, 0] - xa[:, 0]) + x[:, 1] / R2) * E
        PT = (dx[:, 1] + x[:, 1] * dx[:, 0] / R2) * E - PX * dx[:, 0]
        phi, fX, fT = q.at(x[:, 0], t)
        total = -(tb - ta) / 2 * np.sum(w * (P * fX - phi * PX + (P * fT - phi * PT) * dx[:, 0]))
        # the two lines, from the curve to the cone; v = -X - T is the distance from the cone
        ends = []
        for kind, tc, sign in ((1, tb, 1), (0, ta, -1)):
            vc = -C(tc)[0] - tc
            fits = []
            for off in (-e, 0.0, e):
                X, T, P = o.wave(kind, off)
                i = np.argsort(-X - T)
                v, P = (-X - T)[i], P[i]
                i, m = (v > -0.05) & (v < vc + 0.6), min(vc, near)
                j = i & (v < 1.1 * m)
                fits.append(Joined(np.polynomial.Chebyshev.fit(v[j], P[j], min(degree, j.sum() // 2), domain=[0, m]), make_interp_spline(v[i], P[i], k=5), 0.8 * m))
            # at fixed place along the line, v changes across it: line 1: v = e^-a (tau' ...), see `place`
            slope = -1 if kind else 1

            def smooth(v, fits=fits, kind=kind, slope=slope):
                tau = (d - o.cut[1]) if kind else (d + o.cut[0])                   # T cosh a +- X sinh a on the line
                X, T = place(kind, tau, v)
                E = np.exp(X / R2)
                G, H, Gz = q.parts(T - X, v)
                phi, dv, dU = v * G, H, v * (Gz + H + q.lam * G) / (T - X)          # times v^(-1-lam) norm
                fX, fT = -dU - dv, dU - dv
                f_tau = fT * CA + slope * fX * SA
                P = fits[1](v)
                # change of P across the line at fixed place xi: along it v moves by -e^(slope a) per unit of tau
                shift = math.exp(slope * A0)
                across = (fits[2](v) - fits[0](v)) / (2 * e) - shift * fits[1](v, 1)
                P_tau = E * (across + slope * SA / R2 * P)
                return P * E * f_tau - phi * P_tau
            U0 = place(kind, (d - o.cut[1]) if kind else (d + o.cut[0]), np.array([0.0]))
            v1 = min(vc / 2, 0.7 * min(vc, near), q.R0 / ((U0[1] - U0[0])[0] + 1) * 0.95)
            # - int (P phi_tau - phi P_tau) dxi from the curve to the cone; dxi = -dv e^(-+a)... the line's own length
            ends.append(sign * loop.finite(q, smooth, v1, out=vc) * q.norm * length(kind))
        unit = loop.target(2.0, o.h)
        o.ta, o.tb, o.C = ta, tb, C
        return total / unit, ends[0] / unit, ends[1] / unit


def place(kind, tau, v):
    """X, T on the line T cosh a +- X sinh a = tau (+ for kind 1) at the distance v from the cone"""
    s = 1 if kind else -1                                                          # X = -T - v
    T = (tau + s * v * SA) / (CA - s * SA)
    return -T - v, T


def length(kind):
    """-d xi / d v along the line with the sign of a path from the curve to the cone, xi = X cosh a +- T sinh a"""
    X, T = place(kind, 1.0, np.array([0.0, 1.0]))
    xi = X * CA + (1 if kind else -1) * T * SA
    return xi[1] - xi[0]                                                           # - int_{v_c}^0 F (d xi/dv) dv = (d xi/dv) int_0^{v_c} F dv


def path(course, h, z):
    """the curve ln(r/T) = z: X against the field coordinate T"""
    from scipy.interpolate import CubicSpline
    f, L = course
    i = np.unique(np.linspace(0.02 * len(f), 0.98 * len(f), 300).astype(int))
    line = CubicSpline(f[i], L[i])
    return lambda T: R2 * (line(np.clip((T - h * S / R2) / R2, f[i[0]], f[i[-1]])) + z)


def front_check():
    """the equations of period_closure.scatter for a = ln r^n, g = -sqrt2 n phi and v = ln(conformal factor / r), all times e^(ik theta); y at given r and phi from them"""
    from scipy.integrate import solve_ivp
    worst = 0.0
    for n in (1.4, 2.0, 3.0, 4.0, 6.0):
        for K in (1.3, 4.0, 3j):
            s = math.sqrt(n + 1)
            k = K + 0.5j * s

            def rhs(c, z, n=n, k=k, s=s):
                T, (a, a1, g, g1, v) = math.tanh(c), z
                v1 = (1j * k * a1 - (1j * k * a * T + s * a1) / n - 1j * k * v * T - (1j * k * g * s * T + g1) / n) / s
                a2 = k * k * a + 2 * (s * 1j * k * a + T * a1) / n + 2 * (1j * k * v * s + v1 * T) + 2 * (1j * k * g + s * T * g1) / n
                return [a1, a2, g1, -k * k * g - 1j * k * a + s * 1j * k * g + s * T * a1 - T * g1, v1]

            def constraint(z, n=n, k=k, s=s):
                return -(rhs(0.9, z)[1] + k * k * z[0]) + 2 * s * 1j * k * z[0] - 2 * math.tanh(0.9) * z[1] - 2 * n * z[4]
            z = np.array([0.3 + 0.2j, -0.5, 0.7j, 0.4, 0])
            one = z + np.array([0, 0, 0, 0, 1])
            z = z + np.array([0, 0, 0, 0, 1]) * (-constraint(z) / (constraint(one) - constraint(z)))
            f = solve_ivp(rhs, (0.9, 3.2), z, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True).sol

            def W(c, n=n, k=k, s=s, f=f):
                (a, a1, g, g1, v), T = f(c), math.tanh(c)
                E = s * s - T * T
                dy = n * n / E * (2 * v + (2 * T * a1 - 2j * s * k * a) / E) + 2 * n * T * (1 - T * T) / E**2 * (s * g + a) / T
                return (1 + (1 - T * T) / n)**(3 if KW.get("mutate") == "power" else 2) / T * math.sqrt(math.cosh(c)) * dy
            for c in (1.0, 1.5, 2.0, 3.0):
                e = 2e-3
                p = [W(c + i * e) for i in (-2, -1, 0, 1, 2)]
                got = (-p[0] + 16 * p[1] - 30 * p[2] + 16 * p[3] - p[4]) / 12 / e**2 / p[2] + K * K - (2 - n / 4)
                worst = max(worst, abs(got - (2 / math.sinh(c)**2 - (1.0 if KW.get("mutate") == "well" else 0.75) / math.cosh(c)**2)))
    return 0 if rl.verdict(worst < 1e-4, f"the potential 2/sinh^2 - 3/(4 cosh^2) for every n and every wave, within {worst:.0e}") else 1


def planted():
    """a wave that is smooth at the cone and obeys the equation with both reversals, from data on the first ray"""
    C, ok, mut = loop.courses(), True, KW.get("mutate")
    for r in held.rows():
        if r["field"] not in ("solution 2", "4.505_4.811"):
            continue
        h, c, cut = float(r["h"]), C[r["field"]], cuts(float(r["h"]), float(r["wait"]))
        t = np.linspace(0, 0.8, 4001)
        for z in (1.5, 2.0):
            X = path((np.interp(t, held.SHARE, c[0]), np.interp(t, held.SHARE, c[1])), h, z)
            T = np.linspace(-1.5, h * S / R2 + 4, 700)
            T = T[-X(T) - T > 0.05]
            other = Weight(h, (cut[0] - 0.5, cut[1]), 40.0, 9.0, lam=0.0, start=lambda v: np.cos(0.8 * v) * np.exp(-0.2 * v), cuts=cut, N=(14, 90))

            def wave(kind, off, X=X, T=T, h=h, other=other, cut=cut):
                if kind == 2:
                    x = X(T) + R2 * off
                    i = (T * CA - x * SA - h > cut[0] - 0.3) & (h - T * CA - x * SA > cut[1] - 0.6)
                    x, tt = x[i], T[i]
                else:
                    x, tt = place(kind, (h - cut[1] if kind else h + cut[0]) + off, np.linspace(1e-9, 8.5, 400))
                return x, tt, np.real(other.at(x, tt)[0]) * np.exp(-x / R2)
            g = Region(h, wave, (X(T), T), cut, **{"sign": {"sign": -1.0}, "mass": {"m2": 2.0}}.get(mut, {}))
            got = [g.sides(degree=k, near=a) for a, k in FITS]                     # read as in `run`. The planted wave has a joint at v = 1.3, which the third fit crosses
            v = np.median(np.real(got), 0) + 1j * np.median(np.imag(got), 0)
            off = abs(sum(v)) / max(map(abs, v))
            ok &= off < 3e-3
            print(f"{r['field']}, z {z}: curve {rl.show(v[0])}, lines {rl.show(v[1])} and {rl.show(v[2])}, sum over the largest {off:.1e}", flush=True)
    return 0 if rl.verdict(ok, "the flux round the curve vanishes within 3e-3 of its largest side") else 1


FITS = ((0.7, 14), (1.0, 18), (1.5, 20), (1.0, 13))                               # up to which distance from the cone the field is a polynomial, and its degree


def cuts(h, wait):
    """how far from the two reversals the lines stand: the second one behind the ray of the push on the cone, both apart from each other there"""
    return min(2.2, h / S - 0.2), min(2.2, R2 * math.exp(-A0) * wait - 0.25)


def rows_of(name, h, A, course, R, cut, depths):
    """for every depth the sides, and the gain that comes back: the median over the fits at the cone, and how far the third nearest of the four is from it"""
    line = path(course, h, 0.0)
    X, T = (v[0] for v in place(1, h - cut[1], np.array([0.0])))
    far = (X - line(T)) / R2 - 0.5                                                 # 0.5 in ln(r/T) inside the cone where it meets the line before the next reversal
    for z in [v for v in depths if v < far - 0.15] + [far]:
        curve = path(course, h, z)

        def wave(kind, off, curve=curve):
            return cross(R, [lambda X, T: T * CA - X * SA - h - cut[0] - off, lambda X, T: T * CA + X * SA - h + cut[1] - off, lambda X, T: X - curve(T) - R2 * off][kind])
        t = np.linspace(-1, h * S / R2 + 2, 200)
        t = t[-curve(t) - t > 0.05]
        g = Region(h, wave, (curve(t), t), cut)
        got = [g.sides(degree=k, near=v) for v, k in FITS]
        G = np.array([1 + sum(v) for v in got])
        gain = complex(np.median(G.real), np.median(G.imag))
        x, tt, w = wave(2, 0.0)
        i = (tt > g.ta) & (tt < g.tb)
        yield dict(field=name, h=f"{h:.6f}", A=f"{A:.6f}", after=f"{cut[0]:.2f}", before=f"{cut[1]:.2f}", depth=f"{z:.3f}", far=int(z == far), wave=f"{math.sqrt(np.mean(w[i]**2)):.4f}",
                   curve=got[1][0], end=got[1][1], start=got[1][2], gain=gain, spread=f"{np.sort(np.abs(G - gain))[2]:.4f}")


def run(directory, names):
    old = {r["field"]: r for r in held.rows()}
    out = []
    for p in sorted(glob.glob(os.path.join(directory, "*.pkl")), key=lambda p: float(pickle.load(open(p, "rb"))["h"])):
        d = pickle.load(open(p, "rb"))
        h, A = float(d["h"]), float(d["A"])
        name = held.name(h, A)
        if names and name not in names:
            continue
        _, _, course, R = solved(p, int(KW.get("sub", 80)))
        u, cut = held.value(old[name], "measured"), tuple(float(v) for v in KW["cut"].split(",")) if "cut" in KW else cuts(h, float(old[name]["wait"]))
        for r in rows_of(name, h, A, course, R, cut, [float(v) for v in KW.get("depths", "1.5").split(",")]):
            print(f"{name:12s} lines {r['after']} {r['before']} z {r['depth']}: wave {r['wave']}; gain {rl.show(r['gain'])} +- {r['spread']}, measured {rl.show(u)}, off by {abs(r['gain'] - u):.3f}", flush=True)
            for k in ("curve", "end", "start", "gain"):
                r[k + "_size"], r[k + "_turns"] = held.parts(r.pop(k))
            out.append(r)
            if not names:
                with open(CSV, "w", newline="") as f:
                    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
                    w.writeheader()
                    w.writerows(out)
    return 0


def table():
    """the farthest curve of every field against the measured gain, and against 1 - (c/c_t) f, f the part of c_t that comes from the area w in the place of w0"""
    rows = list(csv.DictReader(open(CSV)))
    far = {r["field"]: r for r in rows if r["far"] == "1"}
    H = [r for r in held.rows() if r["field"] in far]
    back = [held.value(far[r["field"]], "gain") for r in H]
    if KW.get("mutate") == "swap":
        back = back[1:] + back[:1]
    u = np.array([held.value(r, "measured") for r in H])
    h, w, back, spread = (np.array(v) for v in ([float(r["h"]) for r in H], [float(r["w"]) for r in H], back, [float(far[r["field"]]["spread"]) for r in H]))
    k = np.array([held.value(r, "calculated") for r in H])
    f = np.exp((h + 1j * math.pi) * (1 / w - 1 / (2 * A0)) * math.log(math.sqrt(1.5) * 2 * math.exp(math.atanh(S / 3)) / (S - 1)))
    for r, a, b, c, e in zip(H, u, back, 1 - (1 - u) * f, spread):
        depth = [held.value(q, "gain") for q in rows if q["field"] == r["field"] and float(q["depth"]) > 1.4]
        print(f"| {r['field']} | {rl.show(a)} | {rl.show(b)} | {abs(b - a):.3f} | {abs(b - c):.3f} | {max(abs(p - depth[-1]) for p in depth):.3f} | {e:.3f} |")
    good = spread < 0.05
    low = good & (h < 5.66)
    rms = lambda v: float(np.sqrt(np.mean(np.abs(v)**2)))  # noqa: E731
    for text, i in (("all read within 0.05", good), ("of these below solution 3", low), ("the others", good & ~low)):
        print(f"{text}, {i.sum()} fields: rms of what came back less measured {rms((back - u)[i]):.3f}, with the area w {rms((back - 1 + (1 - u) * f)[i]):.3f}; the gain from the center {rms((k - u)[i]):.3f};"
              f" within 0.03 {int((abs(back - u)[i] < 0.03).sum())}")
    return 0 if rl.verdict((abs(back - u)[good] < 0.03).sum() >= 24, "24 fields within 0.03") else 1


def obeys(directory, names):
    from scipy.interpolate import make_interp_spline
    for p in sorted(glob.glob(os.path.join(directory, "*.pkl")), key=lambda p: float(pickle.load(open(p, "rb"))["h"])):
        d = pickle.load(open(p, "rb"))
        name = held.name(float(d["h"]), float(d["A"]))
        if name not in (names or ["solution 2", "solution 3"]):
            continue
        h, _, _, R = solved(p, int(KW.get("sub", 36)))
        for kind in (0, 1):
            for c in (1.3, 1.6, 2.0):
                e, rows = 0.06, []
                for off in (-2 * e, -e, 0, e, 2 * e):
                    X, T, P = cross(R, lambda X, T, off=off: T * CA + (X if kind else -X) * SA - h + ((c - off) if kind else -(c + off)))
                    i = np.argsort(-X - T)
                    i, side = i[(-X - T)[i] < 2.4], 1 if kind else -1
                    xi = X[i] * CA + side * T[i] * SA
                    rows.append(make_interp_spline(-xi, P[i] * np.exp(X[i] / R2), k=5))
                X, T = place(kind, (h - c) if kind else h + c, np.linspace(0.2, 2.0, 40))
                x = -(X * CA + (1 if kind else -1) * T * SA)
                f = [r(x) for r in rows]
                a = T * CA - X * SA - h, h - T * CA - X * SA
                V = sum(2 / np.sinh(v)**2 - 0.75 / np.cosh(v)**2 for v in a) * f[2]
                left = (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / 12 / e**2 - rows[2](x, 2) - 1.5 * f[2] - V
                rms = lambda v: float(np.sqrt(np.mean(v**2)))  # noqa: E731
                print(f"{name}, {'before the next' if kind else 'after the last'} reversal, distance {c}: left {rms(left):.1e}, potential term {rms(V):.1e}, mass term {rms(1.5 * f[2]):.1e}", flush=True)
    return 0


if __name__ == "__main__":
    todo = {"front": front_check, "planted": planted, "table": table}
    reads = {"run": run, "obeys": obeys}
    sys.exit(reads[ARGS[0]](ARGS[1], ARGS[2:]) if len(ARGS) > 1 and ARGS[0] in reads else todo[ARGS[0]]() if len(ARGS) == 1 and ARGS[0] in todo else __doc__)
