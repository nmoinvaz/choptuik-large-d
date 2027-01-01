#!/usr/bin/env python3
"""complex_dimension.py: the echoing solutions at complex dimension D, and the points where two of them join (#1326; notes/COMPLEX_DIMENSION.md).

The double-null equations of Reiterer and Trubowitz in the form of Ecker, Ecker and Grumiller (solver/rt/rt_shoot_check.py), typed again for complex D, mu and
fields.  y = (w1, w2+, w2-, w3+, w3-, w4+, w4-) on Nt times t of half an echo, x = xi:  with q = mu L y + x B(y, y),
    2 mu x w1' = -q0,   mu (1 - x) p' = -q/x + mu p + p_t,   mu (1 + x) m' = -q/x - mu m - m_t     (p, m: the + and - fields of 2, 3, 4).
L and B are polynomials in D, and nothing here takes a conjugate or a real part, so the period T is an analytic function of D (`check` tests that).
Shooting over intervals of x, power series at the center x = 0 and at the light cone x = 1, Newton with exact derivatives.

The path: artanh x = exp(i theta) w with theta = arg mu, and the line of times t = t' + i b(x), b = Im ln((1 + x)/(1 + x0))/mu.  On it the waves
exp(i k (t + ln(1 - x)/mu)) and exp(i k (t - ln(1 + x)/mu)) keep their size; on real x the high harmonics grow like exp(k theta ln(..)/|mu|) and swamp the solve.

    complex_dimension.py check [--mutate=conj|rate|rts]    solution 2 near D 4 on 40 times: the stored period; dT/dD the same along the real and the imaginary
                                                          direction; T(conj D) = conj T(D).  conj: one term with conj(D); rate: L[6, 6] off by 1e-3; rts: the
                                                          start's mu off by 1e-3 and the equations solved for nothing (no Newton step)
    complex_dimension.py plant [--mutate=outside|pole]     the same walker on a planted pair of solutions that join at a known D*: once around gives the other one,
                                                          twice around the first, a loop beside D* the first; outside: the loop is moved off D*; pole: no join
    complex_dimension.py walk IN OUT KIND P1 P2 .. [--Nt=] from a state file through the points P (complex) in D (KIND D) or in the period (KIND T)
    complex_dimension.py join IN OUT                       from a state near a joining point: the zero of dD/dT, D*, T* and the second derivative
    complex_dimension.py moved IN [--by=1e-3]              the solution of a state file from a start with the period moved by this share; exit 1 when it does not come back
    complex_dimension.py state OUT [--Nt=48]               the state file of solution 2 at D 4 from complex_dimension_start.csv
    complex_dimension.py kind [--mutate=swap]              a square root: near the joining point D is a polynomial in T; swap: T as a polynomial in D, which fails
    complex_dimension.py second [--mutate=cut]             a fit: the next joining point on the partner's sheet, near real D 4; cut: the root's cut laid across the walk
    complex_dimension.py lowd                              the period below D 4 from D 4 to 8, with the known root and without, and the same for a planted root
    complex_dimension.py table NAME=LOG+LOG.. ..           the walks' printed points to complex_dimension_walks.csv
    complex_dimension.py points NAME=LOG ..                the joining points that `join` printed to complex_dimension_points.csv
    complex_dimension.py plot [--check]                    complex_dimension.svg from the tables; --check: the stored file is what the tables give
CORES=n runs the intervals on n threads (set the BLAS library to one).  A step takes 4 to 20 s.  Needs numpy and scipy, for plot hp/data_graphs.py.
"""
import csv
import math
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.integrate._ivp import dop853_coefficients as dc
from scipy.linalg import qr, solve_triangular

HERE = os.path.dirname(os.path.abspath(__file__))
START, WALKS, POINTS, PICTURE = (os.path.join(HERE, "complex_dimension" + s) for s in ("_start.csv", "_walks.csv", "_points.csv", ".svg"))
AA, BB = dc.A[:12, :12], dc.B                                   # the steps of Dormand and Prince's method of order 8
PLUS, MINUS = [1, 3, 5], [2, 4, 6]
SIGN = np.array([0, 1, -1, 1, -1, 1, -1.])
HALF = np.array([.5] + [1.]*6)


# ------------------------------------------------------------------------------------------------ the equations
def tensors(D, mut=None):
    """L (7, 7) and the symmetric B (7, 7, 7)"""
    L, B, E = np.zeros((7, 7), complex), np.zeros((7, 7, 7), complex), D - 3
    w, p2, m2, p3, m3, p4, m4 = range(7)

    def b(o, i, j, c):
        B[o, i, j] += c/2
        B[o, j, i] += c/2
    L[0, w] = 2*(D - 2)
    for i in (w, p2, m2):
        b(0, i, i, E/2)
    b(0, p2, m2, -E)
    for i in (p2, m2):
        b(0, w, i, -(E + D - 1)/2)
    for i, j, c in ((p3, w, 1), (p3, p2, 1), (p3, m2, -1), (m3, w, 1), (m3, m2, 1), (m3, p2, -1), (p4, p4, -1), (m4, m4, -1)):
        b(0, i, j, c)
    for o in (p2, m2):
        L[o, w], L[o, p2], L[o, m2] = E, 1, 1
        for i in (w, p2, m2):
            b(o, i, i, E/4)
        b(o, w, p2, -E/2); b(o, w, m2, -E/2); b(o, p2, m2, -(D - 1)/2)
    for o in (p3, m3):
        c = (D - 2)/4
        L[o, w] = -E*(D - 2)/2
        b(o, p2, w, c*E); b(o, m2, w, c*E); b(o, w, w, -c*E/2); b(o, p2, p2, -c*E/2); b(o, m2, m2, -c*E/2); b(o, p2, m2, c*E); b(o, p4, m4, -2*c)
    for o in (p4, m4):
        c = np.conj(D) if mut == "conj" else D
        L[o, p4] = L[o, m4] = (D - 2)/2
        b(o, p4, m2, -(c - 2)/2); b(o, m4, p2, -(c - 2)/2)
    if mut == "rate":
        L[6, 6] *= 1.001
    return L, B


def constraint_tensor(D):
    """the quadratic form T of (Omega_1^+ - Omega_1^-)/x = 2 (w1_t + mu (3 - D) w1) + y (T - x B[0]) y, zero for the field equations"""
    T, E = np.zeros((7, 7), complex), D - 3
    w, p2, m2, p3, m3, p4, m4 = range(7)
    for i, j, c in ((m2, w, -E/2), (p2, w, E/2), (w, p2, -(D - 1)/2), (w, m2, (D - 1)/2), (p3, w, 1), (p3, p2, 1), (p3, m2, -1), (m3, w, -1), (m3, m2, -1),
                    (m3, p2, 1), (p4, p4, -1), (m4, m4, 1)):
        T[i, j] += c/2
        T[j, i] += c/2
    return T


class Shoot:
    """the discrete equations; unknowns z = (d_i(t) = w_i^+ - w_i^- at x = 0 (Nt, 3), y at the nodes and at x = 1 (K + 1, Nt, 7), mu, D)"""
    KEYS = ("Nt", "nodes", "tilt", "x0", "x1", "lam", "mu_ref", "k0", "k1")

    def __init__(s, Nt, nodes, tilt=0., x0=.04, x1=.96, lam=2.5, mu_ref=.2, k0=26, k1=28, mut=None):
        s.Nt, s.nodes, s.tilt, s.x0, s.x1, s.lam, s.mu_ref, s.k0, s.k1, s.mut = Nt, [float(v) for v in nodes], float(tilt), x0, x1, lam, mu_ref, k0, k1, mut
        t = s.t = 2*np.pi*np.arange(Nt)/Nt
        k = np.fft.fftfreq(Nt, 1/Nt)
        kp = 1j*k
        kp[Nt//2] = 0
        F, G, e = np.fft.fft(np.eye(Nt), axis=0), np.exp(1j*np.outer(t, k))/Nt, np.exp(.5j*t)
        s.D1 = (G*kp@F).real                                      # d/dt of the periodic fields, and of w4, which changes sign after 2 pi
        s.D4 = ((e[:, None]*G)*(1j*(k + .5))@(F*e.conj()[None, :])).real
        s.L = 3*Nt + 7*Nt*(len(s.nodes) + 1) + 2
        s.xn, s.xs, s.xe = s.X(s.nodes), complex(s.X(x0)), complex(s.X(x1))
        s.bn, s.be, s.steps = s.b(s.xn), float(s.b(s.xe)), []
        r = lam*mu_ref/(Nt/2)                                     # a step turns the top harmonic by lam at most
        for a, b in zip([x0] + s.nodes, s.nodes + [x1]):
            y = [a]
            while y[-1] < b - 1e-12:
                y.append(min(b, y[-1] + min(r*(1 - y[-1])/(1 + .5*r), .35*y[-1])))
            if len(y) > 3 and y[-1] - y[-2] < .3*(y[-2] - y[-3]):
                y[-2] = (y[-3] + b)/2
            x = s.X(y)
            s.steps.append((x, s.b(x)))

    def X(s, y):
        return np.tanh(np.exp(1j*s.tilt)*np.arctanh(np.asarray(y, float)))

    def b(s, x):
        return (np.log((1 + np.asarray(x))/(1 + s.X(s.x0)))*np.exp(-1j*s.tilt)/s.mu_ref).imag

    def set(s, mu, D):
        s.mu, s.D = complex(mu), complex(D)
        s.Lm, s.B = tensors(s.D, s.mut)
        (L1, B1), (L0, B0) = tensors(s.D + 1e-3, s.mut), tensors(s.D - 1e-3, s.mut)
        s.Ld, s.Bd = (L1 - L0)/2e-3, (B1 - B0)/2e-3               # exact: quadratic in D

    def dt(s, Y):
        """d/dt of every field but w1, for Y (Nt, 7, n)"""
        out = np.zeros_like(Y)
        out[:, 1:5] = (s.D1@Y[:, 1:5].reshape(s.Nt, -1)).reshape((s.Nt, 4) + Y.shape[2:])
        out[:, 5:] = (s.D4@Y[:, 5:].reshape(s.Nt, -1)).reshape((s.Nt, 2) + Y.shape[2:])
        return out

    def rhs(s, x, Z, tan, slope):
        """dZ/dx along the path, slope = dt/dx.  Z (Nt, 7, 1 + n): the state, then tangents; the last two also take d/dmu and d/dD"""
        y, mu = Z[:, :, 0], s.mu
        By, dZ = np.einsum('oij,tj->toi', s.B, y), s.dt(Z)
        sc = np.array([-.5] + [-1/(1 - x), -1/(1 + x)]*3)
        pm = np.array([0] + [1/(1 - x), -1/(1 + x)]*3)
        out, bq = np.empty_like(Z), np.einsum('toi,ti->to', By, y)
        out[:, :, 0] = y@s.Lm.T/x + bq/mu
        if tan:
            out[:, :, 1:] = ((s.Lm/x)[None] + (2/mu)*By)@Z[:, :, 1:]
        out *= sc[None, :, None]
        out += pm[None, :, None]*(Z + dZ/mu) + slope*dZ
        out[:, 0] += slope*(s.D1@Z[:, 0])
        if tan:
            out[:, :, -2] += -sc*bq/mu**2 - pm*dZ[:, :, 0]/mu**2
            out[:, :, -1] += sc*(y@s.Ld.T/x + np.einsum('oij,ti,tj->to', s.Bd, y, y)/mu)
        return out

    def run(s, steps, Z, tan):
        """Z carried through the steps (points of x and shifts b of the time line)"""
        for a, b, ta, tb in zip(steps[0][:-1], steps[0][1:], steps[1][:-1], steps[1][1:]):
            h, K = b - a, []
            for i in range(12):
                Y = Z + h*sum(AA[i, j]*K[j] for j in range(i) if AA[i, j] != 0) if i else Z
                K.append(s.rhs(a + dc.C[i]*h, Y, tan, 1j*(tb - ta)/h))
            Z = Z + h*sum(BB[j]*K[j] for j in range(12) if BB[j] != 0)
        return Z

    def unit(s, y, tan):
        """y (Nt, 7) with the unit tangents of its 7 Nt values, mu and D"""
        if not tan:
            return np.array(y, complex)[:, :, None]
        Z = np.zeros((s.Nt, 7, 7*s.Nt + 3), complex)
        Z[:, :, 0], Z[:, :, 1:-2] = y, np.eye(7*s.Nt).reshape(s.Nt, 7, 7*s.Nt)
        return Z

    def square(s, c, k):
        """sum over i + j = k of B(c_i, c_j), with tangents"""
        out = 0
        for i in range(k + 1):
            v = np.einsum('oij,tj->toi', s.B, c[k - i][:, :, 0])@c[i]
            v[:, :, 1:] *= 2
            out = out + v
        return out

    def squareD(s, c, k):
        return sum(np.einsum('oij,ti,tj->to', s.Bd, c[i][:, :, 0], c[k - i][:, :, 0]) for i in range(k + 1))

    def center(s, d, x, tan):
        """the power series at x = 0"""
        Nt, mu = s.Nt, s.mu
        c0 = np.zeros((Nt, 7, 3*Nt + 3 if tan else 1), complex)
        j = np.arange(Nt)
        for i in range(3):
            for f, sg in ((1 + 2*i, .5), (2 + 2*i, -.5)):
                c0[:, f, 0] = sg*d[:, i]
                if tan:
                    c0[j, f, 1 + 3*j + i] = sg
        c, out, Lh, Ldh = [c0], c0.copy(), s.Lm*HALF[:, None], s.Ld*HALF[:, None]
        for k in range(1, s.k0 + 1):
            q, g, dg = s.square(c, k - 1), c[-1], s.dt(c[-1])
            r = k*SIGN[None, :, None]*g + (-HALF[None, :, None]*q + SIGN[None, :, None]*dg)/mu
            if tan:
                r[:, :, -2] -= (-HALF*q[:, :, 0] + SIGN*dg[:, :, 0])/mu**2
                r[:, :, -1] -= HALF*s.squareD(c, k - 1)/mu
            I = np.linalg.inv(k*np.eye(7) + Lh)
            v = I@r
            if tan:
                v[:, :, -1] -= v[:, :, 0]@(I@Ldh).T
            c.append(v)
            out = out + v*x**k
        return out

    def cone(s, e, x, tan):
        """the power series in 1 - x at the light cone from all seven fields e there, and the three rows that e must meet for it to exist"""
        Nt, mu, p, N3 = s.Nt, s.mu, PLUS, 3*s.Nt
        e0 = s.unit(e, tan)
        c, out, i = [e0], e0.copy(), np.arange(Nt)

        def part(k):
            q, g, dg = s.square(c, k), c[k], s.dt(c[k])
            r = -HALF[None, :, None]*q/mu + SIGN[None, :, None]*(g + dg/mu)
            if tan:
                r[:, :, -2] += HALF*q[:, :, 0]/mu**2 - SIGN*dg[:, :, 0]/mu**2
                r[:, :, -1] -= HALF*s.squareD(c, k)/mu
            return r

        def linear(v):
            r = HALF[None, :, None]*(s.Lm@v)
            if tan:
                r[:, :, -1] += HALF*(v[:, :, 0]@s.Ld.T)
            return r
        J = np.zeros((Nt, 3, Nt, 3), complex)
        J[i, :, i, :] = -2*np.einsum('oij,tj->toi', s.B, e)[:, p][:, :, p]/mu - s.Lm[np.ix_(p, p)][None] + np.eye(3)[None]
        for a in range(3):
            J[:, a, :, a] += (s.D1 if a < 2 else s.D4)/mu
        J, R = J.reshape(N3, N3), [part(0)]
        rows = (R[0] - linear(e0))[:, p]
        for k in range(1, s.k1 + 1):
            j, g = k - 1, np.zeros_like(e0)
            r = -linear(c[j]) + R[j] - (R[j - 1] if j else 0)
            g[:, 0] = -(r[:, 0] - j*c[j][:, 0])/k
            for a in MINUS:
                g[:, a] = -(r[:, a] - 3*j*c[j][:, a] + ((j - 1)*c[j - 1][:, a] if j else 0))/(2*k)
            c.append(g)
            r = (part(k) - linear(g))[:, p] - R[j][:, p] - j*c[j][:, p]
            Jk = J + k*np.eye(N3)
            v = np.linalg.solve(Jk, -r.reshape(N3, -1)).reshape(Nt, 3, -1)
            if tan:
                pk = np.zeros((Nt, 7), complex)
                pk[:, p] = v[:, :, 0]
                Bp, dp = np.einsum('oij,tj->toi', s.B, pk), s.dt(pk[:, :, None])[:, :, 0]
                u = -2/mu*(Bp@e0[:, :, 1:])
                u[:, :, -2] += 2*np.einsum('toi,ti->to', Bp, e)/mu**2 - dp/mu**2
                u[:, :, -1] += -2/mu*np.einsum('oij,ti,tj->to', s.Bd, pk, e) - pk@s.Ld.T
                v[:, :, 1:] = np.linalg.solve(Jk, -(r[:, :, 1:] + u[:, p]).reshape(N3, -1)).reshape(Nt, 3, -1)
            g[:, p] = v
            R.append(part(k))
            out = out + g*(1 - x)**k
        return out, rows

    def split(s, z):
        return z[:3*s.Nt].reshape(s.Nt, 3), z[3*s.Nt:-2].reshape(-1, s.Nt, 7), z[-2], z[-1]

    @staticmethod
    def join(d, Y, mu, D):
        return np.r_[np.asarray(d).ravel(), np.asarray(Y).ravel(), mu, D].astype(complex)

    def pieces(s, z, tan, pool=None):
        """over every interval the mismatch at its node, with tangents; for the last, which starts at the light cone, the cone's three rows too"""
        d, Y, mu, D = s.split(z)
        s.set(mu, D)
        K = len(s.nodes)

        def one(i):
            if i == K:
                Z, rows = s.cone(Y[K], s.xe, tan)
                Z = s.run((s.steps[K][0][::-1], s.steps[K][1][::-1]), Z, tan)
            else:
                Z, rows = s.run(s.steps[i], s.unit(Y[i - 1], tan) if i else s.center(d, s.xs, tan), tan), None
            return Z[:, :, 0] - Y[min(i, K - 1)], Z, rows
        return list(pool.map(one, range(K, -1, -1)))[::-1] if pool else [one(i) for i in range(K + 1)]

    def constraint(s, z):
        """the constraint at the nodes and its derivatives by y and by (mu, D)"""
        d, Y, mu, D = s.split(z)
        Nt, i, out, T1 = s.Nt, np.arange(s.Nt), [], (constraint_tensor(D + 1e-3) - constraint_tensor(D - 1e-3))/2e-3
        for x, y in zip(s.xn, Y):
            T, Td = constraint_tensor(D) - x*s.B[0], T1 - x*s.Bd[0]
            Ty, M = y@T.T, np.zeros((Nt, Nt, 7), complex)
            M[:, :, 0] = 2*s.D1
            M[i, i, 0] += 2*mu*(3 - D)
            M[i, i, :] += 2*Ty
            out.append((2*(s.D1@y[:, 0] + mu*(3 - D)*y[:, 0]) + (Ty*y).sum(1), M.reshape(Nt, -1),
                        np.c_[2*(3 - D)*y[:, 0], -2*mu*y[:, 0] + ((y@Td.T)*y).sum(1)]))
        return out


# ------------------------------------------------------------------------------------------------ the walker
class Walker:
    """follows z along a line of values of D or of the period T; a system gives solve(z, kind, value, log) and row(kind)"""
    floor, kind, degree, log = 1e-5, 'D', 3, staticmethod(print)

    def value(w, kind):
        return w.row(kind)@w.z

    def fit(w, v):
        """weights on the last points for the value and the slope at v of the best polynomial of degree 3 at most.  The solved values carry noise in the
        weak directions of the Jacobian, and a higher degree would multiply it."""
        P = w.past[-6:]
        v0 = P[-1][0]
        sc = max([abs(p[0] - v0) for p in P] + [1e-3])
        rows = [(p[0], 0) for p in P] + [(p[0], 1) for p in P if p[2] is not None]
        n = min(len(rows), w.degree + 1)
        V = np.array([[((q - v0)/sc)**k if not d else (k*((q - v0)/sc)**(k - 1) if k else 0) for k in range(n)] for q, d in rows], complex)
        I, u, m = np.linalg.pinv(V), (v - v0)/sc, len(P)
        f0, f1 = np.array([u**k for k in range(n)], complex)@I, np.array([k*u**(k - 1)/sc if k else 0 for k in range(n)], complex)@I
        f0[m:] *= sc
        f1[m:] *= sc
        T = [p[1] for p in P] + [p[2] for p in P if p[2] is not None]
        return sum(c*t for c, t in zip(f0, T)), sum(c*t for c, t in zip(f1, T))

    def begin(w, kind):
        """solve where we stand, take the exact tangent, forget the earlier points"""
        w.kind = kind
        w.z, ok, hist, fac = w.solve(w.z, kind, w.value(kind))
        w.tangent = w.slope(w.z, kind)
        w.past = [(w.value(kind), w.z, w.tangent)]
        return ok

    def to(w, target, kind=None, step=.1, least=1e-4, most=400):
        """a straight walk to the target; True when reached"""
        kind = kind or w.kind
        if kind != w.kind or not getattr(w, 'past', None):
            w.begin(kind)
        step = min(step, .003 if len(w.past) == 1 else 1.5*abs(w.past[-1][0] - w.past[-2][0]))
        for _ in range(most):
            here = w.value(kind)
            r = abs(target - here)
            if r < 1e-12:
                return True
            v = target if r <= step else here + (target - here)/r*step
            ds = abs(v - here)
            z, ok, hist, fac = w.solve(w.fit(v)[0], kind, v)
            if not ok or hist[0] > .03:
                step = ds*max(.25, min(.6, (2e-3/hist[0])**(1/3)))
                if step < least:
                    return False
                continue
            w.z = z
            w.past = w.past[-8:] + [(w.value(kind), z, None)]
            w.tell(kind, w.fit(v)[1], hist)
            step = min(.3, ds*(1.8 if hist[0] < 1e-3 else 1.4 if hist[0] < 4e-3 else 1. if hist[0] < 1e-2 else .6))
            w.adjust()
        return False

    def adjust(w):
        pass

    def tell(w, kind, dz, hist):
        pass

    def joining(w, tol=1e-4, step=.1, far=.15):
        """on in T to the zero of dD/dT: (T*, D*, d2D/dT2, the slope left)"""
        R = w.row('D')
        w.begin('T')
        a = (w.value('T'), R@w.tangent)
        w.to(a[0] + .01, 'T')
        b = (w.value('T'), R@w.fit(w.value('T'))[1])
        for _ in range(60):
            g = (b[1] - a[1])/(b[0] - a[0])
            d = -b[1]/g
            w.log(f"  T {b[0]:.7f} D {w.value('D'):.7f} dD/dT {b[1]:.2e}, zero expected at T {b[0] + d:.6f}")
            if abs(d) < tol:
                break
            if not w.to(b[0] + (d if abs(d) < far else d/abs(d)*far), 'T', step=step):
                return None
            a, b = b, (w.value('T'), R@w.fit(w.value('T'))[1])
        w.begin('T')
        return w.value('T'), w.value('D'), g, R@w.tangent


class Solution(Walker):
    """an echoing solution on a Shoot system"""
    weight, turn = 1e-5, .01

    def __init__(w, sys_, z, log=print):
        k = int(os.environ.get('CORES', '1'))
        w.s, w.z, w.log, w.past, w.pool = sys_, np.asarray(z, complex), log, [], ThreadPoolExecutor(k) if k > 1 else None
        w.pin()

    def pin(w):
        """the phase: sum of (d_ref)_t (d - d_ref) = 0 over the center's fields, without a conjugate"""
        d = w.s.split(w.z)[0]
        r = np.c_[w.s.D1@d[:, :2], w.s.D4@d[:, 2]]/w.s.Nt
        w.ph, w.off = r.ravel(), (r*d).sum()

    def row(w, kind):
        """D, or the period T = 4 pi mu - 2 (integral of w3^- at the center)"""
        r = np.zeros(w.s.L, complex)
        if kind == 'D':
            r[-1] = 1
        else:
            r[-2], r[1:3*w.s.Nt:3] = 4*np.pi, 2*np.pi/w.s.Nt
        return r

    def rows(w, z, kind, val, tan):
        """the equations by the first group of unknowns (d, y_1 .., y at the cone) they touch: lists of (right side, own, next, (mu, D)).  The constraint
        at the nodes is added with a small weight: without it solutions that break it make the system singular at D of their own."""
        s, K, n7 = w.s, len(w.s.nodes), 7*w.s.Nt
        P = s.pieces(z, tan, w.pool)
        C = s.constraint(z)
        w.broken = max(np.abs(c[0]).max() for c in C)
        r, R, I, N3 = w.row(kind), [[] for _ in range(K + 3)], -np.eye(n7), 3*s.Nt
        for i, (f, Z, rows) in enumerate(P):
            V = Z.reshape(n7, -1) if tan else None
            own = None if not tan else V[:, 1:-2] if i < K else I
            R[min(i, K)].append((f.ravel(), own, None if not tan else I if i < K else V[:, 1:-2], V[:, -2:] if tan else None))
            if rows is not None:
                V = rows.reshape(N3, -1)
                R[K + 1].append((V[:, 0], V[:, 1:-2], None, V[:, -2:]))
        for j, (c, M, e) in enumerate(C):
            R[j + 1].append((w.weight*c, w.weight*M, None, w.weight*e))
        R[0].append((np.array([w.ph@z[:N3] - w.off]), w.ph[None], None, np.zeros((1, 2))))
        R[K + 2 if kind == 'D' else 0].append((np.array([r@z - val]), r[None, :N3], None, r[None, -2:]))
        return R

    def factor(w, R):
        """orthogonal elimination, one group of unknowns after the other"""
        K, n7 = len(w.s.nodes), 7*w.s.Nt
        fac, left = [], None
        for j in range(K + 2):
            size, nxt = 3*w.s.Nt if j == 0 else n7, n7 if j < K + 1 else 0
            own, nx, md = [a[1] for a in R[j]], [np.zeros((len(a[0]), nxt)) if a[2] is None else a[2] for a in R[j]], [a[3] for a in R[j]]
            if left is not None:
                own.insert(0, left[0])
                nx.insert(0, np.zeros((len(left[0]), nxt)))
                md.insert(0, left[1])
            Q, T = qr(np.vstack(own), overwrite_a=True, check_finite=False)
            X = Q.conj().T@np.hstack([np.vstack(nx), np.vstack(md)])
            fac.append((Q, T[:size], X[:size, :nxt], X[:size, nxt:]))
            left = X[size:, :nxt], X[size:, nxt:]
        Q, T = qr(np.vstack([left[1]] + [a[3] for a in R[K + 2]]), check_finite=False)
        return fac + [(Q, T[:2])]

    @staticmethod
    def apply(fac, f):
        """minus the solution for the right sides f (per group, lists)"""
        c, left = [], np.zeros(0)
        for j, (Q, T, X, M) in enumerate(fac[:-1]):
            v = Q.conj().T@np.concatenate([left] + f[j])
            c.append(v[:len(T)])
            left = v[len(T):]
        Q, T = fac[-1]
        end = -solve_triangular(T, (Q.conj().T@np.concatenate([left] + f[-1]))[:2])
        x = [None]*len(c)
        for j in range(len(c) - 1, -1, -1):
            Q, T, X, M = fac[j]
            x[j] = solve_triangular(T, -c[j] - M@end - (X@x[j + 1] if j < len(c) - 1 else 0), check_finite=False)
        return np.concatenate(x + [end])

    def solve(w, z, kind, val, most=24):
        """Newton; the factors stay while a step shrinks by 4 at least.  Ends below 2e-8 or at the floor that rounding sets in the weak directions."""
        hist, fac = [], None
        for _ in range(most):
            new = fac is None
            R = w.rows(z, kind, val, new)
            if new:
                fac = w.factor(R)
            x = w.apply(fac, [[a[0] for a in r] for r in R])
            q = np.abs(x).max()
            if hist and q > .25*hist[-1] and q > w.floor and not new:
                if not np.isfinite(q) or q > 3*hist[-1]:
                    return z, False, hist + [q], fac
                hist.append(q)
                fac = None
                continue
            hist.append(q)
            if not np.isfinite(q) or q > .6:
                return z, False, hist, fac
            z = z + x
            if q < 2e-8 or (len(hist) > 1 and q < w.floor and q > .3*hist[-2]):
                return z, True, hist, fac
        return z, False, hist, fac

    def slope(w, z, kind):
        """dz by the given value, from the derivative at z itself"""
        R = w.rows(z, kind, w.row(kind)@z, True)
        f = [[np.zeros(len(a[0]), complex) for a in r] for r in R]
        f[-1 if kind == 'D' else 0][-1][0] = -1
        return w.apply(w.factor(R), f)

    def carry(w, z, s2):
        """a state on the path and the times of the system s2"""
        s = w.s
        d, Y, mu, D = s.split(z)
        s.set(mu, D)
        Y = Y.copy()
        for i in range(len(s.xn)):
            r = abs(s2.xn[i] - s.xn[i])
            if r:
                m = max(2, math.ceil(r/(s.lam*s.mu_ref/(s.Nt/2)*(1 - s.nodes[i])))) + 1
                Y[i] = s.run((np.linspace(s.xn[i], s2.xn[i], m), np.linspace(s.bn[i], s2.bn[i], m)), Y[i][:, :, None], False)[:, :, 0]
        move = lambda F, a, q: np.stack([resample(F[:, i], s2.Nt, i >= a, q) for i in range(F.shape[1])], 1)
        if s2.Nt != s.Nt:
            d, Y = move(d, 2, 0), np.array([move(y, 5, 0) for y in Y])
        if s2.be != s.be:
            Y[-1] = move(Y[-1], 5, 1j*(s2.be - s.be))
        return s2.join(d, Y, mu, D)

    def regrid(w, **new):
        """another path, other nodes (as many) or another number of times; the walk's earlier points go along"""
        s2 = Shoot(**{**{k: getattr(w.s, k) for k in Shoot.KEYS + ("mut",)}, **new})
        w.past = [(v, w.carry(z, s2), None) for v, z, t in w.past]
        w.z, w.s = w.carry(w.z, s2), s2
        w.pin()

    def adjust(w):
        a = float(np.angle(w.z[-2]))
        if abs(a - w.s.tilt) > w.turn:
            w.regrid(tilt=a)

    def tails(w):
        """the last harmonics over the largest: at the center, and the worst of the nodes and the cone"""
        d, Y, mu, D = w.s.split(w.z)
        Nt, e, q = w.s.Nt, np.exp(-.5j*w.s.t), []
        for a in [np.c_[d[:, :2], d[:, 2]*e]] + [np.c_[y[:, :5], y[:, 5:]*e[:, None]] for y in Y]:
            c = np.abs(np.fft.fft(a, axis=0)).max(1)
            q.append(max(c[Nt//2 - 2:Nt//2].max(), c[Nt//2 + 1:Nt//2 + 3].max())/c.max())
        return q[0], max(q[1:])

    def tell(w, kind, dz, hist):
        D, T, (a, b) = w.value('D'), w.value('T'), w.tails()
        slope = w.row('T')@dz if kind == 'D' else 1/(w.row('D')@dz)
        w.log(f"D {D:.6f} T {T:.8f} mu {w.z[-2]:.5f} dT/dD {slope:.5f} first {hist[0]:.0e} solves {len(hist)} tails {a:.0e} {b:.0e} constraint {w.broken:.0e}")

    def save(w, path):
        np.savez_compressed(path, z=w.z, **{k: getattr(w.s, k) for k in Shoot.KEYS})

    @classmethod
    def load(cls, path, log=print, mut=None):
        d = np.load(path)
        q = {k: d[k] if k == "nodes" else d[k].item() for k in Shoot.KEYS}
        return cls(Shoot(mut=mut, **q), d["z"], log)


def resample(f, N, anti, shift=0.):
    """f on N times t + shift (complex); anti: f changes sign after 2 pi"""
    M = len(f)
    t, k = 2*np.pi*np.arange(M)/M, np.fft.fftfreq(M, 1/M)
    c = np.fft.fft(f*np.exp(-.5j*t) if anti else f + 0j)/M
    if not anti:
        c[M//2] = 0
    if N < M:
        c[np.abs(k + (.25 if anti else 0)) > N/2 - .1] = 0
    return np.exp(1j*np.outer(2*np.pi*np.arange(N)/N + shift, k + (.5 if anti else 0)))@c


def start(Nt=48, nodes=(.1, .27, .43, .57, .68, .77, .84, .905), log=print, mut=None):
    """solution 2 at D 4 from complex_dimension_start.csv (center, cone and mu): the nodes follow by integration outward from the center"""
    with open(START) as f:
        rows = list(csv.DictReader(f))
    A = np.array([[float(r[k]) for k in ("d2", "d3", "d4", "w1", "w2p", "w2m", "w3p", "w3m", "w4p", "w4m")] for r in rows])
    mu, D = float(rows[0]["mu"]), float(rows[0]["D"])
    move = lambda F, a: np.stack([resample(F[:, i], Nt, i >= a) for i in range(F.shape[1])], 1)
    s, d, e = Shoot(Nt, nodes, mu_ref=mu, mut=mut), move(A[:, :3], 2), move(A[:, 3:], 5)
    s.set(mu, D)
    Z, Y = s.center(d, s.xs, False), []
    for i in range(len(nodes)):
        Z = s.run(s.steps[i], Z, False)
        Y.append(Z[:, :, 0])
    return Solution(s, s.join(d, Y + [e], mu, D), log)


# ------------------------------------------------------------------------------------------------ checks
STORED = 7.6963085225141584                                     # hp/data/solutions_all_D.csv, solution 2 at D 4 (RT, 1.4e-18)


def verdict(rows):
    """prints (what, value, bar) and returns 0 when every value is below its bar"""
    bad = 0
    for what, value, bar in rows:
        ok = value < bar
        bad += not ok
        print(f"  {what:<78} {value:.1e}  (bar {bar:.0e})  {'ok' if ok else 'FAIL'}")
    return 1 if bad else 0


def check(mut=None):
    quiet = lambda *a, **k: None
    w = start(40, log=quiet, mut=None if mut == "rts" else mut)
    if mut == "rts":
        w.z[-2] *= 1.001
        return verdict([("period of solution 2 at D 4 against the stored one", abs(w.value('T') - STORED), 3e-6)])
    w.begin('D')
    T0, T1 = w.value('T'), w.row('T')@w.tangent
    rows = [("period of solution 2 at D 4 against the stored one", abs(T0 - STORED), 3e-6)]
    h, S = .01, {}
    z0, t0 = w.z, w.tangent
    for d in (h, -h, 1j*h, -1j*h):
        z, ok, hist, fac = w.solve(z0 + d*t0, 'D', 4 + d)
        S[d] = w.row('T')@z
        rows.append((f"Newton at D = {4 + d:.2f}: the last step", hist[-1] if ok else 9., 1e-4))
    real, imag = (S[h] - S[-h])/(2*h), (S[1j*h] - S[-1j*h])/(2j*h)
    # both directions have the error h^2 T'''/6, with opposite sign
    rows += [("dT/dD along the real direction less the tangent's", abs(real - T1), 3e-4), ("dT/dD along the imaginary direction less the tangent's", abs(imag - T1), 3e-4),
             ("Cauchy-Riemann: their mean less the tangent's", abs((real + imag)/2 - T1), 2e-6), ("T(conj D) less conj T(D)", abs(S[1j*h] - np.conj(S[-1j*h])), 1e-7)]
    print(f"solution 2 at D 4: T {T0:.10f}, dT/dD {T1:.8f}")
    return verdict(rows)


class Planted(Walker):
    """two solutions z = (T, D, x) with D = D* + a (T - T*)^2 + b (T - T*)^3 and x = T^2, which join at D* (pole: T - T* = a/(D - D*), one solution alone)"""
    Dstar, Tstar, a, b = 4 + 1.1j, 7.5 - 3.1j, .23 + .29j, .05

    def __init__(w, T, pole=False):
        w.pole, w.past, w.log = pole, [], lambda *a: None
        w.z = np.array([T, w.D(T), T*T], complex)

    def D(w, T):
        u = T - w.Tstar
        return w.Dstar + (w.a/u if w.pole else w.a*u*u + w.b*u**3)

    def row(w, kind):
        return np.array([kind == 'T', kind == 'D', 0], complex)

    def solve(w, z, kind, val, most=30):
        hist = []
        for _ in range(most):
            J = np.array([[-(w.D(z[0] + 1e-6) - w.D(z[0] - 1e-6))/2e-6, 1, 0], [-2*z[0], 0, 1], w.row(kind)])
            x = np.linalg.solve(J, -np.array([z[1] - w.D(z[0]), z[2] - z[0]**2, w.row(kind)@z - val]))
            z = z + x
            hist.append(np.abs(x).max())
            if hist[-1] < 1e-11:
                return z, True, hist, None
        return z, False, hist, None

    def slope(w, z, kind):
        J = np.array([[-(w.D(z[0] + 1e-6) - w.D(z[0] - 1e-6))/2e-6, 1, 0], [-2*z[0], 0, 1], w.row(kind)])
        return np.linalg.solve(J, np.array([0, 0, 1.]))


def plant(mut=None):
    loop = [.35, .35j, -.35, -.35j]                              # around D*, from D* + .35 back to it
    T, r = Planted.Tstar + .8 - .2j, []
    w = Planted(T, mut == "pole")
    w.begin('D')
    off = 1.5 if mut == "outside" else 0
    w.to(w.Dstar + off + .35)
    first = w.value('T')
    other = None
    for turn in (1, 2):
        for p in loop[1:] + loop[:1]:
            assert w.to(w.Dstar + off + p), "the walk stopped"
        other = w.value('T') if turn == 1 else other
    r += [("once around D*: one over the distance from the first solution", 1/max(1e-9, abs(other - first)), 2.), ("twice around D*: the first solution again", abs(w.value('T') - first), 1e-8)]
    for p in [2 + q for q in loop[1:] + loop[:1]]:
        w.to(w.Dstar + p)
    for p in (.35 - .5j, .35):
        w.to(w.Dstar + p)
    r.append(("a loop beside D*: the same solution", abs(w.value('T') - first), 1e-8))
    w = Planted(T, mut == "pole")
    j = w.joining(tol=1e-6)
    r.append(("the zero of dD/dT less the planted D*", abs(j[1] - w.Dstar) if j else 9., 1e-6))
    return verdict(r)


def moved(path, by):
    """does the solution come back from a start with the period moved by this share of itself?  Full Newton steps at fixed D"""
    w = Solution.load(path)
    w.begin('D')
    D, T, z = w.value('D'), w.value('T'), w.z + w.tangent*(by*w.value('T')/(w.row('T')@w.tangent))
    hist = []
    for _ in range(9):
        R = w.rows(z, 'D', D, True)
        x = w.apply(w.factor(R), [[a[0] for a in r] for r in R])
        z = z + x
        hist.append(np.abs(x).max())
        if not 1e-5 < hist[-1] < 3:
            break
    away = abs(w.row('T')@z - T)
    print(f"D {D:.6f} T {T:.8f}: moved by {abs(by*T):.1e}, ends {away:.1e} away, steps " + " ".join(f"{h:.0e}" for h in hist))
    return 0 if away < 1e-5 else 1


# ------------------------------------------------------------------------------------------------ tables and the picture
LINE = re.compile(r"D (\S+) T (\S+) mu (\S+)\s+(dT/dD|dD/dT) (\S+).*?tails (\S+) (\S+)(?: (\d\S+))?")


def number(text):
    return complex(text.strip("()"))


def table(items):
    """NAME=LOG+LOG..: one walk from the printed points of its logs; where a log starts again from a saved point, the earlier log's points past it are dropped"""
    out = []
    for item in items:
        name, logs = item.split("=")
        P = []
        for log in logs.split("+"):
            with open(log, errors="ignore") as f:
                Q = [(number(m[1]), number(m[2]), number(m[3]), number(m[5]) if m[4] == "dT/dD" else 1/number(m[5]), max(float(v) for v in m.groups()[5:] if v)) for m in map(LINE.search, f) if m]
            if P and Q:
                P = P[:1 + min(range(len(P)), key=lambda i: abs(P[i][1] - Q[0][1]))]
                P = P[:-1] if abs(P[-1][1] - Q[0][1]) < 1e-3 else P
            P += Q
        out += [[name, i] + [f"{v:.7f}" for d, t, m, g, e in [r] for v in (d.real, d.imag, t.real, t.imag)] + [f"{v:.5f}" for v in (r[2].real, r[2].imag, r[3].real, r[3].imag)] + [f"{r[4]:.0e}"] for i, r in enumerate(P)]
        print(f"{name}: {len(P)} points, D {P[0][0]} to {P[-1][0]}, T {P[0][1]} to {P[-1][1]}")
    with open(WALKS, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([["walk", "step", "D_re", "D_im", "T_re", "T_im", "mu_re", "mu_im", "dTdD_re", "dTdD_im", "last_harmonics"]] + out)


JOIN = re.compile(r"(?:joining|singular) point: T\* (\S+) D\* (\S+) (?:d2D/dT2|second derivative) (\S+) slope left (\S+)")


def points(items):
    """NAME=LOG ..: the last joining point that each log states"""
    out = [["what", "D_re", "D_im", "T_re", "T_im", "second_derivative_re", "second_derivative_im", "slope_left"]]
    for item in items:
        name, log = item.split("=")
        with open(log, errors="ignore") as f:
            m = [m for m in map(JOIN.search, f) if m][-1]
        T, D, g, left = (number(v) for v in m.groups())
        out.append([name] + [f"{v:.7f}" for v in (D.real, D.imag, T.real, T.imag)] + [f"{g.real:.5f}", f"{g.imag:.5f}", f"{abs(left):.0e}"])
        print(*out[-1])
    with open(POINTS, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(out)


REAL = ((1, 3.4454524022), (2, 7.6963085225), (3, 11.3249723454), (4, 15.0115195261))      # the stored periods at D 4, hp/data/solutions_all_D.csv


def kind(mut=None):
    """the solved points within 0.35 of T*: D as a polynomial of degree 7 in T, its held-back quarter, and its zero of dD/dT; swap: T as a polynomial in D"""
    with open(POINTS) as f:
        star = next(csv.DictReader(f))
    T0, D0 = (complex(float(star[k + "_re"]), float(star[k + "_im"])) for k in "TD")
    with open(WALKS) as f:
        P = [(complex(float(r["D_re"]), float(r["D_im"])), complex(float(r["T_re"]), float(r["T_im"]))) for r in csv.DictReader(f) if r["walk"][:2] == "2 "]
    Q = np.array([q for q in P if abs(q[1] - T0) < .35])
    x, y = ((Q[:, 1] - T0)/.35, Q[:, 0]) if mut != "swap" else ((Q[:, 0] - D0)/abs(Q[:, 0] - D0).max(), Q[:, 1])
    held = np.arange(len(Q)) % 4 == 2
    V = np.vander(x, 8)
    a = np.linalg.lstsq(V[~held], y[~held], rcond=1e-12)[0]
    z = min(np.polyder(np.poly1d(a)).roots, key=abs)
    print(f"{len(Q)} points, {held.sum()} held back; |D - D*| up to {abs(Q[:, 0] - D0).max():.3f}")
    rows = [("the held-back points against the polynomial", abs(V[held]@a - y[held]).max(), 2e-4)]
    if mut != "swap":
        print(f"d2D/dT2 at the joining point {np.polyval(np.polyder(np.poly1d(a), 2), z)/.35**2:.4f}")
        rows.append(("the polynomial's zero of dD/dT: D there less D*", abs(np.poly1d(a)(z) - D0), 1e-4))
    return verdict(rows)


def lowd():
    """does the known joining point help to predict the period at low D?  Fits to the stored periods of solution 2 at D 4 to 8, the lower ones held back; with the
    root T = P + s Q, s^2 = (D - D*)(D - conj D*), and without.  The same for a planted
    period with its root at D*.  No verdict: the planted root gains nothing either, so the test cannot tell"""
    with open(POINTS) as f:
        r = next(csv.DictReader(f))
    star = complex(float(r["D_re"]), float(r["D_im"]))
    with open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")) as f:
        S = {float(r["D"]): float(r["Delta"]) for r in csv.DictReader(f) if r["solution"] == "2" and r["best"] == "1" and r["D"] != "inf"}
    D = []
    for d in sorted(S):
        if 4 <= d <= 8 and (not D or d - D[-1] > .03):
            D.append(d)
    D, held = np.array(D), np.array([min(S, key=lambda d: abs(d - v)) for v in (3.73, 3.53, 3.3)])
    root = lambda d, z: np.sqrt((d - z)*(d - np.conj(z))).real
    plant = lambda z: lambda d: 7.7 - 2*(d - 4) + .3*(d - 4)**2*np.exp(-.3*d) + .5*root(d, z)*np.exp(-.2*d)
    for name, f, star in (("stored periods", lambda d: np.array([S[v] for v in d]), star), ("planted root at D*", plant(star), star)):
        print(f"{name}, fitted at {len(D)} points: miss at D " + ", ".join(f"{d:.2f}" for d in held))
        for a, b in ((4, 4), (5, 5), (6, 5)):
            C = lambda d, n: np.polynomial.chebyshev.chebvander((d - 6)/2, n - 1)
            with_ = lambda d: np.c_[C(d, a), root(d, star)[:, None]*C(d, b)]
            miss = [np.abs(M(held)@np.linalg.lstsq(M(D), f(D), rcond=1e-14)[0] - f(held)) for M in (with_, lambda d: C(d, a + b))]
            print(f"  {a + b:2d} numbers: with the root " + " ".join(f"{v:.0e}" for v in miss[0]) + "   without " + " ".join(f"{v:.0e}" for v in miss[1]))


def second(mut=None):
    """a fit T = P(D) + sqrt(D - D2) Q(D) to the partner's solved points near real D 4: the next joining point of its sheet; cut: the root's cut laid across the
    walk, which cannot fit"""
    from scipy.optimize import least_squares
    with open(WALKS) as f:
        P = np.array([(complex(float(r["D_re"]), float(r["D_im"])), complex(float(r["T_re"]), float(r["T_im"]))) for r in csv.DictReader(f)
                      if r["walk"] == "partner real D" or r["walk"] == "2 down" and abs(float(r["D_re"]) - 4) < 1e-6])
    places, misses, turn = [], [], 1j if mut == "cut" else -1j
    for radius in (.1, .15, .2, .3):
        q = P[abs(P[:, 0] - 4.05) < radius]
        for a, b in ((4, 3), (5, 3)):
            def fit(v, whole=False):
                u = q[:, 0] - v[0] - 1j*v[1]
                M = np.column_stack([u**k for k in range(a)] + [np.sqrt(turn*u)*u**k for k in range(b)])
                x = np.linalg.lstsq(M, q[:, 1], rcond=None)[0]
                e = M@x - q[:, 1]
                return (x, np.abs(e).max()) if whole else np.r_[e.real, e.imag]*1e4
            best = min((least_squares(fit, v, x_scale=.02) for v in ((4.05, -.05), (4.03, -.03), (4.06, -.1))), key=lambda r: r.cost).x
            x, miss = fit(best, True)
            u = 4 - best[0] - 1j*best[1]
            other = sum(x[k]*u**k for k in range(a)) - np.sqrt(turn*u)*sum(x[a + k]*u**k for k in range(b))
            places.append(complex(*best))
            misses.append(miss)
            print(f"  {len(q)} points within {radius}, {a} + {b} numbers: joining point {complex(*best):.4f}, miss {miss:.1e}, the other solution at D 4: T {other:.2f}")
    m = np.mean(places)
    return verdict([("largest miss of the eight fits", max(misses), 1e-4), ("largest distance of their places from the mean " + f"{m:.4f}", max(abs(v - m) for v in places), .01)])


def draw():
    """the picture: the walk in the plane of complex D, and the period along it"""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    from solution_colors import ramp
    col = ramp(range(1, 12))
    with open(WALKS) as f:
        rows = list(csv.DictReader(f))
    with open(POINTS) as f:
        P = {r["what"]: {k: float(v) for k, v in r.items() if k[:2] in ("D_", "T_")} for r in csv.DictReader(f)}
    star, path = P[next(iter(P))], {}
    for r in rows:
        path.setdefault(r["walk"], []).append(tuple(float(r[k]) for k in ("D_re", "D_im", "T_re", "T_im")))
    at = min(range(len(path["2 across"])), key=lambda i: math.hypot(path["2 across"][i][2] - star["T_re"], path["2 across"][i][3] - star["T_im"]))
    first = [(4., 0., REAL[1][1], 0.)] + path["2 up"] + path["2 across"][:at + 1]
    other = path["2 across"][at + 1:] + path["2 down"]
    blue, gold, ring = col[2], "#eb6834", G.INK
    svg = G.Svg(1000, surface="#ffffff")
    y0 = G.caption(svg, 16, 26, "Once around a point at complex dimension, solution 2 has turned into another solution",
                   "Each dot is a solved echoing solution. The walk starts at dimension 4 (blue), climbs to complex dimensions, passes the ringed point, and comes back to dimension 4 (orange).")
    svg.add(f'<circle cx="26" cy="{y0 + 14}" r="6" fill="{blue}"/>')
    svg.text(40, y0 + 18, "solution 2", size=13, fill=G.INK)
    svg.add(f'<circle cx="136" cy="{y0 + 14}" r="6" fill="{gold}"/>')
    svg.text(150, y0 + 18, "the other solution that joins it", size=13, fill=G.INK)
    svg.add(f'<circle cx="376" cy="{y0 + 14}" r="7" fill="none" stroke="{ring}" stroke-width="2.6"/>')
    svg.text(392, y0 + 18, "the point where the two are one", size=13, fill=G.INK)
    svg.add(f'<rect x="610" y="{y0 + 8}" width="12" height="12" fill="none" stroke="{G.INK_SOFT}" stroke-width="2"/>')
    svg.text(630, y0 + 18, "echoing solutions 1 to 4 at the real dimension 4", size=13, fill=G.INK)
    t, H = y0 + 74, 430
    svg.text(66, t - 16, "The walk: where the dimension goes", size=15, fill=G.INK, weight=700)
    svg.text(400, t - 16, "What the echo period does on the way", size=15, fill=G.INK, weight=700)
    X, Y = G.axes(svg, 66, t, 250, H, (3.9, 4.1), (0, 1.25), "real part of D", "imaginary part of D", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    U, V = G.axes(svg, 400, t, 570, H, (2, 16), (-4, 0.6), "real part of the period", "imaginary part of the period", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}".replace("-", "\u2212"))
    svg.line(U(2), V(0), U(16), V(0), G.INK_SOFT, 1.4)
    for pts, c, nm in ((first, blue, "solution 2"), (other, gold, "the other solution")):
        for a, b, A, B in ((X, Y, 0, 1), (U, V, 2, 3)):
            svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="2" stroke-opacity="0.55" points="' + " ".join(f"{a(p[A]):.1f},{b(p[B]):.1f}" for p in pts) + '"/>')
            last = None
            for p in pts:
                q = (a(p[A]), b(p[B]))
                if last is None or math.hypot(q[0] - last[0], q[1] - last[1]) > 9 or p is pts[-1]:
                    svg.add(f'<circle cx="{q[0]:.1f}" cy="{q[1]:.1f}" r="4.2" fill="{c}"><title>{nm}: D {p[0]:.4f} + {p[1]:.4f}i, period {p[2]:.5f} {p[3]:+.5f}i</title></circle>')
                    last = q
    for k, T in REAL:
        u, v = U(T), V(0)
        svg.add(f'<rect x="{u - 9:.1f}" y="{v - 9:.1f}" width="18" height="18" fill="none" stroke="{G.INK_SOFT}" stroke-width="2"><title>solution {k} at D 4: {T:.6f}</title></rect>')
        svg.text(u, v - 16, f"{k}", size=14, fill=G.INK, anchor="middle", weight=700)
    for a, b, A, B in ((X, Y, "D_re", "D_im"), (U, V, "T_re", "T_im")):
        svg.add(f'<circle cx="{a(star[A]):.1f}" cy="{b(star[B]):.1f}" r="10" fill="none" stroke="{ring}" stroke-width="2.8"/>')
    svg.text(X(star["D_re"]) + 16, Y(star["D_im"]) - 12, "3.996 + 1.095i", size=13, fill=G.INK)
    e = other[-1]
    svg.add(f'<circle cx="{U(e[2]):.1f}" cy="{V(e[3]):.1f}" r="8" fill="{gold}"/>')
    svg.text(U(e[2]) + 14, V(e[3]) - 6, "back at dimension 4:", size=13, fill=G.INK)
    svg.text(U(e[2]) + 14, V(e[3]) + 11, f"period {e[2]:.2f} \u2212 {abs(e[3]):.2f}i", size=13, fill=G.INK)
    svg.text(U(e[2]) + 14, V(e[3]) + 28, "not solution 1, 2, 3 or 4", size=13, fill=G.INK)
    svg.text(X(4.) + 10, Y(.06), "start and end", size=13, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/complex_dimension_walks.csv"], None, ["numerical evidence; the mirror image (all imaginary parts with the other sign) is a solution too and is not drawn"], t + H + 58, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def plot(compare):
    text = draw()
    if compare:
        with open(PICTURE) as f:
            same = f.read() == text
        print("the picture is what the tables give" if same else "the picture differs from the tables")
        return 0 if same else 1
    with open(PICTURE, "w") as f:
        f.write(text)
    return 0


def main():
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
    arg = [v for v in sys.argv[1:] if not v.startswith("--")]
    if not arg or arg[0] not in ("check", "plant", "walk", "join", "moved", "state", "kind", "second", "lowd", "table", "points", "plot"):
        sys.exit(__doc__)
    what, mut, t0 = arg[0], kw.get("mutate"), time.time()
    if what == "check":
        assert mut in (None, "conj", "rate", "rts"), mut
        sys.exit(check(mut))
    if what == "plant":
        assert mut in (None, "outside", "pole"), mut
        sys.exit(plant(mut))
    if what == "moved":
        sys.exit(moved(arg[1], float(kw.get("by", 1e-3))))
    if what == "state":
        w = start(int(kw.get("Nt", 48)))
        w.begin('D')
        w.save(arg[1])
        print(f"D {w.value('D'):.8f} T {w.value('T'):.10f}")
    if what == "lowd":
        lowd()
    if what == "second":
        assert mut in (None, "cut"), mut
        sys.exit(second(mut))
    if what == "kind":
        assert mut in (None, "swap"), mut
        sys.exit(kind(mut))
    if what == "table":
        table(arg[1:])
    if what == "points":
        points(arg[1:])
    if what == "plot":
        sys.exit(plot("check" in kw))
    if what in ("walk", "join"):
        w = Solution.load(arg[1], log=lambda s: print(s, flush=True))
        w.regrid(tilt=float(np.angle(w.z[-2])), Nt=int(kw.get("Nt", w.s.Nt)))
        if what == "walk":
            for p in arg[4:]:
                ok = w.to(complex(p), arg[3])
                print(f"{'reached' if ok else 'stopped before'} {p}: D {w.value('D'):.8f} T {w.value('T'):.8f}, {time.time() - t0:.0f} s", flush=True)
                w.save(arg[2])
                if not ok:
                    sys.exit(1)
        else:
            j = w.joining()
            w.save(arg[2])
            print("joining point: T* {:.7f} D* {:.7f} d2D/dT2 {:.5f} slope left {:.0e}".format(*j[:3], abs(j[3])) if j else "stopped")
            sys.exit(0 if j else 1)


if __name__ == "__main__":
    main()
