#!/usr/bin/env python3
"""Exact balances of the core of a DSS solution and the course of the rate at its center (notes/CENTER_BALANCE.md, #1326).

    python3 solver/newmath/center_balance.py CMD [--mutate=sign]

  laws    the three laws from the field equations for any n, and the field equations on three exact solutions: static, Kol's reversal, homogeneous collapse. Needs sympy
  free    the series in r/T of a core whose rate F(tau) is any function: one free coefficient, F itself, and the momentum constraint holds order by order. Needs sympy
  swing   cores whose rate swings up and down, D 4 and 5: every law as a balance of the core, the charge inside against the flux through its edge
  charge  the scalar charge q(F) of a steady core, dq/dF, and the balance to first order in the drift: F' drops out. The same with the static solution put outside the edge
  push    the growing tail of the next exact reversal on the core: its push on F against the drift of F, and where F turns up again
  boost   the center's path against one of constant distance from the fixed point of the half period's boost
  write   all numbers to center_balance.csv
  plot    center_balance.svg from the table

Each command exits 1 when a bar is missed, and with --mutate=sign, which turns one sign of a law (laws, swing, charge), of a field equation (free) or of the push.
Coordinates of the laws: L = ln r and s = sqrt2 |phi|. P, Q = r sqrt(G) times the derivative of s along the unit vectors orthogonal to and along grad r, G = 1/|grad r|^2,
y = (n-1)(G-1), n = D - 2. Of a core: z = ln(r/T), T the time left at the center when it has the same field, tau = -ln T, F = ds/dtau. Float64."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV, SVG, FIELDS = os.path.join(HERE, "center_balance.csv"), os.path.join(HERE, "center_balance.svg"), ["table", "D", "solution", "at", "name", "value"]
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
SIGN = -1 if MUT == "sign" else 1


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


# the laws, by sympy

def laws():
    import sympy as sp
    L, x, n = sp.symbols("L x n", positive=True)
    P, Q, E = (sp.Function(v)(L, x) for v in "PQE")
    G = sp.exp(E)
    y = (n - 1) * (G - 1)
    field = {sp.diff(Q, L): P * sp.diff(P, x) - Q * sp.diff(Q, x) - (y + n - 1) * Q, sp.diff(P, L): P * sp.diff(Q, x) - Q * sp.diff(P, x) - (y - 1) * P,
             sp.diff(E, L): P**2 - Q**2 - y, sp.diff(E, x): 2 * Q}
    R = sp.exp(n * L)
    law = {"mass": sp.diff(P**2 - Q**2 - y, x) - sp.diff(2 * Q, L),
           "scalar charge": sp.diff(R * (P**2 - Q**2) / P, x) - SIGN * sp.diff(R * Q / P, L),
           "angles": sp.diff(R * Q / P, x) + SIGN * sp.diff(R / P, L) - (n - 1) * R * G / P}
    ok = True
    for name, v in law.items():
        ok &= verdict(sp.simplify(v.doit().subs(field).doit()) == 0, f"{name}: follows from the field equations for any n")

    u, v = sp.symbols("u v", real=True)   # u along space, v along time
    s = sp.sqrt(n + 1)
    exact = {  # L, field, (r/Omega)^2 of the metric Omega^2 (du^2 - dv^2)
        "static": (u, v, (n - 1) / n),
        "Kol's reversal": ((sp.log(sp.cosh(v)) + s * u) / n, (u + s * sp.log(sp.cosh(v))) / n, n - 1),
        "homogeneous collapse": (sp.log(-v) / n + sp.log(u), -sp.log(-v) * s / n, u**2)}
    for name, (l, f, w) in exact.items():
        dot = lambda a, b, w=w: w * (sp.diff(a, u) * sp.diff(b, u) - sp.diff(a, v) * sp.diff(b, v))  # noqa: E731
        g = 1 / dot(l, l)
        p, q = g * w * (sp.diff(l, u) * sp.diff(f, v) - sp.diff(l, v) * sp.diff(f, u)), g * dot(l, f)
        J = sp.Matrix([[sp.diff(l, u), sp.diff(l, v)], [sp.diff(f, u), sp.diff(f, v)]]).inv()
        dL, dx = (lambda a, i=i, J=J: sp.diff(a, u) * J[0, i] + sp.diff(a, v) * J[1, i] for i in (0, 1))  # noqa: E731
        yy, e, r = (n - 1) * (g - 1), sp.log(g), sp.exp(n * l)
        rest = {"Q": dL(q) - p * dx(p) + q * dx(q) + (yy + n - 1) * q, "P": dL(p) - p * dx(q) + q * dx(p) + (yy - 1) * p,
                "mass along r": dL(e) - p**2 + q**2 + yy, "mass in time": dx(e) - 2 * q,
                "scalar charge": (dx(r * (p**2 - q**2) / p) - SIGN * dL(r * q / p)) / r, "angles": (dx(r * q / p) + SIGN * dL(r / p)) / r - (n - 1) * g / p}
        worst = 0
        for nn in (sp.Rational(3, 2), 2, 3, 5):
            for a, b in ((0.7, -0.4), (1.3, -1.1)):
                worst = max([worst] + [abs(float(t.subs({n: nn, u: a, v: b}).evalf(30))) for t in rest.values()])
        ok &= verdict(worst < 1e-12, f"{name}: field equations and laws hold, worst miss {worst:.0e} (n = 1.5, 2, 3, 5)")
    return ok


def free():
    import sympy as sp
    n, last = sp.symbols("n", positive=True), 6
    F = sp.symbols("F0:8")
    rate = lambda a: sp.expand(sum(sp.diff(a, F[i]) * F[i + 1] for i in range(7)))  # noqa: E731
    P, Q, E = {1: F[0]}, {}, {}
    mul = lambda a, b, j: sum(a[i] * b[j - i] for i in a if j - i in b)  # noqa: E731
    move = lambda a: {j: j * c + rate(c) for j, c in a.items()}  # noqa: E731

    def y_at(j):   # (n-1)(e^E - 1) from the known coefficients of E
        out, term = 0, {0: sp.Integer(1)}
        for i in range(1, j // 2 + 1):
            term = {a: mul(term, E, a) / i for a in range(2 * i, j + 1, 2)}
            out += term.get(j, 0)
        return (n - 1) * out
    y, ok = {}, True
    for j in range(2, last + 1):
        if j % 2 == 0:
            a = (mul(P, move(P), j) - mul(Q, move(Q), j)) / F[0] - mul(y, Q, j)
            Q[j] = sp.factor(sp.simplify(a / (j + n - 1)))
            E[j] = 0
            b = mul(P, P, j) - mul(Q, Q, j) - y_at(j)
            E[j] = sp.factor(sp.simplify(b / (j + n - 1)))
            y[j] = y_at(j)
            miss = sp.simplify(move(E)[j] - SIGN * 2 * F[0] * Q[j])
            ok &= verdict(miss == 0, f"order (r/T)^{j}: coefficients follow from F(tau) and its derivatives, divisor n + {j - 1}; the constraint holds")
        else:
            a = (mul(P, move(Q), j) - mul(Q, move(P), j)) / F[0] - mul(y, P, j)
            P[j] = sp.factor(sp.simplify(a / (j - 1)))
    print("Q2 =", Q[2], "; E2 =", E[2], "; P3 =", P[3])
    return ok


# cores by numbers

def slopes(n, F, P, Q, E, Pt=0, Qt=0):
    """d/dz of P, Q and E at a center's rate F, with the derivatives of P and Q in tau"""
    y = (n - 1) * np.expm1(E)
    a, b, c, e = (P * Pt - Q * Qt) / F - (y + n - 1) * Q, (P * Qt - Q * Pt) / F - (y - 1) * P, 1 + Q / F, P / F
    D = c * c - e * e
    return (c * b + e * a) / D, (c * a + e * b) / D, P * P - Q * Q - y


def march(rhs, v, z0, z1, step, keep=1):
    """Runge-Kutta from z0 to z1; z and the state at every keep-th step"""
    N = round((z1 - z0) / step)
    Z, V = [z0], [v]
    for i in range(N):
        z = z0 + i * step
        a = rhs(z, v)
        b = rhs(z + step / 2, v + step / 2 * a)
        c = rhs(z + step / 2, v + step / 2 * b)
        v = v + step / 6 * (a + 2 * b + 2 * c + rhs(z + step, v + step * c))
        if (i + 1) % keep == 0:
            Z.append(z0 + (i + 1) * step)
            V.append(v)
    return np.array(Z), np.array(V)


def swing_core(n, middle, width, speed, z1=1.6, N=48, z0=-6.0, step=0.004):
    """a core whose rate is coth(middle + width sin(speed tau)), with its charges: z and P, Q, E, scalar charge q, k and v of the third law on the grid of tau"""
    w = speed / width
    t = 2 * np.pi * np.arange(N) / N / w
    K = 1j * w * np.fft.fftfreq(N, 1 / N)
    K[np.abs(K) > w * N / 3] = 0
    dt = lambda a: np.fft.ifft(K * np.fft.fft(a)).real  # noqa: E731
    F = 1 / np.tanh(middle + width * np.sin(w * t))
    e = math.exp(z0)

    def rhs(z, v):
        P, Q, E = v[:3]
        g = math.exp(n * z)
        return np.array([*slopes(n, F, P, Q, E, dt(P), dt(Q)), g * (P * P - Q * Q) / P, g * Q / P, g * ((n - 1) * np.exp(E)) / P])
    q2 = (F + dt(F)) / (n + 1)
    g = e**n
    start = np.array([F * e, q2 * e * e, F * F * e * e / (n + 1), F * g * e / (n + 1), q2 / F * g * e / (n + 1), (n - 1) / F * g / e / (n - 1)])
    Z, V = march(rhs, start, z0, z1, step, 50)
    return t, F, dt, rhs, Z, V


def swing_rows():
    rows = []
    for D in (4, 5):
        n = D - 2
        for times in (1, 3):
            t, F, dt, rhs, Z, V = swing_core(n, 0.6, 0.25, 0.0975 * times)
            for z, v in zip(Z, V):
                if min(abs(z - a) for a in (-1, 0, 0.6, 1, 1.6)) > 1e-9:
                    continue
                P, Q, E, q, k, a = v
                d, g = rhs(z, v), math.exp(n * z)
                miss = {"mass": (d[2] + dt(E), 2 * F * Q, d[2]), "scalar_charge": (d[3] + dt(q), n * q + SIGN * F * g * Q / P, n * q),
                        "angles": (d[4] + dt(k), n * k + F * (a - g / P), F * g / P)}
                for name, (left, right, size) in miss.items():
                    rows.append((D, "", f"{z:g}", f"{name}_miss_at_speed_x{times}", float(np.abs(left - right).max() / np.abs(size).max())))
                rows.append((D, "", f"{z:g}", f"change_of_scalar_charge_x{times}", float(np.abs(dt(q)).max() / np.abs(n * q).max())))
    return rows


def swing():
    R = swing_rows()
    ok = True
    for name in ("mass", "scalar_charge", "angles"):
        v = max(r[4] for r in R if r[3].startswith(name))
        ok &= verdict(v < 1e-6, f"{name}: charge inside against flux on cores with a swinging rate, worst miss {v:.1e} (bar 1e-6)")
    v = [r[4] for r in R if r[3].startswith("change")]
    print(f"the change of the charge itself is {min(v):.1e} to {max(v):.1e} of its flow")
    return ok


if __name__ == "__main__":
    todo = {"laws": laws, "free": free, "swing": swing}.get(sys.argv[1] if len(sys.argv) > 1 else "")
    sys.exit(not todo() if todo else __doc__)
