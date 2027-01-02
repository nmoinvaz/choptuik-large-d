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
    inward = (P - Q) * sp.diff(E, x) - sp.diff(E, L)
    outward = (P + Q) * sp.diff(E, x) + sp.diff(E, L)
    law |= {"mass on the ingoing ray, dC/dtau = C(n - 1 + g^2) - g^2": sp.exp(-E) * inward - ((1 - 1 / G) * (n - 1 + (P - Q) ** 2) - SIGN * (P - Q) ** 2),
            "mass on the outgoing ray, dC/dln r = g^2 - C(n - 1 + g^2)": sp.exp(-E) * outward + ((1 - 1 / G) * (n - 1 + (P + Q) ** 2) - SIGN * (P + Q) ** 2)}
    for name, v in law.items():
        ok &= verdict(sp.simplify(v.doit().subs(field).doit()) == 0, f"{name}: follows from the field equations for any n")
    ok &= scaling(sp, n)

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


def scaling(sp, n):
    """metric e^(2w) (dx^2 - dt^2) + e^(2L) (sphere): the action less a total derivative of B has first derivatives only; its Noether current for w, L -> w + c, L + c is n B"""
    X = sp.symbols("t x")
    w, l, f = (sp.Function(v)(*X) for v in "wLf")
    dot, box = lambda a, b: sp.diff(a, X[1]) * sp.diff(b, X[1]) - sp.diff(a, X[0]) * sp.diff(b, X[0]), lambda a: sp.diff(a, X[1], 2) - sp.diff(a, X[0], 2)  # noqa: E731
    r, up = sp.exp(l), (-1, 1)
    first = r**n * (2 * n * dot(w, l) + n * (n - 1) * dot(l, l) - n * dot(f, f)) + n * (n - 1) * r ** (n - 2) * sp.exp(2 * w)
    full = r**n * (-2 * box(w) - 2 * n * box(r) / r - n * (n - 1) * dot(l, l) - n * dot(f, f)) + n * (n - 1) * r ** (n - 2) * sp.exp(2 * w)
    B = [g * r**n * (2 * sp.diff(w, c) + SIGN * 2 * n * sp.diff(l, c)) for g, c in zip(up, X)]
    J = [sp.diff(first, sp.diff(w, c)) + sp.diff(first, sp.diff(l, c)) for c in X]
    a = sp.simplify(first - full - sum(sp.diff(b, c) for b, c in zip(B, X))) == 0
    return verdict(a and all(sp.simplify(j - n * b) == 0 for j, b in zip(J, B)), "scaling: the current of r -> c r, less n times the boundary term, is zero identically")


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


# the balance to first order in the drift

def drifting(n, F, z1=3.0, z0=-7.0, step=0.004):
    """steady cores of the rates F (P, Q, E, scalar charge q), their change with F, and the part per unit of F' of a core whose rate drifts, on z"""
    F, tiny, e = np.asarray(F, float), 1e-30, math.exp(z0)

    def flow(z, G, v, Pt=0, Qt=0):
        P, Q, E = v[:3]
        return np.array([*slopes(n, G, P, Q, E, Pt, Qt), math.exp(n * z) * (P * P - Q * Q) / P])

    def rhs(z, u):
        a, b, c = u
        up = flow(z, F + 1j * tiny, a + 1j * tiny * b)
        return np.array([up.real, up.imag / tiny, flow(z, F, a + 1j * tiny * c, 1j * tiny * b[0], 1j * tiny * b[1]).imag / tiny])
    q, o = e ** (n + 1) / (n + 1), 0 * F
    a = np.array([F * e, F * e * e / (n + 1), F * F * e * e / (n + 1), F * q])
    b = np.array([e + o, e * e / (n + 1) + o, 2 * F * e * e / (n + 1), q + o])
    return march(rhs, np.array([a, b, np.array([o, e * e / (n + 1) + o, o, o])]), z0, z1, step, 25)


def outflow(n, z, F, v):
    """what the scalar charge of a core loses through its edge per unit of tau, over T^n"""
    P, Q = v[0], v[1]
    return math.exp(n * z) * ((P * P - Q * Q) / P - SIGN * F * Q / P)


RATES, EDGES = np.array([1.3, 1.6, 2.0, 2.5, 3.0, 4.0]), (0.0, 0.6, 1.0, 1.4, 2.0, 3.0)


def charge_rows():
    rows = []
    for D in (4, 5):
        n = D - 2
        Z, U = drifting(n, RATES)
        for z, (a, b, c) in zip(Z, U):
            if min(abs(z - e) for e in EDGES) > 1e-9:
                continue
            J0, J1 = outflow(n, z, RATES, a), outflow(n, z, RATES, a + 1e-30j * c).imag / 1e-30
            for j, F in enumerate(RATES):
                at = f"F {F:g}, z {z:.1f}".replace("-0.0", "0.0")
                rows += [(D, "", at, name, float(v)) for name, v in (
                    ("charge", a[3][j]), ("outflow_over_n", J0[j] / n), ("dq_dF", b[3][j]), ("second_order_side", n * c[3][j] - J1[j]), ("incoming_wave_per_drift", (c[0] + c[1])[j]),
                    ("drift_with_static_outside", (n * a[3][j] - math.exp(n * z)) / b[3][j]))]
    return rows


def charge():
    R = {(D, at, name): v for D, _, at, name, v in charge_rows()}
    ok, zero, one = True, 0, 0
    for (D, at, name), v in R.items():
        if name == "charge":
            zero = max(zero, abs(R[D, at, "outflow_over_n"] / v - 1))
            one = max(one, abs(R[D, at, "second_order_side"] / R[D, at, "dq_dF"] - 1))
    ok &= verdict(zero < 1e-4, f"steady: n q is the outflow, for every F and every edge, worst miss {zero:.1e}")
    ok &= verdict(one < 1e-4, f"first order in F': n q1 - J1 is dq/dF, so F' drops out, worst miss {one:.1e}")
    for D in (4, 5):
        for F in (1.6, 2.0):
            v = [R[D, f"F {F:g}, z {z:.1f}", "drift_with_static_outside"] for z in EDGES]
            print(f"D {D}, F {F:g}: F' with the static solution outside the edge z = " + ", ".join(f"{z:g}: {a:+.3f}" for z, a in zip(EDGES, v)))
    return ok


# the next reversal

def helpers():
    sys.argv, keep = sys.argv[:1], sys.argv
    sys.path.insert(0, HERE)
    import rest_length as rl
    sys.argv = keep
    return rl


def course(D, k):
    """half a period h and, against the share x of it, the field f at the center, ln T on the plane of REST_WAVE.md, and the rate F"""
    from scipy.interpolate import CubicSpline
    rl = helpers()
    if D == 4:
        c = rl.center(k)
        return c["h"], (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), c["f"], c["L"], c["F"]
    read = lambda name: [r for r in csv.DictReader(open(os.path.join(HERE, name))) if float(r["D"]) == D and r["solution"] == str(k)]  # noqa: E731
    share, F = np.array([(float(r["share"]), float(r["rate"])) for r in read("rest_shape.csv")]).T
    h, mean = (float(read("rest_least.csv")[0][v]) for v in ("half_period", "mean_rate"))
    A, spline, x = h * mean / 2, CubicSpline(share, F), np.linspace(0.05, 0.95, 901)
    e = [h * 0.05 * F[i] * math.exp(np.interp(D, sorted(rl.EDGE), [math.log(rl.EDGE[q][i]) for q in sorted(rl.EDGE)])) for i in (0, -1)]
    whole = spline.antiderivative()
    start = (2 * A - h * (whole(0.95) - whole(0.05))) / sum(e) * e[0] - A   # the two ends as in rest_length.py, table
    return h, x, start + h * (whole(x) - whole(0.05)), rl.OFFSET[D, k] - math.sqrt(D - 1) * A + h / 2 - h * x, spline(x)


def answer(n, F, z1=6.0, z0=-7.0, step=0.004):
    """(y - 1) e^(-2z) far out per unit of a change dF e^(rate tau) of the center's rate, rate = 2 sqrt(n+1) F - 2: how much of the next reversal's tail 1 in F stands for"""
    F, tiny, e = np.asarray(F, float), 1e-30, math.exp(z0)
    rate = 2 * math.sqrt(n + 1) * F - 2

    def rhs(z, u):
        a, b = u
        v = np.array(slopes(n, F + 1j * tiny, *(a + 1j * tiny * b), 1j * tiny * rate * b[0], 1j * tiny * rate * b[1]))
        return np.array([v.real, v.imag / tiny])
    a = np.array([F * e, F * e * e / (n + 1), F * F * e * e / (n + 1)])
    Z, U = march(rhs, np.array([a, np.array([e + 0 * F, (1 + rate) * e * e / (n + 1), 2 * F * e * e / (n + 1)])]), z0, z1, step, 125)
    return Z, (n - 1) * np.exp(U[:, 0, 2]) * U[:, 1, 2] * np.exp(-2 * Z)[:, None]


SOLVED = ((4, 3), (4, 4), (4, 5), (4, 6), (4.5, 4), (4.5, 5), (4.5, 6), (5, 4), (5, 5), (5, 6), (5, 7))


def push_rows():
    """rate of change of F by the next reversal against the one it has, and both where F is least"""
    from scipy.interpolate import CubicSpline
    rows = []
    for D in (4, 4.5, 5):
        n, s, Fs = D - 2, math.sqrt(D - 1), np.arange(1.25, 4.001, 0.05)
        Z, c = answer(n, Fs)
        rows += [(D, "", f"F {F:.1f}", "tail_per_change_of_rate", float(v)) for F, v in zip(Fs, c[-1]) if abs(F * 2 - round(F * 2)) < 1e-9]
        rows.append((D, "", "", "its_change_from_z_5_to_6", float(np.abs(c[-1] / c[-3] - 1).max())))
        amount = CubicSpline(Fs, c[-1])
        for k in [k for d, k in SOLVED if d == D]:
            h, x, f, L, F = course(D, k)
            change = CubicSpline(x[:: max(1, len(x) // 900)], F[:: max(1, len(x) // 900)]).derivative()
            m = (x > 0.3) & (x < 0.93)
            least = float(x[m][np.argmin(F[m])])
            for at in (0.3, 0.4, 0.5, 0.6, 0.7, least):
                fa, La, Fa = (float(np.interp(at, x, v)) for v in (f, L, F))
                up = -SIGN * 4 * math.exp(h + 2 * s * fa + 2 * La) / float(amount(Fa)) * (2 * s * Fa - 2)
                rows.append((D, k, "least" if at == least else f"{at:g}", "change_of_rate_by_next_reversal", up))
                rows.append((D, k, "least" if at == least else f"{at:g}", "change_of_rate", float(change(at)) / h))
            rows.append((D, k, "least", "share", least))
            for at in (0.1, 0.15, 0.3, 0.5):   # size of y - 1 at r = T, 4 e^(-2 distance from the reversal)
                fa, La = (float(np.interp(at, x, v)) for v in (f, L))
                rows += [(D, k, f"{at:g}", "tail_of_last_reversal", 4 * math.exp(2 * La - 2 * s * fa - h)), (D, k, f"{at:g}", "tail_of_next_reversal", 4 * math.exp(h + 2 * s * fa + 2 * La))]
            for at in np.arange(least, 0.949, 0.002):
                fa, La, Fa = (float(np.interp(at, x, v)) for v in (f, L, F))
                up = 4 * math.exp(h + 2 * s * fa + 2 * La) / float(amount(min(Fa, 4))) * (2 * s * Fa - 2)
                if up > abs(float(change(0.5))) / h:
                    rows.append((D, k, "", "share_where_it_is_as_large_as_the_drift_half_way", float(at)))
                    break
    return rows


def push():
    R, ok = {(D, k, at, name): v for D, k, at, name, v in push_rows()}, True
    print("D 4, 4.5, 5: the core's answer at z = 6 against 5: " + ", ".join(f"{R[D, '', '', 'its_change_from_z_5_to_6']:.0e}" for D in (4, 4.5, 5)))
    for D, k in SOLVED:
        q = [abs(R[D, k, at, "change_of_rate_by_next_reversal"] / R[D, k, at, "change_of_rate"]) for at in ("0.3", "0.4", "0.5", "0.6")]
        m = R[D, k, "least", "change_of_rate_by_next_reversal"]
        print(f"D {D:g}, solution {k}: next reversal's part of dF/dtau at 30, 40, 50, 60 %: " + " ".join(f"{v:.0e}" for v in q) + f"; where F is least, {100 * R[D, k, 'least', 'share']:.0f} %: {m:+.4f} against {R[D, k, '0.5', 'change_of_rate']:+.4f} half way, as large at {100 * R.get((D, k, '', 'share_where_it_is_as_large_as_the_drift_half_way'), math.nan):.0f} %")
        ok &= k < 4 or (q[2] < 0.01 and -0.1 < m / abs(R[D, k, "0.5", "change_of_rate"]) < 0)
    return verdict(ok, "solutions 4 and up: the next reversal makes less than 1 % of dF/dtau half way, and where F turns up it pushes F down, by less than 10 % of it")


def boost_rows():
    rows = []
    for D, k in SOLVED:
        h, x, f, L, F = course(D, k)
        s = math.sqrt(D - 1)
        for at in (0.3, 0.4, 0.5, 0.6):
            fa, La, Fa = (float(np.interp(at, x, v)) for v in (f, L, F))
            rows.append((D, k, f"{at:g}", "arcoth_rate_less_boost_angle", math.atanh(1 / Fa) - math.atanh((fa + h * s / 2) / -La)))
    return rows


def boost():
    R = {}
    for D, k, at, _, v in boost_rows():
        R.setdefault((D, k), []).append(v)
    for (D, k), v in R.items():
        print(f"D {D:g}, solution {k}: arcoth F less the boost angle of the center's place at 30, 40, 50, 60 %: " + " ".join(f"{a:+.3f}" for a in v))
    return verdict(max(abs(a) for (D, k), v in R.items() for a in v if k > 3) < 0.03, "the center keeps its distance from the fixed point, solutions 4 and up")


TABLES = {"swing": swing_rows, "charge": charge_rows, "push": push_rows, "boost": boost_rows}


def write():
    rows = [(name, f"{D:g}", k, at, what, f"{v:.5g}") for name, make in TABLES.items() for D, k, at, what, v in make()]
    with open(CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerows([FIELDS, *rows])
    print(f"{len(rows)} rows")
    return True


def plot():
    """left: one core, the change of its charge and what flows through its edge; right: what the next reversal does to the rate"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    import solution_colors
    svg, w, h, top = G.Svg(1120), 430, 380, 112
    line = lambda X, Y, a, b, c, dash="": svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="2.4"{dash} points="' + " ".join(f"{X(u):.1f},{Y(v):.1f}" for u, v in zip(a, b)) + '"/>')  # noqa: E731

    def head(x, title, *text):
        svg.text(x, 24, title, size=15, fill=G.INK)
        for i, v in enumerate(text):
            svg.text(x, 44 + 16 * i, v, size=12)

    t, F, dt, rhs, Z, V = swing_core(2, 0.6, 0.25, 0.0975)
    j = int(np.argmin(np.abs(Z - 0.6)))
    q, out = V[j][3], 2 * V[j][3] + F * math.exp(2 * Z[j]) * V[j][1] / V[j][0] - rhs(Z[j], V[j])[3]
    head(16, "A balance holds on every course of the center's rate, so it picks none", "One core in four dimensions. Above: its rate F, which falls and rises again at the speed of",
         "the solved solutions. Below, blue: the change of its scalar charge. Orange dots: what flows", "through its edge at r = 1.8 T. The two agree, whether F falls or rises.")
    X, Y = G.axes(svg, 86, top, w, 130, (0, 16), (1.3, 3.1), "time, −ln of the time left T", "rate F")
    line(X, Y, t, F, G.SERIES[2])
    X, Y = G.axes(svg, 86, top + 190, w, 190, (0, 16), (-0.06, 0.06), "time, −ln of the time left T", "change of the charge, unit T²", yfmt=lambda v: f"{v:g}")
    line(X, Y, t, dt(q), G.SERIES[0])
    for a, b in zip(t[::2], out[::2]):
        svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="5" fill="{G.SERIES[1]}" stroke="{G.SURFACE}"/>')

    from scipy.interpolate import CubicSpline
    color, x1, n, s = solution_colors.ramp([1, 2, 3, 4, 5, 6]), 668, 2, math.sqrt(3)
    head(590, "The next reversal does not move the center until late in the rest", "Four dimensions, solutions 4, 5 and 6. Solid: how fast the rate F changes. It falls up to",
         "the gap and rises after it. Dashed: the part of this change that the tail of the next", "reversal makes. It pushes F down, also where F rises.")
    lo, hi = -12, 1
    X, Y = G.Axis(0.2, 0.9, x1, x1 + w), G.Axis(10.0**lo, 10.0**hi, top + h, top, log=True)
    for v in range(2, 10):
        svg.line(X(v / 10), top, X(v / 10), top + h, G.GRID)
        svg.text(X(v / 10), top + h + 15, f"0.{v}", size=11, anchor="middle")
    for e, v in ((0, "1"), (-2, "0.01"), (-4, "0.0001"), (-6, "10⁻⁶"), (-8, "10⁻⁸"), (-10, "10⁻¹⁰"), (-12, "10⁻¹²")):
        svg.line(x1, Y(10.0**e), x1 + w, Y(10.0**e), G.GRID)
        svg.text(x1 - 6, Y(10.0**e) + 4, v, size=11, anchor="end")
    svg.line(x1, top + h, x1 + w, top + h, G.INK_SOFT)
    svg.line(x1, top, x1, top + h, G.INK_SOFT)
    svg.text(x1 + w / 2, top + h + 34, "share of the time between two reversals", size=12, fill=G.INK, anchor="middle")
    svg.add(f'<text x="{x1 - 58}" y="{top + h / 2}" font-size="12" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 {x1 - 58} {top + h / 2})">size of the change of F per unit of time</text>')
    Fs = np.arange(1.25, 4.001, 0.05)
    amount = CubicSpline(Fs, answer(n, Fs)[1][-1])
    for k in (4, 5, 6):
        H, x, f, L, F = course(4, k)
        xs = np.linspace(0.2, 0.9, 351)
        g, fa, La = (np.interp(xs, x, v) for v in (F, f, L))
        drift = np.gradient(g, xs) / H
        up = 4 * np.exp(H + 2 * s * fa + 2 * La) / amount(g) * (2 * s * g - 2)
        for m in (drift < 0, drift > 0):
            m = m & (np.abs(drift) > 4e-3)
            line(X, Y, xs[m], np.abs(drift[m]), color[k])
        m = up > 10.0**lo
        line(X, Y, xs[m], up[m], color[k], ' stroke-dasharray="5 5"')
        svg.text(float(np.interp(-9, np.log10(up), X(xs))) - 8, Y(1e-9), "solution 4" if k == 4 else str(k), size=14, fill=color[k], anchor="end", weight="bold")
    low = G.footnote(svg, ["center_balance.py plot; notes/CENTER_BALANCE.md", "the courses on the right are those of the solved solutions, nothing is fitted"], None, [], top + h + 50)
    text = svg.finish(low)
    if "--check" in sys.argv:
        return verdict(open(SVG, encoding="utf-8").read() == text, "the picture is that of the program")
    open(SVG, "w", encoding="utf-8").write(text)
    return True


if __name__ == "__main__":
    todo = {"laws": laws, "free": free, "swing": swing, "charge": charge, "push": push, "boost": boost, "write": write, "plot": plot}.get(sys.argv[1] if len(sys.argv) > 1 else "")
    sys.exit(not todo() if todo else __doc__)
