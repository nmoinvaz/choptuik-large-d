"""Second derivation of the light-ray flow at D = 4, against the right-hand side of cone_core.py.

The state of the note is x = (q, W) with Psi = A_1 q (= phi_s) and W = G_s = 2 c_s (Omega^2 = 4 l^2 e^(2 sigma) e^G).
This script does not use the cone functions beta, Z, chi, M, a of the note. From x it integrates the ray ODEs of the
double null system from s = 0 (exrev_eqs.py checks them with sympy):

    R_s = A,  A_s = 2 E A - R Psi^2,  Omega_s = E Omega,  M_s = R^2 (1 - 2M/R) Psi^2 / (2 A),
    B = -Omega^2 (1 - 2M/R) / (4 A),  (R Wp)_s = -B Psi,  B_s = -Omega^2 M / (2 R^2)

with E = W/2, R(0) = 0, A(0) = 1, Omega(0) = 2. The equations are homogeneous in (R, A, Omega, M, B) of degree 1, so the
start value 1 is no restriction. Then N_q = -Psi_s + F + (s F)_s and N_W = 2 E_sigma - 2 ((1-s) E)_s with F = Wp_s and
E_sigma - ((1-s) E)_s = -B_s / R - Wp Psi. The stored orbit state x_0 of data/exist2_orbit.json is evaluated on the
Chebyshev grid of cone_core.Cone(4, n, -1/4, 21/20) and both right-hand sides are compared.

    python3 exrev_flow.py [--mutate=NAME]       NAME in aeq, mass, nq, wp; exits 1 when the largest difference > 1e-6

Float64 only: the comparison is of formulas, so 1e-8 is plenty.
"""
import json
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_core  # noqa: E402

SA, SB = -0.25, 1.05
SC, H = (SA + SB) / 2, (SB - SA) / 2
MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]


def load(path):
    d = json.load(open(path))
    P = d["P"]
    q = np.array([int(x, 16) / 2.0 ** P for x in d["q"]])
    W = np.array([int(x, 16) / 2.0 ** P for x in d["W"]])
    return q, W


def my_rhs(qc, Wc, n=300):
    """Collocation on n + 1 Chebyshev points of [0, 1]. Returns s, N_q, N_W, and the largest relative difference of the two
    expressions for B_s."""
    k = np.arange(n + 1)
    s = (1 - np.cos(np.pi * k / n)) / 2
    x = 2 * s - 1
    c = np.ones(n + 1)
    c[0] = c[-1] = 2
    c *= (-1.0) ** k
    dx = x[:, None] - x[None, :] + np.eye(n + 1)
    D = (c[:, None] / c[None, :]) / dx
    D -= np.diag(D.sum(axis=1))
    D *= 2.0                                                  # d/ds = 2 d/dx
    sv = lambda y: (y - SC) / H
    q = C.chebval(sv(s), qc)
    qp = C.chebval(sv(s), C.chebder(qc, scl=1 / H))
    Wn = C.chebval(sv(s), Wc)
    sqc = C.chebmul([SC, H], qc)
    Ic = C.chebint(sqc, lbnd=sv(0.0), scl=H)
    Psi = np.r_[q[0] / 2.0, C.chebval(sv(s[1:]), Ic) / s[1:] ** 2]
    Psi = D @ (s * 0 + 1) * 0 + Psi                              # keep the shape
    Psi[0] = q[0] / 2.0
    Psip = np.r_[(qp[0]) / 3.0, (q[1:] - 2 * Psi[1:]) / s[1:]]
    E = Wn / 2.0
    I = np.eye(n + 1)
    a3 = 3.0 if MUT == "aeq" else 2.0
    m2 = 1.0 if MUT == "mass" else 2.0
    # R' = A, A' = a3 E A - R Psi^2, R(0) = 0, A(0) = 1
    Z = np.zeros((n + 1, n + 1))
    Mx = np.block([[D, -I], [np.diag(Psi ** 2), D - a3 * np.diag(E)]])
    rhs = np.zeros(2 * n + 2)
    Mx[0, :] = 0
    Mx[0, 0] = 1
    Mx[n + 1, :] = 0
    Mx[n + 1, n + 1] = 1
    rhs[n + 1] = 1.0
    y = np.linalg.solve(Mx, rhs)
    R, A = y[:n + 1], y[n + 1:]
    # Omega' = E Omega, Omega(0) = 2
    Mo = D - np.diag(E)
    Mo[0, :] = 0
    Mo[0, 0] = 1
    ro = np.zeros(n + 1)
    ro[0] = 2.0
    Om = np.linalg.solve(Mo, ro)
    # mt = M / R^3:  R mt' + (3 A + R^2 Psi^2 (2/m2) / A) mt = Psi^2 / (m2 A)
    Mm = np.diag(R) @ D + np.diag(3 * A + 2.0 / m2 * R ** 2 * Psi ** 2 / A)
    mt = np.linalg.solve(Mm, Psi ** 2 / (m2 * A))
    Nn = 1 - 2 * R ** 2 * mt
    B = -Om ** 2 * Nn / (4 * A)
    # R W' + A W = -B Psi
    Mw = np.diag(R) @ D + np.diag(A)
    Wp = np.linalg.solve(Mw, -B * Psi)
    F = np.r_[Psi[0] * 0, ((-B * Psi - A * Wp) / R)[1:]]
    if MUT == "wp":
        F = -F
    M = R ** 3 * mt
    Bs = np.r_[0.0, (-Om ** 2 * M / (2 * R ** 2))[1:]]
    As = a3 * E * A - R * Psi ** 2
    Msd = np.r_[0.0, (R ** 2 * Nn * Psi ** 2 / (m2 * A))[1:]]
    Ns = np.r_[0.0, (-2 * Msd / R + 2 * M * A / R ** 2)[1:]]
    Bs2 = B * (2 * E + Ns / Nn - As / A)
    Fs = np.r_[0.0, ((-Bs * Psi - B * Psip - As * Wp - 2 * A * F) / R)[1:]]
    Nq = -Psip + F + F + s * Fs
    if MUT == "nq":
        Nq = Nq + Psip
    NW = 2.0 * (np.r_[0.0, (-Bs / R)[1:]] - Wp * Psi)
    rel = np.abs(Bs - Bs2)[2:] / (np.abs(Bs[2:]) + 1e-30)
    return s, Nq, NW, rel


def main():
    q, W = load(os.path.join(HERE, "data", "exist2_orbit.json"))
    n = len(q) - 1
    cn = cone_core.Cone(4, n, SA, SB)
    tt = (cn.s - SC) / H
    qv, Wv = C.chebval(tt, q), C.chebval(tt, W)
    Nq, NW = cn.N(qv, Wv)
    cq = C.chebfit(tt, Nq.v, n)
    cw = C.chebfit(tt, NW.v, n)
    s, mq, mW, rel = my_rhs(q, W)
    sel = (s > 0.08)
    rq = C.chebval((s[sel] - SC) / H, cq)
    rw = C.chebval((s[sel] - SC) / H, cw)
    eq = np.max(np.abs(mq[sel] - rq)) / np.max(np.abs(rq))
    eW = np.max(np.abs(mW[sel] - rw)) / np.max(np.abs(rw))
    print("points %d  scale |N_q| %.4g |N_W| %.4g" % (sel.sum(), np.max(np.abs(rq)), np.max(np.abs(rw))))
    print("max relative difference  N_q %.3e  N_W %.3e  (B_s two ways, median %.2e)" % (eq, eW, np.median(rel)))
    bad = max(eq, eW) > 1e-6
    print("mutate=%s  %s" % (MUT, "FAIL" if bad else "PASS"))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
