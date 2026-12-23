#!/usr/bin/env python3
"""Planted linear system for Lemma J1's closing argument (proof/J1_lemma.md 6): a system of the same shape as the inner secant
equation with a known jump whose label vanishes at u*, which the argument must NOT prove zero.

    P' = Phi/(2z),   Phi' = Phi/(2z^2) + (lam + f1 z) Phi/z + (cA P + cB C)/z,   C' = kP P + kC C     (scalar, V = 1)

with the constants of the M = 1 record (b5_labelflow_path_u0.00919681.json: gamma_F, gamma_P, gamma_C, kappa_P, kappa_C, mu).
a~ = z^-lam e^{1/(2z)} Phi is the label. The argument of j1_close.py reads a~(u*) = 0 as a~(z1) = 0 when
r_tot = (e^G - 1) + d e^G < 1, G = int g, d = the slow-data rate 2 u (gamma_P c_P + gamma_C c_C') (j1_close.r_tot).
Data: psi_P(z1) = c_P psi_Phi(z1), psi_C(z1) = c_C psi_Phi(z1), z1 = 1e-3, u* = 0.00919681.
Checks (all by integrating the system in double precision, Crank-Nicolson on a geometric grid of ratio 1 + 5e-4):
  (A) c_P = c_C = 1e-8, like the real data: the integrated |a~(u*) - a~(z1)| is at most the bound and a~(u*) != 0.
  (B) c_P (negative, from the affine dependence) so that a~(u*) = 0 with psi_Phi(z1) != 0 (a nonzero jump with vanishing label): the bound must be >= 1
      (the argument refuses). Several c_P between: the integrated change is always at most the bound.
    python3 j1_planted.py [--mutate=slow100]
        slow100: the slow-data rate of the bound divided by 100: the bound then claims r_tot < 1 for case (B): exit 1 (caught).
        exit 0 when (A) and (B) hold; 1 when a check fails.
Needs python-flint 0.9.0.
"""
import json
import os
import sys


HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.argv, _argv = [sys.argv[0]], sys.argv
import la  # noqa: E402
import j1_close as J  # noqa: E402
sys.argv = _argv

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
Z1, U = 1e-3, 0.00919681
rec = json.load(open(os.path.join(HERE, J.FILES["label"])))
LAM, F1, CA, CB, KP, KC = rec["mu_lo"], rec["coef_sup"]["gF"], rec["coef_sup"]["gP"], rec["coef_sup"]["gC"], \
    rec["coef_sup"]["kP"], rec["coef_sup"]["kC"]
EKU = float(la.exp(J.arb(repr(KC)) * J.arb(repr(U))).upper())                  # e^{kappa_C u*}


def mat(z):
    zp, zm, d = la.fpow(z, -LAM - 1), la.fpow(z, LAM - 1), 1 / (2 * z * z)
    return [[F1, zp * CA, zp * CB], [zm / 2, -d, 0.0], [0.0, KP, -d + KC]]


def solve3(A, b):
    """Gaussian elimination with partial pivoting on Python floats (+, -, *, / only)"""
    A = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(3):
        p = max(range(k, 3), key=lambda r: abs(A[r][k]))
        A[k], A[p] = A[p], A[k]
        for r in range(k + 1, 3):
            f = A[r][k] / A[k][k]
            A[r] = [A[r][c] - f * A[k][c] for c in range(4)]
    x = [0.0] * 3
    for k in (2, 1, 0):
        x[k] = (A[k][3] - sum(A[k][c] * x[c] for c in range(k + 1, 3))) / A[k][k]
    return x


def integrate(cP, cC, q=1 + 5e-4):
    """a~(u*) of the planted system started from a~(z1) = 1 with the slow data cP, cC (per unit psi_Phi): the phi-variables
    (a~, e^{1/(2z)} P, e^{1/(2z)} C), Crank-Nicolson on a geometric grid of ratio q (A-stable: the slow rows have -1/(2z^2))"""
    y = [1.0, cP * la.fpow(Z1, LAM), cC * la.fpow(Z1, LAM)]
    z = Z1
    while z < U:
        z2 = min(z * q, U)
        h = z2 - z
        M1, M2 = mat(z), mat(z2)
        rhs = [y[i] + h / 2 * sum(M1[i][j] * y[j] for j in range(3)) for i in range(3)]
        y = solve3([[(1.0 if i == j else 0.0) - h / 2 * M2[i][j] for j in range(3)] for i in range(3)], rhs)
        z = z2
    return y[0]


def bound(cP, cC):
    """r_tot of the closing for the planted constants (the same r_tot as j1_close)"""
    u = J.arb(repr(U))
    G = (F1 + CA) * (U - Z1) + 2 * CB * KP * EKU * (U ** 3 - Z1 ** 3) / 3
    c2 = EKU * (abs(cC) + KP * U * abs(cP))
    d = float((2 * u * (CA * abs(cP) + CB * c2)).upper())
    if MUT == "slow100":
        d = d / 100
    return float(J.r_tot(J.arb(repr(G)), J.arb(repr(d))))


def main():
    bad = 0
    a1 = integrate(1e-8, 1e-8)
    chg, r = abs(a1 - 1), bound(1e-8, 1e-8)
    okA = chg <= r and a1 != 0 and r < 1
    print(f"(A) c = 1e-8: integrated a~(u*) = {a1:.6f}, |a~(u*) - a~(z1)| = {chg:.6f} <= bound {r:.6f}: {okA}")
    bad += not okA
    a0 = integrate(0.0, 0.0)                                             # a~(u*) is affine in (c_P, c_C): two runs give c_P*
    cstar = -a0 / (integrate(1.0, 0.0) - a0)
    azero = integrate(cstar, 0.0)
    rB = bound(cstar, 0.0)
    okB = abs(azero) < 1e-9 and rB >= 1
    print(f"(B) c_P* = {cstar:.5f}: a~(u*) = {azero:.2e} with a~(z1) = 1 (a nonzero jump, label 0 at u*); bound r_tot = {rB:.4f} >= 1: {okB}")
    bad += not okB
    okC = True
    for c in (1e-4, -1e-2, -0.1, -1.0, cstar / 2, cstar, 2 * cstar):
        v = abs(integrate(c, 0.0) - 1)
        okC &= v <= bound(c, 0.0)
        print(f"    c_P = {c:10.4g}: integrated change {v:10.5f}  bound {bound(c, 0.0):12.5f}")
    print(f"(C) the integrated change is at most the bound at every c_P: {okC}")
    bad += not okC
    if MUT:
        print(f"MUTATION {MUT}: a check must fail: {'caught' if bad else 'NOT caught'}")
        return 1 if bad else 0
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
