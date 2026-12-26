#!/usr/bin/env python3
"""mode_shift_check.py: at D = infinity a test field on the echoing solution gives a perturbation of the solution itself, with the growth rate raised by 2 (#361, proof/A_all_modes_shift.md).

With D = (1/c) d_t the equations are phi_s = D^2 phi, c_s = sigma kappa^2 c, kappa = D phi. Checked on the jets of (kappa, f, a) along the curve, where [d_s, D] = -sigma kappa^2 D:
for u_s = D^2 u and f = D u, the pair delta phi = D f + kappa a, delta c / c = D a + sigma kappa f with a_s = sigma (kappa^2 a + kappa D f - f D kappa) solves the linearized equations.

    mode_shift_check.py [--mutate=sign|gauge|coef]      sign: the kappa f term of delta c with the other sign; gauge: a_s without its last term; coef: delta phi = 2 D f + kappa a
    mode_shift_check.py converse [--mutate=drift|metric]   a perturbation (p, g) of the solution given, f and a are continued in s by f_s = delta kappa - a D kappa and a_s = sigma (kappa p - f D kappa),
                                                       which hold no t-derivative of f or a: the errors E1 = D f + kappa a - p and E2 = D a + sigma kappa f - g then solve a linear equation in s without a
                                                       source, and where they vanish f_s = D^2 f - sigma kappa^2 f. drift: f_s without a D kappa; metric: g_s with half its value
    mode_shift_check.py modes --states=DIR [--mutate=rate]   the spherical modes of data/modes_by_solution.csv against the test field's eigenvalues (mode_tensor.py's operator, l = 0) plus 2;
                                                       rate: plus 1.9. DIR holds first_inf.npz and second_inf.npz (mode_tensor.py's docstring)"""
import csv
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
mutate = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), None); assert mutate in (None, "sign", "gauge", "coef", "rate", "drift", "metric")


def modes():
    import numpy as np
    states = next(v[9:] for v in sys.argv[1:] if v.startswith("--states=")); sys.argv = [sys.argv[0]]
    import mode_tensor as mt
    shift = 1.9 if mutate == "rate" else 2; bad = 0; rows = list(csv.DictReader(open(os.path.join(HERE, "data", "modes_by_solution.csv"))))
    for sol, name in (("1", "first_inf"), ("2", "second_inf")):
        bg = mt.Bg(os.path.join(states, name + ".npz")); ev = np.linalg.eigvals(mt.Op(bg, 0, bg.J, bg.M, "odd").mat)
        mine = [r for r in rows if r["solution"] == sol]; top = max(((r["precision"] == "dd", int(r["J"]), int(r["M"])) for r in mine))
        for r in mine:
            if (r["precision"] == "dd", int(r["J"]), int(r["M"])) != top or r["role"] == "left" and sol != "1": continue
            z = complex(float(r["re"]), float(r["im"])); d = min(abs(ev - (z - shift) - 2j * bg.w * k).min() for k in range(-3, 4)); lim = 1e-3 if r["role"] == "left" else 1e-4
            bad += not d < lim; print(f"  [{'ok' if d < lim else 'FAIL'}] solution {sol}, spherical mode {z.real:+.8f} {z.imag:+.8f}i: a test-field eigenvalue plus {shift} at distance {d:.1e} (limit {lim:.0e})")
    print("PASS" if not bad else f"{bad} FAILED"); return 1 if bad else 0


def converse():
    n = 7; sg = sp.Symbol("sigma"); names = "kpgfa"; J = {v: [sp.Symbol(f"{v}{j}") for j in range(n)] for v in names}
    D = lambda e: sp.expand(sum(sp.diff(e, J[v][j]) * J[v][j + 1] for v in names for j in range(n - 1)))
    k, P, g, f, a = (J[v][0] for v in names); dk = J["p"][1] - g * k; k1 = J["k"][1]
    start = {"k": J["k"][2] - sg * k ** 3, "p": D(dk) - g * k1, "g": (1 if mutate == "metric" else 2) * sg * k * dk, "f": dk - (0 if mutate == "drift" else a * k1), "a": sg * (k * P - f * k1)}
    S = {}
    for v in names:
        e = sp.expand(start[v])
        for j in range(3): S[J[v][j]] = e; e = sp.expand(D(e) - sg * k ** 2 * J[v][j + 1])
    ds = lambda e: sp.expand(sum(sp.diff(e, v) * r for v, r in S.items())); E1 = J["f"][1] + k * a - P; E2 = J["a"][1] + sg * k * f - g
    rest = {"d_s E1 + sigma kappa^2 E1 + D kappa E2": ds(E1) + sg * k ** 2 * E1 + k1 * E2, "d_s E2 + sigma kappa^2 E2 + sigma D kappa E1": ds(E2) + sg * k ** 2 * E2 + sg * k1 * E1,
            "f_s - (D^2 f - sigma kappa^2 f) + D E1 - kappa E2": start["f"] - J["f"][2] + sg * k ** 2 * f + D(E1) - k * E2}
    bad = 0
    for what, e in rest.items(): e = sp.expand(e); bad += e != 0; print(f"  [{'ok' if e == 0 else 'FAIL'}] {what} = {str(e)[:120]}")
    print("PASS" if not bad else f"{bad} FAILED"); return 1 if bad else 0


if "modes" in sys.argv[1:]: sys.exit(modes())
if "converse" in sys.argv[1:]: sys.exit(converse())
N = 8; sg = sp.Symbol("sigma"); K, F, A = ([sp.Symbol(f"{n}{j}") for j in range(N)] for n in ("k", "f", "a"))


def D(e): return sp.expand(sum(sp.diff(e, v[j]) * v[j + 1] for v in (K, F, A) for j in range(N - 1)))


def flow():
    """d_s of every jet: d_s D^(j+1) g = D (d_s D^j g) - sigma kappa^2 D^(j+1) g"""
    last = 0 if mutate == "gauge" else 1
    start = {K[0]: K[2] - sg * K[0] ** 3, F[0]: F[2] - sg * K[0] ** 2 * F[0], A[0]: sg * (K[0] ** 2 * A[0] + K[0] * F[1] - last * F[0] * K[1])}
    out = {}
    for v in (K, F, A):
        e = start[v[0]]
        for j in range(4): out[v[j]] = sp.expand(e); e = D(e) - sg * K[0] ** 2 * v[j + 1]
    return out


S = flow(); ds = lambda e: sp.expand(sum(sp.diff(e, v) * r for v, r in S.items()))
p = 2 if mutate == "coef" else 1; q = -sg if mutate == "sign" else sg
dphi = p * F[1] + K[0] * A[0]; g = A[1] + q * K[0] * F[0]; dkappa = D(dphi) - g * K[0]
r1 = sp.expand(ds(dphi) - (D(dkappa) - g * K[1])); r2 = sp.expand(ds(g) - 2 * sg * K[0] * dkappa)
print("d_s delta phi - delta(D^2 phi) =", r1); print("d_s (delta c / c) - 2 sigma kappa delta kappa =", r2)
ok = r1 == 0 and r2 == 0; print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
