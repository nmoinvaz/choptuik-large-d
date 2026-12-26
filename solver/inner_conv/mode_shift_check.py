#!/usr/bin/env python3
"""mode_shift_check.py: at D = infinity a test field on the echoing solution gives a perturbation of the solution itself, with the growth rate raised by 2 (#361, proof/A_all_modes_shift.md).

With D = (1/c) d_t the equations are phi_s = D^2 phi, c_s = sigma kappa^2 c, kappa = D phi. Checked on the jets of (kappa, f, a) along the curve, where [d_s, D] = -sigma kappa^2 D:
for u_s = D^2 u and f = D u, the pair delta phi = D f + kappa a, delta c / c = D a + sigma kappa f with a_s = sigma (kappa^2 a + kappa D f - f D kappa) solves the linearized equations.

    mode_shift_check.py [--mutate=sign|gauge|coef]      sign: the kappa f term of delta c with the other sign; gauge: a_s without its last term; coef: delta phi = 2 D f + kappa a
    mode_shift_check.py modes --states=DIR [--mutate=rate]   the spherical modes of data/modes_by_solution.csv against the test field's eigenvalues (mode_tensor.py's operator, l = 0) plus 2;
                                                       rate: plus 1.9. DIR holds first_inf.npz and second_inf.npz (mode_tensor.py's docstring)"""
import csv
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
mutate = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), None); assert mutate in (None, "sign", "gauge", "coef", "rate")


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


if "modes" in sys.argv[1:]: sys.exit(modes())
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
