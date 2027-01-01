"""Planted-truth test of Lemma 1(b) of notes/SECOND_EXISTENCE_D4.md: a candidate y for the cone function c-hat with defect d has error
at most 2a, a = |d| (1 + sbar |k| G / 3), G >= |Gamma| |1/Gamma|, Gamma = exp int k, k = W - 2y, when 4ab < 1, b = sbar G / 3.

    python3 exrev_lemma1.py [--mutate=NAME]       NAME in amp, small; exits 1 when an error exceeds its bound

Here s runs over the real segment [0, 1] (sbar = 1), with q and W of the stored orbit at window 1, u = 0, and Psi = A_1 q. The true c-hat
solves c = A_1[W + s (W c - Psi^2 - c^2)] (Newton on a Chebyshev collocation of degree 60). The candidates are c + e * (1 + 3 s - s^2) for
several e. Float64, so the checks stop at 1e-10. The mutations replace the bound by one without the factor (1 + sbar |k| G / 3)
(amp) and by a times 0.02 (small); both must fail. Independent of cone_*.py (reads only data/exist2_orbit.json).
"""
import json
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C
from numpy.polynomial import legendre as Lg
from scipy.optimize import fsolve

HERE = os.path.dirname(os.path.abspath(__file__))
SA, SB = -0.25, 1.05
SC, H = (SA + SB) / 2, (SB - SA) / 2
MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]

NC = 60
tau, wt = Lg.leggauss(120)
tau, wt = (tau + 1) / 2, wt / 2
xn = (1 - np.cos(np.pi * np.arange(NC + 1) / NC)) / 2          # nodes on [0, 1]
V0 = C.chebvander(2 * xn - 1, NC)


def load():
    d = json.load(open(os.path.join(HERE, "data", "exist2_orbit.json")))
    P = d["P"]
    return (np.array([int(x, 16) / 2.0 ** P for x in d["q"]]), np.array([int(x, 16) / 2.0 ** P for x in d["W"]]))


qc, Wc = load()
sv = lambda s: (s - SC) / H
qf = lambda s: C.chebval(sv(s), qc)
Wf = lambda s: C.chebval(sv(s), Wc)
def Psi(s):
    """Psi = s^-2 int_0^s t q dt = int_0^1 tau q(tau s) dtau, for an array s."""
    s = np.asarray(s, float)
    return np.tensordot(wt * tau, qf(tau[:, None] * s.ravel()[None, :]), axes=(0, 0)).reshape(s.shape)


def A1(fun, s):
    """int_0^1 tau f(tau s) dtau at each s."""
    s = np.asarray(s, float)
    return np.tensordot(wt * tau, fun(tau[:, None] * s.ravel()[None, :]), axes=(0, 0)).reshape(s.shape)


def interp(vals):
    co = np.linalg.solve(V0, vals)
    return lambda s: C.chebval(2 * np.asarray(s) - 1, co)


GRID = tau[:, None] * xn[None, :]
PSI_GRID = Psi(GRID.ravel()).reshape(GRID.shape)
WG = Wf(GRID)


def rhs(vals):
    c = interp(vals)(GRID)
    f = WG + GRID * (WG * c - PSI_GRID ** 2 - c ** 2)
    return np.tensordot(wt * tau, f, axes=(0, 0))


def true_chat():
    x = np.zeros(NC + 1)
    return fsolve(lambda v: rhs(v) - v, x, xtol=1e-14)


def sup(vals_fun, m=400):
    s = np.linspace(0, 1, m)
    return np.abs(vals_fun(s)).max()


def main():
    ch = true_chat()
    c = interp(ch)
    print("residual of the true c-hat:", np.abs(rhs(ch) - ch).max())
    bad = False
    for e in (1e-8, 1e-6, 1e-4, 1e-3, 1e-2):
        y = lambda s, e=e: c(s) + e * (1 + 3 * np.asarray(s) - np.asarray(s) ** 2)
        yv = y(xn)
        d = lambda s: A1(lambda t: Wf(t) + t * (Wf(t) * y(t) - Psi(t) ** 2 - y(t) ** 2), s) - y(s)
        dn = sup(d, 200)
        k = lambda s: Wf(s) - 2 * y(s)
        sk = sup(k, 400)
        ss = np.linspace(0, 1, 400)
        ik = np.array([np.sum(wt * k(t * tau)) * t for t in ss])
        G = np.exp(ik).max() * np.exp(-ik).max()
        a = dn * (1 + sk * G / 3) * (0.02 if MUT == "small" else 1.0)
        if MUT == "amp":
            a = dn
        b = G / 3
        err = sup(lambda s: c(s) - y(s), 400)
        ok = 4 * a * b < 1
        bound = 2 * a
        print(f"e {e:.0e}: |defect| {dn:.3e}  G {G:.3f}  |k| {sk:.3f}  4ab {4 * a * b:.2e}  bound {bound:.3e}  true error {err:.3e}  "
              f"ratio {err / bound:.3f}")
        if ok and err > bound * (1 + 1e-9) and err > 1e-10:
            bad = True
    print(f"mutate={MUT}  {'FAIL' if bad else 'PASS'}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
