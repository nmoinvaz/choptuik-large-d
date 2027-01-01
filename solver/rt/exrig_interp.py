"""Item 5 of notes/SECOND_EXISTENCE_PROOF_STEPS.md: what a change of B = DN(x_bar(t)) inside a window does to the propagator.

    python3 exrig_interp.py [--orbit ORBIT.npz] [--mutate=NAME]      exits 1 on a miss

A. Planted (every run). U' = A(t) U on [0, tau] with A = L + B(t), B(t) = B0 + B1 cos(w t); A~ the piecewise linear interpolation
   of A at m + 1 equal nodes; V, V~ their propagators from `solve_ivp` (DOP853, rtol 1e-13). The inequality of the note (Duhamel)
       |V - V~| <= delta tau e^(alpha tau),   delta = sup |A - A~|, alpha = sup max(|A|, |A~|) (operator 2-norm),
   holds for m = 1 to 16, and the printed ratio bound / actual shows how much it gives away. The mutation `noexp` (no exponential)
   and `nodes` (delta measured at the nodes only, where the interpolation error is zero) must exit 1.
B. The float64 orbit (numerical evidence, with --orbit): the largest column sum of B(t) - B~(t) on the group j of `Tangent` (nc = 40),
   B~ the piecewise linear interpolation of the matrices at m + 1 equal times, sampled at 8 m + 1 times; and the window matrix of
   `Tangent.window` at 2, 4 and 8 steps, with the differences between them. A sampled sup is not a bound.
"""
import argparse
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MUT = None


def propagator(A, tau, n):
    def rhs(t, y):
        return (A(t) @ y.reshape(n, n)).ravel()
    s = solve_ivp(rhs, (0, tau), np.eye(n).ravel(), method="DOP853", rtol=1e-13, atol=1e-15)
    return s.y[:, -1].reshape(n, n)


def planted():
    rng = np.random.default_rng(5)
    n, tau, w = 3, 1.0, 9.0
    L = np.array([[-1.0, 6.0, 0.0], [-6.0, -1.0, 0.0], [0.0, 0.0, 2.5]])
    B0 = rng.normal(size=(n, n)) * 0.8
    B1 = rng.normal(size=(n, n)) * 1.5
    A = lambda t: L + B0 + B1 * np.cos(w * t)
    bad = []
    print("A. planted: |V - V~|_2, delta, alpha, bound delta tau e^(alpha tau), bound / actual")
    tt = np.linspace(0, tau, 4001)
    for m in (1, 2, 4, 8, 16):
        nodes = np.linspace(0, tau, m + 1)
        Anodes = np.array([A(t) for t in nodes])

        def At(t):
            i = min(int(t / tau * m), m - 1)
            f = (t - nodes[i]) / (nodes[i + 1] - nodes[i])
            return (1 - f) * Anodes[i] + f * Anodes[i + 1]
        V, Vt = propagator(A, tau, n), propagator(At, tau, n)
        act = np.linalg.norm(V - Vt, 2)
        grid = nodes if MUT == "nodes" else np.union1d(tt, nodes)
        delta = max(np.linalg.norm(A(t) - At(t), 2) for t in grid) * (1 + 1e-9)
        alpha = max(max(np.linalg.norm(A(t), 2), np.linalg.norm(At(t), 2)) for t in tt)
        bound = delta * tau * (1.0 if MUT == "noexp" else np.exp(alpha * tau))
        print(f"   m = {m:2d}: {act:.3e}  {delta:.3e}  {alpha:.3f}  {bound:.3e}  {bound / act:.2e}")
        if not act <= bound:
            bad.append(f"A: m = {m}")
    return bad


def on_orbit(orbit):
    import cone_linear as cl
    t = cl.Tangent(orbit, 0.22, 40)
    T, G = t.T, t.G
    t0, t1 = 3 * T / G, 4 * T / G
    N = t.b.N
    col = lambda M: np.abs(M).sum(axis=0).max()
    print(f"B. float64 orbit {os.path.basename(orbit)}, group 4 of {G}, tau = {t1 - t0:.5f}, nc = 40")
    cache = {}

    def Bm(x):
        if x not in cache:
            cache[x] = t.DN(t.data(x))
        return cache[x]
    L = t.b.L
    for m in (1, 2, 4):
        nodes = np.linspace(t0, t1, m + 1)
        Bn = [Bm(x) for x in nodes]
        worst, size = 0.0, 0.0
        for x in np.linspace(t0, t1, 8 * m + 1):
            i = min(int((x - t0) / (t1 - t0) * m), m - 1)
            f = (x - nodes[i]) / (nodes[i + 1] - nodes[i])
            d = Bm(x) - ((1 - f) * Bn[i] + f * Bn[i + 1])
            worst, size = max(worst, col(d)), max(size, col(Bm(x)))
        print(f"   m = {m}: largest column sum of B - B~ over 8 m + 1 times {worst:.3e} (of |B| {size:.3e}; |L| {col(np.kron(np.eye(2), L)):.2e})")
    Us = {s: t.window(t0, t1, s) for s in (2, 4, 8, 16)}
    lo = np.r_[np.arange(16), N + np.arange(16)]
    for a, b in ((2, 4), (4, 8), (8, 16)):
        d = np.abs(Us[a] - Us[b])[np.ix_(lo, lo)].max() / np.abs(Us[b][np.ix_(lo, lo)]).max()
        print(f"   window matrix, {a} against {b} steps: largest relative entry difference {d:.3e} (degrees below 16)")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--orbit")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    bad = planted()
    if a.orbit and not MUT:
        on_orbit(a.orbit)
    print("FAIL: " + ", ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
