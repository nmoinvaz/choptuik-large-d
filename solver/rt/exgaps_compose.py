"""Planted test of the composition bound of step 7 of notes/SECOND_EXISTENCE_PROOF_STEPS.md.

    python3 exgaps_compose.py [--mutate=NAME]      NAME in first, swap, drift, gauge; exits 1 on a miss

V_a are the exact step matrices, P(a+1, b) stored approximations of V(a+1, b) = V_a ... V_b with P(b, b) = I, and H(a, b) >= |V_a P(a, b) -
P(a+1, b)| entrywise (the local defect). Then V(n, b) - P(n, b) = sum_a V(n, a+1) [V_a P(a, b) - P(a+1, b)] exactly, and with
|V(n, a+1)| <= |P(n, a+1)| + Delta(n, a+1) the recursion Delta(n, b) = sum_a (|P(n, a+1)| + Delta(n, a+1)) H(a, b), Delta(n, n) = 0,
bounds |V(n, b) - P(n, b)| entrywise. The first-order version drops Delta inside the sum; it is not a bound when P entries cancel.
The gauge of Lemma 2, 1 - d_t = (1 - xi)(1 - (1 - e^-t) g), composes as d_a(d_b) = d_(a+b) + (1 - xi) g (1 - g)(1 - e^-a)(1 - e^-b) (sympy).
Mutations: first (drop Delta), swap (H(a, b) multiplied from the wrong side), drift (H without the local defect of the last step), gauge (a sign
in the composition of the gauges).
Floating point with a 1e-9 relative slack: a check of the algebra, not an enclosure.
"""
import sys

import numpy as np

MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]

rng = np.random.default_rng(7)
m, n = 6, 7
Vs = [np.linalg.qr(rng.standard_normal((m, m)))[0] @ np.diag(1 + 3 * rng.random(m)) @ np.linalg.qr(rng.standard_normal((m, m)))[0] for _ in range(n)]


def V(hi, lo):
    out = np.eye(m)
    for a in range(lo, hi):
        out = Vs[a] @ out
    return out


# stored P: exact products with a relative perturbation of 2e-2 of each entry's row-column scale; P(b, b) = I
P = {(a, b): V(a, b) * (1 + 0.2 * rng.standard_normal((m, m))) if a > b else np.eye(m) for a in range(n + 1) for b in range(a + 1)}
H = {}
for b in range(n):
    for a in range(b, n):
        loc = np.abs(Vs[a] @ P[(a, b)] - P[(a + 1, b)])
        if MUT == "drift" and a == n - 1:
            loc = 0 * loc
        H[(a, b)] = loc

fails = []
for nn in range(1, n + 1):
    Delta = {nn: np.zeros((m, m))}
    for b in range(nn - 1, -1, -1):
        d = np.zeros((m, m))
        for a in range(b, nn):
            absV = np.abs(P[(nn, a + 1)]) + (0 if MUT == "first" else Delta[a + 1])
            d += (H[(a, b)] @ absV if MUT == "swap" else absV @ H[(a, b)])
        Delta[b] = d
    for b in range(nn):
        exact = np.abs(V(nn, b) - P[(nn, b)]) if nn > b else np.zeros((m, m))
        tel = sum(V(nn, a + 1) @ (Vs[a] @ P[(a, b)] - P[(a + 1, b)]) for a in range(b, nn))
        if np.max(np.abs(tel - (V(nn, b) - P[(nn, b)]))) > 1e-9 * (1 + np.max(np.abs(V(nn, b)))):
            fails.append(("telescoping", nn, b))
        if np.any(exact > Delta[b] * (1 + 1e-9) + 1e-300):
            fails.append(("Delta", nn, b))
import sympy as sp

xi, g, x, y = sp.symbols("xi g x y")
d1 = lambda z, e: 1 - (1 - z) * (1 - (1 - e) * g)
comp = d1(d1(xi, y), x) - d1(xi, x * y)
claim = (1 if MUT == "gauge" else -1) * (1 - xi) * g * (1 - g) * (1 - x) * (1 - y)
if sp.expand(comp + claim) != 0:
    fails.append(("gauge", 0, 0))
print("composition bound:", "OK" if not fails else f"FAIL {len(fails)} misses, first {fails[0]}")
print("PASS" if not fails else "FAIL")
sys.exit(1 if fails else 0)
