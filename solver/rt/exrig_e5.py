"""Step 1, the part of the series at the center that is not an order count (notes/SECOND_EXISTENCE_PROOF_STEPS.md 3.4), symbolically.

    python3 exrig_e5.py [--mutate=NAME]      exits 1 on a miss

With E1 (r phi_uv + r_u phi_v + r_v phi_u), E2 (r r_uv + r_u r_v + e^(2c)/4), E3 (r_vv - 2 c_v r_v + r phi_v^2), E4 (the same in u) and E5
(r c_uv + r_uv + r phi_u phi_v), functions of (u, v):
  A  (r E3)_u + 2 r_v E5 vanishes identically once r_uv and phi_uv (and their derivatives) are replaced through E2 and E1: so E1, E2
     and E3 give E5 wherever r_v is not zero (r_v = e^(c_0)/2 at the center);
  B  the swap of the jets (a, b) -> (b, a) with r -> -r maps E1 to -E1, E2 to E2, E3 to -E4, E4 to -E3, E5 to -E5 (as expressions).
With the identity (r K)_v = 0 for K = E4's left side when E1, E2, E5 hold (exgaps_step1.py B1) this gives parity at every order:
E1 to E3 fix the series, E5 follows (A), E4 follows ((r K)_v = 0 and r = O(delta)), the swapped series solves the same three
equations with the same r_1 and the same free phi_0, c_0, so it is the series (uniqueness of the stages), and r is odd in delta,
phi and c even.

Mutations (each must exit 1): e3 (a sign in the c_v r_v term of E3), e5 (a sign in E5), swap (r -> r without the minus sign).
"""
import sys

import sympy as sp

MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]

O = 4
J = lambda n: {(a, b): sp.Symbol(f"{n}{a}{b}") for a in range(O) for b in range(O)}
R, P, C = J("r"), J("p"), J("c")
s3 = -1 if MUT == "e3" else 1
s5 = -1 if MUT == "e5" else 1


def eqs(R, P, C):
    r, c = R[0, 0], C[0, 0]
    E1 = r * P[1, 1] + R[1, 0] * P[0, 1] + R[0, 1] * P[1, 0]
    E2 = r * R[1, 1] + R[1, 0] * R[0, 1] + sp.exp(2 * c) / 4
    E3 = R[0, 2] - 2 * s3 * C[0, 1] * R[0, 1] + r * P[0, 1] ** 2
    E4 = R[2, 0] - 2 * C[1, 0] * R[1, 0] + r * P[1, 0] ** 2
    E5 = r * C[1, 1] + R[1, 1] + s5 * r * P[1, 0] * P[0, 1]
    return E1, E2, E3, E4, E5


def D(e, w):
    s = 0
    for X in (R, P, C):
        for (a, b), sym in X.items():
            if e.has(sym):
                nx = (a + 1, b) if w == "u" else (a, b + 1)
                s += sp.diff(e, sym) * X[nx]
    return s


bad = []


def check(name, expr):
    e = sp.simplify(expr)
    ok = e == 0
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  residual {e}"))
    if not ok:
        bad.append(name)


E1, E2, E3, E4, E5 = eqs(R, P, C)
rr = sp.solve(E2, R[1, 1])[0]
pp = sp.solve(E1, P[1, 1])[0]


def red(e):
    for _ in range(4):
        e = e.subs({R[1, 1]: rr, P[1, 1]: pp})
        e = e.subs({R[2, 1]: D(rr, "u"), P[2, 1]: D(pp, "u"), R[1, 2]: D(rr, "v"), P[1, 2]: D(pp, "v")})
    return e


check("A  (r E3)_u + 2 r_v E5 = 0 modulo E1, E2", red(D(R[0, 0] * E3, "u")) + 2 * R[0, 1] * red(E5))

sgn = 1 if MUT == "swap" else -1
sw = lambda X, sg: {(a, b): sg * X[b, a] for (a, b) in X}
F1, F2, F3, F4, F5 = eqs(sw(R, sgn), sw(P, 1), sw(C, 1))
check("B1 E1 -> -E1", F1 + E1)
check("B2 E2 -> E2", F2 - E2)
check("B3 E3 -> -E4", F3 + E4)
check("B4 E4 -> -E3", F4 + E3)
check("B5 E5 -> -E5", F5 + E5)
print("PASS" if not bad else "FAIL: " + ", ".join(bad))
sys.exit(1 if bad else 0)
