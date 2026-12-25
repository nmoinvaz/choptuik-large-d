#!/usr/bin/env python3
"""Where the factor 1 - k^2/2 in the next term of the rule comes from (paper/echofree, Section 4, "It is not derived").

With y = 1 + w = nu^(-1/4) s, chi = 1 - psi = nu^(1/4) u, nu = n/k^2 and e = nu^(-1/2) = k/sqrt n, equation (2.3) is
  u' = F (1 + e (2 s/u + (1/kappa)/u^2) + second order),   F = (s u - 1)/u^2,   1/kappa = (1 - k^2)/k^2.
So theta = e (A + B/kappa) to first order, with two numbers A and B.  At 1/kappa = -1/2 the first order is a change of variables
u -> u + e T, s -> s + e xi with real polynomials T and xi in s, u, 1/u, and shifts no angle.  So B = 2A, and
  theta = 2A (1 - k^2/2)/(k sqrt n) to first order.
Part 1 checks both statements by computer algebra; part 2 computes A and B from the tip in double precision.

  python3 solver/newmath/paper_review_factor.py              exit 0 when all hold
  python3 solver/newmath/paper_review_factor.py --mutate     takes 1/kappa = -1/3: must exit 1
"""
import cmath
import math
import sys

import sympy as sp
from scipy.integrate import solve_ivp

MUT = "--mutate" in sys.argv
bad = 0


def say(ok, t):
    global bad
    bad += not ok
    print(("ok    " if ok else "FAIL  ") + t, flush=True)


s, u, e, N, ka, rho, d = sp.symbols("s u e N kappa rho d", positive=True)
y, chi = sp.sqrt(e) * s, u / sp.sqrt(e)                       # e = nu^(-1/2), nu = 2N/kappa = n/k^2
rhs = 2 * N * (y * chi - 1) / (y**2 - 1 + ka * (y - chi) ** 2)
us = sp.simplify((rhs * e).subs(N, ka / (2 * e**2)))          # du/ds = e dchi/dy
F = (s * u - 1) / u**2
first = sp.simplify(sp.diff(us, e).subs(e, 0) - F * (2 * s / u + 1 / (ka * u**2)))
say(sp.simplify(us.subs(e, 0) - F) == 0 and first == 0, "u' = F (1 + e (2s/u + 1/(kappa u^2)) + ...)")

q = sp.Rational(-1, 3) if MUT else sp.Rational(-1, 2)
T = -1 / (2 * u) + (sp.Rational(5, 4) - rho) * s + (rho - sp.Rational(1, 2)) * s**2 * u + u**3 / 4
xi = -s**3 / 4 + rho * s * u**2
lin = sp.diff(T, s) + F * sp.diff(T, u) - F * (sp.diff(xi, s) + F * sp.diff(xi, u)) - xi * sp.diff(F, s) - T * sp.diff(F, u)
say(sp.simplify(lin - F * (2 * s / u + q / u**2)) == 0, f"at 1/kappa = {q} the first order is the change of variables T, xi, for every rho")
say(sp.simplify((T + xi / s**2).subs(u, 1 / s) - (rho + sp.Rational(1, 4)) / s**3) == 0, "it keeps the slow curve s u = 1 far from the tip")
ii = sp.I
say(sp.simplify(T.subs({s: ii * s, u: -ii * u}, simultaneous=True) - ii * T) == 0 and
    sp.simplify(xi.subs({s: ii * s, u: -ii * u}, simultaneous=True) + ii * xi) == 0,
    "under s -> i s, u -> -i u both change with one more sign than u and s, so only powers s^2 mod 4 enter ln(difference), and no constant")


# ------------------------------------------------------------------ part 2
# First order in e: u = u0 + e u1 for both solutions, D = d/de ln(u_c - u_1) at e = 0.  Far out the rate of D has a formal series
# s^5 (r_0 + r_1 t + ...), t = s^-4, whose integral has no constant.  So D minus that integral tends to a constant, -i pi A or -i pi B.
def tail(c1, c2, J=14):
    """r_0 .. r_(J-1)"""
    t = sp.symbols("t")
    cut = lambda x: sp.series(sp.expand(x), t, 0, J).removeO()
    pw = lambda U, k: cut(sp.series(U ** (-k), t, 0, J).removeO())
    U = sp.Integer(1)
    for _ in range(J):                                         # (U - 1)/U^2 = -t (U + 4 t U')
        U = 1 + cut(-t * U**2 * (U + 4 * t * sp.diff(U, t)))
    p3, p2 = pw(U, 3), pw(U, 2)
    p4, p5 = cut(p2 * p2), cut(p2 * p3)
    G, src = cut(-p2 + 2 * p3), cut((U - 1) * (2 * c1 * p3 + c2 * p4))
    iG, V = pw(G, 1), sp.Integer(0)
    for _ in range(J):                                         # t (V - 4 t V') + 0 = G V + src, from u1 = s V
        V = cut(iG * cut(t * (V - 4 * t * sp.diff(V, t)) - src))
    r = cut((2 * p3 - 6 * p4) * V - 4 * c1 * p3 - 3 * (c2 - 2 * c1) * p4 + 4 * c2 * p5)
    return [float(r.coeff(t, j)) for j in range(J)]


def constant(c1, c2):
    F0 = lambda t, v: t / v - 1 / v**2
    Fu = lambda t, v: -t / v**2 + 2 / v**3
    P = lambda t, v: 2 * c1 * t * t / v**2 + (c2 - 2 * c1) * t / v**3 - c2 / v**4
    S0 = 5.0
    z = solve_ivp(lambda t, v: [F0(t, v[0]), Fu(t, v[0]) * v[1] + P(t, v[0])], (S0, 0), [0.2 * (1 - 1 / S0**4), 0.0], method="DOP853",
                  rtol=3e-14, atol=1e-16).y[:, -1]
    ray = cmath.exp(0.25j * math.pi)

    def quot(a, b, m):                                         # (a^-m - b^-m)/(a - b), and its derivatives by a and b
        x, y = 1 / a, 1 / b
        q = -sum(x**i * y ** (m + 1 - i) for i in range(1, m + 1))
        qa = sum(i * x ** (i + 1) * y ** (m + 1 - i) for i in range(1, m + 1))
        qb = sum((m + 1 - i) * x**i * y ** (m + 2 - i) for i in range(1, m + 1))
        return q, qa, qb

    def g(r, v):
        t = r * ray
        a, b, a1, b1, _ = v
        q = {m: quot(a, b, m) for m in (1, 2, 3, 4)}
        k = (t * q[1][1] - q[2][1]) * a1 + (t * q[1][2] - q[2][2]) * b1
        k += 2 * c1 * t * t * q[2][0] + (c2 - 2 * c1) * t * q[3][0] - c2 * q[4][0]
        return [ray * F0(t, a), ray * F0(t, b), ray * (Fu(t, a) * a1 + P(t, a)), ray * (Fu(t, b) * b1 + P(t, b)), ray * k]
    u, u1 = z
    # the mirrored solution has e -> -e: u_c(0) = -i (u - e u1)
    v0 = [-1j * u, complex(u), 1j * u1, complex(u1), (1j * u1 - u1) / (-1j * u - u)]
    rs = [3.0, 3.5, 4.0, 4.5]
    D = solve_ivp(g, (0, rs[-1]), v0, method="DOP853", rtol=3e-14, atol=1e-16, t_eval=rs).y[4]
    co = tail(c1, c2)
    out = []
    for r, d1 in zip(rs, D):
        t = r * ray
        tm = [c * t ** (6 - 4 * j) / (6 - 4 * j) for j, c in enumerate(co)]
        k = min(range(3, len(tm)), key=lambda i: abs(tm[i]))
        out.append((d1 - sum(tm[:k])).imag)
    return out


cA, cB = constant(1, 0), constant(0, 1)
A, B = -cA[-1] / math.pi, -cB[-1] / math.pi
print("      A at |s| = 3, 3.5, 4, 4.5:", [f"{-x / math.pi:.8f}" for x in cA])
print("      B at |s| = 3, 3.5, 4, 4.5:", [f"{-x / math.pi:.8f}" for x in cB])
say(abs(B / A - 2) < 1e-5, f"B/A = {B / A:.7f}, by the identity 2")
say(abs(2 * A - 0.910272) < 2e-6, f"b = 2A = {2 * A:.7f}; from the phase at k = 1: 0.910272")
print(f"\n{bad} failures")
sys.exit(1 if bad else 0)
