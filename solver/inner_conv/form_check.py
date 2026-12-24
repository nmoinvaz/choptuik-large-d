#!/usr/bin/env python3
"""form_check.py: sympy check, for every n, that the equations of conv.py are the divergence form that nk_cert.py solves (#361).

With y = xi Y, sigma = u Z, eta = u E, T = u d/du, e = 1/n, e1 = e/(1 - e) and 2 T c = c u E:
    (2T + 1 + w d_theta) Y = (1 + e (2T + 1)) (c Z),   u (2T + 2 + w d_theta) Z = 2T (c Y),   (1 + e1 (2T + 2)) E = P + e1 u E (P - E),   P = (Y^2 + e u Z^2)/2

    form_check.py [--mutate=weight|metric|slope]     exit 1 when an identity fails"""
import sys

import sympy as sp

mutate = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
assert mutate in (None, "weight", "metric", "slope")
x, th, w, e = sp.symbols("xi theta omega e", positive=True)
e1, u = e / (1 - e), x ** 2
Y, Z, E, c = (sp.Function(f)(x, th) for f in "YZEc")
y, sg, eta = x * Y, u * Z, u * E * (2 if mutate == "metric" else 1)
dx = lambda f: x * sp.diff(f, x)                # xi d/dxi = 2 T
L = lambda f: dx(f) + w * sp.diff(f, th)
gauge = lambda f: sp.expand(f).subs(sp.Derivative(c, x), c * u * E / x)
P = (y ** 2 + e * sg ** 2) / 2
old = [x * L(y) - c * sg - e * c * (dx(sg) + (eta - 1) * sg), x * L(sg) - c * dx(y) - c * (eta - 1) * y, eta + e1 * dx(eta) - P - e1 * eta * (P - eta)]
k = 2 if mutate == "weight" else 1
S = c * Z; Q = (Y ** 2 + e * u * Z ** 2) / 2
new = [u * (dx(Y) + Y + w * sp.diff(Y, th) - S - e * (dx(S) + k * S)), x * (u * (dx(Z) + 2 * Z + w * sp.diff(Z, th)) - dx(c * Y)),
       u * (E + e1 * (dx(E) + (3 if mutate == "slope" else 2) * E) - Q - e1 * u * E * (Q - E))]
bad = 0
for name, a, b in zip(("Y", "Z", "E"), old, new):
    d = sp.simplify(gauge(a - b)); bad += d != 0; print(f"{name}: old - new = {d}   {'ok' if d == 0 else 'FAIL'}")
sys.exit(1 if bad else 0)
