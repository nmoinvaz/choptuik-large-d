#!/usr/bin/env python3
"""Referee's symbolic checks for paper/physics: python3 paper_review_phys_eqs.py [--mutate=sign|slicing]
 1  Eqs. (A1) for p and m from the wave equation d_t(r^n phi_t/c) = d_r(r^n c phi_r) and the mixed derivative, in tau = -ln(-t), x = r/(-t)
 2  the slaved equation B_tau = (n-1+q) B - (n-1) from the momentum constraint with x a_x/a replaced by R
 3  Choptuik's form: a_x from the Hamiltonian constraint, E = (a_tau + x a_x)/a - J, then x E_x = -(n-1) a^2 E
 4  Gundlach's form: a_tau from the slaved equation, H = x a_x/a - R, then H_tau = (n-1) a^2 H
 5  the exponents of (p, m) at the center for a = c = 1: 1 and -(n-1)
Exit 1 if an identity fails. Controls, exit 1: sign (c/x with the other sign in q), slicing (x c_x = (n-1) c (a^2-1) taken with n for n-1)."""
import sys

import sympy as sp

mut = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), ""); bad = 0
x, n, a, c, p, m, pt, mt, E, H, ct = sp.symbols("x n a c p m p_tau m_tau E H c_tau")


def say(name, v):
    global bad
    z = sp.simplify(sp.together(sp.expand(v))); bad += z != 0; print(("ok    " if z == 0 else "FAIL  ") + name + ("" if z == 0 else f": {str(z)[:120]}"))


G = (n - int(mut != "slicing")) * c * (a**2 - 1); cx = G / x
# phi_r = (p + m)/(2r), phi_t = c (p - m)/(2r); (-t) d_t = d_tau + x d_x, (-t) d_r = d_x, r = x (-t)
px, mx = sp.symbols("p_x m_x"); dt = lambda u_t, u_x: u_t + x * u_x
rt, rx = 0, 1 / x                                                                       # (-t) d_t ln r = 0, (-t) d_r ln r = 1/x
wave = (dt(pt, px) - dt(mt, mx)) / 2 * 1 - (n - 1) * rt - (c * (px + mx) + cx * (p + m)) / 2 - (n - 1) * rx * c * (p + m) / 2
mixed = (dt(pt, px) + dt(mt, mx)) / 2 - (c * (px - mx) + cx * (p - m)) / 2 + rx * c * (p - m) / 2
s = sp.solve([wave, mixed], [px, mx], dict=True)[0]
P = (-x * pt + (G - c) * p + n / 2 * c * (p + m)) / (x * (x - c)); Q = (-x * mt - (G - c) * m - n / 2 * c * (p + m)) / (x * (x + c))
say("(A1) for p", s[px] - P); say("(A1) for m", s[mx] - Q)
R = (p**2 + m**2 + (n - 1) * (1 - a**2)) / 2; J = c * (p**2 - m**2) / (2 * x); B = 1 / a**2; sg = -1 if mut == "sign" else 1; q = (1 - sg * c / x) * p**2 + (1 + sg * c / x) * m**2
say("(8) the slaved equation", -2 * (J - R) * B - ((n - 1 + q) * B - (n - 1)))


def along(f, vt, ax, xpart):
    """x d_x f (xpart) or d_tau f, with a_x or a_tau given"""
    return x * (sp.diff(f, x) + sp.diff(f, a) * ax + sp.diff(f, c) * cx + sp.diff(f, p) * P + sp.diff(f, m) * Q) if xpart else sp.diff(f, a) * vt + sp.diff(f, c) * ct + sp.diff(f, p) * pt + sp.diff(f, m) * mt


ax = a * R / x; at = a * (E + J - R); say("(7) x E_x = -(n-1) a^2 E", along(R, at, None, False) + along(R, None, ax, True) - along(J, None, ax, True) + (n - 1) * a**2 * E)
ax = a * (H + R) / x; at = a * (J - R); say("(9) H_tau = (n-1) a^2 H", along(J, None, ax, True) - along(R, None, ax, True) - along(R, at, None, False) - (n - 1) * a**2 * H)
ev = sp.Matrix([[1 - n / 2, -n / 2], [-n / 2, 1 - n / 2]]).eigenvals(); say("exponents 1 and -(n-1) at the center", 0 if {sp.simplify(k) for k in ev} == {sp.Integer(1), 1 - n} else 1)
print(f"{bad} failures"); sys.exit(int(bad > 0))
