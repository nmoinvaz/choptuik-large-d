#!/usr/bin/env python3
"""The finite-n equations of notes/LARGE_D.md keep their form under every change of the clock (#361, proof/series_second.md 5.1).

    python3 gauge_check.py [--mutate]

A new time T(t) with -T = e^(-tau) g(tau), g periodic, gives tau' = tau - ln g, x' = x/g and c' = c/(g - g_tau); p, m and b do not change. The script puts this into the
four equations with free functions p, m, b, c and g: each old residual is a factor times the new one. With g - g_tau = c(0, tau), that is g(tau) = the integral of
e^(-s) c(0, tau + s) over s > 0, the new c is 1 at the center for all tau. So c(0, tau) = 1 is a gauge at every n, and the period is the same.
--mutate changes the factor of c and must exit 1.
"""
import sys

import sympy as sp

mut = sp.Rational(int("--mutate" in sys.argv))
x, t, n = sp.symbols("x tau n", positive=True); g = sp.Function("g")(t)
# old point (x, tau), new clock: -T = e^(-tau) g(tau), tau1 = tau - ln g, x1 = x/g, c1 = c/(g - g'), p and m unchanged
P, M, C = [sp.Function(k) for k in ("P", "M", "C")]; t1, x1 = t - sp.log(g), x / g; k = g - sp.diff(g, t)
a, b = sp.symbols("a b"); at = lambda e: e.subs({a: x1, b: t1})
p, m, c = at(P(a, b)), at(M(a, b)), at(C(a, b)) * (k + mut * g / 7)          # the old fields from the new ones
B = sp.Function("B"); bb = at(B(a, b))
old = [x * sp.diff(c, x) - (n - 1) * c * (bb - 1), x * sp.diff(bb, x) - bb * (p**2 + m**2) + (n - 1) * bb * (bb - 1),
       x * (x - c) * sp.diff(p, x) + x * sp.diff(p, t) - ((n - 1) * c * (bb - 1) - c) * p - n * c * (p + m) / 2,
       x * (x + c) * sp.diff(m, x) + x * sp.diff(m, t) + ((n - 1) * c * (bb - 1) - c) * m + n * c * (p + m) / 2]
Pa, Ma, Ca, Ba = P(a, b), M(a, b), C(a, b), B(a, b)
new = [a * sp.diff(Ca, a) - (n - 1) * Ca * (Ba - 1), a * sp.diff(Ba, a) - Ba * (Pa**2 + Ma**2) + (n - 1) * Ba * (Ba - 1),
       a * (a - Ca) * sp.diff(Pa, a) + a * sp.diff(Pa, b) - ((n - 1) * Ca * (Ba - 1) - Ca) * Pa - n * Ca * (Pa + Ma) / 2,
       a * (a + Ca) * sp.diff(Ma, a) + a * sp.diff(Ma, b) + ((n - 1) * Ca * (Ba - 1) - Ca) * Ma + n * Ca * (Pa + Ma) / 2]
ok = True
for name, o, w, f in zip(("c", "b", "p", "m"), old, new, (k, 1, k, k)):
    d = sp.simplify((o - f * at(w)).doit()); ok &= d == 0; print(f"R_{name}: old - factor * new = {d if d == 0 else 'NOT 0'}")
raise SystemExit(0 if ok else 1)
