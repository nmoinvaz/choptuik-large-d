"""Symbolic checks (sympy) of the d -> infinity statements used with nlw_largeD.py. Exit code 0 only if all hold.
With y = r^2/d the radial Laplacian of a function g(y) is 2 g' + (4 y/d) g'', so at d = infinity the equation
u_tt - Lap u = u^3 becomes u_tt - 2 u_y = u^3. Checks:
 1. Lap g(r^2/d) = 2 g' + (4y/d) g'' for every d (the limit is read off the 1/d term).
 2. U(rho) with rho^2 = d eta tends to Utilde(eta) = 2 sqrt(2) / (1 + 3 eta) as d -> infinity.
 3. u = Utilde(y/s^2)/s, s = T - t, solves u_ss - 2 u_y = u^3.
 4. d_y u* = s^-3 Utilde'(eta): relative to u* = s^-1 Utilde it carries s^-2 = e^(2 tau), i.e. weight 2.
--mutate=weight replaces eta = y/s^2 by y/s^3 (a wrong scaling), which must fail checks 3 and 4.
"""
import sys
import sympy as sp

mut = '--mutate=weight' in sys.argv
s, y, d, eta, r = sp.symbols('s y d eta r', positive=True)
ok = True

# 1: checked on a test function with the y-dependence of a generic g
test = sp.exp(-3 * y) + y**2
lap = sp.diff(test.subs(y, r**2 / d), r, 2) + (d - 1) / r * sp.diff(test.subs(y, r**2 / d), r)
c1 = sp.simplify(lap.subs(r, sp.sqrt(d * y)) - (2 * sp.diff(test, y) + 4 * y / d * sp.diff(test, y, 2)))
print('check 1 (Laplacian in y = r^2/d):', c1 == 0); ok &= (c1 == 0)

# 2
rho = sp.sqrt(d * eta)
U = 2 * sp.sqrt(2 * (d - 1) * (d - 4)) / (d - 4 + 3 * rho**2)
lim = sp.limit(U, d, sp.oo)
c2 = sp.simplify(lim - 2 * sp.sqrt(2) / (1 + 3 * eta)) == 0
print('check 2 (U -> 2 sqrt2/(1+3 eta)):', c2, lim); ok &= bool(c2)

# 3, 4
p = 3 if mut else 2
etav = y / s**p
Ut = 2 * sp.sqrt(2) / (1 + 3 * etav)
u = Ut / s
res = sp.simplify(sp.diff(u, s, 2) - 2 * sp.diff(u, y) - u**3)
c3 = (res == 0)
print('check 3 (u_ss - 2 u_y = u^3):', c3); ok &= bool(c3)
# s^2 * (s * u_y) must depend on eta only: its s-derivative at fixed eta vanishes
w = sp.simplify((s**2 * s * sp.diff(u, y)).subs(y, eta * s**p))
c4 = sp.simplify(sp.diff(w, s)) == 0
print('check 4 (weight of y-translation is 2: s^2 * psi_y depends on eta only):', c4); ok &= bool(c4)
print('ALL D=INFINITY CHECKS PASS' if ok else 'D=INFINITY CHECK FAILED')
sys.exit(0 if ok else 1)
