"""Momentum-constraint residual of the l-multiplet in form A (solver/matter/dss_ell.py), by sympy (#1127).

Variables of dss_ell.py: n = D - 2, L = l (l + n - 1), x = r/(-t), tau = -ln(-t), fields p, m, a, c, q = psi.
  RH   = (1/2) [p^2 + m^2 + 2 L a^2 q^2 + (n-1)(1 - a^2)]            (Hamiltonian: x a_x / a = RH)
  flux = c (p^2 - m^2) / (2x)                                          (momentum:  (a_tau + x a_x)/a = flux)
  K    = q_tau + (p + m)/2 - c (p - m)/(2x)                            (x-independent, zero on solutions)
The momentum constraint is G_tr of struct_common.py, a_t/a = (kappa/n) r T_tr, with the multiplet's T_tr; ell_equations.py
check 1 gives a_t = 2 r alpha Phi Pi, unchanged by l, which in these variables is the flux above (the scalar's).
Form A (dss_ell) integrates a_x = a RH / x and leaves the momentum constraint free. Its residual
  E = (a_tau + x a_x)/a - flux = a_tau/a + RH - flux
obeys  x E_x = (cE) E + (cK) K  along the x-equations of dss_ell.rhs. The checks:
  A: cE = -a^2 [(n-1) - 2 L q^2]   (the scalar's rate -(n-1) a^2 at q = 0; the multiplet's has the q^2 term)
  B: cK = 2 L a^2 q                (E is driven by K, which is zero on solutions)
  R: no other terms (no p_t, m_t left over)
  K: K is x-independent (x K_x = 0 along the x-equations), so the cK K term vanishes on solutions
Mutations (each flips a sign, and the checks must then fail):
  --mutate=psi2   the psi^2 term of a_x (RH) flips sign, c_x and the p, m equations keep theirs
  --mutate=flux   the flux term flips sign
  --mutate=lt     the L c a^2 psi / x term of the p, m equations flips sign
Usage: python3 ell_mc_check.py [--mutate=...]. Exits non-zero if a check fails.
"""
import sys

import sympy as sp

mut = [s.split("=")[1] for s in sys.argv[1:] if s.startswith("--mutate=")]
mut = mut[0] if mut else ""
n, L, x = sp.symbols("n L x", positive=True)
p, m, a, c, q, pt, mt, qt, at, E, Kc = sp.symbols("p m a c q p_t m_t q_t a_t E K")

s2 = -1 if mut == "psi2" else 1
sf = -1 if mut == "flux" else 1
sl = -1 if mut == "lt" else 1

RH = sp.Rational(1, 2) * (p**2 + m**2 + 2 * s2 * L * a**2 * q**2 + (n - 1) * (1 - a**2))
flux = sf * c * (p**2 - m**2) / (2 * x)
cx = c * ((n - 1) * (a**2 - 1) - 2 * L * a**2 * q**2) / x
qx = (p + m) / (2 * x)
pc = n * c * (p + m) / (2 * x)
lt = sl * L * c * a**2 * q / x
px = (-pt + cx * p - c * p / x + pc - lt) / (x - c)
mx = (-mt - cx * m + c * m / x - pc + lt) / (x + c)
ax = a * RH / x


def ddx(expr):
    """Total x-derivative along the x-equations of dss_ell.rhs (p_tau, m_tau, q_tau are free symbols)."""
    return (sp.diff(expr, x) + sp.diff(expr, p) * px + sp.diff(expr, m) * mx + sp.diff(expr, a) * ax
            + sp.diff(expr, c) * cx + sp.diff(expr, q) * qx
            + sp.diff(expr, qt) * (pt + mt) / (2 * x))      # d_x q_tau = d_tau q_x


def ddt(expr):
    """Total tau-derivative; a_tau = at (free)."""
    return (sp.diff(expr, p) * pt + sp.diff(expr, m) * mt + sp.diff(expr, a) * at + sp.diff(expr, q) * qt)


# x E_x = d_tau (x a_x / a) + x d_x (RH - flux), with x d_x (a_tau / a) = d_tau (x a_x / a) = d_tau RH
xEx = ddt(RH) + x * ddx(RH - flux)
xEx = xEx.subs(at, a * (E - RH + flux))                      # a_tau written through E
Ksym = qt + (p + m) / 2 - c * (p - m) / (2 * x)
xEx = xEx.subs(qt, Kc - (p + m) / 2 + c * (p - m) / (2 * x))  # q_tau written through K
xEx = sp.simplify(sp.together(xEx))
cE = sp.factor(sp.diff(xEx, E))
cK = sp.factor(sp.diff(xEx, Kc))
rest = sp.simplify(xEx - cE * E - cK * Kc)                   # must be zero: no p_t, m_t, or leftover terms
# K_x along the x-equations (x K_x = 0 claimed)
xKx = sp.simplify(sp.together(x * ddx(Ksym)))
xKx = sp.simplify(sp.together(xKx.subs(qt, Kc - (p + m) / 2 + c * (p - m) / (2 * x))))

print("x E_x = (%s) E + (%s) K + (%s)" % (cE, cK, rest))
print("x K_x =", xKx)
okA = sp.simplify(cE + a**2 * ((n - 1) - 2 * L * q**2)) == 0
okB = sp.simplify(cK - 2 * L * a**2 * q) == 0
okR = rest == 0
okK = xKx == 0
print("A (cE = -a^2 [(n-1) - 2 L q^2]):", "holds" if okA else "FAILS")
print("B (cK = 2 L a^2 q):", "holds" if okB else "FAILS")
print("R (no other terms):", "holds" if okR else "FAILS")
print("K (x K_x = 0):", "holds" if okK else "FAILS")
sys.exit(0 if (okA and okB and okR and okK) else 1)
