"""Form S of the l-multiplet in dss_ell variables, by sympy (#1127).

Variables as in ell_mc_check.py: n = D - 2, L = l (l + n - 1), x = r/(-t), tau = -ln(-t), fields p, m, a, c, q = psi.
Form S (Gundlach 1995, 1997) slaves a at each x by the momentum constraint with a_x replaced by the Hamiltonian
right-hand side RH, and does not integrate a_x:
  a_tau/a = flux - RH,   flux = c (p^2 - m^2)/(2x),   RH = (1/2) [p^2 + m^2 + 2 L a^2 q^2 + (n-1)(1 - a^2)],
  H = x a_x/a - RH   (Hamiltonian residual of the slaved a; a_x = a (RH + H)/x).
Checks:
  S1: with B = 1/a^2, the slaving a_tau/a = flux - RH is the linear equation
        B_tau - (n-1)(B - 1) - Q B = 2 L q^2,   Q = ((x - c) p^2 + (x + c) m^2)/x,
      i.e. (d_tau - (n-1) - Q) b = Q + 2 L q^2 for b = B - 1. (scalar: L = 0.)
  S2: with that slaving and a_x = a (RH + H)/x, along the x-equations of dss_ell.rhs for p, m, c, q (the scalar note's
      mc_check.py check S at L = 0; its H_tau = (n-1) a^2 H)
        H_tau = cH H + cK K + (rest),   K = q_tau + (p + m)/2 - c (p - m)/(2x),
      with rest = 0 and cH = [(n-1) - 2 L q^2] a^2: at each x, H grows in tau, so a tau-periodic H is zero (K = 0 on
      solutions).
  S3: x K_x = 0 as in ell_mc_check.py (the same x-equations).
Mutations, each of which must make a check fail: --mutate=psi2 | flux | lt (as ell_mc_check.py), --mutate=q (drops the
2 L q^2 source of S1).
Usage: python3 ell_formS_check.py [--mutate=...]. Exits non-zero if a check fails.
"""
import sys

import sympy as sp

mut = [s.split("=")[1] for s in sys.argv[1:] if s.startswith("--mutate=")]
mut = mut[0] if mut else ""
n, L, x = sp.symbols("n L x", positive=True)
p, m, a, c, q, pt, mt, qt, Hs, Kc, B = sp.symbols("p m a c q p_t m_t q_t H K B")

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
ax = a * (RH + Hs) / x                                       # a_x with the Hamiltonian residual H
at = a * (flux - RH)                                         # the slaving: a_tau = a (flux - RH)

# ---- S1: the periodic linear equation for B = 1/a^2 (H = 0)
Q = ((x - c) * p**2 + (x + c) * m**2) / x
Bt_from_M = -2 * B * (flux - RH.subs(a, B**sp.Rational(-1, 2)))          # B_tau = -2 B a_tau / a
Qs = (Q if mut != "flux" else ((x + c) * p**2 + (x - c) * m**2) / x)
src = 2 * L * q**2 if mut != "q" else 0
lin = (n - 1) * (B - 1) + Qs * B + src                                    # claimed B_tau
S1 = sp.simplify(sp.expand(Bt_from_M - lin))
okS1 = S1 == 0

# ---- S2, S3
def ddx(expr):
    return (sp.diff(expr, x) + sp.diff(expr, p) * px + sp.diff(expr, m) * mx + sp.diff(expr, a) * ax
            + sp.diff(expr, c) * cx + sp.diff(expr, q) * qx + sp.diff(expr, qt) * (pt + mt) / (2 * x))


def ddt(expr):
    return (sp.diff(expr, p) * pt + sp.diff(expr, m) * mt + sp.diff(expr, a) * at + sp.diff(expr, q) * qt)


# H_tau = d_tau (x a_x / a) - d_tau RH = x d_x (a_tau / a) - d_tau RH = x d_x (flux - RH) - d_tau RH
T = x * ddx(flux - RH) - ddt(RH)
T = T.subs(qt, Kc - (p + m) / 2 + c * (p - m) / (2 * x))
T = sp.simplify(sp.together(T))
cH = sp.factor(sp.diff(T, Hs))
cK = sp.factor(sp.diff(T, Kc))
rest = sp.simplify(T - cH * Hs - cK * Kc)
Ksym = qt + (p + m) / 2 - c * (p - m) / (2 * x)
xKx = sp.simplify(sp.together(sp.simplify(x * ddx(Ksym)).subs(qt, Kc - (p + m) / 2 + c * (p - m) / (2 * x))))

print("S1: B_tau(M = 0) - [(n-1)(B-1) + Q B + 2 L q^2] =", S1)
print("S2: H_tau = (%s) H + (%s) K + (%s)" % (cH, cK, rest))
print("S3: x K_x =", xKx)
okS2 = rest == 0 and sp.simplify(cH - a**2 * ((n - 1) - 2 * L * q**2)) == 0
okS3 = xKx == 0
print("S1 (periodic linear equation for B):", "holds" if okS1 else "FAILS")
print("S2 (H_tau = a^2 [(n-1) - 2 L q^2] H + cK K, no other terms):", "holds" if okS2 else "FAILS")
print("S3 (x K_x = 0):", "holds" if okS3 else "FAILS")
sys.exit(0 if (okS1 and okS2 and okS3) else 1)
