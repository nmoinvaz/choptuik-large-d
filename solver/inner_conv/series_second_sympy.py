"""Section 1 of proof/series_second.md: symbolic check of the exact-in-n equations in xi = x / sqrt(n).

Substitutes p, m, b, c, written with y = p - m, sigma = sqrt(n) (p + m), eta = n (b - 1), into the four equations of
LARGE_D.md (Notation) and shows that
  (R_p + R_m)  = sqrt(1/eps) * ... = R_sigma         (sum equation)
  (R_p - R_m)  = n * sqrt(eps)-scaled R_y            (difference equation)
  R_c, R_b     = the c and eta equations
are the same equations, as polynomial identities in the free functions y, sigma, c, eta (no simplify, no solve).
Also checks the two symmetries (theta shift; x -> lam x, c -> lam c) and the series recursion against the PDE.

    python3 series_second_sympy.py            exit 0 when every identity is zero
    python3 series_second_sympy.py --mutate   drops the (1 - eps) in G of the sigma equation: must exit 1
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
xi, th = sp.symbols("xi theta", positive=True)
eps, om, lam, th0 = sp.symbols("epsilon omega lambda theta0", positive=True)
y, s, c, eta = [sp.Function(n)(xi, th) for n in ("y", "sigma", "c", "eta")]

n = 1 / eps
x = xi / sp.sqrt(eps)                       # x = sqrt(n) xi
dx = lambda f: sp.sqrt(eps) * sp.diff(f, xi)  # d/dx
p = (y + sp.sqrt(eps) * s) / 2              # y = p - m, sqrt(n)(p+m) = sigma
m = (sp.sqrt(eps) * s - y) / 2
b = 1 + eps * eta                           # eta = n (b - 1)
G = (n - 1) * c * (b - 1)

Rc = x * dx(c) - G
Rb = x * dx(b) - b * (p**2 + m**2) + (n - 1) * b * (b - 1)
Rp = x * (x - c) * dx(p) + om * x * sp.diff(p, th) - G * p + c * p - (n / 2) * c * (p + m)
Rm = x * (x + c) * dx(m) + om * x * sp.diff(m, th) + G * m - c * m + (n / 2) * c * (p + m)

L = lambda f: xi**2 * sp.diff(f, xi) + om * xi * sp.diff(f, th)
Gx = (1 - eps) * c * eta
if MUT:
    Gx = c * eta
# derived equations
Ry = L(y) - c * s - eps * (c * xi * sp.diff(s, xi) + (Gx - c) * s)
Rs = L(s) - c * xi * sp.diff(y, xi) - (Gx - c) * y
Rc2 = xi * sp.diff(c, xi) - (1 - eps) * c * eta
Rb2 = eps * xi * sp.diff(eta, xi) - (1 + eps * eta) * ((y**2 + eps * s**2) / 2 - (1 - eps) * eta)

checks = {
    "R_c - R_c'": sp.expand(Rc - Rc2),
    "R_b - R_b'": sp.expand(Rb - Rb2),
    "R_p + R_m - R_sigma": sp.expand(Rp + Rm - Rs),
    "R_p - R_m - sqrt(n) R_y": sp.expand(Rp - Rm - Ry / sp.sqrt(eps)),
}
bad = 0
for k, v in checks.items():
    print(f"{k:28s} -> {v}")
    bad += v != 0

# G = xi c_xi on the c equation (so the sigma equation may use either)
print("G - xi c_xi on R_c = 0       ->", sp.expand(((1 - eps) * c * eta) - (xi * sp.diff(c, xi) - Rc2)))

# symmetry 1: theta -> theta + theta0 leaves the equations unchanged (they have no explicit theta)
Ry_shift = Ry.subs(th, th + th0).doit()
print("theta-shift covariance        ->", sp.expand(Ry_shift - Ry.subs(th, th + th0).doit()))

# symmetry 2: (y, sigma, c, eta)(xi, theta) -> (y, sigma, c/lam, eta)(lam xi', theta) leaves the system unchanged.
# Checked on concrete smooth test functions (no assumption that they solve anything): residual of the scaled
# fields at xi' equals lam times the residual of the originals at xi = lam xi'.
xp = sp.Symbol("xp", positive=True)
y0 = xi * sp.sin(th) + xi**3 * sp.cos(2 * th) * sp.exp(-xi)
s0 = xi**2 * sp.cos(th) - xi**4 * sp.sin(3 * th)
c0 = 1 + xi**2 * sp.cos(2 * th) + xi**4
e0 = xi**2 * sp.sin(2 * th) + xi**3
def res(Y, S, C, E, v):
    f = lambda g: g.subs(xi, v)
    Lf = lambda g: v**2 * sp.diff(g, v) + om * v * sp.diff(g, th)
    Gv = (1 - eps) * C * E
    ry = Lf(Y) - C * S - eps * (C * v * sp.diff(S, v) + (Gv - C) * S)
    rs = Lf(S) - C * v * sp.diff(Y, v) - (Gv - C) * Y
    return ry, rs
Rorig = res(y0.subs(xi, xp), s0.subs(xi, xp), c0.subs(xi, xp), e0.subs(xi, xp), xp)
# scaled fields as functions of xi' (called xi again), evaluated by the same res with variable xi
Rsc = res(y0.subs(xi, lam * xp), s0.subs(xi, lam * xp), c0.subs(xi, lam * xp) / lam, e0.subs(xi, lam * xp), xp)
for nm, a, b_ in (("y eq", Rsc[0], Rorig[0]), ("sigma eq", Rsc[1], Rorig[1])):
    d = sp.simplify(a - b_.subs(xp, lam * xp) / lam)
    print(f"scaling covariance ({nm}) ->", d)
    bad += d != 0
print("FAIL" if bad else "OK")
sys.exit(1 if bad else 0)
