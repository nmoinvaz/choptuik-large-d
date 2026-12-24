"""Symbolic check of the finite-n inner equations against the repository's field equations (dss.py, hp/src/model.rs).

Field equations (x = r/(-t), tau-derivative = omega d/dtheta, n = D - 2, e = 1/n, e1 = e/(1-e) = 1/(n-1)):

  M1: x c_x = (n-1) c (a^2 - 1)
  M2: 2 x a_x = a [ p^2 + m^2 + (n-1)(1 - a^2) ]
  M3: omega p_th + (x - c) p_x = c_x p - c p/x + n c (p + m)/(2x)
  M4: omega m_th + (x + c) m_x = -c_x m + c m/x - n c (p + m)/(2x)

Substitution (u = x^2/n = xi^2, T = u d/du, so x d/dx = 2T):

  p - m = xi Y,   p + m = xi^2 Z / sqrt(n),   a^2 = 1 + e1 u E,   c = c(u, theta).

The claims, each checked as an identity with Y, Z, E, c arbitrary functions of (u, theta):

  M1                  = T4                         (T4: 2T c - u E c)
  a * M2 (in a^2)     = u * T3                     (T3: (1 + e1 (2T+2)) E - P - e1 u E (P - E), P = (Y^2 + e u Z^2)/2)
  M3 - M4             = xi * T1                    (T1: (2T + 1 + omega d_th) Y - (1 + e (2T+1)) (c Z))
  M3 + M4             = sqrt(e) * T2               (T2: u (2T + 2 + omega d_th) Z - 2T (c Y))

so the four task equations are the field equations, with c normalised to c(0, theta) = 1 (the time coordinate of the
centre's proper time: the same solution in another time coordinate, same omega).

  python3 nk_finite_second_eqs.py            exit 0 when all four identities hold
  python3 nk_finite_second_eqs.py --mutate=e1  replaces e1 by e in a^2 only: must exit 1
  python3 nk_finite_second_eqs.py --mutate=c   the coupling term n c (p+m)/(2x) doubled: must exit 1
"""
import sys
import sympy as sp

mut = ""
for a_ in sys.argv[1:]:
    if a_.startswith("--mutate="):
        mut = a_.split("=", 1)[1]

x, th, om = sp.symbols("x theta omega", positive=True)
n = sp.Symbol("n", positive=True)
e = 1 / n
e1 = 1 / (n - 1)
u = x**2 / n
xi = x / sp.sqrt(n)

Yf, Zf, Ef, Cf = [sp.Function(s) for s in ("Y", "Z", "E", "C")]
Y, Z, E, C = [f(u, th) for f in (Yf, Zf, Ef, Cf)]


def T(f):
    return x * sp.diff(f, x) / 2


e1a = e if mut == "e1" else e1
y = xi * Y
s = xi**2 * Z / sp.sqrt(n)
p = (y + s) / 2
m = (s - y) / 2
a2 = 1 + e1a * u * E
c = C
cx = sp.diff(c, x)

M1 = x * cx - (n - 1) * c * (a2 - 1)
P = (Y**2 + e * u * Z**2) / 2
a = sp.sqrt(a2)
M2 = 2 * x * sp.diff(a, x) - a * (p**2 + m**2 + (n - 1) * (1 - a2))
M3 = om * sp.diff(p, th) + (x - c) * sp.diff(p, x) - cx * p + c * p / x - n * c * (p + m) / (2 * x)
M4 = om * sp.diff(m, th) + (x + c) * sp.diff(m, x) + cx * m - c * m / x + n * c * (p + m) / (2 * x)

T4 = 2 * T(c) - u * E * c
T3 = E + e1 * 2 * (T(E) + E) - P - e1 * u * E * (P - E)
T1 = (2 * T(Y) + Y + om * sp.diff(Y, th)) - (c * Z + e * (2 * T(c * Z) + c * Z))
T2 = u * (2 * T(Z) + 2 * Z + om * sp.diff(Z, th)) - 2 * T(c * Y)
if mut == "c":  # the coupling n c (p+m)/(2x) doubled in M3 and M4
    M3 = om * sp.diff(p, th) + (x - c) * sp.diff(p, x) - cx * p + c * p / x - n * 2 * c * (p + m) / (2 * x)
    M4 = om * sp.diff(m, th) + (x + c) * sp.diff(m, x) + cx * m - c * m / x + n * 2 * c * (p + m) / (2 * x)

checks = {
    "M1 - T4": M1 - T4,
    "a*M2 - u*T3": a * M2 - u * T3,
    "M3 - M4 - xi*T1": (M3 - M4) - xi * T1,
    "M3 + M4 - sqrt(e)*T2": (M3 + M4) - sp.sqrt(e) * T2,
}
ok = True
for name, expr in checks.items():
    # a*M2 contains sqrt(a2): its square-free form is rational after multiplication by a, which sympy handles
    r = sp.simplify(sp.expand(expr))
    print(f"{name:26s} -> {r}")
    ok = ok and (r == 0)
print("ALL IDENTITIES HOLD" if ok else "MISMATCH")
sys.exit(0 if ok else 1)
