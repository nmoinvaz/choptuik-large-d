"""#1308: sympy check of the statements of lean/DSS/EEGMap.lean (FORMAL.md row 28).

Not the code of solver/supercrit/eqmap.py: the derivatives of the mapped fields are written by hand in jet variables
(value, x-derivative, tau-derivative of y, sig, u, c at one point), as the Lean file states them, and EEG's equations
(3a)-(3d) of arXiv:2601.14358 (= (S36)-(S39) of arXiv:2611.07007, with 1/x in (3b)) and the repository's E1-E4 are
transcribed from notes/SECOND_ORDER.md and solver/supercrit/eqmap.py's docstring:

  map  Pi = y/(sqrt2 x), Psi = sig/(sqrt2 x^2), Om = u/x^2, f = c, eps_E = 1/(n+1)
  (3a) = E2/x^2,  (3b) = E1/(x^2 c),  (3c) = A/(sqrt2 x^2),  (3d) = B/(sqrt2 x^3)
  A = E3 - E4,  B = E3 + E4 of model.rs under p = (sig + y)/2, m = (sig - y)/2, b = 1 + u/(n - 1);
  (n - 1) times model.rs's b equation = E2.

    python3 sympy_1308b.py                 exit 0 when every check passes
    python3 sympy_1308b.py --mutate=NAME   change one thing on purpose; must exit 1
"""
import sys

import sympy as sp

MUTATIONS = ("eps", "psi", "b3b", "swap", "model_b", "e4sign")
mutate = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        mutate = a.split("=", 1)[1]
        if mutate not in MUTATIONS:
            sys.exit(f"unknown mutation {mutate}; one of {MUTATIONS}")

x, n = sp.symbols("x n", positive=True)
y, yx, yt, sg, sgx, sgt, u, ux, c, cx = sp.symbols("y yx yt sg sgx sgt u ux c cx")
s2 = sp.sqrt(2)
failures = []


def check(name, expr):
    ok = sp.simplify(sp.expand(expr)) == 0
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        failures.append(name)


# the mapped fields and their derivatives, by the quotient rule
Pi, Pix, Pit = y / (s2 * x), (yx * x - y) / (s2 * x ** 2), yt / (s2 * x)
psi_pow = 1 if mutate == "psi" else 2
Psi = sg / (s2 * x ** psi_pow)
Psix = (sgx * x - psi_pow * sg) / (s2 * x ** (psi_pow + 1))
Psit = sgt / (s2 * x ** psi_pow)
Om, Omx = u / x ** 2, (ux * x - 2 * u) / x ** 3
f = c
eps = 1 / n if mutate == "eps" else 1 / (n + 1)

e3a = x * Omx + x ** 2 * Om ** 2 - ((1 / eps) * ((1 - 2 * eps) * Pi ** 2 - Om)
                                    + Om * (Pi ** 2 * x ** 2 + x ** 4 * Psi ** 2) + (1 / eps - 2) * x ** 2 * Psi ** 2)
lnfx = cx / c                                     # d/dx ln f
e3b = (lnfx if mutate == "b3b" else lnfx / x) - Om
e3c = (Pit + x * Pix) - (f * x * Psix + f * (1 / eps + x ** 2 * Om) * Psi - Pi)
e3d = (Psit + x * Psix) - (f * Pix / x + f * Om * Pi - 2 * Psi)

P = (y ** 2 + sg ** 2) / 2
E1 = x * cx - c * u
E2 = x * ux - (n - 1 + u) * (P - u)
A = x ** 2 * yx + x * yt - x * c * sgx - c * (n - 1 + u) * sg
B = x ** 2 * sgx + x * sgt - x * c * yx - c * (u - 1) * y
if mutate == "swap":
    A, B = B, A

check("(3a) = E2 / x^2", e3a - E2 / x ** 2)
check("(3b) = E1 / (x^2 c)", e3b - E1 / (x ** 2 * c))
check("(3c) = A / (sqrt2 x^2)", e3c - A / (s2 * x ** 2))
check("(3d) = B / (sqrt2 x^3)", e3d - B / (s2 * x ** 3))

# model.rs
p, m = (sg + y) / 2, (sg - y) / 2
px, mx = (sgx + yx) / 2, (sgx - yx) / 2
pt, mt = (sgt + yt) / 2, (sgt - yt) / 2
b = 1 + u / (n - 1)
bx = ux / (n - 1)
G = (n - 1) * c * (b - 1)
E3 = x * (x - c) * px + x * pt - (G * p - c * p + n / 2 * c * (p + m))
E4s = -1 if mutate == "e4sign" else 1
E4 = x * (x + c) * mx + x * mt - (-G * m + c * m - n / 2 * c * (p + m))
check("E3 - E4 = A", E3 - E4s * E4 - A)
check("E3 + E4 = B", E3 + E4s * E4 - B)
Eb = x * bx - (b * (p ** 2 + m ** 2) - (n - 1) * b * (b - (2 if mutate == "model_b" else 1)))
check("(n - 1) Eb = E2", (n - 1) * Eb - E2)

if failures:
    print("FAILED:", ", ".join(failures))
    sys.exit(1)
print("all checks pass")
