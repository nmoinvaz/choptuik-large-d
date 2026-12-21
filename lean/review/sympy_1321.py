#!/usr/bin/env python3
"""#1321 (proof/FORMAL.md row 26(a)): the paper's E1-E4 in (x, tau) are the z-equations of expand.py, checked by sympy.

Shares with expand.py and with the Lean files only the text of paper/math/main.tex eq:E12-eq:E4 (and expand.py's four
equations as printed in its docstring). Every derivative here is sympy's own `diff` of explicit field expressions.

    python3 review/sympy_1321.py part1     # sum and difference form (DSS/ZEqSumDiff.lean)
    python3 review/sympy_1321.py part1 --mutate=NAME     # exit 1 for each NAME below

part1 mutations: sign_G, swap_AB, no_half, no_n1, wrong_P, dropped_c.
"""
import sys
import sympy as sp

args = [a for a in sys.argv[1:] if not a.startswith("--")]
mode = args[0] if args else "part1"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
fails = []


def check(name, expr):
    ok = sp.simplify(expr) == 0
    if not ok:
        fails.append(name)
    print(("ok   " if ok else "FAIL ") + name)


x, tau = sp.symbols("x tau", positive=True)
n = sp.Symbol("n")


def paper(p, m, b, c):
    """eq:E12-eq:E4 as residuals (left minus right), with omega d/dtheta replaced by d/dtau"""
    G = (n - 1) * c * (b - 1)
    if mut == "sign_G":
        G = -G
    r1 = x * sp.diff(c, x) - (n - 1) * c * (b - 1)
    r2 = x * sp.diff(b, x) - (b * (p ** 2 + m ** 2) - (n - 1) * b * (b - 1))
    r3 = x * (x - c) * sp.diff(p, x) - (-x * sp.diff(p, tau) + G * p - c * p + n / 2 * c * (p + m))
    r4 = x * (x + c) * sp.diff(m, x) - (-x * sp.diff(m, tau) - G * m + c * m - n / 2 * c * (p + m))
    return r1, r2, r3, r4


def expand_forms(y, s, u, c):
    """E1, E2, (A), (B) of expand.py's docstring, left minus right"""
    P = (y ** 2 + s ** 2) / 2
    if mut == "wrong_P":
        P = (y ** 2 + s ** 2)
    e1 = x * sp.diff(c, x) - c * u
    e2 = x * sp.diff(u, x) - (n - 1 + u) * (P - u)
    A = x ** 2 * sp.diff(y, x) + x * sp.diff(y, tau) - x * c * sp.diff(s, x) - c * (n - 1 + u) * s
    B = x ** 2 * sp.diff(s, x) + x * sp.diff(s, tau) - x * c * sp.diff(y, x) - c * (u - 1) * y
    if mut == "dropped_c":
        B = x ** 2 * sp.diff(s, x) + x * sp.diff(s, tau) - x * sp.diff(y, x) - c * (u - 1) * y
    return e1, e2, A, B


if mode == "part1":
    p, m, b, c = (sp.Function(nm)(x, tau) for nm in "pmbc")
    r1, r2, r3, r4 = paper(p, m, b, c)
    y, s, u = p - m, p + m, (n - 1) * (b - 1)
    e1, e2, A, B = expand_forms(y, s, u, c)
    if mut == "swap_AB":
        A, B = B, A
    h = sp.Rational(1, 2) if mut != "no_half" else 1
    check("E1 = paper E12a", e1 - r1)
    check("E2 = (n-1) * paper E12b", e2 - (n - 1) * r2 if mut != "no_n1" else e2 - r2)
    check("(A) = E3 - E4", A - (r3 - r4))
    check("(B) = E3 + E4", B - (r3 + r4))
    check("E3 = ((A) + (B))/2", r3 - h * (A + B))
    check("E4 = ((B) - (A))/2", r4 - h * (B - A))
else:
    raise SystemExit("part2 is added with DSS/ZEqChange.lean")

if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ok: " + mode)
