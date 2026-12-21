#!/usr/bin/env python3
"""#1321 (proof/FORMAL.md row 26(a)): the paper's E1-E4 in (x, tau) are the z-equations of expand.py, checked by sympy.

Shares with expand.py and with the Lean files only the text of paper/math/main.tex eq:E12-eq:E4 (and expand.py's four
equations as printed in its docstring). Every derivative here is sympy's own `diff` of explicit field expressions.

    python3 review/sympy_1321.py part1     # sum and difference form (DSS/ZEqSumDiff.lean)
    python3 review/sympy_1321.py part2     # the change of variables (DSS/ZEqChange.lean)
    python3 review/sympy_1321.py part1 --mutate=NAME     # exit 1 for each NAME below

part1 mutations: sign_G, swap_AB, no_half, no_n1, wrong_P, dropped_c.
part2 mutations: x_not_2, no_beta_t, w_for_z, no_q1, sigma_x, no_eps, e2_eps, c_sq.
part2 prints one line per identity: sympy differentiates the composite fields by its own chain rule (Subs objects are
turned into the symbols F, F_z, F_D), so nothing of the Lean derivative lemmas or of expand.py's operators is shared.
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
    sqrt2 = sp.sqrt(2)
    beta = sp.Function("beta")(tau)
    bp = sp.diff(beta, tau)
    zz = beta ** 2 * x ** 2 - 1
    w = sp.sqrt(zz)
    Fn = {nm: sp.Function(nm) for nm in ("Yh", "Ch", "Uh", "Sh")}

    def symbolize(e):
        """sympy's chain-rule output -> symbols F, F_z (d/dz), F_D (d/dtau at fixed z) for each hat field"""
        def sub_to_sym(sb):
            d = sb.expr
            f = d.expr if isinstance(d, sp.Derivative) else d
            var = d.variables[0]
            pos = 0 if var == f.args[0] else 1
            return sp.Symbol(f.func.__name__ + ("_z" if pos == 0 else "_D"))
        e = e.replace(lambda a: isinstance(a, sp.Subs), sub_to_sym)
        for nm, F in Fn.items():
            e = e.subs(F(zz, tau), sp.Symbol(nm))
        return e

    Y, C, U, S = (sp.Symbol(nm) for nm in ("Yh", "Ch", "Uh", "Sh"))
    Yz, Cz, Uz, Sz = (sp.Symbol(nm + "_z") for nm in ("Yh", "Ch", "Uh", "Sh"))
    YD, SD = sp.Symbol("Yh_D"), sp.Symbol("Sh_D")

    # the two derivative rules, by sympy's own chain rule
    F = sp.Function("F")
    Fzs, FDs = sp.Symbol("F_z"), sp.Symbol("F_D")
    Fn["F"] = F
    dx = symbolize(sp.diff(F(zz, tau), x))
    dt = symbolize(sp.diff(F(zz, tau), tau))
    k = 1 if mut == "x_not_2" else 2
    check("x d/dx F(z(x,tau),tau) = 2 (z+1) F_z", x * dx - k * (zz + 1) * Fzs)
    check("d/dtau|x F = F_D + 2 (beta'/beta)(z+1) F_z",
          dt - (FDs + (0 if mut == "no_beta_t" else 1) * 2 * bp / beta * (zz + 1) * Fzs))

    # the fields, and the paper's four equations on them
    y = sqrt2 * (x / w) * Fn["Yh"](zz, tau)
    c = (w ** 2 if mut == "c_sq" else w) * Fn["Ch"](zz, tau)
    u = Fn["Uh"](zz, tau)
    s = (x if mut == "sigma_x" else x ** 2) * sqrt2 * Fn["Sh"](zz, tau)
    p, m, b = (s + y) / 2, (s - y) / 2, 1 + u / (n - 1)
    r1, r2, r3, r4 = (symbolize(r) for r in paper(p, m, b, c))

    z = zz
    # expand.py's docstring, with beta' = bp
    q1 = bp / beta * (z + 1) / z
    q2 = 2 * bp / beta * (z + 1)
    P = (z + 1) / (beta ** 2 * z) * Y ** 2 + (z + 1) ** 2 / beta ** 4 * S ** 2
    E1d = (z + 1) / z * C + 2 * (z + 1) * Cz - C * U
    E2d = 2 * (z + 1) * Uz - (n - 1 + U) * (P - U)
    Ad = (-Y / z + 2 * (z + 1) * Yz - (0 if mut == "no_q1" else q1 * Y) + YD + q2 * Yz) \
        - (w if mut == "w_for_z" else z) * C * (2 * S + 2 * (z + 1) * Sz) - z * C * (n - 1 + U) * S
    Bd = (z + 1) / beta ** 2 * (2 * S + 2 * (z + 1) * Sz + SD + q2 * Sz) - C * (-Y / z + 2 * (z + 1) * Yz) \
        - C * (U - 1) * Y
    # SuperCrit.lean's residuals at eps = 1/n (generic gA, gB, gE1, gE2 of ZEqChange.lean)
    e = 1 / n
    LAY = -Y / z + 2 * (z + 1) * Yz - q1 * Y + YD + q2 * Yz
    MS = 2 * S + 2 * (z + 1) * Sz
    resA = e * (LAY - z * C * MS) - z * C * ((1 - e + e * U) if mut != "no_eps" else (n - 1 + U)) * S
    resB = (z + 1) / beta ** 2 * (MS + SD + q2 * Sz) - C * (-Y / z + 2 * (z + 1) * Yz) - C * (U - 1) * Y
    resE1 = (z + 1) / z * C + 2 * (z + 1) * Cz - C * U
    resE2 = (e * (2 * (z + 1) * Uz) if mut != "e2_eps" else 2 * (z + 1) * Uz) \
        - (1 - e + e * U) * (P - U)
    check("E1 (paper, physical) = w * E1 (docstring)", r1 - w * E1d)
    check("(n-1) E2b (paper) = E2 (docstring)", (n - 1) * r2 - E2d)
    check("E3 - E4 = sqrt2 x^2/w * (A) (docstring)", (r3 - r4) - sqrt2 * x ** 2 / w * Ad)
    check("E3 + E4 = sqrt2 x * (B) (docstring)", (r3 + r4) - sqrt2 * x * Bd)
    check("E1 (docstring) = resE1 (Lean)", E1d - resE1)
    check("E2 (docstring) = n * resE2 (Lean, eps = 1/n)", E2d - n * resE2)
    check("(A) (docstring) = n * resA (Lean, eps = 1/n)", Ad - n * resA)
    check("(B) (docstring) = resB (Lean)", Bd - resB)

if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ok: " + mode)
