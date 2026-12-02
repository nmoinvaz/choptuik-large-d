#!/usr/bin/env python3
"""The layer of nearly static fronts (#359, item 2): kappa_tilde = k sqrt(n), u = (n-1)(b-1) of order n.

The first layer (layer.py, notes/SUPERCRITICAL.md 3.3) has width 1/(kt sqrt n) in l = ln(beta x) and
u -> 1.627 kt sqrt(n) behind the front, with kt = f beta^2/(beta + beta') = f beta/g, g = 1 + beta'/beta. It assumes
u << n, i.e. kt << sqrt(n). For kt = k sqrt(n), k = O(1) (a front nearly at rest, beta + beta' = O(n^{-1/2}), or a CSS
member with f beta = k sqrt n), set
    l = xi/n,  y = sqrt(n) Y,  s = p + m = sqrt(n) S,  X = c/x = n^{-1/2} Xh,  g = n^{-1/2} gh,  b = 1 + d,
with d = O(1). Part 1 substitutes these into the exact equations (comoving form of layer_tau.py, with the
tau-derivatives and the momentum constraint g (ln b)_l + (ln b)_tau = X y s) and checks that the leading order is
    gh Y' - Xh S' = Xh (1 + d) S,   gh S' - Xh Y' = Xh d Y,   (ln Xh)' = d,   d' = (1 + d)(P - d),
    momentum constraint:  d = P - chi Y S,     P = (Y^2 + S^2)/2,  chi = Xh/gh,
with every tau-derivative a factor n^{-1/2} smaller (quasi-static). Part 2 checks the consequences:
    S - chi Y = const = -sqrt2 k (the first integral; the constant from the outer region, kt = f beta/g),
    so d = k^2 + Y^2 (1 - chi^2)/2 and the system is the autonomous pair
    chi' = chi d,   (1 - chi^2) Y' = chi [S (1 + d) + chi d Y],
and the Hamiltonian equation d' = (1 + d)(P - d) holds along it identically (the momentum constraint is
propagated). Part 3: with Y = sqrt(k) Y1, chi = sqrt(k) C1, xi = theta/k the leading order as k -> 0 is layer.py's
system Y1' = C1 (C1 Y1 - sqrt2), C1' = C1 Y1^2/2. Exit 1 if any check fails.

    python3 static_layer.py
    python3 static_layer.py --mutate=sign     # momentum constraint with + chi Y S: must FAIL
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def check(name, expr):
    global ok
    e = sp.simplify(expr)
    good = e == 0
    ok &= good
    print(f"   {name}: {'0' if good else e}")


nu = sp.Symbol("nu", positive=True)                  # n = 1/nu^2
xi, tau, k = sp.symbols("xi tau k", positive=True)
Yf, Sf, Xf, df = (sp.Function(nm)(xi, tau) for nm in ("Y", "S", "X", "d"))
gh = sp.Function("gh")(tau)
n = 1 / nu ** 2
D = lambda e: n * sp.diff(e, xi)                     # d/dl at fixed tau, l = xi/n
Dt = lambda e: sp.diff(e, tau)                       # tau-derivative at fixed l (comoving)
y, s, X, g = Yf / nu, Sf / nu, nu * Xf, nu * gh
b = 1 + df
u = (n - 1) * (b - 1)
P = (y ** 2 + s ** 2) / 2
# exact equations (layer_tau.py's comoving form; h = 1/b, (ln c)_l = u, and X = c beta e^{-l})
EA = g * D(y) - X * D(s) + Dt(y) - X * (n - 1) * b * s
EB = g * D(s) - X * D(y) + Dt(s) - X * (u - 1) * y
EH = D(1 / b) - ((n - 1) * (1 - 1 / b) - P / b)
EC = D(sp.log(X)) - (u - 1)                          # (ln X)_l = (ln c)_l - (ln x)_l, (ln x)_l = 1 at fixed tau
EM = g * D(sp.log(b)) + Dt(sp.log(b)) - (-1 if mut == "sign" else 1) * X * y * s
Yp, Sp, Xp, dp = (sp.diff(F, xi) for F in (Yf, Sf, Xf, df))
Ph = (Yf ** 2 + Sf ** 2) / 2
lead = {
    "A": (EA, -2, gh * Yp - Xf * Sp - Xf * (1 + df) * Sf),
    "B": (EB, -2, gh * Sp - Xf * Yp - Xf * df * Yf),
    "H": (EH, -2, -dp / (1 + df) ** 2 - (df - Ph) / (1 + df)),
    "C": (EC, -2, Xp / Xf - df),
    "M": (EM, -1, gh * (dp / (1 + df)) - Xf * Yf * Sf),
}
print("Part 1: leading order in nu = n^{-1/2}, and the order at which tau-derivatives enter")
for nm, (E, p0, want) in lead.items():
    ser = sp.expand(sp.simplify(E * nu ** (-p0)))
    c0 = ser.subs(nu, 0)
    check(f"{nm}: leading coefficient (nu^{p0}) minus the reduced equation", c0 - want)
    has_tau = any(isinstance(a, sp.Derivative) and tau in a.variables for a in sp.preorder_traversal(c0))
    ok &= not has_tau
    print(f"      tau-derivatives at leading order: {'YES' if has_tau else 'none'}")
# the Hamiltonian and the momentum constraint combined: d = P - chi Y S at leading order
print("   so the momentum constraint and the Hamiltonian give d = P - chi Y S (chi = Xh/gh)")

print("Part 2: the first integral, the closed system and the propagation of the constraint")
Y, chi = sp.symbols("Y chi")
S = chi * Y - sp.sqrt(2) * k
dd = (Y ** 2 + S ** 2) / 2 - (-1 if mut == "sign" else 1) * chi * Y * S
check("d - [k^2 + Y^2 (1 - chi^2)/2]", dd - (k ** 2 + Y ** 2 * (1 - chi ** 2) / 2))
chip = chi * dd
Ypr = chi * (S * (1 + dd) + chi * dd * Y) / (1 - chi ** 2)
# B: S' - chi Y' = chi d Y with S' = chi' Y + chi Y'
check("B with S = chi Y - sqrt2 k", (chip * Y + chi * Ypr) - chi * Ypr - chi * dd * Y)
# A: Y' - chi S' = chi (1 + d) S
check("A", Ypr - chi * (chip * Y + chi * Ypr) - chi * (1 + dd) * S)
# Hamiltonian along the flow
dprime = sp.diff(dd, Y) * Ypr + sp.diff(dd, chi) * chip
check("Hamiltonian d' - (1 + d)(P - d) along the flow", dprime - (1 + dd) * ((Y ** 2 + S ** 2) / 2 - dd))

print("Part 3: the limit k -> 0 is layer.py's system")
Y1, C1 = sp.symbols("Y1 C1", positive=True)
sub = {Y: sp.sqrt(k) * Y1, chi: sp.sqrt(k) * C1}
Y1p = sp.series(sp.simplify(Ypr.subs(sub) / (sp.sqrt(k) * k)), k, 0, 1).removeO()    # dY/dxi = k^{3/2} Y1'
C1p = sp.series(sp.simplify(chip.subs(sub) / (sp.sqrt(k) * k)), k, 0, 1).removeO()
check("Y1' - C1 (C1 Y1 - sqrt2)", Y1p - C1 * (C1 * Y1 - sp.sqrt(2)))
check("C1' - C1 Y1^2/2", C1p - C1 * Y1 ** 2 / 2)
print("PASS" if ok else "FAIL", f"(mutation: {mut})" if mut else "")
sys.exit(0 if ok else 1)
