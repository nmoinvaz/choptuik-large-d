#!/usr/bin/env python3
"""#1311: symbolic check of the momentum constraint along E1-E4 (notes/SUPERCRITICAL.md 2.6, brady_map.py checks 2 and
2b; FORMAL.md row 41, `DSS/CssConstraint.lean`). It shares with the Lean proof only the note's text of E1-E4 and M.

E1: x c' = (n-1) c (b-1)        E2: x b' = b (p^2+m^2) - (n-1) b (b-1)
E3: x (x-c) p' = G p - c p + (n/2) c (p+m)    E4: x (x+c) m' = -G m + c m - (n/2) c (p+m),   G = (n-1) c (b-1).
M = (n-1)(b-1) - p^2 - m^2 + (c/x)(p^2 - m^2),  K = c (p-m)/x - (p+m).

Checks (n symbolic):
 (a) x dM/dx + (n-1) b M = 0 along E1-E4;
 (b) dK/dx = 0 along E1-E4 (for every n; the note states n = 2);
 (c) the Lean jet formulas `dMc`, `dKc` equal the chain-rule derivatives of M and K (exact, symbolic);
 (d) at the control point n = 2, x = 1, b = 3, c = 0, p = 1, m = 0 the derivative x dM/dx is -3 and (n-1) b M = 3, so the
     sign-flipped claim is false there (the Lean control).

Run from lean/:   ~/venv/bin/python review/sympy_1311.py            exit 0
Mutations, each of which must exit 1:
    --mutate=sign        (a) with x M' = +(n-1) b M
    --mutate=drop_coupling   E3 and E4 without the (n/2) c (p+m) term
    --mutate=swap_xc     E3 with (x + c) in place of (x - c)
    --mutate=jet_drop    `dMc` without its c/x (2 p p' - 2 m m') term
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
x, n = sp.symbols("x n")
b, c, p, m = sp.symbols("b c p m")
G = (n - 1) * c * (b - 1)
coup = 0 if mut == "drop_coupling" else n / 2 * c * (p + m)
xc = (x + c) if mut == "swap_xc" else (x - c)
der = {c: (n - 1) * c * (b - 1) / x,
       b: (b * (p ** 2 + m ** 2) - (n - 1) * b * (b - 1)) / x,
       p: (G * p - c * p + coup) / (x * xc),
       m: (-G * m + c * m - coup) / (x * (x + c))}


def D(e):
    return sp.diff(e, x) + sum(sp.diff(e, v) * dv for v, dv in der.items())


M = (n - 1) * (b - 1) - p ** 2 - m ** 2 + c / x * (p ** 2 - m ** 2)
K = c * (p - m) / x - (p + m)
ok = True
sg = -1 if mut == "sign" else 1
ra = sp.simplify(x * D(M) - sg * (-(n - 1) * b * M))
rb = sp.simplify(D(K))
print("(a) x M' + (n-1) b M:", ra)
print("(b) K':", rb)
ok &= ra == 0 and rb == 0
b1, c1, p1, m1 = (der[v] for v in (b, c, p, m))
dM = (n - 1) * b1 - 2 * p * p1 - 2 * m * m1 + (c1 * x - c) / x ** 2 * (p ** 2 - m ** 2)
if mut != "jet_drop":
    dM += c / x * (2 * p * p1 - 2 * m * m1)
dK = c1 * (p - m) / x + c * (p1 - m1) / x - c * (p - m) / x ** 2 - (p1 + m1)
rc = [sp.simplify(dM - D(M)), sp.simplify(dK - D(K))]
print("(c) jet formulas minus chain rule:", rc)
ok &= all(e == 0 for e in rc)
pt = {n: 2, x: 1, b: 3, c: 0, p: 1, m: 0}
vals = (sp.simplify((x * D(M)).subs(pt)), sp.simplify(((n - 1) * b * M).subs(pt)))
print("(d) control point: x M' =", vals[0], ", (n-1) b M =", vals[1])
ok &= vals == (-3, 3)
print("PASS" if ok else "FAIL", f"(mutation: {mut})" if mut else "")
sys.exit(0 if ok else 1)
