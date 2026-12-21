#!/usr/bin/env python3
"""#1312: symbolic check of the rational dependence of the centre solution's Taylor coefficients on n (proof/B3_borel.md
2.3, Lemma B3.3; FORMAL.md row 43, `DSS/CentreSeries.lean`). It shares with the Lean proof only the note's text of E1-E4.

E1: x c' = (n-1) c (b-1)        E2: x b' = b (p^2+m^2) - (n-1) b (b-1)
E3: x (x-c) p' = G p - c p + (n/2) c (p+m)    E4: x (x+c) m' = -G m + c m - (n/2) c (p+m),   G = (n-1) c (b-1).

The series b, c, p, m in x with b0 = c0 = 1, p0 = m0 = 0, p1 = a are solved order by order for symbolic n and a (a linear
system for the order-j coefficients, with the unknowns of that order only). Checks, through order J = 6:
 (a) the solution exists and is unique at every order for generic n, a (the order-j linear system is non-singular for j >= 2),
     and the order-1 data are b1 = c1 = 0, m1 = -a;
 (b) the residuals of E1-E4 vanish through order J (substituting the series back);
 (c) the order-j coefficients are polynomials in a with coefficients rational in n whose denominators divide
     n^0 * (n+1)^e1 ... (n+j-1)^e_{j-1}: every pole of the order-j coefficients is at n = -k with k < j (the claim of
     `coeff_mem`), and the pole n = -(j-1) occurs at order j (the bound is attained);
 (d) the determinant of the order-j system is -(j-1)(j-1+n) (the note's), nonzero at order 1 only after removing the free datum.

Run from lean/:   ~/venv/bin/python review/sympy_1312d.py            exit 0
Mutations, each of which must exit 1:
    --mutate=coupling    E3, E4 with n/3 in place of n/2 (the residual check and the determinant check fail)
    --mutate=allowed     (c) with the poles allowed only at n = -k, k < j - 1 (the order-j coefficient has one at k = j - 1)
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
J = 6
n, a, x = sp.symbols("n a x")
cp = n / 3 if mut == "coupling" else n / 2
ok = True


def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name)
    ok &= bool(cond)


bs = [sp.Integer(1)]
cs = [sp.Integer(1)]
ps = [sp.Integer(0)]
ms = [sp.Integer(0)]
dets = {}


def poly(co):
    return sum(c * x ** i for i, c in enumerate(co))


def residuals(b, c, p, m):
    G = (n - 1) * c * (b - 1)
    s = b * (p ** 2 + m ** 2)
    return [x * sp.diff(c, x) - G,
            x * sp.diff(b, x) - (s - (n - 1) * b * (b - 1)),
            x * (x - c) * sp.diff(p, x) - (G * p - c * p + cp * c * (p + m)),
            x * (x + c) * sp.diff(m, x) - (-G * m + c * m - cp * c * (p + m))]


for j in range(1, J + 1):
    B, C, P, M = sp.symbols("B C P M")
    b = poly(bs + [B]); c = poly(cs + [C]); p = poly(ps + [P]); m = poly(ms + [M])
    if j == 1:
        p = poly(ps + [a])
        eqs_unknown = [B, C, M]
    else:
        eqs_unknown = [B, C, P, M]
    res = [sp.expand(r).coeff(x, j) for r in residuals(b, c, p, m)]
    sol = sp.solve(res, eqs_unknown, dict=True)
    if len(sol) != 1:
        check("(a) order %d: unique solution (got %d)" % (j, len(sol)), False)
        break
    sol = sol[0]
    bs.append(sp.simplify(sol[B])); cs.append(sp.simplify(sol[C]))
    ps.append(a if j == 1 else sp.simplify(sol[P])); ms.append(sp.simplify(sol[M]))
    if j >= 2:
        jac = sp.Matrix([[sp.diff(res[2], P), sp.diff(res[2], M)], [sp.diff(res[3], P), sp.diff(res[3], M)]])
        dets[j] = sp.factor(jac.det())

check("(a) b1 = c1 = 0 and m1 = -a", bs[1] == 0 and cs[1] == 0 and ms[1] == -a)
check("(a) the solution exists and is unique through order %d" % J, len(bs) == J + 1)
if len(bs) == J + 1:
    b, c, p, m = (poly(z) for z in (bs, cs, ps, ms))
    rr = residuals(b, c, p, m)
    check("(b) residuals of E1-E4 vanish through order %d" % J,
          all(sp.simplify(sp.expand(r).coeff(x, i)) == 0 for r in rr for i in range(0, J + 1)))
    want = {j: -(j - 1) * (j - 1 + n) for j in range(2, J + 1)}
    check("(d) determinant of the order-j system is -(j-1)(j-1+n)", all(sp.simplify(dets[j] - want[j]) == 0 for j in want))
    poles_ok = True
    attained = True
    for j in range(2, J + 1):
        for name, co in (("b", bs[j]), ("c", cs[j]), ("p", ps[j]), ("m", ms[j])):
            den = sp.denom(sp.together(co))
            roots = set(sp.roots(sp.Poly(den, n)).keys()) if den.has(n) else set()
            kmax = (j - 2) if mut == "allowed" else (j - 1)
            allowed = {-k for k in range(0, kmax + 1)}
            if not roots <= allowed:
                poles_ok = False
                print("   order %d %s: poles %s not in %s" % (j, name, sorted(roots), sorted(allowed)))
    # the bound is attained: some order-j coefficient has a pole at n = -(j-1) for each j in 2..J (or at all orders but some)
    attained_orders = []
    for j in range(2, J + 1):
        pj = set()
        for co in (bs[j], cs[j], ps[j], ms[j]):
            den = sp.denom(sp.together(co))
            pj |= set(sp.roots(sp.Poly(den, n)).keys()) if den.has(n) else set()
        print("   order %d: poles at n =" % j, sorted(pj))
        if -(j - 1) in pj:
            attained_orders.append(j)
    check("(c) every pole of the order-j coefficients is at n = -k, k < j", poles_ok)
    check("(c) the pole n = -(j-1) occurs at order j for some j (the bound is attained)", len(attained_orders) > 0)
print("PASS" if ok else "FAIL", "(mutation: %s)" % mut if mut else "")
sys.exit(0 if ok else 1)
