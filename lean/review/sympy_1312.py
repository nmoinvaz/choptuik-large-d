#!/usr/bin/env python3
"""#1312: symbolic check of the scaling symmetry and the centre's 2 x 2 determinant (proof/B3_borel.md 2.2-2.3,
FORMAL.md row 43, `DSS/CentreGauge.lean`). It shares with the Lean proof only the note's text of E1-E4.

E1: x c' = (n-1) c (b-1)        E2: x b' = b (p^2+m^2) - (n-1) b (b-1)
E3: x (x-c) p' = G p - c p + (n/2) c (p+m)    E4: x (x+c) m' = -G m + c m - (n/2) c (p+m),   G = (n-1) c (b-1).

Checks (n, lambda symbolic):
 (a) jets: the residuals of E1-E4 at (lam X, b, lam c, p, m, b'/lam, c', p'/lam, m'/lam) are lam, 1, lam, lam times the
     residuals at (X, b, c, p, m, b', c', p', m');
 (b) an exact solution (p = m = 0): b = 1/(1 + K x^(1-n)), c = C (1 + K x^(1-n)) solves E1, E2, and so does
     (b(x/lam), lam c(x/lam));
 (c) at the centre (c = 1, b = 1, p = alpha x^j, m = beta x^j) the lowest power of x in E3, E4 is x^j with the matrix
     [[1-j-n/2, -n/2], [n/2, j-1+n/2]], whose determinant is -(j-1)(j-1+n);
 (d) the operators with their lower-order signs flipped (-x p_x - p + (n/2)(p+m), x m_x + m - (n/2)(p+m)) give
     -(j+1)(j+1-n) instead, which differs from (c), so the determinant fixes the signs printed in B3.3's proof;
 (e) at j = 1 the matrix has the kernel alpha = -beta.

Run from lean/:   ~/venv/bin/python review/sympy_1312.py            exit 0
Mutations, each of which must exit 1:
    --mutate=scale_c    (a), (b) with c unscaled
    --mutate=det_sign   (c) against -(j-1)(j+1+n)
    --mutate=swap_coupling   E3's coupling term (n/2) c (p+m) with the opposite sign
    --mutate=printed    (c) against the flipped operators of (d)
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name)
    ok &= bool(cond)


n, lam, X = sp.symbols("n lam X", positive=True)
b, c, p, m, db, dc, dp, dm = sp.symbols("b c p m db dc dp dm")
sgn = -1 if mut == "swap_coupling" else 1


def resid(x, b, c, p, m, db, dc, dp, dm):
    G = (n - 1) * c * (b - 1)
    return [x * dc - (n - 1) * c * (b - 1),
            x * db - (b * (p ** 2 + m ** 2) - (n - 1) * b * (b - 1)),
            x * (x - c) * dp - (G * p - c * p + sgn * n / 2 * c * (p + m)),
            x * (x + c) * dm - (-G * m + c * m - n / 2 * c * (p + m))]


r0 = resid(X, b, c, p, m, db, dc, dp, dm)
cs = c if mut == "scale_c" else lam * c
r1 = resid(lam * X, b, cs, p, m, db / lam, dc, dp / lam, dm / lam)
fac = [lam, 1, lam, lam]
check("(a) scaled residuals are lam, 1, lam, lam times the originals",
      all(sp.simplify(r1[i] - fac[i] * r0[i]) == 0 for i in range(4)))

x, K, C = sp.symbols("x K C", positive=True)
bs = lambda y: 1 / (1 + K * y ** (1 - n))
cf = lambda y: C * (1 + K * y ** (1 - n))
cl = (lambda y: C * (1 + K * y ** (1 - n))) if mut == "scale_c" else (lambda y: lam * C * (1 + K * (y) ** (1 - n)))
def ode_ok(bf, cff):
    e1 = x * sp.diff(cff, x) - (n - 1) * cff * (bf - 1)
    e2 = x * sp.diff(bf, x) - (0 - (n - 1) * bf * (bf - 1))
    return sp.simplify(e1) == 0 and sp.simplify(e2) == 0
check("(b) the exact solution solves E1, E2 (p = m = 0)", ode_ok(bs(x), cf(x)))
bl = bs(x / lam)
cll = cl(x / lam) if mut != "scale_c" else cf(x / lam)
check("(b) (b(x/lam), lam c(x/lam)) solves E1, E2", ode_ok(bl, cll))

# (c) centre
j, al, be = sp.symbols("j alpha beta", positive=True)
pp, mm = al * x ** j, be * x ** j
E3 = x * (x - 1) * sp.diff(pp, x) - (0 - pp + sgn * n / 2 * (pp + mm))
E4 = x * (x + 1) * sp.diff(mm, x) - (0 + mm - n / 2 * (pp + mm))
lo3 = sp.simplify(sp.expand(E3 / x ** j).subs(x, 0))   # lowest power: x**j; the rest carries x
lo4 = sp.simplify(sp.expand(E4 / x ** j).subs(x, 0))
A = sp.Matrix([[lo3.coeff(al), lo3.coeff(be)], [lo4.coeff(al), lo4.coeff(be)]])
target = {None: -(j - 1) * (j - 1 + n), "det_sign": -(j - 1) * (j + 1 + n),
          "printed": -(j + 1) * (j + 1 - n)}.get(mut, -(j - 1) * (j - 1 + n))
print("   matrix:", A.tolist(), " det:", sp.factor(A.det()))
check("(c) det of the indicial matrix of E3, E4 is -(j-1)(j-1+n)", sp.simplify(A.det() - target) == 0)
B = sp.Matrix([[-j - 1 + n / 2, n / 2], [-n / 2, j + 1 - n / 2]])
check("(d) the flipped operators give -(j+1)(j+1-n), not the same", sp.simplify(B.det() + (j + 1) * (j + 1 - n)) == 0
      and sp.simplify(B.det() - A.det()) != 0)
A1 = A.subs(j, 1)
check("(e) at j = 1 the kernel is alpha = -beta", sp.simplify(A1 * sp.Matrix([al, -al])) == sp.zeros(2, 1)
      and sp.simplify(A1.det()) == 0)
print("PASS" if ok else "FAIL", "(mutation: %s)" % mut if mut else "")
sys.exit(0 if ok else 1)
