"""Closed forms of the 1/d coefficients of the l = 0 wave-map eigenvalues (sympy, exact).

Branch lam0 = 1 (gauge): h = 1/(1+y) (delta-form) is an exact eigenfunction for every delta, so lam_k = 0 for all k >= 1 (wavemap_symbolic.py S3c).
Branch lam0 = -5: the order-0 operator has the polynomial solution h_0 = (1+y)^2 (a terminating series; the weight function of the Hankel solvability
functional becomes a finite sum). Then, in the delta-form (L_1 h = 4 y h'' + 8 h' + 8 h/(1+y)^2), R_1 = L_1 h_0 + lam_1 rho is a polynomial and
  J[q] = sum_m q_m 2^-m / Gamma(m + lam0 + 5/2)   (finite for a polynomial q)
gives lam_1 = -J[h_0 L_1 h_0] / J[h_0 rho] exactly. The same sum is checked against the numerical hierarchy (--check FILE, 100 digits).
Also: h_0 solves L_0 h = 0 at lam0 = -5 (residual 0), and h_1 is not a polynomial (the y^4 term of (1+y)^2 R_1 cannot be matched by a polynomial of degree <= 2
because the leading coefficient of (1+y)^2 L_0 y^n, -2 (2n-3)(n-2), vanishes at n = 2).
  --mutate=weight  uses Gamma(m + lam0 + 7/2) in J (must change lam_1, exit 1)
  --mutate=coef    uses 4 y h'' + 4 h' (b1 = 4, the eps-form) in the delta-form (must change lam_1)
"""
import sys, json
import sympy as sp

MUT = ''
CHECK = ''
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        MUT = a.split('=', 1)[1]
    if a.startswith('--check='):
        CHECK = a.split('=', 1)[1]

y = sp.symbols('y')
lam0 = sp.Integer(-5)
h0 = (1 + y)**2
V0 = 8 / (1 + y)**2
L0 = lambda h: -4 * y**2 * sp.diff(h, y, 2) + (2 - (4 * lam0 + 10) * y) * sp.diff(h, y) - ((lam0 + 1) * (lam0 + 2) - V0) * h
res = sp.simplify(L0(h0))
ok = (res == 0)
print('L_0 (1+y)^2 at lam0 = -5: residual', res, 'ok' if ok else 'FAILED')

b1 = 4 if MUT == 'coef' else 8
L1h0 = 4 * y * sp.diff(h0, y, 2) + b1 * sp.diff(h0, y) + 8 * h0 / (1 + y)**2
rho = -4 * y * sp.diff(h0, y) - (2 * lam0 + 3) * h0
sh = 1 if MUT == 'weight' else 0


def J(q):
    q = sp.Poly(sp.expand(sp.simplify(q)), y)
    return sum(c * sp.Rational(1, 2)**m[0] / sp.gamma(m[0] + lam0 + sp.Rational(5, 2) + sh) for m, c in q.terms())


lam1 = sp.nsimplify(sp.simplify(-J(h0 * L1h0) / J(h0 * rho)))
print('J[h0 L1 h0] =', sp.simplify(J(h0 * L1h0)), ', J[h0 rho] =', sp.simplify(J(h0 * rho)))
print('lam_1 =', lam1)
ok &= (lam1 == sp.Rational(-16, 5))
print('lam_1 == -16/5:', lam1 == sp.Rational(-16, 5))
R1 = sp.factor(sp.expand(L1h0 + lam1 * rho))
print('R_1 = L_1 h_0 + lam_1 rho =', R1)
if CHECK:
    import mpmath as mp
    mp.mp.dps = 120
    rec = json.load(open(CHECK))
    x = mp.mpf(rec['lam'][1])
    d = abs(x - mp.mpf(-16) / 5)
    print('numerical hierarchy lam_1 (%s, branch %s) - (-16/5) = %s' % (rec['form'], rec['branch'], mp.nstr(d, 5)))
    ok &= d < mp.mpf(10)**(-100)
print('CLOSED FORM', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
