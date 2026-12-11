"""Symbolic checks (sympy) of the scaled l = 0 mode equations of the explicit wave map f0 = 2 arctan(r/sqrt(d-2)) used by
wavemap_hierarchy.py and wavemap_spectrum.py. Equation as in wavemap_ss.py (corotational maps R^(d+1) -> S^d):
  profile  (1-r^2) f'' + ((d-1)/r - 2r) f' - (d-1) sin(2f)/(2r^2) = 0
  mode     (1-r^2) v'' + ((d-1)/r - 2(lam+1) r) v' - [(d-1) cos(2 f0)/r^2 + lam(lam+1)] v = 0.
Scalings, v = sqrt(y) h(y):
  delta-form  r^2 = (d-2) y, delta = 1/(d-2):  E h = 4y(delta-y)h'' + (2+8 delta-(4lam+10)y)h' - [(lam+1)(lam+2) - 8(1+delta)/(1+y)^2]h
  eps-form    r^2 = d y, eps = 1/d:             E h = 4y(eps-y)h'' + (2+4 eps-(4lam+10)y)h' - [(lam+1)(lam+2) - 8(1-eps)(1-2eps)/(1-2eps+y)^2]h
  z-form      v = r H(z), z = r^2:              4z(1-z)H'' + (2d+4-(4lam+10)z)H' - [(lam+1)(lam+2) - 8(d-1)(d-2)/(d-2+z)^2]H
Checks: S1a f0 solves the profile; S1b the three forms equal the mode equation; S2 order 0 (delta = 0) and its gauge solution 1/(1+y);
S3 the gauge mode v = r f0' at lam = 1 (all d, both forms); S4 the delta-form is exactly L0 + delta L1.
  --mutate=eqn|lam|src|lin makes the named check fail (exit 1).
"""
import sys
import sympy as sp

MUT = ''
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        MUT = a.split('=', 1)[1]

r, y, z, d, lam, de, ep = sp.symbols('r y z d lam delta eps', positive=True)
H = sp.Function('H')
ok = True


def report(name, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('%-4s %-70s %s' % (name, extra, 'ok' if cond else 'FAILED'), flush=True)


# ---- S1a: f0 solves the profile ----
f0 = 2 * sp.atan(r / sp.sqrt(d - 2))
cfac = sp.Rational(101, 100) if MUT == 'eqn' else 1
prof = (1 - r**2) * sp.diff(f0, r, 2) + ((d - 1) / r - 2 * r) * sp.diff(f0, r) - cfac * (d - 1) * sp.sin(2 * f0) / (2 * r**2)
prof = sp.simplify(sp.expand_trig(prof))
report('S1a', prof == 0, 'profile residual of f0 = 2 atan(r/sqrt(d-2)): %s' % prof)

# cos(2 f0), sin(2 f0) as rational functions of X = r^2/(d-2)
X = sp.symbols('X', positive=True)
c2 = sp.simplify(sp.expand_trig(sp.cos(4 * sp.atan(sp.sqrt(X)))) - (1 - 6 * X + X**2) / (1 + X)**2)
report('S1c', c2 == 0, 'cos(4 atan sqrt X) = (1-6X+X^2)/(1+X)^2')
cosf = (1 - 6 * X + X**2) / (1 + X)**2
mpot = sp.Rational(101, 100) if MUT == 'eqn' else 1


def M(v, rr, xx):
    """mode operator applied to the expression v(rr); xx = r^2/(d-2) in the potential."""
    return ((1 - rr**2) * sp.diff(v, rr, 2) + ((d - 1) / rr - 2 * (lam + 1) * rr) * sp.diff(v, rr)
            - (mpot * (d - 1) * cosf.subs(X, xx) / rr**2 + lam * (lam + 1)) * v)


def Mchain(v_of_y, rofy, xx):
    """M on v(y(r)) via the chain rule d/dr = (dy/dr) d/dy, with r = rofy(y), as an expression in y and the function symbols."""
    drdy = sp.diff(rofy, y)
    D = lambda F: sp.diff(F, y) / drdy
    return ((1 - rofy**2) * D(D(v_of_y)) + ((d - 1) / rofy - 2 * (lam + 1) * rofy) * D(v_of_y)
            - (mpot * (d - 1) * cosf.subs(X, xx) / rofy**2 + lam * (lam + 1)) * v_of_y)


# ---- S1b: the three forms ----
# delta-form: r^2 = (d-2) y
rr_d = sp.sqrt((d - 2) * y)
Hy = H(y)
lhs = Mchain(sp.sqrt(y) * Hy, rr_d, y) / sp.sqrt(y)
Eh_delta = (4 * y * (de - y) * sp.diff(Hy, y, 2) + (2 + 8 * de - (4 * lam + 10) * y) * sp.diff(Hy, y)
            - ((lam + 1) * (lam + 2) - 8 * (1 + de) / (1 + y)**2) * Hy)
res = sp.simplify((lhs - Eh_delta.subs(de, 1 / (d - 2))))
report('S1b1', res == 0, 'delta-form (r^2 = (d-2) y), generic H(y): residual %s' % res)

# eps-form: r^2 = d y, X = y/(1-2 eps)
rr_e = sp.sqrt(d * y)
lhs = Mchain(sp.sqrt(y) * Hy, rr_e, d * y / (d - 2)) / sp.sqrt(y)
Eh_eps = (4 * y * (ep - y) * sp.diff(Hy, y, 2) + (2 + 4 * ep - (4 * lam + 10) * y) * sp.diff(Hy, y)
          - ((lam + 1) * (lam + 2) - 8 * (1 - ep) * (1 - 2 * ep) / (1 - 2 * ep + y)**2) * Hy)
res = sp.simplify(lhs - Eh_eps.subs(ep, 1 / d))
report('S1b2', res == 0, 'eps-form (r^2 = d y), generic H(y): residual %s' % res)

# z-form: v = r H(z)
vz = sp.sqrt(y) * H(y)          # v = r H(z) with z = r^2 = y renamed
lhs = Mchain(vz, sp.sqrt(y), y / (d - 2)) / sp.sqrt(y)
Ez = (4 * y * (1 - y) * sp.diff(Hy, y, 2) + (2 * d + 4 - (4 * lam + 10) * y) * sp.diff(Hy, y)
      - ((lam + 1) * (lam + 2) - 8 * (d - 1) * (d - 2) / (d - 2 + y)**2) * Hy)
res = sp.simplify(lhs - Ez)
report('S1b3', res == 0, 'z-form (v = r H(r^2)), generic H: residual %s' % res)

# ---- S2: order 0 and its gauge solution ----
h0 = 1 / (1 + y)
L0 = lambda h, l: -4 * y**2 * sp.diff(h, y, 2) + (2 - (4 * l + 10) * y) * sp.diff(h, y) - ((l + 1) * (l + 2) - 8 / (1 + y)**2) * h
poly = sp.expand(sp.simplify(L0(h0, lam) * (1 + y)**3))
fac = sp.factor(poly)
print('S2   L0[1/(1+y)] x (1+y)^3 =', fac)
pc = sp.Poly(poly, y).all_coeffs()
test = sp.Rational(101, 100) if MUT == 'lam' else 1
vanish = all(sp.simplify(c.subs(lam, test)) == 0 for c in pc)
report('S2a', vanish, 'every y-coefficient of the residual vanishes at lam = %s' % test)
roots = set()
for c in pc:
    if c != 0:
        roots |= set(sp.solve(c, lam))
report('S2b', roots == {1}, 'common zeros in lam of the coefficients: %s' % sorted(roots, key=str))

# ---- S3: gauge mode v = r f0'(r) ----
vg = r * sp.diff(f0, r)
gres = sp.simplify(M(vg, r, r**2 / (d - 2)).subs(lam, 1))
report('S3a', gres == 0, 'v = r f0\' solves the mode equation at lam = 1 (symbolic d): residual %s' % gres)
shift = (1 - ep) if MUT == 'src' else (1 - 2 * ep)
hg_eps = 1 / (1 + y / shift)
res = sp.simplify(Eh_eps.subs(lam, 1).subs(Hy, hg_eps).doit())
report('S3b', res == 0, 'eps-form gauge h = 1/(1+y/(1-2 eps)) at lam = 1: residual %s' % res)
res = sp.simplify(Eh_delta.subs(lam, 1).subs(Hy, 1 / (1 + y)).doit())
report('S3c', res == 0, 'delta-form gauge h = 1/(1+y) at lam = 1, all delta: residual %s' % res)

# ---- S4: delta-form = L0 + delta L1 ----
b = 4 if MUT == 'lin' else 8
L1 = 4 * y * sp.diff(Hy, y, 2) + b * sp.diff(Hy, y) + 8 * Hy / (1 + y)**2
res = sp.simplify(sp.expand(Eh_delta - (L0(Hy, lam) + de * L1)))
report('S4', res == 0, 'E_delta = L0 + delta L1, L1 h = 4 y h\'\' + 8 h\' + 8 h/(1+y)^2: residual %s' % res)

print('SYMBOLIC CHECKS', 'PASS' if ok else 'FAIL')
sys.exit(0 if ok else 1)
