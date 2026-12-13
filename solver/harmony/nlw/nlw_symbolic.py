"""Symbolic checks (sympy) for the 1/d hierarchy of nlw_hierarchy.py. Exit code 0 only if all hold.
 S1  the radial equation of nlw_ss.py (l = 0), rewritten with f(rho) = g(y), y = rho^2/d, eps = 1/d, equals
       4 y (eps - y) g'' + (2 - (4 lam + 10) y) g' - [(lam+1)(lam+2) - V] g,   V = 24 (1-eps)(1-4 eps)/(1+3y-4 eps)^2,
     residual exactly 0, by the chain rule on symbols and by three test functions differentiated in rho directly.
 S2  order 0: g = (1+3y)^-2 solves -4y^2 g'' + (2 - (4 lam + 10) y) g' - [(lam+1)(lam+2) - 24/(1+3y)^2] g = 0 only at
     lam = 2 (the residual times (1+3y)^4 factors as -(lam-2) (1+3y) [(lam+5) + 3 (lam-3) y]; the bracket's two
     coefficients vanish together at no lam); lam = 1 is the other order-0 eigenvalue, g = (1-3y)/(1+3y)^2
     (the time translation (rho U)').
 S3  the order-k operator used by the numerical hierarchy: expanding E(g, lam) in eps to order 3 with generic g_j(y),
     lam_j gives L_0 g_k + R_k exactly as in nlw_hierarchy.py (4 y g_{k-1}'' - 4y sum lam_i g'_{k-i}
     - (2 lam_0 + 3) sum lam_i g_{k-i} - sum_{s>=2} q_s g_{k-s} + sum V_i g_{k-i}); V_k = 24 sum_j (j+1) 4^j p_{k-j} (1+3y)^(-2-j).
 S4  closed form of lam_1 from the solvability condition J[g_0 R_1] = 0: with Phi_p = 1F1(p; 9/2; -3/2),
     lam_1 = -(72 Phi_5 - 192 Phi_6 + 192 Phi_7)/(Phi_4 - 8 Phi_5) = 11 - 3 sqrt(6) e^(3/2) / (sqrt(pi) erfi(sqrt(3/2))).
 --mutate=lam   uses lam = 2.01 in S2 (must fail);  --mutate=eqn  flips the sign of the eps term of the scaled equation
 in S1 (must fail);  --mutate=src  drops a term of R_2 in S3 (must fail);  --mutate=lam1  changes lam_1's closed form by 1% (S4 fails).
"""
import sys
import sympy as sp

mut = ''
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        mut = a.split('=', 1)[1]
ok = True


def report(name, cond):
    global ok
    print('%-62s %s' % (name, 'ok' if cond else 'FAILED'))
    ok &= bool(cond)


# ---- S1 ----
rho, d, lam, y, eps = sp.symbols('rho d lambda y epsilon', positive=True)
U = 2 * sp.sqrt(2 * (d - 1) * (d - 4)) / (d - 4 + 3 * rho**2)


def radial(f):
    return (1 - rho**2) * sp.diff(f, rho, 2) + ((d - 1) / rho - 2 * (lam + 2) * rho) * sp.diff(f, rho) \
        - ((lam + 1) * (lam + 2) - 3 * U**2) * f


V = 24 * (1 - eps) * (1 - 4 * eps) / (1 + 3 * y - 4 * eps)**2


def scaled(G0, G1, G2, sgn=1):
    return 4 * y * (sgn * eps - y) * G2 + (2 - (4 * lam + 10) * y) * G1 - ((lam + 1) * (lam + 2) - V) * G0


# chain rule on symbols: f = g(y), y = rho^2/d, f' = g' 2 rho/d, f'' = g'' 4 rho^2/d^2 + g' 2/d
g0, g1, g2 = sp.symbols('g0 g1 g2')
f0 = g0; f1 = g1 * 2 * rho / d; f2 = g2 * 4 * rho**2 / d**2 + g1 * 2 / d
orig = (1 - rho**2) * f2 + ((d - 1) / rho - 2 * (lam + 2) * rho) * f1 - ((lam + 1) * (lam + 2) - 3 * U**2) * f0
sgn = -1 if mut == 'eqn' else 1
diff1 = sp.simplify((orig - scaled(g0, g1, g2, sgn).subs({y: rho**2 / d, eps: 1 / d})))
report('S1a chain rule: original - scaled (generic g, g\', g\'\')', diff1 == 0)
# test functions differentiated in rho directly
for name, G in (('exp(-3 y)', sp.exp(-3 * y)), ('y^3 + 2y', y**3 + 2 * y), ('1/(1+5y)', 1 / (1 + 5 * y))):
    f = G.subs(y, rho**2 / d)
    lhs = radial(f)
    rhs = scaled(G, sp.diff(G, y), sp.diff(G, y, 2), sgn).subs({y: rho**2 / d, eps: 1 / d})
    r = sp.simplify(lhs - rhs)
    report('S1b test function g = %s: residual' % name, r == 0)

# ---- S2 ----
w = 1 + 3 * y
lam_s = sp.Rational(201, 100) if mut == 'lam' else 2
G = w**-2
E0 = lambda G, l: -4 * y**2 * sp.diff(G, y, 2) + (2 - (4 * l + 10) * y) * sp.diff(G, y) - ((l + 1) * (l + 2) - 24 / w**2) * G
res_l = sp.factor(sp.simplify(E0(G, lam) * w**4))
print('   order-0 residual of (1+3y)^-2, times (1+3y)^4, factored:', res_l)
report('S2a g_0 = (1+3y)^-2 solves the order-0 equation at lam = %s' % lam_s, sp.simplify(E0(G, lam_s)) == 0)
coeffs = sp.Poly(sp.expand(res_l), y).all_coeffs()
sol = sp.solve(coeffs, lam, dict=True)
report('S2b all y-coefficients vanish only at lam = 2 (solve: %s)' % sol, sol == [{lam: 2}])
Gt = (1 - 3 * y) / w**2
report('S2c lam = 1: g = (1-3y)/(1+3y)^2 = ((rho U)\' at d = inf) solves it', sp.simplify(E0(Gt, 1)) == 0)
Ut = 2 * sp.sqrt(2) / w
report('S2d (rho U)\' -> Utilde + 2 y Utilde_y = const * (1-3y)/(1+3y)^2',
       sp.simplify((Ut + 2 * y * sp.diff(Ut, y)) / (2 * sp.sqrt(2)) - Gt) == 0)

# ---- S3 ----
K = 3
gs = [sp.Function('g%d' % j)(y) for j in range(K + 1)]
ls = sp.symbols('l0:%d' % (K + 1))
gsum = sum(eps**j * gs[j] for j in range(K + 1))
lsum = sum(eps**j * ls[j] for j in range(K + 1))
Vser = sp.series(V, eps, 0, K + 1).removeO()
Eg = 4 * y * (eps - y) * sp.diff(gsum, y, 2) + (2 - (4 * lsum + 10) * y) * sp.diff(gsum, y) \
    - ((lsum + 1) * (lsum + 2) - Vser) * gsum
Eg = sp.expand(Eg)
p = [1, -5, 4]
Vk = [sum(24 * (j + 1) * 4**j * (p[k - j] if k - j < 3 else 0) * w**(-2 - j) for j in range(k + 1)) for k in range(K + 1)]
okV = all(sp.simplify(sp.series(V, eps, 0, K + 1).removeO().coeff(eps, k) - Vk[k]) == 0 for k in range(K + 1))
report('S3a V_k(y) = 24 sum_j (j+1) 4^j p_{k-j} (1+3y)^(-2-j), k <= 3', okV)
l0 = ls[0]
L0 = lambda G: -4 * y**2 * sp.diff(G, y, 2) + (2 - (4 * l0 + 10) * y) * sp.diff(G, y) - ((l0 + 1) * (l0 + 2) - Vk[0]) * G


def Rk(k):
    r = 4 * y * sp.diff(gs[k - 1], y, 2) if not (mut == 'src' and k == 2) else 0
    r += sum(-4 * y * ls[i] * sp.diff(gs[k - i], y) - (2 * l0 + 3) * ls[i] * gs[k - i] for i in range(1, k + 1))
    for s in range(2, k + 1):
        qs = sum(ls[i] * ls[s - i] for i in range(1, s))
        r -= qs * gs[k - s]
    r += sum(Vk[i] * gs[k - i] for i in range(1, k + 1))
    return r


for k in range(1, K + 1):
    ek = sp.expand(Eg.coeff(eps, k))
    # the eps^k coefficient of E g equals L_0 g_k + R_k
    r = sp.simplify(sp.expand(ek - (L0(gs[k]) + Rk(k))))
    report('S3b order %d: coefficient of eps^%d = L_0 g_%d + R_%d' % (k, k, k, k), r == 0)

# ---- S4 ----
z = -sp.Rational(3, 2); b = sp.Rational(9, 2)
Phi = lambda pp: sp.hyper([pp], [b], z)
lam1_num = -(72 * Phi(5) - 192 * Phi(6) + 192 * Phi(7)) / (Phi(4) - 8 * Phi(5))
closed = 11 - 3 * sp.sqrt(6) * sp.exp(sp.Rational(3, 2)) / (sp.sqrt(sp.pi) * sp.erfi(sp.sqrt(sp.Rational(3, 2))))
if mut == 'lam1':
    closed = closed * sp.Rational(101, 100)
dn = sp.N(lam1_num - closed, 60)
print('   lam_1 = %s' % sp.N(closed, 40))
report('S4 lam_1 closed form vs solvability sum (60 digits): |diff| = %s' % sp.N(abs(dn), 3), abs(dn) < sp.Float('1e-50'))
print('ALL SYMBOLIC CHECKS PASS' if ok else 'SYMBOLIC CHECK FAILED')
sys.exit(0 if ok else 1)
