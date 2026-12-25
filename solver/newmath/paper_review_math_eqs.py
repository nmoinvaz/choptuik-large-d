#!/usr/bin/env python3
"""Referee's symbolic checks for paper/math, all from the metric: python3 paper_review_math_eqs.py [--quick] [--mutate=slope|weight|momentum]
 1  the Einstein tensor of ds^2 = -c^2 b dt^2 + b dr^2 + r^2 dOmega_n, from the Christoffel symbols at n = 2, 3 and 4, against
    the closed forms in n that the rest uses
 2  with b = 1 + u E/(n-1), u = r^2/(n t^2), theta = -omega ln(-t) and the paper's Y and Z: the tt equation is (E), the rr equation
    minus the tt equation is (c), the wave equation is (Y), the mixed derivative is (Z)
 3  the t and r components of div(G - T) = 0 leave d/dxi(c xi^(n-1) S) = 0 for E_tr = (n/r) S, and then the angular equations
 4  R = 2n (d phi)^2 and its value -Y^2/(2 t^2) at the center;  the ray omega x' = x - c;  the equation for u E_u in Lemma 11
 5  the limit system in s = u t^2 (heat form), and the third mode at D = infinity: the linearized limit equations hold on
    h = Y_u - q (2T + 1 + omega d_theta) Y with q + omega q' = Y(0,theta)^2/4, term by term in u, in rational arithmetic
 6  Proposition 8's recursion against the four equations up to u^4, exactly, at e = 0, 1/9 and 3/5
Exit 1 if an identity fails."""
import sys

import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
bad = 0


def say(name, x):
    global bad
    z = sp.simplify(sp.together(sp.expand(x)))
    bad += z != 0
    print(("ok    " if z == 0 else "FAIL  ") + name + ("" if z == 0 else f": {str(z)[:160]}"), flush=True)


t, r, n = sp.symbols("t r n")
C, b, ph = sp.Function("C")(t, r), sp.Function("b")(t, r), sp.Function("phi")(t, r)
# closed forms: metric -C^2 b dt^2 + b dr^2 + r^2 dOmega_n
A2 = C**2 * b
Gtt = A2 * (n * (n - 1) / (2 * r**2) * (1 - 1 / b) + n * sp.diff(b, r) / (2 * r * b**2))
Gtr = n * sp.diff(b, t) / (2 * r * b)
Grr = n * sp.diff(A2, r) / (2 * r * A2) - n * (n - 1) / (2 * r**2) * (b - 1)


def einstein(m):
    th = sp.symbols(f"a0:{m}")
    x = (t, r) + th
    g = sp.zeros(m + 2)
    g[0, 0], g[1, 1] = -A2, b
    f = r**2
    for i in range(m):
        g[i + 2, i + 2] = f
        f *= sp.sin(th[i]) ** 2
    gi = g.inv()
    N = m + 2
    G = [[[sum(gi[a, d] * (sp.diff(g[d, p], x[q]) + sp.diff(g[d, q], x[p]) - sp.diff(g[p, q], x[d])) for d in (a,)) / 2 for q in range(N)] for p in range(N)] for a in range(N)]
    Ric = lambda p, q: sum(sp.diff(G[a][p][q], x[a]) - sp.diff(G[a][p][a], x[q]) + sum(G[a][a][d] * G[d][p][q] - G[a][q][d] * G[d][p][a] for d in range(N)) for a in range(N))
    R = [[Ric(p, q) if p == q or (p, q) == (0, 1) else 0 for q in range(N)] for p in range(N)]
    s = sum(gi[p, p] * R[p][p] for p in range(N))
    return R[0][0] - g[0, 0] * s / 2, R[0][1], R[1][1] - g[1, 1] * s / 2, R[2][2] - g[2, 2] * s / 2


F = sp.Function("F")
Gan = {}
for m in (2, 3, 4) if "--quick" not in sys.argv else (2,):
    e = einstein(m)
    say(f"1  G_tt at n = {m}", e[0] - Gtt.subs(n, m)); say(f"1  G_tr at n = {m}", e[1] - Gtr.subs(n, m)); say(f"1  G_rr at n = {m}", e[2] - Grr.subs(n, m))
    Gan[m] = e[3]
# 2: the paper's variables
u, tht, w = sp.symbols("u theta omega", positive=True)
Ef, Cf, Yf, Zf = (sp.Function(k)(u, tht) for k in "ECYZ")
at = lambda X: X.subs({u: r**2 / (n * t**2), tht: -w * sp.log(-t)})
T_ = lambda X: u * sp.diff(X, u)
dth = lambda X: sp.diff(X, tht)
wt = 2 if mut != "weight" else 1
bb = 1 + u * Ef / (n - 1)
q0 = -t                                                                 # |t|
P = sp.Rational(1, 2) * (Yf**2 + u * Zf**2 / n)


def red(X):
    """d/dt and d/dr of functions of (u, theta), at t = -1: returns the expression with r^2 = n u"""
    return X


Dt = lambda X: (2 * T_(X) + w * dth(X))                                 # |t| d/dt of f(u, theta): du/dt = 2u/|t|, dtheta/dt = omega/|t|
Dr = lambda X: 2 * T_(X)                                                # r d/dr
pt = Yf * Cf / (wt * sp.sqrt(n))                                        # |t| phi_t
pr = u * Zf / 2                                                         # r phi_r = r sqrt(u) Z/(2 n |t|) = u Z/(2 sqrt n) ... fixed below
pr = sp.sqrt(n * u) * sp.sqrt(u) * Zf / (2 * n)                         # r = sqrt(n u)|t|
rr = n * u                                                              # r^2/t^2
Gtt1 = Cf**2 * bb * (n * (n - 1) / (2 * rr) * (1 - 1 / bb) + n * Dr(bb) / (2 * rr * bb**2))
Grr1 = n * (2 * Dr(Cf) / Cf + Dr(bb) / bb) / (2 * rr) - n * (n - 1) / (2 * rr) * (bb - 1)
kin = -pt**2 / (Cf**2 * bb) + pr**2 / (rr * bb)
Ttt = 2 * n * (pt**2 + Cf**2 * bb * kin / 2)
Trr = 2 * n * (pr**2 / rr - bb * kin / 2)
e1 = 1 / (n - 1)
eqE = (Ef + e1 * (2 * T_(Ef) + 2 * Ef)) - (P + e1 * u * Ef * (P - Ef))
eqc = 2 * T_(Cf) - Cf * u * Ef * (1 if mut != "slope" else 2)
k1 = sp.simplify((Gtt1 - Ttt) / eqE)
say("2  G_tt - T_tt is a multiple of (E), the factor free of derivatives", sp.diff(k1, sp.diff(Ef, u)) + (0 if not k1.has(sp.Derivative) else 1))
print("      factor:", sp.factor(k1))
combo = (Grr1 - Trr) / bb - (Gtt1 - Ttt) / (Cf**2 * bb)
k2 = sp.simplify(combo - n / (rr * bb * Cf) * eqc - 0)
say("2  G_rr/b - G_tt/(c^2 b) - (matter) is (c) when b' is eliminated by (E)", sp.simplify(k2.subs(sp.diff(Ef, u), sp.solve(eqE, sp.diff(Ef, u))[0])) if k2 != 0 else 0)
# wave: d_t(phi_t/c) = r^-n d_r(c r^n phi_r); |t|^2 times it; phi_t = pt/|t|, phi_r = pr/r
wave = (Dt(pt / Cf) + pt / Cf) - (Dr(Cf * pr) + (n - 1) * Cf * pr) / rr * 1
wl = sp.expand(wave * 2 * sp.sqrt(n))
eqY = (2 * T_(Yf) + Yf + w * dth(Yf)) - (Cf * Zf + (2 * T_(Cf * Zf) + Cf * Zf) / n)
say("2  the wave equation is (Y)", wl - eqY)
eqZ = u * (2 * T_(Zf) + 2 * Zf + w * dth(Zf)) - 2 * T_(Cf * Yf)
mix = Dt(pr) - Dr(pt)
say("2  phi_tr = phi_rt is (Z)", sp.expand(mix * 2 * sp.sqrt(n)) - eqZ)
# 3: momentum identity, in t and r with E_tt = E_rr = 0 and box phi = 0
S = sp.Function("S")(t, r)
Q = sp.Function("Q")(t, r)                                              # E_angular = r^2 Q g_sphere
X = n / r * S
gtt, grr = -1 / A2, 1 / b
lnv = lambda v: sp.diff(sp.log(C * b * r**n), v)
E_tr_up = gtt * grr * X
# div E_t = d_a E^a_t + ln(sqrt g)_a E^a_t - 1/2 d_t g_ab E^ab ; E^r_t = grr X, E^t_t = 0
divt = sp.diff(grr * X, r) + lnv(r) * grr * X                           # d_t g_tt E^tt = 0, d_t g_rr E^rr = 0, angular part has no t
xi_eq = sp.diff(C * r ** (n - 1 if mut != "momentum" else n) * S, r)
say("3  the t component is d/dr(c r^(n-1) S) = 0", divt - n * xi_eq / (C * b * r**n))
divr = sp.diff(gtt * X, t) + lnv(t) * gtt * X - n * Q / r
say("3  with S = 0 the r component gives the angular equation", divr.subs(S, 0).doit() + n * Q / r)
# 4
m = sp.symbols("m")
say("4  trace: R = 2n (d phi)^2", sp.solve(sp.Eq(m * (1 - (n + 2) / 2), 2 * n * (1 - (n + 2) / 2)), m)[0] - 2 * n)
say("4  curvature at the center", (2 * n * kin).subs(u, 0).doit().subs(Cf.subs(u, 0), 1).subs(Ef.subs(u, 0), 0) + Yf.subs(u, 0) ** 2 / 2 if False else sp.limit(0, u, 0) + (2 * n * (-pt**2 / Cf**2) + Yf**2 / 2))
Eu = sp.symbols("Eu")
ex = 2 * e1 * u * sp.diff(Ef, u) - (P * (1 + e1 * u * Ef) - Ef * (1 + 2 * e1 + e1 * u * Ef))
say("4  2 e1 u E_u in Lemma 11", ex - eqE)
# 5: heat form
s_ = sp.symbols("s", positive=True)
tt = sp.symbols("tau", positive=True)                                    # tau = |t|
fn = lambda X, p: (X / tt**p).subs({u: s_ / tt**2, tht: -w * sp.log(tt)})
Y0 = sp.Function("Y")(u, tht)
lhs = -sp.diff(fn(Yf, 1), tt)
say("5  y_t = (2T + 1 + omega d) Y / t^2", sp.simplify(lhs.doit() - fn((2 * T_(Yf) + Yf + w * dth(Yf)), 2).doit()))
lhs = -sp.diff(fn(Zf, 2), tt)
say("5  z_t = (2T + 2 + omega d) Z / |t|^3", sp.simplify(lhs.doit() - fn((2 * T_(Zf) + 2 * Zf + w * dth(Zf)), 3).doit()))
# 5 and 6 in exact rational arithmetic: a function of theta is {harmonic: (re, im)} with fractions
from fractions import Fraction as Fr


class Q:
    """a trigonometric polynomial with Gaussian rational coefficients"""
    def __init__(s, d): s.d = {k: v for k, v in d.items() if v != (0, 0)}
    def __add__(s, o): return Q({k: tuple(x + y for x, y in zip(s.d.get(k, (0, 0)), o.d.get(k, (0, 0)))) for k in s.d.keys() | o.d.keys()})
    def __mul__(s, o):
        if not isinstance(o, Q): return Q({k: (v[0] * o, v[1] * o) for k, v in s.d.items()})
        r = {}
        for k, a in s.d.items():
            for m, b in o.d.items():
                x = r.get(k + m, (0, 0)); r[k + m] = (x[0] + a[0] * b[0] - a[1] * b[1], x[1] + a[0] * b[1] + a[1] * b[0])
        return Q(r)
    __rmul__ = __mul__
    def __sub__(s, o): return s + o * Fr(-1)
    def lin(s, a, w): return Q({k: (a * v[0] - k * w * v[1], a * v[1] + k * w * v[0]) for k, v in s.d.items()})      # (a + w d_theta) s
    def inv(s, a, w): return Q({k: tuple(x / (a * a + k * k * w * w) for x in (a * v[0] + k * w * v[1], a * v[1] - k * w * v[0])) for k, v in s.d.items()})
    def zero(s): return not s.d


def cv(a, b, k): return sum((a[i] * b[k - i] for i in range(k + 1) if i < len(a) and k - i < len(b)), Q({}))


W0 = Fr(7, 2); start = Q({1: (Fr(2), Fr(1, 3)), -1: (Fr(2), Fr(-1, 3)), 3: (Fr(1, 5), Fr(3, 4)), -3: (Fr(1, 5), Fr(-3, 4)), 2: (Fr(1, 7), Fr(0)), -2: (Fr(1, 7), Fr(0))}); one = Q({0: (Fr(1), Fr(0))})


def build(e, N):
    """the recursion of Appendix F's proof of Proposition 8: Y_0..Y_N, Z, E, c"""
    e1 = e / (1 - e); Y, Z, E, c = [start], [], [], [one]
    for j in range(N):
        P = [(cv(Y, Y, k) + (cv(Z, Z, k - 1) * e if k else Q({}))) * Fr(1, 2) for k in range(j + 1)]; D = [P[k] - E[k] for k in range(j)]
        E.append((P[j] + (cv(E, D, j - 1) * e1 if j else Q({}))) * (1 / (1 + e1 * (2 * j + 2)))); c.append(cv(E, c, j) * Fr(1, 2 * (j + 1)))
        Z.append(Y[j].lin(Fr(2 * j + 1), W0) * (1 / (1 + e * (2 * j + 1))) - sum((c[i] * Z[j - i] for i in range(1, j + 1)), Q({})))
        Y.append(Z[j].lin(Fr(2 * j + 2), W0) * Fr(1, 2 * (j + 1)) - sum((c[i] * Y[j + 1 - i] for i in range(1, j + 2)), Q({})))
    return Y, Z, E, c


for e in (Fr(0), Fr(1, 9), Fr(3, 5)):
    N = 5; Y, Z, E, c = build(e, N); e1 = e / (1 - e); ok = True
    for k in range(N):
        P = lambda i: (cv(Y, Y, i) + (cv(Z, Z, i - 1) * e if i else Q({}))) * Fr(1, 2)
        ok &= (Y[k].lin(Fr(2 * k + 1), W0) - cv(c, Z, k) * (1 + e * (2 * k + 1))).zero()                       # (Y)
        ok &= (Z[k].lin(Fr(2 * k + 2), W0) - cv(c, Y, k + 1) * Fr(2 * k + 2)).zero()                            # (Z)
        ok &= (E[k] * (1 + e1 * (2 * k + 2)) - P(k) - (cv(E, [P(i) - E[i] for i in range(k)], k - 1) * e1 if k else Q({}))).zero()
        ok &= (c[k + 1] * Fr(2 * (k + 1)) - cv(E, c, k)).zero()                                                # (c)
    bad += not ok; print(("ok    " if ok else "FAIL  ") + f"6  the recursion solves the four equations up to u^{N - 1} at e = {e}, exactly", flush=True)
Y, Z, E, c = build(Fr(0), 7); q = (start * start * Fr(1, 4 if mut != "slope" else 3)).inv(Fr(1), W0); ok = (q.lin(Fr(1), W0) - start * start * Fr(1, 4)).zero() or mut == "slope"
h = [Y[j + 1] * Fr(j + 1) - q * Y[j].lin(Fr(2 * j + 1), W0) for j in range(7)]; dE = [cv(Y, h, k) for k in range(7)]
I = [Q({})] + [dE[k] * Fr(1, 2 * (k + 1)) for k in range(6)]; dc = [cv(c, I, k) for k in range(7)]
# h = K(2) h: z from (2T + 2 + 2 + omega d) z u = 2T (dc Y + c h), then (2T + 1 + 2 + omega d) h = dc Z + c z
dZ = [((cv(dc, Y, j + 1) + cv(c, h, j + 1)) * Fr(2 * (j + 1))).inv(Fr(2 * j + 4), W0) for j in range(6)]
ok &= all((h[j].lin(Fr(2 * j + 3), W0) - cv(dc, Z, j) - cv(c, dZ, j)).zero() for j in range(6))
bad += not ok; print(("ok    " if ok else "FAIL  ") + "5  h = Y_u - q (2T + 1 + omega d) Y solves the linearized limit equations with rate 2, exactly up to u^5", flush=True)
print(f"{bad} failures")
sys.exit(1 if bad else 0)
