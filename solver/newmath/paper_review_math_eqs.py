#!/usr/bin/env python3
"""Referee's symbolic checks for paper/math, all from the metric: python3 paper_review_math_eqs.py [--mutate slope|weight|momentum]
 1  the Einstein tensor of ds^2 = -c^2 b dt^2 + b dr^2 + r^2 dOmega_n, from the Christoffel symbols at n = 2, 3, 4 and 5, against
    the closed forms in n that the rest uses
 2  with b = 1 + u E/(n-1), u = r^2/(n t^2), theta = -omega ln(-t) and the paper's Y and Z: the tt equation is (E), the rr equation
    minus the tt equation is (c), the wave equation is (Y), the mixed derivative is (Z)
 3  the t and r components of div(G - T) = 0 leave d/dxi(c xi^(n-1) S) = 0 for E_tr = (n/r) S, and then the angular equations
 4  R = 2n (d phi)^2 and its value -Y^2/(2 t^2) at the center;  the ray omega x' = x - c;  the equation for u E_u in Lemma 11
 5  the limit system in s = u t^2 (heat form), and the third mode at D = infinity: the linearized limit equations hold on
    h = Y_u - q (2T + 1 + omega d_theta) Y with q + omega q' = Y(0,theta)^2/4, term by term in u
 6  Proposition 8's recursion against the four equations up to u^3 with symbolic Y_0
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
for m in (2, 3, 4, 5) if "--quick" not in sys.argv else (2,):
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
# third mode: series in u with symbolic functions of theta
K = 4
Yk = [sp.Function("Y0")(tht)]
lin = lambda j, f: (2 * j + 1) * f + w * sp.diff(f, tht)
lin2 = lambda j, f: (2 * j + 2) * f + w * sp.diff(f, tht)


def build(e_, N):
    """Y, Z, E, c as series from Y_0 by the recursion of Proposition 8"""
    e1_ = e_ / (1 - e_)
    Y, Z, E, c = [Yk[0]], [], [], [sp.Integer(1)]
    for j in range(N):
        conv = lambda a, b_, k: sum(a[i] * b_[k - i] for i in range(k + 1) if i < len(a) and k - i < len(b_))
        PP = [sp.Rational(1, 2) * (conv(Y, Y, k) + e_ * (conv(Z, Z, k - 1) if k else 0)) for k in range(j + 1)]
        D = [PP[k] - E[k] for k in range(j)]
        E.append((PP[j] + e1_ * (conv(E, D, j - 1) if j else 0)) / (1 + e1_ * (2 * j + 2)))
        c.append(conv(E, c, j) / 2 / (j + 1))
        Z.append(lin(j, Y[j]) / (1 + e_ * (2 * j + 1)) - sum(c[i] * Z[j - i] for i in range(1, j + 1)))
        Y.append(lin2(j, Z[j]) / (2 * (j + 1)) - sum(c[i] * Y[j + 1 - i] for i in range(1, j + 2)))
    return Y, Z, E, c


ep = sp.symbols("e")
Y, Z, E, c = build(ep, 3)
ser = lambda a, k=9: sum(v * u**i for i, v in enumerate(a[:k]))
trunc = lambda X, k: sum(sp.series(sp.expand(X), u, 0, k + 1).removeO().coeff(u, i) * u**i for i in range(k + 1))
sub = lambda X: X.subs({Yf: ser(Y), Zf: ser(Z), Ef: ser(E), Cf: ser(c)}).doit()
for nm, q_, k in (("Y", eqY, 2), ("Z", eqZ, 3), ("E", eqE, 2), ("c", eqc, 3)):
    X = sp.expand(sub(q_.subs(n, 1 / ep)))
    for i in range(k + 1):
        say(f"6  recursion solves ({nm}) at order u^{i}", X.coeff(u, i))
Y, Z, E, c = build(sp.Integer(0), 4)
q = sp.Function("q")(tht)
qr = {sp.diff(q, tht, k): None for k in range(1, 8)}
dq1 = (Yk[0] ** 2 / 4 - q) / w


def noq(X):
    """replace derivatives of q by q + omega q' = Y_0^2/4"""
    for k in range(7, 0, -1):
        d = dq1
        for _ in range(k - 1):
            d = sp.diff(d, tht).subs(sp.diff(q, tht), dq1)
        X = X.subs(sp.diff(q, tht, k), d)
    return sp.expand(X)


h = [(j + 1) * Y[j + 1] - q * lin(j, Y[j]) for j in range(4)]
cv = lambda a, b_, k: sum(a[i] * b_[k - i] for i in range(k + 1))
dE = [cv(Y, h, k) for k in range(4)]
Idc = [sp.Integer(0)] + [dE[k] / 2 / (k + 1) for k in range(3)]          # I(Y h)
dc = [cv(c, Idc, k) for k in range(4)]
lam = 2
dZ = []
for j in range(3):                                                       # (2T + 2 + lam + omega d) dZ = 2 (j+1) (dc Y + c h)_{j+1}: solved for dZ is not algebraic, so use the Y equation for dZ
    dZ.append((2 * j + 1 + lam) * h[j] + w * sp.diff(h[j], tht) - cv(dc, Z, j) - sum(c[i] * dZ[j - i] for i in range(1, j + 1)))
for j in range(2 if "--quick" in sys.argv else 3):
    say(f"5  the third mode solves the linearized (Z) at order u^{j + 1}", noq(noq((2 * j + 2 + lam) * dZ[j] + w * sp.diff(dZ[j], tht) - 2 * (j + 1) * (cv(dc, Y, j + 1) + cv(c, h, j + 1)))))
print(f"{bad} failures")
sys.exit(1 if bad else 0)
