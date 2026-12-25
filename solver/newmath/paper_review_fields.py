#!/usr/bin/env python3
"""Referee check of paper/echofree: every algebraic identity, from the covariant equations up.

Shares nothing with the programs of the paper.  The Ricci tensor is computed from Christoffel symbols in explicit
coordinates for n = 2, 3, 4 and compared with the warped-product formulas, which are then used for a symbolic n.

  python3 solver/newmath/paper_review_fields.py            all checks, exit 0
  python3 solver/newmath/paper_review_fields.py --mutate X  X in ricci, qprime, planar, recursion, h, tip, phase: must exit 1
"""
import argparse
import sys

import sympy as sp

ap = argparse.ArgumentParser()
ap.add_argument("--mutate", default="")
args = ap.parse_args()
MUT = args.mutate
bad = []


def check(name, expr):
    e = sp.simplify(expr)
    ok = e == 0
    print(("ok    " if ok else "FAIL  ") + name + ("" if ok else "   residue: " + str(e)[:160]))
    if not ok:
        bad.append(name)


# ---------------------------------------------------------------- 1. Ricci tensor
t, R = sp.symbols("t R", real=True)
nn = sp.symbols("n", positive=True)


def ricci_explicit(n, al, a):
    """Ricci of -al^2 dt^2 + a^2 dR^2 + R^2 dOmega_n^2 from Christoffel symbols."""
    th = sp.symbols("th1:%d" % (n + 1), real=True)
    X = (t, R) + th
    d = n + 2
    g = sp.zeros(d)
    g[0, 0], g[1, 1] = -al**2, a**2
    f = R**2
    for i in range(n):
        g[2 + i, 2 + i] = f
        f = f * sp.sin(th[i]) ** 2
    gi = g.inv()
    G = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
               for l in (i,)) / 2 for k in range(d)] for j in range(d)] for i in range(d)]
    def ric(j, k):
        s = 0
        for i in range(d):
            s += sp.diff(G[i][j][k], X[i]) - sp.diff(G[i][j][i], X[k])
            for l in range(d):
                s += G[i][i][l] * G[l][j][k] - G[i][k][l] * G[l][j][i]
        return sp.simplify(s)
    return ric(0, 0), ric(0, 1), ric(1, 1), ric(2, 2)


def ricci_formula(n, al, a):
    """Components for symbolic n, derived by hand from the warped product."""
    ad, ap_ = sp.diff(a, t), sp.diff(a, R)
    ald, alp = sp.diff(al, t), sp.diff(al, R)
    box = sp.diff(ad / al, t) / (al * a) - sp.diff(alp / a, R) / (al * a)      # = -K of the (t, R) part
    # two-dimensional part: Ric2_ab = K g_ab, K = -box... sign fixed by the comparison below
    K = box
    # Hessian of R in the (t, R) metric: nabla_a nabla_b R = -Gamma^R_ab
    Htt, HtR, HRR = -al * alp / a**2, -ad / a, -ap_ / a
    sgn = -1 if MUT != "ricci" else 1
    rtt = K * (-al**2) - n * Htt / R
    rtR = -n * HtR / R
    rRR = K * a**2 + sgn * n * HRR / R
    gradR2 = 1 / a**2
    boxR = -Htt / al**2 + HRR / a**2
    rthth = (n - 1) * (1 - gradR2) - R * boxR
    return rtt, rtR, rRR, rthth


al_ = sp.Function("alpha", positive=True)(t, R)
a_ = sp.Function("a", positive=True)(t, R)
for n in (2, 3, 4):
    ex = ricci_explicit(n, al_, a_)
    fo = ricci_formula(sp.Integer(n), al_, a_)
    for nm, u, v in zip(("tt", "tR", "RR", "thth"), ex, fo):
        check(f"Ricci_{nm} of explicit coordinates, n = {n}", u - v)

# ---------------------------------------------------------------- 2. first-order system (A.1)
# phi = sqrt(2n) F, F_tau = const.  P, M_ = R F_R +- (R/c) F_t.   alpha = a c.
x = sp.symbols("x", positive=True)
n = nn
c = sp.Function("c", positive=True)(x)
aa = sp.Function("a", positive=True)(x)
F = sp.Function("F")(x)             # Fhat(x), hat phi = K0 * tau + F(x)
K0 = sp.symbols("K0", real=True)
xs = R / (-t)
T = -t
sub = lambda e: e.subs(x, xs).doit()
c_tr, a_tr = sub(c), sub(aa)
phihat = -K0 * sp.log(-t) + F.subs(x, xs)
rt = ricci_formula(n, a_tr * c_tr, a_tr)
pt, pR = sp.diff(phihat, t), sp.diff(phihat, R)
eqs = [rt[0] - 2 * n * pt**2, rt[1] - 2 * n * pt * pR, rt[2] - 2 * n * pR**2, rt[3]]


def to_x(e):
    # set t = -1, R = x after differentiation (self-similar: overall power of t)
    e = e.doit()
    X = sp.symbols("X", positive=True)
    e = e.subs(R, X * T).doit()
    e = e.subs(t, -1).doit()
    return sp.simplify(e.subs(X, x))


eqx = [to_x(e) for e in eqs]
c1, a1, F1 = sp.diff(c, x), sp.diff(aa, x), sp.diff(F, x)
p = (x / c) * (K0 + (x + c) * F1)
m = -(x / c) * (K0 + (x - c) * F1)
q = ((x - c) * p**2 + (x + c) * m**2) / x
# solve tR, and combination of tt and RR for a', c'; theta-theta gives the relation
sol = sp.solve([eqx[1], eqx[3]], [a1, c1], dict=True)[0]
qexpr = sp.simplify(q)
A2 = sp.symbols("A2", positive=True)
# theta-theta: (n-1)(1-a^-2) = R box R ; tR: a'/a relation. combination tt/alpha^2+RR/a^2:
comb = sp.simplify(eqx[0] / (aa * c) ** 2 + eqx[2] / aa**2)
# comb is first order in a', c'
sol = sp.solve([sp.numer(sp.together(comb)), sp.numer(sp.together(eqx[3]))], [a1, c1], dict=True)[0]
a_of_q = (n - 1 + q) / (n - 1)     # a^2
# The tR equation is algebraic once a' is known: it fixes a^2 in terms of F', c
tR = sp.simplify(eqx[1].subs(sol))
c1v = sp.simplify(sol[c1].subs(aa, sp.sqrt(a_of_q)))
check("x c' = c q   (from Ricci) with a^-2 = (n-1)/(n-1+q)", x * c1v - c * q)
check("tR equation gives a^-2 = (n-1)/(n-1+q)", tR.subs(aa, sp.sqrt(a_of_q)))
# wave equation from the contracted Bianchi identity = box phi = 0
al, a = a_tr * c_tr, a_tr
box = -sp.diff(R**n * a / al * pt, t) + sp.diff(R**n * al / a * pR, R)
wave = to_x(sp.expand(box / R**n))
F2 = sp.diff(F, x, 2)
F2s = sp.solve(wave, F2)[0]


def onshell(e):
    e = e.subs(F2, F2s).subs(a1, sol[a1]).subs(c1, sol[c1])
    e = e.subs(c1, sol[c1])
    return sp.simplify(e.subs(aa, sp.sqrt(a_of_q)))


check("x(x-c)p' = c(qp - p + n(p+m)/2)", onshell(x * (x - c) * sp.diff(p, x) - c * (q * p - p + n * (p + m) / 2)))
check("x(x+c)m' = c(m - qm - n(p+m)/2)", onshell(x * (x + c) * sp.diff(m, x) - c * (m - q * m - n * (p + m) / 2)))
check("first integral phihat_tau = ((c-x)p-(c+x)m)/(2x)", ((c - x) * p - (c + x) * m) / (2 * x) - K0)
cq = 1 if MUT != "qprime" else 2
check("(A.3)  x q' = (n-1+q)(p^2+m^2-q)", onshell(x * sp.diff(q, x) - cq * (n - 1 + q) * (p**2 + m**2 - q)))

# ---------------------------------------------------------------- 3. planar equation and (A.2)
w, psi, k = sp.symbols("w psi k", positive=True)
N = n / (2 * (1 - k**2))
kap = k**2 / (1 - k**2)
P = k * psi / (sp.sqrt(2) * w)
C = x * (1 + w)
Q0 = k / sp.sqrt(2)          # sign: p > 0 near the centre
Msol = sp.symbols("Msol")
sgn_choice = []
for s in (1, -1):
    ms = sp.solve(((C - x) * P - (C + x) * Msol) / (2 * x) - s * Q0, Msol)[0]
    sgn_choice.append(sp.simplify(ms))
# regular centre: p + m = O(x^2) with psi -> 1, w -> infinity selects the sign
lim = [sp.limit(sp.simplify((P + ms).subs(psi, 1)) * w, w, sp.oo) for ms in sgn_choice]
Mv = sgn_choice[0] if lim[0] == 0 else sgn_choice[1]
qq = sp.simplify(((x - C) * P**2 + (x + C) * Mv**2) / x)
check("(A.2a) q w(w+2) = k^2(2w(1-psi)-psi^2)", qq * w * (w + 2) - k**2 * (2 * w * (1 - psi) - psi**2))
check("(A.2b) (1-q)w(w+2) = (1-k^2)(w(w+2)+kappa(w+psi)^2)",
      (1 - qq) * w * (w + 2) - (1 - k**2) * (w * (w + 2) + kap * (w + psi) ** 2))
# x dw/dx = -(1+w)(1-q); x dp/dx from (A.1)
xw = -(1 + w) * (1 - qq)
xp = C * (qq * P - P + n * (P + Mv) / 2) / (x - C)
xpsi = sp.sqrt(2) * (xw * P + w * xp) / k
c2 = 2 if MUT != "planar" else 3
check("(2.3) planar equation",
      (w * (w + 2) + kap * (w + psi) ** 2) * xpsi - c2 * N * ((1 + w) * psi - w) * xw)
check("kappa = 2N/n - 1", kap - (2 * N / n - 1))
NN = sp.symbols("N", positive=True)
ka = 2 * NN / n - 1
s1 = (2 * NN - 1) / (NN - 1)
check("Theorem 3(a): kappa s^2-(2N-1)", ka * s1**2 - (2 * NN - 1) - NN * (2 * NN - 1) * ((4 - n) * NN - 2) / (n * (NN - 1) ** 2))

# ---------------------------------------------------------------- 4. recursion (3.1), (B.1), limit (3.3), (B.2)
J = 7
av = sp.symbols("a2:%d" % (J + 1))
ser = {1: NN / (NN - 1)}
W = sp.symbols("W")
for j in range(2, J + 1):
    ser[j] = av[j - 2]
ps = sum(ser[j] * W**j for j in ser)
ode = sp.expand((W * (W + 2) + ka * (W + ps) ** 2) * sp.diff(ps, W) - 2 * NN * ((1 + W) * ps - W))
check("node: slope N/(N-1)", ode.coeff(W, 1))
for j in range(2, J + 1):
    Tz = W + ps
    cub = sp.expand(Tz**2 * sp.diff(ps, W)).coeff(W, j)
    off = -1 if MUT != "recursion" else 0
    Rj = (j + off - 2 * NN) * ser[j - 1] + ka * cub
    check(f"(3.1) at j = {j}", ode.coeff(W, j) - (Rj - 2 * (NN - j) * ser[j]))
lim_a = {1: sp.Integer(1), 2: 4 / n - 1}
for j in range(3, J + 1):
    lim_a[j] = av[j - 2]
psl = sum(lim_a[j] * W**j for j in lim_a)
for j in range(3, J + 1):
    cub = sp.expand((W + psl) ** 2 * sp.diff(psl, W)).coeff(W, j)
    tt = {i: (lim_a[i] + (1 if i == 1 else 0)) for i in lim_a}
    rest = 0
    for a_i in range(1, j - 1):
        for b_i in range(1, j - 1):
            u = j + 1 - a_i - b_i
            if 1 <= u <= j - 2:
                rest += tt[a_i] * tt[b_i] * u * lim_a[u]
    check(f"(B.2) at j = {j}", -lim_a[j - 1] + cub / n - ((4 * j / n - 1) * lim_a[j - 1] + rest / n))
    T3 = sp.expand((W + psl) ** 3).coeff(W, j + 1)
    T2 = sp.expand((W + psl) ** 2).coeff(W, j)
    check(f"rest_j by T^3 and T^2 (Appendix C), j = {j}",
          rest - (sp.Rational(j + 1, 3) * (T3 - 12 * lim_a[j - 1]) - (T2 - 4 * lim_a[j - 1])))

# ---------------------------------------------------------------- 5. omega variables, (D.1), (D.4), rate of delta
z = sp.symbols("zeta")
kp = sp.symbols("kappa", positive=True)
NNk = n * (1 + kp) / 2
L = n * kp / 2
om = NNk * sp.log((z + kp) / (1 + kp)) - n / 2 * sp.log(z)
Z = z - 1
wz = L * Z / (z * (z + kp))
check("(D.1)", sp.diff(om, z) - wz)
A1, A2_, A3 = 1 / (Z * wz), 1 / (z * wz), 1 / ((z + kp) * wz)
pp = (A1 - A2_) / 2
gg = A1 * (A1 - A3) / 4
f, h = sp.symbols("f h")
# w(zeta): zeta = 1/(1-(1+w)^2/k^2), k^2 = kappa/(1+kappa)
k2 = kp / (1 + kp)
Y = sp.symbols("Y")       # Y = 1 + w ; Y^2 = k2 (1 - 1/zeta)
Y2 = k2 * (1 - 1 / z)
check("zeta = -kappa at w = 0", Y2.subs(z, -kp) - 1)
# psi = 1-(1+f)/Y ; dpsi/dw = -(f_w)/Y+(1+f)/Y^2 ; planar equation solved for f_w
psi_f = 1 - (1 + f) / Y
rhs_pl = 2 * NNk * (Y * psi_f - (Y - 1)) / (Y**2 - 1 + kp * (Y - 1 + psi_f) ** 2)
f_w = -(rhs_pl - (1 + f) / Y**2) * Y
dzdw = sp.simplify((1 / (1 - Y**2 / k2) ** 2) * (2 * Y / k2))
f_z = sp.simplify(f_w / dzdw)
f_z = sp.simplify(sp.expand(sp.simplify(f_z)).subs(Y, sp.sqrt(Y2)))
f_om = sp.simplify(f_z / wz)
hc = sp.Rational(5, 2) if MUT != "h" else sp.Rational(3, 2)
h_rhs = h / (1 + A1 * h + gg * h**2) + 1 + (hc * A1 - A2_ / 2 - A3) * h
h_rhs2 = (f_om.subs(f, pp * h) - (sp.diff(pp, z) / wz) * h) / pp
check("(D.4) equation for h", sp.together(h_rhs - h_rhs2))
u = sp.symbols("u")
# centre
fz0 = sp.simplify(sp.limit(sp.simplify(z * f_z), z, 0))
check("centre: zeta f_zeta = -(n+1)/2 (f+1/(n+1))", fz0 + (n + 1) / 2 * (f + 1 / (n + 1)))
# rate: scale a_i by eps and expand
e1, a1s, a2s, a3s = sp.symbols("e1 a1s a2s a3s")
hh = sp.symbols("hh")
rh = hh / (1 + e1 * a1s * hh + e1**2 * a1s * (a1s - a3s) / 4 * hh**2) + 1 + e1 * ((5 * a1s - a2s) / 2 - a3s) * hh
rate = sp.series(sp.diff(rh, hh).subs(hh, -1), e1, 0, 2).removeO()
lnp = sp.simplify(sp.diff(sp.log(pp), z) / wz - (A3 - 2 * A1))
check("(ln p)_omega = a3 - 2 a1", lnp)
check("Step 4 rate 1 + p + 2 a1", rate + e1 * (a3s - 2 * a1s) - (1 + e1 * ((a1s - a2s) / 2 + 2 * a1s)))
# D = infinity
check("D = infinity: omega_zeta = L(zeta-1)/zeta^2", sp.limit(wz.subs(n, 2 * sp.Symbol("L0") / kp), kp, 0) - sp.Symbol("L0") * Z / z**2)

# ---------------------------------------------------------------- 6. tip equation (D.7) and Lemma D.2
o = sp.symbols("omega")
hr = h / (1 + h / (2 * o) + h**2 / (16 * o**2)) + 1 + sp.Rational(5, 4) * h / o
fr = (hr / (4 * o) - h / (4 * o**2)).subs(h, 4 * o * f)
check("(D.7)", fr - (f / (1 + f) ** 2 + (1 + f) / (4 * o)))
xi = sp.symbols("xi")
FF = sp.Function("FF")(xi)
lhs = sp.diff(FF, xi) * 4 * xi**2                            # F_omega
rr = (FF - 1) / FF**2 - xi * FF
check("Lemma D.2: F = 1 + xi F^2 (F + 4 xi F')", (lhs - rr) * FF**2 - (1 + xi * FF**2 * (FF + 4 * xi * sp.diff(FF, xi)) - FF))

# ---------------------------------------------------------------- 7. Appendix E: kappa = infinity
W_, PS = sp.symbols("W_ PS")
S, K = sp.symbols("sigma K", positive=True)
# zeta = 1+sigma^2, (1+w)^2 = 1-1/zeta = sigma^2/(1+sigma^2)
Yt = S / sp.sqrt(1 + S**2)
one_f = S * (1 / K + S) / (1 + S**2)
psK = 1 - one_f / Yt
wK = Yt - 1
nK = n if MUT != "tip" else 2 * n
Kp = K * (K - S) * (1 + nK * K**2) / (1 + S**2)
dpsi = sp.diff(psK, S) + sp.diff(psK, K) * Kp
check("K equation from (E.1)", sp.simplify((wK + psK) ** 2 * dpsi - n * ((1 + wK) * psK - wK) * sp.diff(wK, S)))
ep, s, y = sp.symbols("epsilon s y", positive=True)
nv = 1 / ep**2
sig = s * sp.sqrt(ep)
Ks = y * sp.sqrt(ep)
check("(E.2) y' ", (Ks * (Ks - sig) * (1 + nv * Ks**2) / (1 + sig**2)) - y * (y - s) * (y**2 + ep) / (1 + ep * s**2))
omt = (ep * s**2 - sp.log(1 + ep * s**2)) / (2 * ep**2)
A = (1 + ep * s**2) / s**4
B = ep / s**2
yp = y * (y - s) * (y**2 + ep) / (1 + ep * s**2)
hdef = (s / y - 1) / A
hom = (sp.diff(hdef, s) + sp.diff(hdef, y) * yp) / sp.diff(omt, s)
ysub = s / (1 + A * h)
check("(E.3)", sp.simplify(hom.subs(y, ysub)) - (h / (1 + A * h) ** 2 + 1 + (5 * A - B) * h))
zz = ep * s**2
c9 = sp.Rational(9, 2) if MUT != "phase" else sp.Rational(7, 2)
check("9A - B is the derivative of (9/2)ln z - (1/2)ln zeta",
      sp.diff(c9 * sp.log(zz) - sp.log(1 + zz) / 2, s) / sp.diff(omt, s) - (9 * A - B))
Ae, Be = sp.symbols("Ae Be")
r2 = sp.series(sp.diff(h / (1 + e1 * Ae * h) ** 2 + 1 + e1 * (5 * Ae - Be) * h, h).subs(h, -1), e1, 0, 2).removeO()
check("rate of h_c - h_1 is 1 + 9A - B", r2 - 1 - e1 * (9 * Ae - Be))
check("f_1 = h_1/(n z^2)", (one_f - 1).subs({S: sig, K: Ks}).subs(y, ysub) - h * ep**2 / zz**2)
# Lemma E.1 exponents
wW = sp.symbols("wW", positive=True)
G = n * ((1 + wW) * PS - wW) / (wW + PS) ** 2
dG = sp.diff(G, PS).subs(PS, wW + (4 / n - 1) * wW**2 + sp.Symbol("a3") * wW**3)
lau = sp.series(sp.simplify(dG), wW, 0, 1).removeO()
check("Lemma E.1: delta'/delta = n/(4w^2)+(n/2-2)/w", sp.simplify(sp.expand(lau).coeff(wW, -2) - n / 4) + sp.simplify(sp.expand(lau).coeff(wW, -1) - (n / 2 - 2)))

print()
print("FAILED: %d" % len(bad) if bad else "all identities hold")
sys.exit(1 if bad else 0)
