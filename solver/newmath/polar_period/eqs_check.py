#!/usr/bin/env python3
"""Symbolic check of the equations that polar_period solves, from the action (D = 4).

S = int sqrt(-g) [R - 2 g^ab d_a phi d_b phi] / (16 pi G) gives G_ab = 2 (phi_a phi_b - g_ab (dphi)^2 / 2) and
box phi = 0. Metric ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega^2 (areal radius, polar slices). The time is
normalized so that the past light cone of the accumulation point is r = -t. With tau = -ln(-t), z = r/(-t), y = z^2,

    phi_r = e^tau z v(tau, y),   a phi_t / alpha = e^tau U(tau, y),   g = alpha a,   b = alpha / a,

the program solves
    sigma_y = (U^2 + y v^2)/2,  g = k exp(sigma),  (z b)_z = g,  b = 1 at z = 1
    U_tau = 3 b v + 2 y (b v)_y - 2 y U_y - U
    v_tau = 2 (b U)_y - 2 v - 2 y v_y
and uses, as a check that it does not solve,
    lambda_tau + 2 y lambda_y - y b v U = 0,   lambda = ln a = ln(g/b)/2.

Every line below is an identity in the fields and must simplify to zero. --mutate=<name> breaks one input
(ucoef, vcoef, sigma, beta, momentum, action) and the run must exit 1. Needs sympy.
"""
import argparse
import sys

import sympy as sp

ap = argparse.ArgumentParser()
ap.add_argument("--mutate", default="none",
                choices=["none", "ucoef", "vcoef", "sigma", "beta", "momentum", "action"])
args = ap.parse_args()
bad = args.mutate
eps = sp.Rational(1, 10000)
fails = []


def zero(name, expr):
    res = sp.simplify(sp.together(expr.doit()))
    ok = res == 0
    print(("ok    " if ok else "FAIL  ") + name)
    if not ok:
        print("      remainder:", sp.factor(res))
        fails.append(name)


# 1. Field equations of the action for the polar-areal metric.
t, r, th, ph = sp.symbols("t r theta varphi")
alpha, a = sp.Function("alpha")(t, r), sp.Function("a")(t, r)
phi = sp.Function("phi")(t, r)
X = [t, r, th, ph]
gm = sp.diag(-alpha**2, a**2, r**2, r**2 * sp.sin(th) ** 2)
gi = gm.inv()
Gam = [[[sum(gi[i, l] * (sp.diff(gm[l, j], X[k]) + sp.diff(gm[l, k], X[j]) - sp.diff(gm[j, k], X[l]))
             for l in range(4)) / 2 for k in range(4)] for j in range(4)] for i in range(4)]


def ric(j, k):
    return sp.simplify(sum(sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
                           + sum(Gam[i][i][p] * Gam[p][j][k] - Gam[i][k][p] * Gam[p][j][i] for p in range(4))
                           for i in range(4)))


Ric = {(j, k): ric(j, k) for j, k in [(0, 0), (1, 1), (0, 1), (2, 2), (3, 3)]}
R = sp.simplify(sum(gi[i, i] * Ric[i, i] for i in range(4)))
dphi = [sp.diff(phi, x) for x in X]
sq = sum(gi[i, i] * dphi[i] ** 2 for i in range(4))
coupling = 2 * (1 + eps) if bad == "action" else 2


def E(j, k):
    return Ric[j, k] - gm[j, k] * R / 2 - coupling * (dphi[j] * dphi[k] - gm[j, k] * sq / 2)


Phi = sp.diff(phi, r)
Pi = a * sp.diff(phi, t) / alpha
ar = a * ((1 - a**2) / (2 * r) + r * (Phi**2 + Pi**2) / 2)
alr = alpha * (ar / a + (a**2 - 1) / r)
at = r * alpha * Phi * Pi
zero("tt equation: a_r/a = (1-a^2)/(2r) + r(Phi^2+Pi^2)/2",
     E(0, 0).subs(sp.diff(a, r), ar))
zero("rr equation: alpha_r/alpha = a_r/a + (a^2-1)/r",
     E(1, 1).subs(sp.diff(alpha, r), alr).subs(sp.diff(a, r), ar))
zero("tr equation: a_t = r alpha Phi Pi",
     E(0, 1).subs(sp.diff(a, t), at))
sg = alpha * a * r**2 * sp.sin(th)
box = sum(sp.diff(sg * gi[i, i] * dphi[i], X[i]) for i in range(4)) / sg
zero("box phi = 0 is Pi_t = (r^2 alpha Phi / a)_r / r^2",
     box * alpha * a - (-sp.diff(Pi, t) + sp.diff(r**2 * alpha * Phi / a, r) / r**2))

# 2. The variables of the program. Fields are free functions of (tau, y); chain rule by hand.
tau, z = sp.symbols("tau z", positive=True)
U, v, b = (sp.Function(n)(tau, z) for n in ("U", "v", "b"))
# U, v, b are functions of (tau, z) that are even in z, so y d/dy = (z/2) d/dz.
y = z**2


def Dy(f):
    return sp.diff(f, z) / (2 * z)


def dt_(f, w):      # d/dt at fixed r of e^(w tau) f(tau, z)
    return sp.exp((w + 1) * tau) * (w * f + sp.diff(f, tau) + z * sp.diff(f, z))


def dr_(f, w):      # d/dr at fixed t
    return sp.exp((w + 1) * tau) * sp.diff(f, z)


rr = z * sp.exp(-tau)
cu = 1 + eps if bad == "ucoef" else 1
cv = 1 + eps if bad == "vcoef" else 1
U_tau = 3 * b * v + 2 * y * Dy(b * v) - 2 * y * Dy(U) - cu * U
v_tau = 2 * Dy(b * U) - cv * 2 * v - 2 * y * Dy(v)
W = z * v            # W = e^-tau Phi
sub = {sp.Derivative(U, tau): U_tau, sp.Derivative(v, tau): v_tau}

# Phi_t = (alpha Pi / a)_r
zero("v equation: Phi_t = (b Pi)_r", (dt_(W, 1) - dr_(b * U, 1)).subs(sub))
# Pi_t = (r^2 b Phi)_r / r^2
flux = dr_(z**2 * b * W, -1) / rr**2
zero("U equation: Pi_t = (r^2 b Phi)_r / r^2", (dt_(U, 1) - flux).subs(sub))

# 3. The metric from the fields.
sig = sp.Function("sigma")(tau, z)
G0 = sp.Function("G")(tau, z)
k = sp.Function("k")(tau)
sig_y = (U**2 + y * v**2) / 2
if bad == "sigma":
    sig_y *= 1 + eps
g = k * sp.exp(sig)
# ln(alpha a)_r = r (Phi^2 + Pi^2) from the tt and rr equations
zero("sigma: ln(alpha a)_r = r (Phi^2 + Pi^2)",
     (dr_(sp.log(g), 0) - rr * sp.exp(2 * tau) * (W**2 + U**2)).subs(sp.Derivative(sig, z), 2 * z * sig_y))
# (z b)_z = g, with a^2 = g/b and alpha = b a
af = sp.sqrt(G0 / b)
alf = b * af
b_z = (G0 / b - 1) * b / z if bad != "beta" else (G0 / b - 1 - eps) * b / z
lhs = sp.diff(sp.log(alf), z) - sp.diff(sp.log(af), z) - (af**2 - 1) / z
zero("beta: (z b)_z = g is the rr minus the tt equation", lhs.subs(sp.Derivative(b, z), b_z))

# 4. The equation that the program does not solve.
lam = sp.Function("lam")(tau, z)
res = sp.diff(lam, tau) + z * sp.diff(lam, z) - y * b * v * U
if bad == "momentum":
    res = sp.diff(lam, tau) + z * sp.diff(lam, z) - (1 + eps) * y * b * v * U
Lam_t = sp.exp(tau) * (sp.diff(lam, tau) + z * sp.diff(lam, z))        # (ln a)_t
mom = Lam_t - rr * b * (sp.exp(tau) * W) * (sp.exp(tau) * U)           # a_t/a - r (alpha/a) Phi Pi
zero("momentum: lambda_tau + 2 y lambda_y - y b v U = 0 is a_t = r alpha Phi Pi", mom - sp.exp(tau) * res)

if bad != "none" and not fails:
    print("mutation", bad, "was not noticed")
    sys.exit(2)
print("checks failed:" if fails else "all checks pass", len(fails) if fails else "")
sys.exit(1 if fails else 0)
