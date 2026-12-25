#!/usr/bin/env python3
"""curve_flow_check.py: the D = infinity equations as the curvature flow of a spacelike curve in the plane dX^2 - dT^2 (#1326).

With phi the scalar and c the lapse of form L (notes/DINF_ANALYTIC.md 1.1), kappa = phi_t/c and D = (1/c) d/dt, the claims are
  C1  Y = 2 phi_t/c, S = Y_t/c solve Proposition 5(i) when phi_s = D D phi, c_s = kappa^2 c
  C2  X_t = c cosh phi, T_t = c sinh phi are compatible with X_s = kappa sinh phi, T_s = kappa cosh phi (speed kappa along the normal)
  C3  X_s = D D X, T_s = D D T; the densities c e^(+-phi) are conserved with the flux e^(+-phi) kappa
  C4  conversely, any curve (X, T) with X_t^2 - T_t^2 = c^2 moved by its curvature gives phi_s = D D phi and c_s = kappa^2 c
  C5  as a graph over the null coordinate q = X - T, v = dp/dq = e^(2 phi), p = X + T: v_s = (ln v)_qq
  C6  a normal displacement f changes phi by D f and c by kappa f c, up to a shift along the curve, and f_s = D D f - kappa^2 f
      exact f: e^(+-phi) (translations), kappa (shift of s), <X, N> + 2 s kappa (scale), <JX, N> with J(X, T) = (T, X) (boost)
  C7  the flow is the limit n -> infinity of Einstein's equations at fixed t and s = r^2/(2n), scalar phi/sqrt(2n)
  C8  Rozali and Way's oscillaton (arXiv:1807.10283, Eq. (2.9)) is Halldorsson's curve sin y = e^(-t) sin x (arXiv:1212.0276, Theorem 11.1)
Exit 1 when a residual is not zero.   --mutate=sign|cubic|normal|scale|limit|graph breaks one input each and must exit 1."""
import sys

import sympy as sp

MUT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--")).get("mutate")
t, s, eps = sp.symbols("t s epsilon", real=True)
phi, c, X, T, f = (sp.Function(n)(t, s) for n in ("phi", "c", "X", "T", "f"))
sgn = -1 if MUT == "sign" else 1


def D(g): return sp.diff(g, t) / c


kap = D(phi)
FLOW = {sp.Derivative(phi, s): D(D(phi)), sp.Derivative(c, s): sgn * kap**2 * c}
bad = 0


def reduce_s(e, extra=None):
    """replace every s-derivative of phi and c (and of X, T, f through extra) by the flow, highest order first"""
    rules = {phi: FLOW[sp.Derivative(phi, s)], c: FLOW[sp.Derivative(c, s)], **(extra or {})}
    e = sp.expand(e.doit())
    for _ in range(8):
        ds = [d for d in e.atoms(sp.Derivative) if s in d.variables]
        if not ds: break
        sub = {}
        for d in ds:
            base = d.expr; nt = sum(1 for v in d.variables if v == t); ns = sum(1 for v in d.variables if v == s)
            g = rules[base]
            if ns > 1: g = sp.diff(g, s, ns - 1)
            if nt: g = sp.diff(g, t, nt)
            sub[d] = g.doit()
        e = sp.expand(e.xreplace(sub).doit())
    return e


def check(name, e, extra=None, subs=None):
    global bad
    e = reduce_s(e, extra)
    if subs: e = e.subs(subs)
    r = sp.simplify(e.rewrite(sp.exp)); ok = r == 0; bad += not ok
    print(("ok  " if ok else "FAIL"), name + ("" if ok else f": residual {str(r)[:160]}"))


Y = 2 * kap; S = D(Y); cub = sp.Rational(1, 2 if MUT == "cubic" else 4)
check("C1 S_t = c (Y_s + Y^3/4)", sp.diff(S, t) - c * (sp.diff(Y, s) + cub * Y**3))
check("C1 c_s = c Y^2/4", sp.diff(c, s) - c * Y**2 / 4)
ch, sh = sp.cosh(phi), sp.sinh(phi); nx, nt_ = (ch, sh) if MUT == "normal" else (sh, ch)
check("C2 (c cosh phi)_s = (kappa sinh phi)_t", sp.diff(c * ch, s) - sp.diff(kap * nx, t))
check("C2 (c sinh phi)_s = (kappa cosh phi)_t", sp.diff(c * sh, s) - sp.diff(kap * nt_, t))
for g, name in ((1, "+"), (-1, "-")): check(f"C3 (c e^({name}phi))_s = (e^({name}phi) kappa)_t{'' if g > 0 else ' up to the sign of the flux'}", sp.diff(c * sp.exp(g * phi), s) - g * sp.diff(sp.exp(g * phi) * kap, t))
check("C3 kappa sinh phi = D D X with D X = cosh phi", kap * nx - D(ch))
check("C3 kappa cosh phi = D D T with D T = sinh phi", kap * nt_ - D(sh))

# C4: from the curve back to the fields, with no use of the flow of phi and c
Xs, Ts = sp.symbols("Xs Ts"); a, b = sp.Function("a")(t), sp.Function("b")(t)          # one instant: X_t = a, T_t = b
cc = sp.sqrt(a**2 - b**2); k = (a * sp.diff(b, t) - b * sp.diff(a, t)) / cc**3; vX, vT = k * b / cc, k * a / cc   # curvature and normal velocity
aS, bS = sp.diff(vX, t), sp.diff(vT, t)
r1 = sp.simplify((a * aS - b * bS) / cc**2 - sgn * k**2)                                # c_s/c - kappa^2
ph_t = (a * sp.diff(b, t) - b * sp.diff(a, t)) / cc**2; ph_s = (a * bS - b * aS) / cc**2
r2 = sp.simplify(ph_t / cc - k); r3 = sp.simplify(ph_s - sp.diff(k, t) / cc)            # kappa = D phi, phi_s = D kappa
for n, r in (("C4 c_s = kappa^2 c from the curve", r1), ("C4 kappa = D phi from the curve", r2), ("C4 phi_s = D D phi from the curve", r3)):
    ok = r == 0; bad += not ok; print("ok  " if ok else "FAIL", n + ("" if ok else f": residual {str(r)[:120]}"))

# C5: at fixed q, d/ds = d/ds|_t - q_s/q_t d/dt with q_t = c e^-phi, q_s = -kappa e^-phi
qt = c * sp.exp(-phi); qs = -kap * sp.exp(-phi); dq = lambda g: sp.diff(g, t) / qt; v = sp.exp(2 * phi)
check("C5 v_s = (ln v)_qq at fixed q", sp.diff(v, s) - qs / qt * sp.diff(v, t) - dq(dq(2 * phi)))

# C6: linearize. X -> X + eps f N, N = (sinh, cosh): delta c/c and delta phi, then the flow of the pair, compensated by a shift a along the curve
DX, DT = ch + eps * D(f * sh), sh + eps * D(f * ch)
dlnc = sp.simplify(sp.diff((DX**2 - DT**2), eps).subs(eps, 0) / 2); dphi = sp.simplify(sp.diff((ch * DT - sh * DX), eps).subs(eps, 0))
check("C6 delta c = kappa f c", dlnc - kap * f)
check("C6 delta phi = D f", dphi - D(f))
F = {f: D(D(f)) - kap**2 * f}
A = sp.Function("alpha")(t, s)                                                         # the shift: delta phi += A phi_t, delta c += (A c)_t
p1 = D(f) + A * sp.diff(phi, t); c1 = kap * f * c + sp.diff(A * c, t)
As = sp.symbols("As"); lin_phi = sp.diff(p1, s) - (-c1 / c * D(D(phi)) + D(-c1 / c * D(phi)) + D(D(p1)))
lin_c = sp.diff(c1, s) - (2 * kap * (D(p1) - c1 / c * kap) * c + kap**2 * c1)
# the shift obeys A_s = w with w fixed by the normal motion: tangential part of the change of the velocity kappa N
w = sp.Function("w")(t, s)
e1 = reduce_s(lin_phi.subs(sp.Derivative(A, s), w), {f: F[f], A: w})
sol = sp.solve(sp.expand(e1), w)
okw = len(sol) == 1; wv = sp.simplify(sol[0]) if okw else 0
e2 = reduce_s(lin_c, {f: F[f], A: wv}); r = sp.simplify(e2); ok = okw and r == 0; bad += not ok
print("ok  " if ok else "FAIL", f"C6 the linearized pair closes on f_s = D D f - kappa^2 f with one shift, A_s = {wv}" + ("" if ok else f": residual {str(r)[:160]}"))
XX = {X: kap * sh, T: kap * ch}; geo = {sp.Derivative(X, t): c * ch, sp.Derivative(T, t): c * sh}


def jac(g, name):
    e = sp.diff(g, s) - D(D(g)) + kap**2 * g
    for _ in range(3): e = reduce_s(e.xreplace(geo).doit(), XX).xreplace(geo).doit()
    e = e.subs({sp.Derivative(X, (t, 2)): sp.diff(c * ch, t), sp.Derivative(T, (t, 2)): sp.diff(c * sh, t)})
    check("C6 f = " + name, e)


jac(sp.exp(phi), "e^phi (translation)"); jac(sp.exp(-phi), "e^-phi (translation)"); jac(kap, "kappa (shift of s)")
jac(X * sh - T * ch + (0 if MUT == "scale" else 2) * s * kap, "X sinh phi - T cosh phi + 2 s kappa (scale)"); jac(T * sh - X * ch, "T sinh phi - X cosh phi (boost)")


def zero(name, ok):
    global bad
    bad += not ok; print("ok  " if ok else "FAIL", name)


def limit():
    """C7, for ds^2 = -c^2 b dt^2 + b dr^2 + r^2 dOmega_n, b = 1 + B/n and G_ab = 2n (d_a u d_b u - g_ab (d u)^2/2), u = phi/sqrt(2n)"""
    r, n, e, z = sp.symbols("r n e s", positive=True)
    P, C, B = (sp.Function(g)(t, z) for g in ("P", "C", "B"))
    b, u = 1 + B / n, P / (2 * n)**sp.Rational(1, 3 if MUT == "limit" else 2)
    a, N = sp.sqrt(b), C * sp.sqrt(b)
    dr = lambda g: sp.diff(g, r) + sp.diff(g, z) * r / n
    lim = lambda g: sp.simplify(sp.limit(sp.simplify(g.subs(r, sp.sqrt(2 * n * z))).subs(n, 1 / e), e, 0))
    box = (-sp.diff(a / N * sp.diff(u, t), t) + dr(r**n * N / a * dr(u)) / r**n) / (N * a)
    src = n * (sp.diff(u, t)**2 / N**2 + dr(u)**2 / b)
    gtt = n / r**2 * ((n - 1) / 2 * (1 - 1 / b) + r * dr(b) / (2 * b**2)) - src
    grr = n / r**2 * (r * dr(N) / (N * b) - (n - 1) / 2 * (1 - 1 / b)) - src
    dl = lambda g: sp.diff(g, t) / C
    zero("C7 wave equation: phi_s = D D phi", sp.simplify(lim(box * sp.sqrt(2 * n)) - sp.diff(P, z) + dl(dl(P))) == 0)
    zero("C7 G_tt + G_rr: c_s = kappa^2 c", sp.simplify(lim(gtt + grr) - sp.diff(C, z) / C + dl(P)**2) == 0)
    zero("C7 G_tt: B = 2 s kappa^2", sp.simplify(lim(gtt) - B / (4 * z) + dl(P)**2 / 2) == 0)


def oscillaton():
    """C8 at one point to 30 digits: the fields solve the flow, sin(w T) = x sin(w X) with x = K e^(-w^2 s) moves by its curvature, and
    kappa^2 is the same function of the rapidity for both"""
    w, K, z, h = sp.symbols("w K s h", positive=True)
    x = K * sp.exp(-w**2 * z); P = sp.atanh(x * sp.sin(w * h)); C = sp.sqrt((1 - x**2) / (1 - x**2 * sp.sin(w * h)**2))
    dl = lambda g: sp.diff(g, h) / C
    vanishes = lambda g: abs(sp.N(g.subs({w: sp.Rational(7, 5), K: sp.Rational(3, 5), z: sp.Rational(1, 7), h: sp.Rational(2, 3)}), 40)) < 1e-30
    k2 = lambda th2: w**2 * (x**2 - th2) / ((1 - th2) * (1 - x**2))
    zero("C8 oscillaton: phi_s = D D phi and c_s = kappa^2 c", vanishes(sp.diff(P, z) - dl(dl(P))) and vanishes(sp.diff(C, z) - C * dl(P)**2))
    zero("C8 oscillaton: kappa^2 = w^2 (x^2 cosh^2 phi - sinh^2 phi)/(1 - x^2)", vanishes(dl(P)**2 - k2(sp.tanh(P)**2)))
    y = sp.asin(x * sp.sin(w * h)) / w; y1, y2 = sp.diff(y, h), sp.diff(y, h, 2)          # T over X = h
    zero("C8 curve sin(w T) = x sin(w X): T_s = T_XX/(1 - T_X^2)", vanishes(sp.diff(y, z) - y2 / (1 + (1 if MUT == "graph" else -1) * y1**2)))
    zero("C8 curve: the same kappa^2 of the rapidity", vanishes(y2**2 / (1 - y1**2)**3 - k2(y1**2)))


limit(); oscillaton()
print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
