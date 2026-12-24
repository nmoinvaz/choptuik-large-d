#!/usr/bin/env python3
"""einstein_check.py: a second derivation, sharing no code with spacetime_check.py, that a solution (Y, Z, E, c, omega) of proof/A_all.md section 1 solves
every Einstein-scalar equation of ds^2 = -c^2 b dt^2 + b dr^2 + r^2 dOmega_n^2 (#361, proof/A_all_spacetime_review.md 1).

The equations are used in Ricci form, R_ab = 2n d_a phi d_b phi and box phi = 0, equivalent to G_ab = 2n (d_a phi d_b phi - g_ab (d phi)^2/2) for n >= 1.

  1  Christoffel symbols and Ricci tensor from their definitions at n = 2, 3, 4, 5, generic b(t, r), c(t, r): every off-diagonal angular component is 0,
     and each component is the stated affine function of n (n = 2, 3 fix it, n = 4, 5 test it; a warped product's Ricci tensor is affine in n)
  2  the fields of A_all.md in it, symbolic n: d_t phi_r = d_r phi_t, box phi = 0, R_thth = 0, and R_tr - 2n phi_t phi_r = (n/(2 b r)) K with K the momentum defect
  3  T(u^((n-1)/2) c K) = 0 by the four equations, T = u d_u; with K analytic at u = 0 and n > 1, K = 0
  4  with K = 0 (d_theta E eliminated by it): R_tt, R_rr
  5  a numerical solution at finite n (Y and omega of a conv.py state; E, c, Z formed here) put into 1's formulas for u in [0, rho], through the past cone,
     every component, K included (it is not imposed); then the past cone as the periodic orbit of omega x' = x - c

    einstein_check.py [--only=1,2,3,4] [--mutate=kinetic|sign|energy|angular|power]
    einstein_check.py --only=5 --state=STATE.npz [--rho=0.036] [--tol=1e-6] [--mutate=omega|kinetic]
exit 1 when a check fails"""
import sys

import sympy as sp

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
mutate, only = kw.get("mutate"), set(kw.get("only", "1,2,3,4").split(","))
assert mutate in (None, "kinetic", "sign", "energy", "angular", "power", "omega")
bad = 0


def check(name, ok, note=""):
    global bad
    bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] {name}{note}", flush=True)


t, r = sp.symbols("t r", real=True)
N = sp.Symbol("n", positive=True)


def ricci(n):
    """Ricci tensor from the definition, coordinates t, r, a_1..a_n"""
    b, c = sp.Function("b")(t, r), sp.Function("c")(t, r)
    ang = sp.symbols(f"a1:{n + 1}")
    X = [t, r, *ang]
    s = [sp.prod([sp.sin(ang[i]) ** 2 for i in range(k)]) for k in range(n)]
    g = [-c ** 2 * b, b, *[r ** 2 * q for q in s]]
    d = n + 2
    Gam = [[[0] * d for _ in range(d)] for _ in range(d)]          # diagonal metric: Gamma^a_bc = (d_b g_ac + d_c g_ab - d_a g_bc)/(2 g_aa)
    for a in range(d):
        for p in range(d):
            for q in range(d):
                v = (sp.diff(g[a], X[p]) if a == q else 0) + (sp.diff(g[a], X[q]) if a == p else 0) - (sp.diff(g[p], X[a]) if p == q else 0)
                Gam[a][p][q] = sp.simplify(v / (2 * g[a])) if v != 0 else sp.Integer(0)
    R = sp.zeros(d, d)
    for p in range(d):
        for q in range(p, d):
            v = sum(sp.diff(Gam[a][p][q], X[a]) for a in range(d)) - sum(sp.diff(Gam[a][p][a], X[q]) for a in range(d))
            v += sum(Gam[a][a][e] * Gam[e][p][q] - Gam[a][q][e] * Gam[e][p][a] for a in range(d) for e in range(d))
            R[p, q] = R[q, p] = sp.simplify(v)
    return b, c, R, s


def closed(n, b, c):
    """R_tt, R_tr, R_rr and R_thth / ghat_thth as affine functions of n"""
    al2 = c ** 2 * b; al = c * sp.sqrt(b); a = sp.sqrt(b)
    Dt = lambda f: sp.diff(f, t) / al
    Dr = lambda f: sp.diff(f, r) / a
    box2a = Dr(Dr(al)) / al - Dt(Dt(a)) / a                        # minus half the 2D scalar curvature
    k = 1 if mutate != "angular" else 2
    return dict(tt=al2 * (box2a + n / (r * b) * sp.diff(al, r) / al), rr=-b * (box2a - n / (r * b) * sp.diff(a, r) / a), tr=n / r * sp.diff(a, t) / a,
                th=k * (n - 1) * (1 - 1 / b) - r / b * (sp.diff(al, r) / al - sp.diff(a, r) / a))


def fields(Yc, w, e, rho):
    """E, c, Z as coefficient arrays [j, mu] of (u/rho)^j e^(i mu theta) from those of Y: E's and c's equations and the second equation, order by order"""
    import numpy as np
    Jn, W = Yc.shape; L = W // 2; mu = np.arange(-L, L + 1); e1 = e / (1 - e); E, c, Z, P = (np.zeros((Jn + 1, W), complex) for _ in range(4)); c[0, L] = 1
    mul = lambda a, b: np.convolve(a, b)[L:-L] if L else a * b
    cv = lambda A, B, j: sum((mul(A[i], B[j - i]) for i in range(j + 1)), np.zeros(W, complex))
    ee = 0.0 if mutate == "kinetic" else e
    for j in range(Jn):
        P[j] = cv(Yc, Yc, j) / 2 + (ee * rho * cv(Z, Z, j - 1) / 2 if j else 0)
        E[j] = (P[j] + (e1 * rho * cv(E, P - E, j - 1) if j else 0)) / (1 + e1 * (2 * j + 2))
        c[j + 1] = rho * cv(c, E, j) / (2 * (j + 1))
        if j + 1 < Jn: Z[j] = 2 * (j + 1) / (2 * j + 2 + 1j * mu * w) * cv(c, Yc, j + 1) / rho
    return E[:Jn], c[:Jn], Z[:Jn], mu


def part5():
    import numpy as np
    import conv
    s, x = conv.load(kw["state"]); n = 1 / s.e; e = s.e; e1 = e / (1 - e); rho = float(kw.get("rho", 37 / 1024)); tol = float(kw.get("tol", 1e-6)); Dc, w = s.unpack(x)
    Yc = Dc[:s.J + 1, :-1] * ((rho / s.rho) ** np.arange(s.J + 1))[:, None]; pad = 40; Yc = np.pad(Yc, ((0, 0), (pad, pad))); Ec, cc, Zc, mu = fields(Yc, w, e, rho)
    w = w * (1 + 1e-3) if mutate == "omega" else w
    tg = np.linspace(0, 2 * np.pi, 48, endpoint=False); ug = np.linspace(0, rho, 61)[1:]; Jn = len(Yc); jj = np.arange(Jn)[:, None]; F = np.exp(1j * np.outer(mu, tg)); V = (ug[:, None] / rho) ** np.arange(Jn)[None]
    ev = lambda C, a=0, k=0: (V @ (C * jj ** a * (1j * mu[None]) ** k) @ F).real
    U = ug[:, None]; X = np.sqrt(n * U); Eu = rho * np.vstack([np.zeros((1, len(mu))), Ec[:-1]]) * e1; Eu[0, len(mu) // 2] += 1      # b = 1 + e1 u E
    f = lambda C: dict(v=ev(C), r=2 * ev(C, 1) / X, rr=(4 * ev(C, 2) - 2 * ev(C, 1)) / X ** 2, t=2 * ev(C, 1) + w * ev(C, 0, 1), tt=4 * ev(C, 2) + 4 * w * ev(C, 1, 1) + w * w * ev(C, 0, 2) + 2 * ev(C, 1) + w * ev(C, 0, 1))
    b, c = f(Eu), f(cc); B, C = b["v"], c["v"]; ar, at = b["r"] / (2 * B), b["t"] / (2 * B); lr = c["r"] / C + ar; lt = c["t"] / C + at; al2 = C * C * B
    lrr = c["rr"] / C - (c["r"] / C) ** 2 + b["rr"] / (2 * B) - b["r"] ** 2 / (2 * B * B) + lr ** 2; att = b["tt"] / (2 * B) - at ** 2; bx = lrr / B - lr * ar / B - att / al2 + at * lt / al2
    y, z = ev(Yc), ev(Zc); pr, pt = np.sqrt(U) * z / (2 * n), C * y / (2 * np.sqrt(n)); cY = conv2(cc, Yc)
    res = dict(R_tt=(al2 * (bx + n / (X * B) * lr) - 2 * n * pt ** 2, 2 * n * pt ** 2), R_rr=(-B * (bx - n / (X * B) * ar) - 2 * n * pr ** 2, 2 * n * pt ** 2), R_tr=(n / X * at - 2 * n * pt * pr, 2 * n * pt * pr),
               R_thth=((n - 1) * (1 - 1 / B) - X / B * (lr - ar), (n - 1) * (1 - 1 / B)))
    # box phi: c b box phi = d_r(r^n c phi_r)/r^n - d_t(phi_t/c); phi_r = sqrt(u) Z/(2n), phi_t/c = Y/(2 sqrt n), both times (-t)^-1
    cZ = conv2(cc, Zc); res["box"] = ((np.sqrt(U) * (2 * ev(cZ, 1) + ev(cZ) * (1 + n)) / (2 * n) / X) - (2 * ev(Yc, 1) + w * ev(Yc, 0, 1) + y) / (2 * np.sqrt(n)), y / (2 * np.sqrt(n)))
    # d_t phi_r - d_r phi_t
    res["phi_tr"] = (np.sqrt(U) * (2 * ev(Zc, 1) + 2 * z + w * ev(Zc, 0, 1)) / (2 * n) - 2 * ev(cY, 1) / X / (2 * np.sqrt(n)), y / (2 * np.sqrt(n)))
    print(f"5. D = {n + 2:.6g}: {s.M} harmonics, {s.J} powers, Delta {2 * np.pi / w:.12f}; u up to rho = {rho:.5f}, {len(ug)} x {len(tg)} points")
    for k, (v, z0) in res.items(): q = np.abs(v).max() / np.abs(z0).max(); check(f"{k}: largest residual over the largest term {q:.1e}", q < tol)
    cone(np, cc, Ec, mu, w, e, rho, n, ev)


def conv2(A, B):
    import numpy as np
    from scipy.signal import fftconvolve
    L = A.shape[1] // 2; return fftconvolve(A, B)[:len(A), L:-L]


def cone(np, cc, Ec, mu, w, e, rho, n, ev):
    """the periodic orbit of w x' = x - c(e x^2, theta), backward RK4 (it attracts there), and the largest c_x on the strip that holds every periodic orbit"""
    v = lambda C, u, t: float(((u / rho) ** np.arange(len(C)) @ C @ np.exp(1j * mu * t)).real); m = 400; h = 2 * np.pi / m
    f = lambda X, t: (X - v(cc, e * X * X, t)) / w; X = 1.0; orbit = []
    for k in range(16 * m):
        t = -k * h
        if k >= 15 * m: orbit.append((t, X))
        k1 = f(X, t); k2 = f(X - h * k1 / 2, t - h / 2); k3 = f(X - h * k2 / 2, t - h / 2); k4 = f(X - h * k3, t - h); X -= h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    xs = np.array([q[1] for q in orbit]); uh = e * xs ** 2; cmax = ev(cc).max(); cs = [v(cc, e * a * a, t) for t, a in orbit[::4]]
    cx = np.array([v(cc, e * a * a, t) * e * a * v(Ec, e * a * a, t) for t, a in orbit[::4]]); up = e * cmax ** 2
    tt = np.linspace(0, 2 * np.pi, 97); strip = max(v(cc, u, t) * v(Ec, u, t) * np.sqrt(e * u) for u in np.linspace(e, min(up, rho), 25) for t in tt)
    print(f"  past cone: u_h in [{uh.min():.6f}, {uh.max():.6f}], x_h in [{xs.min():.6f}, {xs.max():.6f}], mean {xs.mean():.6f}; e c^2 on it in [{e * min(cs) ** 2:.6f}, {e * max(cs) ** 2:.6f}], largest |u_h - e c^2| {np.abs(uh[::4] - e * np.array(cs) ** 2).max():.1e}")
    print(f"  mean of 1 - c_x on it (the rate at which rays leave it, the solver's gauge rate lam_g of notes/MODE_COUNT.md) {1 - cx.mean():.6f}; c_max(rho) {cmax:.5f}, e c_max^2 {up:.5f} against rho {rho:.5f}; largest c_x on 1 <= x <= c_max {strip:.4f}")
    check("the orbit closes after one period", abs(xs[0] - X) < 1e-8); check("e c_max^2 < rho", up < rho); check("c_x < 1 on the strip", strip < 1)


if "1" in only:
    print("1. Ricci tensor from the Christoffel symbols, n = 2, 3, 4, 5")
    got = {}
    for n in (2, 3, 4, 5):
        b, c, R, s = ricci(n)
        off = [R[i, j] for i in range(n + 2) for j in range(i + 1, n + 2) if (i, j) != (0, 1)]
        check(f"n = {n}: every other off-diagonal component is 0", all(v == 0 for v in off))
        check(f"n = {n}: R_(a_k a_k)/s_k is the same for all k", all(sp.simplify(R[2 + k, 2 + k] / s[k] - R[2, 2]) == 0 for k in range(n)))
        got[n] = dict(tt=R[0, 0], rr=R[1, 1], tr=R[0, 1], th=R[2, 2])
        f = closed(n, b, c)
        for k in ("tt", "tr", "rr", "th"):
            check(f"n = {n}: R_{k} = closed formula", sp.simplify(got[n][k] - f[k]) == 0)
    for k in ("tt", "tr", "rr", "th"):
        aff = lambda n: got[2][k] + (n - 2) * (got[3][k] - got[2][k])
        check(f"R_{k} affine in n: n = 4, 5 from n = 2, 3", all(sp.simplify(got[n][k] - aff(n)) == 0 for n in (4, 5)))

# ---------------------------------------------------------------------------------------------------- the fields, coordinates (u, theta)
u, w = sp.symbols("u omega", positive=True)
th = sp.Symbol("theta", real=True)
e, e1 = 1 / N, 1 / (N - 1)
Y, Z, E, c = (sp.Function(k)(u, th) for k in "YZEc")
Tu = lambda f: u * sp.diff(f, u)


def rules():
    """T of Y, Z, E, c from A_all.md section 1 (checked against the four equations as printed there)"""
    y, z, q = sp.symbols("TY TZ TE")
    P = (Y ** 2 + e * u * Z ** 2) / 2
    k = 1 if mutate != "kinetic" else 2
    if mutate == "energy": P = (Y ** 2 + 2 * e * u * Z ** 2) / 2
    Tc = c * u * E / 2
    eq = [2 * y + Y + w * sp.diff(Y, th) - (c * Z + k * e * (2 * (Tc * Z + c * z) + c * Z)),
          u * (2 * z + 2 * Z + w * sp.diff(Z, th)) - 2 * (Tc * Y + c * y),
          E + e1 * (2 * q + 2 * E) - P - e1 * u * E * (P - E)]
    s = sp.solve(eq, [y, z, q], dict=True)[0]
    return {Y: s[y] / u, Z: s[z] / u, E: s[q] / u, c: Tc / u}


RU = rules() if only & {"2", "3", "4"} else None


def onshell(x, extra=None):
    """eliminate every u-derivative (and with extra = {E: E_theta expression, c: c_theta expression} those theta-derivatives), highest orders first"""
    for _ in range(12):
        ds = [d for d in x.atoms(sp.Derivative) if u in dict(d.variable_count)]
        if not ds and extra: ds = [d for d in x.atoms(sp.Derivative) if d.expr in extra]
        if not ds: return sp.together(x)
        rep = {}
        for d in ds:
            v = dict(d.variable_count); ku, kt = v.get(u, 0), v.get(th, 0)
            if ku: q = sp.diff(RU[d.expr], u, ku - 1) if ku > 1 else RU[d.expr]; q = sp.diff(q, th, kt) if kt else q
            else: q = sp.diff(extra[d.expr], th, kt - 1) if kt > 1 else extra[d.expr]
            rep[d] = q
        x = x.xreplace(rep)
    raise RuntimeError("derivatives remain")


zero = lambda x: sp.simplify(sp.numer(sp.together(x))) == 0
# spacetime derivatives of f(u, theta), u = r^2/(n t^2), theta = -omega ln(-t), at t = -1, r = sqrt(n u), after a factor (-t)^k f: d_t -> with (-t) = 1
rr = sp.sqrt(N * u)


def dt(f, k=0): return 2 * Tu(f) + w * sp.diff(f, th) - k * f       # d_t[(-t)^k f] = (-t)^(k-1) (2 T f + omega f_theta - k f)
def dr(f): return 2 * Tu(f) / rr                                      # d_r[(-t)^k f] = (-t)^(k-1) 2 T f / x


b = 1 + e1 * u * E
sg = 1 if mutate != "sign" else -1
phr, pht = sp.sqrt(u) * Z / (2 * N), sg * c * Y / (2 * sp.sqrt(N))    # both of weight (-t)^-1
K = (w * sp.diff(b, th) + 2 * Tu(b)) - 4 * b * rr * pht * phr         # R_tr - 2n phi_t phi_r = n/(2 r b) K
if "2" in only:
    print("2. the fields of A_all.md, symbolic n")
    check("d_t phi_r = d_r phi_t", zero(onshell(dt(phr, -1) - dr(pht))))
    box = dr(rr ** N * c * phr) / rr ** N - dt(pht / c, -1)          # (alpha a r^n)^-1 [d_r(alpha r^n phi_r/a) - d_t(a r^n phi_t/alpha)], times c b
    check("box phi = 0", zero(onshell(sp.simplify(box))))
    lnc = dr(c) / c
    rth = (N - 1) * (1 - 1 / b) - rr / b * lnc
    check("R_thth = 0", zero(onshell(rth)))
    rtr = N / rr * dt(b) / (2 * b) - 2 * N * pht * phr
    check("R_tr - 2n phi_t phi_r = n K/(2 r b)", zero(onshell(rtr - N * K / (2 * rr * b))))
if "3" in only:
    print("3. the momentum defect K")
    pw = (N - 1) / 2 if mutate != "power" else N / 2
    k = K / b
    check("T K' + ((n-1)/2 + T c/c) K' = 0 with K' = K/b, that is T(u^((n-1)/2) c K') = 0", zero(onshell(Tu(k) + (pw + Tu(c) / c) * k)))
if "4" in only:
    print("4. R_tt and R_rr with K = 0")
    # K = 0 gives E_theta. c_theta: d_theta of 2 T c = c u E gives T(ln c)_theta = u E_theta/2, so c_theta is not local; it must drop out
    Et = sp.solve(sp.Eq(onshell(K), 0), sp.diff(E, th))[0]
    a_, al = sp.sqrt(b), c * sp.sqrt(b)
    att = lambda f: dt(f, -1)                                         # second t-derivative after dt (weight -1)
    Dt1 = dt(a_) / al                                                 # weight -1
    dDt = att(Dt1) / al
    Dr1 = dr(al) / a_
    dDr = dr(Dr1) / a_
    box2a = dDr / al - dDt / a_
    Rtt = al ** 2 * (box2a + N / (rr * b) * dr(al) / al) - 2 * N * pht ** 2
    Rrr = -b * (box2a - N / (rr * b) * dr(a_) / a_) - 2 * N * phr ** 2
    x1, x2 = onshell(Rtt, {E: Et}), onshell(Rrr, {E: Et})
    # numbers for the free data (Y, Z, their theta-derivatives, E, c, c_theta, n, omega) decide a rational identity: 6 random rational points, exact arithmetic
    import random
    random.seed(361)

    def at_random(x):
        out = []
        for _ in range(6):
            sub = {d: sp.Rational(random.randint(-40, 40), 17) for d in x.atoms(sp.Derivative)}
            y = x.xreplace(sub)
            y = y.xreplace({Y: sp.Rational(random.randint(1, 40), 13), Z: sp.Rational(random.randint(1, 40), 11), E: sp.Rational(random.randint(1, 40), 7), c: sp.Rational(3 * random.randint(8, 30) + 1, 19)})
            q = sp.Rational(random.randint(2, 9), 1)              # sqrt(n u) = 3 q/k is never c, where the equations are singular
            y = y.xreplace({N: q ** 2 * 3, u: sp.Rational(3, random.randint(2, 9) ** 2), w: sp.Rational(random.randint(2, 40), 9)})
            out.append(sp.nsimplify(sp.simplify(y)))
        return out
    for nm, x in (("R_tt = 2n phi_t^2", x1), ("R_rr = 2n phi_r^2", x2)):
        v = at_random(x)
        check(nm + " (6 random rational points of the jet space, exact)", all(q == 0 for q in v), "" if all(q == 0 for q in v) else f"   {v[:2]}")
if "5" in only:
    part5()
print("all ok" if not bad else f"{bad} checks failed")
sys.exit(1 if bad else 0)
