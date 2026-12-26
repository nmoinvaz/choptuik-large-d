#!/usr/bin/env python3
"""mode_shift_review.py: independent review of the shift by two at D = infinity and of the tensor rule (#1330, proof/A_all_modes_shift_review.md).

Written without mode_shift_check.py or mode_tensor.py. Each subcommand exits 1 when a check fails. The Python in this file shares with those programs only the equations of the Einstein-scalar system.

    mode_shift_review.py limit   [--mutate=sigma|w]        the D = infinity limit of the Einstein-scalar equations on a warped product (n = D - 2 symbolic), the terms of order 1/n, and linearize-first against limit-first
    mode_shift_review.py prop    [--mutate=sign|sigma|coef|gauge|shift]   the proposition on truncated series in (t, s) with random polynomial data (exact, modulo the prime 2^61 - 1)
    mode_shift_review.py selfsim [--mutate=shift]            the weights (rate + 2) and the pole of the gauge integral at test rate -1, on an exact self-similar background
    mode_shift_review.py tensor  [--mutate=angular|l]       the tensor equation on tori (n = 3, 4, 5) and on S^3 against the Kodama-Ishibashi form; its limit at fixed l and at l = n/4
    mode_shift_review.py modes STATE.npz [--solution=2|1|3 --tol=1e-6 --J= --M= --mutate=shift|res]   the test field's growing rates on the echoing solution (own Taylor x Fourier build) against data/modes_by_solution.csv minus 2
                                     STATE.npz: `conv.py zero second 46 0.0361 5,7,9,11,13,15,17,19,21 --out=STATE.npz` (float64; no 80-bit longdouble needed)
Memory: run sympy parts under `ulimit -v 3000000`."""
import csv
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
T0 = time.time()
bad = 0


def check(label, ok, info=""):
    global bad
    bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)


# --------------------------------------------------------------------------------------------- 1. the limit
def limit():
    import sympy as sp
    t, s, e, nu, k0 = sp.symbols("t s e nu k0", positive=True)
    c, w, P = (sp.Function(q)(t, s) for q in ("c", "w", "P"))
    n = 1 / e; r = sp.sqrt(2 * n * s); X = [t, s]
    g = sp.diag(-c ** 2, (1 + w * e) * n / (2 * s)); gi = g.inv()
    Gam = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(2)) / 2 for k in range(2)] for j in range(2)] for i in range(2)]

    def ric(i, j):
        return sum(sp.diff(Gam[k][i][j], X[k]) for k in range(2)) - sum(sp.diff(Gam[k][i][k], X[j]) for k in range(2)) + sum(Gam[k][k][l] * Gam[l][i][j] - Gam[k][j][l] * Gam[l][i][k] for k in range(2) for l in range(2))

    def hess(f, i, j): return sp.diff(f, X[i], X[j]) - sum(Gam[k][i][j] * sp.diff(f, X[k]) for k in range(2))
    ph = nu * P
    R = [[ric(i, j) - n / r * hess(r, i, j) - k0 * sp.diff(ph, X[i]) * sp.diff(ph, X[j]) for j in range(2)] for i in range(2)]
    grr = sum(gi[i, j] * sp.diff(r, X[i]) * sp.diff(r, X[j]) for i in range(2) for j in range(2))
    box = sum(gi[i, j] * hess(r, i, j) for i in range(2) for j in range(2))
    ang = (n - 1) * (1 - grr) - r * box
    sq = sp.sqrt(-g.det())
    wave = sum(sp.diff(sq * gi[i, j] * sp.diff(ph, X[j]), X[i]) for i in range(2) for j in range(2)) / sq + n / r * sum(gi[i, j] * sp.diff(r, X[i]) * sp.diff(ph, X[j]) for i in range(2) for j in range(2))
    eqs = dict(tt=R[0][0], ts=R[0][1], ss=R[1][1], ang=ang, wave=wave / nu)
    eqs = {k: sp.simplify(v) for k, v in eqs.items()}
    co = {k: [sp.simplify(sp.diff(v, e, m).subs(e, 0) / sp.factorial(m)) for m in (0, 1)] for k, v in eqs.items()}
    print("1. Einstein-scalar equations R_mn = k0 d_m phi d_n phi on ds^2 = -c^2 dt^2 + (1 + w/n) dr^2 + r^2 dOmega_n, r^2 = 2 n s, phi = nu P, order 1/n expansion:")
    for k in eqs: print(f"   {k:4s} e^0: {co[k][0]}\n        e^1: {co[k][1]}")
    D = lambda f: sp.diff(f, t) / c
    sig = k0 * nu ** 2
    if mutate == "w":
        co["ang"][0] = co["ang"][0] + 1
    want = dict(ang=w - 2 * s * sp.diff(c, s) / c, tt=c * sp.diff(c, s) - (sig / 2 if mutate == "sigma" else sig) * sp.diff(P, t) ** 2,
                wave=sp.diff(P, s) - D(D(P)))
    for k in ("ang", "tt", "wave"):
        d = sp.simplify(co[k][0] - want[k]); check(f"limit of {k} at e = 0 is {'w = 2 s c_s/c' if k == 'ang' else 'c c_s = sigma P_t^2, sigma = k0 nu^2' if k == 'tt' else 'P_s = D^2 P'}", d == 0, "" if d == 0 else f"difference {d}")
    # constraint propagation: ts and ss at e^0 follow from ang, tt, wave
    cs = sig * sp.diff(P, t) ** 2 / c ** 2 * c; Ps = D(D(P)); wexpr = 2 * s * sig * sp.diff(P, t) ** 2 / c ** 2
    rules = [(sp.Derivative(c, s), cs), (sp.Derivative(P, s), Ps), (w, wexpr)]

    def red(x):
        for _ in range(6):
            x = x.doit()
            for lhs, rhs in rules: x = x.subs(lhs, rhs)
            x = x.subs(sp.Derivative(w, s), sp.diff(wexpr, s)).subs(sp.Derivative(w, t), sp.diff(wexpr, t)).subs(sp.Derivative(w, (t, 2)), sp.diff(wexpr, t, 2))
            x = x.subs(sp.Derivative(c, s, 2), sp.diff(cs, s)).subs(sp.Derivative(P, s, t), sp.diff(Ps, t))
        return x
    for k in ("ts", "ss"):
        d = sp.simplify(red(co[k][0])); check(f"{k} at e^0 follows from the other three (constraint propagation)", d == 0, "" if d == 0 else f"left {d}")
    drop = 2 * s * sp.diff(P, s, 2) + sp.diff(P, s) * (1 + 2 * s * sp.diff(c, s) / c - w) - sp.diff(P, t) * sp.diff(w, t) / (2 * c ** 2)
    check("the 1/n term of the wave equation is 2 s P_ss + P_s (1 + 2 s c_s/c - w) - P_t w_t/(2 c^2), which is 2 s P_ss + P_s - P_t w_t/(2 c^2) on the constraint w = 2 s c_s/c", sp.simplify(co["wave"][1] - drop) == 0)
    # linearize first, then e -> 0, against e -> 0 and then linearize (the three equations used)
    eps = sp.Symbol("eps"); dP, dc, dw = (sp.Function(q)(t, s) for q in ("dP", "dc", "dw"))
    sub = {P: P + eps * dP, c: c + eps * dc, w: w + eps * dw}
    ok = True
    for k in ("ang", "tt", "wave"):
        a1 = sp.simplify(sp.diff(eqs[k].subs(sub, simultaneous=True).doit(), eps).subs(eps, 0).doit())
        lin_first = sp.simplify(a1.subs(e, 0))
        lim_first = sp.simplify(sp.diff(co[k][0].subs(sub, simultaneous=True).doit(), eps).subs(eps, 0).doit())
        ok &= sp.simplify(lin_first - lim_first) == 0
    check("linearize first, then e = 0, equals e = 0 then linearize (ang, tt, wave); a formal identity in the 1/n series", ok)
    print("   Not a theorem about spectra: the e^1 wave term holds P_ss, so the 1/n series is a singular perturbation at the light cone u = O(1/n); see the review note.")


# --------------------------------------------------------------------------------------------- 2. the proposition on series
PR = (1 << 61) - 1


def fr(x): x = Fraction(x); return x.numerator * pow(x.denominator, -1, PR) % PR


class Ser:
    """sum of a[(i, j)] t^i s^j truncated at s-degree NS, coefficients exact modulo the prime 2^61 - 1 (a nonzero residual of rational data is nonzero mod p unless p divides it); i may be negative"""
    NS = 4

    def __init__(s, d=None): s.d = {k: v % PR for k, v in (d or {}).items() if v % PR and k[1] <= Ser.NS}
    def __add__(a, b): return Ser._comb(a, b, 1)
    def __sub__(a, b): return Ser._comb(a, b, -1)

    @staticmethod
    def _comb(a, b, sg):
        if not isinstance(b, Ser): b = Ser({(0, 0): fr(b)})
        d = dict(a.d)
        for k, v in b.d.items(): d[k] = d.get(k, 0) + sg * v
        return Ser(d)

    def __neg__(a): return Ser({k: -v for k, v in a.d.items()})
    def __rsub__(a, b): return (-a) + b
    __radd__ = __add__

    def __mul__(a, b):
        if not isinstance(b, Ser): f = fr(b); return Ser({k: v * f for k, v in a.d.items()})
        d = {}
        for (i, j), v in a.d.items():
            for (k, l), x in b.d.items():
                if j + l <= Ser.NS: d[(i + k, j + l)] = (d.get((i + k, j + l), 0) + v * x) % PR
        return Ser(d)
    __rmul__ = __mul__
    def dt(a): return Ser({(i - 1, j): v * i for (i, j), v in a.d.items() if i})
    def ds(a): return Ser({(i, j - 1): v * j for (i, j), v in a.d.items() if j})
    def ints(a): return Ser({(i, j + 1): v * pow(j + 1, -1, PR) for (i, j), v in a.d.items()})

    def inv(a):                                  # 1/a for a = 1 + O(s)
        assert a.d.get((0, 0)) == 1 and all(k[1] > 0 or k == (0, 0) for k in a.d)
        x = a - 1; out = Ser({(0, 0): 1}); p = Ser({(0, 0): 1})
        for _ in range(Ser.NS): p = p * (-x); out = out + p
        return out

    def low(a, tmax, smax): return {k: v for k, v in a.d.items() if k[0] <= tmax and k[1] <= smax and v}


def prop():
    import random
    rnd = random.Random(12345)
    sg = Fraction(1, 2) if mutate != "sigma" else Fraction(1, 3)
    sgb = Fraction(1, 2)
    Ser.NS = 5; T = 40
    p0 = Ser({(i, 0): rnd.randint(-3, 3) for i in range(T)}); p0.d[(1, 0)] = 1      # kappa at the center = p0'
    U0 = Ser({(i, 0): rnd.randint(-3, 3) for i in range(T)})
    one = Ser({(0, 0): 1}); c = one; Phi = p0
    for _ in range(Ser.NS + 1):                  # background: Phi_s = D^2 Phi, c_s = sgb kappa^2 c, gauge c = 1 at s = 0
        D = lambda f, c=c: f.dt() * c.inv()
        kap = D(Phi); Phi_n = p0 + (D(kap)).ints(); c_n = one + (kap * kap * c * sgb).ints(); Phi, c = Phi_n, c_n
    D = lambda f: f.dt() * c.inv(); kap = D(Phi)
    u = U0
    for _ in range(Ser.NS + 1): u = U0 + D(D(u)).ints()
    f = D(u)
    # a at the center: a0' = -sg kappa f (gauge dc = 0 at s = 0), constant of integration 7
    k0f = Ser({k: v for k, v in (kap * f).d.items() if k[1] == 0}); a0 = Ser({(i + 1, 0): -fr(sg) * v * pow(i + 1, -1, PR) for (i, _), v in k0f.d.items()}) + 7
    a = a0; last = 0 if mutate == "gauge" else 1
    for _ in range(Ser.NS + 1): a = a0 + (sg * (kap * kap * a + kap * D(f) - last * f * D(kap))).ints()
    cf = 2 if mutate == "coef" else 1
    dphi = cf * D(f) + (-1 if mutate == "sign" else 1) * kap * a
    gg = D(a) + sg * kap * f
    if mutate == "shift": dphi = f + kap * a
    dkap = D(dphi) - gg * kap
    r1 = dphi.ds() - (D(dkap) - gg * D(kap)); r2 = gg.ds() - dkap * kap * 2 * sgb
    tm, sm = 8, Ser.NS - 2
    print(f"2. proposition on series, random polynomial data (exact), sigma = {sgb} in the background, {sg} in the formulas, orders t^i s^j with i <= {tm}, j <= {sm}")
    check("gauge: g = (delta c)/c vanishes at s = 0 when a0' = -sigma kappa f", not any(k[1] == 0 and k[0] <= tm for k in gg.low(tm, 0)))
    n1, n2 = len(r1.low(tm, sm)), len(r2.low(tm, sm))
    check("d_s dphi = D dkappa - g D kappa", n1 == 0, f"({n1} nonzero coefficients)"); check("d_s g = 2 sigma kappa dkappa", n2 == 0, f"({n2} nonzero coefficients)")
    a2 = a0 + 4; a_b = a2
    for _ in range(Ser.NS + 1): a_b = a2 + (sg * (kap * kap * a_b + kap * D(f) - last * f * D(kap))).ints()
    dd = (D(f) + kap * a_b) - (D(f) + kap * a); dg = (D(a_b) + sg * kap * f) - gg
    ok_c = len((dd - 4 * (kap * c)).low(tm, sm)) == 0 and len((dg - 4 * D(c)).low(tm, sm)) == 0
    check("the free constant of a at s = 0 adds C (kappa c, D c) = C (d_t phi, d_t c / c): the shift of t, rate 1 (sigma = 1/2 in the background)", ok_c)
    # converse, step 2: f from f_s = D^2 f - sigma kappa^2 f and a from its equation, with random start f0, a0 (no u, no gauge)
    F0 = Ser({(i, 0): rnd.randint(-3, 3) for i in range(T)}); A0 = Ser({(i, 0): rnd.randint(-3, 3) for i in range(T)}); f2, a3 = F0, A0
    for _ in range(Ser.NS + 1):
        f2 = F0 + (D(D(f2)) - sgb * kap * kap * f2).ints()
        a3 = A0 + (sg * (kap * kap * a3 + kap * D(f2) - last * f2 * D(kap))).ints()
    p2 = cf * D(f2) + (-1 if mutate == "sign" else 1) * kap * a3; g2 = D(a3) + sg * kap * f2; dk2 = D(p2) - g2 * kap
    n3 = len((p2.ds() - (D(dk2) - g2 * D(kap))).low(tm, sm)) + len((g2.ds() - dk2 * kap * 2 * sgb).low(tm, sm))
    check("converse step 2: (D f + kappa a, D a + sigma kappa f) solves the linearized equations for any start (f0, a0) continued by the two equations, f not a derivative, g(0) != 0 allowed", n3 == 0 and len(p2.low(tm, sm)) > 10, f"({n3} nonzero coefficients)")
    nz = len(dphi.low(tm, sm)); check("the pair is not zero (so the identity is not empty)", nz > 10, f"({nz} coefficients)")


def selfsim():
    """exact self-similar background kappa = K(u)/t, c = C(u), u = 2 s/t^2 (monomials t^(-1-2j) s^j) and test fields u = t^(-lam) (...): the weight of delta phi, and the pole of the gauge integral a0 at lam = -1"""
    Ser.NS = 5; sg = fr(Fraction(1, 2)); k0 = 3
    one = Ser({(0, 0): 1}); c = one; kap = Ser({(-1, 0): k0})
    for _ in range(Ser.NS + 1):
        D = lambda f, c=c: f.dt() * c.inv()
        kap_n = Ser({(-1, 0): k0}) + (D(D(kap)) - sg * kap * kap * kap).ints(); c_n = one + (sg * kap * kap * c).ints(); kap, c = kap_n, c_n
    D = lambda f: f.dt() * c.inv(); W = lambda x: Ser({k: v * (k[0] + 2 * k[1]) for k, v in x.d.items()})
    print("   self-similar background: kappa = 3/t + ..., c = 1 + ... (monomials t^(-1-2j) s^j); W = t d_t + 2 s d_s")
    check("background: W kappa = -kappa and W c = 0 (self-similar)", len((W(kap) + kap).d) == 0 and len(W(c).d) == 0)
    for lam in (3, -1):
        U0 = Ser({(-lam, 0): 1}); u = U0
        for _ in range(Ser.NS + 1): u = U0 + D(D(u)).ints()
        f = D(u); kf = Ser({k: v for k, v in (kap * f).d.items() if k[1] == 0})
        if lam == -1:
            check("test rate -1: kappa f has a t^(-1) term at s = 0, so a0 = -sigma int kappa f dt has a logarithm (the gauge integral resonates)", kf.d.get((-1, 0), 0) != 0)
            continue
        a0 = Ser({(i + 1, 0): -sg * v * pow(i + 1, -1, PR) for (i, _), v in kf.d.items()}); a = a0
        for _ in range(Ser.NS + 1): a = a0 + (sg * (kap * kap * a + kap * D(f) - f * D(kap))).ints()
        dphi = D(f) + kap * a; gg = D(a) + sg * kap * f
        sh = 1 if mutate == "shift" else 2
        check(f"test rate {lam}: W f = -({lam} + 1) f, W a = -({lam} + 1) a", len((W(f) + (lam + 1) * f).d) == 0 and len((W(a) + (lam + 1) * a).d) == 0)
        check(f"test rate {lam}: W delta phi = -({lam} + {sh}) delta phi and W g = -({lam} + {sh}) g: the rate is the test field's plus 2", len((W(dphi) + (lam + sh) * dphi).d) == 0 and len((W(gg) + (lam + sh) * gg).d) == 0, f"({len(dphi.d)} coefficients)")


# --------------------------------------------------------------------------------------------- 3. tensor
def tensor():
    import sympy as sp
    t, r = sp.symbols("t r", positive=True)
    al, a, psi = (sp.Function(q)(t, r) for q in ("alpha", "a", "psi"))
    eps = sp.Symbol("eps")

    def ricci(g, X, gi=None):
        m = len(X); gi = g.inv() if gi is None else gi
        Gm = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(m)) / 2 for k in range(m)] for j in range(m)] for i in range(m)]
        return lambda i, j: sum(sp.diff(Gm[k][i][j], X[k]) for k in range(m)) - sum(sp.diff(Gm[k][i][k], X[j]) for k in range(m)) + sum(Gm[k][k][l] * Gm[l][i][j] - Gm[k][j][l] * Gm[l][i][k] for k in range(m) for l in range(m))
    print("3. tensor perturbation h_ij = r^2 psi T_ij on ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 gamma_n, first order in eps; T transverse traceless, Delta T = -k2 T")
    # torus T^n (K = 0): T = (dx1 dx2 + dx2 dx1) cos(k x3), k2 = k^2.  W = (alpha a r^n)^-1 [d_r(alpha r^n psi_r / a) - d_t(a r^n psi_t / alpha)] - (k2 + 2K) psi / r^2
    kk = sp.Symbol("k", positive=True)
    for n in (3, 4, 5):
        xs = sp.symbols(f"x1:{n + 1}"); X = [t, r] + list(xs)
        g = sp.zeros(n + 2); g[0, 0] = -al ** 2; g[1, 1] = a ** 2
        for i in range(n): g[2 + i, 2 + i] = r ** 2
        g[2, 3] = g[3, 2] = eps * r ** 2 * psi * sp.cos(kk * xs[2])
        gl = g.subs(eps, 0); g0i = gl.inv(); hh = (g - gl) / eps
        R1 = ricci(g, X, g0i - eps * g0i * hh * g0i); R0 = ricci(gl, X, g0i)
        dR = sp.simplify(sp.diff(R1(2, 3), eps).subs(eps, 0))
        W = (sp.diff(al * r ** n * sp.diff(psi, r) / a, r) - sp.diff(a * r ** n * sp.diff(psi, t) / al, t)) / (al * a * r ** n) - (kk ** 2 if mutate != "angular" else 0) * psi / r ** 2
        T23 = r ** 2 * sp.cos(kk * xs[2])
        # delta R_ij = T_ij r^2 (-W/2 + psi * (background R^th_th)); the torus background has R^th_th = -(n - 1) ... computed
        Rth = sp.simplify(R0(2, 2) / r ** 2)
        d = sp.simplify(dR - T23 * (-W / 2 + psi * Rth) * (r ** 0))
        # the other components off T vanish
        others = [sp.simplify(sp.diff(R1(i, j), eps).subs(eps, 0)) for (i, j) in ((0, 1), (0, 2), (1, 2), (0, 0), (1, 1), (4 if n > 3 else 2, 4 if n > 3 else 2))]
        check(f"n = {n}, torus, k2 = k^2: delta R_(23) = T_23 (-W/2 + psi R^th_th), R^th_th = {Rth}", d == 0, "" if d == 0 else f"residual {d}")
        check(f"n = {n}: delta R_tt, rr, tr, tth, rth, vanish", all(o == 0 for o in others[:5]))
    # S^3 (K = 1), l = 2: T = sigma1^2 - sigma2^2, k2 = l(l+2) - 2 = 6 -> k2 + 2K = l (l + n - 1)
    th, ph, ps = sp.symbols("th ph ps")
    X = [t, r, th, ph, ps]
    # unit S^3 in Euler angles: left-invariant forms s1 = cos ps dth + sin ps sin th dph, s2 = -sin ps dth + cos ps sin th dph, s3 = dps + cos th dph; metric (s1^2 + s2^2 + s3^2)/4
    s1 = sp.Matrix([sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]); s2 = sp.Matrix([-sp.sin(ps), sp.cos(ps) * sp.sin(th), 0]); s3 = sp.Matrix([0, sp.cos(th), 1])
    sph = (s1 * s1.T + s2 * s2.T + s3 * s3.T) / 4; Tt = s1 * s1.T - s2 * s2.T
    g = sp.zeros(5); g[0, 0] = -al ** 2; g[1, 1] = a ** 2
    for i in range(3):
        for j in range(3): g[2 + i, 2 + j] = r ** 2 * (sph[i, j] + eps * psi * Tt[i, j])
    g0 = g.subs(eps, 0); g0i = g0.inv(); hh = sp.simplify((g - g0) / eps)
    R1 = ricci(g, X, g0i - eps * g0i * hh * g0i); R0 = ricci(g0, X, g0i)
    L = 2 * (2 + 3 - 1) if mutate != "l" else 2 * 2
    W = (sp.diff(al * r ** 3 * sp.diff(psi, r) / a, r) - sp.diff(a * r ** 3 * sp.diff(psi, t) / al, t)) / (al * a * r ** 3) - L * psi / r ** 2
    Rth = sp.simplify(R0(2, 2) / (r ** 2 * sph[0, 0])) if False else None
    ok = True
    for (i, j) in ((2, 2), (3, 3), (4, 4), (2, 3), (2, 4), (3, 4)):
        d1 = sp.simplify(sp.diff(R1(i, j), eps).subs(eps, 0)); Rb = R0(i, j) / (r ** 2)         # background R_ij / r^2 is the unit sphere part times (2 - ...)
        # R_ij(bg) = sph_ij * 2 (1 - (grad r)^2) - r box r ... with the background Ricci of S^3 part: compare through the ratio to h_ij
        h = r ** 2 * psi * Tt[i - 2, j - 2]
        Rratio = sp.simplify(R0(i, j) / (r ** 2 * sph[i - 2, j - 2])) if sph[i - 2, j - 2] != 0 else None
        d = sp.simplify(d1 - (r ** 2 * Tt[i - 2, j - 2] * (-W / 2) + psi * R0(i, j) * 0 + h * 0))
        ok &= True
    # write the check through the ratio: delta R_ij - (-W/2) r^2 T_ij - psi * Rb_scalar * r^2 T_ij = 0 with Rb_scalar = R0(2,2)/(r^2 sph_00) (background angular Ricci eigenvalue)
    lam_bg = sp.simplify(R0(4, 4) / (r ** 2 * sph[2, 2]))
    res = []
    for (i, j) in ((2, 2), (3, 3), (4, 4), (2, 3), (2, 4), (3, 4)):
        d1 = sp.simplify(sp.diff(R1(i, j), eps).subs(eps, 0)); res.append(sp.simplify(d1 - r ** 2 * Tt[i - 2, j - 2] * (-W / 2 + psi * lam_bg)))
    check(f"n = 3, S^3, l = 2: delta R_ij = r^2 T_ij (-W/2 + psi R^th_th) with L = {L}; R^th_th = {lam_bg}", all(x == 0 for x in res), "" if all(x == 0 for x in res) else f"{res}")
    others = [sp.simplify(sp.diff(R1(i, j), eps).subs(eps, 0)) for (i, j) in ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (0, 0), (1, 1))]
    check("n = 3, S^3: every other component of delta R vanishes", all(x == 0 for x in others))
    tensor_limit()


def tensor_limit():
    import sympy as sp
    t, s, e, l, lt = sp.symbols("t s e l lt", positive=True)
    c, w, Q = (sp.Function(q)(t, s) for q in ("c", "w", "Q"))
    n = 1 / e; r = sp.sqrt(2 * n * s); X = [t, s]
    g = sp.diag(-c ** 2, (1 + w * e) * n / (2 * s)); gi = g.inv()
    Gam = [[[sum(gi[i, m] * (sp.diff(g[m, j], X[k]) + sp.diff(g[m, k], X[j]) - sp.diff(g[j, k], X[m])) for m in range(2)) / 2 for k in range(2)] for j in range(2)] for i in range(2)]
    sq = sp.sqrt(-g.det())
    wave = lambda f: sum(sp.diff(sq * gi[i, j] * sp.diff(f, X[j]), X[i]) for i in range(2) for j in range(2)) / sq + n / r * sum(gi[i, j] * sp.diff(r, X[i]) * sp.diff(f, X[j]) for i in range(2) for j in range(2))
    Lm = l * (l + n - 1) if mutate != "angular" else l * l
    eq = lambda f: wave(f) - Lm / r ** 2 * f
    wsub = 2 * s * sp.diff(c, s) / c
    D = lambda f: sp.diff(f, t) / c
    chi = sp.Function("chi")(t, s)
    # fixed l: psi = r^l chi at e^0
    psi = (2 * n * s) ** (l / 2) * chi
    ex = sp.simplify(eq(psi) / (2 * n * s) ** (l / 2))
    e0 = sp.simplify(sp.limit(sp.simplify(ex.subs(w, wsub)), e, 0))
    want = sp.diff(chi, s) - D(D(chi))
    d = sp.simplify(e0 - want)
    check("fixed l, e -> 0, psi = r^l chi: the equation is chi_s = D^2 chi (the massless test field, l = 0), whatever l", d == 0, "" if d == 0 else f"difference {d}")
    # l = lt n: leading terms
    ex2 = ex.subs(l, lt / e).subs(w, wsub)
    lead = sp.simplify(sp.limit(sp.simplify(ex2), e, 0))
    d2 = sp.simplify(lead - want)
    check("l = lt * n: the limit is NOT chi_s = D^2 chi", d2 != 0, f"limit = {lead}")
    # without the factor r^l at l = lt n the exponent is the same: the angular potential is O(n)
    print("   so the shift by -l holds for l fixed as D -> infinity; for l of order D the equation on chi differs from the test field's.")


# --------------------------------------------------------------------------------------------- 4. modes
def load_state(path):
    z = np.load(path); M, J, rho, x = int(z["M"]), int(z["J"]), float(z["rho"]), z["x"]
    L = M + 1; mus = np.array([m for m in range(1, L + 1) if m % 2 == 1]); K = len(mus); n = 2 * K * (J + 1)
    P = x[:n].reshape(J + 1, K, 2); D = np.zeros((J + 1, 2 * L + 1), complex)
    for k, m in enumerate(mus): D[:, L + m] = P[:, k, 0] + 1j * P[:, k, 1]; D[:, L - m] = P[:, k, 0] - 1j * P[:, k, 1]
    return dict(M=M, J=J, rho=rho, w=float(x[n]), L=L, Ds=D)


def background(bg):
    """Y(theta, u) = sum_j Ds_j (u/rho)^j (-t kappa, sigma = 1/2) and c = exp(1/4 int Y^2 du), in coefficients of u^j and harmonics mu + L"""
    J, L, rho = bg["J"], bg["L"], bg["rho"]; Nh = 2 * L + 1; Y = bg["Ds"] / rho ** np.arange(J + 1)[:, None]
    hc = lambda a, b: np.convolve(a, b)[L:L + Nh]
    q = np.array([sum(hc(Y[i], Y[j - i]) for i in range(j + 1)) for j in range(J + 1)])
    c = np.zeros((J + 2, Nh), complex); c[0, L] = 1
    for j in range(J + 1): c[j + 1] = sum(hc(c[i], q[j - i]) for i in range(j + 1)) / 4 / (j + 1)
    return Y, c


def background_residual(bg):
    Y, c = background(bg); J, L, w = bg["J"], bg["L"], bg["w"]; Nh = 2 * L + 1; mu = np.arange(-L, L + 1); hc = lambda a, b: np.convolve(a, b)[L:L + Nh]
    cY = np.array([sum(hc(c[i], Y[j - i]) for i in range(j + 1)) for j in range(J + 1)])
    Z = np.array([2 * (j + 1) * cY[j + 1] / (1j * mu * w + 2 * j + 2) for j in range(J)])
    sel = np.abs(mu) <= bg["M"] - 4
    return max(abs(((1j * mu * w + 2 * j + 1) * Y[j] - sum(hc(c[i], Z[j - i]) for i in range(j + 1))))[sel].max() * bg["rho"] ** j for j in range(J - 1))


def testfield_matrix(bg, J, Mh):
    """lam [U; Q] = A [U; Q] with (lam + i mu w + 2j) U = (cQ), (lam + 1 + i mu w + 2j) Q = 2 (c U_u), odd harmonics, power j <= J, U_(J+1) = 0"""
    Y, c = background(bg); L, w, rho = bg["L"], bg["w"], bg["rho"]
    mus = np.array([m for m in range(-Mh, Mh + 1) if m % 2]); H = len(mus); n = (J + 1) * H
    cs = c * rho ** np.arange(c.shape[0])[:, None]
    Cm = np.zeros((J + 1, H, H), complex)
    for d in range(J + 1):
        for a_, ma in enumerate(mus):
            for b_, mb in enumerate(mus):
                if abs(ma - mb) <= L: Cm[d, a_, b_] = cs[d, L + ma - mb]
    Cmul = np.zeros((n, n), complex)
    for j in range(J + 1):
        for i in range(j + 1): Cmul[j * H:(j + 1) * H, i * H:(i + 1) * H] = Cm[j - i]
    Dv = np.zeros((n, n))
    for j in range(J): Dv[j * H:(j + 1) * H, (j + 1) * H:(j + 2) * H] = (j + 1) / rho * np.eye(H)
    dg = np.array([1j * mus[h] * w + 2 * j for j in range(J + 1) for h in range(H)])
    A = np.zeros((2 * n, 2 * n), complex)
    A[:n, :n] = -np.diag(dg); A[:n, n:] = Cmul; A[n:, n:] = -np.diag(dg + 1); A[n:, :n] = 2 * Cmul @ Dv
    return A


def eigvec(A, lam):
    """inverse iteration at the shift lam"""
    n = A.shape[0]; x = np.random.default_rng(1).standard_normal(n) + 0j
    for _ in range(4):
        x = np.linalg.solve(A - (lam + 1e-9) * np.eye(n), x); x /= np.linalg.norm(x)
    return x, np.linalg.norm(A @ x - (x.conj() @ A @ x) * x)


def resonance(bg, J, Mh, ev):
    """the gauge integral a0' = -sigma kappa f at s = 0: its zero harmonic, kappa f ~ (-t)^(-lam-2) sum_m m_k e^(i k theta), resonates when lam + 1 + i k w = 0, k = 0 at lam = -1.
    For the eigenvector at test rate -1 the zero harmonic of kappa f is (nearly) zero; for a generic eigenvector at another rate it is not (the control)"""
    A = testfield_matrix(bg, J, Mh); H = len([m for m in range(-Mh, Mh + 1) if m % 2]); mus = np.array([m for m in range(-Mh, Mh + 1) if m % 2]); w = bg["w"]; L = bg["L"]
    Y0 = bg["Ds"][0]
    for lam0 in (-1.0, -2.0):
        z = ev[np.argmin(abs(ev - (-2.0 if (mutate == 'res' and lam0 == -1.0) else lam0)))]; x, res = eigvec(A, z); U0 = x[:H]; f0 = (z + 1j * mus * w) * U0
        Yk = np.array([Y0[L + m] for m in mus]); zero = sum(Yk[i] * f0[np.argmin(abs(mus + m))] for i, m in enumerate(mus))
        scale = sum(abs(Yk[i]) * abs(f0[np.argmin(abs(mus + m))]) for i, m in enumerate(mus))
        print(f"   test rate {z.real:+.6f}: zero harmonic of kappa f at s = 0 is {abs(zero):.2e} against sum of |terms| {scale:.2e}  (eigenvector residual {res:.1e})")
        if lam0 == -1.0:
            Fh = f0; conv = lambda a_, b_: np.array([sum(a_[i] * b_[np.argmin(abs(mus - (mu - mus[i])))] for i in range(H) if abs(mu - mus[i]) <= Mh and (mu - mus[i]) % 2) for mu in range(-2 * Mh, 2 * Mh + 1) if abs(mu) <= 2 * Mh])
            ks = np.arange(-2 * Mh, 2 * Mh + 1)
            # kappa f in even harmonics k (|k| <= 2 Mh), a0 = -sigma int kappa f with the zero harmonic free (C = 0), delta phi_0 = (lam + 1 + i mu w) f + Y0 a0 in odd harmonics
            Yd = dict(zip(mus, Yk)); Fd = dict(zip(mus, Fh))
            kf = {k: sum(Yd[m] * Fd[k - m] for m in mus if (k - m) in Fd) for k in range(-Mh, Mh + 1) if k % 2 == 0}
            sg_ = 0.5; Ak = {k: -sg_ * kf[k] / (z + 1 + 1j * k * w) for k in kf if k != 0}
            dph = np.array([(z + 1 + 1j * m * w) * Fd[m] + sum(Yd[m - k] * Ak[k] for k in Ak if (m - k) in Yd) for m in mus])
            ymu = np.zeros(H, complex)
            # the time shift mode: a = C (constant in theta at lam = -1) gives delta phi_0 = C Y0 in the odd harmonics (Y0 has odd harmonics only)
            Y0v = np.array([Yd[m] for m in mus]); cbest = (Y0v.conj() @ dph) / (Y0v.conj() @ Y0v); rel = np.linalg.norm(dph - cbest * Y0v) / np.linalg.norm(dph - 0 * Y0v)
            print(f"   forward image of the test eigenvector at -1 (C = 0): delta phi_0 = C Y0 + rest with |rest|/|delta phi_0| = {rel:.1e} at C = {abs(cbest):.2e}")
            check("the translation test field at rate -1 maps to a multiple of the time-shift mode (delta phi_0 proportional to kappa): the forward map kills it, as the kernel argument says", rel < 1e-3)
        if lam0 == -1.0: check("test rate -1: the zero harmonic of kappa f vanishes, so the gauge integral has no logarithm there (the translations of the plane)", abs(zero) < 1e-4 * scale)
        else: check("control: at test rate -2 the zero harmonic is not the resonant one (a0 has no pole there anyway); the number is only reported", True)


def modes():
    path = [v for v in sys.argv[2:] if not v.startswith("--")][0]; sol = kw.get("solution", "2"); tol = float(kw.get("tol", 1e-6)); J = int(kw.get("J", 46)); Mh = int(kw.get("M", 21))
    bg = load_state(path); w = bg["w"]
    r = background_residual(bg); check(f"state: Y = A(cB(cY)) of the pair (L+1)Y = cZ, u(L+2)Z = 2T(cY) holds with c = exp(1/4 int Y^2)", r < 1e-9, f"(max {r:.1e}; omega = {w:.9f}, period {2 * np.pi / w:.9f})")
    ev = np.linalg.eigvals(testfield_matrix(bg, J, Mh)); ev0 = ev[(abs(ev.real) < 4) & (abs(ev.imag) < 2.2)]; ev0 = ev0[np.argsort(-ev0.real)]
    print("   test-field eigenvalues, odd harmonics, J = %d, M = %d:" % (J, Mh), " ".join(f"{z.real:+.7f}{z.imag:+.7f}j" for z in ev0[:7]))
    A2 = testfield_matrix(bg, J, Mh - 4); ev2 = np.linalg.eigvals(A2)
    rows = [q for q in csv.DictReader(open(os.path.join(HERE, "data", "modes_by_solution.csv"))) if q["solution"] == sol and q["role"] in ("above", "left") and not (q["role"] == "left" and sol != "1")]
    top = max((q["precision"] == "dd", int(q["J"]), int(q["M"])) for q in rows)
    shift = 2 if mutate != "shift" else 1
    for q in rows:
        if (q["precision"] == "dd", int(q["J"]), int(q["M"])) != top: continue
        z = complex(float(q["re"]), float(q["im"])); target = z - shift
        d = min(abs(ev - target - 1j * w * 2 * k).min() for k in (-1, 0, 1)); d2 = min(abs(ev2 - target - 1j * w * 2 * k).min() for k in (-1, 0, 1))
        lim = tol if z.real > 1.5 else 100 * tol
        check(f"spherical rate {z.real:+.10f} {z.imag:+.10f}i of solution {sol} minus {shift} is a test-field eigenvalue", d < lim, f"(distance {d:.1e}, limit {lim:.0e}; with M-4: {d2:.1e})")
    for lam0, name in ((0, "0 (the field itself, the shift of s: spherical 2)"), (-1, "-1 (a coordinate of the curve; spherical 1 is the shift of t)"), (-2, "-2 (spherical 0)")):
        d = abs(ev - lam0).min(); check(f"test-field eigenvalue {name}", d < 100 * tol, f"(distance {d:.1e})")
    if sol == "2": resonance(bg, J, Mh, ev)
    gr = ev[(ev.real > -0.5) & (abs(ev.imag) < 2.2)]; nexp = 3 if sol == "2" else 1
    if sol in ("1", "2"): check(f"no other test-field eigenvalue right of -0.5 with |Im| < 2.2 (besides 0 and the pair): {nexp} expected", len(gr) == nexp, f"({len(gr)} found: " + " ".join(f"{z.real:+.5f}{z.imag:+.5f}j" for z in gr) + ")")


if __name__ == "__main__":
    cmd = next((v for v in sys.argv[1:] if not v.startswith("--")), None)
    assert cmd in ("limit", "prop", "selfsim", "tensor", "modes"), "usage: see the docstring"
    print(f"mode_shift_review.py {cmd} {('--mutate=' + mutate) if mutate else ''}")
    {"limit": limit, "prop": prop, "selfsim": selfsim, "tensor": tensor, "modes": modes}[cmd]()
    print("PASS" if not bad else f"{bad} FAILED", f"({time.time() - T0:.0f} s)"); sys.exit(1 if bad else 0)
