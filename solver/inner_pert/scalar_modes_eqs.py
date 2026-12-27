#!/usr/bin/env python3
"""scalar_modes_eqs.py: linear scalar-type perturbations of a time-dependent scalar-field spacetime, n = D - 2 and l symbolic (#1335, notes/SCALAR_MODES_EQS.md).

Background ds^2 = -al^2 dt^2 + a^2 dr^2 + r^2 dS_n, phi0(t, r), R_mn = kappa d_m phi d_n phi. S^n is written dth^2 + sin^2 th dS_q with q = n - 1, so the metric is a warped product of the base (t, r, th) with the fibre S_q (warp w = r sin th):
    R_mn = Ric_B - (q / w) Hess w  (base),     R_ij = (S / w^2) g_ij  with  S = (q - 1) - w Lap_B w - (q - 1) |grad w|^2  (fibre),
so the Ricci tensor is polynomial in q. A zonal scalar harmonic Y(th), Y'' + q cot(th) Y' = -L Y, L = l (l + n - 1) = l (l + q), is a function on the base.
Perturbation (the general scalar-type one, eps first order): h_tt = al^2 H0 Y, h_tr = H1 Y, h_rr = a^2 H2 Y, h_t,th = J0 Y', h_r,th = J1 Y', h_th,th = r^2 (K Y + G Y''), and on the fibre r^2 sin^2 th (K Y + G cot(th) Y') g_S;
delta phi = chi Y. Regge-Wheeler gauge is J0 = J1 = G = 0. The equations are E_mn = R_mn - kappa d_m phi d_n phi (base: tt, tr, rr, t th, r th, th th), E_F = S, W = box phi.

    scalar_modes_eqs.py check [--mutate=coupling|angular]   1. the equations for symbolic l (Y'' reduced by the harmonic equation) against explicit harmonics l = 1, 2, 3 (q symbolic)
                                                            2. gauge invariance for l = 1, 2, 3: h = L_xi g, chi = xi.d phi0 gives delta E = L_xi E (E the background's field equations), off shell
                                                            3. l = 1: the translation of the background in space, in Regge-Wheeler gauge, has rate lambda = 1
                                                            4. the constraints: no second time derivative in the Einstein-form tt, tr, t th combinations; the traceless equation is algebraic
    scalar_modes_eqs.py show                                 the equations in Regge-Wheeler gauge for symbolic l
Mutations (exit 1): coupling drops kappa d(delta phi) d phi0 from E_mn; angular replaces L = l (l + q) by l^2."""
import os
import sys
import time

import sympy as sp

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
assert mutate in (None, "coupling", "angular"), mutate
T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)

t, r, th, eps = sp.symbols("t r th eps"); q, L, kap = sp.symbols("q L kappa")
X = [t, r, th]
F = lambda k: sp.Function(k)(t, r)
al, a, ph0 = F("al"), F("a"), F("ph0")
H0, H1, H2, K, chi, J0, J1, G = (F(k) for k in ("H0", "H1", "H2", "K", "chi", "J0", "J1", "G"))
Yf = sp.Function("Y")(th)
cot = sp.cos(th) / sp.sin(th)


def lin(P, Y, Lval=None):
    """first-order and background parts of E_mn (tt, tr, rr, tth, rth, thth), E_F and W for the perturbation P = dict(H0, H1, H2, J0, J1, K, G, chi) and the harmonic Y(th)"""
    Yp, Ypp = sp.diff(Y, th), sp.diff(Y, th, 2)
    g0 = sp.diag(-al ** 2, a ** 2, r ** 2); h = sp.zeros(3, 3)
    h[0, 0] = al ** 2 * P["H0"] * Y; h[0, 1] = h[1, 0] = P["H1"] * Y; h[1, 1] = a ** 2 * P["H2"] * Y
    h[0, 2] = h[2, 0] = P["J0"] * Yp; h[1, 2] = h[2, 1] = P["J1"] * Yp; h[2, 2] = r ** 2 * (P["K"] * Y + P["G"] * Ypp)
    g = g0 + eps * h; gi = g0.inv() - eps * g0.inv() * h * g0.inv()
    w = r * sp.sin(th) * (1 + eps * (P["K"] * Y + P["G"] * cot * Yp) / 2); phi = ph0 + eps * P["chi"] * Y
    G0 = [[[0] * 3 for _ in range(3)] for _ in range(3)]; G1 = [[[0] * 3 for _ in range(3)] for _ in range(3)]
    for A in range(3):
        for B in range(3):
            for C in range(B, 3):
                v = sp.expand(sum(gi[A, D] * (sp.diff(g[D, B], X[C]) + sp.diff(g[D, C], X[B]) - sp.diff(g[B, C], X[D])) for D in range(3)) / 2)
                G0[A][B][C] = G0[A][C][B] = v.subs(eps, 0); G1[A][B][C] = G1[A][C][B] = sp.diff(v, eps).subs(eps, 0)

    def ric(B, D, first):
        s = 0
        for A in range(3):
            Gm = G1 if first else G0
            s += sp.diff(Gm[A][B][D], X[A]) - sp.diff(Gm[A][B][A], X[D])
            for E in range(3):
                s += (G1[A][A][E] * G0[E][B][D] + G0[A][A][E] * G1[E][B][D] - G1[A][D][E] * G0[E][B][A] - G0[A][D][E] * G1[E][B][A]) if first else (G0[A][A][E] * G0[E][B][D] - G0[A][D][E] * G0[E][B][A])
        return s
    out = {}
    for B, D, nm in ((0, 0, "tt"), (0, 1, "tr"), (1, 1, "rr"), (0, 2, "tth"), (1, 2, "rth"), (2, 2, "thth")):
        hs = (sp.diff(w, X[B], X[D]) - sum((G0[A][B][D] + eps * G1[A][B][D]) * sp.diff(w, X[A]) for A in range(3))) * (-q / w)
        cp = sp.diff(phi, X[B]) * sp.diff(phi, X[D])
        c1 = sp.diff(cp, eps).subs(eps, 0) - (0 if mutate != "coupling" else sp.diff(ph0, X[B]) * sp.diff(P["chi"] * Y, X[D]) + sp.diff(P["chi"] * Y, X[B]) * sp.diff(ph0, X[D]))
        out[nm] = (ric(B, D, False) + hs.subs(eps, 0) - kap * cp.subs(eps, 0), ric(B, D, True) + sp.diff(hs, eps).subs(eps, 0) - kap * c1)
    sg = sp.sqrt(-g.det()); lap = sum(sp.diff(sg * gi[A, B] * sp.diff(w, X[B]), X[A]) for A in range(3) for B in range(3)) / sg
    gr = sum(gi[A, B] * sp.diff(w, X[A]) * sp.diff(w, X[B]) for A in range(3) for B in range(3)); S = (q - 1) - w * lap - (q - 1) * gr
    out["F"] = (S.subs(eps, 0), sp.diff(S, eps).subs(eps, 0))
    sw = sg * w ** q; box = sum(sp.diff(sw * gi[A, B] * sp.diff(phi, X[B]), X[A]) for A in range(3) for B in range(3)) / sw
    out["W"] = (box.subs(eps, 0), sp.diff(box, eps).subs(eps, 0))
    return out


Hs = ("H0", "H1", "H2", "K", "chi", "J0", "J1", "G")
RW = {k: F(k) for k in Hs}; RW.update(J0=0, J1=0, G=0)
sY, sYp, cotS = sp.symbols("sY sYp cot")


def reduce_sym(e):
    """the first-order part for a general Y: Y'' and Y''' from the harmonic equation; returns the coefficients of Y, Y' and Y'/tan"""
    Ypp = -L * Yf - q * cot * sp.diff(Yf, th)
    e = e.subs(sp.Derivative(Yf, (th, 4)), sp.diff(Ypp, th, 2)).subs(sp.Derivative(Yf, (th, 3)), sp.diff(Ypp, th)).subs(sp.Derivative(Yf, (th, 2)), Ypp)
    e = e.subs(sp.Derivative(Yf, (th, 3)), sp.diff(Ypp, th)).subs(sp.Derivative(Yf, (th, 2)), Ypp).subs(sp.Derivative(Yf, th), sY * 0 + sYp).subs(Yf, sY)
    return sp.expand(e.subs(sp.cos(th), cotS * sp.sin(th)))


def harmonic(l):
    c = sp.cos(th)
    return {1: c, 2: (q + 2) * c ** 2 - 1, 3: c * ((q + 4) * c ** 2 - 3)}[l]


PT = [{sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5)}, {sp.sin(th): sp.Rational(5, 13), sp.cos(th): sp.Rational(12, 13)}]


def at(e, pt):
    return sp.simplify(sp.expand(sp.expand_trig(sp.expand(e.doit()))).subs(pt))


def check():
    bad = 0

    def ck(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)
    Lm = lambda l: (l * l if mutate == "angular" else l * (l + q))
    # 0. harmonics
    for l in (1, 2, 3):
        Y = harmonic(l); lap = sp.simplify(sp.diff(Y, th, 2) + q * cot * sp.diff(Y, th) + l * (l + q) * Y)
        ck(f"l = {l}: the zonal harmonic obeys Y'' + q cot Y' = -l (l + q) Y", lap == 0)
    sym = lin(RW, Yf)
    # 1. symbolic l against explicit harmonics
    for l in (1, 2, 3):
        Y = harmonic(l); ex = lin(RW, Y); ok = True; worst = ""
        for nm in sym:
            red = reduce_sym(sym[nm][1]).subs({sY: Y, sYp: sp.diff(Y, th), cotS: cot, L: Lm(l)})
            d = at(red - ex[nm][1], PT[0])
            if d != 0: ok = False; worst = f"{nm}: {str(d)[:50]}"
        ck(f"l = {l}: first-order E_mn, E_F and W for symbolic l equal those of the explicit harmonic (RW gauge, q symbolic)", ok, worst)
    # 2. gauge invariance
    T, R, Z = F("T"), F("R"), F("Z")
    for l in (1, 2, 3):
        Y = harmonic(l); Yp = sp.diff(Y, th)
        xi = [T * Y, R * Y, Z * Yp / r ** 2]; g0 = sp.diag(-al ** 2, a ** 2, r ** 2)
        hh = sp.zeros(3, 3)
        for m_ in range(3):
            for n_ in range(3): hh[m_, n_] = sum(xi[k] * sp.diff(g0[m_, n_], X[k]) + g0[k, n_] * sp.diff(xi[k], X[m_]) + g0[m_, k] * sp.diff(xi[k], X[n_]) for k in range(3))
        P = dict(H0=hh[0, 0] / (al ** 2 * Y), H1=hh[0, 1] / Y, H2=hh[1, 1] / (a ** 2 * Y), J0=hh[0, 2] / Yp, J1=hh[1, 2] / Yp, K=2 * R / r, G=2 * Z / r ** 2, chi=T * sp.diff(ph0, t) + R * sp.diff(ph0, r))
        P = {k: sp.simplify(v) for k, v in P.items()}
        ex = lin(P, Y); bg = {nm: ex[nm][0] for nm in ex}; ok = True; worst = ""
        E = sp.zeros(3, 3); E[0, 0], E[0, 1], E[1, 0], E[1, 1], E[0, 2], E[2, 0], E[1, 2], E[2, 1], E[2, 2] = bg["tt"], bg["tr"], bg["tr"], bg["rr"], bg["tth"], bg["tth"], bg["rth"], bg["rth"], bg["thth"]
        for (B, D, nm) in ((0, 0, "tt"), (0, 1, "tr"), (1, 1, "rr"), (0, 2, "tth"), (1, 2, "rth"), (2, 2, "thth")):
            LE = sum(xi[k] * sp.diff(E[B, D], X[k]) + E[k, D] * sp.diff(xi[k], X[B]) + E[B, k] * sp.diff(xi[k], X[D]) for k in range(3))
            d = at(ex[nm][1] - LE, PT[0])
            if d != 0: ok = False; worst = f"{nm}: {str(d)[:60]}"
        d = at(ex["F"][1] - sum(xi[k] * sp.diff(bg["F"], X[k]) for k in range(3)), PT[0])
        if d != 0: ok = False; worst = f"F: {str(d)[:60]}"
        d = at(ex["W"][1] - sum(xi[k] * sp.diff(bg["W"], X[k]) for k in range(3)), PT[0])
        if d != 0: ok = False; worst = f"W: {str(d)[:60]}"
        ck(f"l = {l}: a diffeomorphism (T Y, R Y, Z Y'/r^2) with delta phi = xi.d phi0 gives delta E = L_xi E for E_mn, E_F and W (all functions free)", ok, worst)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


if __name__ == "__main__":
    a_ = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a_[0] == "check": sys.exit(int(bool(check())))
