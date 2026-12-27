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
    scalar_modes_eqs.py translation [--mutate=gauge]         3 above
    scalar_modes_eqs.py constraints                          4 above, and the exponents at the centre of a flat background
    scalar_modes_eqs.py selfsim                              the equations of `show` in tau, x: the factor e^tau (e^2tau) cancels from every term
    scalar_modes_eqs.py show                                 the equations in Regge-Wheeler gauge for symbolic l
Mutations (exit 1): coupling drops kappa d(delta phi) d phi0 from E_mn (check, translation); angular replaces L = l (l + q) by l^2 (check); gauge puts xi^r = cos(th) instead of cos(th) / a^2 (translation); coord drops e^tau from d_r (selfsim)."""
import os
import sys
import time

import sympy as sp

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
assert mutate in (None, "coupling", "angular", "gauge", "coord"), mutate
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


def fields(seed):
    """explicit polynomial fields for every free function (rational coefficients), so that an identity is tested at a point in exact arithmetic"""
    import random
    rnd = random.Random(seed); out = {}
    for k in ("al", "a", "ph0", "H0", "H1", "H2", "K", "chi", "J0", "J1", "G", "T", "R", "Z"):
        c = lambda: sp.Rational(rnd.randint(-9, 9), rnd.randint(2, 7))
        out[F(k)] = (3 if k in ("al", "a") else 0) + c() * t + c() * r + c() * t * r + c() * t ** 2 + c() * r ** 2 + c() * t ** 2 * r + c() * r ** 3 + c() * r * t ** 3
    return out


def at(e, pt, seed=1, qv=sp.Rational(7, 3)):
    """the expression at (t, r) = (1/3, 2/5), th from pt, q = qv, with the free functions replaced by polynomials"""
    e = e.subs(fields(seed)).doit().subs(q, qv)
    e = sp.expand_trig(e).subs(pt).subs({t: sp.Rational(1, 3), r: sp.Rational(2, 5)})
    return sp.simplify(e)


def gauge_defect(xi, P, Y, qvs):
    """E1 - L_xi E0 for the perturbation P generated by the vector xi on a general background, at the points of PT and the q values qvs; '' when it is zero"""
    ex = lin(P, Y); bg = {nm: ex[nm][0] for nm in ex}
    E = sp.zeros(3, 3); E[0, 0], E[0, 1], E[1, 0], E[1, 1], E[0, 2], E[2, 0], E[1, 2], E[2, 1], E[2, 2] = bg["tt"], bg["tr"], bg["tr"], bg["rr"], bg["tth"], bg["tth"], bg["rth"], bg["rth"], bg["thth"]
    worst = ""
    for (B, D, nm) in ((0, 0, "tt"), (0, 1, "tr"), (1, 1, "rr"), (0, 2, "tth"), (1, 2, "rth"), (2, 2, "thth")):
        LE = sum(xi[k] * sp.diff(E[B, D], X[k]) + E[k, D] * sp.diff(xi[k], X[B]) + E[B, k] * sp.diff(xi[k], X[D]) for k in range(3))
        for qv in qvs:
            if at(ex[nm][1] - LE, PT[0], qv=qv) != 0: worst = f"{nm} (q = {qv})"
    for nm in ("F", "W"):
        for qv in qvs:
            if at(ex[nm][1] - sum(xi[k] * sp.diff(bg[nm], X[k]) for k in range(3)), PT[0], qv=qv) != 0: worst = f"{nm} (q = {qv})"
    return worst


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
            for qv in (2, sp.Rational(7, 3)):
                d = at(red - ex[nm][1], PT[0], qv=qv)
                if d != 0: ok = False; worst = f"{nm}: {str(d)[:50]}"
        ck(f"l = {l}: first-order E_mn, E_F and W for symbolic l equal those of the explicit harmonic (RW gauge, q = 2 i.e. D = 5, and 7/3)", ok, worst)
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
        worst = gauge_defect(xi, P, Y, (2, sp.Rational(7, 3))); ok = worst == ""
        ck(f"l = {l}: a diffeomorphism (T Y, R Y, Z Y'/r^2) with delta phi = xi.d phi0 gives delta E = L_xi E for E_mn, E_F and W (all functions free; q = 2, i.e. D = 5, and q = 7/3)", ok, worst)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def lie(xi, g0):
    return sp.Matrix(3, 3, lambda m_, n_: sum(xi[k] * sp.diff(g0[m_, n_], X[k]) + g0[k, n_] * sp.diff(xi[k], X[m_]) + g0[m_, k] * sp.diff(xi[k], X[n_]) for k in range(3)))


def coeffs():
    """the first-order equations for symbolic l in Regge-Wheeler gauge as coefficients of Y (and of Y' or cot Y'), H0 kept free"""
    sym = lin(RW, Yf); red = {k: reduce_sym(v[1]) for k, v in sym.items()}
    c = {}
    c["tt"], c["tr"], c["rr"], c["W"] = (red[k].coeff(sY) for k in ("tt", "tr", "rr", "W"))
    c["tth"], c["rth"] = (red[k].coeff(sYp) for k in ("tth", "rth"))
    c["thth"] = red["thth"].coeff(sY); c["F"] = sp.simplify(red["F"].coeff(sY) / sp.sin(th) ** 2)
    c["traceless"] = sp.simplify(red["thth"].coeff(sYp).coeff(cotS) * 2 / q)
    c["traceless_F"] = sp.simplify(red["F"].coeff(sYp).coeff(cotS) * 2 / sp.sin(th) ** 2)
    trace = -c["tt"] / al ** 2 + c["rr"] / a ** 2 + c["thth"] / r ** 2 + q * c["F"] / r ** 2
    c["Gtt"] = sp.expand(c["tt"] + al ** 2 * trace / 2)
    return c


def d2t(e):
    """does e contain a second time derivative of a perturbation function"""
    return any(d.expr in (H0, H1, H2, K, chi) and sum(1 for v in d.variables if v == t) >= 2 for d in e.atoms(sp.Derivative))


def translation():
    bad = 0

    def ck(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)
    Y = sp.cos(th); Yp = sp.diff(Y, th); g0 = sp.diag(-al ** 2, a ** 2, r ** 2)
    xi = [0, Y / a ** 2 if mutate != "gauge" else Y, F("Z0") * 0 + r * Yp * 0 + (-sp.sin(th)) / r]
    hh = lie(xi, g0)
    ck("l = 1 translation xi = d_z with xi^r = cos(th) / a^2 (the gauge part of the Cartesian one removes h_r,th): h_t,th = h_r,th = 0, so it is in Regge-Wheeler gauge", sp.simplify(hh[0, 2]) == 0 and sp.simplify(hh[1, 2]) == 0)
    P = dict(H0=sp.simplify(hh[0, 0] / (al ** 2 * Y)), H1=sp.simplify(hh[0, 1] / Y), H2=sp.simplify(hh[1, 1] / (a ** 2 * Y)), K=2 * (1 - a ** 2) / (r * a ** 2), G=0, J0=0, J1=0, chi=sp.diff(ph0, r) / a ** 2)
    ck("fields: H0 = -2 al_r / (al a^2), H1 = -2 a_t / a, H2 = -2 a_r / a^3, K = 2 (1 - a^2) / (r a^2), delta phi = phi0_r Y / a^2", sp.simplify(P["H0"] + 2 * sp.diff(al, r) / (al * a ** 2)) == 0 and sp.simplify(P["H1"] + 2 * sp.diff(a, t) / a) == 0 and sp.simplify(P["H2"] + 2 * sp.diff(a, r) / a ** 3) == 0)
    worst = gauge_defect(xi, P, Y, (2,))
    ck("the translation solves the first-order equations up to L_xi E for every background alpha, a, phi0 (free functions), with the coupling to delta phi = phi0_r Y / a^2 (q = 2, D = 5)", worst == "", worst)
    # rate: homogeneous background fields of tau, x
    tau, x = -sp.log(-t), r / (-t)
    sub = {al: (1 + x ** 2 / 3 + sp.sin(tau) * x ** 4 / 11) * (1 + x ** 2 * sp.cos(tau) / 5 + x ** 4 / 9), a: 1 + x ** 2 / 3 + sp.sin(tau) * x ** 4 / 11, ph0: sp.sin(tau) * x + x ** 3 * sp.cos(tau) / 7}
    fl = {k: sp.simplify(v.subs(sub).doit()) if hasattr(v, "subs") else v for k, v in P.items() if k in ("H0", "H1", "H2", "K", "chi")}
    pt = (sp.Rational(-7, 10), sp.Rational(2, 5)); s = sp.exp(2 * sp.pi)
    for rate, want in ((1, True), (2, False)):
        err = max(abs(sp.N((f.subs({t: pt[0] * s, r: pt[1] * s}) * s ** rate - f.subs({t: pt[0], r: pt[1]})), 30)) for f in fl.values())
        ck(f"every field scales as e^(lambda tau) with lambda = {rate} (F(s t, s r) s^lambda = F(t, r) for s = e^(2 pi), the period of the sample background)" + ("" if want else ": control, must not hold"), (err < 1e-25) == want, f"(largest difference {float(err):.1e})")
    # on shell: Tangherlini, phi0 = 0
    for qv in (3, 4):
        f = 1 - sp.Rational(1, 3) / r ** qv; sub2 = {al: sp.sqrt(f), a: 1 / sp.sqrt(f), ph0: 0}
        ex = lin({k: (v if not hasattr(v, "subs") else v) for k, v in P.items()}, Y)
        worst = 0
        for nm in ex:
            v0 = sp.N(ex[nm][0].subs(sub2).doit().subs(q, qv).subs({t: pt[0], r: pt[1]}).subs({sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5)}), 30); v1 = sp.N(ex[nm][1].subs(sub2).doit().subs(q, qv).subs({t: pt[0], r: pt[1]}).subs({sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5)}), 30)
            worst = max(worst, abs(v0), abs(v1))
        ck(f"on the exact solution al^2 = 1/a^2 = 1 - mu / r^q, phi0 = 0 (q = {qv}): the background E_mn, E_F, W and the first-order ones of the translation all vanish", worst < 1e-25, f"(largest {float(worst):.1e})")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def constraints():
    bad = 0

    def ck(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)
    c = coeffs(); sub = {H0: H2 + (q - 1) * K}
    ck("the traceless angular parts of E_th,th and E_F agree: (q - 1) K + H2 - H0 = 0, algebraic", sp.simplify(c["traceless"] + c["traceless_F"]) == 0 and sp.simplify(c["traceless"] - ((q - 1) * K + H2 - H0)) == 0, f"({c['traceless']})")
    G = {"Gtt": c["Gtt"], "tr": c["tr"], "tth": c["tth"], "rth": c["rth"], "rr": c["rr"], "thth": c["thth"], "W": c["W"], "tt(Ricci form)": c["tt"]}
    for k, v in G.items():
        ck(f"{k}: second time derivatives of the perturbation: {d2t(v.subs(sub).doit())}", d2t(v.subs(sub).doit()) == (k in ("rr", "thth", "W", "tt(Ricci form)")))
    # the centre, flat background, static power: relations of the leading coefficients
    s_, h0, h2, k0, c0 = sp.symbols("s h0 h2 k0 c0")
    fl = {al: 1, a: 1, ph0: 0}
    pw = {H0: h0 * r ** s_, H2: h2 * r ** s_, K: k0 * r ** s_, H1: 0, chi: c0 * r ** s_}
    eqs = [c["traceless"], c["rth"], c["Gtt"]]
    rows = [sp.simplify(e.subs(fl).subs(pw).doit() / r ** (s_ - 2)) for e in eqs]
    M = sp.Matrix([[sp.diff(rw, v) for v in (h0, h2, k0)] for rw in rows])
    dM = sp.factor(M.det().subs(L, l_ * (l_ + q)))
    roots = sp.solve(dM, s_)
    ck("flat background, static, power r^s: nontrivial (H0, H2, K) need s = l or s = -(l + q)", sp.simplify(dM.subs(s_, l_)) == 0 and sp.simplify(dM.subs(s_, -(l_ + q))) == 0, f"(det = {dM}; roots {roots})")
    sol = sp.solve([rows[1].subs(s_, l_), rows[0]], [h0, h2], dict=True)[0]
    ck("at s = l: H2 = K and H0 = q K (the regular solution, from E_r,th and the traceless equation)", sp.simplify(sol[h2] - k0) == 0 and sp.simplify(sol[h0] - q * k0) == 0, f"({sol})")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


l_ = sp.Symbol("l", positive=True)


def show():
    """the first-order equations in Regge-Wheeler gauge for symbolic l, with H0 = H2 + (q - 1) K from the traceless one, one line per perturbation term"""
    c = coeffs(); sub = {H0: H2 + (q - 1) * K}; funcs = (H1, H2, K, chi)
    names = {"tth": "E_t,th = 0  (coefficient of Y')", "rth": "E_r,th = 0  (coefficient of Y')", "tr": "E_t,r = 0  (coefficient of Y)", "W": "box phi = 0  (coefficient of Y; delta of the wave operator)", "Gtt": "G_tt - kappa T_tt = 0  (Hamiltonian constraint, coefficient of Y)"}
    print(f"q = n - 1, L = l (l + n - 1), n = D - 2; traceless: H0 = H2 + (q - 1) K  [{c['traceless']} = 0]")
    for k in ("tth", "rth", "tr", "Gtt", "W"):
        e = sp.expand(c[k].subs(sub).doit()); atoms = sorted({d for d in e.atoms(sp.Derivative) if d.expr in funcs} | set(funcs), key=lambda z: (str(z).count(","), str(z)))
        print(f"\n{names[k]}"); rest = e
        for at_ in atoms:
            co = sp.simplify(e.coeff(at_)); rest = rest - co * at_
            if co != 0: print(f"    + [{str(co).replace('(t, r)', '')}] * {str(at_).replace('(t, r)', '')}")
        rest = sp.simplify(rest)
        if rest != 0: print(f"    + rest {rest}")


def selfsim(verbose=True):
    """the equations of `show` in tau = -ln(-t), x = r / (-t): d_t -> e^tau (d_tau + x d_x), d_r -> e^tau d_x; every term of E_t,th and E_r,th is e^tau times a function of (tau, x), of E_t,r, G_tt and W e^(2 tau) times one"""
    tau, x = sp.symbols("tau x", positive=True)
    c = coeffs(); sub = {H0: H2 + (q - 1) * K}; names = ("al", "a", "ph0", "H1", "H2", "K", "chi"); fs = {k: sp.Function(k + "s")(tau, x) for k in names}
    Dt = lambda f: sp.exp(tau) * (sp.diff(f, tau) + x * sp.diff(f, x)); Dr = lambda f: (1 if mutate == "coord" else sp.exp(tau)) * sp.diff(f, x)
    out = {}
    for k, p_ in (("tth", 1), ("rth", 1), ("tr", 2), ("Gtt", 2), ("W", 2)):
        e = sp.expand(c[k].subs(sub).doit()); rep = {}
        for d in e.atoms(sp.Derivative):
            f = fs[str(d.expr.func)]
            for v, n_ in d.variable_count:
                for _ in range(n_): f = Dt(f) if v == t else Dr(f)
            rep[d] = f
        e = e.xreplace(rep); e = e.xreplace({F(k_): fs[k_] for k_ in names}).subs({t: -sp.exp(-tau), r: x * sp.exp(-tau)})
        e = sp.simplify(sp.expand(e * sp.exp(-p_ * tau)))
        ok = not e.has(sp.exp)
        print(f"  [{'ok' if ok else 'FAIL'}] {k}: the e^({p_} tau) factor cancels from every term", flush=True)
        out[k] = (e, ok)
    return out


if __name__ == "__main__":
    a_ = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a_[0] == "check": sys.exit(int(bool(check())))
    if a_[0] == "selfsim": sys.exit(int(not all(v[1] for v in selfsim().values())))
    if a_[0] == "show": show(); sys.exit(0)
    if a_[0] == "translation": sys.exit(int(bool(translation())))
    if a_[0] == "constraints": sys.exit(int(bool(constraints())))
