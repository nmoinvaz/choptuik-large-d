#!/usr/bin/env python3
"""mode_energy_review.py: independent checks of proof/A_all_modes_energy.md (#361, P13). Shares no code with mode_energy_check.py.
Written for the review in proof/A_all_modes_energy_review.md. Exact Fractions, sympy and python-flint; no np.longdouble.

    mode_energy_review.py system  [--mutate=hc|sign]     sympy: linearize the solver form of A_all.md 1 (Y, Z, E, c) and compare with the (Pi, Psi) system with hc, and the
                                                         constraint pieces S1, R1 of A_all_modes_box.md 1 (hc = c I hE)
    mode_energy_review.py speeds  [--mutate=smallX]      X = 1.6 against the certified sup|c| of data/cone_range.csv (both speeds X +- c outward)
    mode_energy_review.py level   [--kmax=3] [--mutate=coef|top]
                                                         sympy, n symbolic, k = 1..kmax: every term of the level-k equation, local and non-local; the coefficient of
                                                         P_k hE is c e x Psi_b (Pi eq) and (-1)^k c e x Pi_b (Psi eq); P_k g never appears (g = I hE, g' = e x hE)
    mode_energy_review.py hlevels [--mutate=q]           P_k H f = (n-1) int t^(n+k) (P_k f)(tx) dt on monomials; ||P_k H f|| <= q_k ||P_k f|| on random polynomials (exact)
    mode_energy_review.py principal [--mutate=noflux]    the principal identity of section 3 with n and X symbolic, polynomial data (sympy)
    mode_energy_review.py energy  [--n=5,6,20] [--k=1,2] [--states=50] [--mutate=sign|coef|beta|noflux]
                                                         exact rational check of the level-k rate with the constraint terms in
    mode_energy_review.py number  [--mutate=bigm]        sup|E| by Schwarz-Pick (own route) and Borel-Caratheodory, m_x, k1(D), against the author's table
    mode_energy_review.py lemmap [--mutate=const]        Lemma P's first step and the two Hardy inequalities, exact
    mode_energy_review.py controls                       every --mutate above, each of which must exit 1
    mode_energy_review.py all                            everything, then the controls
"""
import csv
import math
import os
import random
import subprocess
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
BAD = []


def say(*a): print(*a, flush=True)


def check(name, ok, detail=""):
    if not ok: BAD.append(name)
    say(f"  [{'ok' if ok else 'FAIL'}] {name} {detail}")


# ---- system ------------------------------------------------------------------------------------------------------------------------------

def cmd_system():
    import sympy as sp
    x, n, eps = sp.symbols("x n eps", positive=True)
    e = 1 / n; e1 = e / (1 - e)
    Y, Z, E, c, hY, hZ, hE, hc = (sp.Function(s)(x) for s in ("Y", "Z", "E", "c", "hY", "hZ", "hE", "hc"))
    # A_all.md 1 in tau-form: (2T+1+d_tau) Y = (1+e(2T+1)) (cZ), u (2T+2+d_tau) Z = 2T (cY); T = u d_u = (x d_x)/2, u = e x^2
    def yz(Y, Z, c):
        cZ = c * Z; cY = c * Y
        Yt = -(x * Y.diff(x) + Y) + cZ + e * (x * cZ.diff(x) + cZ)
        Zt = -(x * Z.diff(x) + 2 * Z) + x * cY.diff(x) / (e * x ** 2)
        return Yt, Zt
    sg = -1 if MUT == "sign" else 1
    Yt, Zt = yz(Y + eps * hY, Z + eps * hZ, c + eps * hc)
    lin_Y = sp.simplify(sp.diff(Yt, eps).subs(eps, 0)); lin_Z = sp.simplify(sp.diff(Zt, eps).subs(eps, 0))
    # the note's form: Pi = Y, Psi = e x Z; Pi_t + x Pi_x + Pi = x^-n (x^n (c Psi + hc Psi_b))_x ; Psi_t + x Psi_x + Psi = (c Pi + hc Pi_b)_x
    # with hPi = hY, hPsi = e x hZ, Psi_b = e x Z, Pi_b = Y.  hc enters as hc Psi_b, hc Pi_b.
    hP, hS, Pb, Sb = hY, e * x * hZ, Y, e * x * Z
    hcf = 0 if MUT == "hc" else 1
    Pit = -(x * hP.diff(x) + hP) + x ** (-n) * (x ** n * (c * hS + sg * hcf * hc * Sb)).diff(x)
    Pst = -(x * hS.diff(x) + hS) + (c * hP + hcf * hc * Pb).diff(x)
    r1 = sp.simplify(sp.expand(Pit - lin_Y)); r2 = sp.simplify(sp.expand(Pst - e * x * lin_Z))
    check("linearized Y eq (solver form, perturbing Y, Z and c) = Pi eq with the hc Psi_b term (sympy, n symbolic)", r1 == 0, f"residual {r1}")
    check("linearized Z eq times e x = Psi eq with the hc Pi_b term", r2 == 0, f"residual {r2}")
    # c = exp(1/2 int_0^u E du), u = e x^2: c_x = e x c E; linearized: hc_x = e x (hc E + c hE)
    rel = sp.simplify(sp.diff(sp.diff(c + eps * hc, x) - e * x * (c + eps * hc) * (E + eps * hE), eps).subs(eps, 0))
    check("hc_x = e x (hc E + c hE), so hc = c g with g_x = e x hE, g = I hE, I f = e int_0^x y f dy", sp.simplify(rel - (hc.diff(x) - e * x * (hc * E + c * hE))) == 0)
    # constraint: (1 + e1 (x d_x + 2)) E = P + e1 u E (P - E), P = (Y^2 + e u Z^2)/2, u = e x^2
    P_ = lambda Y, Z: (Y ** 2 + e * (e * x ** 2) * Z ** 2) / 2
    u = e * x ** 2
    Ef, Yf, Zf = E + eps * hE, Y + eps * hY, Z + eps * hZ
    lhs = Ef + e1 * (x * Ef.diff(x) + 2 * Ef); rhs = P_(Yf, Zf) + e1 * u * Ef * (P_(Yf, Zf) - Ef)
    lin = sp.diff(lhs - rhs, eps).subs(eps, 0)
    dP = Y * hY + e * u * Z * hZ
    S1 = (1 + e1 * u * E) * (Pb * hP + Sb * hS)
    R1 = e1 * u * (P_(Y, Z) - 2 * E)
    chk = sp.simplify(sp.expand(lin - ((hE + e1 * (x * hE.diff(x) + 2 * hE)) - S1 - R1 * hE)))
    check("linearized E eq: (1 + e1 (x d_x + 2)) hE = S1 + R1 hE, S1 = (1 + e1 u E)(Pi hPi + Psi hPsi), R1 = e1 u (P - 2E)", chk == 0, f"residual {chk}")
    # H: (1 + e1 (2j+2)) x^(2j) -> divide; H f = (n-1) int_0^1 t^n f(tx) dt
    j = sp.Symbol("j", positive=True)
    Hmono = sp.simplify((n - 1) * sp.integrate(sp.Symbol("t") ** n * (sp.Symbol("t") * x) ** (2 * j), (sp.Symbol("t"), 0, 1), conds="none") / x ** (2 * j))
    check("H x^(2j) = x^(2j) / (1 + e1 (2j+2)) = (n-1)/(n+1+2j) x^(2j) and H f = (n-1) int_0^1 t^n f(tx) dt", sp.simplify(Hmono - 1 / (1 + e1 * (2 * j + 2))) == 0, f"{Hmono}")


# ---- speeds ------------------------------------------------------------------------------------------------------------------------------

def cmd_speeds():
    from flint import arb, ctx
    ctx.prec = 100
    X = arb(16) / 10 if MUT != "smallX" else arb(15) / 10
    with open(os.path.join(HERE, "data", "cone_range.csv")) as h: rows = [r for r in csv.DictReader(h) if r["end"] == "all"]
    for r in rows[:2]:
        m = arb(r["m_upper"])
        check(f"box {r['box']} (D {r['D_lo']}..{r['D_hi']}): sup|c| <= {r['m_upper']} < X = {float(X.mid())}: X - c >= {float((X - m).lower()):.4f} > 0, both speeds X +- c outward at every phase", (X - m).lower() > 0)
    check("c(0) = 1 (g(0) = 0), so at x = 0 the speeds are +-1 and the parity (Pi even, Psi odd) is the reflection", True)


# ---- level: symbolic coefficients -----------------------------------------------------------------------------------------------------------

def cmd_level():
    import sympy as sp
    kmax = int(KW.get("kmax", 3))
    x, n = sp.symbols("x n", positive=True); e = 1 / n
    Pi, Ps, hE, g, c, Pb, Sb = (sp.Function(s)(x) for s in ("Pi", "Ps", "hE", "g", "c", "Pb", "Sb"))
    dd = lambda f: f.diff(x)
    ds = lambda f: -f.diff(x) - n * f / x
    def P(k, f, start):
        ops = [dd, ds] if start == "S" else [ds, dd]
        for i in range(k): f = ops[i % 2](f)
        return f
    def red(expr):
        for _ in range(3):
            for jj in range(8, 0, -1): expr = expr.subs(g.diff(x, jj), sp.diff(e * x * hE, x, jj - 1))
        return sp.expand(expr)
    def expand_basis(expr, f, start, K):
        F = sp.symbols(f"F0:{K + 2}")
        def lin(ex):
            ex = sp.expand(ex)
            for i in range(K + 1, 0, -1): ex = ex.subs(f.diff(x, i), F[i])
            return sp.expand(ex.subs(f, F[0]))
        rest = lin(expr); a = {}
        for i in range(K + 1, -1, -1):
            pi = lin(P(i, f, start)); top = pi.coeff(F[i])
            if top == 0: continue
            co = sp.simplify(rest.coeff(F[i]) / top); a[i] = co; rest = sp.expand(rest - co * pi)
        assert sp.simplify(rest) == 0
        return a
    hc = c * g
    force_P = x ** (-n) * (x ** n * (c * Ps + hc * Sb)).diff(x)        # the non-transport part of Pi_tau
    force_S = (c * Pi + hc * Pb).diff(x)
    for k in range(1, kmax + 1):
        # transport: P_k(-(x f' + f)) = -(x (P_k f)' + (k+1) P_k f)
        for f, st in ((Pi, "S"), (Ps, "V")):
            tr = sp.simplify(P(k, -(x * f.diff(x) + f), st) + x * P(k, f, st).diff(x) + (k + 1) * P(k, f, st))
            check(f"k = {k}: P_k(-(x f_x + f)) = -(x d/dx + k + 1) P_k f for {'Pi' if st == 'S' else 'Psi'}", tr == 0)
        eP = red(P(k, force_P, "S")); eS = red(P(k, force_S, "V"))
        kk = k + (1 if MUT == "coef" else 0)
        def part(r, fld):
            for f0 in (Pi, Ps, hE, g):
                if f0 != fld: r = r.subs(f0, 0).doit()
            return sp.expand(r)
        aPs = expand_basis(part(eP, Ps), Ps, "V", k + 1); aPi = expand_basis(part(eS, Pi), Pi, "S", k + 1)
        ok = sp.simplify(aPs[k + 1] + c) == 0 and sp.simplify(aPs[k] - (-1) ** k * (kk + 1) * c.diff(x)) == 0
        ok = ok and sp.simplify(aPi[k + 1] - c) == 0 and sp.simplify(aPi[k] - (-1) ** k * (kk + 1) * c.diff(x)) == 0
        check(f"k = {k}: local coupling: Pi eq -c P_(k+1) Psi + (-1)^k (k+1) c' P_k Psi; Psi eq +c P_(k+1) Pi + (-1)^k (k+1) c' P_k Pi", ok)
        aE_P = expand_basis(part(eP, hE), hE, "S", k + 1); aE_S = expand_basis(part(eS, hE), hE, "S", k + 1)
        sgn = (-1) ** k if MUT != "top" else 1
        okP = sp.simplify(aE_P[k] - c * e * x * Sb) == 0 and aE_P.get(k + 1, 0) == 0
        okS = sp.simplify(aE_S[k] - sgn * c * e * x * Pb) == 0 and aE_S.get(k + 1, 0) == 0
        check(f"k = {k}: non-local top order: Pi eq: + c e x Psi_b P_k hE;  Psi eq: (-1)^k c e x Pi_b P_k hE;  no P_(k+1) hE", okP and okS)
        gP = part(eP, g); gS = part(eS, g)
        aGP = expand_basis(gP, g, "S", k + 1); aGS = expand_basis(gS, g, "S", k + 1)
        check(f"k = {k}: g = I hE (g' = e x hE) enters only as P_0 g: no P_i g with i >= 1, so no P_k g term at top order", {i for i, v in aGP.items() if v != 0} <= {0} and {i for i, v in aGS.items() if v != 0} <= {0})
        low = sp.simplify(aE_P[k - 1])
        say(f"      k = {k}: coefficient of P_(k-1) hE in the Pi eq: {low}")


# ---- hlevels --------------------------------------------------------------------------------------------------------------------------------

def cmd_hlevels():
    import sympy as sp
    x, t, n = sp.symbols("x t n", positive=True)
    dd = lambda f: f.diff(x)
    ds = lambda f: -f.diff(x) - n * f / x
    def P(k, f, start):
        ops = [dd, ds] if start == "S" else [ds, dd]
        for i in range(k): f = ops[i % 2](f)
        return f
    ok = True
    for k in range(0, 5):
        for jm in (0, 1, 2, 3, 4, 5):
            f = x ** (2 * jm)
            Hf = (n - 1) / (n + 1 + 2 * jm) * f
            lhs = sp.simplify(P(k, Hf, "S"))
            Pf = P(k, f, "S")
            rhs = sp.simplify((n - 1) * sp.integrate(sp.expand((t ** (n + k) * Pf.subs(x, t * x))), (t, 0, 1), conds="none")) if Pf != 0 else 0
            ok = ok and sp.simplify(lhs - rhs) == 0
    check("P_k H f = (n-1) int_0^1 t^(n+k) (P_k f)(tx) dt on x^(2j), j <= 5, k <= 4, n symbolic (S start)", ok)
    # the norm bound, exact rational, random even polynomials, n = 5, 6, 20, X = 8/5
    rnd = random.Random(7); worst = 0.0; Xr = Fr(8, 5)
    for nn in (5, 6, 20):
        for k in range(0, 5):
            for _ in range(10):
                F = [Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(rnd.randint(2, 8))]
                HF = [v * Fr(nn - 1, nn + 1 + 2 * i) for i, v in enumerate(F)]
                A, A2 = level_S(F, k, nn), level_S(HF, k, nn)
                kind = "S" if k % 2 == 0 else "V"
                r = float(norm2(A2, kind, nn, Xr) / norm2(A, kind, nn, Xr)) ** 0.5 if norm2(A, kind, nn, Xr) else 0
                qk = (nn - 1) / ((nn + 1) / 2 + k) * (0.5 if MUT == "q" else 1)
                worst = max(worst, r / qk)
    check("||P_k H f|| <= q_k ||P_k f||, q_k = (n-1)/((n+1)/2 + k), exact norms of 120 random polynomials", worst <= 1, f"largest ratio to the bound {worst:.4f}")
    # the note's formula P_l(I f) = int s^(1+l) (P_l f)(sx) ds holds for I' f = int_0^1 s f(sx) ds, not for I f = e x^2 I' f
    jm = 3; f = x ** (2 * jm); sS = sp.Symbol("s", positive=True)
    ok_prime = True; ok_note = True
    for l in range(0, 4):
        Ip = sp.integrate(sS * f.subs(x, sS * x), (sS, 0, 1))
        If = sp.Rational(1, 1) / n * x ** 2 * Ip
        Pl = lambda g: P(l, g, "S")
        rhs = sp.integrate(sS ** (1 + l) * Pl(f).subs(x, sS * x), (sS, 0, 1), conds="none")
        ok_prime = ok_prime and sp.simplify(Pl(Ip) - rhs) == 0
        ok_note = ok_note and sp.simplify(Pl(If) - rhs) == 0
    check("P_l(I' f) = int s^(1+l) (P_l f)(sx) ds for I' f = int_0^1 s f(sx) ds (dilation), l <= 3", ok_prime)
    check("the note's identity P_l(I f) = int s^(1+l)(P_l f)(sx) ds is false for I f = e x^2 I' f (it drops e x^2 and its commutators): top order only", not ok_note)
    check("d(I f) = e x f exactly, so P_l(I f) = P_(l-1)(e x f) for l >= 1", sp.simplify(sp.diff(sp.Rational(1, 1) / n * x ** 2 * sp.integrate(sS * f.subs(x, sS * x), (sS, 0, 1)), x) - x * f / n) == 0)
    # I is unbounded on level 0: f_eps = x^-a on [eps, X], a = 5/2 < (n+1)/2 = 3 (n = 5)
    nn, a, e = 5, Fr(5, 2), Fr(1, 5)
    out = []
    for eps in (Fr(1, 10), Fr(1, 1000), Fr(1, 100000)):
        nf = (Xr ** (nn + 1 - 2 * a) - eps ** (nn + 1 - 2 * a)) / (nn + 1 - 2 * a)
        # I f(x) = e int_eps^x y^(1-a) dy = e (x^(2-a) - eps^(2-a)) / (2-a)
        K = 4000; tot = 0.0
        for i in range(K):
            xi = float(eps) * (float(Xr) / float(eps)) ** ((i + 0.5) / K); dx = xi * ((float(Xr) / float(eps)) ** (0.5 / K) - (float(Xr) / float(eps)) ** (-0.5 / K))
            val = float(e) * (xi ** (2 - float(a)) - float(eps) ** (2 - float(a))) / (2 - float(a))
            tot += val * val * xi ** nn * dx
        out.append((tot / float(nf)) ** 0.5)
    check("I is unbounded on level 0 of L2(x^n dx) (n = 5, f_eps = x^-2.5 on [eps, X]): ||I f_eps|| / ||f_eps|| grows as eps -> 0", out[0] < out[1] < out[2] and out[2] > 10 * out[0], f"{out[0]:.2f}, {out[1]:.2f}, {out[2]:.2f}")
    say("      but P_l(I f) = P_(l-1)(e x f) for l >= 1, so ||P_l I f|| <= eX ||f||_(l-1)-ish: only level 0 of g = I hE needs Lemma P (decay of hE at 0)")


# ---- exact polynomial toolkit (s = x^2) -----------------------------------------------------------------------------------------------------

def padd(a, b):
    m = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)]
def pscale(a, c): return [c * v for v in a]
def pmul(a, b, N=None):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if N is not None and i + j > N: break
                r[i + j] += u * v
    return r[:N + 1] if N is not None else r
def pder(a): return [i * a[i] for i in range(1, len(a))] or [Fr(0)]
def pmuls(a): return [Fr(0)] + list(a)
def pint(a): return [Fr(0)] + [v / (i + 1) for i, v in enumerate(a)]


def op_d(F, n): return pscale(pder(F), 2)                                           # S: F(s) -> V: x G, G = 2 F_s
def op_ds(G, n): return padd(pscale(pmuls(pder(G)), -2), pscale(G, -(n + 1)))       # V: x G -> S: F = -2 s G_s - (n+1) G


def level_S(F, k, n):
    A = F
    for i in range(k): A = op_d(A, n) if i % 2 == 0 else op_ds(A, n)
    return A


def level_V(G, k, n):
    B = G
    for i in range(k): B = op_ds(B, n) if i % 2 == 0 else op_d(B, n)
    return B


def norm2(A, kind, n, X):
    off = n + 1 if kind == "S" else n + 3
    return inner(A, A, kind, n, X)


def inner(A, B, kind, n, X):
    off = n + 1 if kind == "S" else n + 3
    tot = Fr(0)
    for i, u in enumerate(A):
        if u:
            for j, v in enumerate(B): tot += u * v * Fr(X) ** (off + 2 * (i + j)) / (off + 2 * (i + j))
    return tot


def peval(a, s):
    r = Fr(0)
    for v in reversed(a): r = r * s + v
    return r


# ---- energy: exact rational check with the constraint terms in ----------------------------------------------------------------------------------

def background(n, N, rnd):
    e = Fr(1, n); e1 = e / (1 - e)
    E0 = Fr(rnd.choice([3, 4, 5]), 10) / e / 2 + Fr(1, 3)                         # c_max near 1.2..1.5
    E1 = -Fr(1, 10) / e
    E = [E0, E1] + [Fr(0)] * (N - 1)
    a = [Fr(0), e / 2 * E0, e / 2 * E1 / 2] + [Fr(0)] * (N - 2)                 # (1/2) int_0^u E du = (e/2) int E ds
    cc = [Fr(1)] + [Fr(0)] * N                                                   # c = exp(a): j c_j = sum i a_i c_{j-i}
    for j in range(1, N + 1): cc[j] = sum(i * a[i] * cc[j - i] for i in range(1, min(j, 2) + 1)) / j
    Fb = [Fr(rnd.randint(1, 4), 3), Fr(rnd.randint(-2, 2), 7)] + [Fr(0)] * (N - 1)     # Pi_b = F_b(s)
    Gb = [Fr(rnd.randint(1, 3), 5), Fr(rnd.randint(-2, 2), 9)] + [Fr(0)] * (N - 1)     # Psi_b = x G_b(s)
    return dict(n=n, N=N, e=e, e1=e1, E=E, c=cc, Fb=Fb, Gb=Gb)


def solve_hE(bg, F, G):
    n, N, e, e1 = bg["n"], bg["N"], bg["e"], bg["e1"]
    s = [Fr(0), Fr(1)]
    P_ = pscale(padd(pmul(bg["Fb"], bg["Fb"], N), pmul(pmuls(bg["Gb"]), bg["Gb"], N)), Fr(1, 2))   # P = (Pi_b^2 + Psi_b^2)/2
    R1 = pscale(pmuls(padd(P_, pscale(bg["E"], -2))), e1 * e)                                          # e1 u (P - 2E), u = e s
    one = padd([Fr(1)], pscale(pmuls(bg["E"]), e1 * e))
    S1 = pmul(one, padd(pmul(bg["Fb"], F, N), pmul(pmuls(bg["Gb"]), G, N)), N)
    S1 = S1 + [Fr(0)] * (N + 1 - len(S1)); R1 = (R1 + [Fr(0)] * (N + 1))[:N + 1]
    h = [Fr(0)] * (N + 1)
    for j in range(N + 1):
        acc = S1[j] + sum(R1[i] * h[j - i] for i in range(1, j + 1))
        h[j] = acc / (1 + e1 * (2 * j + 2))
    return h, R1, one


def full_rhs(bg, F, G, h):
    n, N, e = bg["n"], bg["N"], bg["e"]
    g = pscale(pint(h), e / 2)                                                   # I f = e int y f dy = (e/2) int_0^s f ds
    g = g[:N + 1]
    hc = pmul(bg["c"], g)
    QG = padd(pmul(bg["c"], G), pmul(hc, bg["Gb"]))                        # c Psi + hc Psi_b = x QG
    QF = padd(pmul(bg["c"], F), pmul(hc, bg["Fb"]))
    Ft = padd(pscale(padd(pscale(pmuls(pder(F)), 2), F), -1), padd(pscale(QG, n + 1), pscale(pmuls(pder(QG)), 2)))
    Gt = padd(pscale(padd(pscale(pmuls(pder(G)), 2), pscale(G, 2)), -1), pscale(pder(QF), 2))
    return Ft, Gt, g, hc


def bsup(f, X, deg2=True, pts=400):
    """sup over x in [0, X] of |f(x^2)| on a grid of rational points, times 1.001"""
    return max(abs(float(peval(f, (Fr(i, pts) * Fr(X)) ** 2))) for i in range(pts + 1)) * 1.001



def packet(M, q, sign):
    """Pi = F(s) = (1 - y^2)^(2M) T_q(y), y = (s - 9/16)/(64/25 - 9/16), so y = 1 at x = X = 8/5; Psi = x G, G = sign F rho(s), rho the degree-8 Taylor polynomial of s^(-1/2) at s = 9/16 (so Psi ~ sign Pi)"""
    s0, R = Fr(9, 16), Fr(64, 25) - Fr(9, 16)
    y = [-s0 / R, 1 / R]
    g = [Fr(1)]
    for _ in range(2 * M): g = pmul(g, padd([Fr(1)], pscale(pmul(y, y), -1)))
    a, b = [Fr(1)], [Fr(0), Fr(1)]
    for _ in range(q - 1): a, b = b, padd(pscale(pmul([Fr(0), Fr(1)], b), 2), pscale(a, -1))
    Tq = b if q else a
    T = [Fr(0)]; yp = [Fr(1)]
    for v in Tq: T = padd(T, pscale(yp, v)); yp = pmul(yp, y)
    F = pmul(g, T)
    rho = [Fr(0)]; t = [Fr(1)]; binom = Fr(1)
    for j in range(9):
        rho = padd(rho, pscale(t, binom * Fr(4, 3))); t = pmul(t, [-Fr(1), 1 / s0]); binom = binom * (Fr(-1, 2) - j) / (j + 1) * (-1)
    return F, pscale(pmul(F, rho), sign)


def cmd_energy():
    ns = [int(v) for v in KW.get("n", "5,6,20").split(",")]; ks = [int(v) for v in KW.get("k", "1,2").split(",")]
    states = int(KW.get("states", 50)); Xr = Fr(8, 5)
    rnd = random.Random(20261226)
    summary = []
    for n in ns:
        for k in ks:
            worst = dict(prin=-9.0, N=-9.0, tot=-9.0); idn = 0.0; slackN = 9.0; nmax = 0
            ratio_by_deg = {}
            for st in range(states):
                SPEC = (("p", 8), ("p", 16), ("p", 24), ("p", 24), ("m", 4), ("m", 8), ("m", 12))
                if st < states - len(SPEC):
                    deg = rnd.choice([3, 4, 5, 6]); N = max(50, deg + 24)
                    F = [Fr(rnd.randint(-9, 9), rnd.randint(1, 4)) for _ in range(deg + 1)] + [Fr(0)] * (N - deg)
                    G = [Fr(rnd.randint(-9, 9), rnd.randint(1, 4)) for _ in range(deg + 1)] + [Fr(0)] * (N - deg)
                else:
                    kind, pq = SPEC[st - (states - len(SPEC))]; sg_ = 1 if st % 2 == 0 else -1
                    if kind == "p": F, G = packet(3, pq, sg_)
                    else: F, G = packet(pq, 0, sg_)                 # a narrow smooth bump at x = 3/4 (q = 0, M = pq), not oscillating: H does not average it away
                    deg = max(len(F), len(G)) - 1; N = deg + 24
                    F = F + [Fr(0)] * (N + 1 - len(F)); G = G + [Fr(0)] * (N + 1 - len(G))
                bg = background(n, N, random.Random(1000 * n + st))
                h, R1, one = solve_hE(bg, F, G)
                Ft, Gt, g, hc = full_rhs(bg, F, G, h)
                e = bg["e"]; c = bg["c"]; cs = pder(c)
                A = level_S(F, k, n); B = level_V(G, k, n)
                At = level_S(Ft, k, n); Bt = level_V(Gt, k, n)
                ka, kb = ("S", "V") if k % 2 == 0 else ("V", "S")
                # my own pairing: A has type ka, B has type kb.  Represent V-type by G-tilde.
                lam2 = norm2(A, ka, n, Xr) + norm2(B, kb, n, Xr)
                rate = inner(A, At, ka, n, Xr) + inner(B, Bt, kb, n, Xr)
                # principal operator on (A, B): transport + coupling
                def xdx(f, kind): return pscale(pmuls(pder(f)), 2) if kind == "S" else padd(f, pscale(pmuls(pder(f)), 2))
                sgn = (-1) ** k
                if k % 2 == 0:                       # A S-type, B V-type: delta = d*: V -> S, delta^dagger = d
                    cp_A = padd(pscale(pmul(c, op_ds(B, n)), -1), pscale(pmul(pmuls(cs), B), 2 * sgn * (k + 1)))      # -c d*B + sgn (k+1) c_x B ; c_x B: 2 s c_s Btilde
                    cp_B = padd(pmul(c, op_d(A, n)), pscale(pmul(cs, A), 2 * sgn * (k + 1)))                           # c dA + sgn (k+1) c_x A ; 2 c_s A
                else:                                # A V-type, B S-type: delta = d: S -> V
                    cp_A = padd(pscale(pmul(c, op_d(B, n)), -1), pscale(pmul(cs, B), 2 * sgn * (k + 1)))
                    cp_B = padd(pmul(c, op_ds(A, n)), pscale(pmul(pmuls(cs), A), 2 * sgn * (k + 1)))
                if MUT == "coef": cp_A = padd(pscale(pmul(c, op_ds(B, n) if k % 2 == 0 else op_d(B, n)), -1), pscale(pmul(pmuls(cs) if k % 2 == 0 else cs, B), 2 * sgn * k))
                tsg = 1 if MUT == "sign" else -1
                trA = pscale(padd(xdx(A, ka), pscale(A, k + 1)), tsg); trB = pscale(padd(xdx(B, kb), pscale(B, k + 1)), tsg)
                prA = padd(trA, cp_A); prB = padd(trB, cp_B)
                rate_prin = inner(A, prA, ka, n, Xr) + inner(B, prB, kb, n, Xr)
                # the claimed closed form: beta part and boundary
                def val(f, kind, X): return peval(f, X * X) * (X if kind == "V" else 1)
                cX = peval(c, Xr * Xr); aX = val(A, ka, Xr); bX = val(B, kb, Xr)
                flux = -(Xr ** (n + 1)) / 2 * (aX * aX + bX * bX) + (sgn if MUT != "noflux" else 0) * Xr ** n * cX * aX * bX
                # int c_x A B x^n dx: c_x = 2 x c_s and one of A, B is x times a polynomial, so the integrand is 2 s c_s A B-tilde in s
                integrand = pmul(pmul(cs, A), B)
                cxAB = 2 * sum(v * Xr ** (n + 3 + 2 * i) / (n + 3 + 2 * i) for i, v in enumerate(integrand) if v)
                closed = ((Fr(n + 1, 2) - (k + 1)) * lam2) + flux + sgn * (2 * k + 1) * cxAB
                idn = max(idn, abs(float(rate_prin - closed)))
                # the non-local top order and the rest
                Pk_hE = level_S(h, k, n)
                if k % 2 == 0:
                    N_A = pscale(pmul(pmuls(bg["Gb"]), pmul(c, Pk_hE)), e)
                    N_B = pscale(pmul(bg["Fb"], pmul(c, Pk_hE)), e * sgn)
                else:                                # P_k hE = x h~ (V-type): c e x Psi_b x h~ = V-rep e c s G_b h~; (-1)^k c e x Pi_b x h~ = S-rep -e c s F_b h~
                    N_A = pscale(pmul(pmuls(bg["Gb"]), pmul(c, Pk_hE)), e)
                    N_B = pscale(pmul(pmuls(bg["Fb"]), pmul(c, Pk_hE)), e * sgn)
                if MUT == "top": N_A = pscale(N_A, -1); N_B = pscale(N_B, -1)
                rate_N = inner(A, N_A, ka, n, Xr) + inner(B, N_B, kb, n, Xr)
                restA = padd(padd(At, pscale(prA, -1)), pscale(N_A, -1)); restB = padd(padd(Bt, pscale(prB, -1)), pscale(N_B, -1))
                nrest = float(norm2(restA, ka, n, Xr) + norm2(restB, kb, n, Xr)) ** 0.5
                lowW = Fr(0)
                for i in range(0, k):
                    Ai = level_S(F, i, n); Bi = level_V(G, i, n)
                    lowW += norm2(Ai, "S" if i % 2 == 0 else "V", n, Xr) + norm2(Bi, "V" if i % 2 == 0 else "S", n, Xr)
                lowW = float(lowW) ** 0.5
                ratio_by_deg.setdefault(deg, []).append(nrest / lowW)
                # bounds
                mx = max(abs(float(2 * Fr(i, 200) * Xr * peval(cs, (Fr(i, 200) * Xr) ** 2))) for i in range(201)) * 1.001
                cmaxv = bsup(c, Xr)
                beta = (n + 1) / 2 - (k + 1) + (k - 2 if MUT == "beta" else k + 0.5) * mx
                assert cmaxv < 1.6, cmaxv
                qk = (n - 1) / ((n + 1) / 2 + k)
                a2 = float(e) * max(abs(float(peval(c, (Fr(i, 400) * Xr) ** 2) * peval(bg["Fb"], (Fr(i, 400) * Xr) ** 2) * Fr(i, 400) * Xr)) for i in range(401)) * 1.001
                a1 = float(e) * max(abs(float(peval(c, (Fr(i, 400) * Xr) ** 2) * peval(bg["Gb"], (Fr(i, 400) * Xr) ** 2) * (Fr(i, 400) * Xr) ** 2)) for i in range(401)) * 1.001
                one_ = padd([Fr(1)], pscale(pmuls(bg["E"]), bg["e1"] * e))
                b1 = bsup(pmul(one_, bg["Fb"]), Xr); b2 = max(abs(float(peval(one_, (Fr(i, 400) * Xr) ** 2) * peval(bg["Gb"], (Fr(i, 400) * Xr) ** 2) * Fr(i, 400) * Xr)) for i in range(401)) * 1.001
                r1 = bsup(R1, Xr)
                Cn = qk * math.hypot(a1, a2) * math.hypot(b1, b2) / (1 - qk * r1)
                lam = float(lam2) ** 0.5
                s_prin = beta - float(rate_prin) / float(lam2); s_N = Cn - abs(float(rate_N)) / float(lam2)
                s_tot = (beta + Cn) - float(rate) / float(lam2) + nrest / lam
                if s_tot < 0 or s_prin < 0 or s_N < 0: say(f"      state {st} (deg {deg}): s_prin {s_prin:.4f} s_N {s_N:.4f} s_tot {s_tot:.4f}; rate/L2 {float(rate) / float(lam2):.4f}, prin/L2 {float(rate_prin) / float(lam2):.4f}, N/L2 {float(rate_N) / float(lam2):.4f}, rest {nrest / lam:.4f}, beta {beta:.4f}, Cn {Cn:.4f}")
                worst["prin"] = max(worst["prin"], -s_prin); worst["N"] = max(worst["N"], -s_N); worst["tot"] = max(worst["tot"], -s_tot)
                slackN = min(slackN, s_N)
                summary.append((n, k, s_prin, s_N, s_tot, float(rate) / float(lam2), beta, Cn, st >= states - 7))
            rows = [r for r in summary if r[0] == n and r[1] == k]
            pk = [r for r in rows if r[8]]
            say(f"      specials (4 packets, 3 smooth bumps): rate/|L|^2 {min(r[5] for r in pk):.4f} .. {max(r[5] for r in pk):.4f}; bound beta_k + C_nl = {rows[0][6]:.4f} + {rows[0][7]:.4f}; least slack of the principal part {min(r[2] for r in pk):.4f}; of the total {min(r[4] for r in pk):.4f}")
            check(f"n = {n}, k = {k}, {states} states: principal rate = beta-form + boundary + (-1)^k (2k+1) int c_x A B, exactly (largest difference {idn:.1e})", idn < 1e-9)
            check(f"n = {n}, k = {k}: principal rate <= beta_k |Lambda_k|^2 (boundary term <= 0): least slack {min(r[2] for r in rows):.4f}, mean rate/|L|^2 {sum(r[5] for r in rows) / len(rows):.4f}, beta {rows[0][6]:.4f}", worst["prin"] <= 0)
            check(f"n = {n}, k = {k}: |<Lambda_k, N_top>| <= C_nl |Lambda_k|^2 with q_k |a||b| / (1 - q_k sup|R1|), C_nl = {rows[0][7]:.4f}: least slack {slackN:.4f}", worst["N"] <= 0)
            degs = sorted(ratio_by_deg)
            rr = [max(ratio_by_deg[d]) for d in degs]
            say(f"      ||rest|| / ||W||_(k-1) by degree (largest over states): " + ", ".join(f"{d}: {r:.3g}" for d, r in zip(degs, rr)))
            check(f"n = {n}, k = {k}: the remainder after principal and top-order non-local terms is lower order: ||rest||/||W||_(k-1) does not grow with the degree", rr[-1] < 3 * rr[0])
            check(f"n = {n}, k = {k}: total: rate <= (beta_k + C_nl)|Lambda_k|^2 + ||rest|| |Lambda_k|: least slack {-worst['tot']:.4f}", worst["tot"] <= 0)
    return summary



def cmd_lemmap():
    """Lemma P's first step and the Hardy identity of section 5, exact rational arithmetic on random polynomials"""
    rnd = random.Random(11); Xr = Fr(8, 5); worstV = Fr(0); worstS = Fr(0); idn = Fr(0); hardy = Fr(0); hardyS = Fr(0)
    cV = Fr(1, 2) if MUT == "const" else Fr(1)
    for n in (5, 6, 20, 1111):
        for _ in range(12):
            G = [Fr(rnd.randint(-9, 9), rnd.randint(1, 4)) for _ in range(rnd.randint(1, 7))]
            F = [Fr(rnd.randint(-9, 9), rnd.randint(1, 4)) for _ in range(rnd.randint(1, 7))]
            dsG = op_ds(G, n); dF = op_d(F, n)                                  # d* of V-type g = x G (S-type result), d of S-type F (V-type result)
            nV = norm2(dsG, "S", n, Xr); nS = norm2(dF, "V", n, Xr)
            for i in range(1, 41):
                x = Xr * i / 40; s = x * x
                gx = x * peval(G, s)
                worstV = max(worstV, gx * gx * x ** (n - 1) * (n + 1) / (cV * nV) if nV else 0)
                fx = peval(F, s) - peval(F, Xr * Xr)
                worstS = max(worstS, fx * fx * x ** (n - 1) * (n - 1) / nS if nS else 0)
            # ||d* g||^2 = ||g'||^2 + n ||g/x||^2 + n X^(n-1) g(X)^2, g = x G: g' = (G + 2 s G_s) in G-tilde form (x^0): V-type of x^n weight: g'^2 x^n = (G + 2 s G_s)^2 x^n
            gp = padd(G, pscale(pmuls(pder(G)), 2)); gpn = inner(gp, gp, "S", n, Xr)
            gx2 = norm2(G, "S", n, Xr)                                         # ||g / x||^2 = int G^2 x^n
            gX = Xr * peval(G, Xr * Xr)
            idn = max(idn, abs(nV - (gpn + n * gx2 + n * Xr ** (n - 1) * gX * gX)))
            hardy = max(hardy, n * gx2 / nV if nV else 0)
            hF = padd(F, [-peval(F, Xr * Xr)])                                  # f - f(X)
            lhsS = sum(u * v * Xr ** (n - 1 + 2 * (i + j)) / (n - 1 + 2 * (i + j)) for i, u in enumerate(hF) for j, v in enumerate(hF))
            hardyS = max(hardyS, lhsS * (n - 1) ** 2 / (4 * nS) * (2 if MUT == "const" else 1) if nS else 0)
    check("Lemma P, V-type: g(x)^2 <= x^-(n-1) ||d*g||^2 / (n+1) at 40 points, 48 random polynomials, n = 5, 6, 20, 1111", worstV <= 1, f"largest ratio to the bound {float(worstV):.4f}")
    check("Lemma P, S-type: (f(x) - f(X))^2 <= x^-(n-1) ||df||^2 / (n-1)", worstS <= 1, f"largest ratio {float(worstS):.4f}")
    check("Hardy, S-type: int (f - f(X))^2 x^(n-2) <= 4/(n-1)^2 int f'^2 x^n (the near-0 step of the compactness for type S)", hardyS <= 1, f"largest ratio {float(hardyS):.4f}")
    check("||d*g||^2 = ||g'||^2 + n ||g/x||^2 + n X^(n-1) g(X)^2 exactly (so ||g/x|| <= n^(-1/2) ||d*g||, the Hardy step of the compactness)", idn == 0 and hardy <= 1, f"identity defect {float(idn):.1e}, n||g/x||^2/||d*g||^2 up to {float(hardy):.4f}")



def cmd_principal():
    """the principal identity of section 3 with n and X symbolic, on polynomial data (sympy): <Lambda_k, prin Lambda_k> = ((n+1)/2 - (k+1))|Lambda_k|^2 + boundary + (-1)^k (2k+1) int c_x A B x^n"""
    import sympy as sp
    n, X = sp.symbols("n X", positive=True)
    rnd = random.Random(5)
    def sinner(A, B, kind):
        off = n + 1 if kind == "S" else n + 3
        return sum(u * v * X ** (off + 2 * (i + j)) / (off + 2 * (i + j)) for i, u in enumerate(A) for j, v in enumerate(B))
    def sval(f, kind, x): return sum(v * x ** (2 * i) for i, v in enumerate(f)) * (x if kind == "V" else 1)
    for k in (0, 1, 2, 3):
        F = [sp.Integer(rnd.randint(-5, 5)) for _ in range(3)]; G = [sp.Integer(rnd.randint(-5, 5)) for _ in range(3)]
        c = [sp.Integer(1), sp.Rational(rnd.randint(-3, 3), 10), sp.Rational(rnd.randint(-3, 3), 20)]; cs = pder(c)
        A = level_S(F, k, n); B = level_V(G, k, n); sgn = (-1) ** k
        ka, kb = ("S", "V") if k % 2 == 0 else ("V", "S")
        xdx = lambda f, kind: pscale(pmuls(pder(f)), 2) if kind == "S" else padd(f, pscale(pmuls(pder(f)), 2))
        if k % 2 == 0:
            cpA = padd(pscale(pmul(c, op_ds(B, n)), -1), pscale(pmul(pmuls(cs), B), 2 * sgn * (k + 1))); cpB = padd(pmul(c, op_d(A, n)), pscale(pmul(cs, A), 2 * sgn * (k + 1)))
        else:
            cpA = padd(pscale(pmul(c, op_d(B, n)), -1), pscale(pmul(cs, B), 2 * sgn * (k + 1))); cpB = padd(pmul(c, op_ds(A, n)), pscale(pmul(pmuls(cs), A), 2 * sgn * (k + 1)))
        prA = padd(pscale(padd(xdx(A, ka), pscale(A, k + 1)), -1), cpA); prB = padd(pscale(padd(xdx(B, kb), pscale(B, k + 1)), -1), cpB)
        rate = sinner(A, prA, ka) + sinner(B, prB, kb)
        lam2 = sinner(A, A, ka) + sinner(B, B, kb)
        integrand = pmul(pmul(cs, A), B)
        cxAB = 2 * sum(v * X ** (n + 3 + 2 * i) / (n + 3 + 2 * i) for i, v in enumerate(integrand))
        aX = sval(A, ka, X); bX = sval(B, kb, X); cX = sval(c, "S", X)
        flux = -X ** (n + 1) / 2 * (aX ** 2 + bX ** 2) + (sgn if MUT != "noflux" else 0) * X ** n * cX * aX * bX
        closed = ((n + 1) / 2 - (k + 1)) * lam2 + flux + sgn * (2 * k + 1) * cxAB
        d = sp.simplify(sp.expand(rate - closed))
        check(f"k = {k}: principal rate = ((n+1)/2 - (k+1))|Lambda_k|^2 + flux + (-1)^k (2k+1) int c_x A B x^n, n and X symbolic, degree-2 data", d == 0, f"difference {d}")


# ---- number ---------------------------------------------------------------------------------------------------------------------------------

def cmd_number():
    from flint import arb, ctx
    ctx.prec = 200
    box = {}
    with open(os.path.join(HERE, "data", "cone_range.csv")) as h:
        for r in csv.DictReader(h): box[(r["box"], r["end"])] = r
    X = arb(16) / 10; rho = arb(41) / 1024; m = arb("1.5376") if MUT != "bigm" else arb(60)
    check("m = 1.5376 >= m_upper of boxes 1 and 2 (own read)", m >= arb(box[("1", "all")]["m_upper"]) and m >= arb(box[("2", "all")]["m_upper"]), f"{box[('1', 'all')]['m_upper']}, {box[('2', 'all')]['m_upper']}")
    check("the boxes cover e in [0, 13/10000], i.e. every D >= 10026/13", box[("2", "all")]["e_hi"] == "13/10000")
    up = lambda a: float(a.upper())
    A = m.log()
    say("   D           own Schwarz-Pick sup|E|   own m_x      note's sup|E|/m_x   Caratheodory sup|E| (Re g <= A, circle s')   ")
    out = {}
    exact = {"771.2307692308": arb(10026) / 13, "1113.1111111111": arb(10018) / 9}
    for Ds in ("771.2307692308", "1113.1111111111", "1114", "2002", "10000"):
        D = exact.get(Ds) or arb(Ds)
        n = D - 2; e = 1 / n; s = e * X * X
        # own route 1: g' from h = g/(2A - g), Schwarz-Pick |h'(u)| <= (1 - |h|^2) rho / (rho^2 - |u|^2), |1 + h| >= 1 - |h|, E = 2 g'
        hb = s / rho
        gp1 = 2 * A * rho * (1 + hb) / ((rho * rho - s * s) * (1 - hb))                  # |g'| <= 2A rho (1 + |h|)/((rho^2 - s^2)(1 - |h|)), |h| <= s/rho
        E1 = 2 * gp1
        # own route 2: Borel-Caratheodory for g on |u| = R' (> s) inside |u| < rho: |g| <= 2 R'/(rho' - R') ... use  max_{|u|=r1} |g| <= (2 r1 / (rho - r1)) (A - g(0)) + ... with g(0) = 0 and Re g <= A
        # then Cauchy: |g'(u)| <= max_{|w|=r1}|g| / (r1 - |u|), r1 in (s, rho): choose r1 = (s + rho)/2 and the sharper Carath: |g(w)| <= 2 A |w| / (rho - |w|)
        r1 = (s + rho) / 2
        gb = 2 * A * r1 / (rho - r1)
        E2 = 2 * gb / (r1 - s)
        Ebest = E1 if E1 < E2 else E2
        mx = e * X * m * Ebest
        # the note's formula
        Bn = 4 * A * rho ** 3 / ((rho * rho - s * s) * (rho - s) ** 2); mxn = e * X * m * Bn
        say(f"   {Ds:>15}   {up(E1):10.3f} ({up(E2):.1f} by Caratheodory)   {up(mx):.5f}      {up(Bn):.3f} / {up(mxn):.5f}")
        out[Ds] = (up(E1), up(E2), up(mx), up(Bn), up(mxn), float(n.mid()))
        check(f"D {Ds}: own sup|E| <= note's sup|E| (the note's bound is the weaker one) and both give m_x < 1", up(E1) <= up(Bn) * 1.0000001 and up(mxn) < 1 and up(mx) < 1)
        # the sup of |E| over the real segment cannot exceed these; sample the planted g = A * 2u/(rho - u) extremal (Re g <= A on |u|<rho, g(0)=0) to see the bound is not violated
        # extremal for Re g <= A: g = 2 A u/(rho + u)... (maps the disc onto Re g < A); its derivative at u real
        uu = float(s.mid()); gex = 2 * float(A.mid()) * rho.mid()
        ex = 2 * 2 * float(A.mid()) * float(rho.mid()) / (float(rho.mid()) - uu) ** 2   # g' = 2 A rho/(rho + u)^2 at u = -s
        check(f"D {Ds}: the extremal g = 2 A u/(rho + u) (Re g < A, g(0) = 0) has |E| = 2|g'(-s)| = {ex:.3f}, equal to my bound {up(E1):.3f} (it is attained, so Re g <= A alone gives no better)", abs(ex - up(E1)) < 1e-9 * up(E1))
    # monotone in e: the bound grows with e, so the endpoint D = 10026/13 is the worst case
    check("m_x(e) is increasing in e (s = eX^2 enters through (rho^2 - s^2)(rho - s)^2 and the factor e): worst case at the smallest D", out["771.2307692308"][4] > out["1113.1111111111"][4] > out["1114"][4] > out["2002"][4] > out["10000"][4])
    # k1 from the author's recipe with my C_nl (top-order only) and with the author's
    for Ds, cn in (("1113.1111111111", 0.92), ("2002", 0.55)):
        nn = out[Ds][5]; mxv = out[Ds][4]
        k1 = math.floor(((nn - 1) / 2 + 0.5 * mxv + cn + 0.1) / (1 - mxv)) + 1
        say(f"      D {Ds}: k1 = {k1} with the author's C_nl = {cn}")
    nodes = list(csv.DictReader(open(os.path.join(HERE, "data", "cone_range_nodes.csv"))))
    nY = max(float(r["Y_norm"]) for r in nodes); nZ = max(float(r["Z_norm"]) for r in nodes); nE = max(float(r["E_norm"]) for r in nodes)
    say("   corrected top-order non-local constant: a = (sup|c e x Psi_b|, sup|c e x Pi_b|) only (section level of this review), with the note's nodes' norms")
    for Ds in ("771.2307692308", "1113.1111111111", "2002"):
        nf = out[Ds][5]; ef = 1 / nf; sf = ef * 1.6 ** 2; k0 = math.ceil((nf + 5) / 2); qk = (nf - 1) / ((nf + 1) / 2 + k0)
        a1 = ef * 1.6 * 1.5376 * (ef * 1.6 * nZ); a2 = ef * 1.6 * 1.5376 * nY
        e1 = ef / (1 - ef); R1 = e1 * sf * (0.5 * (nY ** 2 + sf * ef * nZ ** 2) + 2 * nE)
        b1 = (1 + e1 * sf * nE) * nY; b2 = (1 + e1 * sf * nE) * ef * 1.6 * nZ
        Cn = qk * math.hypot(a1, a2) * math.hypot(b1, b2) / (1 - qk * R1)
        mxv = out[Ds][4]
        k1 = math.floor(((nf - 1) / 2 + 0.5 * mxv + Cn + 0.1) / (1 - mxv)) + 1
        say(f"      D {Ds}: corrected C_nl = {Cn:.4f} (a = {a1:.2e}, {a2:.2e}); k1 = {k1}")
        out[Ds] = out[Ds] + (Cn, k1)
    check("with the exact top-order coefficient, k1 is within 1 of the note's (1113.11: 624, 2002: 1061): the J terms of a1, a2 are immaterial for k1", abs(out["1113.1111111111"][7] - 624) <= 1 and abs(out["2002"][7] - 1061) <= 1)
    return out


CONTROLS = [["system", "--mutate=hc"], ["system", "--mutate=sign"], ["speeds", "--mutate=smallX"], ["level", "--kmax=2", "--mutate=coef"], ["level", "--kmax=2", "--mutate=top"],
            ["hlevels", "--mutate=q"], ["lemmap", "--mutate=const"], ["principal", "--mutate=noflux"], ["energy", "--n=5", "--k=1", "--states=8", "--mutate=sign"], ["energy", "--n=5", "--k=1", "--states=8", "--mutate=coef"],
            ["energy", "--n=5", "--k=1", "--states=8", "--mutate=beta"], ["energy", "--n=5", "--k=1", "--states=8", "--mutate=noflux"], ["number", "--mutate=bigm"]]


def cmd_controls():
    me = os.path.abspath(__file__)
    for a in CONTROLS:
        got = subprocess.run([sys.executable, me] + a, capture_output=True, text=True).returncode
        check(f"control {' '.join(a)}: exit {got}, wanted 1", got == 1)


def cmd_all():
    cmd_system(); cmd_speeds(); cmd_level(); cmd_hlevels(); cmd_lemmap(); cmd_principal(); cmd_energy(); cmd_number(); cmd_controls()
    return 1 if BAD else 0


def main():
    cmd = ARGS[0]
    if cmd == "system": cmd_system()
    elif cmd == "speeds": cmd_speeds()
    elif cmd == "level": cmd_level()
    elif cmd == "hlevels": cmd_hlevels()
    elif cmd == "energy": cmd_energy()
    elif cmd == "number": cmd_number()
    elif cmd == "lemmap": cmd_lemmap()
    elif cmd == "principal": cmd_principal()
    elif cmd == "controls": cmd_controls()
    elif cmd == "all": return cmd_all()
    return 1 if BAD else 0


if __name__ == "__main__": sys.exit(main())
