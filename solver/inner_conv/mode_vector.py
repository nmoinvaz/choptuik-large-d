#!/usr/bin/env python3
"""mode_vector.py: modes of vector type (axial gravitational waves) on the echoing solution (#1335, proof/A_all_modes_vector.md).

A vector perturbation h_ai = r f_a V_i, h_ij = 2 r^2 H_T V_(ij) of the metric of a scalar-field spacetime has no scalar-field part (delta R_mn = kappa d(d_m phi d_n phi) = 0 in the vector sector). With F_a = f_a + r D_a H_T / k_V and
k_V^2 = l (l + n - 1) - 1, the equations are Kodama and Ishibashi's [hep-th/0305147, (5.10)-(5.12)] on a background that depends on time (checked here by brute force). F_a is r^(1-n) eps_ab D^b Omega with
    r^n D_a(r^-n D^a Omega) - (l - 1)(l + n) Omega / r^2 = 0           (l >= 2; at l = 1 the equation says r^(n+2) eps^ab D_a(F_b / r) = J is constant: a rotation, not a wave).
With Omega = e^((lam - n) tau) x^(n+l) chi(tau, u) in the variables of mode_tensor.py (u = e x^2, T = u d_u, c, E, e = 1/n, e1 = 1/(n - 1)) and Q = (omega d_th + lam - n + 2T + n + l) chi / c:
    (lam + l + omega d_th + 2T) chi = c Q,      (lam + l + 1 + omega d_th + 2T) Q = (1 + e (2T + 2l + 1)) (2 c chi_u) + K c E chi,      K = 1 + e (l) - e e1 (l - 1)(l + n) = 1 + e1 - l^2 e e1.
The tensor pair has K = -l^2 e e1: the vector pair differs by (1 + e1) c E chi. At D = inf (e = 0) K = 1 and the pair depends on lam and l only through lam + l. Same states and same code (Bg, Op, count) as mode_tensor.py.

    mode_vector.py eqs [--only=1,2,3,4,5] [--mutate=angular|coord]       sympy checks: 1 linearized Ricci of a warped product (n symbolic; l = 1, 2, 3), 2 the master equation, 3 l = 1, 4 covariant vs self-similar form, 5 the pair
    mode_vector.py flat [--mutate=angular|parity]                       flat background: lam = -l - k, and the first polynomial's coefficient from the flat Omega equation
    mode_vector.py shift STATE [--J= --M= --tol=1e-7 --mutate=angular]   D = inf: the spectrum at l = 2, 3 is the spectrum at l = 0 minus l, and the l = 0 spectrum is the tensor l = 0 one plus 1 (in Re)
    mode_vector.py modes L D|inf --states=DIR [--solution=first --J= --M= --parity=odd|even|both --csv=FILE]
    mode_vector.py table --states=DIR --csv=data/mode_vector.csv [--procs=4]   all of the table, 36 cases (the first solution: D inf, 10000, 2002, 1114, 500, 200 at l 2, 3, 4, 6, 10; the second: D inf at l 2, 3, 4)
    mode_vector.py resid L D --states=DIR [--J= --M= --lam= --lami=]             an eigenvector put into the covariant Omega equation with the background's own series
    mode_vector.py md data/mode_vector.csv                                the tables of the note, from the CSV
    mode_vector.py count L D|inf --states=DIR [--J= --M= --parity= --a=-0.1 --want=N --mutate=parity]   winding number of det(1 - K_l)
States: DIR/<solution>_<D>.npz made as in mode_tensor.py. Float64 only; no 80-bit longdouble."""
import csv
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mode_tensor as mt  # noqa: E402

kw = mt.kw
mutate = mt.mutate
say = mt.say


def sigma_K(l, e):
    """(sigma, K): the shift of the regular exponent of Omega (Omega ~ x^(n + sigma)) and the coefficient of c E chi. Physical: sigma = l, Lambda = (l - 1)(l + n), K = 1 + e sigma - e e1 Lambda. Mutated: Lambda = l^2"""
    if not e:
        return (1.0 if mutate == "angular" else float(l)), 1.0
    n = 1 / e; e1 = e / (1 - e)
    if mutate != "angular": return float(l), 1 + e * l - e * e1 * (l - 1) * (l + n)
    s = ((n + 1) + np.sqrt((n + 1) ** 2 + 4 * l * l)) / 2 - n
    return s, 1 + e * s - e * e1 * l * l


class VOp(mt.Op):
    """the matrix of lam v = Mat v for v = (chi, Q), as mode_tensor.Op with the vector pair"""

    def __init__(s, bg, l, J, M, parity):
        s.l, s.J, s.M, s.parity, s.bg = l, J, M, parity, bg; e, rho, w = bg.e, bg.rho, bg.w; sx, Kc = sigma_K(l, e); s.sL = (sx, Kc)
        mu = mt.grid(M, parity); nm = len(mu); jj = np.repeat(np.arange(J + 1), nm); mm = np.tile(mu, J + 1); s.N = N = len(jj); s.mu, s.jj, s.mm = mu, jj, mm
        dj = jj[:, None] - jj[None]; dm = mm[:, None] - mm[None]; H = bg.H
        conv_ = lambda f: np.where(dj >= 0, f[np.clip(dj, 0, J), np.clip(dm + H, 0, 2 * H)], 0)
        s.C, CE = conv_(bg.cc), conv_(bg.cE)
        Dd = np.zeros((N, N), complex); i = np.arange(N - nm); Dd[i, i + nm] = (jj[i] + 1) / rho
        f = 1 + e * (2 * jj + 2 * sx + 1); s.dchi = 2 * jj + sx + 1j * mm * w; s.dQ = s.dchi + 1
        s.B = 2 * f[:, None] * (s.C @ Dd) + Kc * CE
        s.mat = np.block([[-np.diag(s.dchi), s.C], [s.B, -np.diag(s.dQ)]])


mt.Op = VOp


# ------------------------------------------------------------------------------------------------ 1. symbolic checks
def eqs():
    import sympy as sp
    only = set(kw.get("only", "1,2,3,4,5").split(","))
    bad = 0

    def check(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)

    t, r, x, tau, xi = sp.symbols("t r x tau xi", positive=True)
    al, a = sp.Function("al")(t, r), sp.Function("a")(t, r)
    ft, fr, Om = (sp.Function(k)(t, r) for k in ("ft", "fr", "Om"))
    nn = sp.Symbol("n", positive=True); k2s = sp.Symbol("k2"); sq = al * a
    Lam = lambda l, n: (l * l if mutate == "angular" else (l - 1) * (l + n))
    tidy = lambda z: sp.simplify(sp.powsimp(sp.expand(z), force=True))

    def EaET(n, Lm, F):
        """E_a = r^-(n+1) D^b(r^(n+2) [D_b(F_a/r) - D_a(F_b/r)]) - Lm / r^2 F_a with Lm = k_V^2 - (n - 1), lower index; E_T = D_a(r^(n-1) F^a) / r^n"""
        phi = [F[0] / r, F[1] / r]; Str = sp.diff(phi[1], t) - sp.diff(phi[0], r); Xtr = r ** (n + 2) * (-Str / (al ** 2 * a ** 2)); Xrt = -Xtr
        Fup = [-F[0] / al ** 2, F[1] / a ** 2]
        Eup = [sp.diff(sq * Xrt, r) / (sq * r ** (n + 1)) - Lm / r ** 2 * Fup[0], sp.diff(sq * Xtr, t) / (sq * r ** (n + 1)) - Lm / r ** 2 * Fup[1]]
        return [-al ** 2 * Eup[0], a ** 2 * Eup[1]], (sp.diff(r ** (n - 1) * Fup[0] * sq, t) + sp.diff(r ** (n - 1) * Fup[1] * sq, r)) / (sq * r ** n)

    if "1" in only:
        print("1. delta R_mn of g + eps h on S^n = d(theta)^2 + sin^2 d(phi)^2 + cos^2 d(Omega_m), m = n - 2 symbolic, full metric -al^2 dt^2 + a^2 dr^2 + r^2 dS^n, warp r cos(theta) on the fibre; al(t, r), a(t, r), f_t(t, r), f_r(t, r) free")
        th, ph, eps = sp.symbols("th ph eps"); m = sp.Symbol("m", positive=True); n = m + 2; X = [t, r, th, ph]; s_, c_ = sp.sin(th), sp.cos(th); w = r * c_

        def one(l):
            Vt, Vp = {1: (0, s_ ** 2), 2: (c_ * sp.sin(ph), s_ * (c_ ** 2 - (m + 1) * s_ ** 2) * sp.cos(ph)), 3: (0, s_ ** 2 * (1 - (m + 5) / 4 * s_ ** 2))}[l]
            g0 = sp.diag(-al ** 2, a ** 2, r ** 2, r ** 2 * s_ ** 2); h = sp.zeros(4, 4)
            for i, f in ((0, ft), (1, fr)):
                h[i, 2] = h[2, i] = r * f * Vt; h[i, 3] = h[3, i] = r * f * Vp
            g0i = g0.inv(); gi = g0i - eps * g0i * h * g0i; g = g0 + eps * h
            G0 = [[[0] * 4 for _ in range(4)] for _ in range(4)]; G1 = [[[0] * 4 for _ in range(4)] for _ in range(4)]
            for A in range(4):
                for B in range(4):
                    for C in range(B, 4):
                        v = sp.expand(sum(gi[A, D] * (sp.diff(g[D, B], X[C]) + sp.diff(g[D, C], X[B]) - sp.diff(g[B, C], X[D])) for D in range(4)) / 2)
                        G0[A][B][C] = G0[A][C][B] = v.subs(eps, 0); G1[A][B][C] = G1[A][C][B] = sp.diff(v, eps).subs(eps, 0)

            def dR(B, D):
                s = 0
                for A in range(4):
                    s += sp.diff(G1[A][B][D], X[A]) - sp.diff(G1[A][B][A], X[D])
                    for E in range(4): s += G1[A][A][E] * G0[E][B][D] + G0[A][A][E] * G1[E][B][D] - G1[A][D][E] * G0[E][B][A] - G0[A][D][E] * G1[E][B][A]
                return s + m / w * sum(G1[A][B][D] * sp.diff(w, X[A]) for A in range(4))
            Lm = sp.expand(Lam(l, n))
            sg0 = al * a * r ** 2 * s_; sgm = sg0 * (1 + eps * sum(g0i[A, B] * h[A, B] for A in range(4) for B in range(4)) / 2)
            lap = sum(sp.diff(sgm * gi[A, B] * sp.diff(w, X[B]), X[A]) for A in range(4) for B in range(4)) / sgm
            Sfib = sp.diff((m - 1) - w * lap - (m - 1) * sum(gi[A, B] * sp.diff(w, X[A]) * sp.diff(w, X[B]) for A in range(4) for B in range(4)), eps).subs(eps, 0)
            E, ET = EaET(n, Lm, [ft, fr]); Rthth = ((m + 1) * (a ** 2 - 1) - r * (sp.diff(al, r) / al - sp.diff(a, r) / a)) / (r ** 2 * a ** 2)
            res = []
            for i, F, comp in ((0, ft, 0), (1, fr, 1)):
                for V, j in ((Vp, 3), (Vt, 2)):
                    if V == 0: continue
                    res.append((f"l = {l}: delta R_{'tr'[i]}{'th' if j == 2 else 'ph'} = -r V E_{'tr'[i]} / 2 + r V R^th_th F_{'tr'[i]}", tidy(dR(i, j) + r * V * E[i] / 2 - r * V * Rthth * F)))
            res.append((f"l = {l}: the fibre block, delta R_ij = g_S S1 with S1 = -r^2 E_T sin cos V_th, the same E_T as in delta R_th,ph", tidy(sp.simplify((Sfib + r ** 2 * ET * s_ * c_ * Vt).rewrite(sp.cos)))))
            if l > 1:
                S = sp.diff(Vp, th) + sp.diff(Vt, ph) - 2 * c_ / s_ * Vp
                res.append((f"l = {l}: delta R_th,ph = r^2 E_T (D_th V_ph + D_ph V_th) / 2", tidy(dR(2, 3) - r ** 2 / 2 * ET * S)))
            else: res.append(("l = 1: delta R_th,ph = 0", tidy(dR(2, 3))))
            return res
        for l in (1, 2, 3):
            t0 = time.time(); res = one(l)
            for lab, z in res: check(lab, z == 0, f"({time.time() - t0:.0f} s)" + ("" if z == 0 else f" residual {str(z)[:60]}"))
    if "2" in only:
        n = nn; k2 = sp.Symbol("k2"); Lm = k2 - n + 1
        print("2. F^a = r^(1-n) eps^ab D_b Omega: E_T = 0, and E_a = r^(-n-1) eps_ab D^b (r^2 M[Omega]), M = r^n D_a(r^-n D^a Omega) - Lm Omega / r^2, Lm = k_V^2 - (n - 1)")
        Ft, Fr = r ** (1 - n) * al * sp.diff(Om, r) / a, r ** (1 - n) * a * sp.diff(Om, t) / al
        E, ET = EaET(n, Lm, [Ft, Fr]); M = r ** n * (sp.diff(al * r ** (-n) * sp.diff(Om, r) / a, r) - sp.diff(a * r ** (-n) * sp.diff(Om, t) / al, t)) / sq - Lm * Om / r ** 2
        mut = 0 if mutate != "coord" else 1; Y = r ** 2 * M
        check("E_T = 0", tidy(ET) == 0)
        check("E_t = r^(-n-1) (al / a) d_r(r^2 M)", tidy(E[0] - r ** (-n - 1) * al / a * sp.diff(Y, r) * (1 + mut)) == 0)
        check("E_r = r^(-n-1) (a / al) d_t(r^2 M)", tidy(E[1] - r ** (-n - 1) * a / al * sp.diff(Y, t) * (1 + mut)) == 0)
    if "3" in only:
        n = nn
        print("3. l = 1: E_a is a gradient, E_a = +- r^(-n-1) eps_ab D^b J with J = r^(n+2) eps^cd D_c(F_d / r): the curl of F / r times r^(n+2) is constant")
        E, ET = EaET(n, sp.Integer(0), [ft, fr]); phi = [ft / r, fr / r]; C = (sp.diff(phi[1], t) - sp.diff(phi[0], r)) / sq; J = r ** (n + 2) * C
        ok = any(tidy(E[0] - sg * r ** (-n - 1) * al / a * sp.diff(J, r)) == 0 and tidy(E[1] - sg * r ** (-n - 1) * a / al * sp.diff(J, t)) == 0 for sg in (1, -1))
        check("E_a(l = 1) = +- r^(-n-1) eps_ab D^b J", ok)
    if "4" in only:
        print("4. the covariant operator r^n [d_r(al r^-n Om_r / a) - d_t(a r^-n Om_t / al)] / (al a) - Lam Om / r^2 times (-t)^2 al a, equals the self-similar form R_T1 for explicit fields, n = 5, l = 2")
        n, l = 5, 2; L = Lam(l, n)
        Om_ = sp.exp(-sp.Rational(3, 10) * tau) * x ** (n + l) * (1 + x ** 2 * sp.sin(tau) + x ** 4 / 7); C = 1 + x ** 2 * sp.cos(tau) / 5 + x ** 4 / 9; A = 1 + x ** 2 / 3 + sp.sin(tau) * x ** 4 / 11
        sub = {tau: -sp.log(-t), x: r / (-t)}; f = lambda e: e.subs(sub, simultaneous=True)
        ps_, c_, a_ = f(Om_), f(C), f(A); al_ = c_ * a_
        Wt = r ** n * (sp.diff(al_ * r ** (-n) * sp.diff(ps_, r) / a_, r) - sp.diff(a_ * r ** (-n) * sp.diff(ps_, t) / al_, t)) / (al_ * a_) - sp.Rational(L) * ps_ / r ** 2
        Pi = (sp.diff(Om_, tau) + x * sp.diff(Om_, x)) / C
        RT1 = x ** n * sp.diff(x ** (-n) * C * sp.diff(Om_, x), x) - (sp.diff(Pi, tau) + x * sp.diff(Pi, x) + (2 if mutate == "coord" else 1) * Pi) - C * A ** 2 * L * Om_ / x ** 2
        pt = {t: sp.Rational(-7, 10), r: sp.Rational(2, 5)}; lhs = sp.N(((-t) ** 2 * al_ * a_ * Wt).subs(pt), 40); rhs = sp.N(f(RT1).subs(pt), 40)
        check("the covariant form equals the self-similar form at (t, r) = (-0.7, 0.4)", abs(lhs - rhs) < 1e-30 * abs(lhs), f"(difference {float(abs(lhs - rhs)):.1e} of {float(abs(lhs)):.3g})")
    if "5" in only:
        print("5. R_T1 for Omega = e^(-n tau) x^(n+l) chi is -e^(-n tau) x^(n+l) times the pair's second equation, c_xi = c xi E, b = 1 + e1 u E, symbolic n and l")
        n, l = sp.symbols("n l", positive=True); e, e1 = 1 / n, 1 / (n - 1); u = xi ** 2; x = sp.sqrt(n) * xi
        chi, E, c = (sp.Function(k)(tau, xi) for k in ("chi", "E", "c"))
        T = lambda f: xi * sp.diff(f, xi) / 2; du = lambda f: sp.diff(f, xi) / (2 * xi)
        Lang = l * l if mutate == "angular" else (l - 1) * (l + n); b = 1 + e1 * u * E
        dx = lambda f: sp.diff(f, xi) / sp.sqrt(n); xdx = lambda f: xi * sp.diff(f, xi)
        Om5 = sp.exp(-n * tau) * x ** (n + l) * chi; Pi = (sp.diff(Om5, tau) + xdx(Om5)) / c
        RT1 = x ** n * dx(x ** (-n) * c * dx(Om5)) - (sp.diff(Pi, tau) + xdx(Pi) + Pi) - c * b * Lang * Om5 / x ** 2
        Q = (sp.diff(chi, tau) + 2 * T(chi) + l * chi) / c; pre = 2 * c * du(chi); Kc = 1 + e1 - l * l * e * e1
        Bres = sp.diff(Q, tau) + 2 * T(Q) + (l + 1) * Q - (pre + e * (2 * T(pre) + (2 * l + 1) * pre)) - Kc * c * E * chi
        z = sp.expand(RT1 + sp.exp(-n * tau) * x ** (n + l) * Bres)
        z = z.subs(sp.Derivative(c, xi, 2), sp.diff(c * xi * E, xi)).subs(sp.Derivative(c, xi), c * xi * E)
        z = sp.simplify(sp.powsimp(sp.expand(z / (sp.exp(-n * tau) * x ** (n + l))), force=True))
        check("R_T1 + e^(-n tau) x^(n+l) B(chi) = 0, K = 1 + e1 - l^2 e e1", z == 0, f"(residual {str(z)[:80]})")
        e_ = sp.Symbol("e_", positive=True)
        check("D = inf: K -> 1 and 1 + e (2T + 2l + 1) -> 1, with no l left", sp.limit(Kc.subs(n, 1 / e_), e_, 0) == 1)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


# ------------------------------------------------------------------------------------------------ 2. flat
def flat():
    import sympy as sp
    bad = 0; rho, w = 0.05, 1.0
    for l in (0, 2, 3):
        for D in ("inf", "200"):
            e = 0.0 if D == "inf" else 1 / (float(D) - 2); n = np.inf if not e else float(D) - 2
            if mutate == "parity" and l == 0: continue
            bg = mt.flat_bg(e, rho, w); J = 18; par = "odd" if mutate == "parity" else "even"; op = VOp(bg, l, J, 4, par); ev, vec = mt.spectrum(op)
            real = np.sort(ev[abs(ev.imag) < 1e-7].real)[::-1]; want = -l - np.arange(10.0); got = np.array([real[np.argmin(abs(real - v))] if len(real) else np.nan for v in want])
            err = np.nanmax(abs(got - want)) if len(real) else np.inf; ok = err < 1e-7; bad += not ok
            print(f"  [{'ok' if ok else 'FAIL'}] flat, l {l}, D {D}: rightmost real lam {real[:3] if len(real) else '-'}, the ten -l - k found to {err:.1e}")
            if l and D != "inf" and not mutate:
                k = np.argmin(abs(ev + l + 2)); v = vec[:op.N, k]; i0 = np.where((op.jj == 0) & (op.mm == 0))[0][0]; i1 = np.where((op.jj == 1) & (op.mm == 0))[0][0]
                t_, r_, b_ = sp.symbols("t r b", positive=True); nn = sp.Integer(int(round(n))); s = nn + l; Om = r_ ** s * (t_ ** 2 + b_ * r_ ** 2)
                wave = sp.simplify((-sp.diff(Om, t_, 2) + sp.diff(Om, r_, 2) - nn / r_ * sp.diff(Om, r_) - (l - 1) * (l + nn) / r_ ** 2 * Om) / r_ ** s)
                b0 = float(sp.solve(wave, b_)[0]); b1 = (e * v[i1] / rho / v[i0]).real; ok = abs(b1 / b0 - 1) < 1e-8; bad += not ok
                print(f"  [{'ok' if ok else 'FAIL'}] flat, l {l}, D {D}: Omega = r^(n+l) (t^2 + b r^2) of the flat Omega equation has b = {b0:.10f} (sympy); the eigenvector for lam = -l - 2 gives {b1:.10f}")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def shift(path):
    """D = inf: the spectrum at l is the spectrum at l = 0 shifted by -l"""
    bg = mt.Bg(path); J, M = int(kw.get("J", bg.J)), int(kw.get("M", bg.M)); tol = float(kw.get("tol", 1e-7)); bad = 0
    if bg.e: say("needs D = inf"); return 1
    ref = mt.families(VOp(bg, 0, J, M, "even")); say(f"l = 0 (the pair only): {ref}")
    for l in (2, 3):
        got = mt.families(VOp(bg, l, J, M, "even"))
        for fam in ref:
            d = abs(got.get(fam, np.nan + 0j) + l - ref[fam]); ok = d < tol; bad += not ok
            print(f"  [{'ok' if ok else 'FAIL'}] l {l} {fam}: {got.get(fam)} + l - (l = 0 value {ref[fam]}) = {d:.1e}")
    TOp = VOp.__bases__[0]; Jt, Mt = int(kw.get("Jt", 40)), int(kw.get("Mt", 13))
    ev = lambda O: np.linalg.eigvals(O(bg, 0, Jt, Mt, "even").mat); v, tn = ev(VOp), ev(TOp); v = v[v.real > 0.5]
    d = max(abs(tn - (z - 1)).min() for z in v) if len(v) else np.inf; ok = len(v) > 0 and d < float(kw.get("tolt", 1e-6)); bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] l = 0, J {Jt}, M {Mt}: each of the {len(v)} vector eigenvalues with Re > 0.5, minus 1, is an eigenvalue of the tensor l = 0 block (the test field), largest distance {d:.1e}")
    to = TOp(bg, 0, Jt, Mt, "even"); vo = VOp(bg, 0, Jt, Mt, "even"); e_, vec = np.linalg.eig(to.mat); c0 = mt.centre(to, vec); N = to.N; nm = len(to.mu); rho = bg.rho
    Dd = np.zeros((N, N), complex); i = np.arange(N - nm); Dd[i, i + nm] = (to.jj[i] + 1) / rho
    worst = 0.0
    for k in np.argsort(-e_.real):
        if abs(c0[k]) > 1.5 or e_[k].real < -0.5: continue
        x_, q_ = vec[:N, k], vec[N:, k]; w_ = np.concatenate([q_, 2 * Dd @ x_])
        if np.linalg.norm(w_) < 1e-3: continue
        w_ /= np.linalg.norm(w_); worst = max(worst, np.linalg.norm(vo.mat @ w_ - (e_[k] + 1) * w_))
    ok = 0 < worst < float(kw.get("tolm", 1e-4)); bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] l = 0: (chi', Q') = (Q, 2 chi_u) of a tensor eigenvector with Re lam > -0.5 is a vector eigenvector with lam + 1 (the eigenvectors of the field mode, harmonics +-1): largest residual {worst:.1e}")
    return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 3. the table
def job(a): return mt.rows_for(*a)


def table():
    import multiprocessing as mp
    jobs = [("first", l, D, kw["states"]) for l in (2, 3, 4, 6, 10) for D in ("inf", "10000", "2002", "1114", "500", "200")] + [("second", l, "inf", kw["states"]) for l in (2, 3, 4)]
    with mp.get_context("spawn").Pool(int(kw.get("procs", 4))) as pool: out = pool.map(job, jobs, chunksize=1)
    rows = [r for o in out for r in o]; mt.show(rows); mt.write_rows(kw["csv"], rows); return 0


def md(path):
    rows = list(csv.DictReader(open(path))); get = {(r["solution"], r["D"], int(r["l"]), r["class"], r["sign"]): r for r in rows}
    Ds = ["inf", "10000", "2002", "1114", "500", "200"]; ls = sorted({int(r["l"]) for r in rows if r["solution"] == "first"})
    print("| l | " + " | ".join(f"D {d}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
    for l in ls:
        cells = []
        for d in Ds:
            r = get.get(("first", d, l, "even", "any")); cells.append("" if r is None else f"{float(r['lambda_re']):.6f}")
        print(f"| {l} | " + " | ".join(cells) + " |")
    print("\nshifts lambda + l of the real exponents with sign + / sign - (even class):\n\n| l | " + " | ".join(f"D {d}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
    for l in ls:
        print(f"| {l} | " + " | ".join(("" if ("first", d, l, "even", "+") not in get else " / ".join(f"{float(get[('first', d, l, 'even', f)]['lambda_re']) + l:+.1e}" for f in "+-")) for d in Ds) + " |")
    print("\nsecond solution, D inf (even class):\n\n| l | any | + | - |\n|---|---|---|---|")
    for l in sorted({int(r["l"]) for r in rows if r["solution"] == "second"}):
        c = lambda f: get[("second", "inf", l, "even", f)]; print(f"| {l} | {float(c('any')['lambda_re']):.6f} {'±' if float(c('any')['lambda_im']) > 1e-3 else ''} {float(c('any')['lambda_im']):.4f}i | {float(c('+')['lambda_re']):.6f} | {float(c('-')['lambda_re']):.6f} |")
    for sol in ("first", "second"):
        ch = max(max(float(r["change_J"]), float(r["change_M"])) for r in rows if r["solution"] == sol and r["class"] == "even" and r["sign"] == "any"); print(f"\nlargest change in J or M among the {sol} solution's entries: {ch:.1e}")
    cls = max(abs(float(get[(s, d, l, "even", "any")]["lambda_re"]) - float(get[(s, d, l, "odd", "any")]["lambda_re"])) for (s, d, l, c, g) in get if c == "even" and g == "any" and (s, d, l, "odd", "any") in get)
    print(f"\nlargest difference of the rightmost Re lam between the even and the odd class: {cls:.1e}")


def resid(l, D):
    """an eigenvector, as Omega = e^((lam - n) tau) x^(n + l) chi put into the covariant Omega equation (check 4 of `eqs`) with the background's own c, c_tau, c_x (series) and b = 1 + e1 u E, at points of the disc. The common factor x^(n + l) is divided out"""
    sol = kw.get("solution", "first"); bg = mt.Bg(os.path.join(kw["states"], f"{sol}_{D}.npz")); J, M, par = int(kw.get("J", 40)), int(kw.get("M", 15)), kw.get("parity", "even"); e, rho, w = bg.e, bg.rho, bg.w
    if not e: say("D = inf: the equation has n = inf; use a finite D"); return 1
    n = bg.n; e1 = e / (1 - e); global mutate
    m0, mutate = mutate, None; op = VOp(bg, l, J, M, par); mutate = m0; ev, vec = mt.spectrum(op); c0 = mt.centre(op, vec); sx = op.sL[0]
    lamt = float(kw.get("lam", -l)) + 1j * float(kw.get("lami", 0)) * w; k = min((k for k in range(len(ev)) if abs(c0[k]) < 0.5), key=lambda k: abs(ev[k] - lamt)); lam = ev[k]; chi = vec[:op.N, k] / rho ** op.jj
    Lang = l * l if mutate == "angular" else (l - 1) * (l + n); s0 = n + sx
    jc, mc = np.meshgrid(np.arange(bg.J + 1), np.arange(-bg.H, bg.H + 1), indexing="ij"); cj = bg.cc / rho ** jc; Ej = bg.Ec / rho ** jc

    def ser(coef, jj, mm, p0, sig0, x, tau):
        pw = p0 + 2 * jj; sg = sig0 + 1j * mm * w; base = coef * e ** jj * x ** (2 * jj) * np.exp(sg * tau)
        return base.sum(), (sg * base).sum(), (pw * base).sum() / x, (pw * (pw - 1) * base).sum() / x ** 2
    worst = 0.0; rng = np.random.default_rng(5)
    for _ in range(4):
        x = np.sqrt(rng.uniform(0.2, 0.5) * rho / e); tau = rng.uniform(0, 1)
        psi, psit, psix, psixx = ser(chi, op.jj, op.mm, s0, lam - n, x, tau)
        pw = s0 + 2 * op.jj; sg = lam - n + 1j * op.mm * w; base = chi * e ** op.jj * x ** (2 * op.jj) * np.exp(sg * tau); fac = sg + pw
        Nv, Nt, Nx = (fac * base).sum(), (sg * fac * base).sum(), (pw * fac * base).sum() / x
        cv, ct, cx, _ = ser(cj.ravel(), jc.ravel(), mc.ravel(), 0, 0.0, x, tau); Ev = ser(Ej.ravel(), jc.ravel(), mc.ravel(), 0, 0.0, x, tau)[0]; u = e * x * x; b = 1 + e1 * u * Ev
        RT1 = cv * psixx + cx * psix - n / x * cv * psix - ((Nt + x * Nx + Nv) / cv - Nv * (ct + x * cx) / cv ** 2) - cv * b * Lang * psi / x ** 2
        size = abs(cv * psixx) + abs(cx * psix) + abs(n / x * cv * psix) + abs(cv * b * Lang * psi / x ** 2); worst = max(worst, abs(RT1) / size)
    ok = worst < 1e-5; say(f"{sol} D {D} l {l} {par}: eigenvalue {lam:.9f}; |R_T1| / (size of its terms) at 4 points of the disc, at most {worst:.1e}"); return int(not ok)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "eqs": sys.exit(int(bool(eqs())))
    if a[0] == "flat": sys.exit(int(bool(flat())))
    if a[0] == "shift": sys.exit(shift(a[1]))
    if a[0] == "modes": sys.exit(mt.modes(int(a[1]), a[2]))
    if a[0] == "table": sys.exit(table())
    if a[0] == "md": sys.exit(md(a[1]) or 0)
    if a[0] == "resid": sys.exit(resid(int(a[1]), a[2]))
    if a[0] == "count": sys.exit(mt.count(int(a[1]), a[2]))
