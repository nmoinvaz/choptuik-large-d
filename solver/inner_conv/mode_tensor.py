#!/usr/bin/env python3
"""mode_tensor.py: modes of tensor type (gravitational waves) on the echoing solution (#361, proof/A_all_modes_tensor.md).

A tensor perturbation h_ij = r^2 psi T_ij of the metric of a scalar-field spacetime obeys the wave equation of a massless test field with angular number l,
    (alpha a r^n)^-1 [d_r(alpha r^n psi_r / a) - d_t(a r^n psi_t / alpha)] - l (l + n - 1) psi / r^2 = 0,        n = D - 2, e = 1/n, e1 = 1/(n - 1).
With psi = x^l chi(tau, u) (x = r/(-t), u = e x^2, T = u d_u, the background's c and E, c = exp(1/2 int E du)) and Q = (omega d_th + 2T + l) chi / c, a mode e^(lam tau) has
    (lam + omega d_th + 2T + l) chi = c Q,       (lam + omega d_th + 2T + l + 1) Q = (1 + e (2T + 2l + 1)) (2 c chi_u) + e (s - L e1) c E chi,       s = l, L = l (l + n - 1),
a pair on the powers j and harmonics mu of the background's own series (conv.py's states, scaled by rho^j). Q alone gives h = K_l(lam) h with A, B of mode_count.py shifted by l.

    mode_tensor.py eqs [--only=1,2,3] [--mutate=angular|coord]                       sympy checks of the equation (1: linearized Ricci on S^3, 2: coordinates, 3: the pair)
    mode_tensor.py flat [--mutate=angular|parity]                              flat background: lam = -l - k, and the first polynomial's coefficient
    mode_tensor.py zero STATE [--J= --M= --tol=1e-8 --mutate=angular|parity]              l = 0: lam = 0 with the background's own field as the mode
    mode_tensor.py modes L D|inf --states=DIR [--solution=first --J= --M= --parity=odd|even|both --csv=FILE]
                                                                               the rightmost lam at (J, M), (J - 8, M) and (J, M - 4)
    mode_tensor.py table --states=DIR --csv=data/mode_tensor.csv [--procs=4]   all of the table, 47 cases
    mode_tensor.py resid L D --states=DIR [--J= --M= --lam=]                  an eigenvector put into the covariant equation T1 at points of the disc, with the background's own series
    mode_tensor.py md data/mode_tensor.csv                                     the tables of the note, from the CSV
    mode_tensor.py count L D|inf --states=DIR [--J= --M= --parity= --a=-0.1 --want=N --mutate=parity]   winding number of det(1 - K_l) on the boundary of a - R .. R, one period 2 omega high
States: DIR/<solution>_<D>.npz from `conv.py zero first 46 0.05 3,7,13,17 --out=first_inf.npz` and `conv.py go first_inf.npz 17:46:0.05:D --out=st` (renamed), and
`conv.py zero second 46 0.0361 5,7,...,21 --out=second_inf.npz`. Float64 only; no 80-bit longdouble."""
import csv
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import conv  # noqa: E402

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
assert mutate in (None, "angular", "parity", "coord"), mutate
T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)


def angular(l, n):
    """(s, k): the exponent of the regular solution at the center, and k = s - L e1 with L the eigenvalue of the angular term. Physical: s = l, L = l (l + n - 1), k = -l^2 e1. Mutated: L = l^2"""
    e1 = 0.0 if n == np.inf else 1 / (n - 1)
    if mutate != "angular": return float(l), -l * l * e1
    s = 0.0 if n == np.inf else (-(n - 1) + np.sqrt((n - 1) ** 2 + 4 * l * l)) / 2
    return s, s - l * l * e1


# ------------------------------------------------------------------------------------------------ 1. symbolic checks
def eqs():
    import sympy as sp
    only = set(kw.get("only", "1,2,3").split(","))
    bad = 0

    def check(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)

    t, r, x, tau, xi = sp.symbols("t r x tau xi", positive=True)
    if "1" in only:
        print("1. delta R_ij on S^3, l = 2, T = sigma_1^2 - sigma_2^2, with alpha(t, r), a(t, r), psi(t, r) free: delta R_ij = r^2 T_ij (-W/2 + psi R^th_th)")
        th, ph, ps, eps = sp.symbols("th ph ps eps")
        al, a, psi = (sp.Function(k)(t, r) for k in ("alpha", "a", "psi")); X = [t, r, th, ph, ps]
        s1 = sp.Matrix([sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]); s2 = sp.Matrix([-sp.sin(ps), sp.cos(ps) * sp.sin(th), 0]); s3 = sp.Matrix([0, sp.cos(th), 1])
        gam = ((s1 * s1.T + s2 * s2.T + s3 * s3.T) / 4).applyfunc(sp.simplify)
        TT = (s1 * s1.T - s2 * s2.T).applyfunc(lambda z: sp.expand(sp.expand_trig(z)))
        g0 = sp.zeros(5, 5); h = sp.zeros(5, 5); g0[0, 0] = -al ** 2; g0[1, 1] = a ** 2
        for i in range(3):
            for j in range(3): g0[2 + i, 2 + j] = r ** 2 * gam[i, j]; h[2 + i, 2 + j] = r ** 2 * psi * TT[i, j]
        g0i = g0.inv().applyfunc(sp.simplify); gfull = g0 + eps * h; gifull = g0i - eps * g0i * h * g0i
        G0 = [[[0] * 5 for _ in range(5)] for _ in range(5)]; G1 = [[[0] * 5 for _ in range(5)] for _ in range(5)]
        for a_ in range(5):
            for b_ in range(5):
                for c_ in range(b_, 5):
                    v = sum(gifull[a_, d] * (sp.diff(gfull[d, b_], X[c_]) + sp.diff(gfull[d, c_], X[b_]) - sp.diff(gfull[b_, c_], X[d])) for d in range(5)) / 2
                    v = sp.expand(v); G0[a_][b_][c_] = G0[a_][c_][b_] = v.subs(eps, 0); G1[a_][b_][c_] = G1[a_][c_][b_] = sp.diff(v, eps).subs(eps, 0)
        sv = {sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5), sp.sin(ps): sp.Rational(5, 13), sp.cos(ps): sp.Rational(12, 13)}
        ev = lambda z: sp.simplify(sp.expand(sp.expand_trig(sp.expand(z))).subs(sv))

        def ricci(b_, d_, first):
            s = 0
            for a_ in range(5):
                s += sp.diff((G1 if first else G0)[a_][b_][d_], X[a_]) - sp.diff((G1 if first else G0)[a_][b_][a_], X[d_])
                for e_ in range(5):
                    s += (G1[a_][a_][e_] * G0[e_][b_][d_] + G0[a_][a_][e_] * G1[e_][b_][d_] - G1[a_][d_][e_] * G0[e_][b_][a_] - G0[a_][d_][e_] * G1[e_][b_][a_]) if first else \
                         (G0[a_][a_][e_] * G0[e_][b_][d_] - G0[a_][d_][e_] * G0[e_][b_][a_])
            return s
        Rth = ev(ricci(2, 2, False)) / ev(g0[2, 2])
        n, l = 3, 2; L = l * l if mutate == "angular" else l * (l + n - 1)
        box2 = (-sp.diff(a * sp.diff(psi, t) / al, t) + sp.diff(al * sp.diff(psi, r) / a, r)) / (al * a)
        W = box2 + n / r * sp.diff(psi, r) / a ** 2 - sp.Rational(L) / r ** 2 * psi
        Tv = TT.applyfunc(lambda z: sp.expand(sp.expand_trig(z)).subs(sv)); rest = 0; worst = []
        for b_ in range(5):
            for d_ in range(b_, 5):
                v = ev(ricci(b_, d_, True))
                if b_ < 2 or Tv[max(b_ - 2, 0), max(d_ - 2, 0)] == 0: rest += 0 if v == 0 else 1; continue
                worst.append(sp.simplify((v / (r ** 2 * Tv[b_ - 2, d_ - 2]) + W / 2) / (psi * Rth)))
        check("delta R_tt, R_tr, R_rr, R_ti, R_ri and the components off T all vanish", rest == 0, f"({rest} components do not)")
        check("every angular component gives -W/2 + psi R^th_th with the same coefficient 1", all(w == 1 for w in worst), f"(coefficients {sorted(set(map(str, worst)))[:2]})")
    if "2" in only:
        print("2. the wave operator in (tau, x) = (-ln(-t), r/(-t)): (-t)^2 alpha a W = R_T1 for explicit fields, n = 5, l = 2")
        n, l = 5, 2; L = l * l if mutate == "angular" else l * (l + n - 1)
        psi = sp.exp(-sp.Rational(3, 10) * tau) * x ** l * (1 + x ** 2 * sp.sin(tau) + x ** 4 / 7); C = 1 + x ** 2 * sp.cos(tau) / 5 + x ** 4 / 9; A = 1 + x ** 2 / 3 + sp.sin(tau) * x ** 4 / 11
        sub = {tau: -sp.log(-t), x: r / (-t)}; f = lambda e: e.subs(sub, simultaneous=True)
        ps_, c_, a_ = f(psi), f(C), f(A); al_ = c_ * a_
        Wt = (sp.diff(al_ * r ** n * sp.diff(ps_, r) / a_, r) - sp.diff(a_ * r ** n * sp.diff(ps_, t) / al_, t)) / (al_ * a_ * r ** n) - sp.Rational(L) * ps_ / r ** 2
        Pi = (sp.diff(psi, tau) + x * sp.diff(psi, x)) / C
        RT1 = sp.diff(x ** n * C * sp.diff(psi, x), x) / x ** n - (sp.diff(Pi, tau) + x * sp.diff(Pi, x) + (2 if mutate == "coord" else 1) * Pi) - C * A ** 2 * L * psi / x ** 2
        pt = {t: sp.Rational(-7, 10), r: sp.Rational(2, 5)}; lhs = sp.N(((-t) ** 2 * al_ * a_ * Wt).subs(pt), 40); rhs = sp.N(f(RT1).subs(pt), 40)
        check("the covariant form equals the self-similar form T1 at (t, r) = (-0.7, 0.4)", abs(lhs - rhs) < 1e-30 * abs(lhs), f"(difference {float(abs(lhs - rhs)):.1e} of {float(abs(lhs)):.3g})")
    if "3" in only:
        print("3. T1 with psi = x^l chi is -x^l times the pair's second equation, c_xi = c xi E, b = 1 + e1 u E, symbolic n and l")
        n, l = sp.symbols("n l", positive=True); e, e1 = 1 / n, 1 / (n - 1); u = xi ** 2; x = sp.sqrt(n) * xi
        chi, E, c = (sp.Function(k)(tau, xi) for k in ("chi", "E", "c"))
        T = lambda f: xi * sp.diff(f, xi) / 2; du = lambda f: sp.diff(f, xi) / (2 * xi)
        Lang = l ** 2 if mutate == "angular" else l * (l + n - 1); b = 1 + e1 * u * E
        dx = lambda f: sp.diff(f, xi) / sp.sqrt(n); xdx = lambda f: xi * sp.diff(f, xi)
        psi = x ** l * chi; Pi = (sp.diff(psi, tau) + xdx(psi)) / c
        RT1 = dx(x ** n * c * dx(psi)) / x ** n - (sp.diff(Pi, tau) + xdx(Pi) + Pi) - c * b * Lang * psi / x ** 2
        Q = (sp.diff(chi, tau) + 2 * T(chi) + l * chi) / c
        pre = 2 * c * du(chi)
        Bres = sp.diff(Q, tau) + 2 * T(Q) + (l + 1) * Q - (pre + e * (2 * T(pre) + (2 * l + 1) * pre)) - e * (l - l * (l + n - 1) * e1) * c * E * chi
        z = sp.expand(RT1 + x ** l * Bres)
        z = z.subs(sp.Derivative(c, xi, 2), sp.diff(c * xi * E, xi)).subs(sp.Derivative(c, xi), c * xi * E)
        z = sp.simplify(sp.powsimp(sp.expand(z / xi ** l), force=True))
        check("R_T1 + x^l * B(chi) = 0", z == 0, f"(residual {str(z)[:80]})")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


# ------------------------------------------------------------------------------------------------ 2. the background and the operator
class Bg:
    """Y, Z, c, E of a conv.py state on powers j <= J and harmonics |m| <= H, as scaled coefficients f_(j, m) rho^j, by the recursions of proof/A_all.md section 1 in j"""

    def __init__(s, path, H=48, N=512):
        sv, x = conv.load(path); D, w = sv.unpack(x); s.J, s.M, s.rho, s.e, s.w, s.H, s.N = sv.J, sv.M, sv.rho, sv.e, float(w), H, N; J, e = s.J, s.e; e1 = e / (1 - e); s.n = np.inf if not e else 1 / e
        s.mus = np.fft.fftfreq(N, 1 / N); Yc = np.zeros((J + 1, 2 * H + 1), complex)
        for m in range(-sv.L, sv.L + 1):
            if abs(m) <= H: Yc[:, m + H] = D[:J + 1, m + sv.L]
        Y = s.th(Yc); Z, c, E, P = (np.zeros_like(Y) for _ in range(4)); c[0] = 1; sg = lambda f, g, k0, k1: sum(f[k] * g[k1 - k] for k in range(k0, k1 + 1)) if k1 >= k0 else 0 * f[0]
        diag = lambda f, j: np.fft.ifft(np.fft.fft(f) * (2 * j + 1 + 1j * s.mus * s.w))
        for j in range(J + 1):
            if j: c[j] = s.rho * sg(c, E, 0, j - 1) / (2 * j)
            cZ = diag(Y[j], j) / (1 + e * (2 * j + 1)); Z[j] = cZ - sg(c, Z, 1, j) if j else cZ
            P[j] = (sg(Y, Y, 0, j) + e * s.rho * sg(Z, Z, 0, j - 1)) / 2
            E[j] = (P[j] + e1 * s.rho * sum(E[k] * (P[j - 1 - k] - E[j - 1 - k]) for k in range(j))) / (1 + e1 * (2 * j + 2))
        s.Yc, s.Zc, s.cc, s.Ec = (s.co(f) for f in (Y, Z, c, E)); s.cE = s.co(c * E * 0 + np.array([sum(c[k] * E[j - k] for k in range(j + 1)) for j in range(J + 1)]))
        s.dZ = [(2 * j + 2 + 1j * s.mus * s.w) * np.fft.fft(Z[j]) - 2 * (j + 1) * np.fft.fft(sum(c[k] * Y[j + 1 - k] for k in range(j + 2)) if j < J else 0 * Y[0]) / s.rho for j in range(J + 1)]
        s.dZ = np.array(s.dZ[:J]) / N; s.zsize = max(np.abs(np.fft.fft(Z[j])).max() for j in range(J)) / N

    def th(s, co):
        """values on the theta grid of coefficients at harmonics -H..H"""
        a = np.zeros(co.shape[:-1] + (s.N,), complex); a[..., np.arange(-s.H, s.H + 1) % s.N] = co; return np.fft.ifft(a, axis=-1) * s.N

    def co(s, f):
        """coefficients at harmonics -H..H of values on the theta grid"""
        return np.fft.fft(f, axis=-1)[..., np.arange(-s.H, s.H + 1) % s.N] / s.N


def grid(M, parity):
    """the harmonics of one class, |mu| <= M"""
    m = np.arange(-M, M + 1); return m[m % 2 == (1 if parity == "odd" else 0)]


class Op:
    """the matrix of lam v = Mat v for v = (chi, Q) on powers j <= J and the harmonics of one class, |mu| <= M, from a background with scaled arrays c and cE (or flat)"""

    def __init__(s, bg, l, J, M, parity):
        s.l, s.J, s.M, s.parity, s.bg = l, J, M, parity, bg; e, rho, w, n = bg.e, bg.rho, bg.w, bg.n; s.sL = angular(l, n); sx, kk = s.sL; e1 = e / (1 - e)
        mu = grid(M, parity); nm = len(mu); jj = np.repeat(np.arange(J + 1), nm); mm = np.tile(mu, J + 1); s.N = N = len(jj); s.mu, s.jj, s.mm = mu, jj, mm
        dj = jj[:, None] - jj[None]; dm = mm[:, None] - mm[None]; H = bg.H
        conv_ = lambda f: np.where(dj >= 0, f[np.clip(dj, 0, J), np.clip(dm + H, 0, 2 * H)], 0)
        s.C, CE = conv_(bg.cc), conv_(bg.cE)
        Dd = np.zeros((N, N), complex); i = np.arange(N - nm); Dd[i, i + nm] = (jj[i] + 1) / rho
        f = 1 + e * (2 * jj + 2 * sx + 1); s.dchi = 2 * jj + sx + 1j * mm * w; s.dQ = s.dchi + 1
        s.B = 2 * f[:, None] * (s.C @ Dd) + e * kk * CE
        s.mat = np.block([[-np.diag(s.dchi), s.C], [s.B, -np.diag(s.dQ)]])

    def K(s, lam):
        """K_l(lam) on Q: (lam + d_Q)^-1 B (lam + d_chi)^-1 C"""
        return (s.B @ (s.C / (lam + s.dchi)[:, None])) / (lam + s.dQ)[:, None]


def flat_bg(e, rho, w, H=4):
    b = Bg.__new__(Bg); b.e, b.rho, b.w, b.H = e, rho, w, H; b.n = np.inf if not e else 1 / e; b.J = 0
    b.cc = np.zeros((200, 2 * H + 1), complex); b.cc[0, H] = 1; b.cE = np.zeros_like(b.cc); return b


def spectrum(op):
    ev, vec = np.linalg.eig(op.mat); return ev, vec


def centre(op, vec):
    """the mean harmonic of each eigenvector (weights |chi|^2 + |Q|^2)"""
    N = op.N; wgt = np.abs(vec[:N]) ** 2 + np.abs(vec[N:]) ** 2; return (wgt * op.mm[:, None]).sum(0) / wgt.sum(0)


# ------------------------------------------------------------------------------------------------ 3. flat and zero
def flat():
    bad = 0; rho, w = 0.05, 1.0
    for l in (0, 2, 3):
        for D in ("inf", "200"):
            e = 0.0 if D == "inf" else 1 / (float(D) - 2); n = np.inf if not e else float(D) - 2
            if mutate == "parity" and l == 0: continue
            bg = flat_bg(e, rho, w); J = 18; par = "odd" if mutate == "parity" else "even"; op = Op(bg, l, J, 4, par); ev, vec = spectrum(op)
            real = np.sort(ev[abs(ev.imag) < 1e-7].real)[::-1]; want = -l - np.arange(10.0); got = np.array([real[np.argmin(abs(real - v))] if len(real) else np.nan for v in want])
            err = np.nanmax(abs(got - want)) if len(real) else np.inf; ok = err < 1e-7; bad += not ok
            print(f"  [{'ok' if ok else 'FAIL'}] flat, l {l}, D {D}: rightmost real lam {real[:3] if len(real) else '-'}, the ten -l - k found to {err:.1e}")
            if l and D != "inf" and not mutate:
                k = np.argmin(abs(ev + l + 2)); v = vec[:op.N, k]; i0 = np.where((op.jj == 0) & (op.mm == 0))[0][0]; i1 = np.where((op.jj == 1) & (op.mm == 0))[0][0]
                import sympy as sp
                t_, r_, b_ = sp.symbols("t r b", positive=True); nn = sp.Integer(int(round(n))); psi = r_ ** l * (t_ ** 2 + b_ * r_ ** 2)
                wave = sp.simplify((-sp.diff(psi, t_, 2) + sp.diff(psi, r_, 2) + nn / r_ * sp.diff(psi, r_) - l * (l + nn - 1) / r_ ** 2 * psi) / r_ ** l)
                b0 = float(sp.solve(wave, b_)[0]); b1 = (e * v[i1] / rho / v[i0]).real; ok = abs(b1 / b0 - 1) < 1e-8; bad += not ok
                print(f"  [{'ok' if ok else 'FAIL'}] flat, l {l}, D {D}: psi = r^l (t^2 + b r^2) of the flat wave equation has b = {b0:.10f} (sympy); the eigenvector for lam = -l - 2 gives {b1:.10f}")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def zero(path):
    bg = Bg(path); J, M = int(kw.get("J", bg.J)), int(kw.get("M", bg.M)); par = "even" if mutate == "parity" else "odd"; op = Op(bg, 0, J, M, par); N = op.N
    low = np.abs(bg.mus) <= 9; print(f"  background: the Z equation's residual is {np.abs(bg.dZ[:, low]).max() / bg.zsize:.1e} of the largest |Z| at harmonics up to 9, {np.abs(bg.dZ).max() / bg.zsize:.1e} at all (the state has harmonics up to {bg.M} only)")
    Y = np.array([bg.Yc[j, op.mm[i] + bg.H] if abs(op.mm[i]) <= bg.H and op.mm[i] % 2 else 0 for i, j in enumerate(op.jj)])
    chi = np.linalg.solve(np.diag(op.dchi), op.C @ Y) if par == "odd" else 0 * Y; v = np.concatenate([chi, Y]); res = np.linalg.norm(op.mat @ v) / max(np.linalg.norm(v), 1e-300)
    ev, vec = spectrum(op); k = np.argmin(abs(ev)); cos = abs(np.vdot(v, vec[:, k])) / np.linalg.norm(v) / np.linalg.norm(vec[:, k]) if np.linalg.norm(v) else 0
    tol = float(kw.get("tol", 1e-8)); ok = abs(ev[k]) < tol and 1 - cos < 1e-9; print(f"  [{'ok' if ok else 'FAIL'}] l = 0, J {J}, M {M}, {par}: |Mat v|/|v| = {res:.1e} for v from Y; lam nearest 0: {ev[k]:.2e}; angle to its eigenvector: 1 - cos = {1 - cos:.1e}")
    return int(not ok)


# ------------------------------------------------------------------------------------------------ 4. modes and count
def families(op):
    """the rightmost eigenvalue of each family, from eigenvectors that sit at small harmonics, Im folded to [0, w]. The half-period multiplier of a real exponent is sign * e^(lam Delta / 2): sign '+' for Im = 0 in
    the even class (Im = w in the odd class), '-' for the other; 'any' is the rightmost eigenvalue whatever its Im (a complex pair when no real one is further right)"""
    ev, vec = spectrum(op); c = centre(op, vec); w = op.bg.w; out = {}; cls = 1 if op.parity == "even" else -1
    for k in np.argsort(-ev.real):
        if abs(c[k]) > 0.6 + op.M / 4: continue
        z = ev[k] - 2j * w * np.round(ev[k].imag / (2 * w)); z = complex(z.real, abs(z.imag)); out.setdefault("any", z)
        if z.imag < 1e-3 * w: out.setdefault("+" if cls == 1 else "-", z)
        elif abs(z.imag - w) < 1e-3 * w: out.setdefault("-" if cls == 1 else "+", z)
        if len(out) == 3: break
    return out


def rows_for(sol, l, D, states, J0=None, M0=None, classes=("even", "odd")):
    bg = Bg(os.path.join(states, f"{sol}_{D}.npz")); J0, M0 = J0 or bg.J, M0 or bg.M; rows = []
    for par in classes:
        res = {tag: families(Op(bg, l, J, M, par)) for tag, J, M in (("base", J0, M0), ("J", J0 - 8, M0), ("M", J0, M0 - 4))}
        for fam, lam in res["base"].items():
            near = lambda tag: min(res[tag].values(), key=lambda z: abs(z - lam)); dJ, dM = abs(near("J") - lam), abs(near("M") - lam)
            rows.append([sol, D, l, par, fam, f"{lam.real:.9f}", f"{lam.imag:.9f}", J0, M0, f"{dJ:.2e}", f"{dM:.2e}"])
    return rows


HEAD = ["solution", "D", "l", "class", "sign", "lambda_re", "lambda_im", "J", "M", "change_J", "change_M"]


def write_rows(path, rows):
    with open(path, "w", newline="") as h: wr = csv.writer(h, lineterminator="\n"); wr.writerow(HEAD); wr.writerows(rows)


def show(rows):
    for r in rows: say(f"{r[0]} D {r[1]} l {r[2]} {r[3]} {r[4]}: lam {float(r[5]):+.9f} {float(r[6]):+.6f}i  J {r[7]} M {r[8]}  change J-8: {r[9]}  change M-4: {r[10]}")


def modes(l, D):
    rows = rows_for(kw.get("solution", "first"), l, D, kw["states"], int(kw["J"]) if "J" in kw else None, int(kw["M"]) if "M" in kw else None, ("even", "odd") if kw.get("parity", "both") == "both" else (kw["parity"],))
    show(rows)
    if "csv" in kw: write_rows(kw["csv"], rows)
    return 0


def md(path):
    """the tables of proof/A_all_modes_tensor.md from the CSV: the rightmost lambda of the even class (the odd class gives the same real part), then the shifts lambda + l of the two real families"""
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
    for l in (2, 3):
        c = lambda f: get[("second", "inf", l, "even", f)]; print(f"| {l} | {float(c('any')['lambda_re']):.6f} {'±' if float(c('any')['lambda_im']) > 1e-3 else ''} {float(c('any')['lambda_im']):.4f}i | {float(c('+')['lambda_re']):.6f} | {float(c('-')['lambda_re']):.6f} |")
    for lo, hi in ((0, 20), (21, 100)):
        ch = max(max(float(r["change_J"]), float(r["change_M"])) for r in rows if r["solution"] == "first" and r["class"] == "even" and r["sign"] == "any" and lo <= int(r["l"]) <= hi)
        print(f"\nlargest change in J or M among the first table's entries, first solution, l {'<= 20' if hi == 20 else '= 40, 100'}: {ch:.1e}")
    ch = max(max(float(r["change_J"]), float(r["change_M"])) for r in rows if r["solution"] == "second" and r["class"] == "even"); print(f"second solution: {ch:.1e}")


def job(a): return rows_for(*a)


def table():
    """the table of proof/A_all_modes_tensor.md: first solution, l = 2, 3, 4, 6, 10, 20 at D = inf, 10000, 2002, 1114, 500, 200; second solution, l = 2, 3 at D = inf; and l = 40, 100 at the finite D that converge"""
    import multiprocessing as mp
    jobs = [("first", l, D, kw["states"]) for l in (2, 3, 4, 6, 10, 20) for D in ("inf", "10000", "2002", "1114", "500", "200")] + [("second", l, "inf", kw["states"]) for l in (2, 3)]
    jobs += [("first", 40, D, kw["states"]) for D in ("10000", "2002", "1114", "500", "200")] + [("first", 100, D, kw["states"]) for D in ("10000", "2002", "1114", "500")]    # beyond the task's table; l = 100 at D = 200 does not converge
    with mp.get_context("spawn").Pool(int(kw.get("procs", 4))) as pool: out = pool.map(job, jobs, chunksize=1)
    rows = [r for o in out for r in o]; show(rows); write_rows(kw["csv"], rows); return 0


def resid(l, D):
    """an eigenvector of the pair, as psi = e^(lam tau) x^l chi, put into the covariant equation T1 (check 2 of `eqs`) with the background's own c, c_tau, c_x (series) and b = 1 + e1 u E, at points of the disc"""
    sol = kw.get("solution", "first"); bg = Bg(os.path.join(kw["states"], f"{sol}_{D}.npz")); J, M, par = int(kw.get("J", 40)), int(kw.get("M", 15)), kw.get("parity", "even"); e, rho, w = bg.e, bg.rho, bg.w
    n = bg.n if e else 1e9; e1 = e / (1 - e); op = Op(bg, l, J, M, par); ev, vec = spectrum(op); c0 = centre(op, vec)
    lamt = float(kw.get("lam", -l)); k = min((k for k in range(len(ev)) if abs(c0[k]) < 0.5), key=lambda k: abs(ev[k] - lamt)); lam = ev[k]; chi = vec[:op.N, k] / rho ** op.jj
    Lang = l * l if mutate == "angular" else l * (l + n - 1) if e else None
    if not e: say("D = inf: T1 has n = inf; use a finite D"); return 1
    jc, mc = np.meshgrid(np.arange(bg.J + 1), np.arange(-bg.H, bg.H + 1), indexing="ij"); cj = bg.cc / rho ** jc; Ej = bg.Ec / rho ** jc
    def ser(coef, jj, mm, p0, sig0, x, tau):
        """value, d_tau, d_x, d_xx of sum coef x^(p0 + 2 jj) e^((sig0 + i mm w) tau) (u = e x^2 inside the coefficients)"""
        pw = p0 + 2 * jj; sg = sig0 + 1j * mm * w; base = coef * e ** jj * x ** pw * np.exp(sg * tau)
        return base.sum(), (sg * base).sum(), (pw * base).sum() / x, (pw * (pw - 1) * base).sum() / x ** 2
    worst = 0.0; rng = np.random.default_rng(5)
    for _ in range(4):
        x = np.sqrt(rng.uniform(0.2, 0.5) * rho / e); tau = rng.uniform(0, 1)
        psi, psit, psix, psixx = ser(chi, op.jj, op.mm, l, lam, x, tau)
        N = lambda: None
        # N = psi_tau + x psi_x and its derivatives, from the series with the factor (sg + p0 + 2 jj)
        pw = l + 2 * op.jj; sg = lam + 1j * op.mm * w; base = chi * e ** op.jj * x ** pw * np.exp(sg * tau); fac = sg + pw
        Nv, Nt, Nx = (fac * base).sum(), (sg * fac * base).sum(), (pw * fac * base).sum() / x
        cv, ct, cx, _ = ser(cj.ravel(), jc.ravel(), mc.ravel(), 0, 0.0, x, tau); Ev = ser(Ej.ravel(), jc.ravel(), mc.ravel(), 0, 0.0, x, tau)[0]; u = e * x * x; b = 1 + e1 * u * Ev
        RT1 = cv * psixx + cx * psix + n / x * cv * psix - ((Nt + x * Nx + Nv) / cv - Nv * (ct + x * cx) / cv ** 2) - cv * b * Lang * psi / x ** 2
        size = abs(cv * psixx) + abs(cx * psix) + abs(n / x * cv * psix) + abs(cv * b * Lang * psi / x ** 2); worst = max(worst, abs(RT1) / size)
    ok = worst < 1e-5 and not mutate; say(f"{sol} D {D} l {l} {par}: eigenvalue {lam:.9f}; |R_T1| / (size of its terms) at 4 points of the disc, at most {worst:.1e}"); return int(not ok)


def winding(F, corners, step=0.05):
    """the change of the argument of F along the closed polygon, in turns; F(lam) -> (sign, log|det|)"""
    tot, prev = 0.0, None
    for p, q in zip(corners[:-1], corners[1:]):
        t = 0.0; sg = F(p)[0]; prev = sg if prev is None else prev
        while t < 1 - 1e-12:
            h = min(step / abs(q - p), 1 - t)
            while True:
                sg = F(p + (q - p) * (t + h))[0]; d = np.angle(sg * np.conj(prev))
                if abs(d) < 0.8 or h < 1e-7: break
                h /= 2
            tot += d; prev = sg; t += h
    return tot / (2 * np.pi)


def count(l, D):
    sol = kw.get("solution", "first"); bg = Bg(os.path.join(kw["states"], f"{sol}_{D}.npz")); J, M = int(kw.get("J", 30)), int(kw.get("M", 13)); a, R = float(kw.get("a", -0.1)), float(kw.get("R", 8)); w = bg.w; bad = 0
    for par in (("even", "odd") if kw.get("parity", "both") == "both" else (kw["parity"],)):
        if mutate == "parity": par = "odd" if par == "even" else "even"
        op = Op(bg, l, J, M, par); eye = np.eye(op.N); s0 = float(kw.get("s0", 0.137)) * w
        F = lambda lam: np.linalg.slogdet(eye - op.K(lam)); lo, hi = s0 - w, s0 + w
        n = winding(F, [a + 1j * lo, R + 1j * lo, R + 1j * hi, a + 1j * hi, a + 1j * lo]); ev = np.linalg.eigvals(op.mat)
        inr = lambda z: (z.real > a) & (z.real < R) & (z.imag > lo) & (z.imag < hi)
        zeros = int(np.sum(inr(ev))); poles = int(np.sum(inr(-op.dchi)) + np.sum(inr(-op.dQ)))
        ok = abs(n - round(n)) < 0.05 and (round(n) == zeros - poles or poles > 0 and "want" in kw) and ("want" not in kw or round(n) == int(kw["want"])); bad += not ok
        say(f"{sol} D {D} l {l} {par}: winding of det(1 - K) on Re lam {a} .. {R}, Im {lo:.3f} .. {hi:.3f}: {n:+.4f}; eigenvalues of the block in it: {zeros}, poles of K in it: {poles}" + ("" if ok else "  FAIL"))
    return int(bad > 0)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "eqs": sys.exit(int(bool(eqs())))
    if a[0] == "flat": sys.exit(int(bool(flat())))
    if a[0] == "zero": sys.exit(zero(a[1]))
    if a[0] == "modes": sys.exit(modes(int(a[1]), a[2]))
    if a[0] == "table": sys.exit(table())
    if a[0] == "md": sys.exit(md(a[1]) or 0)
    if a[0] == "resid": sys.exit(resid(int(a[1]), a[2]))
    if a[0] == "count": sys.exit(count(int(a[1]), a[2]))
