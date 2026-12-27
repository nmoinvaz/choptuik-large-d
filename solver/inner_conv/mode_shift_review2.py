#!/usr/bin/env python3
"""mode_shift_review2.py: a second review of the shift theorem of proof/A_all_modes_shift.md and of the counts 11 and 13 (#1330).

Written without mode_shift_check.py, mode_shift_review.py, mode_zeros.py or mode_field.py. Each subcommand exits 1 when a check fails.
Shared with the work under review: the stored ladder states (raw folder I1326-law-mm5), which hold Y(v, theta) in v = u/(u + a) with
Y = -t kappa, z = s/t^2 = u/2, sigma = 1/2; and data/modes_by_solution.csv (solutions 1 to 5).

    mode_shift_review2.py algebra [--mutate=sign|gauge|coef|drift|lin]
        PDE-level sympy (functions of t and s, D = (1/c) d_t, no jets): the linearized equations from c -> c(1 + eps g), phi -> phi + eps p;
        the proposition; the two error equations of the converse; f_s = D^2 f - sigma kappa^2 f. sign: g with -sigma kappa f; gauge: a_s without
        f D kappa; coef: p = 2 D f + kappa a; drift: f_s without a D kappa; lin: delta kappa = D p - 2 g kappa.
    mode_shift_review2.py numtest STATE.txt [--J=40 --M=41 --pair=1 --target=RE,IM --mutate=shift|sigma|gauge|back]
        solution 2: one growing test-field pair (own matrix, own series algebra), mapped to (p, g) and checked against the linearized
        equations, then mapped back by the converse's three steps and compared with the eigenvector. shift: checked at rate + 1; sigma: sigma = 1;
        gauge: g(s = 0) != 0 in the converse; back: the continuation of f without the a D kappa term.
    mode_shift_review2.py rates STATE.txt [--J=90 --M=31 --b=0.5 --out=DIR --csv=mode_field.csv --solution=N --above=2.5 --mutate=q|b]
        the test field's spectrum in the variable w = u/(u + b a) (b = 1 is the state's own v), the background re-expanded by own binomial sums and
        c by own recurrence; dense eigenvalues of the 2N matrix; compares with the CSV of mode_field.py (path --csv) and lists the rest.
        q: the Q equation without its +1.
    mode_shift_review2.py compare RATES.json --csv=PATH --solution=N [--above=0.2]
        the rows of that CSV against a list written by `rates`, and the eigenvalues of the list that no row has.
    mode_shift_review2.py recount RAW [--csv=data/mode_field.csv --out=data/mode_shift_recount.csv --check --mutate=drop|move]
        the counts of solutions 8 to 10 from the lists that `rates` stored in RAW/o<solution>/ (raw folder I1330-surface-modes8 of
        choptuik-large-d-raw2): the eigenvalues with Re L > 0.2, taken mod 2 i omega, against every row of the CSV there. Every row must be met
        within 1e-4 and no eigenvalue may be left over. growing: the spherical rows met, less the shift of time at L = 1. --check compares with
        --out and writes nothing. drop: the largest eigenvalue left out; move: one eigenvalue moved by 1e-3. Both must exit 1.
    mode_shift_review2.py score --csv=PATH --st6=n6.txt --st7=n7.txt [--ladder=data/mode_zeros_ladder.csv] [--mutate=fc]    (fc: the forecast's real parts raised by 0.05)
        scores the forecast of notes/MODE_ZEROS.md section 6 against the CSV of mode_field.py.
float64 only: no 80-bit np.longdouble, so it runs on ARM Macs. Memory: `rates` at J = 110, M = 35 holds 2.1 GB (2 threads of BLAS); run `algebra` under `ulimit -v 3000000`.
States and the CSV: raw folder I1326-law-mm5 (law_states.tar.xz: st/n2.txt, e25/n4.txt, e25/n6.txt, e25/n7.txt) and solver/inner_conv/data/mode_field.csv of branch wip/i1330-modes67.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
bad = 0
T0 = time.time()


def check(label, ok, info=""):
    global bad
    bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)


# ------------------------------------------------------------------------------------------------ 1. algebra
def algebra():
    import sympy as sp
    t, s, sg, eps = sp.symbols("t s sigma epsilon")
    fn = lambda n: sp.Function(n)(t, s)
    phi, c, u, a, p, g, f, P, G = (fn(n) for n in ("phi", "c", "u", "a", "p", "g", "f", "P", "G"))
    D = lambda e: sp.diff(e, t) / c
    kap = D(phi)
    R = {}

    def ds(e):
        e = sp.diff(e, s); reps = {}
        for d in e.atoms(sp.Derivative):
            if d.expr in R:
                cnt = dict(d.variable_count); k = cnt.get(t, 0)
                if cnt.get(s, 0) == 0: continue
                assert cnt.get(s, 0) == 1, "second s-derivative"
                reps[d] = sp.diff(R[d.expr], t, k) if k else R[d.expr]
        return e.xreplace(reps)

    def zero(e): return sp.simplify(sp.cancel(sp.together(sp.expand(e)))) == 0
    dk = lambda q, h: D(q) - (2 if mutate == "lin" else 1) * h * kap
    # 1. linearization from the nonlinear system
    cc = c * (1 + eps * G); ph = phi + eps * P; Dn = lambda e: sp.diff(e, t) / cc
    bg = {sp.Derivative(phi, s): D(D(phi)), sp.Derivative(c, s): sg * kap ** 2 * c}
    r1 = sp.diff(sp.diff(ph, s) - Dn(Dn(ph)), eps).subs(eps, 0).subs(bg)
    r2 = sp.diff(sp.diff(cc, s) - sg * Dn(ph) ** 2 * cc, eps).subs(eps, 0).subs(bg)
    check("linearized wave equation is P_s = D(dk) - G D kappa, dk = D P - G kappa", zero(r1 - (sp.diff(P, s) - (D(dk(P, G)) - G * D(kap)))))
    check("linearized c equation is G_s = 2 sigma kappa dk", zero(r2 - c * (sp.diff(G, s) - 2 * sg * kap * dk(P, G))))
    # 2. the proposition
    R.update({phi: D(D(phi)), c: sg * kap ** 2 * c, u: D(D(u)),
              a: sg * (kap ** 2 * a + kap * D(D(u)) - (0 if mutate == "gauge" else 1) * D(u) * D(kap))})
    pp = (2 if mutate == "coef" else 1) * D(D(u)) + kap * a; gg = D(a) + (-sg if mutate == "sign" else sg) * kap * D(u); dkk = D(pp) - gg * kap
    check("proposition: d_s p = D(dk) - g D kappa for p = D f + kappa a", zero(ds(pp) - (D(dkk) - gg * D(kap))))
    check("proposition: d_s g = 2 sigma kappa dk for g = D a + sigma kappa f", zero(ds(gg) - 2 * sg * kap * dkk))
    # 3. the converse: p, g free solutions; f, a continued by the two equations without t-derivatives of f, a
    dkp = D(p) - g * kap
    R.clear()
    R.update({phi: D(D(phi)), c: sg * kap ** 2 * c, p: D(dkp) - g * D(kap), g: 2 * sg * kap * dkp,
              f: dkp - (0 if mutate == "drift" else 1) * a * D(kap), a: sg * (kap * p - f * D(kap))})
    E1 = D(f) + kap * a - p; E2 = D(a) + sg * kap * f - g
    check("error E1: d_s E1 = -sigma kappa^2 E1 - D kappa E2 (no derivative of E)", zero(ds(E1) - (-sg * kap ** 2 * E1 - D(kap) * E2)))
    check("error E2: d_s E2 = -sigma kappa^2 E2 - sigma D kappa E1", zero(ds(E2) - (-sg * kap ** 2 * E2 - sg * D(kap) * E1)))
    D2f = D(p) - D(kap) * a - kap * (g - sg * kap * f)
    check("with E = 0: f_s = D^2 f - sigma kappa^2 f", zero(R[f] - (D2f - sg * kap ** 2 * f)))
    # the heat identity behind step 3: d_s(Du - f) = -sigma kappa^2 (Du - f) when u_s = Df
    R.clear(); R.update({phi: D(D(phi)), c: sg * kap ** 2 * c, f: D(D(f)) - sg * kap ** 2 * f, u: D(f)})
    check("step 3: u_s = D f and f_s = D^2 f - sigma kappa^2 f give d_s(D u - f) = -sigma kappa^2 (D u - f)",
          zero(ds(D(u) - f) - (-sg * kap ** 2 * (D(u) - f))))


# ------------------------------------------------------------------------------------------------ 2. series in w x Fourier
def load_state(path):
    tk = open(path).read().split(); Ms, Js = int(tk[0]), int(tk[1]); a, om = float(tk[2]), float(tk[3])
    K = (Ms + 1) // 2; x = np.array(tk[4:], float).reshape(Js + 1, 2, K, 2)
    return dict(M=Ms, J=Js, a=a, omega=om, Y=x[:, 0, :, 0] + 1j * x[:, 0, :, 1])


class Bg:
    """Y, c and 1/c as arrays [power j <= J, harmonic mu + H], in w = u/(u + b), b = beta * a (beta = 1: the state's variable)"""

    def __init__(s, st, J, H, beta):
        from math import comb
        s.J, s.H, s.om, s.a = J, H, st["omega"], st["a"]; s.b = beta * s.a; s.n = 2 * H + 1
        Yv = np.zeros((J + 1, s.n), complex)
        for i in range(st["Y"].shape[1]):
            m = 2 * i + 1
            if m <= H: Yv[:, H + m] = st["Y"][:J + 1, i]; Yv[:, H - m] = np.conj(st["Y"][:J + 1, i])
        r = (s.a - s.b) / s.a * (-1 if mutate == "b" else 1)       # v = b w / (a + (b - a) w);  v^j = (b/a)^j w^j (1 - r w)^(-j)
        if beta == 1: s.Y = Yv
        else:
            s.Y = np.zeros_like(Yv); s.Y[0] = Yv[0]
            for k in range(1, J + 1):
                for j in range(1, k + 1): s.Y[k] += Yv[j] * (comb(k - 1, j - 1) * beta ** j * r ** (k - j))
        Y2 = s.mul(s.Y, s.Y); c = np.zeros_like(s.Y); c[0, H] = 1
        for k in range(J):                                       # (1 - w)^2 c_w = (b/4) c Y^2
            g = s.b / 4 * sum(s.hc(c[i], Y2[k - i]) for i in range(k + 1)) + 2 * k * c[k] - ((k - 1) * c[k - 1] if k > 0 else 0)
            c[k + 1] = g / (k + 1)
        s.c = c; d = np.zeros_like(c); d[0, H] = 1
        for j in range(1, J + 1): d[j] = -sum(s.hc(c[i], d[j - i]) for i in range(1, j + 1))
        s.ci = d; s.mu = np.arange(-H, H + 1)

    def hc(s, x, y): return np.convolve(x, y)[s.H:s.H + s.n]

    def mul(s, A, B):
        out = np.zeros_like(A)
        for j in range(s.J + 1): out[j] = sum(s.hc(A[i], B[j - i]) for i in range(j + 1))
        return out

    def T(s, F):                                                 # u d/du = w (1 - w) d/dw
        out = np.zeros_like(F); j = np.arange(s.J + 1)[:, None]; out += j * F; out[1:] -= j[:-1] * F[:-1]; return out

    def Du(s, F):                                                # d/du = (1 - w)^2 / b d/dw
        out = np.zeros_like(F); j = np.arange(s.J + 1)[:, None]
        out[:-1] += (j[:-1] + 1) * F[1:]; out -= 2 * j * F; out[1:] += j[:-1] * F[:-1]
        return out / s.b

    def Dt(s, x, F):                                             # c D of (-t)^(-x) F, without the factor c^-1 and (-t)^(-x-1): (x + i mu omega + 2T) F
        return (x + 1j * s.mu * s.om)[None, :] * F + 2 * s.T(F)

    def D(s, x, F): return s.mul(s.ci, s.Dt(x, F))


def background_residual(bg, jmax, hmax=25):
    """kappa_s = D^2 kappa - sigma kappa^3 for kappa = Y/(-t), s = u t^2/2, sigma = 1/2:  2 Y_u = c^-1 (2 + ..) c^-1 (1 + ..) Y - Y^3/2"""
    Y = bg.Y; lhs = 2 * bg.Du(Y); rhs = bg.D(2, bg.D(1, Y)) - bg.mul(bg.mul(Y, Y), Y) / 2
    sel = np.abs(bg.mu) <= hmax            # the state keeps harmonics to 49 and is converged to 1e-13 only below about 25
    d = np.abs(lhs - rhs)[:jmax][:, sel]; return d.max(), np.abs(lhs[:jmax][:, sel]).max()


def test_matrix(bg, J, M, mut=None):
    """lam [chi; Q] = A [chi; Q]:  (lam + i mu om + 2T) chi = c Q,  (lam + 1 + i mu om + 2T) Q = 2 c chi_u, on odd mu, |mu| <= M"""
    mus = np.arange(-M, M + 1, 2); n = len(mus); N = (J + 1) * n; H = bg.H
    idx = H + mus[:, None] - mus[None, :]
    Cb = [bg.c[k][idx] for k in range(J + 1)]
    C = np.zeros((N, N), complex)
    for j in range(J + 1):
        for i in range(j + 1): C[j * n:(j + 1) * n, i * n:(i + 1) * n] = Cb[j - i]
    Dm = np.zeros((N, N))
    for j in range(J + 1):
        Dm[j * n:(j + 1) * n, j * n:(j + 1) * n] = -2 * j * np.eye(n) / bg.b
        if j < J: Dm[j * n:(j + 1) * n, (j + 1) * n:(j + 2) * n] = (j + 1) * np.eye(n) / bg.b
        if j: Dm[j * n:(j + 1) * n, (j - 1) * n:j * n] = (j - 1) * np.eye(n) / bg.b
    G = np.zeros((N, N), complex)
    for j in range(J + 1):
        G[j * n:(j + 1) * n, j * n:(j + 1) * n] = np.diag(1j * mus * bg.om + 2 * j)
        if j: G[j * n:(j + 1) * n, (j - 1) * n:j * n] = -2 * (j - 1) * np.eye(n)
    A = np.zeros((2 * N, 2 * N), complex)
    A[:N, :N] = -G; A[:N, N:] = C
    A[N:, N:] = -(G + (0 if mut == "q" else 1) * np.eye(N)); A[N:, :N] = 2 * (C @ Dm)
    return A, mus, n


# ------------------------------------------------------------------------------------------------ 3. numerical test of the theorem
def numtest(path):
    J, M = int(kw.get("J", 40)), int(kw.get("M", 41)); pair = int(kw.get("pair", 1)); st = load_state(path)
    jm, mm = int(kw.get("jm", 12)), int(kw.get("mm", M - 16))     # the residuals are read on powers < jm and harmonics |mu| <= mm: higher ones carry the truncation
    H = 2 * M + 2; bg = Bg(st, J, H, 1.0); om = bg.om; sg = 1.0 if mutate == "sigma" else 0.5
    r, sc = background_residual(bg, jm)
    check("state solves kappa_s = D^2 kappa - sigma kappa^3 (own equation, sigma = 1/2, s = u t^2 / 2)", r < 1e-9 * max(1, sc), f"(max {r:.1e} against {sc:.1e}, powers < {jm}, |mu| <= 25; omega {om:.9f})")
    A, mus, n = test_matrix(bg, J, M); N = (J + 1) * n
    ev, V = np.linalg.eig(A)
    cand = [i for i in range(len(ev)) if ev[i].real > 0.05 and abs(ev[i].imag) < om and ev[i].imag > 0]
    cand.sort(key=lambda i: -ev[i].real)
    print("   growing test-field eigenvalues (Re > 0.05, 0 < Im < omega):", " ".join(f"{ev[i]:.6f}" for i in cand[:6]))
    if "target" in kw:
        tz = complex(*[float(q) for q in kw["target"].split(",")]); i0 = int(np.argmin(abs(ev - tz))); pair = 0
    else: i0 = cand[pair - 1] if cand else None
    lam = ev[i0]
    # spherical rate of solution 2 from the CSV of the stored states minus 2 is 0.2069764859 + 1.1873818809i
    check("the pair's rate is within 1e-5 of 0.2069764859 + 1.1873818809i (solution 2's spherical rate minus 2, data/modes_by_solution.csv)",
          abs(lam - (0.2069764859 + 1.1873818809j)) < 1e-5 or pair != 1 or "target" in kw, f"(lam = {lam:.10f})")
    x = V[:, i0]; x = x / x[np.argmax(abs(x))]
    # refine by inverse iteration
    for _ in range(3):
        x = np.linalg.solve(A - (lam + 1e-10) * np.eye(2 * N), x); x /= x[np.argmax(abs(x))]
    lam = (x.conj() @ (A @ x)) / (x.conj() @ x); res = np.linalg.norm(A @ x - lam * x) / np.linalg.norm(x)
    print(f"   eigenvalue after inverse iteration {lam:.12f}, residual {res:.1e}")
    h = bg.H; X = np.zeros((J + 1, bg.n), complex); Qf = np.zeros_like(X)
    for j in range(J + 1):
        X[j, h + mus] = x[j * n:(j + 1) * n]; Qf[j, h + mus] = x[N + j * n:N + (j + 1) * n]
    # forward: f = Q, a from a_s = sigma (kappa^2 a + kappa D f - f D kappa) with a(s = 0) from D a = -sigma kappa f
    lt = lam; Y = bg.Y; sh = 1 if mutate == "shift" else 2
    DfQ = bg.D(lt + 1, Qf); DYk = bg.D(1, Y)                    # D f (power lt + 2), D kappa (power 2) without their (-t) factors
    src = -sg * bg.mul(Y, Qf)                                     # (lt + 1 + i mu om) A0 = -sigma Y0 Q0 at u = 0 (c = 1)
    Aa = np.zeros_like(X); H0 = h + np.arange(-H, H + 1)
    den = lt + 1 + 1j * bg.mu * om
    Aa[0] = src[0] / den
    Yo = bg.mul(Y, Y)
    for j in range(J):                                            # 2 A_u = sigma [Y^2 A + Y D f - f D kappa]; A_u = (A_{j+1}... ) from the series
        rhs = sg * (sum(bg.hc(Yo[i], Aa[j - i]) for i in range(j + 1)) + sum(bg.hc(Y[i], DfQ[j - i]) for i in range(j + 1))
                    - sum(bg.hc(Qf[i], DYk[j - i]) for i in range(j + 1)))
        # (A_u)_j = ((j+1) A_{j+1} - 2 j A_j + (j-1) A_{j-1}) / b = rhs / 2
        Aa[j + 1] = (bg.b * rhs / 2 + 2 * j * Aa[j] - (j - 1) * (Aa[j - 1] if j else 0)) / (j + 1)
    Pf = bg.D(lt + 1, Qf) + bg.mul(Y, Aa)                         # p = D f + kappa a, power lt + 2
    print(f"   sizes: max |chi| {np.abs(X).max():.2e}, |f| {np.abs(Qf).max():.2e}, |a| {np.abs(Aa).max():.2e}, |p| {np.abs(Pf).max():.2e}")
    Gf = bg.D(lt + 1, Aa) + sg * bg.mul(Y, Qf)                    # g = D a + sigma kappa f
    check("g = 0 at s = 0 (the gauge)", np.abs(Gf[0]).max() < 1e-12 * np.abs(Gf).max() + 1e-14, f"(max |G_0| {np.abs(Gf[0]).max():.1e})")
    ls = lt + sh                                                  # rate of the spherical pair (2 if the theorem is right)
    K1 = bg.D(ls, Pf) - bg.mul(Gf, Y)                             # delta kappa = D p - g kappa, power ls + 1
    e1 = 2 * bg.Du(Pf) - (bg.D(ls + 1, K1) - bg.mul(Gf, bg.D(1, Y)))
    e2 = bg.Du(Gf) - sg * bg.mul(Y, K1)
    sel = np.abs(bg.mu) <= mm
    rd = lambda F: F[:jm][:, sel]
    s1 = max(np.abs(rd(2 * bg.Du(Pf))).max(), np.abs(rd(bg.D(ls + 1, K1))).max()); s2 = np.abs(rd(bg.Du(Gf))).max()
    r1, r2 = np.abs(rd(e1)).max() / s1, np.abs(rd(e2)).max() / s2
    if "v" in kw:
        for j in range(0, jm, 3): print(f"     power {j}: |e1| {np.abs(e1[j][sel]).max():.1e} |e2| {np.abs(e2[j][sel]).max():.1e} |P| {np.abs(Pf[j]).max():.1e} |G| {np.abs(Gf[j]).max():.1e}")
    check("linearized wave equation 2 P_u = c^-1 (ls + 1 + i mu om + 2T) K - G c^-1 (1 + ..) Y holds at rate lt + 2", r1 < 1e-8, f"(relative residual {r1:.1e}, powers < {jm})")
    check("linearized c equation G_u = sigma Y K holds at rate lt + 2", r2 < 1e-8, f"(relative residual {r2:.1e})")
    # backward, by the converse's steps
    Pg, Gg = Pf.copy(), Gf.copy()
    if mutate == "gauge": Gg[0] = Gg[0] + 0.01 * np.roll(Y[0], 1)
    # step 1 at s = 0: (lt + 1 + i mu om) Q0 + Y0 A0 = P0 ; (lt + 1 + i mu om) A0 + sigma Y0 Q0 = G0 on the harmonics of Q (odd) and A (even), |mu| <= 2 M
    mq = np.arange(-M, M + 1, 2); ma = np.arange(-M - 1, M + 2, 2)
    nq, na = len(mq), len(ma); Mat = np.zeros((nq + na, nq + na), complex); rhs0 = np.zeros(nq + na, complex)
    Y0 = Y[0]
    for i, m in enumerate(mq):
        Mat[i, i] = lt + 1 + 1j * m * om; rhs0[i] = Pg[0, h + m]
        for k, mm in enumerate(ma):
            if abs(m - mm) <= H: Mat[i, nq + k] = Y0[h + m - mm]
    for k, mm in enumerate(ma):
        Mat[nq + k, nq + k] = lt + 1 + 1j * mm * om; rhs0[nq + k] = Gg[0, h + mm]
        for i, m in enumerate(mq):
            if abs(mm - m) <= H: Mat[nq + k, i] = sg * Y0[h + mm - m]
    sol = np.linalg.solve(Mat, rhs0)
    Qb = np.zeros_like(X); Ab = np.zeros_like(X); Qb[0, h + mq] = sol[:nq]; Ab[0, h + ma] = sol[nq:]
    Dk = bg.D(1, Y)
    for j in range(J):                                            # 2 Q_u = dk - a D kappa;  2 A_u = sigma (Y P - Q D kappa)
        dkj = K1
        qr = (dkj[j] - (0 if mutate == "back" else 1) * sum(bg.hc(Ab[i], Dk[j - i]) for i in range(j + 1))) / 1.0
        ar = sg * (sum(bg.hc(Y[i], Pg[j - i]) for i in range(j + 1)) - sum(bg.hc(Qb[i], Dk[j - i]) for i in range(j + 1)))
        Qb[j + 1] = (bg.b * qr / 2 + 2 * j * Qb[j] - (j - 1) * (Qb[j - 1] if j else 0)) / (j + 1)
        Ab[j + 1] = (bg.b * ar / 2 + 2 * j * Ab[j] - (j - 1) * (Ab[j - 1] if j else 0)) / (j + 1)
    # u at s = 0: (lt + i mu om) chi0 = Q0 ; continue by 2 chi_u = c^-1 (lt + 1 + ..) Q
    Xb = np.zeros_like(X); Xb[0] = Qb[0] / (lt + 1j * bg.mu * om + 0j)
    DQ = bg.D(lt + 1, Qb)
    for j in range(J):
        Xb[j + 1] = (bg.b * DQ[j] / 2 + 2 * j * Xb[j] - (j - 1) * (Xb[j - 1] if j else 0)) / (j + 1)
    jm2 = jm
    dq = np.abs(rd(Qb - Qf)).max() / np.abs(rd(Qf)).max(); da = np.abs(rd(Ab - Aa)).max() / np.abs(rd(Aa)).max()
    dx = np.abs(rd(Xb - X)).max() / np.abs(rd(X)).max()
    check("the converse recovers f = Q from (p, g)", dq < 1e-8, f"(relative difference {dq:.1e}, powers < {jm2})")
    check("the converse recovers a", da < 1e-8, f"({da:.1e})")
    check("the converse recovers u = chi, the eigenvector of the test field", dx < 1e-8, f"({dx:.1e})")
    return bad


# ------------------------------------------------------------------------------------------------ 4. rates of solution 6 in another variable
def rates(path):
    import scipy.linalg as sl
    J, M = int(kw.get("J", 90)), int(kw.get("M", 31)); beta = float(kw.get("b", 0.5)); st = load_state(path); H = min(2 * M + 2, 2 * st["M"])
    t0 = time.time(); bg = Bg(st, J, H, beta); om = bg.om
    r, sc = background_residual(bg, J // 3)
    check("state, re-expanded in w = u/(u + b a), solves kappa_s = D^2 kappa - sigma kappa^3", r < 1e-6 * max(1, sc), f"(max {r:.1e} against {sc:.1e}, powers < {J // 3}, |mu| <= 25; b/a = {beta})")
    A, mus, n = test_matrix(bg, J, M, mutate if mutate == "q" else None)
    print(f"   matrix {A.shape[0]} built in {time.time() - t0:.0f} s; omega {om:.9f}", flush=True)
    ev = sl.eigvals(A, overwrite_a=True, check_finite=False)
    t1 = time.time(); print(f"   dense eigenvalues in {t1 - t0:.0f} s", flush=True)
    sel = ev[(ev.real > -2.2) & (abs(ev.imag) <= 1.08 * om)]; sel = sel[np.argsort(-sel.real)]
    out = [dict(re=float(z.real), im=float(z.imag)) for z in sel]
    json.dump(dict(J=J, M=M, beta=beta, omega=om, eig=out), open(os.path.join(kw.get("out", "."), f"rates_J{J}_M{M}_b{beta}.json"), "w"), indent=1)
    for z in sel[:16]: print(f"   lam {z.real:+.7f} {z.imag:+.7f}i   L {z.real + 2:+.7f}")
    if "csv" in kw: compare(os.path.join(kw.get("out", "."), f"rates_J{J}_M{M}_b{beta}.json"))
    return bad


def sha(path):
    import hashlib
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def read_csv(path):
    import csv
    return list(csv.DictReader(open(path)))


def compare(path):
    ref = read_csv(kw["csv"]); sol = kw["solution"]; print(f"   CSV {kw['csv']} (sha256 {sha(kw['csv'])[:16]}), solution {sol}")
    rows = [r for r in ref if r["solution"] == sol and r["role"] == "spherical"]
    got = json.load(open(path)); om = got["omega"]; ev = np.array([complex(e["re"], e["im"]) for e in got["eig"]])
    worst = 0.0; above = float(kw.get("above", 0.2))
    for r in rows:
        L = complex(float(r["rate_re"]), float(r["rate_im"]))
        if L.real < above: continue
        d = min(abs(ev + 2 - L - 2j * om * k).min() for k in (-1, 0, 1)); worst = max(worst, d)
        check(f"solution {sol}: spherical rate {L.real:+.7f}{L.imag:+.7f}i of the CSV is a test-field eigenvalue plus 2", d < 1e-4, f"(distance {d:.1e})")
    allrows = [complex(float(r["rate_re"]), float(r["rate_im"])) for r in ref if r["solution"] == sol]
    extra = [z + 2 for z in ev if z.real > -1.9 and z.imag >= -1e-9 and min(abs(z + 2 - L - 2j * om * k) for L in allrows for k in (-1, 0, 1)) > 1e-2]
    print(f"   eigenvalues with Re L > 0.1 and Im >= 0 of this list that are in no row of the CSV (even mod 2 omega), distance > 1e-2: {len([z for z in extra if z.real > 0.1])}"
          + "".join(f"\n      L {z.real:+.4f} {z.imag:+.4f}i" for z in extra if z.real > 0.1))
    return worst


def recount(raw):
    import csv
    import glob
    here = os.path.dirname(os.path.abspath(__file__)); ref, out = read_csv(kw.get("csv", f"{here}/data/mode_field.csv")), []
    out_csv = kw.get("out", f"{here}/data/mode_shift_recount.csv")
    for path in sorted(glob.glob(f"{raw}/o*/rates_J*.json"), key=lambda p: (int(p.split("/o")[-1].split("/")[0]), p)):
        sol = path.split("/o")[-1].split("/")[0]; got = json.load(open(path)); om = got["omega"]
        apart = lambda z, w: min(abs(z - w - 2j * om * k) for k in (-1, 0, 1))
        classes = []
        for z in (complex(e["re"] + 2, e["im"]) for e in got["eig"]):
            if z.real > 0.2 and all(apart(z, w) > 1e-3 for w in classes): classes.append(z)
        if mutate == "drop": classes = classes[1:]
        if mutate == "move": classes[0] += 1e-3
        rows = [(r["role"], complex(float(r["rate_re"]), float(r["rate_im"]))) for r in ref if r["solution"] == sol and float(r["rate_re"]) > 0.2]
        near = [min(apart(z, L) for z in classes) for _, L in rows]
        left = [z for z in classes if min(apart(z, L) for _, L in rows) > 1e-4]
        met = [L for (role, L), d in zip(rows, near) if role == "spherical" and d < 1e-4]
        grow = sum(abs(L - 1) > 1e-3 for L in met)
        check(f"solution {sol}, J {got['J']}, M {got['M']}: {len(rows)} rows met, none left over, {grow} growing", max(near) < 1e-4 and not left and len(classes) == len(rows)
              and grow == 2 * int(sol) - 1, f"(largest distance {max(near):.1e})")
        out.append(dict(solution=sol, J=str(got["J"]), M=str(got["M"]), eigenvalues=str(len(classes)), rows=str(len(rows)), left_over=str(len(left)), growing=str(grow),
                        largest_distance=f"{max(near):.1e}"))
    check("two sizes for each of solutions 8, 9 and 10", sorted(r["solution"] for r in out) == ["10", "10", "8", "8", "9", "9"])
    if "check" in kw: check(f"the rows of {os.path.basename(out_csv)}", read_csv(out_csv) == out)
    elif not bad and not mutate:
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, list(out[0]), lineterminator="\n"); w.writeheader(); w.writerows(out)


# ------------------------------------------------------------------------------------------------ 5. the forecast
def score():
    rows = read_csv(kw["csv"]); fc = {6: (2.330, 5.422, 4.33), 7: (2.837, 6.444, 4.84)}
    if mutate == "fc": fc = {k: (v[0] + 0.05, v[1], v[2]) for k, v in fc.items()}
    om = {6: load_state(kw["st6"])["omega"], 7: load_state(kw["st7"])["omega"]}
    for sol, (fre, fim, fL) in fc.items():
        rr = [r for r in rows if int(r["solution"]) == sol and r["role"] == "spherical" and float(r["rate_im"]) > 0 and float(r["rate_re"]) > 2.5]
        top = max(rr, key=lambda r: float(r["rate_re"])); L = complex(float(top["rate_re"]), float(top["rate_im"])); lam = L - 2
        alt = 2 * om[sol] - lam.imag
        print(f"   solution {sol}: top pair of the CSV L = {L.real:.6f} + {L.imag:.6f}i, test field {lam.real:.6f} + {lam.imag:.6f}i; 2 omega - Im = {alt:.6f} (omega {om[sol]})")
        check(f"solution {sol}: forecast Re {fre} within 0.01 of {lam.real:.4f}", abs(fre - lam.real) < 0.01, f"(error {fre - lam.real:+.4f})")
        check(f"solution {sol}: forecast Im {fim} within 0.01 of Im taken as 2 omega - Im, {alt:.4f}", abs(fim - alt) < 0.01, f"(error {fim - alt:+.4f})")
        print(f"   solution {sol}: read without the mod 2 omega, the forecast Im {fim} is off from the CSV's {lam.imag:.4f} by {fim - lam.imag:+.4f}")
        check(f"solution {sol}: spherical Re within 0.01 of {fL}", abs(L.real - fL) < 0.01, f"(error {fL - L.real:+.4f})")
    if "ladder" in kw:
        lad = [r for r in read_csv(kw["ladder"]) if r["k"].isdigit() and r["j"].isdigit()]
        top = {int(k): max((r for r in lad if r["k"] == k), key=lambda r: int(r["j"])) for k in {r["k"] for r in lad}}
        ks = [2, 3, 4, 5]; re_ = [float(top[k]["lam_re"]) for k in ks]; gap = [float(top[k]["omega"]) - float(top[k]["lam_im"]) for k in ks]
        def cont(v):
            d = [b - a for a, b in zip(v, v[1:])]; sd = d[-1] - d[-2]; out = []; last = v[-1]; step = d[-1]
            for _ in range(2): step += sd; last += step; out.append(last)
            return out
        r6, r7 = cont(re_); g6, g7 = cont(gap)
        for sol, rr, gg in ((6, r6, g6), (7, r7, g7)):
            fre, fim, _ = fc[sol]; im = om[sol] + (-gg)
            print(f"   solution {sol}: the stated rule (second differences of Re and of the gap, ladder of solutions 2 to 5) gives Re {rr:.4f}, gap {gg:.4f}, Im {im:.4f}")
            check(f"solution {sol}: the forecast's Re {fre} follows from its stated inputs", abs(rr - (fre - (0.05 if mutate == 'fc' else 0))) < 0.002, f"(rule {rr:.4f})")
            check(f"solution {sol}: the forecast's Im {fim} follows from its stated inputs (omega of the M = 49 state)", abs(im - fim) < 0.003, f"(rule {im:.4f})")
    return bad


def main():
    cmd = next((v for v in sys.argv[1:] if not v.startswith("--")), None)
    args = [v for v in sys.argv[1:] if not v.startswith("--")][1:]
    assert cmd in ("algebra", "numtest", "rates", "score", "compare", "recount"), "usage: see the docstring"
    print(f"mode_shift_review2.py {cmd} {('--mutate=' + mutate) if mutate else ''}", flush=True)
    {"algebra": algebra, "numtest": lambda: numtest(args[0]), "rates": lambda: rates(args[0]), "compare": lambda: compare(args[0]), "recount": lambda: recount(args[0]), "score": score}[cmd]()
    print("PASS" if not bad else f"{bad} FAILED", f"({time.time() - T0:.0f} s)"); sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
