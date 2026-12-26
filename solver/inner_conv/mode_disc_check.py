#!/usr/bin/env python3
"""mode_disc_check.py: a growing mode with a small radius of convergence has the full radius (#361, P13; proof/A_all_modes_disc.md).

K(lam) h = A (G I(Y h) + c B(W I(Y h) + c h)) of A_all_modes.md 1, on the space A(r) of series with sum |h_(j,mu)| r^j finite. The
fields are float64 and stored as f[j, mu] = f_(j,mu) rho^j, so the norm at r is sum |f[j, mu]| (r/rho)^j. Nothing here is a bound: the program checks
the constants of the note against the operator itself on a truncated system (j <= JF, |mu| <= MF).

    mode_disc_check.py constants CENTER NAME --out=CSV                  C(r), J, M at r = rho, rho/2, rho/8 (data/mode_disc_constants.csv)
    mode_disc_check.py test CENTER NAME --out=CSV [--mutate=...]        exact modes lam = 0, 1; the bracket's and the tail's column norms against C(r); the tail
                                                                       equation by Neumann iteration, errors in A(r) and A(rho) (data/mode_disc_test.csv)
    mode_disc_check.py free [--mutate=exponent]                         one harmonic of Y = 0, c = 1: h_(j+1)/h_j and the closed form
    mode_disc_check.py finite STATE.npz... --out=CSV                    e > 0: the condition on r, from conv.py states (data/mode_disc_finite.csv)
    mode_disc_check.py symbol [--mutate=sign]                          the principal symbol at e > 0: the cone is u = e c^2
    mode_disc_check.py columns STATE.npz [--mutate=noe]                the columns of K(1) at e > 0 against the bound of the note
    mode_disc_check.py all CENTER1 CENTER2 STATES_DIR --out=DIR         everything above, and the mutations with their exit codes

CENTER1 is inf130.json (first solution, the center of mode_cert.py), CENTER2 centre_36_m131.json (second). Mutations, each exit 1: bpower (B's norm
r instead of 1/r in C), halfi (I without 1/2 in the operator), noW (no W I(Y h) in the operator), smallJ (a head a quarter of J), exponent (free).
CENTER needs 130 powers; STATES_DIR holds st_17_46_D.npz from conv.py (ZERO first 46 0.05 3,7,13,17 then go 17:46:0.05:D). float64, scipy and numpy."""
import csv
import json
import os
import sys
from fractions import Fraction

import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import fftconvolve

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
SIGMA = -0.1
BETA = max(1.0, 2.0 / (2.0 + SIGMA))
BAD = []
CERT_EM2 = {200: 0.011660283, 1000: 2.353e-3, 100000: 2.362e-5}     # e m^2 bounds: data/cone_range.csv (D 200), A_finite_D.md 6 (1000, 100000)


def say(*a): print(*a, flush=True)


def check(name, ok, detail=""):
    BAD.extend([] if ok else [name]); say(f"  [{'ok' if ok else 'FAIL'}] {name} {detail}")


# ---- fields ----------------------------------------------------------------------------------------------------------------------

class Fields:
    """Y, c, W = cY, Z = B W, G = cZ of a center file (json: rho, omega, Y rows [j, mu, re_hi, im_hi, re_lo, im_lo]) on j <= JF, |mu| <= MF"""

    def __init__(s, path, JF, MF):
        d = json.load(open(path)); s.rho = float(Fraction(d["rho"])); s.om = float(d["omega"]); s.JF, s.MF = JF, MF
        s.jj = np.arange(JF + 1)[:, None]; s.mu = np.arange(-MF, MF + 1)[None, :]
        Y = np.zeros((JF + 1, 2 * MF + 1), complex)
        for r in d["Y"]:
            if r[0] <= JF and abs(r[1]) <= MF: Y[r[0], r[1] + MF] = complex(r[2] + r[4], r[3] + r[5])
        s.Y = Y; E = 0.5 * s.mul(Y, Y); c = np.zeros_like(Y); c[0, MF] = 1
        for j in range(1, JF + 1):
            acc = np.zeros(2 * MF + 1, complex)
            for m in range(1, j + 1): acc += np.convolve(E[m - 1], c[j - m])[MF:3 * MF + 1]
            c[j] = s.rho * acc / (2 * j)
        s.c = c; s.W = s.mul(c, Y); Z = np.zeros_like(Y)
        for j in range(JF): Z[j] = (2 * (j + 1) / s.rho) / (2 * j + 2 + 1j * s.mu[0] * s.om) * s.W[j + 1]
        s.Z = Z; s.G = s.mul(c, Z)

    def mul(s, a, b): return fftconvolve(a, b)[:s.JF + 1, s.MF:3 * s.MF + 1]

    def norm(s, f, r): return float(np.sum(np.abs(f) * ((r / s.rho) ** np.arange(s.JF + 1))[:, None]))

    def I(s, f):
        out = np.zeros_like(f); out[1:] = (s.rho / (np.arange(1, s.JF + 1) * (1.0 if MUT == "halfi" else 2.0)))[:, None] * f[:-1]; return out

    def B(s, f, lam):
        out = np.zeros_like(f); out[:-1] = (2 * (s.jj[:-1] + 1) / s.rho) / (2 * s.jj[:-1] + 2 + lam + 1j * s.mu * s.om) * f[1:]; return out

    def A(s, f, lam): return f / (2 * s.jj + 1 + lam + 1j * s.mu * s.om)

    def bracket(s, h, lam):
        """G I(Y h) + c B(W I(Y h) + c h) and K h = A(that)"""
        IY = s.I(s.mul(s.Y, h)); Q = s.mul(s.c, h) + (0 if MUT == "noW" else s.mul(s.W, IY))
        N = s.mul(s.G, IY) + s.mul(s.c, s.B(Q, lam)); return N, s.A(N, lam)


def constants(F, r):
    """the norms at r and C(r) = (r/2)|G||Y| + |c| (beta/r) (|W| (r/2) |Y| + |c|), A_all_modes_disc.md 1. bpower: B's norm beta r"""
    n = {k: F.norm(getattr(F, k), r) for k in ("Y", "c", "W", "G")}; bn = BETA * r if MUT == "bpower" else BETA / r
    C = r / 2 * n["G"] * n["Y"] + n["c"] * bn * (n["W"] * r / 2 * n["Y"] + n["c"]); return n, C


def head_tail(C, om):
    """least J, M with C / min(2J + 3 + sigma, M om) < 1 (the tail is j > J or |mu| > M, |Im lam| <= om)"""
    J = int(np.floor((C - 3 - SIGMA) / 2)) + 1; M = int(np.floor(C / om)) + 1; return max(J, 0), M


def table(F, name):
    rows = []
    for t in (1, 0.5, 0.125):
        r = F.rho * t; n, C = constants(F, r); Cr, Cp = C, constants(F, F.rho)[1]; Cm = max(Cr, Cp); J, M = head_tail(Cm, F.om)
        th = lambda C: C / min(2 * J + 3 + SIGMA, M * F.om)
        rows.append(dict(solution=name, rho=F.rho, omega=F.om, r_over_rho=t, r=r, norm_Y=n["Y"], norm_c=n["c"], norm_W=n["W"], norm_G=n["G"], beta=BETA,
                         C_r=Cr, C_rho=Cp, J=J, M=M, theta_r=th(Cr), theta_rho=th(Cp)))
    return rows


def write(path, rows):
    new = not os.path.exists(path) or os.path.getsize(path) == 0
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader() if new else None; w.writerows(rows)


def cmd_constants(path, name):
    F = Fields(path, 130, 215); rows = table(F, name)
    for r in rows: say(f"{name} r/rho {r['r_over_rho']:<6} |Y| {r['norm_Y']:.4f} |c| {r['norm_c']:.4f} |W| {r['norm_W']:.4f} |G| {r['norm_G']:.4f} C(r) {r['C_r']:.2f} C(rho) {r['C_rho']:.2f} -> J {r['J']} M {r['M']}  theta {r['theta_r']:.4f} {r['theta_rho']:.4f}")
    if "out" in KW: write(KW["out"], rows)
    return rows


# ---- the test on a truncated system ----------------------------------------------------------------------------------------------------

def unit(F, j, m):
    e = np.zeros((F.JF + 1, 2 * F.MF + 1), complex); e[j, m + F.MF] = 1; return e


def cmd_test(path, name):
    base = table(Fields(path, 130, 215), name); Jx = max(b["J"] for b in base); Mx = max(b["M"] for b in base)
    if MUT == "smallJ": Jx //= 4
    F = Fields(path, Jx + 100, Mx + 60); say(f"{name}: window j <= {F.JF}, |mu| <= {F.MF}; head J {[b['J'] for b in base]}, M {[b['M'] for b in base]}")
    rows = []; ws = F.jj, F.mu
    # the exact modes: lam = 1, h = G (shift of t); lam = 0, h = d_theta Y (shift of theta)
    for lam, h, what in ((1, F.G, "lam=1 h=G"), (0, 1j * F.mu * F.om * F.Y, "lam=0 h=Y_theta")):
        N, K = F.bracket(h, lam); res = F.norm(K - h, F.rho) / F.norm(h, F.rho); check(f"exact mode {what}: |K h - h|/|h| at rho", res < 1e-9, f"{res:.2e}")
        rows.append(dict(solution=name, what="residual " + what, r_over_rho=1.0, value=res, bound=1e-9))
    h = F.G; lam = 1
    for b in base:
        r, J, M = b["r"], b["J"] // (4 if MUT == "smallJ" else 1), b["M"]; t = r / F.rho; Cr, Cp = b["C_r"], b["C_rho"]
        Cm = max(constants(F, r)[1], constants(F, F.rho)[1]); a = 1 / min(2 * J + 3 + SIGMA, M * F.om); head = (ws[0] <= J) & (abs(ws[1]) <= M)
        # columns of the bracket and of the tail-to-tail part
        cols = [(0, 1), (0, 5), (3, 1), (20, 1), (20, 31), (60, 1), (0, 0), (0, 2), (5, 0), (J + 1, 1), (J + 1, -M), (J + 1, M), (J + 10, 3), (J + 30, 1), (J, M + 2), (5, M + 2), (J // 2, M + 20), (0, M + 40)]
        worstN = worstK = 0.0
        for (j, m) in cols:
            if j > F.JF - 60 or abs(m) > F.MF - 40: continue
            e = unit(F, j, m); N, K = F.bracket(e, lam); en = F.norm(e, r); lo = max(j - 1, 0); N[:lo] = 0; K[:lo] = 0; nN = F.norm(N, r) / en; worstN = max(worstN, nN)
            if not head[j, m + F.MF]: nK = F.norm(np.where(head, 0, K), r) / en; worstK = max(worstK, nK)
        Cb = constants(F, r)[1]; check(f"r/rho {t}: bracket columns <= C(r) = {Cb:.1f}", worstN <= Cb, f"largest {worstN:.2f}")
        check(f"r/rho {t}: tail columns <= C(r) a = {Cm * a:.4f} < 1", worstK <= Cm * a and Cm * a < 1, f"largest {worstK:.4f}")
        th = Cm * a; floor = 5e-12 * F.norm(h, F.rho)
        for tag, (jh, mh) in (("designed head", (J, M)), ("small head J 12, M 13", (12, 13))):
            hd = (ws[0] <= jh) & (abs(ws[1]) <= mh); hh = np.where(hd, h, 0); ht = np.where(hd, 0, h); T = np.zeros_like(h); err = []
            for n in range(1, 160):
                T = np.where(hd, 0, F.bracket(hh + T, lam)[1]); d = T - ht; err.append((F.norm(d, r), F.norm(d, F.rho)))
                if max(err[-1]) < floor or max(err[-1]) > 1e3 * max(F.norm(ht, r), F.norm(ht, F.rho)) + 1: break
            e0, e0p = F.norm(ht, r), F.norm(ht, F.rho); rate = (err[-1][0] / err[1][0]) ** (1 / max(len(err) - 2, 1)) if len(err) > 2 and err[1][0] > 0 else 0.0
            say(f"      {tag}: tail of the mode {e0:.2e} (A(r)), {e0p:.2e} (A(rho)); {len(err)} steps; error {err[-1][0]:.2e} in A(r), {err[-1][1]:.2e} in A(rho); mean rate in A(r) {rate:.3f}")
            if jh == J: check(f"r/rho {t}: {tag}: error <= (C a)^n |tail| + noise in A(r) and A(rho), and it reaches the mode", all(er <= th ** (k + 1) * e0 + floor and ep <= (Cp * a) ** (k + 1) * e0p + floor for k, (er, ep) in enumerate(err)) and max(err[-1]) <= floor)
            else: check(f"r/rho {t}: {tag}: the iteration reaches the mode in A(r) and in A(rho)", max(err[-1]) <= floor, "(not a test of the bound: C a is above 1 for this head)")
            rows.append(dict(solution=name, what=f"iteration {tag}: steps, final error in A(r)", r_over_rho=t, value=err[-1][0], bound=len(err)))
        rows.append(dict(solution=name, what=f"tail columns largest, bound {Cm * a:.4f}", r_over_rho=t, value=worstK, bound=Cm * a))
        rows.append(dict(solution=name, what=f"bracket columns largest, bound {Cb:.2f}", r_over_rho=t, value=worstN, bound=Cb))
    if "out" in KW: write(KW["out"], rows)


# ---- one harmonic of the free equation --------------------------------------------------------------------------------------------------

def cmd_free():
    import mpmath as mp
    mp.mp.dps = 60; om = mp.mpf("3.8221359049580500853896953748372"); worst = 0
    for lam, mu in ((1, 1), (mp.mpf("-0.1"), 3), (0.5, -5), (3, 0)):
        a = lam + 1j * mu * om; x1, x2 = (1 + a) / 2, 1 + a / 2; h = [mp.mpf(1)]
        for j in range(602): h.append(h[j] * (2 * j + 1 + a) * (2 * j + 2 + a) / (2 * (j + 1)))     # K = A B on one harmonic
        closed = lambda j: 2 ** j * mp.rf(x1, j) * mp.rf(x2, j) / mp.factorial(j)
        asy = lambda j: 2 ** j * mp.gamma(j) * mp.mpf(j) ** (a + (mp.mpf(1) / 2 if MUT != "exponent" else -mp.mpf(1) / 2)) / (mp.gamma(x1) * mp.gamma(x2))
        d = abs(h[600] / closed(600) - 1); r1 = abs(h[100] / asy(100) - 1); r2 = abs(h[600] / asy(600) - 1); g = abs(h[601] / h[600]) / (2 * 600)
        say(f"  lam {float(lam):g} mu {mu}: recursion/closed form - 1 = {float(d):.1e}; closed/asymptotic - 1 at j = 100, 600: {float(r1):.3f}, {float(r2):.3f}; |h_(j+1)/h_j|/(2j) at 600: {float(g):.4f}")
        worst = max(worst, float(d)); check(f"free equation lam {float(lam):g} mu {mu}: growth 2^j (j-1)! j^(1/2 + lam), asymptote within 1/j", d < 1e-40 and r2 < r1 and r2 < 2 * (1 + abs(complex(a)) ** 2) / 600 and abs(g - 1) < 3 * (2 + abs(complex(a))) ** 2 / 600)
    F = Fields(KW["center"], 40, 20) if "center" in KW else None
    if F is not None:
        F.Y[:] = 0; F.c[:] = 0; F.c[0, F.MF] = 1; F.W[:] = 0; F.G[:] = 0; lam = 1; h = np.zeros_like(F.Y); mu = 1; a = lam + 1j * mu * F.om; h[0, F.MF + mu] = 1
        for j in range(F.JF): h[j + 1, F.MF + mu] = h[j, F.MF + mu] * (2 * j + 1 + a) * (2 * j + 2 + a) / (2 * (j + 1)) * F.rho      # scaled by rho^j
        N, K = F.bracket(h, lam); check("free operator (Y = 0, c = 1) reproduces the recursion", np.max(np.abs((K - h)[:F.JF])) < 1e-9 * np.max(np.abs(h[:F.JF])))


# ---- e > 0 ------------------------------------------------------------------------------------------------------------------------

def ffields(state):
    """E, c, Z of a conv.py state and W, G, Y1 = (1 + e1 u E) Y, Z1 = e u (1 + e1 u E) Z, R1 = e1 u (P - 2E), scaled by the state's rho^j"""
    sys.argv = ["mode_disc_check.py"]; sys.path.insert(0, HERE)
    import conv
    import mode_pilot as mp
    q, x = conv.load(state); Dc, w = q.unpack(x); e = q.e; e1 = e / (1 - e); rho = q.rho; L = q.L
    Y = np.zeros((q.J + 2, 2 * 4 * L + 1), complex); Y[:q.J + 1, 4 * L - q.L:4 * L + q.L + 1] = Dc[:q.J + 1, :-1]
    E, c, Z, _ = mp.fields(Y, w, e, rho); n = len(c); Y = Y[:n]
    Lw = Y.shape[1] // 2; mulf = lambda a, b: fftconvolve(a, b)[:n, Lw:3 * Lw + 1]
    up = lambda f: rho * np.vstack([np.zeros((1, f.shape[1])), f[:-1]]); W = mulf(c, Y); G = mulf(c, Z)
    uE = up(E); Y1 = Y + e1 * mulf(uE, Y); Z1 = e * up(Z + e1 * mulf(uE, Z)); P = (mulf(Y, Y) + e * up(mulf(Z, Z))) / 2; R1 = e1 * up(P - 2 * E)
    return dict(q=q, e=e, rho=rho, w=w, n=n, Lw=Lw, mulf=mulf, f=dict(Y=Y, c=c, W=W, G=G, Y1=Y1, Z1=Z1, R1=R1))


def column_bound(N, e, r, J, noe=False):
    """what a column (j, mu), j > J, of K(lam) has in A(r), Re lam >= sigma: (e + (1 - e sigma)/(2J + 1 + sigma)) (beta_J |c|^2/r + d0 beta_g/(J + 2)); N the norms at r"""
    qq = 0.5 * BETA * N["Z1"] * N["W"] + N["R1"]
    if qq >= 1: return np.inf
    d0 = (N["Y1"] + BETA * N["Z1"] * N["c"] / r) / (1 - qq); bg = 0.5 * (N["c"] * N["W"] * BETA + r * N["G"]); ee = 0.0 if noe else e
    if J is None: return ee * N["c"] ** 2 / r
    bJ = max(1.0, 2 * (J + 1) / (2 * J + 2 + SIGMA)); return (ee + (1 - ee * SIGMA) / (2 * J + 1 + SIGMA)) * (bJ * N["c"] ** 2 / r + d0 * bg / (J + 2))


def cmd_columns(state):
    """the columns of K(1) of mode_pilot.Modes (block j <= 44, |mu| <= 9) with j > J0, in A(r), against column_bound"""
    import mode_pilot as mp
    d = ffields(state); e, rho = d["e"], d["rho"]; Jb, Mb, J0 = 44, 9, 20; m = mp.Modes(state, Jb, Mb, rho); K = m.K(1.0); jo, mo = m.jo[m.inn], m.mo[m.inn]
    nrm = lambda f, r: float(np.sum(np.abs(f) * ((r / rho) ** np.arange(d["n"]))[:, None])); worst = 0.0
    for f in (1.0, 2.0, 4.0):
        r = f * 1.045 * e * 1.0; N = {k: nrm(v, r) for k, v in d["f"].items()}; w = (r / rho) ** jo; cols = np.nonzero(jo > J0)[0]
        meas = (np.abs(K[:, cols]) * w[:, None]).sum(0) / w[cols]; bound = column_bound(N, e, r, J0, MUT == "noe")
        check(f"D {2 + 1 / e:.6g}, r = {f:g} x 1.045 e: columns j > {J0} of K(1) <= {bound:.3f}", meas.max() <= bound, f"largest {meas.max():.4f} (rows cut at j <= {Jb})")
        worst = max(worst, meas.max() / bound)
    return worst


def cmd_finite(state):
    d = ffields(state); e, rho, w, n, Lw, mulf = d["e"], d["rho"], d["w"], d["n"], d["Lw"], d["mulf"]; c = d["f"]["c"]; q = d["q"]
    nrm = lambda f, r: float(np.sum(np.abs(f) * ((r / rho) ** np.arange(n))[:, None])); Y1, Z1, R1, W, G = (d["f"][k] for k in ("Y1", "Z1", "R1", "W", "G"))
    D = 2 + 1 / e; rows = []; say(f"D = {D:.6g}  e = {e:.6g}  (state: M {q.M}, J {q.J}, rho {rho})")

    def kappa(r, J):
        N = {k: nrm(v, r) for k, v in dict(c=c, W=W, G=G, Y1=Y1, Z1=Z1, R1=R1).items()}; qq = 0.5 * BETA * N["Z1"] * N["W"] + N["R1"]
        d0 = (N["Y1"] + BETA * N["Z1"] * N["c"] / r) / (1 - qq) if qq < 1 else np.inf; return column_bound(N, e, r, J), qq, d0

    def needed(kap, r):
        if kap(r, None)[0] >= 1: return np.nan
        hi = 1
        while kap(r, hi)[0] >= 1: hi *= 2
        lo = hi // 2
        while hi - lo > 1:
            mid = (lo + hi) // 2; lo, hi = (lo, mid) if kap(r, mid)[0] < 1 else (mid, hi)
        return hi

    def least(J):
        rs = np.geomspace(0.5 * e, 0.04, 30000); ks = np.array([kappa(r, J)[0] for r in rs]); ok = np.nonzero(ks < 1)[0]; return rs[ok[0]] if len(ok) else np.nan

    # the sharper limit, e |c^2|_r / r
    c2 = mulf(c, c); rs = np.geomspace(0.5 * e, 0.04, 30000); k2 = np.array([e * nrm(c2, r) / r for r in rs]); r_c2 = rs[np.nonzero(k2 < 1)[0][0]]
    # the cone: the periodic solution of omega x' = x - c(e x^2, theta), found backward in theta
    cj = lambda th: (c * np.exp(1j * np.arange(-Lw, Lw + 1) * th)[None, :]).sum(1).real
    cf = lambda u, th: np.polyval(cj(th)[::-1], u / rho)
    sol = solve_ivp(lambda th, y: [(y[0] - cf(e * y[0] ** 2, th)) / w], [0, -12 * 2 * np.pi], [1.5], rtol=1e-11, atol=1e-13, dense_output=True)
    th = np.linspace(-12 * 2 * np.pi, -11 * 2 * np.pi, 400); xh = sol.sol(th)[0]; uh = e * xh ** 2
    mc = max(max(cf(u, t) for t in np.linspace(0, 2 * np.pi, 60)) for u in np.linspace(0, uh.max(), 20))
    out = dict(D=D, e=e, rho_state=rho, norm_c_at_r=np.nan, u_cone_min=uh.min(), u_cone_max=uh.max(), u_cone_mean=uh.mean(), e_sup_c2_to_cone=e * mc ** 2,
               r_min_J_inf=least(None), r_min_c2_J_inf=r_c2, r_min_J30=least(30), r_min_J60=least(60), r_min_J120=least(120))
    for f in (1.5, 2.0, 4.0):
        r = f * uh.max(); out[f"J_needed_at_{f:g}x_cone"] = needed(kappa, r)
    r0 = out["r_min_J_inf"]; out["norm_c_at_r"] = nrm(c, r0); kk = kappa(r0 * 1.0001, None); out["q_at_r"] = kk[1]; out["d0_at_r"] = kk[2]
    out["ratio_r_over_cone_max"] = r0 / uh.max(); out["e_m2_certified"] = CERT_EM2.get(round(D), np.nan); out["rho_over_e_m2_certified"] = 0.0400390625 / out["e_m2_certified"]
    for k, v in out.items(): say(f"  {k:24s} {v:.6g}")
    return out


def cmd_symbol():
    """principal symbol of the (Y, Z) block of A_all.md 1 at e > 0 (E and c enter below the highest order): its null directions are the rays omega x' = x -+ c, u = e x^2, and u = const is null where u = e c^2"""
    import sympy as sp
    u, e, c, om, x = sp.symbols("u e c omega x", positive=True); tau, k = sp.symbols("tau k", real=True); sg = -1 if MUT == "sign" else 1
    S = sp.Matrix([[2 * tau + om * k, -2 * e * tau * c], [-2 * tau * c, u * (2 * tau + om * k)]]); det = sp.expand(S.det())
    check("det = u (2 tau + omega k)^2 - 4 e c^2 tau^2", sp.simplify(det - (u * (2 * tau + om * k) ** 2 - sg * 4 * e * c ** 2 * tau ** 2)) == 0)
    check("coefficient of tau^2 at k = 0 vanishes at u = e c^2", sp.simplify(det.subs(k, 0).subs(u, e * c ** 2) / tau ** 2) == 0)
    for sgn in (1, -1):
        kk = sp.solve(sp.Eq(det.subs(u, e * x ** 2), 0), k); dl = [sp.simplify(-ki / tau) for ki in kk]       # d ln u / d theta along a null curve
        want = 2 * (x - sgn * c) / (om * x); check(f"null curve: omega x' = x {'-' if sgn == 1 else '+'} c", any(sp.simplify(d - want) == 0 for d in dl))


def cmd_all(c1, c2, states, outdir):
    import subprocess
    py = sys.executable; me = os.path.abspath(__file__); codes = {}
    run = lambda *a, mut="": subprocess.run([py, me, *a] + ([f"--mutate={mut}"] if mut else []), capture_output=True, text=True)
    cons, tst, fin = (os.path.join(outdir, f"mode_disc_{k}.csv") for k in ("constants", "test", "finite"))
    for p in (cons, tst, fin):
        if os.path.exists(p): os.remove(p)
    st = lambda D: os.path.join(states, f"st_17_46_{D}.npz")
    for nm, c in (("solution 1", c1), ("solution 2", c2)):
        for cmd, o in (("constants", cons), ("test", tst)):
            res = run(cmd, c, nm, f"--out={o}"); say(res.stdout.strip()); codes[f"{cmd} {nm}"] = res.returncode
    res = run("free", f"--center={c1}"); say(res.stdout.strip()); codes["free"] = res.returncode
    res = run("finite", *[st(D) for D in (200, 1000, 100000)], f"--out={fin}"); say(res.stdout.strip()); codes["finite"] = res.returncode
    for D in (200, 1000): res = run("columns", st(D)); say(res.stdout.strip()); codes[f"columns D {D}"] = res.returncode
    for m in ("bpower", "halfi", "noW", "smallJ"): res = run("test", c1, "solution 1", mut=m); codes[f"test solution 1 --mutate={m} (must be 1)"] = res.returncode; say("\n".join(l for l in res.stdout.splitlines() if "FAIL" in l)[:600])
    res = run("columns", st(200), mut="noe"); codes["columns D 200 --mutate=noe (must be 1)"] = res.returncode
    res = run("free", mut="exponent"); codes["free --mutate=exponent (must be 1)"] = res.returncode
    res = run("symbol"); say(res.stdout.strip()); codes["symbol"] = res.returncode
    res = run("symbol", mut="sign"); codes["symbol --mutate=sign (must be 1)"] = res.returncode
    for k, v in codes.items(): say(f"exit {v}  {k}")
    return 0 if all((v == 1) == ("must be 1" in k) for k, v in codes.items()) else 1


def main():
    cmd = ARGS[0]
    if cmd == "constants": cmd_constants(ARGS[1], ARGS[2])
    elif cmd == "test": cmd_test(ARGS[1], ARGS[2])
    elif cmd == "free": cmd_free()
    elif cmd == "finite":
        rows = [cmd_finite(s) for s in ARGS[1:]]
        if "out" in KW: write(KW["out"], rows)
    elif cmd == "symbol": cmd_symbol()
    elif cmd == "columns": cmd_columns(ARGS[1])
    elif cmd == "all": return cmd_all(*ARGS[1:4], KW["out"])
    return 1 if BAD else 0


if __name__ == "__main__": sys.exit(main())
