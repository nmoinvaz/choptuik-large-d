#!/usr/bin/env python3
"""review_log_colloc.py: an independent residual of the states of log_colloc.py (#1326 review).

Shares nothing with log_colloc.py except the layout of its npz (a state: h + l is the double-double vector y, z, ln h harmonics, w).  Needs an 80-bit
np.longdouble (x86-64 Linux or Windows; an ARM Mac has 64 bits and the script stops there).  The state is evaluated on its own Chebyshev series in the radius and its
harmonics in the angle, on a grid of Gauss-Legendre points in x = ln(1 + U/u0)/S (at least 1.7 times the points) and at angles off the program's
lattice (at least 2 times its number); E and c are solved on that grid by a different method; and the residual of the equations of the docstring of
log_colloc.py in (u, theta) is formed, with u = U H(U, theta) derived here (sympy check: `eqs`).

    review_log_colloc.py eqs                       sympy: docstring against proof/A_all.md section 1, the change of variables
    review_log_colloc.py resid STATE.npz... --out=CSV [--mutate=NAME] [--tol=X]     residuals; exit 1 above --tol (default 3e-8)
    review_log_colloc.py ends STATE.npz...         characteristic speeds at the outer end and the cone
    review_log_colloc.py tails STATE.npz...        Chebyshev tails and harmonic tails, and a fit of an algebraic part at the cone
    review_log_colloc.py faults STATE.npz          the planted faults: every one must raise the residual above --tol (exit 1 if one is missed)
mutations: tau (no d_theta ln H term), hprime (h' = 0), rho (rho = 1), dim (D + 1e-6), harm (one harmonic of Y + 1e-6), period (Delta + 1e-7), e1, y2u (Y_u without 2)"""
import os
import sys
import time

import numpy as np

LD = np.longdouble
PI = np.arccos(LD(-1))
if np.finfo(LD).nmant < 63:
    sys.exit("review_log_colloc.py needs an 80-bit np.longdouble (x86-64); this platform has 64 bits")


def load(path):
    q = np.load(path)
    x = np.asarray(q["h"], LD) + np.asarray(q["l"], LD)
    D, M, N = str(q["D"]), int(q["M"]), int(q["N"]); K = (M + 1) // 2; L = 2 * K + 1
    assert "degrees" not in q.files or str(q["degrees"]) == str(N), "pieces are not handled"
    nf = 2 * K * (N + 1)
    st = dict(D=D, M=M, N=N, K=K, L=L, uend=str(q["uend"]), u0=str(q["u0"]), bend=str(q["bend"]), y=x[:nf].reshape(2 * K, N + 1), z=x[nf:2 * nf].reshape(2 * K, N + 1),
              lc=x[2 * nf:2 * nf + L], w=x[-1], gam=np.asarray(q["gam"], LD) if "gam" in q.files else np.zeros(L, LD))
    assert len(x) == 2 * nf + L + 1
    st["gam"] = np.concatenate([st["gam"], np.zeros(L - len(st["gam"]), LD)])
    return st


def sh(bend, U):
    """beta, U beta', beta2, U beta2' (sympy-checked in `eqs`)"""
    if bend[0] == "n":
        b = LD(bend[1:]); d = 1 + U / b; t = (1 - U) / d
        beta = 1 - t * t; db = 2 * U * t * (1 + 1 / b) / (d * d)
        k = (1 + U); b2 = 8 * U ** 2 * (U - 1) / k ** 3; db2 = 8 * U ** 2 * ((3 * U - 2) * k - 3 * U * (U - 1)) / k ** 4
    else:
        b = LD(bend); beta = (1 + b) * U / (U + b); db = beta * b / (U + b); b2 = 0 * U; db2 = 0 * U
    return beta, db, b2, db2


def leg(n):
    """Gauss-Legendre nodes and weights on (-1, 1), longdouble"""
    t, _ = np.polynomial.legendre.leggauss(n); t = t.astype(LD)
    for _ in range(6):
        p0, p1 = np.ones_like(t), t.copy()
        for k in range(1, n): p0, p1 = p1, ((2 * k + 1) * t * p1 - k * p0) / (k + 1)
        dp = n * (t * p1 - p0) / (t * t - 1); t = t - p1 / dp
    p0, p1 = np.ones_like(t), t.copy()
    for k in range(1, n): p0, p1 = p1, ((2 * k + 1) * t * p1 - k * p0) / (k + 1)
    dp = n * (t * p1 - p0) / (t * t - 1)
    return t, 2 / ((1 - t * t) * dp * dp)


def legmat(t, n):
    """P_k(t) and P_k'(t) for k < n"""
    P = np.empty((len(t), n), LD); dP = np.zeros((len(t), n), LD); P[:, 0] = 1
    if n > 1: P[:, 1] = t; dP[:, 1] = 1
    for k in range(1, n - 1):
        P[:, k + 1] = ((2 * k + 1) * t * P[:, k] - k * P[:, k - 1]) / (k + 1); dP[:, k + 1] = (2 * k + 1) * P[:, k] + dP[:, k - 1]
    return P, dP


def chebmat(t, n):
    """T_m(t) and T_m'(t) for m <= n"""
    T = np.empty((len(t), n + 1), LD); dT = np.zeros((len(t), n + 1), LD); T[:, 0] = 1; T[:, 1] = t; dT[:, 1] = 1
    for m in range(1, n): T[:, m + 1] = 2 * t * T[:, m] - T[:, m - 1]; dT[:, m + 1] = 2 * T[:, m] + 2 * t * dT[:, m] - dT[:, m - 1]
    return T, dT


def cheb_coef(vals):
    """coefficients of the series through values at the points cos(pi (N - j)/N), rows are functions"""
    N = vals.shape[1] - 1; j = np.arange(N + 1); t = np.cos(PI * (N - j) / LD(N)); T, _ = chebmat(t, N)
    wgt = np.ones(N + 1, LD); wgt[0] = wgt[N] = 0.5; a = (2 / LD(N)) * (vals * wgt) @ T; a[:, 0] *= 0.5; a[:, N] *= 0.5
    return a


def basis(mu, th, odd=True):
    """columns cos(m th), -sin(m th) for each m; and the derivatives"""
    mm = np.repeat(np.array(mu, LD), 2); cols = np.arange(len(mm)) % 2; a = mm[None, :] * th[:, None]
    f = np.where(cols == 0, np.cos(a), -np.sin(a)); d = np.where(cols == 0, -mm * np.sin(a), -mm * np.cos(a)); return f, d


class Grid:
    def __init__(s, st, rN=1.8, rG=2.2, mutate=None, lattice=False):
        s.st = st; M, N, K, L = st["M"], st["N"], st["K"], st["L"]; s.mut = mutate or ""; D = LD(st["D"]) + (LD("1e-6") if s.mut == "dim" else 0); n = D - 2; s.e = 1 / n; s.e1 = 1 / (n - 1); s.n = n
        if s.mut == "e1": s.e1 = 1 / n
        s.u0 = LD(st["u0"]); s.S = np.log1p(LD(st["uend"]) / s.u0); s.w = st["w"] if s.mut != "period" else 2 * PI / (2 * PI / st["w"] + LD("1e-7"))
        s.G = 2 * M; s.Gp = s.G if lattice else int(np.ceil(rG * s.G)) | 1; s.Np = int(np.ceil(rN * N)) + 3
        y = st["y"].copy()
        if s.mut == "harm": y[10] += LD("1e-6")
        s.ay, s.az = cheb_coef(y), cheb_coef(st["z"])
        s.th = (np.arange(s.Gp, dtype=LD) + (0 if lattice else LD("0.5"))) * PI / s.Gp                      # off the program's lattice, which is j pi/G
        s.x, s.om = leg(s.Np); s.x = (s.x + 1) / 2; s.om = s.om / 2
        s.xc = np.log1p(1 / s.u0) / s.S; s.xe = LD(1)
        g = np.random.default_rng(1); extra = np.sort(np.concatenate([g.uniform(0, 1, 40), 1 - 10 ** g.uniform(-4, -1, 20), s.xc + 10 ** g.uniform(-4, -1, 10) * (1 - s.xc)])).astype(LD)
        s.xx = np.concatenate([s.x, [s.xc, s.xe], extra])
        if lattice: s.xx = np.concatenate([s.x, [s.xc, s.xe], (1 - np.cos(PI * np.arange(N + 1, dtype=LD) / N)) / 2])

    def fields(s, xs):
        """everything on the lines of theta (rows) at the points xs (columns): value and derivative of Y, Z in x and theta, the radial map"""
        st = s.st; N, K = st["N"], st["K"]; Tm, dTm = chebmat(2 * xs - 1, N); r = {}
        Bf, Bd = basis([2 * k + 1 for k in range(K)], s.th)
        for nm, a in (("Y", s.ay), ("Z", s.az)):
            v, dv = a @ Tm.T, 2 * (a @ dTm.T); r[nm] = Bf @ v; r[nm + "x"] = Bf @ dv; r[nm + "t"] = Bd @ v
        Cf, Cd = basis(list(range(0, 2 * K + 1, 2)), s.th); idx = np.r_[0, 2:2 * K + 2]; Cf, Cd = Cf[:, idx], Cd[:, idx]
        lam = Cf @ st["lc"]; l1t = Cd @ st["lc"]; ga = Cf @ st["gam"]; gt = Cd @ st["gam"]
        if s.mut == "hprime": l1t = 0 * l1t; gt = 0 * gt
        h = np.exp(lam)[:, None]; h0 = np.exp(st["lc"][0]); l1t = l1t[:, None]; ga = ga[:, None]; gt = gt[:, None]
        U = (s.u0 * np.expm1(s.S * xs))[None, :]; dUdx = s.S * (U + s.u0)
        beta, db, b2, db2 = sh(st["bend"], U)
        H = h0 + beta * (h - h0) + b2 * ga * h; UHU = db * (h - h0) + db2 * ga * h; Ht = h * ((beta + b2 * ga) * l1t + b2 * gt)
        D0 = H + (UHU if s.mut != "rho" else 0)
        r.update(U=U + 0 * h, H=H, D0=D0, Ht=Ht, l1t=l1t, h=h, dUdx=dUdx + 0 * h, u=U * H, xs=xs)
        return r

    def line(s, r):
        """E and c on every line, from Y, Z at the Gauss points: E = F/(1 - e1 u F) with (2 e1 delta + 1 + 2 e1 + e1 u Q/2) F = Q/2 solved by collocation at
        the Gauss points (float64 LU, refined in longdouble); c = exp(g), g = 1/2 int E du by Legendre series.  Returns F, F_x, E, E_x, c, c_x at all points"""
        Np, e, e1 = s.Np, s.e, s.e1; sl = slice(0, Np); u = r["u"][:, sl]; Q = r["Y"][:, sl] ** 2 + e * u * r["Z"][:, sl] ** 2
        m = u / (r["dUdx"][:, sl] * r["D0"][:, sl]); a = 1 + 2 * e1 + e1 * u * Q / 2; Dm = s.dmat(); F = np.empty((s.Gp, Np), LD)
        for j in range(s.Gp):
            A = 2 * e1 * m[j][:, None] * Dm + np.diag(a[j]); rhs = Q[j] / 2; lu = _lu(A.astype(float)); x = _solve(lu, rhs.astype(float)).astype(LD)
            for _ in range(5): x = x + _solve(lu, (rhs - A @ x).astype(float)).astype(LD)
            F[j] = x
        tt = 2 * s.x - 1; tp = 2 * r["xs"] - 1; Pn, _ = legmat(tt, Np); Pe, dPe = legmat(tp, Np + 1)
        coefm = ((2 * np.arange(Np) + 1) / LD(2))[:, None] * (Pn * (2 * s.om)[:, None]).T                    # Legendre coefficients from values at the nodes
        cF = F @ coefm.T; Fv = cF @ Pe[:, :Np].T; Fx = 2 * (cF @ dPe[:, :Np].T); ue = r["u"]; ux = r["D0"] * r["dUdx"]
        d = 1 - e1 * ue * Fv; E = Fv / d; Ex = (Fx + e1 * ux * Fv * Fv) / (d * d)
        I = np.empty((len(tp), Np), LD); I[:, 0] = tp + 1; I[:, 1:] = (Pe[:, 2:Np + 1] - Pe[:, :Np - 1]) / (2 * np.arange(1, Np) + 1)
        cg = (0.5 * E[:, :Np] * ux[:, :Np]) @ coefm.T; g = 0.5 * (cg @ I.T); gx = cg @ Pe[:, :Np].T
        return dict(F=Fv, Fx=Fx, E=E, Ex=Ex, g=g, gx=gx, c=np.exp(g), Q=Q)

    def dmat(s):
        x = s.x; lam = (-1.0) ** np.arange(s.Np) * np.sqrt((x * (1 - x)) * s.om)
        d = x[:, None] - x[None, :]; np.fill_diagonal(d, 1); Dm = (lam[None, :] / lam[:, None]) / d; np.fill_diagonal(Dm, 0); np.fill_diagonal(Dm, -Dm.sum(1)); return Dm

    def residual(s):
        """r1..r5 at all points of the lines (r5 at the cone only), and the fields"""
        r = s.fields(s.xx); q = s.line(r); e, e1, w = s.e, s.e1, s.w; u, D0, dUdx, H, U = r["u"], r["D0"], r["dUdx"], r["H"], r["U"]
        iD = 1 / D0; ux = D0 * dUdx; tau = r["Ht"] / H; c, E, Ex = q["c"], q["E"], q["Ex"]; m = u / ux
        out = {}
        d = {}
        for nm in "YZ":
            fx, ft = r[nm + "x"], r[nm + "t"]; fU = fx / dUdx; d[nm + "d"] = u * fU * iD                                  # delta f
            d[nm + "u"] = fU * iD                                                                                           # f_u
            d[nm + "T"] = ft - (0 if s.mut == "tau" else U * r["Ht"] * iD * fU)                                          # d_theta f at fixed u
        Y, Z = r["Y"], r["Z"]; yu = d["Yu"] * (1 if s.mut != "y2u" else 0.5)
        out["r1"] = Y + 2 * d["Yd"] + w * d["YT"] - c * (Z + e * ((Z + 2 * d["Zd"]) + u * E * Z))
        out["r2"] = 2 * Z + 2 * d["Zd"] + w * d["ZT"] - c * (2 * yu + E * Y)
        Qe = Y * Y + e * u * Z * Z; dE = m * Ex
        out["r3"] = E + 2 * e1 * (E + dE) - Qe / 2 - e1 * u * E * (Qe / 2 - E)
        out["r4"] = 2 * q["gx"] / ux * c - c * E
        ic = len(s.x); l1t = r["l1t"][:, 0]; xh = np.sqrt(s.n * r["h"][:, 0]); c1 = q["c"][:, ic]
        out["r5"] = c1 / xh - 1 + w * l1t / 2
        s.r, s.q = r, q; return out


def _lu(A):
    import scipy.linalg as sl; return sl.lu_factor(A)


def _solve(lu, b):
    import scipy.linalg as sl; return sl.lu_solve(lu, b)


def split_harmonics(v, th, M):
    """a residual odd in the angle on a half period: the amplitudes of its odd harmonics (float64), [harmonic, point]"""
    Gp = len(th); mm = np.arange(1, Gp - 1, 2); t = th.astype(float); B = np.empty((Gp, 2 * len(mm))); B[:, 0::2] = np.cos(np.outer(t, mm)); B[:, 1::2] = -np.sin(np.outer(t, mm))
    C = np.linalg.lstsq(B, v.astype(float), rcond=None)[0]; return mm, np.hypot(C[0::2], C[1::2])


def stats(res, g, name, csv):
    """rows of the table for one state: the largest and rms residual of each equation, by part; returns the largest in-band (harmonics <= M) one"""
    r = g.r; U1 = r["U"][0].astype(float); M = g.st["M"]; worst = 0.0; bands = {"all": np.ones_like(U1, bool), "U<0.3": U1 < 0.3, "0.3<U<0.9": (U1 >= 0.3) & (U1 < 0.9), "0.9<U<1.1": (U1 >= 0.9) & (U1 < 1.1), "1.1<U": U1 >= 1.1}
    for k in ("r1", "r2", "r3", "r4", "r5"):
        v = np.abs(res[k]).astype(float)
        if k == "r5":
            csv.append([name, k, "cone total", float(v.max()), float(np.sqrt((v ** 2).mean())), float(g.th[v.argmax()])])
            t = g.th.astype(float); mm = np.arange(2, g.Gp, 2); B = np.empty((g.Gp, 2 * len(mm) + 1)); B[:, 0] = 1; B[:, 1::2] = np.cos(np.outer(t, mm)); B[:, 2::2] = -np.sin(np.outer(t, mm))
            C = np.linalg.lstsq(B, v.astype(float), rcond=None)[0]; amp = np.r_[abs(C[0]), np.hypot(C[1::2], C[2::2])]; hm = np.r_[0, mm]
            for nm, sel in (("cone harmonics<=M+1", hm <= M + 1), ("cone harmonics>M+1", hm > M + 1)): csv.append([name, k, nm, float(amp[sel].max()), float(np.sqrt((amp[sel] ** 2).sum())), 0.0])
            worst = max(worst, float(amp[hm <= M + 1].max())); continue
        parts = {b: v[:, msk] for b, msk in bands.items()}
        if k in ("r1", "r2"):
            mm, amp = split_harmonics(res[k], g.th, M)
            for nm, sel in (("harmonics<=M", mm <= M), ("harmonics>M", mm > M)):
                a = amp[sel]; i = np.unravel_index(a.argmax(), a.shape); csv.append([name, k, nm, float(a.max()), float(np.sqrt((a ** 2).sum(0).mean())), float(U1[i[1]])])
                if nm == "harmonics<=M":
                    worst = max(worst, float(a.max()))
                    for b, msk in bands.items():
                        if b != "all": csv.append([name, k, "harmonics<=M " + b, float(a[:, msk].max()), float(np.sqrt((a[:, msk] ** 2).sum(0).mean())), float(U1[msk][a[:, msk].max(0).argmax()])])
        for b, vb in parts.items(): i = np.unravel_index(vb.argmax(), vb.shape); csv.append([name, k, "total " + b, float(vb.max()), float(np.sqrt((vb ** 2).mean())), float(U1[bands[b]][i[1]])])
        if k in ("r3", "r4"): worst = max(worst, float(v.max()))
    return worst


def run(paths, kw):
    out = kw.get("out"); tol = float(kw.get("tol", 3e-8)); csv = []; bad = 0
    for p in paths:
        st = load(p); t0 = time.time(); g = Grid(st, mutate=kw.get("mutate")); res = g.residual(); name = os.path.basename(p)[:-4]
        w = stats(res, g, name, csv); ok = w <= tol; bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: Np {g.Np} Gp {g.Gp}  largest in-band residual {w:.2e}  (total r1 {np.abs(res['r1']).max():.1e} r2 {np.abs(res['r2']).max():.1e} r3 {np.abs(res['r3']).max():.1e} r4 {np.abs(res['r4']).max():.1e} r5 {np.abs(res['r5']).max():.1e})  {time.time() - t0:.0f} s", flush=True)
    if out:
        with open(out, "w") as f:
            f.write("state,equation,band,max,rms,at\n")
            for r in csv: f.write(",".join(r[:3] + [f"{v:.4e}" for v in r[3:]]) + "\n")
    return 1 if bad else 0


if __name__ == "__main__":
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[2:] if v.startswith("--")); a = [v for v in sys.argv[2:] if not v.startswith("--")]
    if sys.argv[1] == "resid": sys.exit(run(a, kw))
