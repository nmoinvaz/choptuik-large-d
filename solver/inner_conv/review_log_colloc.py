#!/usr/bin/env python3
"""review_log_colloc.py: an independent residual of the states of log_colloc.py (#1326 review).

Shares nothing with log_colloc.py except the layout of its npz (a state: h + l is the double-double vector y, z, ln h harmonics, w), apart from the two commands that
run the program (`translate`: its Jacobian as a linear map; `irregular`: its Newton iteration).  Needs an 80-bit
np.longdouble (x86-64 Linux or Windows; an ARM Mac has 64 bits and the script stops there).  The state is evaluated on its own Chebyshev series in the radius and its
harmonics in the angle, on a grid of Gauss-Legendre points in x = ln(1 + U/u0)/S (at least 1.7 times the points) and at angles off the program's
lattice (at least 2 times its number); E and c are solved on that grid by a different method; and the residual of the equations of the docstring of
log_colloc.py in (u, theta) is formed, with u = U H(U, theta) derived here (sympy check: `eqs`).

    review_log_colloc.py eqs [--mutate=e|hprime]    sympy: docstring against proof/A_all.md section 1, the change of variables, the shape functions (exit 1 on a failure)
    review_log_colloc.py resid STATE.npz... --out=CSV [--mutate=NAME] [--tol=1e-8]    residuals of the five equations, by band and harmonics; exit 1 above --tol
        python3 solver/inner_conv/review_log_colloc.py resid STATES/*.npz --out=solver/inner_conv/data/review_log_colloc_resid.csv      (the seven states of the review)
    review_log_colloc.py center STATE.npz... [--mutate=dim] [--tol=1e-18]    the Z row at the center node in mpmath, projected as the program does; exit 1 above --tol
    review_log_colloc.py constraint STATE.npz... [--mutate=k] [--tol=1e-6]    the momentum constraint K, which log_colloc.py does not impose; exit 1 above --tol
    review_log_colloc.py ends STATE.npz... [--mutate=flip]    speeds on both characteristics at the outer end and the cone, the exponent p of |U - 1|^p, the count of unknowns and rows; exit 1 if one enters
    review_log_colloc.py tails STATE.npz... [--p=P]    Chebyshev tails and harmonics (longdouble), and with --p the 40-digit tail and the fit of alpha (U - 1)_+^p
    review_log_colloc.py translate STATE.npz...     my rows at the program's nodes through its Jacobian (a linear map only), as a first-order change of the period (needs RAM like a solve).
        Result at D 8.5: nonsense (+-1e1 to 1e4), since longdouble rows of 1e-13 to 1e-11 are amplified by 1e12 to 1e15; kept as the record of that test
    review_log_colloc.py irregular STATE.npz [--eps=1e-3]    plants a part of (U - 1)_+^p in the state and runs the program's Newton on it
    review_log_colloc.py faults STATE.npz [--tol=1e-9]    the planted faults: every one must raise the residual above --tol (exit 1 if one is missed)
    review_log_colloc.py runs CSV OUT.jsonl...      the solves of log_colloc.py made for the review, one row each
        python3 solver/inner_conv/review_log_colloc.py runs solver/inner_conv/data/review_log_colloc_runs.csv RUNS/b85N.jsonl RUNS/b85M.jsonl RUNS/d8N.jsonl RUNS/d8M.jsonl RUNS/d75M.jsonl RUNS/d725.jsonl RUNS/d7.jsonl RUNS/d10w.jsonl RUNS/d12.jsonl RUNS/d12u.jsonl
mutations of resid: tau (no d_theta ln H term), hprime (h' = 0), rho (rho = 1), dim (D + 1e-6), harm (one harmonic of Y + 1e-6), period (Delta + 1e-7), e1 (1/n for 1/(n - 1)), y2u (Y_u
without the 2), flip (w -> -w, with `ends`)"""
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
    def __init__(s, st, rN=1.8, rG=2.2, mutate=None, lattice=False, around=0.0, nodes=False):
        s.st = st; M, N, K, L = st["M"], st["N"], st["K"], st["L"]; s.mut = mutate or ""; D = LD(st["D"]) + (LD("1e-6") if s.mut == "dim" else 0); n = D - 2; s.e = 1 / n; s.e1 = 1 / (n - 1); s.n = n
        if s.mut == "e1": s.e1 = 1 / n
        s.u0 = LD(st["u0"]); s.S = np.log1p(LD(st["uend"]) / s.u0); s.w = (-st["w"] if s.mut == "flip" else st["w"]) if s.mut != "period" else 2 * PI / (2 * PI / st["w"] + LD("1e-7"))
        s.G = 2 * M; s.Gp = s.G if lattice else int(np.ceil(rG * s.G)) | 1; s.Np = int(np.ceil(rN * N)) + 3
        y = st["y"].copy()
        if s.mut == "harm": y[10] += LD("1e-6")
        s.ay, s.az = cheb_coef(y), cheb_coef(st["z"])
        s.th = (np.arange(s.Gp, dtype=LD) + (0 if lattice else LD("0.5"))) * PI / s.Gp                      # off the program's lattice, which is j pi/G
        s.x, s.om = leg(s.Np); s.x = (s.x + 1) / 2; s.om = s.om / 2
        s.xc = np.log1p(1 / s.u0) / s.S; s.xe = LD(1)
        g = np.random.default_rng(1); extra = np.sort(np.concatenate([g.uniform(0, 1, 40), 1 - 10 ** g.uniform(-4, -1, 20), s.xc + 10 ** g.uniform(-4, -1, 10) * (1 - s.xc)])).astype(LD)
        if around: extra = s.xc + LD(around) * np.array([-2, -1, 1, 2], LD)
        s.xx = np.concatenate([s.x, [s.xc, s.xe], extra])
        if nodes: s.xx = np.concatenate([s.x, [s.xc, s.xe], (1 - np.cos(PI * np.arange(N + 1, dtype=LD) / N)) / 2])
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


def dtheta_even(f, th):
    """d/dtheta of functions of period pi on the half-period grid th (odd number of points), by their even harmonics (float64); columns are points"""
    t = th.astype(float); Gp = len(t); mm = np.arange(2, Gp, 2); B = np.empty((Gp, 2 * len(mm) + 1)); B[:, 0] = 1; B[:, 1::2] = np.cos(np.outer(t, mm)); B[:, 2::2] = -np.sin(np.outer(t, mm))
    d = np.zeros_like(B); d[:, 1::2] = -mm * np.sin(np.outer(t, mm)); d[:, 2::2] = -mm * np.cos(np.outer(t, mm))
    C = np.linalg.lstsq(B, f.astype(float), rcond=None)[0]; return d @ C


def constraint(g):
    """the momentum constraint K = w d_theta|u b + 2 delta b - e b u c Y Z = 0, b = 1 + e1 u E (R_tr - 2n phi_t phi_r = n K/(2 r b), solver/inner_conv/einstein_check.py),
    which log_colloc.py does not impose; on the Gauss points.  Returns K and the size of its three terms"""
    res = g.residual(); r, q = g.r, g.q; Np = g.Np; sl = slice(0, Np); e1, e, w = g.e1, g.e, g.w
    u, D0, dUdx, H, U, Ht = (r[k][:, sl] for k in ("u", "D0", "dUdx", "H", "U", "Ht")); E, Ex = q["E"][:, sl], q["Ex"][:, sl]; c = q["c"][:, sl]; Y, Z = r["Y"][:, sl], r["Z"][:, sl]
    Eth = dtheta_even(E, g.th).astype(LD); Et = Eth - U * Ht / D0 * (Ex / dUdx)                                   # d_theta E at fixed u
    T1 = w * e1 * u * Et; dE = u / (D0 * dUdx) * Ex; b = 1 + e1 * u * E; T2 = 2 * e1 * (u * E + u * dE); T3 = e * b * u * c * Y * Z * (LD("1.001") if g.mut == "k" else 1)
    return T1 + T2 - T3, (np.abs(T1).max(), np.abs(T2).max(), np.abs(T3).max()), U[0]


def speeds(g):
    """dU/dtheta along the slow (x - c) and fast (x + c) characteristics, rho U (2 (1 -+ c/x) - w tau)/w, at the points of g.xx; and q, the slow one without rho U / w"""
    r, q = g.r, g.q; u, H, D0, Ht = r["u"], r["H"], r["D0"], r["Ht"]; x = np.sqrt(g.n * u); tau = Ht / H; rho = H / D0; qs = 2 * (1 - q["c"] / x) - g.w * tau; qf = 2 * (1 + q["c"] / x) - g.w * tau
    return rho * r["U"] * qs / g.w, rho * r["U"] * qf / g.w, qs, rho, x, tau


def ends(path, mutate=None):
    """the characteristic speeds at the outer end and over U > 1; the exponent p of the irregular solutions |U - 1|^p at the cone"""
    st = load(path); g = Grid(st, around=2e-3, mutate=mutate); g.residual(); r, q = g.r, g.q; Np = g.Np; out = {}
    K, N, L = st["K"], st["N"], st["L"]; out["unknowns"] = 4 * K * (N + 1) + L + 1; out["equations"] = 2 * (2 * K * (N + 1)) + L + 1
    slow, fast, qs, rho, x, tau = speeds(g); U = r["U"][0]
    out["end_slow_min"], out["end_fast_min"] = float(slow[:, Np + 1].min()), float(fast[:, Np + 1].min())
    out["end_slow_max"], out["end_fast_max"] = float(slow[:, Np + 1].max()), float(fast[:, Np + 1].max())
    m = (U[:Np] > 1.0001); out["slow_min_past_cone"] = float((slow[:, :Np][:, m]).min()); out["slow_max_inside"] = float((slow[:, :Np][:, (U[:Np] < 0.9999) & (U[:Np] > 1e-3)]).max())
    out["cone_speed_max"] = float(np.abs(slow[:, Np]).max())
    # exponent: dq/dU at U = 1 by the four points around the cone (columns Np + 2 ...), q/(rho U) already a smooth function
    ex = Np + 2; h = float(g.xx[ex + 3] - g.xx[ex + 2]); dqx = (qs[:, ex] - 8 * qs[:, ex + 1] + 8 * qs[:, ex + 2] - qs[:, ex + 3]) / (12 * h); dUdx = r["dUdx"][:, Np]; qU = (dqx / dUdx).astype(float)
    c1, E1, x1 = q["c"][:, Np], q["E"][:, Np], x[:, Np]; nu = (1 - c1 * g.n / (2 * x1) - c1 * x1 * E1 / g.n).astype(float); rq = (rho[:, Np] * r["U"][:, Np] * qU).astype(float)
    out["p"] = float(-nu.mean() / rq.mean()); out["nu_range"] = (float(nu.min()), float(nu.max())); out["rho_q_range"] = (float(rq.min()), float(rq.max()))
    return out


def rows_at_nodes(g):
    """my residual at the radial nodes of the program (Lobatto points) projected exactly (G -> infinity) on the program's harmonics: the rows of its system, in its order"""
    res = g.residual(); Np = g.Np; M, K, N = g.st["M"], g.st["K"], g.st["N"]; sl = slice(Np + 2, Np + 3 + N); t = g.th.astype(float); Gp = g.Gp
    mm = np.arange(1, 2 * K, 2); B = np.empty((Gp, 2 * K)); B[:, 0::2] = np.cos(np.outer(t, mm)); B[:, 1::2] = -np.sin(np.outer(t, mm)); out = []
    Bf = np.empty((Gp, 2 * Gp)); mo = np.arange(1, Gp - 1, 2); Bo = np.empty((Gp, 2 * len(mo))); Bo[:, 0::2] = np.cos(np.outer(t, mo)); Bo[:, 1::2] = -np.sin(np.outer(t, mo))
    for k in ("r1", "r2"):
        v = res[k][:, sl]; hi = np.float64(v.astype(float)); lo = (v - hi.astype(LD)).astype(float)                           # full harmonic fit, then keep the first 2K
        C = np.linalg.lstsq(Bo, hi, rcond=None)[0] + np.linalg.lstsq(Bo, lo, rcond=None)[0]; out.append(C[:2 * K])
    ev = np.arange(2, 2 * K + 2, 2); Be = np.empty((Gp, 2 * len(np.arange(2, Gp, 2)) + 1)); me = np.arange(2, Gp, 2); Be[:, 0] = 1; Be[:, 1::2] = np.cos(np.outer(t, me)); Be[:, 2::2] = -np.sin(np.outer(t, me))
    v = res["r5"]; C = np.linalg.lstsq(Be, v.astype(float), rcond=None)[0]; r5 = np.r_[C[0], C[1:2 * K + 1]]
    return out[0], out[1], r5


def translate(path, kw):
    """the first-order change of the period when the equations are taken with an exact projection in the angle (no aliasing) and with E and c solved on my
    grid instead of the program's: Delta' = -2 pi dw / w^2 from J d = -rows, J the program's Jacobian used as a linear map and rows my residual at its nodes"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import log_colloc as L
    st = load(path); g = Grid(st, nodes=True); R1, R2, R5 = rows_at_nodes(g); s, x = L.load(path); s.join(x); f, J = s.res(x, True); F = s.factors(J, 2 * s.K + 30); w = float(x.h[-1]); out = {}
    def dd(v): h = np.asarray(v, float); return L.DD(h, np.asarray(v - h, float) if False else np.zeros_like(h))
    def solve(rows):
        h = rows.astype(np.float64); return -2 * np.pi * float(F.solve(L.DD(-h)).h[-1]) / w ** 2
    z = lambda n: np.zeros(n)
    full = np.r_[R1.ravel(), R2.ravel(), R5, 0.0]; out["all"] = solve(full)
    out["yz_only"] = solve(np.r_[R1.ravel(), R2.ravel(), z(len(R5) + 1)]); out["cone_only"] = solve(np.r_[z(R1.size + R2.size), R5, 0.0])
    a1, a2 = R1.copy(), R2.copy(); a1[:, 0] = 0; a2[:, 0] = 0; out["all_but_center_node"] = solve(np.r_[a1.ravel(), a2.ravel(), R5, 0.0])
    out["own_residual_max"] = float(np.abs(f.h).max()); out["rows_max"] = float(np.abs(full).max()); out["rows_max_R1"] = float(np.abs(R1).max()); out["rows_max_R2"] = float(np.abs(R2).max()); out["rows_max_R5"] = float(np.abs(R5).max())
    return out


def eqs(mutate=None):
    """sympy: (1) the four equations of log_colloc.py's docstring against proof/A_all.md section 1, symbolic n; E = F/(1 - e1 u F) against its linear equation;
    (2) the change of variables u = U H(U, theta); (3) the shape functions of `sh` against sympy derivatives.  Returns the number of failures"""
    import sympy as sp
    bad = 0

    def check(name, d):
        nonlocal bad; ok = d == 0; bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}" + ("" if ok else f": {d}"), flush=True)
    n, u, th, w, U = sp.symbols("n u theta w U", positive=True); e = 1 / n; e1 = 1 / (n - 1); ec = e * (2 if mutate == "e" else 1)
    Y, Z, E, c, F = (sp.Function(k)(u, th) for k in "YZEcF")
    T = lambda f: u * sp.diff(f, u); P = (Y ** 2 + e * u * Z ** 2) / 2; Q = 2 * P
    R1 = (2 * T(Y) + Y + w * sp.diff(Y, th)) - (c * Z + e * (2 * T(c * Z) + c * Z)); R2 = u * (2 * T(Z) + 2 * Z + w * sp.diff(Z, th)) - 2 * T(c * Y)
    R3 = E + e1 * (2 * T(E) + 2 * E) - P - e1 * u * E * (P - E); R4 = 2 * T(c) - c * u * E
    C1 = (Y + 2 * T(Y) + w * sp.diff(Y, th)) - c * (Z + ec * ((Z + 2 * T(Z)) + u * E * Z)); C2 = (2 * Z + 2 * T(Z) + w * sp.diff(Z, th)) - c * (2 * sp.diff(Y, u) + E * Y)
    C3 = E + 2 * e1 * (E + T(E)) - Q / 2 - e1 * u * E * (Q / 2 - E); C4 = 2 * sp.diff(c, u) - c * E; sub = {sp.Derivative(c, u): c * E / 2}
    print("1. the docstring against A_all.md section 1 (symbolic n)")
    check("Y equation", sp.simplify((R1 - C1).doit().subs(sub))); check("Z equation (times u)", sp.simplify((R2 - u * C2).doit().subs(sub)))
    check("E equation", sp.simplify((R3 - C3).doit())); check("c equation (times u)", sp.simplify(R4 - u * C4))
    FE = (1 + 2 * e1) * F + 2 * e1 * T(F) + e1 * u * Q / 2 * F - Q / 2; Ef = F / (1 - e1 * u * F)
    C3F = C3.subs(E, Ef).doit(); TF = sp.solve(FE, sp.Derivative(F, u))[0]
    check("E = F/(1 - e1 u F) turns the E equation into the linear one for F", sp.simplify((C3F * (1 - e1 * u * F) ** 2).subs(sp.Derivative(F, u), TF)))
    print("2. the change of variables u = U H(U, theta)")
    H = sp.Function("H")(U, th); D0 = H + U * sp.diff(H, U); du = lambda g: sp.diff(g, U) / D0; dth = lambda g: sp.diff(g, th) - U * sp.diff(H, th) / D0 * sp.diff(g, U)
    if mutate == "hprime": dth = lambda g: sp.diff(g, th)
    a, t = sp.symbols("a t"); f = lambda a, t: a ** 3 * sp.sin(t) + t * a ** 2; g = f(U * H, th)
    check("d/du at fixed theta = (1/(H + U H_U)) d/dU", sp.simplify(du(g) - sp.diff(f(a, t), a).subs({a: U * H, t: th})))
    check("d/dtheta at fixed u = d_theta - U H_theta/(H + U H_U) d_U", sp.simplify(dth(g) - sp.diff(f(a, t), t).subs({a: U * H, t: th})))
    rho = 1 / (1 + U * sp.diff(H, U) / H); tau = sp.diff(H, th) / H; dl = lambda g: rho * U * sp.diff(g, U)
    check("u d/du = rho U d_U, d_theta|u = d_theta - tau (rho U d_U), tau = H_theta/H", sp.simplify(U * H * du(g) - dl(g)) + sp.simplify(dth(g) - (sp.diff(g, th) - tau * dl(g))))
    check("du/dU = H/rho (the integral of E)", sp.simplify(D0 - H / rho))
    print("3. the shape functions of `sh` (beta, U beta', beta2, U beta2') against sympy derivatives")
    b = sp.Symbol("b", positive=True); Ug = np.linspace(0.0, 1.6, 17).astype(LD); Ug[0] = LD("0.0003")
    for bend, beta, beta2 in (("n1", 1 - ((1 - U) / (1 + U / 1)) ** 2, 8 * U ** 2 * (U - 1) / (1 + U) ** 3), ("1", 2 * U / (U + 1), sp.Integer(0))):
        want = [beta, U * sp.diff(beta, U), beta2, U * sp.diff(beta2, U)]; got = sh(bend, Ug); d = max(float(np.abs(got[k] - np.array([LD(str(sp.N(want[k].subs(U, sp.Float(float(x), 30)), 25))) for x in Ug], LD)).max()) for k in range(4))
        check(f"shape {bend}: largest difference {d:.1e}", 0 if d < 1e-14 else d)
    return bad


def planted_irregular(path, kw):
    """does the program's Newton remove a planted part A(theta) (U - 1)_+^p of the slow characteristic mode (Y = v Z, v = sqrt(e u)) from its state?
    The part, with the largest |dY| = --eps (default 1e-3) at the outer end, is added to the stored state, and Newton's iteration of the program is run on it.
    Prints the change of the period and of the state after the run (should be at the level of the program's own steps, 1e-10)"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import log_colloc as L
    eps = float(kw.get("eps", "1e-3")); st = load(path); p = ends(path)["p"]; s, x0 = L.load(path); s.join(x0); y, z, l, w = s.unpack(x0); U = np.array([float(v) for v in s.u.h]); n = s.n
    f = np.where(U > 1, np.maximum(U - 1, 0) ** p, 0.0); f = f / f.max(); X = np.sqrt(np.maximum(U, 1e-300) * np.exp(l.h[0]) * n)                    # x = sqrt(n u), u ~ U h0
    dy = np.zeros(y.shape); dz = np.zeros(z.shape); dy[0] = eps * f; dz[0] = eps * f * n / X * (U > 1)
    x = x0 + L.DD(np.r_[dy.ravel(), dz.ravel(), np.zeros(len(l.h)), 0.0]); d0 = s.period(x0)
    if kw.get("mutate") == "nonewton": print("start off by", s.period(x) - d0); return 1
    s.join(x); x1 = s.newton(x, 10, 1e-12, show=True); back = float(np.abs((x1 - x0).h).max()); print(f"planted p {p:.2f}, eps {eps:g}: period after Newton - stored {s.period(x1) - d0:+.2e}, largest change of the state {back:.2e} (the plant was {eps:g})")
    return 0 if back < 1e-8 else 1


def runs(out, files):
    """the solves of log_colloc.py made for the review, one row each, from its jsonl records (ok is false for a solve that did not converge)"""
    import json
    with open(out, "w") as h:
        h.write("run,D,M,N,uend,u0,bend,Delta,newton_step,steps,seconds,GB,start_off,ok\n"); n = 0
        for f in files:
            for l in open(f):
                r = json.loads(l); n += 1
                h.write(f"{os.path.basename(f)[:-6]},{r['D']},{r['M']},{r['N']},{r['uend']},{r['u0']},{r['bend']},{r['Delta']},{r['newton_step']:.1e},{r['steps']},{r['seconds']},{r['GB']},{r['moved']:+.2e},{int(r['ok'])}\n")
    print(n, "solves"); return 0


def tails_mp(path, p, parts=(0, 1, 2, 4, 10, 30)):
    """at 40 digits (mpmath): the largest Chebyshev coefficient at the last degrees over the sampled parts of y and z (the state's own double-double values), and a least-squares
    fit of alpha (U - 1)_+^p to the coefficients of the last quarter: alpha_fit, and alpha_max, the alpha whose coefficients' rms equals that of the data"""
    import mpmath as mp
    mp.mp.dps = 40; q = np.load(path); N = int(q["N"]); K = (int(q["M"]) + 1) // 2; nf = 2 * K * (N + 1); u0 = mp.mpf(str(q["u0"])); S = mp.log(1 + mp.mpf(str(q["uend"])) / u0)
    val = lambda i: mp.mpf(float(q["h"][i])) + mp.mpf(float(q["l"][i]))

    def dct(v, n, ms):
        a = []
        for m in ms:
            c = sum(v[j] * mp.cos(m * mp.pi * (n - j) / n) * (mp.mpf(1) / 2 if j in (0, n) else 1) for j in range(n + 1)) * 2 / n; a.append(c / 2 if m in (0, n) else c)
        return a
    nb = 700; xs = [(1 + mp.cos(mp.pi * (nb - j) / nb)) / 2 for j in range(nb + 1)]; k0 = int(0.75 * N); ks = list(range(k0, N - 3))
    g = dct([max(u0 * mp.expm1(S * x) - 1, 0) ** mp.mpf(p) for x in xs], nb, ks); last = [N - 6, N - 4, N - 2, N - 1, N]; out = {"tail": {k: mp.mpf(0) for k in last}, "alpha_fit": 0, "alpha_max": 0}
    for nm, off in (("y", 0), ("z", nf)):
        for part in parts:
            v = [val(off + part * (N + 1) + j) for j in range(N + 1)]; a = dct(v, N, ks); al = sum(x * y for x, y in zip(a, g)) / sum(y * y for y in g)
            rms = lambda t: mp.sqrt(sum(x * x for x in t) / len(ks)); out["alpha_fit"] = max(out["alpha_fit"], abs(al)); out["alpha_max"] = max(out["alpha_max"], rms(a) / rms(g))
            for k, c in zip(last, dct(v, N, last)): out["tail"][k] = max(out["tail"][k], abs(c))
    return {"tail_last_coefficients": {k: float(v) for k, v in out["tail"].items()}, "p": p, "alpha_fit_max_over_parts": float(out["alpha_fit"]), "alpha_max": float(out["alpha_max"]), "field_at_uend_max": float(out["alpha_max"] * (mp.mpf(str(q["uend"])) - 1) ** mp.mpf(p))}


def center_mp(path, dps=45, mutate=None):
    """the Z equation at the center node (U = 0, where E = Y^2/(2 (1 + 2 e1)), c = 1, delta = 0) in mpmath with the state's own double-double values, projected on the
    program's harmonics at its angles: the program's own row there, which it solves to 1e-21 or below.  The longdouble residual at this end is only good to 1e-11 (the radial
    derivative of the series has weight N^2).  Returns the largest projected row and the largest unprojected value"""
    import mpmath as mp
    mp.mp.dps = dps; q = np.load(path); D = mp.mpf(str(q["D"])) + (mp.mpf("1e-6") if mutate == "dim" else 0); N = int(q["N"]); M = int(q["M"]); K = (M + 1) // 2; nf = 2 * K * (N + 1); u0 = mp.mpf(str(q["u0"])); S = mp.log(1 + mp.mpf(str(q["uend"])) / u0)
    n = D - 2; e1 = 1 / (n - 1); val = lambda i: mp.mpf(float(q["h"][i])) + mp.mpf(float(q["l"][i])); w = val(len(q["h"]) - 1); h0 = mp.exp(val(2 * nf)); G = 2 * M
    Tm = [[mp.cos(m * mp.pi * (N - j) / N) for j in range(N + 1)] for m in range(N + 1)]

    def dx0(v):
        a = []
        for m in range(N + 1):
            c = sum(v[j] * Tm[m][j] * (mp.mpf(1) / 2 if j in (0, N) else 1) for j in range(N + 1)) * 2 / N; a.append(c / 2 if m in (0, N) else c)
        return 2 * sum(a[m] * (-1) ** (m + 1) * m * m for m in range(N + 1))
    y0 = [val(p * (N + 1)) for p in range(2 * K)]; z0 = [val(nf + p * (N + 1)) for p in range(2 * K)]; dy = [dx0([val(p * (N + 1) + j) for j in range(N + 1)]) for p in range(2 * K)]
    f = lambda c, t, d=0: sum((c[2 * k] * mp.cos((2 * k + 1) * t) - c[2 * k + 1] * mp.sin((2 * k + 1) * t)) if d == 0 else (-(2 * k + 1) * c[2 * k] * mp.sin((2 * k + 1) * t) - (2 * k + 1) * c[2 * k + 1] * mp.cos((2 * k + 1) * t)) for k in range(K))
    th = [mp.pi * g / G for g in range(G)]; r = []
    for t in th:
        Y, Z = f(y0, t), f(z0, t); r.append(2 * Z + w * f(z0, t, 1) - (2 * f(dy, t) / (S * u0 * h0) + (Y * Y / 2) / (1 + 2 * e1) * Y))
    amp = []
    for k in range(K):
        m = 2 * k + 1; amp += [sum(r[g] * mp.cos(m * th[g]) for g in range(G)) * 2 / G, -sum(r[g] * mp.sin(m * th[g]) for g in range(G)) * 2 / G]
    return {"projected_row_at_center": float(max(abs(a) for a in amp)), "unprojected_max": float(max(abs(x) for x in r))}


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
            C = np.linalg.lstsq(B, res[k].astype(float), rcond=None)[0]; amp = np.r_[abs(C[0]), np.hypot(C[1::2], C[2::2])]; hm = np.r_[0, mm]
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


def faults(path, kw):
    """each planted fault in this program must push the residual of the state above --tol (default 1e-9; the unmutated state is below it)"""
    tol = kw.get("tol", "1e-9"); base = run([path], dict(kw, tol=tol)); missed = 0
    if base: print("the unmutated state fails: no test of the faults"); return 1
    for m in ("tau", "hprime", "rho", "dim", "harm", "period", "e1", "y2u"):
        rc = run([path], dict(kw, tol=tol, mutate=m)); print(f"  --mutate={m}: exit {rc}"); missed += rc == 0
    if missed: print(f"{missed} planted faults were not caught"); return 1
    print("all planted faults caught (each run above printed FAIL)"); return 0


def tails(path):
    """Chebyshev coefficients of the stored fields in the radius and the harmonics: the geometric fall and where it meets the floor of this program's arithmetic"""
    st = load(path); out = {}
    for nm in "yz":
        a = np.abs(cheb_coef(st[nm]).astype(float)); mx = a.max(0); N = st["N"]
        out[nm] = {k: float(mx[k]) for k in (0, N // 8, N // 4, N // 2, 3 * N // 4, N - 1, N)}
        h = np.abs(st[nm].astype(float)).max(1); mh = np.hypot(h[0::2], h[1::2]); out[nm + "_harm"] = {2 * k + 1: float(mh[k]) for k in range(0, len(mh), max(1, len(mh) // 8))}; out[nm + "_harm"][2 * len(mh) - 1] = float(mh[-1])
    return out


if __name__ == "__main__":
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[2:] if v.startswith("--")); a = [v for v in sys.argv[2:] if not v.startswith("--")]
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "eqs": sys.exit(1 if eqs(kw.get("mutate")) else 0)
    if cmd == "resid": sys.exit(run(a, kw))
    if cmd == "faults": sys.exit(faults(a[0], kw))
    if cmd == "ends":
        bad = 0
        for p in a:
            o = ends(p, kw.get("mutate")); print(os.path.basename(p)); [print("   ", k, v) for k, v in o.items()]
            ok = o["end_slow_min"] > 0 and o["end_fast_min"] > 0 and o["cone_speed_max"] < 1e-6 and o["unknowns"] == o["equations"]; bad += not ok; print("   ", "ok: every characteristic leaves at the outer end" if ok else "FAIL: a characteristic enters at the outer end, or the cone is not stationary, or the count differs")
        sys.exit(1 if bad else 0)
    if cmd == "tails":
        for p in a:
            print(os.path.basename(p)); [print("   ", k, v) for k, v in tails(p).items()]
            if "p" in kw: [print("   mp", k, v) for k, v in tails_mp(p, float(kw["p"])).items()]
    if cmd == "translate":
        for p in a: print(os.path.basename(p)); [print("   ", k, v) for k, v in translate(p, kw).items()]
    if cmd == "center":
        bad = 0
        for p in a: o = center_mp(p, mutate=kw.get("mutate")); ok = o["projected_row_at_center"] < float(kw.get("tol", "1e-18")); bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {os.path.basename(p)}", o)
        sys.exit(1 if bad else 0)
    if cmd == "runs": sys.exit(runs(a[0], a[1:]))
    if cmd == "irregular": sys.exit(planted_irregular(a[0], kw))
    if cmd == "constraint":
        bad = 0
        for p in a:
            K, sz, U = constraint(Grid(load(p), mutate=kw.get("mutate"))); K = np.abs(K).astype(float); ok = K.max() < float(kw.get("tol", "1e-6")); bad += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {os.path.basename(p)}: max |K| {K.max():.2e}, terms {[f'{float(v):.1e}' for v in sz]}")
        sys.exit(1 if bad else 0)
    if cmd not in ("eqs", "resid", "faults", "ends", "tails", "translate", "constraint", "irregular", "runs", "center"): print(__doc__); sys.exit(2)
