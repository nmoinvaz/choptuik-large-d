#!/usr/bin/env python3
"""The cubic coefficient c of the l = 2 mode by global collocation in x instead of matching from the two ends.

size_match.py solves the first order mode and the order 2 and 3 problems by a centre leg, a cone series and a matching
matrix.  Here the same linear problems (the rows E1, E2, C, W of cone_match for l >= 2, the rows G, trace, W of
size_match.Round for l = 0) are discretized on the nodes of size_term.Colloc, and the sources of the nonlinear residual
(its jets and Cauchy sums) are taken at those nodes.  The first order mode, the second order fields and the solvability at
order 3 come from dense solves.  At the same number of harmonics J the two methods solve the same truncated system.

    python3 size_colloc.py chain STATE --J=6 --N=96 --b=0.04 --out=FILE.json [--procs=2] [--guess=...] [--mutate=...]
    python3 size_colloc.py plumbing STATE --J=4 --N=24 [--mutate=scramble]
    python3 size_colloc.py constraints STATE --J=6 --N=48 --b=0.01 [--mutate=notie]
"""
import copy
import json
import multiprocessing as mp
import os
import sys
import time
from math import comb

import numpy as np
import scipy.linalg as sla
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import size_match as sm  # noqa: E402
import size_term as st  # noqa: E402
from cone_match_bg import Background  # noqa: E402


class ColSol:
    """a vector u of a collocation problem as y, y_x, y_xx at the nodes in the layout of the cone_match blocks, (H1, H2, K, chi,
    z = chi_x) for l >= 2 and (H0, H2, chi, z) for l = 0.  y_x is A y + b of the first order system (srows: the sources per
    node as the rows of the system carry them), y_xx the derivative of y_x, so no second derivative of a field is taken"""

    def __init__(s, col, u, nu, srows=None):
        N, pr = col.N, col.pr
        s.xs = col.x
        D = {}
        for f in col.names:
            g = u[col.col[f]:col.col[f] + col.nf[f] * N].reshape(col.nf[f], N).T
            D[f] = [st.xderivs(col.x, col.p[f], col.Ds, col.D2s, b) @ g for b in (0, 1, 2)]
        order = ("H0", "H2", "chi") if col.l == 0 else ("H1", "H2", "K", "chi")
        mb = sm.matrix_b0 if col.l == 0 else sm.matrix_b
        s.y = np.array([np.concatenate([D[f][0][i] for f in order] + [D["chi"][1][i]]) for i in range(N)])
        spec = np.array([np.concatenate([D[f][1][i] for f in order] + [D["chi"][2][i]]) for i in range(N)])
        rows = []
        for i, x in enumerate(col.x):
            try:
                A, bb = mb(pr, float(x), nu, None if srows is None else srows[i])
                rows.append(A @ s.y[i] + bb)
            except np.linalg.LinAlgError:
                rows.append(spec[i])
        s.yx = np.array(rows)
        s.spec = spec
        s.yxx = np.zeros_like(s.yx)
        for k, f in enumerate(order):
            if f == "chi":
                continue
            sl = slice(pr.off[k], pr.off[k + 1])
            G = s.yx[:, sl] / (col.x ** (col.p[f] - 1))[:, None]
            s.yxx[:, sl] = st.xderivs(col.x, col.p[f] - 1, col.Ds, col.D2s, 1) @ G

    def derivs(s, i):
        return s.y[i], s.yx[i], s.yxx[i]


class ColMode:
    """the first order mode at the collocation nodes, in the form size_match.Orders wants of a Mode"""

    def __init__(m, col, u, lam):
        m.p, m.bg, m.lam, m.l, m.J = col.pr, col.bg, lam, col.l, col.J
        m.xs = col.x
        m.sol = ColSol(col, u, lam)
        m.y = m.sol.y
        m.fixed = {"s": {"series": []}}
        m.w0 = np.zeros(0)
        m.p.circle = np.array([], float)

    def derivs(m, i, width=None):
        return m.sol.derivs(i)


class CSol:
    """a second order solution of angular number l as size_match.second_slots wants it: xs, nu, l, p, hs, derivs(i)"""

    def __init__(s, col, u, nu, l, hs, ab, srows):
        s.sol, s.xs, s.nu, s.l, s.p, s.hs, s.ab = ColSol(col, u, nu, srows), col.x, nu, l, col.pr, hs, ab
        s.derivs = s.sol.derivs


class RoundColloc:
    """global collocation of the l = 0 problem in the polar-areal gauge: unknowns H0 = x^2 g, H2 = x^2 g, chi = g (g a polynomial
    in the mapped variable of Colloc), rows G, trace, W of size_match.Round; M(mu) = M0 + mu M1 + mu^2 M2"""

    names = ("H0", "H2", "chi")
    eqs = ("G", "trace", "W")

    def __init__(self, bg, J, like, procs=1):
        self.pr = pr = sm.Round(bg, J=J)
        self.bg, self.l, self.N, self.J = bg, 0, like.N, J
        self.x, self.s, self.Ds, self.D2s = like.x, like.s, like.Ds, like.D2s
        self.p = {"H0": 2, "H2": 2, "chi": 0}
        pr.precompute([float(x) for x in self.x], procs=procs)
        self.nf = {"H0": pr.nE, "H2": pr.nE, "chi": pr.nO}
        self.col, self.row = {}, {}
        o = 0
        for f in self.names:
            self.col[f] = o
            o += self.nf[f] * self.N
        self.dim = o
        o = 0
        for e in self.eqs:
            self.row[e] = o
            o += (pr.nO if e == "W" else pr.nE) * self.N
        self.nrow = o
        assert self.nrow == self.dim
        self.M, self.scale = assemble(self)

    def mat(self, mu):
        return self.M[0] + mu * self.M[1] + mu * mu * self.M[2]


def assemble(col):
    """the scaled matrices M0, M1, M2 of a collocation problem and the row scale, from the stored blocks of col.pr"""
    pr, N = col.pr, col.N
    Ms = [np.zeros((col.nrow, col.dim), complex) for _ in range(3)]
    dx = {(f, b): st.xderivs(col.x, col.p[f], col.Ds, col.D2s, b) for f in col.names for b in range(3)}
    x0 = float(col.x[0])
    for e in col.eqs:
        nr = pr.nO if e == "W" else pr.nE
        for (f, (a, b)), _ in pr._pre[x0][e].items():
            Tall = np.stack([pr._pre[float(xj)][e][(f, (a, b))] for xj in col.x])
            h = pr.harm[f]
            blk = np.einsum("jmn,jk->mjnk", Tall, dx[(f, b)]).reshape(nr * N, len(h) * N)
            iw = 1j * pr.om * h
            r0, c0 = col.row[e], col.col[f]
            for k in range(a + 1):
                Ms[k][r0:r0 + nr * N, c0:c0 + len(h) * N] += blk * (comb(a, k) * np.repeat(iw ** (a - k), N))[None, :]
    scale = 1 / np.maximum(np.abs(Ms[0]).max(axis=1), np.abs(Ms[1]).max(axis=1))
    return [scale[:, None] * M for M in Ms], scale


def place(col, per_eq):
    """-scale * source as the right hand side, from {row name: (N, nr) sources at the nodes}"""
    r = np.zeros(col.nrow, complex)
    for e, a in per_eq.items():
        r[col.row[e]:col.row[e] + a.shape[1] * col.N] = a.T.reshape(-1)
    return -col.scale * r


def rhs_of(o, col, stat, l, ab, nu, mutate=None):
    """the right hand side of the collocation problem of angular number l for the order ab with e^(nu tau), and the list of
    the (h, h_x, h_xx) of the traceless source per node (None for l = 0)"""
    n = len(col.x)
    pr = col.pr
    nodes = {k: np.array([o.res[("n", i)][ab][l][k] for i in range(n)]) for k in o.res[("n", 0)][ab][l]}
    if l == 0:
        out = {e: [] for e in ("G", "trace", "W")}
        srows = []
        for i, x in enumerate(col.x):
            bgd = st.background_dict(col.bg, float(x))[2]
            srows.append(sm.round_rows(pr, float(x), {k: v[i] for k, v in nodes.items()}, bgd))
            for e, v in zip(("G", "trace", "W"), srows[-1]):
                out[e].append(v)
        return place(col, {e: np.array(v) for e, v in out.items()}), [None] * n, srows
    hv = -2 * nodes["tl"]
    hs = [None] * n
    if mutate != "notie":
        h1, h2 = col.Ds @ hv, col.D2s @ hv
        hs = list(zip(hv, 2 * col.x[:, None] * h1, 2 * h1 + 4 * col.s[:, None] * h2))
    rows = []
    for i, x in enumerate(col.x):
        bgd, lin, tkgk = stat[("n", i)]
        rows.append(sm.row_sources(pr, l, nu, float(x), {k: v[i] for k, v in nodes.items()}, bgd, lin, tkgk, hs[i],
                                   full=True))
    rows = np.array(rows)
    nE, nO = pr.nE, pr.nO
    per = {"E1": rows[:, :nE], "E2": rows[:, nE:2 * nE], "C": rows[:, 2 * nE:3 * nE], "W": rows[:, 3 * nE:3 * nE + nO],
           "G": rows[:, 3 * nE + nO:4 * nE + nO], "T": rows[:, 4 * nE + nO:5 * nE + nO]}
    return place(col, {e: per[e] for e in col.eqs}), hs, rows[:, :3 * nE + nO]


def solve_second(o, col, stat, l, ab, nu, mutate=None):
    rhs, hs, srows = rhs_of(o, col, stat, l, ab, nu, mutate)
    M = col.mat(nu, col.eqs) if hasattr(col, "eqs") and "G" in col.eqs else col.mat(nu)
    if M.shape[0] != M.shape[1]:
        u = sla.lstsq(M, rhs)[0]
    else:
        u = sla.lu_solve(sla.lu_factor(M), rhs)
    return CSol(col, u, nu, l, hs, ab, srows), float(np.abs(M @ u - rhs).max() / np.abs(rhs).max())


def left_null(lu, seed=2, its=4):
    rng = np.random.default_rng(seed)
    n = lu[0].shape[0]
    v = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    for _ in range(its):
        v = sla.lu_solve(lu, v, trans=2)
        v /= np.linalg.norm(v)
    return v


def match_scale(col, u, m, xlo=0.1, xhi=0.95):
    """the complex factor s with s u closest to the shooting mode m in the chi block at the collocation nodes in (xlo, xhi)
    (m interpolated by splines in x), and the relative misfit"""
    pr = col.pr
    sl = slice(pr.off[3], pr.off[4])
    sol = ColSol(col, u, col.mu)
    ok = [i for i, x in enumerate(col.x) if xlo < x < xhi]
    a = np.array([sol.derivs(i)[0][sl] for i in ok])
    b = CubicSpline(m.xs, m.y[:, sl])(col.x[ok])
    s = np.vdot(a, b) / np.vdot(a, a)
    return s, float(np.linalg.norm(s * a - b) / np.linalg.norm(b))


def poly_fields(col, b, deg=6, seed=5):
    """a random field x^p g(sg) per unknown, g of degree deg in the mapped variable sg = (1 + b) s / (s + b), s = x^2: the nodal g
    {f: (nh, N)} and a function x -> {f: (value, d/dx, d2/dx2)} from the exact derivatives"""
    rng = np.random.default_rng(seed)
    pr = col.pr
    P = np.polynomial.polynomial
    nh = {f: (pr.nO if f == "chi" else pr.nE) for f in col.names}
    coef = {f: rng.standard_normal((nh[f], deg + 1)) + 1j * rng.standard_normal((nh[f], deg + 1)) for f in col.names}

    def vals(f, x):
        p, s = col.p[f], x * x
        t = (1 + b) * s / (s + b)
        t1 = (1 + b) * b / (s + b) ** 2
        t2 = -2 * t1 / (s + b)
        g = np.array([P.polyval(t, r) for r in coef[f]])
        g1 = np.array([P.polyval(t, P.polyder(r)) for r in coef[f]])
        g2 = np.array([P.polyval(t, P.polyder(r, 2)) for r in coef[f]])
        gs, gss = g1 * t1, g2 * t1 * t1 + g1 * t2
        G1, G2 = 2 * x * gs, 2 * gs + 4 * s * gss
        return (x ** p * g, p * x ** (p - 1) * g + x ** p * G1,
                p * (p - 1) * x ** (p - 2) * g + 2 * p * x ** (p - 1) * G1 + x ** p * G2)

    sgn = (1 + b) * col.s / (col.s + b)
    g = {f: np.array([[P.polyval(t, r) for t in sgn] for r in coef[f]]) for f in col.names}
    return g, vals


def plumbing(bg, J=4, N=24, b=0.04, mutate=None, nu=-0.03 + 0.4j):
    """the rows of the collocation matrix on a random field x^p g(s) with exact derivatives against rows_of of size_match, which
    reads the same stored blocks per node from y and y_x"""
    col = st.Colloc(bg, 2, J=J, N=N, b=b)
    pr = col.pr
    g, vals = poly_fields(col, b)
    u = np.concatenate([g[f].reshape(-1) for f in col.names])
    if mutate == "scramble":
        u = u[::-1].copy()
    r = (col.mat(nu) @ u)
    worst = 0.0
    for j, x in enumerate(col.x):
        v = {f: vals(f, float(x)) for f in col.names}
        y = np.concatenate([v["H1"][0], v["H2"][0], v["K"][0], v["chi"][0], v["chi"][1]])
        yx = np.concatenate([v["H1"][1], v["H2"][1], v["K"][1], v["chi"][1], v["chi"][2]])
        rows = sm.rows_of(pr, float(x), nu, y, yx)
        for e in ("E1", "E2", "C", "W"):
            nr = pr.nO if e == "W" else pr.nE
            mine = (r[col.row[e]:col.row[e] + nr * N] / col.scale[col.row[e]:col.row[e] + nr * N]).reshape(nr, N)[:, j]
            worst = max(worst, float(np.abs(mine - rows[e]).max() / np.abs(rows[e]).max()))
    return worst


def constraints(bg, J=6, N=48, b=0.01, guess=0.007 + 0.539j, mutate=None):
    """the residual of the constraint rows G and T, which the collocation does not enforce, of the order 2 solutions of l = 2
    (the first order mode is scaled by 1000), against the largest source of those rows; {name: (residual, source)}"""
    col = st.Colloc(bg, 2, J=J, N=N, b=b)
    col.pr.circle = np.array([], float)
    lam = col.eig(guess, say=lambda *a: None)
    cmode = ColMode(col, col.u * 1000, lam)
    o = sm.Orders(cmode, procs=2)
    stat = o.static(col.pr, 2, 2)
    eqs = ("E1", "E2", "C", "G", "T", "W")
    col6 = st.Colloc(bg, 2, J=J, N=N, b=b, eqs=eqs)
    col6.pr.circle = np.array([], float)
    out = {}
    res = col6.mat(lam, eqs) @ col.u
    o0 = 0
    for e in eqs:
        n = (col.pr.nO if e == "W" else col.pr.nE) * N
        if e in ("G", "T"):
            out["mode", e] = (float(np.abs(res[o0:o0 + n]).max()), float(np.abs(col.u).max()))
        o0 += n
    for ab, nu in (((2, 0), 2 * lam), ((1, 1), 2 * lam.real)):
        rhs4 = rhs_of(o, col, stat, 2, ab, nu, mutate)[0]
        u4 = sla.lu_solve(sla.lu_factor(col.mat(nu)), rhs4)
        rhs6 = rhs_of(o, col6, stat, 2, ab, nu, mutate)[0]
        res = col6.mat(nu, eqs) @ u4 - rhs6
        o0 = 0
        for e in eqs:
            n = (col.pr.nO if e == "W" else col.pr.nE) * N
            if e in ("G", "T"):
                out[ab, e] = (float(np.abs(res[o0:o0 + n]).max()), float(np.abs(rhs6[o0:o0 + n]).max()))
            o0 += n
    return lam, out


def run_chain(state, J, N, b, out, procs=2, guess=-0.0174 + 0.5374j, ku=36, log=print, mutate=None, tol=1e-12):
    t0 = time.time()

    def say(*a):
        log(*a, round(time.time() - t0, 1), flush=True)

    bg = Background(state)
    mode = sm.Mode(bg, 2, J, ku=ku, guess=guess, tol=tol)
    say("shooting mode", mode.lam)
    col2 = st.Colloc(bg, 2, J=J, N=N, b=b)
    col2.pr.circle = np.array([], float)
    lam = col2.eig(mode.lam, say=lambda *a: None)
    say("colloc N", N, "lam", lam, "shooting", mode.lam, "difference", abs(lam - mode.lam))
    s, mis = match_scale(col2, col2.u, mode)
    say("normalization", abs(s), "misfit of the chi block against the shooting mode", mis)
    u = s * col2.u
    cmode = ColMode(col2, u, lam)
    o = sm.Orders(cmode, procs=procs)
    say("orders")
    stat2 = o.static(col2.pr, 2, procs)
    delta = 2 * lam.real
    nus = {(2, 0): 2 * lam, (1, 1): delta}
    g = {(2, 0): {}, (1, 1): {}}
    lres = {}
    for ab, nu in nus.items():
        sol, r = solve_second(o, col2, stat2, 2, ab, nu, mutate)
        g[ab][2] = sol
        lres[(ab, 2)] = r
        say("second", ab, 2, "linear residual", r, "max |y|", float(np.abs(sol.sol.y).max()))
    for l in (4, 0):
        if l == 4:
            col = st.Colloc(bg, 4, J=J, N=N, b=b)
            col.pr.circle = np.array([], float)
            stat = o.static(col.pr, 4, procs)
        else:
            col = RoundColloc(bg, J, col2, procs)
            col.pr.circle = np.array([], float)
            stat = None
        for ab, nu in nus.items():
            sol, r = solve_second(o, col, stat, l, ab, nu, mutate)
            if mutate == "drop11" and l == 0 and ab == (1, 1):
                sol.sol.y, sol.sol.yx, sol.sol.yxx = 0 * sol.sol.y, 0 * sol.sol.yx, 0 * sol.sol.yxx
            g[ab][l] = sol
            lres[(ab, l)] = r
            say("second", ab, l, "linear residual", r, "max |y|", float(np.abs(sol.sol.y).max()))
        del col
    chk = sm.check_order2(o, g, (0.2, 0.4, 0.55, 0.84))
    for k, v in chk.items():
        say("order 2", k, "residual %.3e source %.3e ratio %.2e" % (v[0], v[1], v[0] / v[1]))
    sm._J3 = (o, g, 4, 0.02, True)
    pts = [("n", i) for i in range(len(col2.x))]
    with mp.get_context("fork").Pool(procs) as pool:
        r3 = pool.map(sm._third_job, pts, chunksize=2)
    o3 = copy.copy(o)
    o3.res = dict(zip(pts, r3))
    o3._stack = {}
    say("third order sources")
    nu3 = lam + delta
    M0 = col2.mat(lam)
    ell = left_null(sla.lu_factor(M0))
    left = float(np.linalg.norm(M0.conj().T @ ell))
    if mutate == "wrong_lambda":
        ell = left_null(sla.lu_factor(col2.mat(lam + 0.01)))
    dM = col2.M[1] + 2 * lam * col2.M[2]
    M3 = col2.mat(nu3)
    lu3 = sla.lu_factor(M3)
    d_ell = ell.conj() @ (dM @ u)
    d_fd = ell.conj() @ ((M3 - M0) @ u)
    pieces = {}
    for name in [(2, 1)] + sm.PIECES:
        rhs, _, _ = rhs_of(o3, col2, stat2, 2, name, nu3, mutate)
        num = ell.conj() @ rhs
        pieces[name] = (num / d_ell, num * delta / d_fd)
        if name == (2, 1):
            y3 = sla.lu_solve(lu3, rhs)
            c_proj = delta * np.vdot(u, y3) / np.vdot(u, u)
    c_ell, c_fd = pieces.pop((2, 1))
    tot = sm.pieces_sum(pieces)
    say("c_ell", c_ell, "c_fd", c_fd, "c_proj", c_proj, "pieces add up to", tot[0], "left null residual", left)
    am = sm.amplitude_scale(cmode)
    cz = lambda z: [float(z.real), float(z.imag)]
    res = dict(state=os.path.basename(state), D=bg.D, J=J, N=N, b=b, lam=cz(lam), lam_shoot=cz(mode.lam), delta=float(delta),
               norm=float(abs(s)), norm_misfit=mis, c_ell=cz(c_ell), c_fd=cz(c_fd), c_proj=cz(c_proj),
               pieces={"_".join(str(a) for a in k): dict(c_ell=cz(v[0]), c_fd=cz(v[1])) for k, v in pieces.items()},
               pieces_err=float(abs(tot[0] - c_ell) / abs(c_ell)), linear_residual={str(k): v for k, v in lres.items()},
               order2={str(k): float(v[0] / v[1]) for k, v in chk.items()}, k_gm=[float(v) for v in am["gm_solver"]],
               to_papers=float(am["to_papers"]), mutate=mutate)
    json.dump(res, open(out, "w"), indent=1)
    say("wrote", out)
    return res


if __name__ == "__main__":
    args, kw = sm.options(sys.argv[1:])
    if args[0] == "plumbing":
        bg = Background(args[1])
        d = plumbing(bg, J=int(kw.get("J", 4)), N=int(kw.get("N", 24)), mutate=kw.get("mutate"))
        print(f"plumbing: rows of the collocation matrix against rows_of {d:.1e}")
        ok = d < 1e-8
        print("PASS" if ok else "FAIL: collocation rows and stored rows disagree")
        sys.exit(0 if ok else 1)
    if args[0] == "constraints":
        lam, d = constraints(Background(args[1]), int(kw.get("J", 6)), int(kw.get("N", 48)), float(kw.get("b", 0.01)),
                             complex(kw.get("guess", "0.007+0.539j")), kw.get("mutate"))
        print("lambda", lam)
        worst = 0.0
        for k, (r, src) in d.items():
            print(k, f"residual {r:.2e} against {src:.2e}")
            if k[0] != "mode":
                worst = max(worst, r / src)
        ok = worst < 0.1
        print("PASS" if ok else f"FAIL: the order 2 solution breaks the constraint rows (worst ratio {worst:.1e})")
        sys.exit(0 if ok else 1)
    if args[0] == "chain":
        run_chain(args[1], int(kw.get("J", 6)), int(kw.get("N", 96)), float(kw.get("b", 0.04)), kw["out"], procs=int(kw.get("procs", 2)),
                  guess=complex(kw.get("guess", "-0.0174+0.5374j")), mutate=kw.get("mutate"), ku=int(kw.get("ku", 36)),
                  tol=float(kw.get("tol", 1e-12)))
