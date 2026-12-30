#!/usr/bin/env python3
"""mode_scalar_cone.py: scalar-type rates of the echoing solution 1 on a grid that reaches past the light cone, D = 10 to 60 (#1335, notes/GROWTH_LINES.md).

The equations, unknowns and unused constraints are those of mode_scalar_grid.py. Two things differ.
(1) The grid runs from the centre to x = --xmax > 1, not to the light cone x = 1. Next to the cone the equations also have solutions like (1 - x)^s with s near 14 to 29 at D = 30 to 55
(s grows with D). They are not smooth at the cone, but a grid that ends there takes them for smooth ones and its rates drift. A polynomial over both sides of x = 1 cannot follow them.
(2) The background, the coefficients, the solve and the Arnoldi steps use --prec bits (python-flint, mpmath). Only the constraint check is float64.
The background comes from a state of hp whose shooting nodes are the grid's nodes up to x = --cut (hp/relayout.py), and beyond from its power series at the light cone
(proof/A_series_cone.md 2.2), --kc terms on the state's own times.

    mode_scalar_cone.py nodes [--Nx= --beta= --xmax= --cut=]     the grid's nodes up to --cut, for `hp/relayout.py STATE OUT --nodes ... --kfreeze none --tol 1e-26 --it_max 6`
    mode_scalar_cone.py check STATE [options --mutate=coupling|norm|cone]     the series against the state at the last node, and the known rate 1 (l = 1, the solution moved sideways)
    mode_scalar_cone.py rates L STATE --shifts='-0.1;-0.35+0.3j' [options --csv=FILE]     the rates nearest the shifts that satisfy the unused constraints; w in a shift is omega
Options and defaults: --Nx=22 --M=10 --beta=3 --xmax=1.4 --cut=0.75 --prec=192 --kc=110 --krylov=110 --threads=1 --parity=even. An even-class rate at Im + omega is the odd-class rate at Im,
so one class holds every mode. Mutations (exit 1): coupling and norm as in mode_scalar_grid.py, cone turns a sign in the series.
Its --mutate=gauge changes no rate here and is not a control. Peak memory about 1.9 GB at (22, 10), 3.4 GB at (26, 12)."""
import json
import os
import sys
import time

import flint
import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
CONTROL = "--mutate=cone" in sys.argv
if CONTROL: sys.argv.remove("--mutate=cone")
import mode_scalar_grid as g  # noqa: E402

ms, kw, say = g.ms, g.kw, g.say
NX, HARM, BETA, XMAX, CUT = int(kw.get("Nx", 22)), int(kw.get("M", 10)), float(kw.get("beta", 3)), float(kw.get("xmax", 1.4)), float(kw.get("cut", 0.75))
PREC, KC, KRYLOV, PARITY = int(kw.get("prec", 192)), int(kw.get("kc", 110)), int(kw.get("krylov", 110)), kw.get("parity", "even")
arb, acb = flint.arb, flint.acb
TOL_KNOWN, TOL_SERIES = 1e-3, 1e-12
HEADER = "D,omega,l,class,Nx,M,beta,xmax,cut,prec,re,im,constraint,ritz,shift,seconds"


def xgrid(Nx, beta):
    nd = g.Nodes(Nx, beta); x = [float(v) for v in nd.x]; x[0] = 1.0; return [v * XMAX for v in x]


class NodesMP:
    def __init__(s, x, beta):
        N = len(x); s.N = N; s.beta = beta; X = [mp.mpf(v) for v in x]; b = mp.mpf(beta); S = [v * v for v in X]; z = [v / (v + b) for v in S]; sc = 4 * (1 + b)
        w = []
        for i in range(N):
            d = mp.mpf(1)
            for j in range(N):
                if j != i: d *= sc * (z[i] - z[j])
            w.append(1 / d)
        D = np.empty((N, N), object)
        for i in range(N):
            t = mp.mpf(0)
            for j in range(N):
                if j != i: D[i, j] = (w[j] / w[i]) / (z[i] - z[j]); t -= D[i, j]
            D[i, i] = t
        f = np.array([(1 - v) ** 2 / b for v in z], object)
        s.x = np.array(X, object); s.s = np.array(S, object); s.Ds = f[:, None] * D; s.Th = s.s[:, None] * s.Ds
        e = np.array([w[i] / (0 - z[i]) for i in range(N)], object); s.e0 = e / e.sum()


def linsolve_real(A, B):
    n = A.shape[0]; M = flint.arb_mat(n, n, [arb(v) for v in A.ravel()]); R = flint.arb_mat(n, 1, [arb(v) for v in B]); X = M.solve(R, algorithm="approx")
    return np.array([mp.mpf(X[i, 0].mid().str(int(PREC * 0.3103) + 3, radius=False)) for i in range(n)], object)


def cone_series(m0, a0, n, Dm, K):
    """p, m, a, c = sum_k (.)_k u^k, u = 1 - x, from m and a on the cone (proof/A_series_cone.md 2.2), on the state's own times: Dm is omega d/dtheta there"""
    Z = np.array([mp.mpf(0)] * len(m0), object); one = Z + 1; dt = lambda f: Dm @ f
    p, m, a, c = [], [m0], [a0], [one]; a2, G, w1, S2, e, q, r = [], [], [], [], [], [], []   # a^2, (n-1)c(a^2-1), a^2 - 1, p^2 + m^2
    cv = lambda A, B, k: sum((A[i] * B[k - i] for i in range(k + 1)), Z)
    for k in range(K + 1):
        a2.append(cv(a, a, k)); w1.append(a2[k] - (one if k == 0 else Z)); G.append((n - 1) * cv(c, w1, k)); c.append((k * c[k] - G[k]) / (k + 1))
        e.append(c[k + 1] + (one if k == 0 else Z)); q.append(e[k] - (e[k - 1] if k else Z)); y = c[k] + (one if k == 0 else Z) - (one if k == 1 else Z); r.append(y - (c[k - 1] + (one if k == 1 else Z) - (one if k == 2 else Z) if k else Z))
        R = n / 2 * m[k] + (dt(p[k - 1]) if k else Z) - sum((q[k - j] * j * p[j] for j in range(1, k)), Z) + sum(((G[i] - c[i]) * p[k - i] for i in range(1, k + 1)), Z) + n / 2 * sum((c[i] * (p[k - i] + m[k - i]) for i in range(1, k + 1)), Z)
        p.append(linsolve_real(Dm + np.diag((k + 1) * (1 - G[0]) - n / 2) * 1, R)); S2.append(cv(p, p, k) + cv(m, m, k)); H = cv(a, S2, k) + (n - 1) * (a[k] - cv(a, a2, k)); a.append((2 * k * a[k] - H) / (2 * (k + 1)))
        T = (-1 if CONTROL else 1) * dt(m[k]) - (dt(m[k - 1]) if k else Z) - sum((r[k - j] * (j + 1) * m[j + 1] for j in range(k)), Z) + cv(G, m, k) - cv(c, m, k) + n / 2 * sum((c[i] * (p[k - i] + m[k - i]) for i in range(k + 1)), Z); m.append(T / (2 * (k + 1)))
    return p, m[:K + 1], a[:K + 1], c[:K + 1]


class BgMP:
    def __init__(s, path, nd, x):
        d = np.load(path); meta = json.loads(str(d["meta"])); z = [mp.fsum(mp.mpf(float(v)) for v in q) for q in zip(*[d[k] for k in ("zh", "zl", "z2", "z3") if k in d])]; s.D = meta["D"]; n = mp.mpf(s.D) - 2; H = meta["M"]; K = len(meta["nodes"])
        last = max(float(v) for v in meta["nodes"]); inner = [v for v in x if v <= last]; assert sorted(inner) == [float(v) for v in meta["nodes"]], "the state is not on this grid"
        s.nd = nd; s.n = n; s.Nt = Nt = 2 * H; s.w = w = 2 * mp.pi / z[-1]; s.F = meta.get("F"); s.match = [0.0]
        full = lambda o, odd: np.array(z[o:o + H] + [(-v if odd else v) for v in z[o:o + H]], object)
        Nx = nd.N; p = np.empty((Nx, Nt), object); m, a, c = p.copy(), p.copy(), p.copy(); order = {v: i for i, v in enumerate(sorted(inner))}
        for i, v in enumerate(x):
            if v == 1.0 or v > last: continue
            o = 2 * H + 4 * H * order[v]; p[i], m[i], a[i], c[i] = full(o, 1), full(o + H, 1), full(o + 2 * H, 0), full(o + 3 * H, 0)
        o = 2 * H + 4 * H * K; mc, ac = full(o, 1), full(o + H, 0); at1 = x[0] == 1.0
        if at1: m[0], a[0] = mc, ac; c[0] = np.array([mp.mpf(1)] * Nt, object)
        Dm = np.empty((Nt, Nt), object)
        for j in range(Nt):
            for k in range(Nt): Dm[j, k] = mp.mpf(0) if j == k else w * (-1) ** (j - k) * mp.cot((j - k) * mp.pi / Nt) / 2
        s.Dt = Dm; dt = lambda f: f @ Dm.T; I = np.diag(np.array([mp.mpf(1)] * Nt, object)); I[I == 0] = mp.mpf(0)
        far = [i for i, v in enumerate(x) if v > last and v != 1.0]
        if far:
            P, Mk, Ak, Ck = cone_series(mc, ac, n, Dm, KC); s.tail = 0.0
            for i in far + [order_i for order_i, v in enumerate(x) if v == last]:
                u = 1 - nd.x[i]; val = []
                for T in (P, Mk, Ak, Ck):
                    f = T[-1]
                    for q in T[-2::-1]: f = f * u + q
                    val.append(f)
                if x[i] == last: s.match = [float(max(abs(z) for z in (g_ - h_))) for g_, h_ in zip(val, (p[i], m[i], a[i], c[i]))]; s.tail = float(max(abs(z) for z in P[-1] * u ** (len(P) - 1)))
                else: p[i], m[i], a[i], c[i] = val
            say(f"  cone series: {len(far)} points beyond x = {last:.3f} to {x[0]:.3f}; against the state there p m a c {' '.join(f'{z:.1e}' for z in s.match)}, last term {s.tail:.1e}")
        if at1:
            A2 = a[0] * a[0]; cx1 = (n - 1) * (A2 - 1); p[0] = linsolve_real(Dm - np.diag(cx1 - 1 + n / 2) * 1, n / 2 * m[0]); Q0 = p[0] ** 2 + m[0] ** 2 + (n - 1) * (1 - A2); ax0 = a[0] * Q0 / 2
            cxx1 = (n - 1) * (cx1 * (A2 - 1) + 2 * a[0] * ax0 - (A2 - 1)); mx1 = (-(Dm @ m[0]) - cx1 * m[0] + m[0] - n / 2 * (p[0] + m[0])) / 2
            q0 = linsolve_real(Dm + np.diag(2 - 2 * cx1 - n / 2) * 1, cxx1 * p[0] - cx1 * p[0] + p[0] + n / 2 * (cx1 * (p[0] + m[0]) + mx1 - p[0] - m[0]))
        x_ = nd.x[:, None]; cx = c * (n - 1) * (a * a - 1) / x_; pc = n * c * (p + m) / (2 * x_); num = -dt(p) + cx * p - c * p / x_ + pc; px = np.empty_like(p); px[:] = [q0] + list(num[1:] / (x_ - c)[1:]) if at1 else num / (x_ - c)
        mx = (-dt(m) - cx * m + c * m / x_ - pc) / (x_ + c); Q = (p * p + m * m) + (n - 1) * (1 - a * a); ax = a * Q / (2 * x_); Qx = 2 * p * px + 2 * m * mx - 2 * (n - 1) * a * ax
        axx = ax * Q / (2 * x_) + a * Qx / (2 * x_) - a * Q / (2 * x_ * x_); cxx = (n - 1) * (cx * (a * a - 1) / x_ + c * 2 * a * ax / x_ - c * (a * a - 1) / (x_ * x_)); G = mp.mpf(1) if g.mutate == "norm" else mp.sqrt(2 * n); v = {}
        for nm, f, f1, f2 in (("al", c * a, cx * a + c * ax, cxx * a + 2 * cx * ax + c * axx), ("a", a, ax, axx)):
            f10 = dt(f) + x_ * f1; v[f"{nm}_00"] = f; v[f"{nm}_01"] = f1; v[f"{nm}_02"] = f2; v[f"{nm}_10"] = f10; v[f"{nm}_20"] = dt(f10) + x_ * (dt(f1) + f1 + x_ * f2) + f10; v[f"{nm}_11"] = dt(f1) + x_ * f2 + f1
        pt = G * c * (p - m) / (2 * x_); pr = G * (p + m) / (2 * x_); ptx = G * (cx * (p - m) / (2 * x_) + c * (px - mx) / (2 * x_) - c * (p - m) / (2 * x_ * x_)); prx = G * ((px + mx) / (2 * x_) - (p + m) / (2 * x_ * x_))
        v["ph_10"], v["ph_01"] = pt, pr; v["ph_20"] = dt(pt) + x_ * ptx + pt; v["ph_11"] = dt(pr) + x_ * prx + pr; v["ph_11b"] = ptx; v["ph_02"] = prx; s.v = v


_F = {}
def evalmp(ex, B, q, L):
    sp = ms.load_eqs()["sp"]; k = str(ex)
    if k not in _F: syms = sorted(ex.free_symbols, key=str); _F[k] = (syms, sp.lambdify(syms, ex, modules="mpmath", cse=True))
    syms, f = _F[k]; Z = np.array([[mp.mpf(0)] * B.Nt] * B.nd.N, object); val = {"r": B.nd.x[:, None] + Z, "q": q, "L": L, "kappa": mp.mpf(1)}
    return f(*[val[str(z)] if str(z) in val else B.v.get(str(z), Z) for z in syms]) + Z


toa = np.frompyfunc(lambda v: acb(v), 1, 1)


class SysMP:
    def __init__(s, B, l, M, par, s_extra=0.0):
        s.B, s.l, s.nd, s.Nx, s.s_extra = B, l, B.nd, B.nd.N, s_extra; s.q = B.n - 1; s.L = l * (l + s.q); mA, mB = ms.mt.grid(M, par), ms.mt.grid(M, "even" if par == "odd" else "odd")
        s.mset = {"H1": mA, "H2": mA, "K": mA, "chi": mB, "A": mA, "B": mB}; s.pF = {"H1": l + 1, "H2": l, "K": l, "chi": l}; s.cols = {}; o = 0
        for f in g.FIELDS: s.cols[f] = (o, o + len(s.mset[f]) * s.Nx); o += len(s.mset[f]) * s.Nx
        s.N = o; Nt = B.Nt; s.ds = np.arange(-2 * M - 1, 2 * M + 2); s.E = np.empty((Nt, len(s.ds)), object)
        for j in range(Nt):
            for i, d in enumerate(s.ds): s.E[j, i] = acb(mp.expjpi(-2 * mp.mpf(int(d) * j) / Nt) / Nt)
        Th = toa(B.nd.Th); I = np.array([[acb(int(i == j)) for j in range(s.Nx)] for i in range(s.Nx)], object); s.Thp = [I]
        for _ in range(4): s.Thp.append(Th @ s.Thp[-1])

    def eq(s, name, cls, al):
        mr = s.mset[cls]; Nr, Nx = len(mr), s.Nx; out = {}; w = acb(s.B.w)
        for fld, a_, b_, ex in ms.equation_terms(name, s.s_extra):
            if g.mutate == "coupling" and fld == "chi" and name != "W": continue
            C = toa(evalmp(ex, s.B, s.q, s.L)) @ s.E; mc = s.mset[fld]; Nc = len(mc); d = mr[:, None] - mc[None, :]; ok = np.abs(d) < s.B.Nt // 2; gi = d - s.ds[0]
            xp = toa(s.nd.x ** int(s.pF[fld] - b_ - al)); T = C.T[gi] * xp[None, None, :]; T[~ok] = acb(0); one = np.array([acb(1)] * Nc, object); poly = {0: {0: one}}; p = s.pF[fld]
            for _ in range(b_):
                new = {}
                for k, dd in poly.items():
                    for r_, v in dd.items(): new.setdefault(k, {}); new[k][r_] = new[k].get(r_, 0) + v * p; new[k][r_ + 1] = new[k].get(r_ + 1, 0) + 2 * v
                poly = new; p -= 1
            wt = b_; imc = np.array([acb(0, 1) * w * int(m) for m in mc], object)
            for _ in range(a_):
                new = {}
                for k, dd in poly.items():
                    for r_, v in dd.items():
                        new.setdefault(k + 1, {}); new[k + 1][r_] = new[k + 1].get(r_, 0) + v; new.setdefault(k, {}); new[k][r_] = new[k].get(r_, 0) + v * (imc + (p + wt)); new[k][r_ + 1] = new[k].get(r_ + 1, 0) + 2 * v
                poly = new; wt += 1
            o0, o1 = s.cols[fld]
            for k, dd in poly.items():
                if k not in out: out[k] = np.full((Nr * Nx, s.N), acb(0), object)
                for r_, v in dd.items():
                    if all(z == 0 for z in v): continue
                    T2 = T * v[None, :, None]; out[k][:, o0:o1] += (T2[:, :, :, None] * s.Thp[r_][None, None, :, :]).transpose(0, 2, 1, 3).reshape(Nr * Nx, Nc * Nx)
        return out

    def g0(s):
        Q = ms.load_eqs(); sp = Q["sp"]; r = sp.Symbol("r", positive=True); G = {}
        for fld, a_, b_, ex in ms.equation_terms("rth", s.s_extra):
            if a_: continue
            qs = sp.Symbol("qq", positive=True); fl = {z: (1 if str(z) in ("al_00", "a_00", "kappa") else qs if str(z) == "q" else 0) for z in ex.free_symbols if str(z) != "r"}
            e = sp.expand(ex.subs(fl)); cm1 = sp.limit(e * r, r, 0); c0 = sp.limit(e - cm1 / r, r, 0) if b_ else 0; t = sp.sympify(cm1 + c0 * s.pF[fld]); G[fld] = G.get(fld, mp.mpf(0)) + mp.mpf(sp.N(t.subs(qs, sp.Float(mp.nstr(s.q, 45), 45)), 45)._mpf_ if t != 0 else 0)
        return G

    def pencil(s):
        P = {0: [], 1: [], 2: []}; o0, o1 = s.cols["chi"]; Nx = s.Nx
        for name, cls, al in (("rth", "A", s.l + 1), ("tth", "A", s.l), ("tr", "A", s.l - 1), ("W", "B", s.l)):
            bl = s.eq(name, cls, al); mr = s.mset[cls]; Z = np.full((len(mr) * Nx, s.N), acb(0), object)
            if name == "rth":
                G = s.g0(); e0 = toa(s.nd.e0); xp = toa(s.nd.x ** int(s.l - 1 - al)); bl.setdefault(0, Z.copy())
                for f in ("H2", "K", "H1"):
                    o = s.cols[f][0]; gg = acb(G.get(f, mp.mpf(0)))
                    for mi in range(len(mr)): bl[0][mi * Nx:(mi + 1) * Nx, o + mi * Nx:o + (mi + 1) * Nx] -= (gg * xp)[:, None] * e0[None, :]
            for k in range(3): P[k].append(bl.get(k, Z) if k < 2 else bl.get(k, Z)[:, o0:o1])
        return [np.vstack(P[k]) for k in range(3)]


def mid(A): return A.mid()


def arnoldi(S, A, sg, m, want=24):
    """eigenvalues of the companion form nearest sg: Arnoldi on X = (G - sg B)^-1 B, every step in PREC bits (X is far from normal: entries to 1e16). Returns [(lam, vector as complex128, relative Ritz residual)]"""
    N = S.N; o0, o1 = S.cols["chi"]; nz = o1 - o0; n = N + nz; s_ = acb(complex(sg)); Pm = A[0] + s_ * A[1]; Pm[:, o0:o1] += s_ * s_ * A[2]; R = -A[1].copy(); R[:, o0:o1] -= s_ * A[2]; R = np.hstack([R, -A[2]])
    mag = np.array([max(abs(complex(z)) for z in row) for row in Pm]); sc = np.array([acb(2.0 ** -np.round(np.log2(m_))) for m_ in mag], object); Pm = Pm * sc[:, None]; R = R * sc[:, None]
    W = mid(flint.acb_mat(N, N, list(Pm.ravel())).solve(flint.acb_mat(N, n, list(R.ravel())), algorithm="approx")); del Pm, R
    def op(v):
        w = mid(W * v); return flint.acb_mat(n, 1, [w[i, 0] for i in range(N)] + [(s_ * w[o0 + i, 0] + v[o0 + i, 0]).mid() for i in range(nz)])
    rng = np.random.default_rng(1); v = flint.acb_mat(n, 1, [acb(float(z)) for z in rng.normal(size=n)]); nrm = lambda u: sum((abs(u[i, 0]) ** 2 for i in range(n)), arb(0)).sqrt().mid()
    v = mid(v * (1 / acb(nrm(v)))); Q = [v]; H = [[acb(0)] * m for _ in range(m + 1)]
    for k in range(m):
        w = op(Q[k])
        for _ in range(2):
            QH = flint.acb_mat(len(Q), n, [z.conjugate() for q in Q for z in q.entries()]); c = mid(QH * w); QT = flint.acb_mat(len(Q), n, [z for q in Q for z in q.entries()]).transpose(); w = mid(w - QT * c)
            for i in range(len(Q)): H[i][k] = (H[i][k] + c[i, 0]).mid()
        h = nrm(w); H[k + 1][k] = acb(h); Q.append(mid(w * (1 / acb(h))))
    E, V = flint.acb_mat(m, m, [z for r in H[:m] for z in r]).eig(right=True, algorithm="approx"); out = []
    idx = sorted(range(m), key=lambda i: -abs(complex(E[i])))[:want]; QT = flint.acb_mat(m, n, [z for q in Q[:m] for z in q.entries()]).transpose(); Y = flint.acb_mat(m, len(idx), [V[i, j].mid() for i in range(m) for j in idx]); Z = mid(QT * Y); hl = abs(complex(H[m][m - 1]))
    for a, j in enumerate(idx):
        z = np.array([complex(Z[i, a]) for i in range(N)]); y = np.array([complex(V[i, j]) for i in range(m)]); res = hl * abs(y[-1]) / np.linalg.norm(y) / abs(complex(E[j])); out.append((complex(s_ + 1 / E[j].mid()), z, res))
    return out


def on_state(x, path):
    """x with each node up to --cut replaced by the state's own node: cos and sqrt differ in the last bit between machines"""
    own = [float(v) for v in json.loads(str(np.load(path)["meta"]))["nodes"]]; out = list(x)
    for v in own:
        i = min(range(len(x)), key=lambda k: abs(x[k] - v))
        if abs(x[i] - v) > 1e-14: sys.exit(f"the state's node {v} is not on the grid --Nx={NX} --beta={BETA:g} --xmax={XMAX:g} --cut={CUT:g}")
        out[i] = v
    return out


def background(path):
    mp.mp.prec = PREC; flint.ctx.prec = PREC; flint.ctx.threads = int(kw.get("threads", 1)); t = time.time()
    x = on_state(xgrid(NX, BETA), path); nd = NodesMP(x, BETA); B = BgMP(path, nd, x)
    say(f"D {B.D}: |F| of the state {B.F:.1e}, background in {time.time() - t:.0f} s")
    return B


class Plain: pass


def float_copy(B):
    """the background as float64 arrays with the names GSys reads, for the unused constraints"""
    n6, b6 = Plain(), Plain(); n6.N = B.nd.N
    for k in ("x", "s", "Ds", "Th", "e0"): setattr(n6, k, getattr(B.nd, k).astype(float))
    b6.nd, b6.Nt, b6.n, b6.D, b6.w, b6.bg_w, b6.flat = n6, B.Nt, float(B.n), B.D, float(B.w), float(B.w), False; b6.v = {k: v.astype(float) for k, v in B.v.items()}
    return b6


def rates(B, l, shifts):
    """[(lam, constraint residual, Ritz residual, shift, seconds)] of the eigenvalues nearest each shift"""
    t = time.time(); w = float(B.w); extra = (0.0 if g.mutate == "gauge" else 1.0) if l == 1 else 0.0
    S = SysMP(B, l, HARM, PARITY, extra); A = S.pencil(); S6 = g.GSys(float_copy(B), l, HARM, PARITY, s_extra=extra); U = g.unused_blocks(S6); out = []
    say(f"  l {l}, class {PARITY}: {S.N} unknowns, matrices in {time.time() - t:.0f} s")
    for sh in shifts:
        for lam, vec, res in arnoldi(S, A, complex(eval(sh, {"w": w, "j": 1j})), KRYLOV):
            if lam.real < -1.8 * max(l, 1) or abs(lam.imag) > w + 0.05 or res > 1e-6: continue
            out.append((lam, max(g.constraint_residuals(S6, U, lam, vec).values()), res, sh, time.time() - t))
    return out


def distinct(rows):
    u = []
    for r in sorted(rows, key=lambda q: -q[0].real):
        if r[1] < g.TOL_CONSTRAINT and all(abs(r[0] - q) > 1e-6 for q in u): u.append(r[0])
    return u


def check(path):
    B = background(path); far = max(B.match); rows = rates(B, 1, ["1.02"]); lam, c = min(rows, key=lambda r: abs(r[0] - 1))[:2]; bad = 0
    for ok, text in ((far < TOL_SERIES, f"the cone's series against the state at its last node: {far:.1e} (bar {TOL_SERIES:g})"),
                     (abs(lam - 1) < TOL_KNOWN and c < g.TOL_CONSTRAINT, f"known rate 1 (l = 1): {lam.real:+.7f} {lam.imag:+.1e}i (bar {TOL_KNOWN:g}), its unused constraints {c:.1e} (bar {g.TOL_CONSTRAINT:g})")):
        bad += not ok; say(f"  [{'ok' if ok else 'FAIL'}] {text}")
    say("PASS" if not bad else "FAIL"); return int(bad > 0)


def run(l, path):
    B = background(path); rows = rates(B, l, kw["shifts"].split(";"))
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a", newline="") as h:
            if new: h.write(HEADER + "\n")
            for lam, c, res, sh, sec in rows: h.write(f"{B.D},{float(B.w):.10f},{l},{PARITY},{NX},{HARM},{BETA:g},{XMAX:g},{CUT:g},{PREC},{lam.real:.10f},{lam.imag:.10f},{c:.1e},{res:.0e},{sh},{sec:.0f}\n")
    say("  " + "; ".join(f"{z.real:+.7f}{z.imag:+.7f}i" for z in distinct(rows)[:8])); return 0


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "nodes": print(",".join(repr(v) for v in sorted(xgrid(NX, BETA)) if v < 1.0 and v <= CUT)); sys.exit(0)
    if a[0] == "check": sys.exit(check(a[1]))
    if a[0] == "rates": sys.exit(run(int(a[1]), a[2]))
    sys.exit(__doc__)
