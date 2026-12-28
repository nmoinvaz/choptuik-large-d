#!/usr/bin/env python3
"""mode_scalar_grid.py: scalar-type modes of the echoing solution 1 on a grid in x, D = 4 to 10 (#1335, proof/A_all_modes_scalar_grid.md).

The same equations as mode_scalar.py (Regge-Wheeler gauge, H1, H2, K, chi; E_r,theta, E_t,theta, E_t,r and the field equation are solved, the Hamiltonian constraint, E_rr, the trace of E_theta,theta and E_r,theta at its lowest
power are checks on every eigenvector), taken from the sympy module by evaluation (mode_scalar.equation_terms). The background is not a series in x^2: it is sampled at the nodes s_i = x_i^2 (Chebyshev-Radau nodes, the last
one the light cone x = 1, drawn towards s = 0 by z = s / (s + beta) when --beta > 0) from a stored state of dss.py (multiple shooting; its time coordinate has the light cone at x = 1, not the c(tau, 0) = 1 of conv.py: the
equations hold for any diagonal metric with r the area radius), and every unknown is a polynomial in z of degree Nx - 1:
    K, H2, chi = x^l f(s),   H1 = x^(l+1) f(s),   each times e^(lam tau) and the harmonics of omega tau of one parity class (chi in the other class, as in mode_scalar.py).
Each equation is evaluated at the nodes and divided by the lowest power of x it can carry. E_r,theta has the lowest power x^(l-1), whose coefficient (l + q - 1)/2 (H2(0) - K(0)) is subtracted exactly (as the series solver does by
dropping its first row); the same relation is a check. No condition is set at x = 1: the characteristic speed x - c vanishes there and the polynomial that satisfies the equations at x = 1 is the regular solution.
The background's x-derivatives come from the field equations themselves (a_x, c_x, p_x, m_x of dss.py and their derivatives; at the nodes x > the last shooting node from the light-cone series), not from differentiating the nodal
values (--spectral does that: it costs two to five orders of magnitude in the eigenvalues). The field of dss.py is normalized by G = 2 n (d phi d phi - g (d phi)^2 / 2), n = D - 2, so R_ab = 2 n d_a phi d_b phi; the mode
equations use R_ab = kappa d_a phi d_b phi, kappa = 1, hence phi = sqrt(2 n) phi_dss.

    mode_scalar_grid.py flat [--M= --Nx= --beta= --mutate=angular]               flat background: the rates -l - k of the test field and of the wave, each class, at the sizes of FLAT_CASES
    mode_scalar_grid.py bgcheck STATE --Nx= [--beta= --spectral --mutate=norm]   the background equations (tt, tr, rr, fibre, field, th th) on the nodes, relative to the sum of their terms
    mode_scalar_grid.py cond [--csv=data/mode_scalar_grid_cond.csv]              the condition number of the flat background's eigenvalue problem, D = 6 to 66, Nx = 4 to 12
    mode_scalar_grid.py deltacheck STATE...                                      the period of each state against hp/data/solutions_all_D.csv
    mode_scalar_grid.py merge --grid=RAW.csv,RAW3.csv --series=A.csv,B.csv --csv=data/mode_scalar_grid.csv   the table of the note: the rows of `modes` and of mode_scalar.py `modes` (D = 67.74217, 60.0056, 55)
    mode_scalar_grid.py translation STATE --Nx= --M= [--beta= --tol= --mutate=coupling|gauge|norm]   l = 1: the closed form of the translation in every equation, and the eigenvector nearest to it at (Nx, M), (Nx - 2, M), (Nx, M - 4)
    mode_scalar_grid.py modes L STATE --Nx= --M= [--beta= --dNx= --dM= --shifts='a;b+cj' --nev= --parity= --stab= --csv=]   the physical eigenvalues of each class at (Nx, M) and the variants (Nx - dNx, M), (Nx, M - dM);
        those that both variants reproduce within --stab are `stable` and go to the CSV (rows: D, Delta, l, class, rank, lam, kappa Delta = Re lam Delta, sizes, the changes, the largest constraint residual)
Mutations (exit 1): norm puts phi = phi_dss (kappa phi0^2 wrong by 2 n), coupling drops kappa d(delta phi) d phi0 from every equation but the field equation, gauge uses H0 = H2 + (q - 1) K at l = 1, angular puts L = l^2 (flat).
--herm=K replaces the rows of the nodes 0..K by the Taylor conditions of orders 0..K at the light cone (exact derivatives of the background from dss.py's series there); it did not help (proof/A_all_modes_scalar_grid.md) and is 0.
States: dss.py / dss_colloc.py files (zh, meta). Float64 only; no 80-bit longdouble."""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import mode_scalar as ms  # noqa: E402  (removes --mutate= from argv)

mutate = ms.mutate
kw = ms.kw
say = ms.say
TOL_CONSTRAINT = 3e-3


# ------------------------------------------------------------------------------------------------ 1. nodes and operators
def radau(N):
    """N Chebyshev-Radau nodes s_i in (0, 1], s_0 = 1 (the light cone), descending"""
    j = np.arange(N); return (1 + np.cos(2 * np.pi * j / (2 * N - 1))) / 2


class Nodes:
    """nodes s, x = sqrt(s), the differentiation matrix Ds = d/ds of the interpolating polynomial, Th = s d/ds, and e0 (value at s = 0 from the nodal values). With beta > 0 the unknowns are polynomials in
    z = s / (s + beta) on [0, 1 / (1 + beta)] (Chebyshev-Radau nodes in z, s = beta z / (1 - z)): the same functions, analytic at s = 0 and at the light cone s = 1, with the nodes drawn towards s = 0 where the background
    of the low dimensions has its singularities near the real axis"""

    def __init__(s, N, beta=0.0):
        s.N = N; s.beta = beta; zeta = radau(N)
        z1 = 1 / (1 + beta) if beta > 0 else 1.0; z = zeta * z1; s.z = z
        s.s = beta * z / (1 - z) if beta > 0 else z; s.x = np.sqrt(s.s)
        d = 4 / z1 * (z[:, None] - z[None, :]) + np.eye(N); w = 1 / np.prod(d, axis=1); s.w = w
        Dz = (w[None, :] / w[:, None]) / (z[:, None] - z[None, :] + np.eye(N)); Dz[np.diag_indices(N)] = 0; Dz[np.diag_indices(N)] = -Dz.sum(1)
        s.Ds = (((1 - z) ** 2 / beta)[:, None] * Dz) if beta > 0 else Dz; s.Th = s.s[:, None] * s.Ds
        e = w / (0 - z); s.e0 = e / e.sum()


# ------------------------------------------------------------------------------------------------ 2. the background on the nodes
class BgG:
    """alpha, a, phi0_t, phi0_r (kappa = 1) on the nodes (Nx) and the Nt points of one period, and every symbol f_ab of the coefficient expressions of mode_scalar.py, with the factors e^tau removed (mode_scalar.Back.syms)"""

    def __init__(s, nodes, flat=False, n=None, w=1.0, Nt=16, path=None):
        s.nd = nodes; s.flat = flat; Nx = nodes.N; s.w = w; s.n = n; s.Nt = Nt
        if flat:
            one = np.ones((Nx, Nt)); zero = np.zeros((Nx, Nt)); s.a, s.c, s.al = one, one, one; s.pt, s.pr = zero, zero; s.D = n + 2; s.bg_w = w
        else:
            s.load(path)
        s.make_syms()

    def load(s, path):
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
        from dss_colloc import load_state, solvers
        zh, meta = load_state(path); sm, _ = solvers(meta); s.meta = meta; s.D = meta["D"]; s.n = s.D - 2.0
        p1, c0, states, mS, aS, om = sm.unpack_ms(zh[None, :]); s.bg_w = s.w = float(om[0]); nodes = sm.nodes; s.Nt = sm.N; s.sm, s.mS, s.aS, s.om = sm, mS, aS, om
        P, M, A, C = sm.centre_series(p1, c0, om); Ps, Ms, As, Cs = sm.ssh_series(mS, aS, om); out = []
        dPs = [(k + 1) * Ps[k + 1] for k in range(len(Ps) - 1)]; dMs = [(k + 1) * Ms[k + 1] for k in range(len(Ms) - 1)]; s.px_ser = {}
        for i, xi in enumerate(s.nd.x):
            if xi < nodes[0]: v = np.stack([sm.eval_series(S, xi) for S in (P, M, A, C)])
            elif xi > nodes[-1]:
                v = np.stack([sm.eval_series(S, 1 - xi) for S in (Ps, Ms, As, Cs)]); s.px_ser[i] = (-sm.eval_series(dPs, 1 - xi)[0], -sm.eval_series(dMs, 1 - xi)[0])
            else:
                k = max(i_ for i_ in range(len(nodes)) if nodes[i_] <= xi); v = sm.seg(states[k], nodes[k], xi, om) if xi > nodes[k] else states[k]
            out.append(v[:, 0, :])
        v = np.array(out); p, m, a, c = v[:, 0], v[:, 1], v[:, 2], v[:, 3]; x = s.nd.x[:, None]; s.p, s.m = p, m
        g = 1.0 if mutate == "norm" else np.sqrt(2 * s.n)
        s.a, s.c = a, c; s.al = a * c; s.pt = g * c * (p - m) / (2 * x); s.pr = g * (p + m) / (2 * x)


    # -- derivative operators on the nodes: tau by FFT, x by the nodes' polynomial in s = x^2
    def dtau(s, f):
        m = np.fft.fftfreq(s.Nt, 1 / s.Nt); F = np.fft.fft(f, axis=1) * (1j * m * s.w)
        if s.Nt % 2 == 0: F[:, s.Nt // 2] = 0
        return np.fft.ifft(F, axis=1).real

    def d_even(s, f, order=1):
        """d/dx or d^2/dx^2 of a function even in x (a polynomial in s)"""
        Ds, x, ss = s.nd.Ds, s.nd.x[:, None], s.nd.s[:, None]; f1 = Ds @ f
        return 2 * x * f1 if order == 1 else 2 * f1 + 4 * ss * (Ds @ f1)

    def xdx_even(s, f): return 2 * s.nd.s[:, None] * (s.nd.Ds @ f)

    def d_odd(s, g):
        """d/dx of an odd function g = x z"""
        z = g / s.nd.x[:, None]; return z + 2 * s.nd.s[:, None] * (s.nd.Ds @ z)

    def xdx_odd(s, g):
        z = g / s.nd.x[:, None]; return s.nd.x[:, None] * (z + 2 * s.nd.s[:, None] * (s.nd.Ds @ z))

    def make_syms(s):
        if s.flat or "spectral" in kw: return s.make_syms_spectral()
        n = s.n; x = s.nd.x[:, None]; p, m, a, c = s.p, s.m, s.a, s.c; g = 1.0 if mutate == "norm" else np.sqrt(2 * n)
        cx = c * (n - 1) * (a * a - 1) / x; pc = n * c * (p + m) / (2 * x)
        with np.errstate(divide="ignore", invalid="ignore"): px = (-s.dtau(p) + cx * p - c * p / x + pc) / (x - c); mx = (-s.dtau(m) - cx * m + c * m / x - pc) / (x + c)
        for i, (a_, b_) in s.px_ser.items(): px[i], mx[i] = a_, b_                       # at the nodes of the light cone's series: its own derivative
        Q = (p * p + m * m) + (n - 1) * (1 - a * a); ax = a * Q / (2 * x); Qx = 2 * p * px + 2 * m * mx - 2 * (n - 1) * a * ax
        axx = ax * Q / (2 * x) + a * Qx / (2 * x) - a * Q / (2 * x * x)
        cxx = (n - 1) * (cx * (a * a - 1) / x + c * 2 * a * ax / x - c * (a * a - 1) / (x * x))
        v = {}; dt = s.dtau
        for nm, f, f1, f2 in (("al", c * a, cx * a + c * ax, cxx * a + 2 * cx * ax + c * axx), ("a", a, ax, axx)):
            f10 = dt(f) + x * f1; v[f"{nm}_00"] = f; v[f"{nm}_01"] = f1; v[f"{nm}_02"] = f2; v[f"{nm}_10"] = f10
            v[f"{nm}_20"] = dt(f10) + x * (dt(f1) + f1 + x * f2) + f10; v[f"{nm}_11"] = dt(f1) + x * f2 + f1
        pt = g * c * (p - m) / (2 * x); pr = g * (p + m) / (2 * x)
        ptx = g * (cx * (p - m) / (2 * x) + c * (px - mx) / (2 * x) - c * (p - m) / (2 * x * x)); prx = g * ((px + mx) / (2 * x) - (p + m) / (2 * x * x))
        v["ph_10"], v["ph_01"] = pt, pr; v["ph_20"] = dt(pt) + x * ptx + pt; v["ph_11"] = dt(pr) + x * prx + pr; v["ph_11b"] = ptx; v["ph_02"] = prx
        s.v = v

    def make_syms_spectral(s):
        v = {}; x = s.nd.x[:, None]
        for nm, f in (("al", s.al), ("a", s.a)):
            f1 = s.d_even(f); f2 = s.d_even(f, 2); T = lambda g, w: s.dtau(g) + s.xdx_even(g) + w * g
            v[f"{nm}_00"] = f; v[f"{nm}_01"] = f1; v[f"{nm}_02"] = f2; v[f"{nm}_10"] = T(f, 0)
            v[f"{nm}_20"] = T(v[f"{nm}_10"], 1)
            v[f"{nm}_11"] = s.dtau(f1) + s.xdx_odd(f1) + f1
        pt, pr = s.pt, s.pr
        v["ph_10"], v["ph_01"] = pt, pr
        v["ph_20"] = s.dtau(pt) + s.xdx_even(pt) + pt; v["ph_11"] = s.dtau(pr) + s.xdx_odd(pr) + pr
        v["ph_11b"] = s.d_even(pt); v["ph_02"] = s.d_odd(pr)
        s.v = v


# ------------------------------------------------------------------------------------------------ 2b. Taylor series in u = 1 - x at the light cone (exact derivatives for the regularity rows)
class TS:
    """a Taylor series in u = 1 - x to order K with values on the Nt points of one period: an array (K + 1, Nt)"""
    __array_priority__ = 1000
    __array_ufunc__ = None
    K = 0

    def __init__(s, a): s.a = a

    @staticmethod
    def const(v, Nt): a = np.zeros((TS.K + 1, Nt)); a[0] = v; return TS(a)

    def _c(s, o): return o if isinstance(o, TS) else TS.const(o, s.a.shape[1])
    def __add__(s, o): return TS(s.a + s._c(o).a)
    __radd__ = __add__
    def __sub__(s, o): return TS(s.a - s._c(o).a)
    def __rsub__(s, o): return TS(s._c(o).a - s.a)
    def __neg__(s): return TS(-s.a)

    def __mul__(s, o):
        if not isinstance(o, TS): return TS(s.a * o)
        out = np.zeros_like(s.a)
        for k in range(TS.K + 1): out[k] = sum(s.a[j] * o.a[k - j] for j in range(k + 1))
        return TS(out)
    __rmul__ = __mul__

    def inv(s):
        a0 = s.a[0]; out = np.zeros_like(s.a); out[0] = 1 / a0
        for k in range(1, TS.K + 1): out[k] = -sum(s.a[j] * out[k - j] for j in range(1, k + 1)) / a0
        return TS(out)

    def __truediv__(s, o): return s * (o.inv() if isinstance(o, TS) else 1.0 / o)
    def __rtruediv__(s, o): return s.inv() * o

    def __pow__(s, k):
        assert isinstance(k, (int, np.integer)), k
        if k < 0: return s.inv() ** (-k)
        r = TS.const(1.0, s.a.shape[1])
        for _ in range(k): r = r * s
        return r

    def du(s):
        """d/du (the top order is lost: build with a larger K and keep the low orders)"""
        out = np.zeros_like(s.a); out[:-1] = s.a[1:] * np.arange(1, TS.K + 1)[:, None]; return TS(out)


def ssh_symbols(bg, K):
    """the symbols f_ab of BgG.make_syms (al, a, ph) and x as Taylor series in u at x = 1, order K, from the stored state's own series at the light cone (dss.py ssh_series). Returns {name: TS} and x"""
    sm = bg.sm; Kb = K + 4; TS.K = Kb; Nt = bg.Nt
    P, M, A, C = sm.ssh_series(bg.mS, bg.aS, bg.om); L = min(Kb + 1, len(P))
    mk = lambda S_: TS(np.array([S_[k][0] for k in range(Kb + 1)]))
    p, m, a, c = mk(P), mk(M), mk(A), mk(C)
    x = TS.const(0.0, Nt); x.a[0] = 1; x.a[1] = -1
    g = 1.0 if mutate == "norm" else np.sqrt(2 * bg.n)
    freq = np.fft.fftfreq(Nt, 1 / Nt) * (1j * bg.w)

    def dtau(f):
        F = np.fft.fft(f.a, axis=1) * freq[None, :]
        if Nt % 2 == 0: F[:, Nt // 2] = 0
        return TS(np.fft.ifft(F, axis=1).real)
    dx = lambda f: -f.du()
    T = lambda f, w: dtau(f) + x * dx(f) + f * w
    al = c * a; pt = (c * (p - m)) / (x * 2.0) * g; pr = (p + m) / (x * 2.0) * g; v = {}
    for nm, f in (("al", al), ("a", a)):
        f1 = dx(f); v[f"{nm}_00"] = f; v[f"{nm}_01"] = f1; v[f"{nm}_02"] = dx(f1); v[f"{nm}_10"] = T(f, 0); v[f"{nm}_20"] = T(v[f"{nm}_10"], 1); v[f"{nm}_11"] = T(f1, 1)
    v["ph_10"], v["ph_01"] = pt, pr; v["ph_20"] = T(pt, 1); v["ph_11"] = T(pr, 1); v["ph_11b"] = dx(pt); v["ph_02"] = dx(pr)
    TS.K = K
    for k_ in v: v[k_] = TS(v[k_].a[:K + 1])
    x = TS(x.a[:K + 1])
    return v, x


_FNTS = {}


def evalts(expr, tsv, x, q, L, Nt):
    """the sympy expression with Taylor-series arguments: a TS"""
    sp = ms.load_eqs()["sp"]; syms = sorted(expr.free_symbols, key=str); key = ("ts", str(expr))
    if key not in _FNTS: _FNTS[key] = (syms, sp.lambdify(syms, expr, modules=[{}, "math"], cse=True))
    syms, f = _FNTS[key]; vals = []
    for z in syms:
        n_ = str(z)
        if n_ == "r": vals.append(x)
        elif n_ == "q": vals.append(q)
        elif n_ == "L": vals.append(L)
        elif n_ == "kappa": vals.append(1.0)
        else: vals.append(tsv[n_] if n_ in tsv else TS.const(0.0, Nt))
    r = f(*vals)
    return r if isinstance(r, TS) else TS.const(r, Nt)


def bg_ts(bg, K):
    if getattr(bg, "_ts", None) is None or bg._ts[0] != K:
        if bg.flat:
            TS.K = K; Nt = bg.Nt; x = TS.const(0.0, Nt); x.a[0] = 1; x.a[1] = -1; v = {"al_00": TS.const(1.0, Nt), "a_00": TS.const(1.0, Nt)}; bg._ts = (K, v, x)
        else:
            v, x = ssh_symbols(bg, K); bg._ts = (K, v, x)
    return bg._ts[1], bg._ts[2]


def u_taylor_matrix(nd, K, maxr):
    """TT[r] (K + 1, Nx): the Taylor coefficients in u = 1 - x at u = 0 of (Theta^r f)(s), s = x^2 = (1 - u)^2, as a linear map of the nodal values f"""
    Nx = nd.N; Dk = [np.eye(Nx)]
    for _ in range(K): Dk.append(nd.Ds @ Dk[-1])
    from math import comb, factorial
    out = []; Thp = np.eye(Nx)
    for r in range(maxr + 1):
        g = np.array([Dk[j][0, :] @ Thp / factorial(j) for j in range(K + 1)])        # (K + 1, Nx): coefficients of (s - 1)^j
        TT = np.zeros((K + 1, Nx))
        for k in range(K + 1):
            for j in range(k + 1): TT[k] += g[j] * (-2.0) ** j * comb(j, k - j) * (-0.5) ** (k - j)
        out.append(TT); Thp = nd.Th @ Thp
    return out


# ------------------------------------------------------------------------------------------------ 3. evaluating the sympy coefficient expressions on the nodes
_FN = {}


def evalarr(expr, bg, q, L):
    """the sympy expression (symbols r, q, L, kappa, f_ab) on the nodes: an (Nx, Nt) array"""
    sp = ms.load_eqs()["sp"]; syms = sorted(expr.free_symbols, key=str); key = str(expr)
    if key not in _FN: _FN[key] = (syms, sp.lambdify(syms, expr, modules="numpy", cse=True))
    syms, f = _FN[key]; shape = (bg.nd.N, bg.Nt); vals = []
    for z in syms:
        n_ = str(z)
        if n_ == "r": vals.append(bg.nd.x[:, None] * np.ones(shape))
        elif n_ == "q": vals.append(q)
        elif n_ == "L": vals.append(L)
        elif n_ == "kappa": vals.append(1.0)
        else: vals.append(bg.v[n_] if n_ in bg.v else np.zeros(shape))
    r = f(*vals)
    return np.asarray(r, complex) * np.ones(shape) if np.ndim(r) < 2 else np.asarray(r)


# ------------------------------------------------------------------------------------------------ 4. the background check
def bgcheck(path, Nx):
    """every background equation of mode_scalar.background_exprs on the nodes: |residual| / (sum of the sizes of its terms), the largest over nodes (x_i >= 0.1) and the Nt points"""
    sp = ms.load_eqs()["sp"]; nd = Nodes(Nx, float(kw.get("beta", 0))); bg = BgG(nd, path=path); q = bg.n - 1; be = ms.background_exprs(); bad = 0
    for k, ex in be.items():
        r = evalarr(ex, bg, q, 0.0); ex2 = sp.expand(ex); terms = sp.Add.make_args(ex2)
        size = sum(np.abs(evalarr(t, bg, q, 0.0)) for t in terms); sel = nd.x >= 0.1
        rel = np.abs(r)[sel] / np.maximum(size[sel], 1e-300); worst = rel.max(); ok = worst < 1e-5; bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] {k}: largest |residual| / (sum of the terms) at the nodes x >= 0.1: {worst:.1e}; (all nodes {(np.abs(r) / np.maximum(size, 1e-300)).max():.1e})")
    say(f"consistency: phi_t,r from the two routes (pt.dx against pr.dt): {np.abs(bg.v['ph_11'] - bg.v['ph_11b']).max():.1e}")
    return int(bad > 0)


def deltacheck(paths):
    """the period Delta of each stored state against hp/data/solutions_all_D.csv (solution 1, the best row whose D string is within 1e-5 of the state's D)"""
    import csv
    from dss_colloc import load_state
    rows = [r for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp", "data", "solutions_all_D.csv"))) if r["solution"] == "1"]; bad = 0
    for p_ in paths:
        zh, meta = load_state(p_); D = meta["D"]; cand = sorted((r for r in rows if abs(float(r["D"]) - D) < 1e-5), key=lambda r: -int(r["best"]))
        if not cand: say(f"  D {D:.6f}: Delta(state) {zh[-1]:.12f}; no row of solutions_all_D.csv within 1e-5 in D"); continue
        d = abs(zh[-1] - float(cand[0]["Delta"])); ok = d < 1e-9; bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] D {D:.6f}: Delta(state) {zh[-1]:.12f}, Delta(csv, D {cand[0]['D']}) {float(cand[0]['Delta']):.12f}, difference {d:.1e}")
    return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 5. the pencil
FIELDS = ms.FIELDS


class GSys:
    """the unknowns of one case: field f at the harmonics of its class (metric fields in class parity, chi in the other) and the Nx nodes, index o_f + mi * Nx + i"""

    def __init__(s, bg, l, M, parity, s_extra=0.0):
        s.B, s.l, s.M, s.parity, s.nd = bg, l, M, parity, bg.nd; s.Nx = bg.nd.N; s.q = bg.n - 1; s.L = l * l if mutate == "angular" else l * (l + s.q); s.s_extra = s_extra
        mA, mB = ms.mt.grid(M, parity), ms.mt.grid(M, "even" if parity == "odd" else "odd"); s.mset = {"H1": mA, "H2": mA, "K": mA, "chi": mB, "A": mA, "B": mB}
        s.pF = {"H1": l + 1.0, "H2": float(l), "K": float(l), "chi": float(l)}; s.cols = {}; off = 0
        for f in FIELDS:
            n_ = len(s.mset[f]) * s.Nx; s.cols[f] = (off, off + n_, None, None); off += n_
        s.N = off; s.cache = {}; s.herm = int(kw.get("herm", 0))
        K = bg.Nt // 2
        s.Kmax = K

    def eq(s, name, cls, align, absval=False, hermite=False, mcut=None):
        """blocks {k: matrix (rows x N)} of the equation, rows (harmonic of class cls, node), each row divided by x_i^align. With hermite (K = s.herm > 0) the rows of the nodes 0..K (node 0 = the light cone) are replaced by the
        Taylor coefficients of orders 0..K in u = 1 - x of the equation at the light cone (exact derivatives of the background from its series there)"""
        terms = ms.equation_terms(name, s.s_extra); mr = s.mset[cls]; mr = mr if mcut is None else mr[np.abs(mr) <= mcut]; Nr = len(mr); Nx = s.Nx; x = s.nd.x; out = {}; Nt = s.B.Nt; K = s.herm if hermite else 0
        Thp = [np.eye(Nx)]
        for _ in range(4): Thp.append(s.nd.Th @ Thp[-1])
        if K: tsv, tsx = bg_ts(s.B, K); TT = u_taylor_matrix(s.nd, K, 4); Hrows = {}
        for fld, a_, b_, ex in terms:
            if mutate == "coupling" and fld == "chi" and name != "W": continue
            C = np.fft.fft(evalarr(ex, s.B, s.q, s.L), axis=1) / Nt
            if not np.any(np.abs(C) > 0): continue
            mc = s.mset[fld]; Nc = len(mc); d = mr[:, None] - mc[None, :]; ok = np.abs(d) < Nt // 2; gi = np.where(ok, d % Nt, 0)
            T = np.where(ok[:, :, None], C.T[gi], 0) * (x ** (s.pF[fld] - b_ - align))[None, None, :]       # (Nr, Nc, Nx)
            if K:
                e_ = s.pF[fld] - b_ - align; assert abs(e_ - round(e_)) < 1e-12; ct = evalts(ex, tsv, tsx, s.q, s.L, Nt) * (tsx ** int(round(e_)))
                Ch = np.fft.fft(ct.a, axis=1) / Nt; Th_ = np.where(ok[None, :, :], Ch[:, gi], 0)                  # (K + 1, Nr, Nc)
            poly = {0: {0: np.ones(Nc, complex)}}; p = s.pF[fld]
            for _ in range(b_):
                new = {}
                for k, dd in poly.items():
                    for r_, v in dd.items(): new.setdefault(k, {}); new[k][r_] = new[k].get(r_, 0) + v * p; new[k][r_ + 1] = new[k].get(r_ + 1, 0) + 2 * v
                poly = new; p -= 1
            w = b_
            for _ in range(a_):
                new = {}
                for k, dd in poly.items():
                    for r_, v in dd.items():
                        new.setdefault(k + 1, {}); new[k + 1][r_] = new[k + 1].get(r_, 0) + v
                        new.setdefault(k, {}); new[k][r_] = new[k].get(r_, 0) + v * (1j * mc * s.B.w + p + w); new[k][r_ + 1] = new[k].get(r_ + 1, 0) + 2 * v
                poly = new; w += 1
            o0, o1 = s.cols[fld][:2]
            for k, dd in poly.items():
                blk = out.setdefault(k, np.zeros((Nr * Nx, s.N), complex))
                for r_, v in dd.items():
                    T2 = T * v[None, :, None]
                    if absval: T2 = np.abs(T2); M_ = np.abs(Thp[r_])
                    else: M_ = Thp[r_]
                    blk[:, o0:o1] += np.einsum("rci,ij->ricj", T2, M_).reshape(Nr * Nx, Nc * Nx)
                    if K:
                        Sh = np.zeros((K + 1, K + 1, Nx))
                        for kk in range(K + 1):
                            for j in range(kk + 1): Sh[kk, j] = np.abs(TT[r_][kk - j]) if absval else TT[r_][kk - j]
                        Hr = np.einsum("jrc,kji->rkci", (np.abs(Th_) if absval else Th_) * (np.abs(v) if absval else v)[None, None, :], Sh)
                        H = Hrows.setdefault(k, np.zeros((Nr, K + 1, s.N), complex)); H[:, :, o0:o1] += Hr.reshape(Nr, K + 1, Nc * Nx)
        if K:
            for k, blk in out.items():
                b3 = blk.reshape(Nr, Nx, s.N); b3[:, :K + 1, :] = Hrows[k]; out[k] = b3.reshape(Nr * Nx, s.N)
        return out

    def g0(s):
        """the coefficient g0 of x^(l-1) (H2(0) - K(0)) in E_r,theta (the lowest power), from the flat limit of its own coefficients: (l + q - 1) / 2 expected"""
        if "g0" in s.cache: return s.cache["g0"]
        Q = ms.load_eqs(); sp = Q["sp"]; r = sp.Symbol("r", positive=True); g = {}
        for fld, a_, b_, ex in ms.equation_terms("rth", s.s_extra):
            if a_: continue
            flat = {z: (1 if str(z) in ("al_00", "a_00") else s.q if str(z) == "q" else 1 if str(z) == "kappa" else 0) for z in ex.free_symbols if str(z) != "r"}
            e = sp.expand(ex.subs(flat)); cm1 = sp.limit(e * r, r, 0); c0 = sp.limit(e - cm1 / r, r, 0) if b_ else 0
            g[fld] = g.get(fld, 0.0) + float(cm1 + (c0 * s.pF[fld] if b_ else 0))
        s.cache["g0"] = g; return g


def pencil(S, absval=False, mcut=None):
    """A0, A1 (rows x N) and A2 (rows x nz: the chi columns, the only ones with lam^2) of the four solved equations: (A0 + lam A1 + lam^2 A2) v = 0, where v = (H1, H2, K, chi). With mcut only the rows of the harmonics |m| <= mcut"""
    nm = (("rth", "A", S.l + 1.0), ("tth", "A", float(S.l)), ("tr", "A", S.l - 1.0), ("W", "B", float(S.l))); P = {0: [], 1: [], 2: []}; o0, o1 = S.cols["chi"][:2]
    for name, cls, al in nm:
        bl = S.eq(name, cls, al, absval=absval, hermite=True, mcut=mcut); mr = S.mset[cls]; mr = mr if mcut is None else mr[np.abs(mr) <= mcut]; nr = len(mr) * S.Nx
        if name == "rth" and not absval:
            g = S.g0(); Nx = S.Nx; x = S.nd.x; e0 = S.nd.e0; K = S.herm; ex_ = int(round(S.l - 1 - al)); xp = None
            if K: _, tsx = bg_ts(S.B, K); xp = (tsx ** ex_).a[:, 0]
            if 0 not in bl: bl[0] = np.zeros((nr, S.N), complex)
            for fld in ("H2", "K", "H1"):
                o0f = S.cols[fld][0]; nmA = len(S.mset["A"])
                for mi, m in enumerate(mr):
                    mj = int(np.where(S.mset["A"] == m)[0][0])
                    for i in range(Nx):
                        f_ = xp[i] if (K and i <= K) else x[i] ** (S.l - 1 - al)
                        bl[0][mi * Nx + i, o0f + mj * Nx:o0f + (mj + 1) * Nx] -= g.get(fld, 0.0) * f_ * e0
        for k in range(3):
            blk = bl.get(k, np.zeros((nr, S.N), complex))
            if k == 2:
                if not absval and blk.shape[0]: assert np.abs(np.delete(blk, np.s_[o0:o1], axis=1)).max() < 1e-12 * max(1, np.abs(blk).max()), "lam^2 outside chi"
                blk = blk[:, o0:o1].copy()
            P[k].append(blk)
    return [np.vstack(P[k]) for k in range(3)]


def apply(S, A, lam, v):
    """(A0 + lam A1 + lam^2 A2) v"""
    o0, o1 = S.cols["chi"][:2]
    return A[0] @ v + lam * (A[1] @ v) + lam ** 2 * (A[2] @ v[o0:o1])


def companion(S, A):
    """G v = lam B v, v = (unknowns, zeta = lam chi), scaled by rows and columns. Returns G, B, column scale"""
    N = S.N; o0, o1 = S.cols["chi"][:2]; nz = o1 - o0
    G = np.zeros((N + nz, N + nz), complex); Bm = np.zeros_like(G)
    G[:N, :N] = A[0]; G[N:, N:] = np.eye(nz); Bm[:N, :N] = -A[1]; Bm[:N, N:] = -A[2]; Bm[N:, o0:o1] = np.eye(nz)
    rs = np.maximum(np.abs(G).max(1), np.abs(Bm).max(1)); rs[rs == 0] = 1; G /= rs[:, None]; Bm /= rs[:, None]
    cs = np.maximum(np.abs(G).max(0), np.abs(Bm).max(0)); cs[cs == 0] = 1; G /= cs[None, :]; Bm /= cs[None, :]
    return G, Bm, cs


def newton_eig(S, A, lam, v, iters=8, log=None):
    """inverse-iteration Newton on (A0 + lam A1 + lam^2 A2) v = 0 from (lam, v): w = M(lam)^-1 M'(lam) v, lam <- lam - (u.v) / (u.w), u = conj(v) / |v|^2 fixed; one dense LU per step. Returns lam, v, last step"""
    import scipy.linalg as sl
    o0, o1 = S.cols["chi"][:2]; u = v.conj() / np.vdot(v, v).real; v = v / np.vdot(u, v); step = np.inf
    for it in range(iters):
        M_ = A[0] + lam * A[1]; M_[:, o0:o1] += lam ** 2 * A[2]; Mp = A[1].copy(); Mp[:, o0:o1] += 2 * lam * A[2]
        rs = np.abs(M_).max(1); lu = sl.lu_factor(M_ / rs[:, None], check_finite=False); w = sl.lu_solve(lu, (Mp @ v) / rs, check_finite=False)
        dl = np.vdot(u, v) / np.vdot(u, w); lam = lam - dl; v = w / np.vdot(u, w); step = abs(dl)
        if log: log(f"    newton {it}: lam {lam:.10f} step {step:.1e}")
        if step < 1e-11: break
    return lam, v, step


def eig_dense(S, A):
    import scipy.linalg as sl
    G, Bm, cs = companion(S, A); w, V = sl.eig(G, Bm); fin = np.isfinite(w) & (np.abs(w) < 1e6); V = V[:, fin] / cs[:, None]
    return w[fin], V[:S.N]


def eig_shift(S, A, shifts, nev=8, tol=1e-12):
    """the nev eigenvalues nearest each shift, by Arnoldi on (G - shift B)^-1 B (one dense LU per shift); frees A"""
    import scipy.linalg as sl
    import scipy.sparse.linalg as sla
    G, Bm, cs = companion(S, A); n = G.shape[0]; out_w, out_v = [], []; A.clear()
    for sg in shifts:
        M_ = G - sg * Bm; lu = sl.lu_factor(M_, overwrite_a=True, check_finite=False); del M_
        op = sla.LinearOperator((n, n), matvec=lambda x: sl.lu_solve(lu, Bm @ x, check_finite=False), dtype=complex)
        mu, V = sla.eigs(op, k=nev, which="LM", tol=tol, ncv=max(3 * nev, 24), v0=np.random.default_rng(1).normal(size=n) + 0j)
        out_w.append(sg + 1 / mu); out_v.append(V / cs[:, None]); del lu
    w = np.concatenate(out_w); V = np.concatenate(out_v, axis=1)[:S.N]; keep = []
    for i in np.argsort(-w.real):
        if all(abs(w[i] - w[j]) > 1e-8 for j in keep): keep.append(i)
    return w[keep], V[:, keep]


# ------------------------------------------------------------------------------------------------ 5b. the equations not solved for
def unused_blocks(S, mcut=3):
    """(Gtt, rr, trace of th th) for the harmonics |m| <= mcut as (A, sizes) with A = [A0, A1, A2 (chi columns)], each divided by the power x^(l - 1) (an arbitrary common scale); sizes = the same with the absolute values of the terms"""
    out = {}; o0, o1 = S.cols["chi"][:2]
    for name in ("Gtt", "rr", "thth1" if S.l == 1 else "thth"):
        mr = S.mset["A"]; nr = (np.abs(mr) <= mcut).sum() * S.Nx; res = []
        for absv in (False, True):
            bl = S.eq(name, "A", S.l - 1.0, absval=absv, mcut=mcut); res.append([bl.get(k, np.zeros((nr, S.N), complex)) for k in range(3)]); del bl
        out["thth" if name == "thth1" else name] = (res[0], res[1])
    return out


def constraint_residuals(S, U, lam, v, mcut=3):
    """relative residual of each unused equation at the nodes (rows with |harmonic| <= mcut), and of E_r,theta at its lowest power: |H2(0) - K(0)| / (|H2(0)| + |K(0)|), harmonics |m| <= mcut"""
    res = {}
    for name, (A, As) in U.items():
        r = A[0] @ v + lam * (A[1] @ v) + lam ** 2 * (A[2] @ v); av = np.abs(v); size = (As[0] @ av + abs(lam) * (As[1] @ av) + abs(lam) ** 2 * (As[2] @ av)).real; smax = size.max()
        if not smax > 0: res[name] = 0.0; continue
        res[name] = float((np.abs(r) / np.maximum(size, 1e-12 * smax)).max())
    Nx = S.Nx; num = 0.0
    for mi, m in enumerate(S.mset["A"]):
        if abs(m) <= mcut:
            h2 = S.nd.e0 @ v[S.cols["H2"][0] + mi * Nx:S.cols["H2"][0] + (mi + 1) * Nx]; k = S.nd.e0 @ v[S.cols["K"][0] + mi * Nx:S.cols["K"][0] + (mi + 1) * Nx]
            num = max(num, abs(h2 - k) / max(abs(h2) + abs(k), 1e-300))
    res["rth0"] = float(num)
    return res


# ------------------------------------------------------------------------------------------------ 6. flat
FLAT_CASES = ((6, 8), (12, 6), (30, 6), (66, 5))      # (D, Nx): the number of nodes that the eigenvalue problem's conditioning allows at that D (`cond`)


def flat():
    """flat background, l = 2, 3, both classes: eigenvalues -l - k, k = 0..2, each once, with every constraint at rounding level (as mode_scalar.py flat, whose D = 200 and 1114 need more nodes than float64 can keep: the
    eigenvalue problem's condition number, `cond`). By hand: chi decouples and obeys the wave equation with angular number l (class `odd`, m = 0), the metric part is one gravitational wave (class `even`, m = 0)"""
    bad = 0; M = int(kw.get("M", 2)); tol = float(kw.get("tol", 1e-2))
    for l in (2, 3):
        for D, Nx in FLAT_CASES:
            if "Nx" in kw: Nx = int(kw["Nx"])
            for par in ("even", "odd"):
                nd = Nodes(Nx, float(kw.get("beta", 0))); B = BgG(nd, flat=True, n=D - 2.0, w=1.0, Nt=16); S = GSys(B, l, M, par); A = pencil(S); U = unused_blocks(S); w, V = eig_dense(S, A)
                real = [k for k in np.argsort(-w.real) if abs(w[k].imag) < 1e-6 and -l - 2.5 < w[k].real < 0.5]
                good = [w[k].real for k in real if max(constraint_residuals(S, U, w[k], V[:, k]).values()) < tol]; want = -l - np.arange(3.0)
                got = []
                for z in sorted(good, reverse=True):
                    if not got or abs(z - got[-1]) > 1e-3: got.append(z)
                ok = len(got) == len(want) and np.allclose(got, want, atol=2e-4); bad += not ok
                say(f"  [{'ok' if ok else 'FAIL'}] flat l {l} D {D} {par} (Nx {Nx}, M {M}): eigenvalues in (-l - 2.5, 0.5) with every constraint at most {tol:.0e} {np.round(got, 5)}; -l - k, k = 0..2, each once expected; rejected by a constraint: {len(real) - len(good)}")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 7. the l = 1 translation
def translation_vector(S):
    """the closed form of notes/SCALAR_MODES_EQS.md section 4 (H1 = -2 a_t / a, H2 = -2 a_r / a^3, K = 2 (1 - a^2) / (r a^2), chi = phi0_r / a^2, e^tau removed) as an unknown vector"""
    B = S.B; v = B.v; a = B.a; x = S.nd.x[:, None]; Nt = B.Nt
    fl = {"H1": -2 * v["a_10"] / a, "H2": -2 * v["a_01"] / a ** 3, "K": 2 * (1 - a * a) / (x * a * a), "chi": B.pr / (a * a)}; out = np.zeros(S.N, complex)
    for f in FIELDS:
        C = np.fft.fft(fl[f] / x ** S.pF[f], axis=1) / Nt; o0 = S.cols[f][0]
        for mi, m in enumerate(S.mset[f]): out[o0 + mi * S.Nx:o0 + (mi + 1) * S.Nx] = C[:, m % Nt]
    return out


def rel_rows(S, A, As, v, lam):
    """relative residual |(A0 + lam A1 + lam^2 A2) v| / (sum of the sizes of the terms), the largest over the rows of the (reduced) blocks A, As"""
    r = apply(S, A, lam, v); size = apply(S, As, abs(lam), np.abs(v)).real; smax = size.max()
    return float(np.max(np.abs(r) / np.maximum(size, 1e-12 * smax)))


def case(path, l, Nx, M, par):
    nd = Nodes(Nx, float(kw.get("beta", 0))); B = BgG(nd, path=path); S = GSys(B, l, M, par, s_extra=(0.0 if mutate == "gauge" else 1.0) if l == 1 else 0.0); return B, S


def translation(path):
    """l = 1: (1) the closed form in the four solved equations (rows |m| <= 3) and in the unused ones at lam = 1, (2) the eigenvalue of the eigenvector nearest to the closed form among the 30 eigenvalues nearest 1, at (Nx, M), (Nx - 2, M) and (Nx, M - 4)"""
    Nx, M = int(kw.get("Nx", 14)), int(kw.get("M", 16)); bad = 0; tol = float(kw.get("tol", 1e-4))
    for tag, Nx_, M_ in (("base", Nx, M), ("Nx-2", Nx - 2, M), ("M-4", Nx, M - 4)):
        B, S = case(path, 1, Nx_, M_, "even"); v0 = translation_vector(S); Ar = pencil(S, mcut=3); Ars = pencil(S, absval=True, mcut=3); cf = rel_rows(S, Ar, Ars, v0, 1.0); del Ar, Ars
        U = unused_blocks(S); cu = constraint_residuals(S, U, 1.0, v0); A = pencil(S)
        low = np.concatenate([(np.abs(np.repeat(S.mset[f_], S.Nx)) <= 5) for f_ in FIELDS]); a_ = v0[low] / np.linalg.norm(v0[low])
        def dist(v_):
            b_ = v_[low] / np.linalg.norm(v_[low]); o = np.vdot(b_, a_); return np.linalg.norm(a_ - b_ * (o / max(abs(o), 1e-300)))
        lam_n, v_n, st_n = newton_eig(S, A, 1.0 + 0j, v0.copy(), iters=int(kw.get("newton", 8)), log=None)
        say(f"    inverse-iteration Newton from (1, closed form): lam - 1 = {(lam_n - 1).real:+.2e} {lam_n.imag:+.1e}i, last step {st_n:.1e}, eigenvector distance {dist(v_n):.1e}")
        A = pencil(S) if not A else A
        w, V = eig_shift(S, A, [1.0 + 1e-3j], nev=int(kw.get("nev", 30))); w = np.append(w, lam_n); V = np.column_stack([V, v_n])
        ds = np.array([dist(V[:, i]) for i in range(len(w))]); k = int(np.argmin(ds)); v = V[:, k]; c = constraint_residuals(S, U, w[k], v); d = ds[k]
        lo = tag == "base"; ok = abs(w[k] - 1.0) < (tol if lo else 5 * tol) and cf < 1e-3 and max(cu.values()) < 1e-3 and max(c.values()) < 3e-3 and d < (0.05 if lo else 0.2); bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] D {B.D:.4f} {tag} (Nx {Nx_}, M {M_}, N {S.N}): closed form in the four solved equations {cf:.1e}, in the unused ones {max(cu.values()):.1e}; eigenvalue of the eigenvector nearest to the closed form: {w[k]:.8f} (lam - 1 = {(w[k] - 1).real:+.1e}); distance of that eigenvector {d:.1e} (|m| <= 5); its unused constraints {max(c.values()):.1e}")
    return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 8. the rates
DENSE_MAX = 1800        # companion size up to which all eigenvalues are computed (dense QZ); above, shift-invert Arnoldi near the shifts


def candidates(S, shifts=None, nev=30, tol=TOL_CONSTRAINT, dense=None):
    """eigenvalues with |Im| <= omega and Re > -(l + 2.5), each with its constraint residuals, eigenvector and whether it is physical (every constraint at most tol): a list (lam, residuals, v, physical) sorted by Re"""
    A = pencil(S); U = unused_blocks(S); om = S.B.bg_w; nz = len(S.mset["chi"]) * S.Nx
    if dense is None: dense = S.N + nz <= DENSE_MAX
    if "shifts" in kw: shifts = [complex(z) for z in kw["shifts"].split(";")]
    if dense: w, V = eig_dense(S, A)
    else: w, V = eig_shift(S, A, shifts or sorted({0.5, 2.5 - S.l}, reverse=True), nev=int(kw.get("nev", nev)))
    out = []
    for k in np.argsort(-w.real):
        if abs(w[k].imag) > om + 1e-3 or w[k].real < -S.l - 2.5: continue
        v = V[:, k]; c = constraint_residuals(S, U, w[k], v); out.append((w[k], c, v, max(c.values()) <= tol))
    return out


def distinct(cands, n=3, om=None):
    out = []
    for lam, c, v, ok in cands:
        if not ok or (om and abs(abs(lam.imag) - om) < 2e-3 * om): continue
        z = complex(lam.real, abs(lam.imag))
        if all(abs(z - y[0]) > 1e-6 for y in out): out.append((z, max(c.values())))
        if len(out) == n: break
    return out


HEAD = ["D", "Delta", "l", "class", "rank", "lambda_re", "lambda_im", "kappa_Delta", "Nx", "M", "beta", "change_Nx", "change_M", "constraint_max"]


def modes(l, path):
    """the physical eigenvalues of each class at (Nx, M), (Nx - dNx, M) and (Nx, M - dM): an eigenvalue of the base grid is `stable` when each of the other two has one within --stab (default 2e-3); the grids' unstable
    eigenvalues are the spectral pollution of the light cone (notes in proof/A_all_modes_scalar_grid.md). Rows of the stable ones (with --all: of the first --show physical ones, stable or not), largest Re first, are appended to --csv"""
    import csv
    Nx, M = int(kw.get("Nx", 20)), int(kw.get("M", 16)); dNx, dM = int(kw.get("dNx", 4)), int(kw.get("dM", 8)); pars = ("even", "odd") if kw.get("parity", "both") == "both" else (kw["parity"],); rows = []; stab = float(kw.get("stab", 2e-3))
    for par in pars:
        res = {}; t0 = time.time()
        for tag, Nx_, M_ in (("base", Nx, M), ("Nx", Nx - dNx, M), ("M", Nx, M - dM)):
            B, S = case(path, l, Nx_, M_, par); cs = candidates(S, tol=float(kw.get("tol", TOL_CONSTRAINT))); res[tag] = distinct(cs, 60, B.bg_w); del S
            if tag == "base": rej = [(x[0], max(x[1].values())) for x in cs if not x[3]][:3]; Dl = 2 * np.pi / B.bg_w
        dist = lambda tag, z0: min((abs(y[0] - z0) for y in res[tag]), default=np.inf)
        st = [(z0, c, dist("Nx", z0), dist("M", z0)) for z0, c in res["base"] if dist("Nx", z0) < stab and dist("M", z0) < stab]
        say(f"D {B.D:.4f} l {l} {par}: {len(res['base'])} physical eigenvalues at (Nx {Nx}, M {M}, beta {kw.get('beta', 0)}), {len(st)} stable to {stab:.0e} under Nx - {dNx} and M - {dM}   [{time.time() - t0:.0f} s]")
        allr = [(z0, c, dist("Nx", z0), dist("M", z0)) for z0, c in res["base"]] if "all" in kw else st
        for i, (z0, c, dN, dm) in enumerate(allr[:int(kw.get("show", 6))]):
            rows.append([f"{B.D:.6g}", f"{Dl:.9f}", l, par, i + 1, f"{z0.real:.9f}", f"{z0.imag:.9f}", f"{z0.real * Dl:.6f}", Nx, M, kw.get("beta", 0), f"{dN:.2e}", f"{dm:.2e}", f"{c:.1e}"])
            say(f"   #{i + 1}: lam {z0.real:+.7f} {z0.imag:+.6f}i  kappa Delta {z0.real * Dl:+.5f}  change Nx-{dNx}: {dN:.1e}  change M-{dM}: {dm:.1e}  constraints {c:.0e}")
        say("   unstable (largest Re; the change under Nx - dNx and M - dM): " + "; ".join([f"{z0.real:+.4f}{z0.imag:+.3f}i ({dist('Nx', z0):.0e}, {dist('M', z0):.0e})" for z0, c in res["base"] if dist("Nx", z0) >= stab or dist("M", z0) >= stab][:6]) + "; rejected by a constraint: " + "; ".join(f"{z.real:+.4f}{z.imag:+.3f}i ({c:.0e})" for z, c in rej))
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new: w.writerow(HEAD)
            w.writerows(rows)
    return 0


MERGED = ["method", "D", "Delta", "l", "class", "rank", "lambda_re", "lambda_im", "kappa_Delta", "size_a", "size_b", "change_a", "change_b", "constraint_max", "stable"]


def merge():
    """data/mode_scalar_grid.csv from the rows of `modes` (--grid=FILE,FILE, method grid: sizes Nx and M, changes under Nx - dNx and M - dM) and of mode_scalar.py's CSVs (--series=FILE,FILE: method series, sizes J and M, changes under J - 8 and
    M - 4); `stable` is yes when both changes are at most --stab (2e-3), loose up to 5 --stab, else no. Delta is the period of the first solution at that D (grid rows: hp/data/solutions_all_D.csv; series rows: 2 pi / omega of the conv.py state first_D.npz beside the CSV); kappa Delta = Re lam Delta, per echo"""
    import csv
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."); dl = {}
    for r in csv.DictReader(open(os.path.join(root, "hp", "data", "solutions_all_D.csv"))):
        if r["solution"] == "1" and (r["best"] == "1" or r["D"] not in dl): dl[float(r["D"])] = float(r["Delta"])
    delta = lambda D: next((v for k, v in dl.items() if abs(k - float(D)) < 1e-5), np.nan); stab = float(kw.get("stab", 2e-3)); out = []
    tier = lambda ch: "yes" if ch <= stab else "loose" if ch <= 5 * stab else "no"
    for r in (r_ for f_ in kw["grid"].split(",") for r_ in csv.DictReader(open(f_))):
        out.append(["grid", r["D"], r["Delta"], r["l"], r["class"], r["rank"], r["lambda_re"], r["lambda_im"], r["kappa_Delta"], r["Nx"], r["M"], r["change_Nx"], r["change_M"], r["constraint_max"], tier(max(float(r["change_Nx"]), float(r["change_M"])))])
    for f in kw.get("series", "").split(","):
        if not f: continue
        for r in csv.DictReader(open(f)):
            if r["solution"] != "first": continue
            st = os.path.join(os.path.dirname(f), f"first_{r['D']}.npz"); Dl = 2 * np.pi / ms.mt.Bg(st).w if os.path.exists(st) else delta(r["D"]); out.append(["series", r["D"], f"{Dl:.9f}", r["l"], r["class"], r["rank"], r["lambda_re"], r["lambda_im"], f"{float(r['lambda_re']) * Dl:.6f}", r["J"], r["M"], r["change_J"], r["change_M"], r["constraint_max"], tier(max(float(r["change_J"]), float(r["change_M"])))])
    seen = set(); uniq = []
    for r in out:
        k = (r[0], r[1], r[3], r[4], r[6], r[7])
        if k not in seen: seen.add(k); uniq.append(r)
    out = uniq
    with open(kw["csv"], "w", newline="") as h: w = csv.writer(h, lineterminator="\n"); w.writerow(MERGED); w.writerows(out)
    say(f"{len(out)} rows to {kw['csv']}"); return 0


COND_D, COND_NX = (6, 12, 30, 66), (4, 6, 8, 10, 12)


def cond():
    """the condition number of the eigenvalue problem on the flat background (l = 2, M = 2, beta = 0, Nt = 16): the largest over the smallest singular value of the companion matrix G of `companion`
    (rows and columns scaled), for each class, at D in COND_D and Nx in COND_NX.  --csv=FILE writes the table.  A measurement, not a check; needs about 1 GB"""
    import csv
    rows = []
    for D in COND_D:
        for Nx in COND_NX:
            for par in ("even", "odd"):
                S = GSys(BgG(Nodes(Nx, 0.0), flat=True, n=D - 2.0, w=1.0, Nt=16), 2, 2, par); G = companion(S, pencil(S))[0]; s = np.linalg.svd(G, compute_uv=False)
                rows.append([D, Nx, par, G.shape[0], f"{s[0] / s[-1]:.3e}"]); say(f"D {D} Nx {Nx} {par}: {G.shape[0]} unknowns, condition number {rows[-1][4]}")
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as h: w = csv.writer(h, lineterminator="\n"); w.writerow(["D", "Nx", "class", "size", "condition"]); w.writerows(rows)
    return 0


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "flat": sys.exit(flat())
    if a[0] == "cond": sys.exit(cond())
    if a[0] == "deltacheck": sys.exit(deltacheck(a[1:]))
    if a[0] == "merge": sys.exit(merge())
    if a[0] == "bgcheck": sys.exit(bgcheck(a[1], int(kw.get("Nx", 24))))
    if a[0] == "translation": sys.exit(translation(a[1]))
    if a[0] == "modes": sys.exit(modes(int(a[1]), a[2]))
