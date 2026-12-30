#!/usr/bin/env python3
"""Growth rates of the l = 1 and l = 2 polar perturbations of a stored self-similar state, as a Floquet eigenvalue problem
in x = r / (-t) with regular solutions from both ends matched in the middle.

A perturbation is e^{lam tau} times a periodic function of tau.  The unknowns are H1, H2, K, chi and z = chi_x in
Fourier harmonics (the metric ones even, chi odd), in Regge-Wheeler gauge with H0 = H2 + (q - 1) K (l >= 2, the traceless
equation; q = D - 3) or the gauge condition H0 = H2 + q K (l = 1).  The equations are those of
solver/inner_pert/scalar_modes_eqs.py, taken in (tau, x):

  C = the combination of the perturbed G_tt and E_tr with no second derivative of K     -> K_x from H1, H2, K, chi, z
  E_t-theta, E_r-theta                                                                   -> H1_x, H2_x
  the scalar field equation                                                              -> z_x

That system is singular at the centre and on the light cone x = c = 1.  On the cone a regular solution is a power series
in u = 1 - x (the other branch behaves as u^(D/2 - 1 - lam), which the series cannot hold); at the centre it behaves as
x^l.  lam is an eigenvalue when the two sets of regular solutions are linearly dependent at x = xm.  The equations
E_rr, E_thth and E_tt are not used, and their residuals on a mode are a check.

    python3 cone_match.py solve STATE.npz --l=2 --guess=RE,IM [--J=12] [--mutate=coupling|cone|parity]

Options: --J metric harmonics -2J..2J (chi: -(2J+1)..2J+1), --xm matching point, --us the u to which the cone series is
summed, --ku its order, --h the RK4 step, --x0 the start at the centre.
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cone_match_bg import Background  # noqa: E402

FIELDS = ("H1", "H2", "K", "chi")
ND = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
BGNAMES = [f"{f}_{i}{j}" for f in ("al", "a") for i, j in ND] + [f"ph_{i}{j}" for i, j in ND[1:]]
USED = {"E1": "tth", "E2": "rth", "G": "Gtt", "T": "tr", "W": "W"}
CHECK = {"rr": "rr", "thth": "thth", "tt": "tt"}


def load_equations():
    """scalar_modes_eqs.py reads sys.argv at import"""
    argv = sys.argv
    sys.argv = argv[:1]
    sys.path.insert(0, os.path.join(HERE, "..", "inner_pert"))
    import scalar_modes_eqs as sm
    sys.argv = argv
    return sm


_CACHE = {}


def coefficients(translation_gauge, mutate=None):
    """{equation: {(field, (tau order, x order)): function of (x, q, L, background)}}"""
    key = (translation_gauge, mutate == "coupling")
    if key in _CACHE:
        return _CACHE[key]
    import sympy as sp
    sm = load_equations()
    sm.mutate = "coupling" if mutate == "coupling" else None
    raw = sm.coeffs()
    sm.mutate = None
    t, r, q, L, kap = sm.t, sm.r, sm.q, sm.L, sm.kap
    sub = {sm.H0: sm.H2 + (q if translation_gauge else q - 1) * sm.K, kap: 1}
    funcs = {"H1": sm.H1, "H2": sm.H2, "K": sm.K, "chi": sm.chi, "al": sm.al, "a": sm.a, "ph": sm.ph0}
    x, s = sp.Symbol("x", positive=True), sp.Symbol("s", positive=True)          # s = e^{-tau}: r = x s
    fs = {(f, d): sp.Symbol(f"f_{f}_{d[0]}{d[1]}") for f in FIELDS for d in ND}
    bs = {n: sp.Symbol(n) for n in BGNAMES}

    def derivative(f, i, j):
        if f not in FIELDS:
            return bs[f"{f}_{i}{j}"] / s ** (i + j)
        g = lambda a, b: fs[(f, (a, b))]
        if (i, j) == (0, 0):
            return g(0, 0)
        if (i, j) == (1, 0):
            return (g(1, 0) + x * g(0, 1)) / s
        if (i, j) == (0, 1):
            return g(0, 1) / s
        if (i, j) == (2, 0):
            return (g(2, 0) + g(1, 0) + 2 * x * g(1, 1) + 2 * x * g(0, 1) + x ** 2 * g(0, 2)) / s ** 2
        if (i, j) == (1, 1):
            return (g(1, 1) + g(0, 1) + x * g(0, 2)) / s ** 2
        return g(0, 2) / s ** 2

    out = {}
    for name, key_raw in {**USED, **CHECK}.items():
        e = raw[key_raw].subs(sub, simultaneous=True).doit()
        rep = {}
        for d in e.atoms(sp.Derivative):
            f = next(n for n, v in funcs.items() if d.expr == v)
            order = dict(d.variable_count)
            rep[d] = derivative(f, order.get(t, 0), order.get(r, 0))
        e = e.xreplace(rep)
        e = e.xreplace({funcs[f]: fs[(f, (0, 0))] for f in FIELDS})
        e = e.xreplace({sm.al: bs["al_00"], sm.a: bs["a_00"]})
        e = e.xreplace({r: x * s})
        assert not e.atoms(sp.Derivative) and not e.atoms(sp.core.function.AppliedUndef) and t not in e.free_symbols, name
        co = {}
        for fd, sym in fs.items():
            c = e.diff(sym)
            if c != 0:
                co[fd] = c
        assert e.xreplace({v: 0 for v in fs.values()}) == 0, (name, "not linear and homogeneous")
        out[name] = co
    args = [x, sm.q, sm.L, s] + [bs[n] for n in BGNAMES]
    fun = {name: {fd: sp.lambdify(args, c, modules="numpy", cse=True) for fd, c in co.items()} for name, co in out.items()}
    _CACHE[key] = fun
    return fun


class Problem:
    def __init__(p, bg, l, J=12, mutate=None, xm=0.55, us=0.15, rho=0.24, ku=28, ncirc=72, h=2e-3, x0=2e-4, chat=False):
        p.bg, p.l, p.J, p.mutate = bg, l, J, mutate
        n = bg.n
        p.q, p.L = n - 1.0, l * (l + n - 1.0)
        p.fun = coefficients(l == 1, mutate)
        p.xm, p.us, p.rho, p.ku, p.ncirc, p.h, p.x0 = xm, us, rho, ku, ncirc, h, x0
        om = bg.om
        p.mE = np.arange(-2 * J, 2 * J + 1, 2)                 # harmonics of om = 2 pi / Delta: metric
        p.mO = np.arange(-2 * J - 1, 2 * J + 2, 2)             # chi
        if mutate == "parity":
            p.mO = p.mE
        p.nE, p.nO = len(p.mE), len(p.mO)
        p.sizes = [p.nE, p.nE, p.nE, p.nO, p.nO]
        p.off = np.concatenate([[0], np.cumsum(p.sizes)])
        p.dim = int(p.off[-1])
        p.harm = {"H1": p.mE, "H2": p.mE, "K": p.mE, "chi": p.mO}
        p.om = om
        p._pre = {}

    # ---------------------------------------------------------------- coefficients
    def samples(p, names, x, v, vx):
        """{equation: {(field, derivative): harmonics (Nt,) of the coefficient}} at x"""
        d = p.bg.derivatives(x, v, vx)
        Nt = p.bg.Nt
        args = [x, p.q, p.L, 1.0]
        for nm in BGNAMES:
            f, ij = nm.split("_")
            args.append(d[f][(int(ij[0]), int(ij[1]))])
        out = {}
        for name in names:
            out[name] = {fd: np.broadcast_to(np.asarray(f(*args), dtype=complex), (Nt,)) for fd, f in p.fun[name].items()}
        return out

    def combine(p, S):
        """C = (K_xx coefficient of T) G - (K_xx coefficient of G) T; it keeps no H_x and no K_xx"""
        tk, gk = S["T"][("K", (0, 2))], S["G"][("K", (0, 2))]
        C, size = {}, max(np.abs(v).max() for v in S["G"].values()) * np.abs(tk).max()
        for fd in set(S["G"]) | set(S["T"]):
            c = tk * S["G"].get(fd, 0) - gk * S["T"].get(fd, 0)
            if fd in (("K", (0, 2)), ("H1", (0, 1)), ("H2", (0, 1))):
                assert np.abs(c).max() <= 1e-9 * size, ("C keeps", fd, np.abs(c).max() / size)
                continue
            C[fd] = c
        S["C"] = C
        return S

    def prepare(p, x):
        """the lambda-independent part at x: {equation: {(field, (a, b)): Toeplitz matrix}}"""
        if x not in p._pre:
            raise KeyError(x)
        return p._pre[x]

    def toeplitz(p, S, rows, keep):
        Nt = p.bg.Nt
        out = {}
        for name in keep:
            out[name] = {}
            for (f, d), c in S[name].items():
                h = np.fft.fft(c) / Nt
                diff = rows[name][:, None] - p.harm[f][None, :]
                out[name][(f, d)] = np.where(np.abs(diff) < Nt // 2, h[diff % Nt], 0)
        return out

    def precompute(p, xs):
        """background and Toeplitz blocks at the points xs (real, increasing, or complex near 1)"""
        new = [x for x in xs if x not in p._pre]
        if not new:
            return
        rows = {"E1": p.mE, "E2": p.mE, "C": p.mE, "W": p.mE if p.mutate == "parity" else p.mO}
        for x, (v, vx) in p.bg.fields(new).items():
            S = p.combine(p.samples(("E1", "E2", "G", "T", "W"), x, v, vx))
            p._pre[x] = p.toeplitz(S, rows, ("E1", "E2", "C", "W"))

    # ---------------------------------------------------------------- the first order system
    def matrix(p, x, lam):
        """A with y' = A y, y = (H1, H2, K, chi, z)"""
        T = p._pre[x]
        sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(("H1", "H2", "K", "chi", "z"))}
        nE, nO, dim = p.nE, p.nO, p.dim
        power = lambda f, a: (1j * p.om * p.harm[f] + lam) ** a

        def apply(M, f, a):
            return M * power(f, a)[None, :] if a else M

        # K_x = k from C
        Ck = np.zeros((nE, nE), complex)
        rest = np.zeros((nE, dim), complex)
        for (f, (a, b)), M in T["C"].items():
            if b == 0:
                rest[:, sl[f]] += apply(M, f, a)
            elif f == "K":
                Ck += apply(M, f, a)
            else:
                assert f == "chi" and b == 1, (f, a, b)
                rest[:, sl["z"]] += apply(M, f, a)
        k = -np.linalg.solve(Ck, rest)                                   # (nE, dim)
        # H1_x, H2_x from E1, E2
        hm = np.zeros((2 * nE, 2 * nE), complex)
        hr = np.zeros((2 * nE, dim), complex)
        for i, name in enumerate(("E1", "E2")):
            row = slice(i * nE, (i + 1) * nE)
            for (f, (a, b)), M in T[name].items():
                if b == 0:
                    hr[row, sl[f]] += apply(M, f, a)
                elif f in ("H1", "H2"):
                    assert b == 1 and a == 0, (name, f, a, b)
                    col = slice(0, nE) if f == "H1" else slice(nE, 2 * nE)
                    hm[row, col] += M
                elif f == "K":
                    assert b == 1 and a == 0, (name, f, a, b)
                    hr[row] += M @ k
                else:
                    assert f == "chi" and b == 1 and a == 0, (name, f, a, b)
                    hr[row, sl["z"]] += M
        h = -np.linalg.solve(hm, hr)                                     # (2 nE, dim)
        # z_x from the field equation
        nW = next(iter(T["W"].values())).shape[0]
        zz = np.zeros((nW, nO), complex)
        zr = np.zeros((nW, dim), complex)
        for (f, (a, b)), M in T["W"].items():
            if b == 0:
                zr[:, sl[f]] += apply(M, f, a)
            elif f == "chi" and b == 2:
                zz += M
            elif f == "chi":
                zr[:, sl["z"]] += apply(M, f, a)
            elif f == "K":
                assert b == 1
                zr += apply(M, f, a) @ k
            else:
                assert b == 1, (f, a, b)
                zr += apply(M, f, a) @ (h[:nE] if f == "H1" else h[nE:])
        A = np.zeros((dim, dim), complex)
        A[sl["H1"]], A[sl["H2"]] = h[:nE], h[nE:]
        A[sl["K"]] = k
        A[sl["chi"], sl["z"]] = np.eye(nO)
        A[sl["z"]] = -np.linalg.solve(zz, zr)
        return A

    # ---------------------------------------------------------------- the two ends
    def grid_centre(p):
        """x0 ... xm: steps even in ln x up to 0.05, then in x"""
        a = np.exp(np.linspace(np.log(p.x0), np.log(0.05), int(np.ceil(np.log(0.05 / p.x0) / (25 * p.h))) + 1))
        b = np.linspace(0.05, p.xm, int(np.ceil((p.xm - 0.05) / p.h)) + 1)
        pts = np.concatenate([a, b[1:]])
        pts[0], pts[len(a) - 1], pts[-1] = p.x0, 0.05, p.xm
        p.na = len(a)
        return pts

    def grid_cone(p):
        """1 - us down to xm"""
        return np.linspace(1 - p.us, p.xm, int(np.ceil((1 - p.us - p.xm) / p.h)) + 1)

    def points(p, g, na=0):
        pts = []
        for i, (a, b) in enumerate(zip(g[:-1], g[1:])):
            pts += [a, np.exp((np.log(a) + np.log(b)) / 2) if i < na - 1 else (a + b) / 2, b]
        return sorted({float(v) for v in pts})

    def build(p):
        p.gc, p.gs = p.grid_centre(), p.grid_cone()
        p.precompute(p.points(p.gc, p.na))
        p.precompute(p.points(p.gs))
        theta = 2 * np.pi * np.arange(p.ncirc) / p.ncirc
        p.circle = p.rho * np.exp(1j * theta)
        p.precompute([complex(1 - u) for u in p.circle])

    def rk4(p, g, Y, lam, record=False):
        path = [Y]
        for a, b in zip(g[:-1], g[1:]):
            a, b = float(a), float(b)
            mid = (a + b) / 2 if a < b else (b + a) / 2
            h = b - a
            A0, Am, A1 = p.matrix(a, lam), p.matrix(mid, lam), p.matrix(b, lam)
            k1 = A0 @ Y
            k2 = Am @ (Y + h / 2 * k1)
            k3 = Am @ (Y + h / 2 * k2)
            k4 = A1 @ (Y + h * k3)
            Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            if record:
                path.append(Y)
        return (Y, path) if record else Y

    @staticmethod
    def kernel(B, count, fixed):
        """a basis of the kernel of B (rank dim - count) that is analytic in lambda: the rows and dependent columns in
        `fixed` are chosen once, by pivoted QR"""
        dim = B.shape[0]
        rank = dim - count
        if "rows" not in fixed:
            from scipy.linalg import qr
            sv = np.linalg.svd(B, compute_uv=False)
            fixed["gap"] = (sv[rank - 1] / sv[0], sv[rank] / sv[0] if rank < dim else 0.0)
            cols = qr(B, pivoting=True, mode="r")[1]
            dep = np.sort(cols[:rank])
            rows = np.sort(qr(B[:, dep].conj().T, pivoting=True, mode="r")[1][:rank])
            fixed.update(rows=rows, dep=dep, free=np.setdiff1d(np.arange(dim), dep))
        rows, dep, free = fixed["rows"], fixed["dep"], fixed["free"]
        N = np.zeros((dim, count), complex)
        N[free, np.arange(count)] = 1
        N[dep] = -np.linalg.solve(B[np.ix_(rows, dep)], B[np.ix_(rows, free)])
        return N

    def expo(p):
        """the powers of x the fields start with at the centre"""
        l = p.l
        return np.repeat([l + 1.0, l, l, l, l - 1.0], p.sizes)

    def centre_matrix(p, x, lam):
        """B with d yhat / d ln x = B yhat, where y = x^expo yhat"""
        e = p.expo()
        scale = x ** (e - p.l)
        return x * p.matrix(x, lam) * scale[None, :] / scale[:, None] - np.diag(e)

    def centre_start(p, lam, fixed):
        """yhat at x0: the invariant subspace of the exponents near zero.  The truncation in tau leaves a small Jordan
        coupling among them, so this is not the plain kernel; the count of exponents stays exact"""
        from scipy.linalg import schur
        B = p.centre_matrix(p.x0, lam)
        T, Q, count = schur(B, output="complex", sort=lambda v: v.real > -1.0)
        assert count == p.nE + p.nO, ("regular exponents at the centre", count, p.nE + p.nO)
        Q = Q[:, :count]
        if "W" not in fixed:                                     # fixed once, so the basis is analytic in lambda
            fixed["W"] = Q
            ev = np.sort(np.diag(T).real)
            fixed["gap"] = (ev[-count], ev[-count - 1])
        return Q @ np.linalg.inv(fixed["W"].conj().T @ Q)

    def centre_leg(p, lam, fixed, record=False):
        """from x0 to 0.05 in ln x with the scaled unknowns, then to xm in x"""
        Yh = p.centre_start(lam, fixed)
        i = p.na - 1
        s = np.log(p.gc[:p.na])
        path = [Yh]
        for a, b, xa, xb in zip(s[:-1], s[1:], p.gc[:i], p.gc[1:p.na]):
            h = b - a
            xm = float(np.exp((a + b) / 2))
            B0, Bm, B1 = p.centre_matrix(float(xa), lam), p.centre_matrix(xm, lam), p.centre_matrix(float(xb), lam)
            k1 = B0 @ Yh
            k2 = Bm @ (Yh + h / 2 * k1)
            k3 = Bm @ (Yh + h / 2 * k2)
            k4 = B1 @ (Yh + h * k3)
            Yh = Yh + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            path.append(Yh)
        e = p.expo()
        inner = [float(x) ** e[:, None] * Y for x, Y in zip(p.gc[:p.na], path)]
        out = p.rk4(p.gc[i:], inner[-1], lam, record)
        if record:
            return out[0], inner[:-1] + out[1]
        return out

    def cone_start(p, lam, fixed, mutate_series=False):
        """the regular solutions at x = 1 - us, from the series"""
        Bs = np.stack([-u * p.matrix(complex(1 - u), lam) for u in p.circle])    # u dy/du = B y
        Bk = np.fft.fft(Bs, axis=0)[:p.ku + 1] / p.ncirc / (p.rho ** np.arange(p.ku + 1))[:, None, None]
        count = p.dim - (p.nE + p.nO)
        Y = [p.kernel(Bk[0], count, fixed)]
        I = np.eye(p.dim)
        for k in range(1, p.ku + 1):
            rhs = sum(Bk[j] @ Y[k - j] for j in range(1, k + 1))
            Y.append(np.linalg.solve(k * I - Bk[0], rhs))
        total = sum(Y[k] * p.us ** k for k in range(p.ku + 1))
        fixed["tail"] = max(np.abs(Y[k]).max() * p.us ** k for k in (p.ku - 1, p.ku)) / np.abs(total).max()
        fixed["series"] = Y
        return total

    # ---------------------------------------------------------------- matching
    def matching(p, lam, fixed, record=False):
        fc = fixed.setdefault("c", {})
        Ys0 = p.cone_start(lam, fixed.setdefault("s", {}))
        if p.mutate == "cone":                                   # no series: the start at the cone is not the regular one
            Ys0 = np.zeros_like(Ys0)
            Ys0[fixed["s"]["free"], np.arange(Ys0.shape[1])] = 1
        c = p.centre_leg(lam, fc, record)
        s = p.rk4(p.gs, Ys0, lam, record)
        if record:
            (Yc, pc), (Ys, ps) = c, s
        else:
            Yc, Ys = c, s
        if "wc" not in fixed:                                    # weights chosen once: M stays analytic in lambda
            fixed["wr"] = 1.0 / np.maximum(np.abs(np.concatenate([Yc, Ys], axis=1)).max(axis=1), 1e-300)
            fixed["wc"] = 1.0 / np.abs(np.concatenate([Yc, Ys], axis=1) * fixed["wr"][:, None]).max(axis=0)
        M = np.concatenate([Yc, Ys], axis=1) * fixed["wr"][:, None] * fixed["wc"][None, :]
        return (M, pc, ps) if record else M

    def solve(p, guess, fixed=None, tol=1e-8, maxit=20, say=None, dl=1e-6):
        """successive linear problems (Ruhe 1973): the step is the smallest delta with (M + delta M') w = 0"""
        from scipy.linalg import eig
        fixed = {} if fixed is None else fixed
        lam = complex(guess)
        for it in range(maxit):
            M = p.matching(lam, fixed)
            dM = (p.matching(lam + dl, fixed) - M) / dl
            with np.errstate(all="ignore"):
                ev = eig(M, -dM, right=False)
            ev = ev[np.isfinite(ev)]
            step = ev[np.argmin(np.abs(ev))]
            if abs(step) > 0.2:
                step *= 0.2 / abs(step)
            lam += step
            if say:
                sv = np.linalg.svd(M, compute_uv=False)
                say(f"  it {it}: lambda {lam.real:+.10f} {lam.imag:+.10f}i  step {abs(step):.2e}  "
                    f"sigma_min/sigma_max before {sv[-1] / sv[0]:.2e}, next {sv[-2] / sv[0]:.2e}")
            if abs(step) < tol:
                return lam, True, fixed
        return lam, False, fixed

    # ---------------------------------------------------------------- the mode and the equations not used
    def mode(p, lam, fixed, vector=None):
        """{x: (y, y_x)} along both halves for the null vector of the matching matrix (or a given combination)"""
        M, pc, ps = p.matching(lam, fixed, record=True)
        if vector is None:
            u, sv, vh = np.linalg.svd(M)
            vector = vh[-1].conj()
            sigma = sv[-1] / sv[0]
        else:
            sigma = None
        w = vector * fixed["wc"]
        nc = pc[0].shape[1]
        cen = {float(x): Y @ w[:nc] for x, Y in zip(p.gc, pc)}
        con = {float(x): -(Y @ w[nc:]) for x, Y in zip(p.gs, ps)}
        return cen, con, sigma

    def unused_residuals(p, lam, sol, xs):
        """max over xs of |E| / (sum of the sizes of its terms), for the three equations the solve does not use"""
        worst = {k: 0.0 for k in CHECK}
        sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(("H1", "H2", "K", "chi", "z"))}
        keys = sorted(sol)
        for want in xs:
            x = min(keys, key=lambda k: abs(k - want))
            d = 1e-4
            p.precompute([float(x - d)])
            p.precompute([float(x + d)])
            p.precompute([float(x)])
            y = sol[x]
            A = p.matrix(x, lam)
            y1 = A @ y
            Ad = (p.matrix(x + d, lam) - p.matrix(x - d, lam)) / (2 * d)
            y2 = Ad @ y + A @ y1
            v, vx = p.bg.fields([x])[x]
            S = p.samples(tuple(CHECK), x, v, vx)
            for name in CHECK:
                rows = np.arange(-4 * p.J - 2, 4 * p.J + 3, 2)
                total, size = 0, 0.0
                for (f, (a, b)), c in S[name].items():
                    Nt = p.bg.Nt
                    hh = np.fft.fft(c) / Nt
                    diff = rows[:, None] - p.harm[f][None, :]
                    T = np.where(np.abs(diff) < Nt // 2, hh[diff % Nt], 0)
                    base = (y, y1, y2)[b][sl[f]]
                    term = T @ (base * (1j * p.om * p.harm[f] + lam) ** a)
                    total = total + term
                    size += np.linalg.norm(term)
                inner = np.abs(rows) <= max(2 * p.J - 4, 0)             # harmonics away from the truncation edge
                worst[name] = max(worst[name], float(np.linalg.norm(total[inner]) / max(size, 1e-300)))
        return worst


def options(argv):
    args = [v for v in argv if not v.startswith("--")]
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    return args, kw


if __name__ == "__main__":
    args, kw = options(sys.argv[1:])
    T0 = time.time()
    say = lambda *v: print(f"[{time.time() - T0:6.0f} s]", *v, flush=True)
    if args[0] == "solve":
        bg = Background(args[1])
        opt = {k: float(kw[k]) for k in ("xm", "us", "rho", "h", "x0") if k in kw}
        opt.update({k: int(kw[k]) for k in ("ku", "ncirc") if k in kw})
        p = Problem(bg, int(kw.get("l", 2)), J=int(kw.get("J", 12)), mutate=kw.get("mutate"), **opt)
        say(f"D {bg.D} M {bg.M}, l {p.l}, J {p.J}, dim {p.dim}")
        p.build()
        say("coefficients ready")
        g = [float(v) for v in kw["guess"].split(",")]
        lam, ok, fixed = p.solve(complex(*g), say=say)
        say(f"lambda {lam.real:+.8f} {lam.imag:+.8f}i  converged {ok}; rank gap centre {fixed['c']['gap']}, cone {fixed['s']['gap']}, series tail {fixed['s']['tail']:.1e}")
        cen, con, sigma = p.mode(lam, fixed)
        say(f"sigma_min/sigma_max {sigma:.2e}")
        say("unused equations, centre side", p.unused_residuals(lam, cen, (0.1, 0.3, p.xm)))
        say("unused equations, cone side", p.unused_residuals(lam, con, (p.xm, 0.7, 0.85)))
        sys.exit(0 if ok else 1)
    sys.exit(__doc__)
