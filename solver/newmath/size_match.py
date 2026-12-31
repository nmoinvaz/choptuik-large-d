#!/usr/bin/env python3
"""The cubic size term of the l = 2 out-of-round mode by matching from the centre and the light cone with sources (#1335).

cone_match.py finds the l = 2 mode e^{lam tau} f1(tau, x) by regular solutions from both ends matched in the middle.  Here the
second and third order of the amplitude expansion are solved the same way: the equations at order k are the linear ones with
sources, the sources are the residual of size_term.py (jets, Cauchy sums over the amplitudes) on the lower orders, and each leg
carries a particular solution beside its homogeneous ones.

    python3 size_match.py first STATE --J=12        first order: the mode and its residual in the nonlinear equations
python3 size_match.py chain STATE --J=16 --ku=36 --guess=-0.0174+0.5374j --work=DIR --out=FILE.json
                                                the whole chain: orders 2 and 3, c, the period shift, the controls
python3 size_match.py verify STATE --J=12 --work=DIR [--ncirc=72 --tol=1e-12 --tol2=5e-3 --tol3=1e-2] [--mutate=notie|drop11|drop20|droppiece|nothird|pole10|wrong_lambda|wrong_null|scale2]
                                                the checks of the chain; each mutation must make it exit 1 with a FAIL line
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_match as cm  # noqa: E402
import size_term as st  # noqa: E402
from cone_match_bg import Background  # noqa: E402


def even(n):
    return int(n) + (int(n) % 2)


# ---------------------------------------------------------------------------------------------------------- x derivatives
def fd_weights(xs, x0, order):
    """weights w with sum w_i f(xs_i) = f^(order)(x0) for the polynomial through the nodes xs (Fornberg 1988)"""
    n = len(xs)
    c = np.zeros((n, order + 1))
    c1, c4 = 1.0, xs[0] - x0
    c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, order)
        c2, c5, c4 = 1.0, c4, xs[i] - x0
        for j in range(i):
            c3 = xs[i] - xs[j]
            c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c[:, order]


def derivative(xs, F, order=1, width=9):
    """d^order F / dx at every node of the sorted node array xs; F has the node axis first.  A polynomial through the `width`
    nodes nearest to each node (one-sided at the ends of the array)"""
    n = len(xs)
    out = np.zeros_like(F)
    for i in range(n):
        lo = min(max(i - width // 2, 0), n - width)
        idx = np.arange(lo, lo + width)
        w = fd_weights(xs[idx], xs[i], order)
        out[i] = np.tensordot(w, F[idx], axes=(0, 0))
    return out


# ---------------------------------------------------------------------------------------------------------- the mode
class Mode:
    """the first order mode on the nodes of a cone_match.Problem: y = (H1, H2, K, chi, z) in harmonics of tau at each node"""

    def __init__(m, bg, l=2, J=12, h=2e-3, us=0.15, ku=36, guess=None, tol=1e-12, **kw):
        m.bg, m.l, m.J = bg, l, J
        p = m.p = cm.Problem(bg, l, J=J, h=h, us=us, ku=ku, **kw)
        p.build()
        lam, ok, fixed = p.solve(guess, tol=tol)
        assert ok, "no eigenvalue"
        m.lam, m.fixed = lam, fixed
        M, pc, ps = p.matching(lam, fixed, record=True)
        u, sv, vh = np.linalg.svd(M)
        vec = vh[-1].conj()
        nc = pc[-1][1].shape[1]
        m.sigma = sv[-1] / sv[0]
        yc, _ = unwind(pc, vec[:nc])
        ys, m.w0 = unwind(ps, -vec[nc:])
        m.nodes = {**ys, **yc}
        m.xs = np.array(sorted(m.nodes))
        m.y = np.array([m.nodes[x] for x in m.xs])

    def derivs(m, i, width=9):
        """y, y_x, y_xx at node i: y_x = A y, y_xx by a stencil on y_x"""
        p = m.p
        lo = min(max(i - width // 2, 0), len(m.xs) - width)
        idx = np.arange(lo, lo + width)
        yx = np.array([p.matrix(float(m.xs[k]), m.lam) @ m.y[k] for k in idx])
        w = fd_weights(m.xs[idx], m.xs[i], 1)
        return m.y[i], yx[i - lo], w @ yx


def unwind(path, w):
    """{x: y} along a leg for the combination w of the columns at its end, and the combination at its start"""
    out = {}
    for x, Y, T in path[::-1]:
        out.setdefault(float(x), Y @ w)
        if T is not None:
            w = T @ w
    return out, w


# ---------------------------------------------------------------------------------------------------------- sourced legs
def split_rows(p, s):
    """the stacked row source (E1, E2, C: nE each; W: nO) as four vectors"""
    nE, nO = p.nE, p.nO
    return s[:nE], s[nE:2 * nE], s[2 * nE:3 * nE], s[3 * nE:3 * nE + nO]


def matrix_b(p, x, nu, s=None):
    """A and b of y' = A y + b at x for the rows E1, E2, C, W with the sources s (stacked): terms + s = 0, as
    cone_match.Problem.matrix with one more column that carries the sources"""
    T = p._pre[x]
    sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(("H1", "H2", "K", "chi", "z"))}
    nE, nO, dim = p.nE, p.nO, p.dim
    power = lambda f, a: (1j * p.om * p.harm[f] + nu) ** a

    def apply(M, f, a):
        return M * power(f, a)[None, :] if a else M

    sE1, sE2, sC, sW = split_rows(p, s) if s is not None else (0, 0, 0, 0)
    Ck = np.zeros((nE, nE), complex)
    rest = np.zeros((nE, dim + 1), complex)
    rest[:, dim] = sC
    for (f, (a, b)), M in T["C"].items():
        if b == 0:
            rest[:, sl[f]] += apply(M, f, a)
        elif f == "K":
            Ck += apply(M, f, a)
        else:
            rest[:, sl["z"]] += apply(M, f, a)
    k = -np.linalg.solve(Ck, rest)
    hm = np.zeros((2 * nE, 2 * nE), complex)
    hr = np.zeros((2 * nE, dim + 1), complex)
    hr[:nE, dim], hr[nE:, dim] = sE1, sE2
    for i, name in enumerate(("E1", "E2")):
        row = slice(i * nE, (i + 1) * nE)
        for (f, (a, b)), M in T[name].items():
            if b == 0:
                hr[row, sl[f]] += apply(M, f, a)
            elif f in ("H1", "H2"):
                hm[row, slice(0, nE) if f == "H1" else slice(nE, 2 * nE)] += M
            elif f == "K":
                hr[row] += M @ k
            else:
                hr[row, sl["z"]] += M
    h = -np.linalg.solve(hm, hr)
    nW = next(iter(T["W"].values())).shape[0]
    zz = np.zeros((nW, nO), complex)
    zr = np.zeros((nW, dim + 1), complex)
    zr[:, dim] = sW
    for (f, (a, b)), M in T["W"].items():
        if b == 0:
            zr[:, sl[f]] += apply(M, f, a)
        elif f == "chi" and b == 2:
            zz += M
        elif f == "chi":
            zr[:, sl["z"]] += apply(M, f, a)
        elif f == "K":
            zr += apply(M, f, a) @ k
        else:
            zr += apply(M, f, a) @ (h[:nE] if f == "H1" else h[nE:])
    zrow = -np.linalg.solve(zz, zr)
    A = np.zeros((dim, dim), complex)
    b = np.zeros(dim, complex)
    for f, blk in (("H1", h[:nE]), ("H2", h[nE:]), ("K", k), ("z", zrow)):
        A[sl[f]] = blk[:, :dim]
        b[sl[f]] = blk[:, dim]
    A[sl["chi"], sl["z"]] = np.eye(nO)
    return A, b


def rows_of(p, x, nu, y, yx, s=None):
    """the four rows E1, E2, C, W at x of the stored blocks, for y and its x derivative yx = y' (terms + s):
    {row: vector}.  The rows hold no second x derivative except chi_xx = z_x"""
    T = p._pre[x]
    sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(("H1", "H2", "K", "chi", "z"))}
    out = {}
    for name in ("E1", "E2", "C", "W"):
        r = 0
        for (f, (a, b)), M in T[name].items():
            if f == "chi":
                v = (y[sl["chi"]], y[sl["z"]], yx[sl["z"]])[b]
            else:
                assert b <= 1, (name, f, a, b)
                v = (y, yx)[b][sl[f]]
            r = r + M @ ((1j * p.om * p.harm[f] + nu) ** a * v)
        out[name] = r
    if s is not None:
        for name, v in zip(("E1", "E2", "C", "W"), split_rows(p, s)):
            out[name] = out[name] + v
    return out


class Interp:
    """a smooth function of x known at nodes, evaluated by a polynomial through the nearest `width` nodes"""

    def __init__(s, xs, vals, width=8):
        s.xs, s.vals, s.width = np.asarray(xs), np.asarray(vals), width

    def __call__(s, x):
        i = int(np.searchsorted(s.xs, x))
        if i < len(s.xs) and s.xs[i] == x:
            return s.vals[i]
        lo = min(max(i - s.width // 2, 0), len(s.xs) - s.width)
        idx = np.arange(lo, lo + s.width)
        return fd_weights(s.xs[idx], x, 0) @ s.vals[idx]


def rk4_src(p, g, Z, abfun, fixed, path, log=False, first=0):
    """RK4 along g of Z' = A Z + b e_last^T for Z = [Y | yp] (in ln x when log); only Y is renormalised; path collects
    (x, Y, T or None, yp).  abfun(x) returns A and b"""
    for i, (a, b) in enumerate(zip(g[:-1], g[1:])):
        a, b = float(a), float(b)
        mid = float(np.exp((np.log(a) + np.log(b)) / 2)) if log else (a + b) / 2
        h = np.log(b / a) if log else b - a

        def f(x, Z):
            A, bb = abfun(x)
            out = A @ Z
            out[:, -1] += bb
            return out
        k1 = f(a, Z)
        k2 = f(mid, Z + h / 2 * k1)
        k3 = f(mid, Z + h / 2 * k2)
        k4 = f(b, Z + h * k3)
        Z = Z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        T = None
        if (i + 1) % p.every == 0 or i == len(g) - 2:
            Y, T = p.renormalise(Z[:, :-1], fixed, ("n", first + i))
            Z = np.concatenate([Y, Z[:, -1:]], axis=1)
        path.append((b, Z[:, :-1], T, Z[:, -1]))
    return Z


def centre_leg_src(p, nu, fixed, ab):
    """from x0 to xm with the sources of ab(x) = (A, b); yp = 0 at x0"""
    e, i = p.expo(), p.na - 1
    Y, T = p.renormalise(p.centre_start(nu, fixed), fixed, "start")
    Z = np.concatenate([Y, np.zeros((p.dim, 1), complex)], axis=1)
    path = [(float(p.gc[0]), Y, T, Z[:, -1])]
    scale = lambda x: float(x) ** (e[None, :] - e[:, None])

    def logab(x):
        A, b = ab(x)
        return x * A * scale(x) - np.diag(e), x * float(x) ** (-e) * b
    Z = rk4_src(p, p.gc[:p.na], Z, logab, fixed, path, log=True)
    path = [(x, float(x) ** e[:, None] * V, T, float(x) ** e * yp) for x, V, T, yp in path]
    Y, T = p.renormalise(path[-1][1], fixed, "join")
    x = path[-1][0]
    Z = np.concatenate([Y, path[-1][3][:, None]], axis=1)
    path.append((x, Y, T, Z[:, -1]))
    Z = rk4_src(p, p.gc[i:], Z, ab, fixed, path, first=i)
    return Z, path


def cone_series_src(p, nu, fixed, bcirc, solv=None):
    """the regular series at x = 1 with the source series: the homogeneous Y_k of Problem.cone_start and the particular
    y_k from (k - B_0) y_k = sum_j B_j y_(k-j) + b~_k, b~ = -u b, from b at the circle points"""
    Bs = np.stack([-u * p.matrix(complex(1 - u), nu) for u in p.circle])
    pw = (p.rho ** np.arange(p.ku + 1))[:, None, None]
    Bk = np.fft.fft(Bs, axis=0)[:p.ku + 1] / p.ncirc / pw
    total = p.cone_start(nu, fixed)
    yp = [np.zeros(p.dim, complex) for _ in range(p.ku + 1)]
    if bcirc is not None:
        bt = np.fft.fft(-p.circle[:, None] * bcirc, axis=0)[:p.ku + 1] / p.ncirc / pw[:, :, 0]
        I = np.eye(p.dim)
        y0, _, _, _ = np.linalg.lstsq(Bk[0], -bt[0], rcond=1e-10)
        yp[0] = y0
        lost = np.abs(Bk[0] @ y0 + bt[0]).max() / max(np.abs(bt[0]).max(), 1e-300)
        if solv is not None:
            solv.append(lost)
        for k in range(1, p.ku + 1):
            rhs = sum(Bk[j] @ yp[k - j] for j in range(1, k + 1)) + bt[k]
            yp[k] = np.linalg.solve(k * I - Bk[0], rhs)
    return total, yp


def cone_leg_src(p, nu, fixed, ab, bcirc):
    total, yp = cone_series_src(p, nu, fixed, bcirc)
    ypu = sum(yp[k] * p.us ** k for k in range(p.ku + 1))
    Y, T = p.renormalise(total, fixed, "start")
    Z = np.concatenate([Y, ypu[:, None]], axis=1)
    path = [(float(p.gs[0]), Y, T, ypu)]
    Z = rk4_src(p, p.gs, Z, ab, fixed, path)
    return Z, path, yp


def unwind_src(path, w):
    """{x: y} along a leg for the combination w of the columns at its end (y = Y w + yp) and the combination at its start"""
    out = {}
    for x, Y, T, yp in path[::-1]:
        out.setdefault(float(x), Y @ w + yp)
        if T is not None:
            w = T @ w
    return out, w


class Solved:
    """the solution of A y' = A y + b regular at both ends, on the nodes of the legs, and the cone series"""

    def __init__(m, p, nu, fixed, ab_c, ab_s, bcirc):
        m.p, m.nu, m.fixed = p, nu, fixed
        Zc, pc = centre_leg_src(p, nu, fixed.setdefault("c", {}), ab_c)
        Zs, ps, ypk = cone_leg_src(p, nu, fixed.setdefault("s", {}), ab_s, bcirc)
        m.M = np.concatenate([Zc[:, :-1], Zs[:, :-1]], axis=1)
        m.rhs = Zs[:, -1] - Zc[:, -1]
        m.sing = np.linalg.svd(m.M, compute_uv=False)
        u = np.linalg.solve(m.M, m.rhs)
        nc = Zc.shape[1] - 1
        m.pc, m.ps, m.nc = pc, ps, nc
        yc, _ = unwind_src(pc, u[:nc])
        ys, m.w0 = unwind_src(ps, -u[nc:])
        m.nodes = {**ys, **yc}
        m.xs = np.array(sorted(m.nodes))
        m.y = np.array([m.nodes[x] for x in m.xs])
        m.cone_coef = [fixed["s"]["series"][k] @ m.w0 + ypk[k] for k in range(len(ypk))]

    def __getstate__(m):
        return {k: v for k, v in m.__dict__.items() if k not in ("p", "fixed", "M", "rhs", "nodes", "pc", "ps")}

    def bind(m, p):
        m.p = p
        return m

    def at_cone(m, u):
        """y(1 - u) and y_x from the series, u complex or real (|u| up to the series' radius)"""
        c = m.cone_coef
        y = sum(c[k] * u ** k for k in range(len(c)))
        yu = sum(k * c[k] * u ** (k - 1) for k in range(1, len(c)))
        yuu = sum(k * (k - 1) * c[k] * u ** (k - 2) for k in range(2, len(c)))
        return y, -yu, yuu


# ---------------------------------------------------------------------------------------------------------- fields to slots
def embed(vec, harm, Nt):
    """harmonics (…, nh) at the integers harm to the values at the Nt points of a period"""
    arr = np.zeros(vec.shape[:-1] + (Nt,), complex)
    arr[..., harm % Nt] = vec
    return np.fft.ifft(arr, axis=-1) * Nt


def mode_slots(p, lam, x, y, yx, yxx, tie=True):
    """{field: (6, Ntau)} the slots in the frame t = -1 of the fields of a mode y with first and second x derivatives, e^(lam tau)
    factored out; fields H0 (tied), H1, H2, K, chi.  y, yx, yxx are (dim,) vectors of the blocks (H1, H2, K, chi, z)"""
    q = p.q
    sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(("H1", "H2", "K", "chi", "z"))}
    om = p.om
    out = {}
    base = {}
    for f in ("H1", "H2", "K", "chi"):
        h = p.harm[f]
        nu = lam + 1j * om * h
        if f == "chi":
            fx, fxx = y[sl["z"]], yx[sl["z"]]
        else:
            fx, fxx = yx[sl[f]], yxx[sl[f]]
        s = st.slots(y[sl[f]], fx, fxx, nu, x)
        base[f] = s
        out[f] = embed(s, h, p.bg.Nt)
    out["H0"] = embed(base["H2"] + (q - 1) * base["K"], p.harm["H2"], p.bg.Nt)
    return out


def residual_of(bgd, x, fieldsets, th, Ys, P, q, ls, mutate=None):
    """the projected residual {l: {name: (E, Ntau)}} of sum_j coef_j F_j; fieldsets = [(coef (E,), {field: {l: (6, Ntau)}})]"""
    parts = {f: {} for f in st.FIELDS5}
    for coef, F in fieldsets:
        for f, byl in F.items():
            for l, s in byl.items():
                add = coef[:, None, None] * s[None]
                parts[f][l] = parts[f][l] + add if l in parts[f] else add
    return st.residual_projected(bgd, x, parts, th, Ys, P, q, ls, mutate)


def first_check(mode, xs, nth=8, E=8, rho=1e-2, lam_off=0.0, inband=False):
    """the order 1 coefficient of the nonlinear residual of eps f1 at the nodes nearest xs: {x: {name: max over l = 2 rows}},
    over the harmonics |m| <= J only when inband"""
    p = mode.p
    q = p.q
    th, wt, Ys, P = st.projectors(q, nth, [0, 2, 4])
    eps = rho * np.exp(2j * np.pi * np.arange(E) / E)
    out = {}
    for x in xs:
        i = int(np.argmin(np.abs(mode.xs - x)))
        y, yx, yxx = mode.derivs(i)
        F = mode_slots(p, mode.lam + lam_off, float(mode.xs[i]), y, yx, yxx)
        _, _, bgd = st.background_dict(p.bg, float(mode.xs[i]))
        pr = residual_of(bgd, float(mode.xs[i]), [(eps, {f: {2: s} for f, s in F.items()})], th, Ys, P, q, [2])[2]
        out[float(mode.xs[i])] = {name: lowmax(st.cauchy(v, 1, rho), p.J) if inband else float(np.abs(st.cauchy(v, 1, rho)).max())
                                  for name, v in pr.items()}
    return out


class Source:
    """b(x) of y' = A y + b from its values at the nodes xs (sorted): in ln x on the centre's log grid after the scaling
    x^(1-e) that the log leg uses, in x beyond.  bcirc(u) is a callable for the cone circle"""

    def __init__(s, p, xs, bn, width=8):
        s.p, s.e = p, p.expo()
        s.xa = float(p.gc[p.na - 1])
        lg = xs <= s.xa * (1 + 1e-12)
        sc = xs[lg][:, None] ** (1 - s.e[None, :])
        s.lo = Interp(np.log(xs[lg]), bn[lg] * sc, width)
        s.hi = Interp(xs[~lg], bn[~lg], width)

    def __call__(s, x):
        if x <= s.xa * (1 + 1e-12):
            return s.lo(np.log(x)) * float(x) ** (s.e - 1)
        return s.hi(x)


# ---------------------------------------------------------------------------------------------------------- order 2 sources
def ring2(N, rho):
    """the amplitudes (e1, e2) on an N x N torus of radius rho, flattened with e1 slow"""
    e = rho * np.exp(2j * np.pi * np.arange(N) / N)
    return np.repeat(e, N), np.tile(e, N)


def cauchy2(vals, N, a, b, rho):
    """the coefficient of e1^a e2^b from vals (N * N, ...) on ring2"""
    v = vals.reshape((N, N) + vals.shape[1:])
    return np.einsum("i,j,ij...->...", np.exp(-2j * np.pi * a * np.arange(N) / N), np.exp(-2j * np.pi * b * np.arange(N) / N),
                     v) / N ** 2 / rho ** (a + b)


def conj_slots(F):
    """the slots of the conjugate field of a mode with slots F: conj(F) for real x"""
    return {f: s.conj() for f, s in F.items()}


def order_two(bgd, x, F1, F2, th, Ys, P, q, ls, N=4, rho=0.02, orders=((2, 0), (1, 1))):
    """{(a, b): {l: {name: (Nt,)}}} the coefficients of e1^a e2^b of the nonlinear residual of e1 F1 + e2 F2 at x;
    F1, F2 = {field: {l: (6, Nt)}}"""
    e1, e2 = ring2(N, rho)
    pr = residual_of(bgd, x, [(e1, F1), (e2, F2)], th, Ys, P, q, ls)
    return {ab: {l: {n: cauchy2(v, N, ab[0], ab[1], rho) for n, v in pr[l].items()} for l in ls} for ab in orders}


def by_l(F, l):
    return {f: {l: s} for f, s in F.items()}


def hs_slots(h, nu, x, hx, hxx, om, Nt):
    """slots of the field with values h(tau_j) (Nt,), x derivatives hx, hxx, factor e^(nu tau): {H0: (6, Nt)}"""
    m = np.fft.fftfreq(Nt, 1.0 / Nt)
    c = lambda a: np.fft.fft(a) / Nt
    s = st.slots(c(h), c(hx), c(hxx), nu + 1j * om * m, x)
    return np.fft.ifft(s, axis=-1) * Nt


def linear_h0(bgd, x, l, th, Ys, P, q, E=6, rho=1e-2):
    """{name: {("H0", slot): (Nt,)}} the derivative of the projected residual with respect to each slot of H0, by a Cauchy sum
    (st.linear_slots steps along the imaginary axis, which fails for complex x)"""
    Nt = len(bgd["al_00"])
    ring = rho * np.exp(2j * np.pi * np.arange(E) / E)
    parts = {f: {l: np.zeros((6 * E, 6, Nt), complex)} for f in st.FIELDS5}
    for s in range(6):
        parts["H0"][l][s * E + np.arange(E), s] = ring[:, None]
    out = st.residual_projected(bgd, x, parts, th, Ys, P, q, [l])[l]
    return {n: {("H0", s): st.cauchy(A.reshape(6, E, Nt)[s], 1, rho, axis=0) for s in range(6)} for n, A in out.items()}


def row_sources(p, l, nu, x, S, bgd, lin, tkgk, hs=None, full=False):
    """the stacked row sources (E1, E2, C: harmonics mE; W: mO) for the order coefficient S = {name: (Nt,)} at x.
    For l >= 2 hs = (h, hx, hxx) are the tau_j values of H0 - H2 - (q - 1) K and its x derivatives (-2 S_tl): its effect on
    the rows is added.  lin = linear_slots(tie=False, fields=(H0,)) of the same x"""
    Nt = p.bg.Nt
    R = {n: np.array(S[n], complex) for n in ("tt", "tr", "rr", "W", "trace", "tth", "rth")}
    if hs is not None:
        sl = hs_slots(hs[0], nu, x, hs[1], hs[2], p.om, Nt)
        for n in R:
            R[n] = R[n] + sum(lin[n][("H0", s)] * sl[s] for s in range(6) if ("H0", s) in lin[n])
    al, a = bgd["al_00"], bgd["a_00"]
    G = R["tt"] + al ** 2 / 2 * (-R["tt"] / al ** 2 + R["rr"] / a ** 2 + R["trace"] / x ** 2)
    tk, gk = tkgk
    C = tk * G - gk * R["tr"]
    h = lambda v, m: (np.fft.fft(v) / Nt)[m % Nt]
    out = [h(R["tth"], p.mE), h(R["rth"], p.mE), h(C, p.mE), h(R["W"], p.mO)]
    if full:
        out += [h(G, p.mE), h(R["tr"], p.mE)]
    return np.concatenate(out)


def mode_cone_coef(m):
    """the Taylor coefficients in u = 1 - x of the mode at the cone, (dim,) each"""
    return [Y @ m.w0 for Y in m.fixed["s"]["series"]]


def series_at(c, u):
    """y, y_x, y_xx at x = 1 - u from the coefficients c"""
    k = np.arange(len(c))
    pw = lambda e: np.where(k >= e, u ** np.maximum(k - e, 0), 0)
    C = np.array(c)
    y = pw(0) @ C
    yu = (k * pw(1)) @ C
    yuu = (k * (k - 1) * pw(2)) @ C
    return y, -yu, yuu


class Orders:
    """the order 2 coefficients of the nonlinear residual of e1 f1 + e2 conj(f1) on the nodes of the mode m and the cone circle:
    self.S[(a, b)][l][name] is (n, Nt) over the nodes xs, self.C[...] is (ncirc, Nt) over p.circle; self.lin[l] the linear H0
    slots, self.tk[l] the K_xx coefficients (G, T)"""

    def __init__(s, m, ls=(0, 2, 4), N=4, rho=0.02, nth=8, procs=1):
        s.m, s.ls, s.N, s.rho = m, list(ls), N, rho
        p = m.p
        s.q = p.q
        s.th, s.wt, s.Ys, s.P = st.projectors(p.q, nth, s.ls)
        s.cc = mode_cone_coef(m)
        pts = [("n", i) for i in range(len(m.xs))] + [("c", j) for j in range(len(p.circle))]
        global _JOB
        _JOB = s
        if procs > 1:
            import multiprocessing as mp
            with mp.get_context("fork").Pool(procs) as pool:
                res = pool.map(_orders_job, pts, chunksize=8)
        else:
            res = [_orders_job(t) for t in pts]
        n = len(m.xs)
        s.res = dict(zip(pts, res))

    def static(s, p, l, procs=6):
        """per node and circle point: the background dict, the linear H0 slots (l >= 2) and (K_xx of T, K_xx of G) for the
        Problem p of angular number l"""
        key = ("static", l)
        if key not in s.__dict__:
            global _JOB, _JOBP
            _JOB, _JOBP = s, (p, l)
            pts = [("n", i) for i in range(len(s.m.xs))] + [("c", j) for j in range(len(p.circle))]
            if procs > 1:
                import multiprocessing as mp
                with mp.get_context("fork").Pool(procs) as pool:
                    res = pool.map(_static_job, pts, chunksize=8)
            else:
                res = [_static_job(t) for t in pts]
            s.__dict__[key] = dict(zip(pts, res))
        return s.__dict__[key]

    def stack_cache(s, ab, l):
        if not hasattr(s, "_stack"):
            s._stack = {}
        if (ab, l) not in s._stack:
            s._stack[(ab, l)] = stack_rows(s, l, ab)[0]
        return s._stack[(ab, l)]

    def field_at(s, kind, i):
        m, p = s.m, s.m.p
        if kind == "n":
            x = float(m.xs[i])
            y, yx, yxx = m.derivs(i)
        else:
            x = complex(1 - p.circle[i])
            y, yx, yxx = series_at(s.cc, p.circle[i])
        return x, mode_slots(p, m.lam, x, y, yx, yxx)


def _orders_job(t):
    s = _JOB
    kind, i = t
    p = s.m.p
    x, F = s.field_at(kind, i)
    if kind == "n":
        F2 = conj_slots(F)
    else:
        x2, F2 = s.field_at("c", (-i) % len(p.circle))
        F2 = conj_slots(F2)
    _, _, bgd = st.background_dict(p.bg, x)
    return order_two_l(bgd, x, F, F2, s)


def _static_job(t):
    s = _JOB
    p, l = _JOBP
    kind, i = t
    x = float(s.m.xs[i]) if kind == "n" else complex(1 - p.circle[i])
    v, vx, bgd = st.background_dict(p.bg, x)
    lin = linear_h0(bgd, x, l, s.th, s.Ys, s.P, p.q) if l >= 2 else None
    sm_ = p.samples(("G", "T"), x, v, vx)
    return bgd, lin, (sm_["T"][("K", (0, 2))], sm_["G"][("K", (0, 2))])


def order_two_l(bgd, x, F, F2, s):
    """as order_two but the mode lives at l = 2 only"""
    f1 = {f: {2: sl} for f, sl in F.items()}
    f2 = {f: {2: sl} for f, sl in F2.items()}
    return order_two(bgd, x, f1, f2, s.th, s.Ys, s.P, s.q, s.ls, s.N, s.rho)


def taylor_derivs(vals, circle, rho, kmax):
    """f, f_u, f_uu at the circle points from samples vals (ncirc, ...) of an analytic function: Taylor coefficients by FFT"""
    nc = len(circle)
    K = np.fft.fft(vals, axis=0)[:kmax + 1] / nc / (rho ** np.arange(kmax + 1)).reshape((-1,) + (1,) * (vals.ndim - 1))
    k = np.arange(kmax + 1)
    out = []
    for e in range(3):
        coef = np.array([np.prod(k[kk] - np.arange(e)) if kk >= e else 0.0 for kk in k])
        pw = np.where(k[None, :] >= e, circle[:, None] ** np.maximum(k[None, :] - e, 0), 0)
        out.append(np.tensordot(pw * coef[None, :], K, axes=(1, 0)))
    return out


def stack_rows(o, l, ab):
    """S[name] over the nodes (n, Nt) and the circle (ncirc, Nt) of the order ab at l"""
    n = len(o.m.xs)
    keys = list(o.res[("n", 0)][ab][l])
    nodes = {k: np.array([o.res[("n", i)][ab][l][k] for i in range(n)]) for k in keys}
    circ = {k: np.array([o.res[("c", j)][ab][l][k] for j in range(len(o.m.p.circle))]) for k in keys}
    return nodes, circ


def source_b(o, p, l, ab, nu, mutate=None):
    """b(x) of the sourced first order system of Problem p (angular number l) for the order ab with e^(nu tau): the
    Source on the nodes and b at the cone circle"""
    m = o.m
    xs = m.xs
    nodes, circ = stack_rows(o, l, ab)
    n, nc = len(xs), len(p.circle)
    Nt = p.bg.Nt
    th, wt, Ys, P = o.th, o.wt, o.Ys, o.P
    hs = [None] * n
    hc = [None] * nc
    if l >= 2:
        hv = -2 * nodes["tl"]
        hx = derivative(xs, hv, 1)
        hxx = derivative(xs, hv, 2)
        hs = list(zip(hv, hx, hxx))
        hcv = -2 * circ["tl"]
        h0, h1, h2 = taylor_derivs(hcv, p.circle, p.rho, min(nc // 2, p.ku + 1))
        hc = list(zip(hcv, -h1, h2))
        if mutate == "notie":
            hs = [None] * n
            hc = [None] * nc
    rows, rowc = [], []
    stat = o.static(p, l)
    for kind, xlist, S, H, out in (("n", [float(x) for x in xs], nodes, hs, rows),
                                   ("c", [complex(1 - u) for u in p.circle], circ, hc, rowc)):
        for i, x in enumerate(xlist):
            bgd, lin, tkgk = stat[(kind, i)]
            Si = {k_: S[k_][i] for k_ in S}
            out.append(row_sources(p, l, nu, x, Si, bgd, lin, tkgk, H[i]))
    bn = np.array([matrix_b(p, float(x), nu, s)[1] for x, s in zip(xs, rows)])
    bc = np.array([matrix_b(p, complex(1 - u), nu, s)[1] for u, s in zip(p.circle, rowc)])
    return Source(p, xs, bn), bc, bn, hs, hc


def sourced(o, p, l, ab, nu, fixed=None, mutate=None):
    src, bc, bn, hs, hc = source_b(o, p, l, ab, nu, mutate)
    ab_ = lambda x: (p.matrix(x, nu), src(x))
    sol = Solved(p, nu, {} if fixed is None else fixed, ab_, ab_, bc)
    assert len(sol.xs) == len(o.m.xs) and np.allclose(sol.xs, o.m.xs)
    sol.bn, sol.hs, sol.hc, sol.l, sol.ab = bn, hs, hc, l, ab
    return sol


DERIV_WIDTH = 9
DERIV_EXACT = False


def sourced_derivs(sol, i, width=None):
    """y, y_x, y_xx at node i of a sourced solution: y_x = A y + b; y_xx by a stencil on y_x, or from A' y + A y_x + b' with A' by
    stencils on the matrix and on b when DERIV_EXACT"""
    width = width or DERIV_WIDTH
    if hasattr(sol, "derivs"):
        return sol.derivs(i)
    p = sol.p
    n = len(sol.xs)
    lo = min(max(i - width // 2, 0), n - width)
    idx = np.arange(lo, lo + width)
    if DERIV_EXACT:
        x = float(sol.xs[i])
        w = fd_weights(sol.xs[idx], x, 1)
        A = np.array([p.matrix(float(sol.xs[k]), sol.nu) for k in idx])
        yx = A[i - lo] @ sol.y[i] + sol.bn[i]
        return sol.y[i], yx, (np.tensordot(w, A, 1) @ sol.y[i]) + A[i - lo] @ yx + w @ sol.bn[idx]
    yx = np.array([p.matrix(float(sol.xs[k]), sol.nu) @ sol.y[k] + sol.bn[k] for k in idx])
    w = fd_weights(sol.xs[idx], sol.xs[i], 1)
    return sol.y[i], yx[i - lo], w @ yx


def round_slots(p, nu, x, y, yx, yxx):
    """{field: (6, Ntau)} the slots of an l = 0 solution y = (H0, H2, chi, z) (H1 = K = 0)"""
    sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(Round.FIELDS)}
    Nt = p.bg.Nt
    zero = np.zeros((6, Nt), complex)
    out = {"H1": zero, "K": zero}
    for f in ("H0", "H2", "chi"):
        h = p.harm[f]
        n = nu + 1j * p.om * h
        fx, fxx = (y[sl["z"]], yx[sl["z"]]) if f == "chi" else (yx[sl[f]], yxx[sl[f]])
        out[f] = embed(st.slots(y[sl[f]], fx, fxx, n, x), h, Nt)
    return out


def slots_of(sol, x, y, yx, yxx, hs):
    p = sol.p
    if sol.l == 0:
        return round_slots(p, sol.nu, x, y, yx, yxx)
    F = mode_slots(p, sol.nu, x, y, yx, yxx)
    if hs is not None:
        h, hx, hxx = hs
        F["H0"] = F["H0"] + hs_slots(h, sol.nu, x, hx, hxx, p.om, p.bg.Nt)
    return F


def second_slots(sol, i):
    """{field: (6, Nt)} the slots of the second order solution sol at node i (H0 with the tie and the traceless source)"""
    y, yx, yxx = sourced_derivs(sol, i)
    return slots_of(sol, float(sol.xs[i]), y, yx, yxx, sol.hs[i])


def second_slots_circle(sol, j):
    """the same at the cone circle point j from the series"""
    u = sol.p.circle[j]
    y, yx, yxx = sol.at_cone(u)
    return slots_of(sol, complex(1 - u), y, yx, yxx, sol.hc[j])


def fields_at(o, g, kind, i):
    """x and the slot sets {(a, b): {l: {field: (6, Nt)}}} of the second order fields at node i or cone circle point i, with
    the conjugate structure for (0, 2), and the first order f1 and its conjugate"""
    p = o.m.p
    if kind == "n":
        x, F1 = o.field_at("n", i)
        F1b = conj_slots(F1)
        G = {ab: {l: second_slots(sol, i) for l, sol in d.items()} for ab, d in g.items()}
        Gb = {l: conj_slots(sl) for l, sl in G[(2, 0)].items()}
    else:
        j = (-i) % len(p.circle)
        x, F1 = o.field_at("c", i)
        F1b = conj_slots(o.field_at("c", j)[1])
        G = {ab: {l: second_slots_circle(sol, i) for l, sol in d.items()} for ab, d in g.items()}
        Gb = {l: conj_slots(second_slots_circle(sol, j)) for l, sol in g[(2, 0)].items()}
    return x, F1, F1b, G, Gb


PIECES = [("cubic",)] + [(g, l) for g in ("g11", "g20") for l in (0, 2, 4)]


def _third_job(t):
    o, g, N, rho, pieces = _J3
    kind, i = t
    p = o.m.p
    x, F1, F1b, G, Gb = fields_at(o, g, kind, i)
    e1, e2 = ring2(N, rho)
    sets = [(e1, by_l(F1, 2)), (e2, by_l(F1b, 2))]
    for ab, coef in (((2, 0), e1 * e1), ((1, 1), e1 * e2)):
        for l, F in G[ab].items():
            sets.append((coef, by_l(F, l)))
    for l, F in Gb.items():
        sets.append((e2 * e2, by_l(F, l)))
    _, _, bgd = st.background_dict(p.bg, x)
    pr = residual_of(bgd, x, sets, o.th, o.Ys, o.P, p.q, [2])[2]
    out = {(2, 1): {2: {n: cauchy2(v, N, 2, 1, rho) for n, v in pr.items()}}}
    if pieces:
        for name in PIECES:
            if name == ("cubic",):
                ss = [(e1, by_l(F1, 2)), (e2, by_l(F1b, 2))]
            elif name[0] == "g11":
                ss = [(e1, by_l(F1, 2)), (e1 * e2, by_l(G[(1, 1)][name[1]], name[1]))]
            else:
                ss = [(e2, by_l(F1b, 2)), (e1 * e1, by_l(G[(2, 0)][name[1]], name[1]))]
            pp = residual_of(bgd, x, ss, o.th, o.Ys, o.P, p.q, [2])[2]
            out[name] = {2: {n: cauchy2(v, N, 2, 1, rho) for n, v in pp.items()}}
    return out


def third_order(o, g, N=4, rho=0.02, procs=6, pieces=False):
    """a copy of o whose res holds the coefficient of e1^2 e2 of the l = 2 residual of the fields through order 2, on the
    nodes and the cone circle; g = {(a, b): {l: Solved}} for (2, 0), (1, 1).  With pieces, res also holds under the keys of
    PIECES the parts of that coefficient: the pure cubic one and the pairs of f1 with g11 or of conj f1 with g20 at each l"""
    import copy
    import multiprocessing as mp
    global _J3
    _J3 = (o, g, N, rho, pieces)
    pts = [("n", i) for i in range(len(o.m.xs))] + [("c", j) for j in range(len(o.m.p.circle))]
    with mp.get_context("fork").Pool(procs) as pool:
        res = pool.map(_third_job, pts, chunksize=8)
    o3 = copy.copy(o)
    o3.res = dict(zip(pts, res))
    o3._stack = {}
    return o3


def amplitude(o, g, x, a, with_second=True, drop=()):
    """the l = 0, 2, 4 residual (low harmonics, max over rows) of a (f1 + conj f1) + a^2 (g20 + g11 + conj g20) at the node
    nearest x: {l: float}.  drop lists the ((a, b), l) second order pieces left out (the conjugate of (2, 0) goes with it)"""
    m = o.m
    i = int(np.argmin(np.abs(m.xs - x)))
    xx, F1, F1b, G, Gb = fields_at(o, g, "n", i)
    one = np.array([a], complex)
    sets = [(one, by_l(F1, 2)), (one, by_l(F1b, 2))]
    if with_second:
        for ab in ((2, 0), (1, 1)):
            for l, F in G[ab].items():
                if (ab, l) not in drop:
                    sets.append((one * one, by_l(F, l)))
        for l, F in Gb.items():
            if ((2, 0), l) not in drop:
                sets.append((one * one, by_l(F, l)))
    _, _, bgd = st.background_dict(m.p.bg, xx)
    pr = residual_of(bgd, xx, sets, o.th, o.Ys, o.P, m.p.q, o.ls)
    return {l: max(lowmax(v[0], m.p.J) for v in pr[l].values()) for l in g[(2, 0)]}


def amplitude_scale(m, nt=192, na=24, nw=12):
    """pole minus equator of phi per unit |eps| for the mode (real field 2 Re(eps e^(lam tau) F)), in the units of the
    solver (R_ab = d phi d phi); the papers' phi (R_ab = 2 n d phi d phi, n = D - 2) is 1 / sqrt(2 n) of it.  Returns the
    peak over the nodes and tau, and the geometric mean over half an echo of the largest difference, taken over the phase
    of eps and the start of the window (min, mean, max): a dict"""
    p = m.p
    q = p.q
    fac = (q + 2) / (q + 1)
    Fc = m.y[:, p.off[3]:p.off[4]]
    Delta = 2 * np.pi / p.om
    dt = 3 * Delta / nt
    tau = np.arange(nt) * dt
    G = (Fc @ np.exp(1j * p.om * np.outer(p.harm["chi"], tau))) * np.exp(1j * m.lam.imag * tau)[None, :]
    out = {"k_peak_solver": 2 * fac * np.abs(G).max()}
    gm = []
    for al in 2 * np.pi * np.arange(na) / na:
        P = 2 * fac * np.abs((np.exp(1j * al) * G).real).max(axis=0)
        for t0 in range(nw):
            i0 = int(t0 * (Delta / nw) / dt)
            n = int(Delta / 2 / dt)
            gm.append(np.exp(np.mean(np.log(np.maximum(P[i0:i0 + n], 1e-300)))))
    out["gm_solver"] = (min(gm), float(np.mean(gm)), max(gm))
    out["to_papers"] = 1 / np.sqrt(2 * (q + 1))
    return out


def null_scale(m, s0, w):
    """the factor s with s w the null vector of the sourced matrix s0 that carries the mode m.y, and the relative misfit"""
    homog = lambda path: [(x, Y, T) for x, Y, T, _ in path]
    yc, _ = unwind(homog(s0.pc), w[:s0.nc])
    ys, _ = unwind(homog(s0.ps), -w[s0.nc:])
    nodes = {**ys, **yc}
    yw = np.array([nodes[x] for x in m.xs])
    s = np.vdot(yw, m.y) / np.vdot(yw, yw)
    return s, np.linalg.norm(s * yw - m.y) / np.linalg.norm(m.y)


def pole_data(o3, h=1e-4, key=(2, 1), mutate=None):
    """the matching matrix and its derivative at the mode, the left and right null vectors (w scaled to carry the mode),
    and the sourced solve at nu3 = lam + 2 Re lam for the order key of o3: a dict.  c_ell is the left null vector
    over M'(lam) w, c_fd its finite difference over delta, c_proj delta times the part of the solution along w"""
    import copy
    m = o3.m
    p = m.p
    lam = m.lam
    delta = 2 * lam.real
    at = lambda nu: sourced(o3, p, 2, key, nu, fixed=copy.deepcopy(m.fixed))
    s3, s0, sp, sm_ = at(lam + delta), at(lam), at(lam + h), at(lam - h)
    U, sv, Vh = np.linalg.svd(s0.M)
    ell, w = U[:, -1], Vh[-1].conj()
    if mutate == "wrong_lambda":
        ell = np.linalg.svd(at(lam + 0.01).M)[0][:, -1]
    scale, misfit = null_scale(m, s0, w)
    w = scale * w
    dM = (sp.M - sm_.M) / (2 * h)
    num = ell.conj() @ s3.rhs
    u = np.linalg.solve(s3.M, s3.rhs)
    return dict(delta=delta, ell=ell, w=w, scale=scale, misfit=misfit, sv=sv, M3=s3.M, M0=s0.M, dM=dM, rhs=s3.rhs, u=u,
                c_ell=num / (ell.conj() @ dM @ w), c_fd=num * delta / (ell.conj() @ (s3.M - s0.M) @ w),
                c_proj=delta * np.vdot(w, u) / np.vdot(w, w), solved=s3)


def piece_data(o3, pd):
    """c_ell and c_fd of each part of the order 3 source (PIECES) with the left null vector, w and M of the pole data pd: {piece:
    (c_ell, c_fd)}.  The parts add up to the whole, since the coefficient of e1^2 e2 is a sum over the products of the fields"""
    import copy
    m = o3.m
    nu3 = m.lam + pd["delta"]
    ell, w = pd["ell"].conj(), pd["w"]
    d_ell, d_fd = ell @ pd["dM"] @ w, ell @ (pd["M3"] - pd["M0"]) @ w
    out = {}
    for name in PIECES:
        num = ell @ sourced(o3, m.p, 2, name, nu3, fixed=copy.deepcopy(m.fixed)).rhs
        out[name] = (num / d_ell, num * pd["delta"] / d_fd)
    return out


def pieces_sum(pcs, drop=()):
    """the sum of the c_ell and of the c_fd over the pieces, leaving out those named in drop"""
    keep = [v for k, v in pcs.items() if k not in drop]
    return sum(v[0] for v in keep), sum(v[1] for v in keep)


def check_order3(o3, g, g21, xs, a_pole=0.0, N=4, rho=0.02, mutate=None):
    """the e1^2 e2 coefficient of the l = 2 residual of the fields through order 2 plus e1^2 e2 (g21 + a_pole f1), at the nodes
    nearest xs: {x: (residual, source)} over the harmonics |m| <= J.  g21 is the Solved l = 2 at nu3 = lam + 2 Re lam"""
    m = o3.m
    p = m.p
    nu3 = m.lam + 2 * m.lam.real
    e1, e2 = ring2(N, rho)
    out = {}
    for x in xs:
        i = int(np.argmin(np.abs(m.xs - x)))
        xx, F1, F1b, G, Gb = fields_at(o3, g, "n", i)
        sets = [(e1, by_l(F1, 2)), (e2, by_l(F1b, 2))]
        for ab, coef in (((2, 0), e1 * e1), ((1, 1), e1 * e2)):
            for l, F in G[ab].items():
                sets.append((coef, by_l(F, l)))
        for l, F in Gb.items():
            sets.append((e2 * e2, by_l(F, l)))
        F3 = second_slots(g21, i)
        if a_pole:
            y, yx, yxx = m.derivs(i)
            Fp = mode_slots(p, nu3, xx, y, yx, yxx)
            F3 = {f: F3[f] + a_pole * Fp[f] for f in F3}
        if mutate != "nothird":
            sets.append((e1 * e1 * e2, by_l(F3, 2)))
        _, _, bgd = st.background_dict(p.bg, xx)
        pr = residual_of(bgd, xx, sets, o3.th, o3.Ys, o3.P, p.q, [2])[2]
        r = max(lowmax(cauchy2(v, N, 2, 1, rho), p.J) for v in pr.values())
        sr = max(lowmax(o3.stack_cache((2, 1), 2)[k][i], p.J) for k in o3.stack_cache((2, 1), 2))
        out[float(xx)] = (r, sr)
    return out


def lowharm(v, Jc):
    """the harmonics of v (Nt,) with |m| <= Jc, as a complex vector"""
    f = np.fft.fft(v) / v.shape[-1]
    k = np.fft.fftfreq(v.shape[-1], 1.0 / v.shape[-1]).astype(int)
    return f[np.abs(k) <= Jc]


def lowmax(v, Jc):
    """max |harmonic| of v (..., Nt) over |m| <= Jc"""
    f = np.fft.fft(v, axis=-1) / v.shape[-1]
    k = np.fft.fftfreq(v.shape[-1], 1.0 / v.shape[-1]).astype(int)
    return float(np.abs(f[..., np.abs(k) <= Jc]).max())


def check_order2(o, g, xs, N=4, rho=0.02, which=((2, 0), (1, 1)), by_row=False, lin_only=False, raw=False):
    """the orders e1^2, e1 e2 of the residual of e1 f1 + e2 conj(f1) + e1^2 g20 + e1 e2 g11 + e2^2 conj(g20) at the nodes
    nearest xs, g = {(a, b): {l: Solved}} ((0, 2) is the conjugate of (2, 0)).  Per angular number l and order the largest
    harmonic |m| <= J of any row of the residual and of the source alone: {(x, (a, b), l): (residual, source)}; by_row: the
    residual of each row name alone, {(x, (a, b), l, name): residual}; lin_only: leave out
    the first order mode, so the residual is that of the sourced solutions alone"""
    m = o.m
    p = m.p
    e1, e2 = ring2(N, rho)
    out = {}
    for x in xs:
        i = int(np.argmin(np.abs(m.xs - x)))
        xx = float(m.xs[i])
        y, yx, yxx = m.derivs(i)
        F1 = mode_slots(p, m.lam, xx, y, yx, yxx)
        sets = [(e1, {f: {2: s} for f, s in F1.items()}), (e2, {f: {2: s} for f, s in conj_slots(F1).items()})]
        if lin_only:
            sets = []
        for (a, b), coef in (((2, 0), e1 * e1), ((1, 1), e1 * e2), ((0, 2), e2 * e2)):
            src_ab = (2, 0) if (a, b) == (0, 2) else (a, b)
            for l, sol in g.get(src_ab, {}).items():
                G = second_slots(sol, i)
                if (a, b) == (0, 2):
                    G = conj_slots(G)
                sets.append((coef, {f: {l: s} for f, s in G.items()}))
        _, _, bgd = st.background_dict(p.bg, xx)
        pr = residual_of(bgd, xx, sets, o.th, o.Ys, o.P, p.q, o.ls)
        for ab in which:
            for l in g.get(ab, {}):
                if by_row:
                    for nm, v in pr[l].items():
                        c2 = cauchy2(v, N, ab[0], ab[1], rho)
                        out[(float(xx), ab, l, nm)] = lowharm(c2, p.J) if raw else lowmax(c2, p.J)
                    continue
                r = max(lowmax(cauchy2(v, N, ab[0], ab[1], rho), p.J) for v in pr[l].values())
                s = max(lowmax(v[i], p.J) for v in o.stack_cache(ab, l).values())
                out[(float(xx), ab, l)] = (r, s)
    return out


# ---------------------------------------------------------------------------------------------------------- l = 0
def linear_fields(bgd, x, l, th, Ys, P, q, fields, E=6, rho=1e-2):
    """{name: {(field, slot): (Nt,)}} the derivative of the projected residual with respect to each slot of each field in
    fields at angular number l, by Cauchy sums (valid for complex x)"""
    Nt = len(bgd["al_00"])
    ring = rho * np.exp(2j * np.pi * np.arange(E) / E)
    members = [(f, s) for f in fields for s in range(6)]
    n = len(members)
    parts = {f: {l: np.zeros((n * E, 6, Nt), complex)} for f in st.FIELDS5}
    for e, (f, s) in enumerate(members):
        parts[f][l][e * E + np.arange(E), s] = ring[:, None]
    out = st.residual_projected(bgd, x, parts, th, Ys, P, q, [l])[l]
    return {nm: {m: st.cauchy(A.reshape(n, E, Nt)[e], 1, rho, axis=0) for e, m in enumerate(members)} for nm, A in out.items()}


class Round(cm.Problem):
    """the l = 0 perturbation in polar-areal gauge (H1 = K = 0) as a first order system y = (H0, H2, chi, z) in x:
    G gives H2_x, the trace row H0_x, the wave equation z_x; E_tr is a constraint left unused.  Same legs as Problem"""

    FIELDS = ("H0", "H2", "chi", "z")

    def __init__(p, bg, J=12, xm=0.55, us=0.15, rho=0.24, ku=28, ncirc=72, h=2e-3, x0=2e-4, every=5, nth=8):
        p.bg, p.l, p.J, p.mutate = bg, 0, J, None
        p.q, p.L = bg.n - 1.0, 0.0
        p.xm, p.us, p.rho, p.ku, p.ncirc, p.h, p.x0, p.every = xm, us, rho, ku, ncirc, h, x0, every
        p.om = bg.om
        p.mE = np.arange(-2 * J, 2 * J + 1, 2)
        p.mO = np.arange(-2 * J - 1, 2 * J + 2, 2)
        p.nE, p.nO = len(p.mE), len(p.mO)
        p.sizes = [p.nE, p.nE, p.nO, p.nO]
        p.off = np.concatenate([[0], np.cumsum(p.sizes)])
        p.dim = int(p.off[-1])
        p.cone_count = p.dim - p.nO
        p.harm = {"H0": p.mE, "H2": p.mE, "chi": p.mO}
        p._pre = {}
        p.th, p.wt, p.Ys, p.P = st.projectors(p.q, nth, [0])

    def samples(p, x, v=None, vx=None):
        """{row: {(field, (a, b)): (Nt,)}} for the rows G, trace, W, T at x"""
        _, _, bgd = st.background_dict(p.bg, x)
        lin = linear_fields(bgd, x, 0, p.th, p.Ys, p.P, p.q, ("H0", "H2", "chi"), E=2, rho=1e-5)
        al, a = bgd["al_00"], bgd["a_00"]
        lin["G"] = {k: lin["tt"][k] + al ** 2 / 2 * (-lin["tt"][k] / al ** 2 + lin["rr"][k] / a ** 2 + lin["trace"][k] / x ** 2)
                    for k in lin["tt"]}
        out = {}
        for nm, key in (("G", "G"), ("trace", "trace"), ("W", "W"), ("T", "tr")):
            out[nm] = {}
            for f in ("H0", "H2", "chi"):
                tx = st.slot_to_tx([lin[key][(f, s)] for s in range(6)], x)
                for d, c in tx.items():
                    if np.abs(c).max() > 1e-12:
                        out[nm][(f, d)] = c
        return out

    def precompute(p, xs, procs=6):
        new = sorted({x for x in xs if x not in p._pre}, key=lambda z: (z.real, z.imag) if isinstance(z, complex) else (z, 0))
        if not new:
            return
        rows = {"G": p.mE, "trace": p.mE, "T": p.mE, "W": p.mO}
        global _ROUND
        _ROUND = p
        if procs > 1 and len(new) > 4:
            import multiprocessing as mp
            with mp.get_context("fork").Pool(procs) as pool:
                res = pool.map(_round_job, new, chunksize=4)
        else:
            res = [_round_job(x) for x in new]
        for x, S in zip(new, res):
            p._pre[x] = p.toeplitz(S, rows, ("G", "trace", "W", "T"))

    def expo(p):
        return np.repeat([0.0, 2.0, 0.0, 1.0], p.sizes)

    def matrix(p, x, nu):
        return matrix_b0(p, x, nu, None)[0]

    def centre_start(p, nu, fixed):
        """regular exponents (eigenvalues above -1/2), then the combinations with H0 = 0 at x0 (the time reparametrization)"""
        from scipy.linalg import schur, null_space
        B = p.centre_matrix(p.x0, nu)
        T, Q, count = schur(B, output="complex", sort=lambda v: v.real > -0.5)
        assert count == p.nE + p.nO, ("regular exponents at the centre", count, p.nE + p.nO)
        Q = Q[:, :count]
        if "W" not in fixed:
            fixed["W"] = Q
            ev = np.sort(np.diag(T).real)
            fixed["gap"] = (ev[-count], ev[-count - 1])
        Y = Q @ np.linalg.inv(fixed["W"].conj().T @ Q)
        N = null_space(Y[:p.nE])
        return Y @ N

    def cone_start(p, nu, fixed, mutate_series=False):
        Bs = np.stack([-u * p.matrix(complex(1 - u), nu) for u in p.circle])
        Bk = np.fft.fft(Bs, axis=0)[:p.ku + 1] / p.ncirc / (p.rho ** np.arange(p.ku + 1))[:, None, None]
        count = p.cone_count
        Y = [p.kernel(Bk[0], count, fixed)]
        I = np.eye(p.dim)
        for k in range(1, p.ku + 1):
            rhs = sum(Bk[j] @ Y[k - j] for j in range(1, k + 1))
            Y.append(np.linalg.solve(k * I - Bk[0], rhs))
        total = sum(Y[k] * p.us ** k for k in range(p.ku + 1))
        fixed["tail"] = max(np.abs(Y[k]).max() * p.us ** k for k in (p.ku - 1, p.ku)) / np.abs(total).max()
        fixed["series"] = Y
        return total


def round_rows(p, x, S, bgd):
    """the stacked harmonics (G: mE; trace: mE; W: mO; tr: mE) of the order coefficient S = {name: (Nt,)} of the l = 0 rows"""
    Nt = p.bg.Nt
    al, a = bgd["al_00"], bgd["a_00"]
    G = S["tt"] + al ** 2 / 2 * (-S["tt"] / al ** 2 + S["rr"] / a ** 2 + S["trace"] / x ** 2)
    h = lambda v, m: (np.fft.fft(v) / Nt)[m % Nt]
    return h(G, p.mE), h(S["trace"], p.mE), h(S["W"], p.mO), h(S["tr"], p.mE)


def sourced0(o, p, ab, nu, fixed=None):
    """the l = 0 solution of the order ab with e^(nu tau) in the polar-areal gauge with H0 = 0 at the centre"""
    m = o.m
    xs = m.xs
    nodes, circ = stack_rows(o, 0, ab)
    bg = p.bg
    bn = np.array([matrix_b0(p, float(x), nu, round_rows(p, float(x), {k: v[i] for k, v in nodes.items()},
                                                          st.background_dict(bg, float(x))[2]))[1] for i, x in enumerate(xs)])
    bc = np.array([matrix_b0(p, complex(1 - u), nu, round_rows(p, complex(1 - u), {k: v[j] for k, v in circ.items()},
                                                             st.background_dict(bg, complex(1 - u))[2]))[1]
                   for j, u in enumerate(p.circle)])
    src = Source(p, xs, bn)
    ab_ = lambda x: (p.matrix(x, nu), src(x))
    sol = Solved(p, nu, {} if fixed is None else fixed, ab_, ab_, bc)
    assert len(sol.xs) == len(xs) and np.allclose(sol.xs, xs)
    sol.bn, sol.hs, sol.hc, sol.l, sol.ab = bn, [None] * len(xs), [None] * len(p.circle), 0, ab
    return sol


def shift_scale(p0, s0, w, xs, bg, xout=0.7):
    """the factor s with s w the null vector of the Round matrix s0 at nu = 0 that carries d phi0 / d tau, from the chi block
    at the nodes xs on the cone side (x >= xout), and the relative misfits there and at all of xs"""
    homog = lambda path: [(x, Y, T) for x, Y, T, _ in path]
    yc, _ = unwind(homog(s0.pc), w[:s0.nc])
    ys, _ = unwind(homog(s0.ps), -w[s0.nc:])
    nodes = {**ys, **yc}
    Nt = bg.Nt
    sl = slice(p0.off[2], p0.off[3])
    yw = np.array([nodes[x][sl] for x in xs])
    tg = np.array([(np.fft.fft(st.background_dict(bg, float(x))[2]["ph_10"]) / Nt)[p0.mO % Nt] for x in xs])
    out = np.array([x >= xout for x in xs])
    s = np.vdot(yw[out], tg[out]) / np.vdot(yw[out], yw[out])
    miss = lambda k: np.linalg.norm(s * yw[k] - tg[k]) / np.linalg.norm(tg[k])
    return s, miss(out), miss(np.ones(len(xs), bool))


def period_data(o, p0, h=1e-4, mutate=None):
    """the part of the l = 0 solution of the order (1, 1) along d bg / d tau: with the null vector w of the Round matrix at
    nu = 0 scaled to carry d phi0 / d tau, the solution at nu = delta = 2 Re lam is beta w + regular, beta = l^H rhs / (l^H
    (M(delta) - M(0)) w); the background then runs on at 1 + a |eps|^2 times its rate, a = delta beta (a_ell: with M'(0))"""
    import copy
    m = o.m
    delta = 2 * m.lam.real
    f0 = {}
    s0 = sourced0(o, p0, (1, 1), 0.0, fixed=f0)
    at = lambda nu: sourced0(o, p0, (1, 1), nu, fixed=copy.deepcopy(f0))
    sd, sp, sm_ = at(delta), at(h), at(-h)
    U, sv, Vh = np.linalg.svd(s0.M)
    ell, w = U[:, -1], Vh[-1].conj()
    scale, misfit, misfit_all = shift_scale(p0, s0, w, m.xs, p0.bg)
    w = scale * w
    if mutate == "wrong_null":
        ell = U[:, -2]
    num = ell.conj() @ sd.rhs
    dM = (sp.M - sm_.M) / (2 * h)
    a_fd = delta * num / (ell.conj() @ (sd.M - s0.M) @ w)
    a_ell = num / (ell.conj() @ dM @ w)
    return dict(delta=delta, sv=sv, scale=scale, misfit=misfit, misfit_all=misfit_all, a_fd=a_fd, a_ell=a_ell)


def _round_job(x):
    return _ROUND.samples(x)


def matrix_b0(p, x, nu, s=None):
    """A and b of y' = A y + b for Round at x: rows G, trace, W with the sources s = (G, trace, W, T) harmonics (terms + s = 0)"""
    T = p._pre[x]
    sl = {f: slice(p.off[i], p.off[i + 1]) for i, f in enumerate(Round.FIELDS)}
    nE, nO, dim = p.nE, p.nO, p.dim
    ux = {"H2": slice(0, nE), "H0": slice(nE, 2 * nE), "z": slice(2 * nE, 2 * nE + nO)}
    n = 2 * nE + nO
    Mu = np.zeros((n, n), complex)
    R = np.zeros((n, dim + 1), complex)
    power = lambda f, a: (1j * p.om * p.harm[f] + nu) ** a
    for r, name in enumerate(("G", "trace", "W")):
        row = slice(r * nE, (r + 1) * nE) if r < 2 else slice(2 * nE, n)
        for (f, (a, b)), M in T[name].items():
            Ma = M * power(f, a)[None, :] if a else M
            if f == "chi":
                if b == 0:
                    R[row, sl["chi"]] += Ma
                elif b == 1:
                    R[row, sl["z"]] += Ma
                else:
                    Mu[row, ux["z"]] += Ma
            elif b == 0:
                R[row, sl[f]] += Ma
            else:
                Mu[row, ux[f]] += Ma
        if s is not None:
            R[row, dim] = s[r]
    u = -np.linalg.solve(Mu, R)
    A = np.zeros((dim, dim), complex)
    b = np.zeros(dim, complex)
    for f, blk in (("H2", u[ux["H2"]]), ("H0", u[ux["H0"]]), ("z", u[ux["z"]])):
        A[sl[f]] = blk[:, :dim]
        b[sl[f]] = blk[:, dim]
    A[sl["chi"], sl["z"]] = np.eye(nO)
    return A, b


def plumbing(bg, l=2, J=6, mutate=None, x=0.45, nu=-0.03 + 0.4j, **kw):
    """matrix_b without sources is Problem.matrix; with a random source s and random y the rows of the stored blocks vanish
    on y and y' = A y + b.  Returns the two relative discrepancies"""
    p = cm.Problem(bg, l, J=J, **kw)
    p.build()
    rng = np.random.default_rng(3)
    A0 = p.matrix(x, nu)
    A, b0 = matrix_b(p, x, nu, None)
    d1 = float(np.abs(A - A0).max() / np.abs(A0).max())
    n = 3 * p.nE + p.nO
    sv = rng.normal(size=n) + 1j * rng.normal(size=n)
    A, b = matrix_b(p, x, nu, sv)
    y = rng.normal(size=p.dim) + 1j * rng.normal(size=p.dim)
    r = rows_of(p, x, nu, y, A @ y + b, None if mutate == "nosource" else sv)
    d2 = max(float(np.abs(v).max()) for v in r.values()) / float(np.abs(sv).max())
    return d1, d2


def manufactured(bg, l=2, J=6, mutate=None, off=0.3 + 0.2j, **kw):
    """the mode y1 of the rate lam solves y' = A(lam) y, so it solves y' = A(nu) y + b with b = (A(lam) - A(nu)) y1.  The
    sourced solve at nu, which is no eigenvalue, must return y1 on the nodes and on the cone series"""
    m = Mode(bg, l, J, guess=kw.pop("guess", None) or (0.0 + 0.539j), **kw)
    p, nu = m.p, m.lam + off
    bn = np.array([(p.matrix(float(x), m.lam) - p.matrix(float(x), nu)) @ y for x, y in zip(m.xs, m.y)])
    src = Source(p, m.xs, bn)
    if mutate == "nosource":
        src = lambda x: 0 * m.y[0]
    ab = lambda x: (p.matrix(x, nu), src(x))
    c = m.fixed["s"]["series"]
    ycirc = lambda u: sum(c[k] @ m.w0 * u ** k for k in range(len(c)))
    bcirc = np.array([(p.matrix(complex(1 - u), m.lam) - p.matrix(complex(1 - u), nu)) @ ycirc(u) for u in p.circle])
    sol = Solved(p, nu, {}, ab, ab, bcirc)
    mask = np.concatenate([np.abs(p.harm[f]) <= J for f in ("H1", "H2", "K", "chi", "chi")])
    err = max(float(np.abs((sol.nodes[x] - m.nodes[x])[mask]).max() / np.abs(m.nodes[x][mask]).max()) for x in m.xs
              if x in sol.nodes)
    top = float(np.abs(sol.at_cone(0.1)[0] - ycirc(0.1))[mask].max() / np.abs(ycirc(0.1))[mask].max())
    return err, top / float(np.abs(ycirc(0.1)).max()), sol.sing[-1] / sol.sing[0]


# ---------------------------------------------------------------------------------------------------------- the chain
def _second_job(j):
    return sourced(_CH.o, _CH.P[j[0]], j[0], j[1], j[2], mutate=j[3]).bind(None)


class Chain:
    """the stages for one state, J and ku, each heavy result cached in the folder work: the mode and its order 2 coefficients
    (o<J>.pkl), the static data of l = 2, 4 (st<J>.pkl), the Round matrices (round<J>.pkl), the order 2 solutions
    (g<J>_all.pkl) and the third order"""

    def __init__(c, state, J, ku=36, guess=None, work=".", procs=6, log=print, ncirc=72, tol=1e-12):
        import time
        c.state, c.J, c.ku, c.work, c.procs, c.log = state, J, ku, work, procs, log
        c.t0 = time.time()
        c.bg = Background(state)
        c.m = Mode(c.bg, 2, J, ku=ku, guess=guess, ncirc=ncirc, tol=tol)
        c.say("mode", c.m.lam)
        c.P = {2: c.m.p}
        c.g = {}

    def say(c, *a):
        import time
        c.log(*a, round(time.time() - c.t0, 1), flush=True)

    def path(c, name):
        return os.path.join(c.work, name % c.J)

    def orders(c):
        import pickle
        m = c.m
        o = Orders.__new__(Orders)
        o.m, o.ls, o.N, o.rho, o.q = m, [0, 2, 4], 4, 0.02, m.p.q
        o.th, o.wt, o.Ys, o.P = st.projectors(m.p.q, 8, o.ls)
        o.cc = mode_cone_coef(m)
        f = c.path("o%d.pkl")
        if os.path.exists(f):
            o.res = pickle.load(open(f, "rb"))[0]
        else:
            import multiprocessing as mp
            global _JOB
            _JOB = o
            pts = [("n", i) for i in range(len(m.xs))] + [("c", j) for j in range(len(m.p.circle))]
            with mp.get_context("fork").Pool(c.procs) as pool:
                res = pool.map(_orders_job, pts, chunksize=8)
            o.res = dict(zip(pts, res))
            pickle.dump((o.res,), open(f, "wb"))
        c.o = o
        c.say("orders")
        p = m.p
        c.P[4] = cm.Problem(c.bg, 4, J=c.J, h=p.h, us=p.us, ku=p.ku, ncirc=p.ncirc)
        c.P[4].build()
        f = c.path("st%d.pkl")
        if os.path.exists(f):
            o.__dict__.update(pickle.load(open(f, "rb")))
        else:
            for l in (2, 4):
                o.static(c.P[l], l, procs=c.procs)
            pickle.dump({k: v for k, v in o.__dict__.items() if isinstance(k, tuple) and k[0] == "static"}, open(f, "wb"))
        c.say("static")

    def round(c):
        import pickle
        p, m = c.m.p, c.m
        p0 = Round(c.bg, J=c.J, h=p.h, ku=p.ku, ncirc=p.ncirc)
        f = c.path("round%d.pkl")
        if os.path.exists(f):
            p0.gc, p0.gs = p0.grid_centre(), p0.grid_cone()
            p0._pre = pickle.load(open(f, "rb"))
            theta = 2 * np.pi * np.arange(p0.ncirc) / p0.ncirc
            p0.circle = p0.rho * np.exp(1j * theta)
        else:
            p0.build()
            pickle.dump(p0._pre, open(f, "wb"))
        c.P[0] = p0
        c.say("round")

    def second(c, ls=(2, 4), mutate=None):
        """the order 2 solutions of the angular numbers ls (0 needs round()): c.g[(a, b)][l]"""
        import multiprocessing as mp
        global _CH
        _CH = c
        lam = c.m.lam
        delta = 2 * lam.real
        jobs = [(l, ab, 2 * lam if ab == (2, 0) else delta, mutate) for l in ls if l > 0 for ab in ((2, 0), (1, 1))]
        with mp.get_context("fork").Pool(min(4, c.procs)) as pool:
            sols = pool.map(_second_job, [(l, ab, nu, mu) for l, ab, nu, mu in jobs])
        for (l, ab, nu, mu), s in zip(jobs, sols):
            c.g.setdefault(ab, {})[l] = s.bind(c.P[l])
            c.say("solved", l, ab, "sing", s.sing[-1] / s.sing[0])
        if 0 in ls:
            for ab, nu in (((2, 0), 2 * lam), ((1, 1), delta)):
                s = sourced0(c.o, c.P[0], ab, nu)
                c.g.setdefault(ab, {})[0] = s
                c.say("round solved", ab, "sing", s.sing[-3:] / s.sing[0])
        return c.g

    def order2(c, xs=(0.2, 0.4, 0.55, 0.84), **kw):
        out = check_order2(c.o, c.g, xs, **kw)
        for k, v in out.items():
            c.log(k, "residual %.3e source %.3e ratio %.2e" % (v[0], v[1], v[0] / v[1]), flush=True)
        return out

    def third(c, pieces=False):
        c.o3 = third_order(c.o, c.g, procs=c.procs, pieces=pieces)
        c.pole = pole_data(c.o3)
        d = c.pole
        if pieces:
            c.pieces = piece_data(c.o3, d)
            for k, v in c.pieces.items():
                c.log("piece", "_".join(str(a) for a in k), "c_ell", v[0], "c_fd", v[1], flush=True)
        c.say("c_ell", d["c_ell"], "c_fd", d["c_fd"], "scale", d["scale"], "misfit", d["misfit"])
        return d

    def order3(c, xs=(0.2, 0.4, 0.55, 0.84), a_pole=0.0, mutate=None):
        out = check_order3(c.o3, c.g, c.pole["solved"], xs, a_pole=a_pole, mutate=mutate)
        return {x: (r, s_, r / s_) for x, (r, s_) in out.items()}

    def period(c, mutate=None):
        c.per = period_data(c.o, c.P[0], mutate=mutate)
        c.per["amp"] = amplitude_scale(c.m)
        d = c.per
        c.say("period a_fd", d["a_fd"], "a_ell", d["a_ell"], "scale", d["scale"], "misfit", d["misfit"], "all", d["misfit_all"])
        return d


def threshold(c, lam, k, mutate=None):
    """the threshold size from c = c_ell (amplitude convention eps, field 2 Re eps f1) in the size A = k |eps|: the size by
    |eps*| = sqrt(-Re lam / Re c) times k, and by c_A = c / k^2 (d|A|/dtau = Re lam |A| + Re c_A |A|^3).  mutate=scale2 puts 2 k in
    c_A only.  Returns (c_A, A* by eps, A* by c_A); the last two agree"""
    kc = 2 * k if mutate == "scale2" else k
    cA = c / kc ** 2
    ratio = -lam.real / c.real
    ratioA = -lam.real / cA.real
    return cA, (k * np.sqrt(ratio) if ratio > 0 else float("nan")), (np.sqrt(ratioA) if ratioA > 0 else float("nan"))


def check_a3(o, g, xs, a, drop=()):
    """the residual of the fields through order 2 at amplitudes a and a/2: {(x, l): (residual at a, its ratio to the one at
    a/2)}.  The orders 1 and 2 cancel when the ratio is 8 (a^3 left) or 16 (a^4, as for l = 0 and 4, whose a^3 vanishes by
    parity); an uncancelled a^2 gives 4"""
    out = {}
    for x in xs:
        r1, r2 = amplitude(o, g, x, a, drop=drop), amplitude(o, g, x, a / 2, drop=drop)
        for l in r1:
            out[(x, l)] = (r1[l], r1[l] / r2[l])
    return out


def options(argv):
    args = [v for v in argv if not v.startswith("--")]
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    return args, kw


def worst(res, ls=None):
    return max(v[0] / v[1] for (x, ab, l), v in res.items() if ls is None or l in ls)


def verify(state, J, ku, guess, work, procs, mutate, tol2=5e-3, tol3=1e-2, log=print, ncirc=72, tol=1e-12, a3=0.01, ratio_min=7.0):
    """the checks written down before the runs: the order 2 residual of the l = 2, 4 solutions is below tol2 of its source
    (in-band harmonics, x >= 0.2), the residual through order 2 falls by at least ratio_min from amplitude a3 to a3 / 2,
    the order 3 residual of the l = 2 solution is below tol3 of its source, the two ways to the threshold size agree.  Returns the list of FAIL lines"""
    fails = []
    ch = Chain(state, J, ku, guess, work, procs, log, ncirc, tol)
    ch.orders()
    ch.second((2, 4), mutate="notie" if mutate == "notie" else None)
    w2 = worst(ch.order2(xs=(0.2, 0.4, 0.55, 0.84)), (2, 4))
    log("order 2 worst ratio %.2e (tol %.1e)" % (w2, tol2))
    if w2 > tol2:
        fails.append("FAIL: order 2 residual %.2e of its source, tolerance %.1e" % (w2, tol2))
    if mutate == "notie":
        return fails
    ch.round()
    ch.second((0,))
    drop = {"drop11": (((1, 1), 0),), "drop20": (((2, 0), 0),)}.get(mutate, ())
    ra = check_a3(ch.o, ch.g, (0.2, 0.55, 0.84), a3, drop=drop)
    for (x, l), (v, ratio) in ra.items():
        log("a and a/2 (x %.2f, l %d) residual %.3e at a = %g, ratio %.2f" % (x, l, v, a3, ratio))
    low = min(ratio for v, ratio in ra.values())
    log("a and a/2 lowest ratio %.2f (a^3 gives 8, an uncancelled a^2 gives 4; minimum %.1f)" % (low, ratio_min))
    if low < ratio_min:
        fails.append("FAIL: residual through order 2 falls only as a^%.2f from a to a/2, minimum ratio %.1f" % (np.log2(low), ratio_min))
    if mutate in ("drop11", "drop20"):
        return fails
    d = ch.third(pieces=True)
    tot = pieces_sum(ch.pieces, drop=(("g11", 0),) if mutate == "droppiece" else ())
    err = abs(tot[0] - d["c_ell"]) / abs(d["c_ell"])
    log("pieces add up to %s against c_ell %s (%.2e)" % (tot[0], d["c_ell"], err))
    if err > 1e-4:
        fails.append("FAIL: the pieces add up to c_ell only to %.2e" % err)
    if mutate == "droppiece":
        return fails
    delta = d["delta"]
    a_pole = {"pole10": 0.1 * d["c_fd"] / delta}.get(mutate, 0.0)
    if mutate == "wrong_lambda":
        dw = pole_data(ch.o3, mutate="wrong_lambda")
        a_pole = (dw["c_fd"] - d["c_fd"]) / delta
        log("wrong lambda: c_fd %s against %s" % (dw["c_fd"], d["c_fd"]))
    r3 = ch.order3(a_pole=a_pole, mutate="nothird" if mutate == "nothird" else None)
    w3 = max(v[2] for v in r3.values())
    log("order 3 ratios", " ".join("x%.2f %.2e" % (x, v[2]) for x, v in r3.items()), "worst %.2e (tol %.1e)" % (w3, tol3))
    if w3 > tol3:
        fails.append("FAIL: order 3 residual %.2e of its source, tolerance %.1e" % (w3, tol3))
    if mutate == "wrong_null":
        per = period_data(ch.o, ch.P[0], mutate="wrong_null")
        ref = period_data(ch.o, ch.P[0])
        dev = abs(per["a_fd"] - ref["a_fd"]) / abs(ref["a_fd"])
        log("period a_fd %s against %s" % (per["a_fd"], ref["a_fd"]))
        if dev > 0.1:
            fails.append("FAIL: period shift moved by %.2f with the wrong null vector" % dev)
    k = amplitude_scale(ch.m)["gm_solver"][1]
    cA, A1, A2 = threshold(d["c_ell"], ch.m.lam, k, mutate)
    log("threshold size by eps %s by c_A %s" % (A1, A2))
    if np.isfinite(A1) and abs(A1 - A2) > 1e-9 * A1:
        fails.append("FAIL: threshold size %.6e by eps differs from %.6e by c_A" % (A1, A2))
    return fails


def run_chain(state, J, ku, guess, work, procs, out, log=print, ncirc=72, tol=1e-12):
    import json
    ch = Chain(state, J, ku, guess, work, procs, log, ncirc, tol)
    ch.orders()
    ch.second((2, 4))
    ch.order2(xs=(0.2, 0.4, 0.55, 0.84))
    ch.round()
    ch.second((0,))
    ch.order2(xs=(0.2, 0.4, 0.55, 0.84))
    d = ch.third(pieces=True)
    tot = pieces_sum(ch.pieces)
    log("pieces sum %s against c_ell %s, c_fd %s against %s" % (tot[0], d["c_ell"], tot[1], d["c_fd"]), flush=True)
    delta = d["delta"]
    ctl = {}
    for tag, a_pole, mu in (("as_solved", 0.0, None), ("nothird", 0.0, "nothird"), ("pole+10", 0.1 * d["c_fd"] / delta, None),
                            ("pole-10", -0.1 * d["c_fd"] / delta, None), ("pole x2", d["c_fd"] / delta, None)):
        r = ch.order3(a_pole=a_pole, mutate=mu)
        ctl[tag] = {"%.2f" % x: v[2] for x, v in r.items()}
        log("order 3", tag, " ".join("x%s %.2e" % (x, v) for x, v in ctl[tag].items()), flush=True)
    per = ch.period()
    am = per["amp"]
    cz = lambda z: [float(z.real), float(z.imag)]
    res = dict(state=os.path.basename(state), D=ch.bg.D, J=J, ku=ku, lam=cz(ch.m.lam), delta=float(delta), c_ell=cz(d["c_ell"]),
               c_fd=cz(d["c_fd"]), c_proj=cz(d["c_proj"]), scale=cz(d["scale"]), misfit=float(d["misfit"]),
               sv=[float(v) for v in d["sv"][-3:] / d["sv"][0]], controls=ctl, a_fd=cz(per["a_fd"]), a_ell=cz(per["a_ell"]),
               shift_scale=cz(per["scale"]), shift_misfit=float(per["misfit"]),
               shift_misfit_all=float(per["misfit_all"]), k_peak=float(am["k_peak_solver"]),
               pieces={"_".join(str(a) for a in k): dict(c_ell=cz(v[0]), c_fd=cz(v[1])) for k, v in ch.pieces.items()},
               pieces_err=float(abs(tot[0] - d["c_ell"]) / abs(d["c_ell"])),
               k_gm=[float(v) for v in am["gm_solver"]], to_papers=float(am["to_papers"]), Delta=2 * np.pi / ch.m.p.om)
    json.dump(res, open(out, "w"), indent=1)
    log("wrote", out, flush=True)


if __name__ == "__main__":
    args, kw = options(sys.argv[1:])
    if args[0] == "plumbing":
        bg = Background(args[1])
        d1, d2 = plumbing(bg, J=int(kw.get("J", 6)), mutate=kw.get("mutate"))
        print(f"plumbing: matrix_b - matrix {d1:.1e}  rows of the stored blocks on A y + b {d2:.1e}")
        ok = d1 < 1e-12 and d2 < 1e-9
        print("PASS" if ok else "FAIL: sourced matrix and stored rows disagree")
        sys.exit(0 if ok else 1)
    if args[0] == "manufactured":
        bg = Background(args[1])
        err, top, cond = manufactured(bg, J=int(kw.get("J", 8)), mutate=kw.get("mutate"))
        print(f"manufactured: nodes {err:.2e}  cone series {top:.2e}  sigma_min/sigma_max {cond:.1e}")
        ok = err < 1e-3 and top < 1e-3
        print("PASS" if ok else "FAIL: the sourced solve does not return the manufactured solution")
        sys.exit(0 if ok else 1)
    if args[0] in ("chain", "verify"):
        DERIV_WIDTH = int(kw.get("dwidth", DERIV_WIDTH))
        DERIV_EXACT = kw.get("dexact", "0") == "1"
        run = dict(J=int(kw.get("J", 12)), ku=int(kw.get("ku", 36)), guess=complex(kw.get("guess", "-0.0174+0.5374j")),
                   work=kw.get("work", "."), procs=int(kw.get("procs", 6)), ncirc=int(kw.get("ncirc", 72)), tol=float(kw.get("tol", 1e-12)))
        if args[0] == "chain":
            run_chain(args[1], out=kw["out"], **run)
            sys.exit(0)
        bad = verify(args[1], mutate=kw.get("mutate"), tol2=float(kw.get("tol2", 5e-3)), tol3=float(kw.get("tol3", 1e-2)), **run)
        print("\n".join(bad) if bad else "PASS")
        sys.exit(1 if bad else 0)
    if args[0] == "first":
        bg = Background(args[1])
        J = int(kw.get("J", 12))
        m = Mode(bg, 2, J=J, guess=complex(kw.get("guess", "-0.0174+0.5374j")))
        print(f"lambda {m.lam.real:+.8f} {m.lam.imag:+.8f}i  sigma {m.sigma:.1e}  nodes {len(m.xs)}")
        for off in (0.0, 0.05):
            for x, w in first_check(m, (0.2, 0.45, 0.8), lam_off=off).items():
                print(off, x, {k: f"{a:.1e}" for k, a in w.items()})
