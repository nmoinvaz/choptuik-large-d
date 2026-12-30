#!/usr/bin/env python3
"""The cubic size term of the l = 2 out-of-round mode by matching from the centre and the light cone with sources (#1335).

cone_match.py finds the l = 2 mode e^{lam tau} f1(tau, x) by regular solutions from both ends matched in the middle.  Here the
second and third order of the amplitude expansion are solved the same way: the equations at order k are the linear ones with
sources, the sources are the residual of size_term.py (jets, Cauchy sums over the amplitudes) on the lower orders, and each leg
carries a particular solution beside its homogeneous ones.

    python3 size_match.py first STATE --J=12        first order: the mode and its residual in the nonlinear equations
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
        yc, _ = unwind_src(pc, u[:nc])
        ys, m.w0 = unwind_src(ps, -u[nc:])
        m.nodes = {**ys, **yc}
        m.xs = np.array(sorted(m.nodes))
        m.y = np.array([m.nodes[x] for x in m.xs])
        m.cone_coef = [fixed["s"]["series"][k] @ m.w0 + ypk[k] for k in range(len(ypk))]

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


def first_check(mode, xs, nth=8, E=8, rho=1e-2, lam_off=0.0):
    """the order 1 coefficient of the nonlinear residual of eps f1 at the nodes nearest xs: {x: {name: max over l = 2 rows}}"""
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
        out[float(mode.xs[i])] = {name: float(np.abs(st.cauchy(v, 1, rho)).max()) for name, v in pr.items()}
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


def options(argv):
    args = [v for v in argv if not v.startswith("--")]
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    return args, kw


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
    if args[0] == "first":
        bg = Background(args[1])
        J = int(kw.get("J", 12))
        m = Mode(bg, 2, J=J, guess=complex(kw.get("guess", "-0.0174+0.5374j")))
        print(f"lambda {m.lam.real:+.8f} {m.lam.imag:+.8f}i  sigma {m.sigma:.1e}  nodes {len(m.xs)}")
        for off in (0.0, 0.05):
            for x, w in first_check(m, (0.2, 0.45, 0.8), lam_off=off).items():
                print(off, x, {k: f"{a:.1e}" for k, a in w.items()})
