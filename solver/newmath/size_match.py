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

    def __init__(m, bg, l=2, J=12, h=2e-3, us=0.15, ku=36, guess=None, **kw):
        m.bg, m.l, m.J = bg, l, J
        p = m.p = cm.Problem(bg, l, J=J, h=h, us=us, ku=ku, **kw)
        p.build()
        lam, ok, fixed = p.solve(guess)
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


def options(argv):
    args = [v for v in argv if not v.startswith("--")]
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    return args, kw


if __name__ == "__main__":
    args, kw = options(sys.argv[1:])
    if args[0] == "first":
        bg = Background(args[1])
        J = int(kw.get("J", 12))
        m = Mode(bg, 2, J=J, guess=complex(kw.get("guess", "-0.0174+0.5374j")))
        print(f"lambda {m.lam.real:+.8f} {m.lam.imag:+.8f}i  sigma {m.sigma:.1e}  nodes {len(m.xs)}")
        for off in (0.0, 0.05):
            for x, w in first_check(m, (0.2, 0.45, 0.8), lam_off=off).items():
                print(off, x, {k: f"{a:.1e}" for k, a in w.items()})
