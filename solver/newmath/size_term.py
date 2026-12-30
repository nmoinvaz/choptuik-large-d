#!/usr/bin/env python3
"""Size term of the l = 2 out-of-round mode of solution 1: the cubic coefficient c in d|A|/d tau = Re(lam) |A| + c |A|^3 (#1335).

The Einstein-scalar equations are taken for the axisymmetric metric

    ds^2 = g_ab dx^a dx^b (a, b in t, r, theta) + w^2 dS_q,    n = D - 2, q = n - 1 = D - 3,

as a function of the values and the first and second derivatives of g_ab, w and phi (`residual`: R_ab - d_a phi d_b phi on the
base, the fibre equation S and the wave equation, with kappa = 1 as in cone_match.py).  The Regge-Wheeler form is

    g_tt = -al^2 (1 - H0),  g_tr = H1,  g_rr = a^2 (1 + H2),  g_thth = r^2 (1 + K),  w = r sin(th) sqrt(1 + K),  phi = phi0 + chi,

with every perturbation function a sum of zonal harmonics Y_l(th) = C_l^(q/2)(cos th) / C_l^(q/2)(1).  Orders in the amplitudes
come from Cauchy sums over complex amplitudes (jets), not from printed formulas.

Needs python-flint only through cone_match_bg; arithmetic is float64/complex128.

    size_term.py check [--mutate=...]     the tests of the residual and of the jets
"""
import os
import sys

import numpy as np
from scipy.special import eval_gegenbauer

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

T, R, TH = 0, 1, 2


# ---------------------------------------------------------------------------------------------------------- jets in (t, r, th)
class Jet:
    """value, gradient and Hessian in (t, r, th) of a function, as arrays of the shape S, S + (3,), S + (3, 3)"""
    __slots__ = ("v", "d", "dd")

    def __init__(s, v, d=None, dd=None):
        s.v = np.asarray(v)
        sh = s.v.shape
        s.d = np.zeros(sh + (3,), s.v.dtype) if d is None else d
        s.dd = np.zeros(sh + (3, 3), s.v.dtype) if dd is None else dd

    @staticmethod
    def lift(o, like):
        return o if isinstance(o, Jet) else Jet(np.broadcast_to(np.asarray(o), like.v.shape))

    def __add__(s, o):
        o = Jet.lift(o, s)
        return Jet(s.v + o.v, s.d + o.d, s.dd + o.dd)

    __radd__ = __add__

    def __neg__(s):
        return Jet(-s.v, -s.d, -s.dd)

    def __sub__(s, o):
        return s + (-Jet.lift(o, s))

    def __rsub__(s, o):
        return Jet.lift(o, s) - s

    def __mul__(s, o):
        o = Jet.lift(o, s)
        v = s.v * o.v
        d = s.d * o.v[..., None] + o.d * s.v[..., None]
        dd = (s.dd * o.v[..., None, None] + o.dd * s.v[..., None, None]
              + s.d[..., :, None] * o.d[..., None, :] + o.d[..., :, None] * s.d[..., None, :])
        return Jet(v, d, dd)

    __rmul__ = __mul__

    def apply(s, f0, f1, f2):
        """f(s) with f0 = f(s.v), f1 = f'(s.v), f2 = f''(s.v)"""
        return Jet(f0, f1[..., None] * s.d, f2[..., None, None] * s.d[..., :, None] * s.d[..., None, :] + f1[..., None, None] * s.dd)

    def inv(s):
        i = 1 / s.v
        return s.apply(i, -i * i, 2 * i ** 3)

    def __truediv__(s, o):
        return s * (o.inv() if isinstance(o, Jet) else 1 / np.asarray(o))

    def __rtruediv__(s, o):
        return Jet.lift(o, s) * s.inv()

    def sqrt(s):
        r = np.sqrt(s.v)
        return s.apply(r, 0.5 / r, -0.25 / (r * s.v))

    def sin(s):
        return s.apply(np.sin(s.v), np.cos(s.v), -np.sin(s.v))

    def square(s):
        return s * s


def coordinate(i, value):
    """the coordinate x^i as a jet"""
    j = Jet(value)
    j.d[..., i] = 1
    return j


# ---------------------------------------------------------------------------------------------------------- the geometry
def residual(g, w, ph, q, mutate=None):
    """g, w, ph: Jets of the 3 x 3 base metric (lists g[a][b]), the fibre radius and the field.  Returns the dict of
    E_ab = Ric_ab - (q / w) Hess_ab(w) - d_a phi d_b phi (tt, tr, rr, tth, rth, thth), F = (q - 1) - w Lap w - (q - 1) |dw|^2
    (the fibre equation) and W = box phi (with the fibre volume)."""
    sh = w.v.shape
    cdt = np.result_type(w.v, ph.v, *[g[a][b].v for a in range(3) for b in range(3)])
    G = np.zeros(sh + (3, 3), cdt)
    dG = np.zeros(sh + (3, 3, 3), cdt)
    ddG = np.zeros(sh + (3, 3, 3, 3), cdt)
    for a in range(3):
        for b in range(3):
            G[..., a, b], dG[..., a, b, :], ddG[..., a, b, :, :] = g[a][b].v, g[a][b].d, g[a][b].dd
    gi = np.linalg.inv(G)
    dgi = -np.einsum("...ad,...dec,...eb->...abc", gi, dG, gi)
    low = 0.5 * (np.einsum("...dcb->...dbc", dG) + dG - np.einsum("...bcd->...dbc", dG))        # Gam_{d, bc}
    dlow = 0.5 * (np.einsum("...dcbe->...dbce", ddG) + np.einsum("...dbce->...dbce", ddG) - np.einsum("...bcde->...dbce", ddG))
    Gam = np.einsum("...ad,...dbc->...abc", gi, low)
    dGam = np.einsum("...ade,...dbc->...abce", dgi, low) + np.einsum("...ad,...dbce->...abce", gi, dlow)       # d_e Gam^a_bc
    ric = (np.einsum("...abca->...bc", dGam) - np.einsum("...abac->...bc", dGam)
           + np.einsum("...aad,...dbc->...bc", Gam, Gam) - np.einsum("...acd,...dba->...bc", Gam, Gam))
    hess = w.dd - np.einsum("...abc,...a->...bc", Gam, w.d)
    dp = ph.d
    E = ric - (q / w.v)[..., None, None] * hess - dp[..., :, None] * dp[..., None, :]
    if mutate == "coupling":
        E = ric - (q / w.v)[..., None, None] * hess
    lap = np.einsum("...ab,...ab->...", gi, hess)
    grad2 = np.einsum("...ab,...a,...b->...", gi, w.d, w.d)
    F = (q - 1) - w.v * lap - (q - 1) * grad2
    wave = (np.einsum("...ab,...ab->...", gi, ph.dd - np.einsum("...cab,...c->...ab", Gam, dp))
            + q * np.einsum("...ab,...a,...b->...", gi, w.d, dp) / w.v)
    out = {"tt": E[..., 0, 0], "tr": E[..., 0, 1], "rr": E[..., 1, 1], "tth": E[..., 0, 2], "rth": E[..., 1, 2], "thth": E[..., 2, 2],
           "F": F, "W": wave}
    out["_gi"], out["_E"], out["_G"] = gi, E, G
    return out


# ---------------------------------------------------------------------------------------------------------- harmonics
def harmonic(l, q, th):
    """Y_l, Y_l', Y_l'' of th, the zonal harmonic of S^(q+1) normalised to 1 at the pole"""
    al = q / 2.0
    c, s = np.cos(th), np.sin(th)
    n1 = eval_gegenbauer(l, al, 1.0)
    Y = eval_gegenbauer(l, al, c) / n1
    if l == 0:
        z = np.zeros_like(th)
        return Y, z, z
    dY = 2 * al * eval_gegenbauer(l - 1, al + 1, c) / n1
    ddY = (4 * al * (al + 1) * eval_gegenbauer(l - 2, al + 2, c) / n1) if l >= 2 else np.zeros_like(c)
    return Y, -s * dY, s * s * ddY - c * dY


def quadrature(q, npts):
    """Gauss-Gegenbauer nodes th and weights for the measure sin^q(th) dth on (0, pi) (exact for polynomials in cos th of degree
    2 npts - 1)"""
    from scipy.special import roots_gegenbauer
    c, wt = roots_gegenbauer(npts, q / 2.0)
    return np.arccos(c), wt


# ---------------------------------------------------------------------------------------------------------- the perturbed metric
FIELDS5 = ("H0", "H1", "H2", "K", "chi")
SLOTS = ("v", "t", "r", "tt", "tr", "rr")


def slots(f, fx, fxx, nu, x):
    """the six slots (f, f_t, f_r, f_tt, f_tr, f_rr) in the frame t = -1, r = x of a field e^(nu tau) F(x), from F, F_x, F_xx
    (arrays over harmonics); D = d_tau + x d_x and d_t = D, d_r = d_x with the factor e^tau removed"""
    Df = nu * f + x * fx
    return np.stack([f, Df, fx, (nu + nu * nu) * f + (2 * nu + 2) * x * fx + x * x * fxx, (1 + nu) * fx + x * fxx, fxx])


def field_jet(parts, th, Ys):
    """Jet over (E, Ntau, Nth) of sum_l Y_l(th) F_l from parts = {l: (E, 6, Ntau) slots}; Ys[l] = (Y, Y', Y'') on th"""
    sh = None
    for l, s in parts.items():
        sh = (s.shape[0], s.shape[2], len(th))
        break
    cdt = np.result_type(*[s.dtype for s in parts.values()])
    v = np.zeros(sh, cdt)
    d = np.zeros(sh + (3,), cdt)
    dd = np.zeros(sh + (3, 3), cdt)
    for l, s in parts.items():
        Y, Y1, Y2 = (a[None, None, :] for a in Ys[l])
        s = s[..., None]                                                    # (E, 6, Ntau, 1)
        v += s[:, 0] * Y
        d[..., 0] += s[:, 1] * Y
        d[..., 1] += s[:, 2] * Y
        d[..., 2] += s[:, 0] * Y1
        dd[..., 0, 0] += s[:, 3] * Y
        dd[..., 0, 1] += s[:, 4] * Y
        dd[..., 1, 0] += s[:, 4] * Y
        dd[..., 1, 1] += s[:, 5] * Y
        dd[..., 0, 2] += s[:, 1] * Y1
        dd[..., 2, 0] += s[:, 1] * Y1
        dd[..., 1, 2] += s[:, 2] * Y1
        dd[..., 2, 1] += s[:, 2] * Y1
        dd[..., 2, 2] += s[:, 0] * Y2
    return Jet(v, d, dd)


def background_jet(bgd, name, sh):
    """Jet of al, a or ph in (t, r) with no theta dependence, broadcast to (1, Ntau, 1)"""
    g = lambda i, j: bgd[f"{name}_{i}{j}"][None, :, None]
    z = np.zeros_like(g(0, 1))
    v = g(0, 0) if name != "ph" else np.zeros_like(z)
    d = np.stack([g(1, 0), g(0, 1), z], axis=-1)
    dd = np.stack([np.stack([g(2, 0), g(1, 1), z], -1), np.stack([g(1, 1), g(0, 2), z], -1), np.stack([z, z, z], -1)], -2)
    return Jet(v, d, dd)


def metric_jets(bgd, x, th, F, q):
    """base metric jets, fibre radius and field from the perturbation jets F = {name: Jet}"""
    al = background_jet(bgd, "al", None)
    a = background_jet(bgd, "a", None)
    ph = background_jet(bgd, "ph", None)
    zero = Jet(np.zeros_like(F["K"].v))
    rj = Jet(np.full(F["K"].v.shape, x))
    rj.d[..., 1] = 1
    thj = Jet(np.broadcast_to(th[None, None, :], F["K"].v.shape).copy())
    thj.d[..., 2] = 1
    g = [[None] * 3 for _ in range(3)]
    g[0][0] = -(al * al) * (1 - F["H0"])
    g[0][1] = g[1][0] = F["H1"] + zero
    g[1][1] = a * a * (1 + F["H2"])
    g[0][2] = g[2][0] = zero
    g[1][2] = g[2][1] = zero
    g[2][2] = rj * rj * (1 + F["K"])
    w = rj * thj.sin() * (1 + F["K"]).sqrt()
    return g, w, ph + F["chi"]


def projectors(q, nth, ls):
    """nodes, weights, and the per-l bases for scalar (Y), vector (Y') and traceless (Y'' - cot Y') projection"""
    th, wt = quadrature(q, nth)
    Ys = {l: harmonic(l, q, th) for l in ls}
    cot = np.cos(th) / np.sin(th)
    P = {}
    for l, (Y, Y1, Y2) in Ys.items():
        B = Y2 - cot * Y1
        P[l] = {"s": Y * wt / np.sum(Y * Y * wt), "v": (Y1 * wt / np.sum(Y1 * Y1 * wt)) if l >= 1 else None,
                "tl": (B * wt / np.sum(B * B * wt)) if l >= 2 else None}
    return th, wt, Ys, P


def project(R, P, ls, q, x, bgd, th):
    """the angular coefficients per l of the residual components R (dict of (E, Ntau, Nth)): e_tt, e_tr, e_rr, W as scalars, the
    trace of the fibre block, E_t,th and E_r,th as vectors, the traceless part of the fibre block"""
    cot = np.cos(th) / np.sin(th)
    sin2 = np.sin(th) ** 2
    out = {}
    trace = R["thth"] + q * R["F"] / sin2
    tl = R["thth"] - R["F"] / sin2
    for l in ls:
        p = P[l]
        s = lambda A: np.einsum("...i,i->...", A, p["s"])
        o = {"tt": s(R["tt"]), "tr": s(R["tr"]), "rr": s(R["rr"]), "W": s(R["W"]), "trace": s(trace)}
        if l >= 1:
            o["tth"] = np.einsum("...i,i->...", R["tth"], p["v"])
            o["rth"] = np.einsum("...i,i->...", R["rth"], p["v"])
        if l >= 2:
            o["tl"] = np.einsum("...i,i->...", tl, p["tl"])
        out[l] = o
    return out


def residual_projected(bgd, x, parts, th, Ys, P, q, ls, mutate=None):
    """parts = {field: {l: (E, 6, Ntau)}}: the angular coefficients of the residual for the perturbation"""
    F = {}
    for f in FIELDS5:
        F[f] = field_jet(parts[f], th, Ys) if f in parts and parts[f] else None
    ref = next(v for v in F.values() if v is not None)
    for f in FIELDS5:
        if F[f] is None:
            F[f] = Jet(np.zeros_like(ref.v))
    g, w, ph = metric_jets(bgd, x, th, F, q)
    R = residual(g, w, ph, q, mutate)
    R = {k: v for k, v in R.items() if not k.startswith("_")}
    return project(R, P, ls, q, x, bgd, th)


# ---------------------------------------------------------------------------------------------------------- the linear operator
EPS = 1e-30
LINFIELDS = ("H1", "H2", "K", "chi")


def linear_slots(bgd, x, l, th, Ys, P, q, tie=True, fields=LINFIELDS):
    """derivative of the angular coefficients of the residual with respect to each slot of each field, by a complex step:
    {equation: {(field, slot): (Ntau,)}}.  With tie, H0 = H2 + (q - 1) K (the traceless equation of l >= 2)"""
    Nt = len(bgd["al_00"])
    members = [(f, s) for f in fields for s in range(6)]
    parts = {f: {l: np.zeros((len(members), 6, Nt), complex)} for f in FIELDS5}
    for e, (f, s) in enumerate(members):
        parts[f][l][e, s] = 1j * EPS
        if tie and f == "H2":
            parts["H0"][l][e, s] = 1j * EPS
        if tie and f == "K":
            parts["H0"][l][e, s] = (q - 1) * 1j * EPS
    out = residual_projected(bgd, x, parts, th, Ys, P, q, [l])[l]
    res = {}
    for name, A in out.items():
        res[name] = {m: A[e].imag / EPS for e, m in enumerate(members)}
    return res


def slot_to_tx(c, x):
    """coefficients of the slots (v, t, r, tt, tr, rr) to coefficients of g(a, b) = d_tau^a d_x^b f"""
    cv, ct, cr, ctt, ctr, crr = c
    out = {(0, 0): cv, (1, 0): ct + ctt, (0, 1): x * ct + cr + (2 * x) * ctt + ctr, (2, 0): ctt, (1, 1): 2 * x * ctt + ctr,
           (0, 2): x * x * ctt + x * ctr + crr}
    return out


# ---------------------------------------------------------------------------------------------------------- collocation
def cheb_nodes(N):
    """s = x^2 nodes, Chebyshev-Lobatto without s = 0, and the differentiation matrices of the degree N - 1 interpolant"""
    s = (1 - np.cos(np.pi * np.arange(1, N + 1) / N)) / 2
    d = s[:, None] - s[None, :]
    np.fill_diagonal(d, 1.0)
    lw = -np.sum(np.log(np.abs(d)), axis=1)
    sg = np.prod(np.sign(d), axis=1)
    w = sg * np.exp(lw - lw.max())
    d = s[:, None] - s[None, :]
    np.fill_diagonal(d, np.inf)
    D = (w[None, :] / w[:, None]) / d
    D[np.diag_indices(N)] = -np.sum(D, axis=1)
    return s, D, D @ D


def xderivs(x, p, Ds, D2s, b):
    """rows (N, N): d^b/dx^b of x^p g(x^2) at the nodes x, acting on the nodal values of g"""
    I = np.eye(len(x))
    xp = lambda k: (x ** k)[:, None]
    if b == 0:
        return xp(p) * I
    if b == 1:
        return p * xp(p - 1) * I + 2 * xp(p + 1) * Ds
    return p * (p - 1) * xp(p - 2) * I + (4 * p + 2) * xp(p) * Ds + 4 * xp(p + 2) * D2s


class Colloc:
    """global collocation of the l >= 2 problem in x with the equations E1, E2, C, W of cone_match, each unknown x^p g(x^2)
    with g a polynomial of degree N - 1 in sg = (1 + b) s / (s + b), s = x^2, and p = l (H1: l + 1);
    M(mu) = M0 + mu M1 + mu^2 M2"""

    def __init__(self, bg, l, J=12, N=24, b=0.04, eqs=("E1", "E2", "C", "W"), mutate=None):
        import cone_match as cm
        self.pr = pr = cm.Problem(bg, l, J=J, mutate=mutate)
        self.bg, self.l, self.N, self.J = bg, l, N, J
        sg, Dg, D2g = cheb_nodes(N)
        self.s = b * sg / (1 + b - sg)                                  # s = x^2 from the mapped variable sg in (0, 1]
        sp = (1 + b) * b / (self.s + b) ** 2
        spp = -2 * sp / (self.s + b)
        self.Ds = sp[:, None] * Dg
        self.D2s = (sp ** 2)[:, None] * D2g + spp[:, None] * Dg
        self.x = np.sqrt(self.s)
        self.x[-1] = 1.0
        self.names = ("H1", "H2", "K", "chi")
        self.p = {"H1": l + 1, "H2": l, "K": l, "chi": l}
        self.eqs = tuple(eqs)
        rows = {e: pr.mE for e in ("E1", "E2", "C", "G", "T")}
        rows["W"] = pr.mO
        for x, (v, vx) in bg.fields(list(self.x)).items():
            S = pr.combine(pr.samples(("E1", "E2", "G", "T", "W"), x, v, vx))
            pr._pre[x] = pr.toeplitz(S, rows, ("E1", "E2", "C", "G", "T", "W"))
        self.nf = {"H1": pr.nE, "H2": pr.nE, "K": pr.nE, "chi": pr.nO}
        self.col = {}
        o = 0
        for f in self.names:
            self.col[f] = o
            o += self.nf[f] * N
        self.dim = o
        self.row = {}
        o = 0
        for e in self.eqs:
            self.row[e] = o
            o += (pr.nO if e == "W" else pr.nE) * N
        self.nrow = o
        self.build()

    def build(self):
        pr, N = self.pr, self.N
        Ms = [np.zeros((self.nrow, self.dim), complex) for _ in range(3)]
        dx = {(f, b): xderivs(self.x, self.p[f], self.Ds, self.D2s, b) for f in self.names for b in range(3)}
        for e in self.eqs:
            nr = pr.nO if e == "W" else pr.nE
            for (f, (a, b)), _ in pr._pre[self.x[0]][e].items():
                Tall = np.stack([pr._pre[xj][e][(f, (a, b))] for xj in self.x])                 # (N, nr, nc)
                h = pr.harm[f]
                blk = np.einsum("jmn,jk->mjnk", Tall, dx[(f, b)]).reshape(nr * N, len(h) * N)
                iw = 1j * pr.om * h
                r0, c0 = self.row[e], self.col[f]
                rs = slice(r0, r0 + nr * N)
                for k in range(a + 1):                                                         # (iw + mu)^a
                    from math import comb
                    cf = comb(a, k) * np.repeat(iw ** (a - k), N)
                    Ms[k][rs, c0:c0 + len(h) * N] += blk * cf[None, :]
        self.scale = 1 / np.maximum(np.abs(Ms[0]).max(axis=1), np.abs(Ms[1]).max(axis=1))
        self.M = [self.scale[:, None] * M for M in Ms]
        self.sub = {e: slice(self.row[e], self.row[e] + (pr.nO if e == "W" else pr.nE) * N) for e in self.eqs}

    def mat(self, mu, eqs=("E1", "E2", "C", "W")):
        return self.pick(self.M[0] + mu * self.M[1] + mu * mu * self.M[2], eqs)

    def dmat(self, mu, eqs=("E1", "E2", "C", "W")):
        return self.pick(self.M[1] + 2 * mu * self.M[2], eqs)

    def pick(self, A, eqs):
        return np.concatenate([A[self.sub[e]] for e in eqs])

    def eig(self, mu, tol=1e-12, maxit=12, say=print):
        import scipy.linalg as sl
        rng = np.random.default_rng(1)
        u = rng.standard_normal(self.dim) + 1j * rng.standard_normal(self.dim)
        w = rng.standard_normal(self.dim) + 1j * rng.standard_normal(self.dim)
        for it in range(maxit):
            lu = sl.lu_factor(self.mat(mu))
            if it == 0:
                for _ in range(4):
                    u = sl.lu_solve(lu, u)
                    u /= np.linalg.norm(u)
            x = sl.lu_solve(lu, self.dmat(mu) @ u)
            dmu = -(w.conj() @ u) / (w.conj() @ x)
            mu = mu + dmu
            u = x / np.linalg.norm(x)
            say(it, mu, abs(dmu))
            if abs(dmu) < tol:
                break
        self.mu, self.u = mu, u
        return mu
