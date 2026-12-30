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
