"""Formal series, residual numerators and the system checks (P0, P1) of the M = 3 lemma S review (#354).

The recursion, derived from the system in common.py's docstring with P = sum P_j z^j, V = sum V_j z^j,
C = sum C_j z^j, P_0 = 2F, V_0 = 0, C_0 = 1 (harmonic 0), and (C - 1)_j = C_j for j >= 1:

    C' = [C E] / 2            ->  C_n = [C E]_{n-1} / (2n)
    2z^2 V' = V + A2 + z A1   ->  V_n = 2(n-1) V_{n-1} - A2_n - A1_{n-1}
    2z P' = V + [C1 Q]        ->  P_n = (V_n + [C1 Q]_n) / (2n)

with A2 = [C1 Q] + [C1 W] and A1 = -(2 + s) Q - (1 + s) W + [[C E] P]. A2_n uses C_n and Q, W up to order n - 1, so
the order of evaluation at each n is E_{n-1}, [C E]_{n-1}, C_n, [C1 Q]_n, [C1 W]_n, [[C E] P]_{n-1}, V_n, P_n.

The residual numerators of the truncated series Y_N (orders 0 .. N-1 of P, V and C) are full polynomial products:
    num_p = Np - 2z P_N',   num_v = V_N + Nv2 + z Nv1 - 2z^2 V_N',   num_c = Nc - 2 C_N',
so rho_p = num_p / (2z), rho_v = num_v / (2z^2), rho_c = num_c / 2. By the recursion, num_p and num_v vanish below
order N and num_c below N - 1, identically in the parameters (an algebraic fact, proved by hand; the code checks that
the computed balls contain 0, and at the centre that they are small).
"""

import os
import sys

import numpy as np
from mpmath import iv

import common as cm

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))


def _sconv(a, b, space):
    out = {}
    for h1, x in a.items():
        for h2, y in b.items():
            h = h1 + h2
            if h in space:
                t = x * y
                out[h] = out[h] + t if h in out else t
    return out


def _sadd(*vs):
    out = {}
    for v in vs:
        for h, x in v.items():
            out[h] = out[h] + x if h in out else x
    return out


def _sscal(c, v):
    """c is a scalar or a function of the harmonic"""
    return {h: (c(h) if callable(c) else c) * x for h, x in v.items()}


def recursion(xs, w, N):
    """P_j, V_j, C_j (j < N) as lists of dicts of iv.mpc, over the parameter set xs (iv.mpf), omega w"""
    I = iv.mpc(0, 1)
    s = {h: iv.mpc(0, h * w) for h in cm.ODD}
    one_s = lambda h: 1 + s[h]                                     # noqa: E731
    c2 = lambda h: cm.c2_factor() * (2 + s[h])                     # noqa: E731
    P = [cm.two_F(lambda z: I, xs)]
    V = [{}]
    C = [{0: iv.mpc(1)}]
    Q = [_sscal(one_s, P[0])]
    W = [{}]
    E, CE = [], []
    for n in range(1, N):
        E.append(_sscal(iv.mpf("0.5"), _sadd(*[_sconv(P[a], P[n - 1 - a], cm.EVEN) for a in range(n)])))
        CE.append(_sadd(*[_sconv(C[a], E[n - 1 - a], cm.EVEN) for a in range(n)]))
        C.append(_sscal(iv.mpf(1) / (2 * n), CE[n - 1]))
        c1q = _sadd(*[_sconv(C[j], Q[n - j], cm.ODD) for j in range(1, n + 1)])
        c1w = _sadd(*[_sconv(C[j], W[n - j], cm.ODD) for j in range(1, n + 1)])
        cep = _sadd(*[_sconv(CE[a], P[n - 1 - a], cm.ODD) for a in range(n)])
        A1 = _sadd(cep, _sscal(lambda h: -c2(h), Q[n - 1]), _sscal(lambda h: -one_s(h), W[n - 1]))
        Vn = _sadd(_sscal(iv.mpf(2 * (n - 1)), V[n - 1]), _sscal(-1, c1q), _sscal(-1, c1w), _sscal(-1, A1))
        Pn = _sscal(iv.mpf(1) / (2 * n), _sadd(Vn, c1q))
        V.append(Vn)
        P.append(Pn)
        Q.append(_sadd(Vn, _sscal(one_s, Pn)))
        W.append(_sadd(Vn, c1q))
    if "series" in cm.MUT:
        P[5][3] = P[5][3] * (1 + iv.mpf("1e-6"))
    return P, V, C


def polys(P, V, C, N):
    """the truncated series as PolyIV vectors (lo, coeffs) per harmonic, and C1 = C - 1"""
    def vec(L, space, drop_one=False):
        out = {}
        for h in space:
            cs = [L[j].get(h) for j in range(N)]
            if drop_one and h == 0:
                cs[0] = None                                   # C_0 - 1 = 0 exactly at order 0
            if any(c is not None for c in cs):
                out[h] = (0, cs)
        return out
    return {"P": vec(P, cm.ODD), "V": vec(V, cm.ODD), "C": vec(C, cm.EVEN), "C1": vec(C, cm.EVEN, True)}


def residual(P, V, C, N, w):
    """num_p, num_v, num_c as dicts harmonic -> list of iv.mpc coefficients (index = power of z)"""
    alg = cm.PolyIV(w)
    st = polys(P, V, C, N)
    Np, Nv2, Nv1, Nc = cm.forms(alg, st)

    def dense(p, n):
        out = [iv.mpc(0)] * n
        if p is None:
            return out
        for i, x in enumerate(p[1]):
            if x is not None:
                out[p[0] + i] = out[p[0] + i] + x
        return out
    deg = 4 * N + 4
    num = {"p": {}, "v": {}, "c": {}}
    for h in cm.ODD:
        a = dense(Np.get(h), deg)
        for j in range(1, N):
            if h in P[j]:
                a[j] = a[j] - 2 * j * P[j][h]
        num["p"][h] = a
        b = dense(Nv2.get(h), deg)
        b1 = dense(alg.shift(Nv1.get(h), 1), deg)
        b = [x + y for x, y in zip(b, b1)]
        for j in range(1, N):
            if h in V[j]:
                b[j] = b[j] + V[j][h]                      # the principal term V / (2z^2), times 2z^2
                b[j + 1] = b[j + 1] - 2 * j * V[j][h]
        num["v"][h] = b
    for h in cm.EVEN:
        c = dense(Nc.get(h), deg)
        for j in range(1, N):
            if h in C[j]:
                c[j - 1] = c[j - 1] - 2 * j * C[j][h]
        num["c"][h] = c
    return num


ORDER = lambda N: {"p": N, "v": N, "c": N - 1}                     # noqa: E731


def identity_check(num, P, V, C, N, tol=None):
    """every coefficient below its structural order contains 0; with tol, also |coef| <= tol * scale of its order"""
    def mag(x):
        return cm.hi(abs(x))
    scale = []
    for n in range(N + 1):
        sc = 0
        for j in (n - 1, n, n + 1):
            if 0 <= j < N:
                for L, f in ((P, 2 * max(j, 1)), (V, 1), (C, 2 * max(j, 1))):
                    for x in L[j].values():
                        sc = max(sc, mag(x) * f)
        scale.append(sc)
    worst, bad = 0, []
    for kind, order in ORDER(N).items():
        for h, cs in num[kind].items():
            for n in range(order):
                x = cs[n]
                inside = (x.real.a <= 0 <= x.real.b) and (x.imag.a <= 0 <= x.imag.b)
                rel = mag(x) / scale[n] if scale[n] > 0 else mag(x)
                worst = max(worst, rel)
                if not inside or (tol is not None and rel > tol):
                    bad.append((kind, h, n, float(rel)))
    first = {}
    for kind, order in ORDER(N).items():
        first[kind] = min((n for h, cs in num[kind].items() for n in range(len(cs))
                           if not (cs[n].real.a <= 0 <= cs[n].real.b and cs[n].imag.a <= 0 <= cs[n].imag.b)),
                          default=None)
    return bad, float(worst), first


# ---------------------------------------------------------------- (P0): the system against inner_np
def _inner_np():
    sys.path.insert(0, os.path.join(REPO, "solver", "inner_stokes"))
    import inner_np
    return inner_np


def rhs_mine(xi, D, S, Cv, w):
    """d/dxi of (D, S, C) from the (P, V, C) form; D, S dicts over ODD, Cv over EVEN (complex)"""
    alg = cm.Num(w)
    z = xi * xi
    s = {h: alg.s(h) for h in cm.ODD}
    Pv = {h: D[h] / xi for h in cm.ODD}
    Qv = {h: S[h] / z for h in cm.ODD}
    Vv = {h: Qv[h] - (1 + s[h]) * Pv[h] for h in cm.ODD}
    C1 = dict(Cv)
    C1[0] = C1[0] - 1
    st = {"P": Pv, "V": Vv, "C": dict(Cv), "C1": C1}
    Np, Nv2, Nv1, Nc = cm.forms(alg, st)
    dP = {h: Np.get(h, 0) / (2 * z) for h in cm.ODD}
    dV = {h: Vv[h] / (2 * z * z) + (Nv2.get(h, 0) + z * Nv1.get(h, 0)) / (2 * z * z) for h in cm.ODD}
    dC = {h: Nc.get(h, 0) / 2 for h in cm.EVEN}
    dD = {h: Pv[h] + 2 * z * dP[h] for h in cm.ODD}
    dS = {h: 2 * xi * (Qv[h] + z * (dV[h] + (1 + s[h]) * dP[h])) for h in cm.ODD}
    dCx = {h: 2 * xi * dC[h] for h in cm.EVEN}
    return dD, dS, dCx


def check_system(npts=20, seed=354):
    """(P0a) rhs against inner_np.Inner.rhs at random points, relative difference"""
    inp = _inner_np()
    rng = np.random.default_rng(seed)
    xs = [float(x) for x in cm.X_HAT]
    w = xs[1] * inp.W0
    Fh = inp.Fh_from(np.array(xs), cm.M)
    m = inp.Inner(cm.M, w, Fh, True)
    worst = 0.0
    for _ in range(npts):
        xi = complex(rng.uniform(0.02, 0.3) * np.exp(1j * rng.uniform(0, np.pi / 2)))
        D = {h: complex(*rng.normal(size=2)) for h in cm.ODD}
        S = {h: complex(*rng.normal(size=2)) for h in cm.ODD}
        Cv = {h: complex(*rng.normal(size=2)) * 0.3 for h in cm.EVEN}
        Cv[0] += 1
        Y = np.concatenate([[D[h] for h in cm.ODD], [S[h] for h in cm.ODD], [Cv[h] for h in cm.EVEN]])
        ref = m.rhs(xi, Y)
        dD, dS, dC = rhs_mine(xi, D, S, Cv, w)
        mine = np.concatenate([[dD[h] for h in cm.ODD], [dS[h] for h in cm.ODD], [dC[h] for h in cm.EVEN]])
        worst = max(worst, float(np.max(np.abs(mine - ref)) / np.max(np.abs(ref))))
    return worst


def check_series(P, V, C, N, w_float):
    """(P0b) the truncated series at xi0 = 0.1 e^{3 i pi / 8} against inner_np.Inner.series_at, relative difference"""
    inp = _inner_np()
    xs = [float(x) for x in cm.X_HAT]
    Fh = inp.Fh_from(np.array(xs), cm.M)
    m = inp.Inner(cm.M, w_float, Fh, True)
    xi0 = 0.1 * np.exp(3j * np.pi / 8)
    Y, jt, _ = m.series_at(xi0, J=200)
    z0 = xi0 * xi0
    mid = lambda x: complex(float(x.real.mid), float(x.imag.mid))   # noqa: E731
    Dd = {h: xi0 * sum(mid(P[j][h]) * z0 ** j for j in range(min(jt, N)) if h in P[j]) for h in cm.ODD}
    Sg = {h: z0 * sum(mid(V[j].get(h, iv.mpc(0)) + (1 + iv.mpc(0, h * cm.iv_params()[1])) * P[j][h]) * z0 ** j
                      for j in range(min(jt, N)) if h in P[j]) for h in cm.ODD}
    Cc = {h: sum(mid(C[j][h]) * z0 ** j for j in range(min(jt, N)) if h in C[j]) for h in cm.EVEN}
    mine = np.concatenate([[Dd[h] for h in cm.ODD], [Sg[h] for h in cm.ODD], [Cc[h] for h in cm.EVEN]])
    return float(np.max(np.abs(mine - Y)) / np.max(np.abs(Y))), int(jt)
