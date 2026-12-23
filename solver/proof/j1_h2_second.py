#!/usr/bin/env python3
"""Lemma J1, hypothesis H2 at M = 3, second implementation (proof/J1_h2_M3_second.md, #364).

Ball arithmetic (python-flint, acb), written from the formulas of proof/B5_inner.md 1 to 4 and proof/B_chain.md 17, not
from the first certificate. Imports no b5_bounds, b5_formulas, b5_label or j1_labelflow_M3_rev. It uses lemma S's series
and tube (lemma6_sector_M.py --M=3, tube over the +-1e-9 box: 5781 times the centre's, proof/J1_tube_box.md 2), and
b5_system.Model only as the oracle of its checks (never for a constant).

State Y = (P, Phi, C, vt) on the odd harmonics (P, Phi: -3, -1, 1, 3) and the even ones (C, vt: -4 ... 4). The field is
the exact M-model in inner variables (B5_inner 1.2, 1.3). Gains are Jacobian blocks of z G0 (B5_inner Lemma 2) by forward
automatic differentiation in ball arithmetic, over a cell of the path and the bootstrap ball around Y_in.

    python3 j1_h2_second.py check            field against the oracle, the series against the inner system (exit 0)
    python3 j1_h2_second.py check --mutate=NAME   NAME in sign, dropP, cells, c003: exit 1
Needs python-flint, mpmath (oracle only) and numpy. No 80-bit longdouble.
"""
import json
import math
import os
import sys

import numpy as np
from flint import acb, acb_mat, acb_poly, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

M = 3
ODD = [-3, -1, 1, 3]
EVEN = [-4, -2, 0, 2, 4]
NO, NE = len(ODD), len(EVEN)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "check")
MUT = OPTS.get("mutate")
PREC = 320


def zeros(*shape):
    return np.full(shape, acb(0), dtype=object)


def A_(x):
    return acb(x)


# ----------------------------------------------------------------------------------------------------------------------
# forward-mode automatic differentiation over acb arrays. v: ndarray of acb; d: list (one entry per seed) of ndarrays of
# the same shape, or None for a constant.
class AD:
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v = v
        self.d = d

    @property
    def n(self):
        return 0 if self.d is None else len(self.d)

    def _lift(self, o):
        return o if isinstance(o, AD) else AD(o if isinstance(o, np.ndarray) else acb(o), None)

    def __add__(self, o):
        o = self._lift(o)
        return AD(self.v + o.v, _comb(self, o, lambda a, b: a + b))

    __radd__ = __add__

    def __sub__(self, o):
        o = self._lift(o)
        return AD(self.v - o.v, _comb(self, o, lambda a, b: a - b, neg=True))

    def __rsub__(self, o):
        return self._lift(o) - self

    def __neg__(self):
        return AD(-self.v, None if self.d is None else [-x for x in self.d])

    def __mul__(self, o):          # elementwise (numpy broadcasting), or by a constant scalar
        o = self._lift(o)
        n = max(self.n, o.n)
        if n == 0:
            return AD(self.v * o.v, None)
        d = []
        for i in range(n):
            t = None
            if self.d is not None:
                t = self.d[i] * o.v
            if o.d is not None:
                u = self.v * o.d[i]
                t = u if t is None else t + u
            d.append(t)
        return AD(self.v * o.v, d)

    __rmul__ = __mul__

    def __truediv__(self, c):      # by a constant scalar
        c = acb(c)
        return AD(self.v / c, None if self.d is None else [x / c for x in self.d])

    def __matmul__(self, o):
        o = self._lift(o)
        n = max(self.n, o.n)
        if n == 0:
            return AD(self.v.dot(o.v), None)
        d = []
        for i in range(n):
            t = None
            if self.d is not None:
                t = self.d[i].dot(o.v)
            if o.d is not None:
                u = self.v.dot(o.d[i])
                t = u if t is None else t + u
            d.append(t)
        return AD(self.v.dot(o.v), d)


def _comb(a, b, f, neg=False):
    n = max(a.n, b.n)
    if n == 0:
        return None
    out = []
    for i in range(n):
        x = a.d[i] if a.d is not None else None
        y = b.d[i] if b.d is not None else None
        if x is None:
            out.append(-y if neg else y)
        elif y is None:
            out.append(x)
        else:
            out.append(f(x, y))
    return out


def to_mat(v):
    return acb_mat([[v[i, j] for j in range(v.shape[1])] for i in range(v.shape[0])])


def from_mat(m):
    return np.array([[m[i, j] for j in range(m.ncols())] for i in range(m.nrows())], dtype=object)


def inv(a):
    """matrix inverse with tangents: d(A^-1) = -A^-1 dA A^-1"""
    iv = from_mat(to_mat(a.v).inv())
    if a.d is None:
        return AD(iv, None)
    return AD(iv, [-iv.dot(x).dot(iv) for x in a.d])


def eye(n):
    e = zeros(n, n)
    for i in range(n):
        e[i, i] = acb(1)
    return AD(e)


def vec(x):
    """a 1-D object array as a column (n, 1)"""
    return x.reshape(-1, 1)


# convolution tables: out[o] = sum_{a + b = o} A[a] B[b], with a in aidx, b in bidx, o in oidx
_TAB = {}


def _tab(aidx, bidx, oidx):
    key = (tuple(aidx), tuple(bidx), tuple(oidx))
    if key not in _TAB:
        t = []
        for io, o in enumerate(oidx):
            for ia, a in enumerate(aidx):
                if (o - a) in bidx:
                    t.append((io, ia, bidx.index(o - a)))
        _TAB[key] = t
    return _TAB[key]


def _conv(av, bv, tab, no):
    out = zeros(no, 1)
    for io, ia, ib in tab:
        out[io, 0] = out[io, 0] + av[ia, 0] * bv[ib, 0]
    return out


def conv(a, aidx, b, bidx, oidx):
    """[a b] projected on oidx; a, b columns"""
    tab = _tab(aidx, bidx, oidx)
    no = len(oidx)
    n = max(a.n, b.n)
    v = _conv(a.v, b.v, tab, no)
    if n == 0:
        return AD(v)
    d = []
    for i in range(n):
        t = None
        if a.d is not None:
            t = _conv(a.d[i], b.v, tab, no)
        if b.d is not None:
            u = _conv(a.v, b.d[i], tab, no)
            t = u if t is None else t + u
        d.append(t)
    return AD(v, d)


def opmat(x, xidx, bidx, oidx):
    """the matrix of b -> [x b] from bidx to oidx (linear in x: tangents map through)"""
    tab = _tab(xidx, bidx, oidx)

    def build(xv):
        m = zeros(len(oidx), len(bidx))
        for io, ia, ib in tab:
            # entry (o, b) = x[o - b]
            pass
        return m

    def build2(xv):
        m = zeros(len(oidx), len(bidx))
        for o_i, o in enumerate(oidx):
            for b_i, b in enumerate(bidx):
                if (o - b) in xidx:
                    m[o_i, b_i] = xv[xidx.index(o - b), 0]
        return m

    v = build2(x.v)
    if x.d is None:
        return AD(v)
    return AD(v, [build2(t) for t in x.d])


def diag_of(vec_, n):
    m = zeros(n, n)
    for i in range(n):
        m[i, i] = vec_[i]
    return m


def setup_w(wf, A=None):
    """the frequency w = 2 pi wf / 1.64389375 (fixed_point_M.W0), as an acb"""
    return 2 * acb.pi() * acb(wf) / acb("1.64389375")


class Model:
    """the constants of the M-model for one parameter value: D = 1 + s, D2 = 2 + s on the odd harmonics, s = i mu w"""

    def __init__(self, w):
        self.w = w
        I = acb(0, 1)
        self.D = zeros(NO, 1)
        self.D2 = zeros(NO, 1)
        for i, mu in enumerate(ODD):
            self.D[i, 0] = 1 + I * mu * w
            self.D2[i, 0] = 2 + I * mu * w
        self.Dd = diag_of(self.D[:, 0], NO)
        self.D2d = diag_of(self.D2[:, 0], NO)
        self.I4 = eye(NO)


def field_exact(Mo, z, eps, P, Phi, C, vt):
    """the exact rates of B5_inner 1.2, 1.3 in the state (P, Phi, C, vt): returns (P', Phi', C', Xi, Q) as AD columns, with
    vt' = -(1 + eps) vt/(2 eps z) + Xi (the principal term is not returned). eps: AD (1x1) or a number. Phi' is the total
    derivative of the Phi relation (1.3), with eps Theta' = h/(2 z) so that no 1/eps appears."""
    z = acb(z)
    one = AD(zeros(1, 1) + acb(1))
    eps = eps if isinstance(eps, AD) else AD(zeros(1, 1) + acb(eps))
    e1 = eps * (one - eps)                                        # eps (1 - eps)
    I4 = Mo.I4
    Dd, D2d = AD(Mo.Dd), AD(Mo.D2d)
    CC = opmat(C, EVEN, ODD, ODD)                                 # Cop
    E0 = conv(P, ODD, P, ODD, EVEN) / 2                           # [P P]/2
    Th = vt + E0
    CTh = conv(C, EVEN, Th, EVEN, EVEN)
    BB = opmat(CTh, EVEN, ODD, ODD)                               # Bop
    CC2 = CC @ CC
    Mm = I4 - CC2 * (eps / z)
    Eop = CC @ (I4 - Dd * eps) + BB * (e1 * z)
    DP = AD(Mo.D) * P
    CBP = CC @ (BB @ P)
    rhs = Mm @ Phi + DP - CBP * e1
    Q = inv(Eop) @ rhs
    QQ = conv(Q, ODD, Q, ODD, EVEN)
    Eeps = E0 + QQ * (eps * (z / 2))
    A2 = (AD(Mo.D2) * Q) * (-z) + (BB @ P) * ((one - eps) * z)
    S = CC @ Phi + A2
    Pz = Phi / (2 * z)
    Cz = CTh * ((one - eps) / 2)
    TE = conv(Th, EVEN, Eeps, EVEN, EVEN)
    TT = conv(Th, EVEN, Th, EVEN, EVEN)
    h = Eeps - Th * (one + eps) + (TE - TT * (one - eps)) * (eps * z)
    CCz = opmat(Cz, EVEN, ODD, ODD)
    h2z = h / (2 * z)
    epsBz = opmat(conv(Cz, EVEN, Th, EVEN, EVEN) * eps + conv(C, EVEN, h2z, EVEN, EVEN), EVEN, ODD, ODD)
    Mz = CC2 * (eps / (z * z)) - (CCz @ CC + CC @ CCz) * (eps / z)
    Ez = CCz @ (I4 - Dd * eps) + BB * e1 + epsBz * ((one - eps) * z)
    K = (Eop @ S) / (2 * z * z) - Mz @ Phi + Ez @ Q - ((Dd - (CC @ BB) * e1) @ Phi) / (2 * z) \
        + (CCz @ (BB @ P)) * e1 + (CC @ (epsBz @ P)) * (one - eps)
    Phiz = inv(Mm) @ K
    PPphi = conv(P, ODD, Phi, ODD, EVEN)
    Evt = conv(E0, EVEN, vt, EVEN, EVEN)
    vv = conv(vt, EVEN, vt, EVEN, EVEN)
    TQQ = conv(Th, EVEN, QQ, EVEN, EVEN)
    Xi = (-E0 + QQ * (z / 2) - PPphi) / (2 * z) - (Evt + vv) / 2 + (TT + TQQ * (z / 2)) * (eps / 2)
    return Pz, Phiz, Cz, Xi, Q


# ----------------------------------------------------------------------------------------------------------------------
# the inner solution: lemma S's series (acb_poly in z, p over the box) and its tube
def centre_run():
    """lemma S at the centre (rp = 0.110, k = 12): N, k, the tube constant rho and the weights, as lemma6_tube_box.py"""
    import lemma6_sector_M as LS
    o = LS.lemma_S_M(3, "0.110", 12, box="0", verbose=False)
    return o


TUBEFAC = 5781            # proof/J1_tube_box.md 2: rho_box(1e-9) = 1.96013e6 = 5780.17 x the centre's 339.1123


def build_series(box="1e-9", prec=PREC, centre=None):
    """the formal series at the parameter box x +- box, N terms (the centre run's), with the tube data"""
    import lemma6_sector_M as LS
    import fixed_point_M as FPM
    ctx.prec = prec
    c0 = centre if centre is not None else centre_run()
    xs = LS.xs_of(3, box)
    sa, N, P, Q, C, R = FPM.setup_M(xs, 3, "0.110", prec, c0["N"], None)
    ctx.prec = prec
    rho = c0["rho"] * TUBEFAC if float(box) > 0 else c0["rho"]
    wts = c0["wts"]
    comps = c0["comps"]
    k = c0["k"]
    wp = {mu: arb(wts[comps.index(("p", mu))]) for mu in ODD}
    wv = {mu: arb(wts[comps.index(("v", mu))]) for mu in ODD}
    wc = {nu: arb(wts[comps.index(("c", nu))]) for nu in EVEN}
    w = sa.w
    return dict(sa=sa, N=N, P=P, Q=Q, C=C, k=k, rho=arb(rho), wp=wp, wv=wv, wc=wc, w=w, box=box, centre=c0)


def _shift(poly, m, name="", tol=None):
    """the polynomial divided by z^m, after checking that the m lowest coefficients are structural zeros (contain 0)"""
    cs = poly.coeffs()
    cs = cs + [acb(0)] * max(0, m + 1 - len(cs))
    for j in range(m):
        c = cs[j]
        if not (c.real.contains(0) and c.imag.contains(0)):
            raise ValueError(f"structural zero {name} order {j} is {c}")
    return acb_poly(cs[m:])


def derived_polys(S):
    """Phi = [C Q] - D P, Ct = (C - delta)/z, Phit = Phi/z, S0/(2 z^2) as polynomials in z, per harmonic"""
    sa = S["sa"]
    I = acb(0, 1)
    w = S["w"]
    Pp, Qp, Cp = S["P"], S["Q"], S["C"]
    D = {mu: 1 + I * mu * w for mu in ODD}
    D2 = {mu: 2 + I * mu * w for mu in ODD}
    zero = acb_poly([0])
    zpoly = acb_poly([0, 1])
    Phi = {}
    for mu in ODD:
        t = zero
        for nu in EVEN:
            if (mu - nu) in Qp:
                t = t + Cp[nu] * Qp[mu - nu]
        Phi[mu] = t - D[mu] * Pp[mu]
    Ct = {}
    for nu in EVEN:
        cs = Cp[nu].coeffs()
        c0 = cs[0]
        ref = acb(1) if nu == 0 else acb(0)
        if not ((c0 - ref).real.contains(0) and (c0 - ref).imag.contains(0)):
            raise ValueError(f"C_{nu}(0) = {c0}")
        Ct[nu] = acb_poly(cs[1:])
    Phit = {mu: _shift(Phi[mu], 1, f"Phi_{mu}") for mu in ODD}
    # S0 = Cop Phi + A2_0, A2_0 = -z D2 Q + z B0 P, B0 P = [[C E0] P], E0 = [P P]/2
    E0 = {}
    for nu in EVEN:
        t = zero
        for a in ODD:
            if (nu - a) in Pp:
                t = t + Pp[a] * Pp[nu - a]
        E0[nu] = t * acb("0.5")
    CE0 = {}
    for nu in EVEN:
        t = zero
        for a in EVEN:
            if (nu - a) in E0:
                t = t + Cp[a] * E0[nu - a]
        CE0[nu] = t
    S0 = {}
    for mu in ODD:
        t = zero
        for nu in EVEN:
            if (mu - nu) in Phi:
                t = t + Cp[nu] * Phi[mu - nu]
        bp = zero
        for nu in EVEN:
            if (mu - nu) in Pp:
                bp = bp + CE0[nu] * Pp[mu - nu]
        S0[mu] = t - zpoly * D2[mu] * Qp[mu] + zpoly * bp
    Q0p = {mu: _shift(S0[mu], 2, f"S0_{mu}") * acb("0.5") for mu in ODD}
    return dict(Phi=Phi, Ct=Ct, Phit=Phit, Q0p=Q0p, D=D, D2=D2)


# ----------------------------------------------------------------------------------------------------------------------
# the state on a cell: lemma S's series over the z-ball, the tube, the bootstrap ball
def ub(x):
    """a float no smaller than |x| (x acb or arb)"""
    a = abs(x).upper()
    return float(a) * (1 + 2.0 ** -45) + 1e-300


def disc(r):
    """an acb ball covering the disc of radius r (the upper bound r as arb)"""
    r = arb(r).upper() if not isinstance(r, arb) else r.upper()
    return acb(arb(0, r), arb(0, r))


def colv(d, idx):
    a = zeros(len(idx), 1)
    for i, k in enumerate(idx):
        a[i, 0] = d[k]
    return a


def state_at(S, DP, zb, rw=0.0, pw=0.0):
    """Y_in over the ball zb (an acb; the path or the sector cell): series + tube + the bootstrap ball (radius rw on P, Cm1,
    vt and rw |z| on Phi: n |W_j| <= rw m_j), as columns. Returns the derived columns (P, Q, C, Cm1, Ct, Phi, Phit, Q0p)."""
    k = S["k"]
    rho = S["rho"]
    rmax = arb(abs(zb).upper())
    I = acb(0, 1)
    w = S["w"]
    rk = rmax ** k
    ep = {mu: rho / S["wp"][mu] * rk for mu in ODD}
    ev = {mu: rho / S["wv"][mu] * rk for mu in ODD}
    ec = {nu: rho / S["wc"][nu] * rmax ** (k + 1) for nu in EVEN}
    eq = {mu: ev[mu] + abs(1 + I * mu * w).upper() * ep[mu] for mu in ODD}
    ePs, eQs, eCs = [x for x in ep.values()], [x for x in eq.values()], [x for x in ec.values()]
    P = {mu: S["P"][mu](zb) for mu in ODD}
    Q = {mu: S["Q"][mu](zb) for mu in ODD}
    C = {nu: S["C"][nu](zb) for nu in EVEN}
    # tube of Phi = [C Q] - D P: Sum |C| e_q + |Q| e_c + e_c e_q + |D| e_p
    ephi = {}
    for mu in ODD:
        t = abs(1 + I * mu * w).upper() * ep[mu]
        for nu in EVEN:
            if (mu - nu) in Q:
                t = t + abs(C[nu]).upper() * eq[mu - nu] + abs(Q[mu - nu]).upper() * ec[nu] + ec[nu] * eq[mu - nu]
        ephi[mu] = t
    Phi = {mu: DP["Phi"][mu](zb) for mu in ODD}
    Phit = {mu: DP["Phit"][mu](zb) for mu in ODD}
    Ct = {nu: DP["Ct"][nu](zb) for nu in EVEN}
    Q0p = {mu: DP["Q0p"][mu](zb) for mu in ODD}
    # Phit = Phi/z: the tube / |z|; Q0p = S0/(2 z^2): (|C| e_phi + |z|(|D2| e_q + |B0| e_p) + ...)/(2|z|^2), generous
    rzm = arb(abs(zb).lower()) if abs(zb).lower() > 0 else None
    big = {}
    for mu in ODD:
        big[mu] = 1
    rz = rmax
    maxC = max(abs(C[nu]).upper() for nu in EVEN) + max(ec.values())
    maxP = max(abs(P[mu]).upper() for mu in ODD) + max(ep.values())
    maxQ = max(abs(Q[mu]).upper() for mu in ODD)
    eS = 2 * (maxC * max(ephi.values()) + rz * 7 * max(eq.values()) + rz * 40 * (maxC * maxP * maxP + 1) * max(ep.values()))
    # tube radii divided by |z|, |z|^2: valid for the sup over the cell, relative to the ball radius rmax^(k-2)
    ephit = max(ephi.values()) / rz if rz > 0 else arb(0)
    ect = max(ec.values()) / rz if rz > 0 else arb(0)
    eq0p = eS / (2 * rz * rz) if rz > 0 else arb(0)
    out = dict(
        P=colv({mu: P[mu] + disc(ep[mu] + rw) for mu in ODD}, ODD),
        Q=colv({mu: Q[mu] + disc(eq[mu] + rw) for mu in ODD}, ODD),
        Cc=colv({nu: C[nu] + disc(ec[nu] + rw) for nu in EVEN}, EVEN),
        Cm1=colv({nu: C[nu] - (1 if nu == 0 else 0) + disc(ec[nu] + rw) for nu in EVEN}, EVEN),
        Ct=colv({nu: Ct[nu] + disc(ect + rw / rz if rz > 0 else rw) for nu in EVEN}, EVEN),
        Phi=colv({mu: Phi[mu] + disc(ephi[mu] + rw * rz) for mu in ODD}, ODD),
        Phit=colv({mu: Phit[mu] + disc(ephit + rw) for mu in ODD}, ODD),
        Q0p=colv({mu: Q0p[mu] + disc(eq0p + rw / rz if rz > 0 else rw) for mu in ODD}, ODD),
        vt=colv({nu: disc(rw) for nu in EVEN}, EVEN),
        zb=zb, rmax=rmax)
    return out


def seeded(v, off, n):
    d = []
    for i in range(n):
        t = zeros(v.shape[0], 1)
        if off <= i < off + v.shape[0]:
            t[i - off, 0] = acb(1)
        d.append(t)
    return AD(v, d)


def unit_op(k):
    """the matrix of b -> [e_k b] (even index k) from ODD to ODD"""
    e = zeros(NE, 1)
    e[k, 0] = acb(1)
    return opmat(AD(e), EVEN, ODD, ODD).v


def jac_blocks(Mo, st):
    """upper bounds (float arrays) of the entries of the Jacobian blocks of z G0 in (P, Phi, C) and of the C row (1/2 [C (E0 +
    vt)]) in (P, C, vt), over the ball st. Keys FP, FF, FC (4x4, 4x4, 4x5), CP, CC, Cv (5x4, 5x5, 5x5)."""
    z = st["zb"]
    n = 18
    P = seeded(st["P"], 0, n)
    Phi = seeded(st["Phi"], 4, n)
    Cm1 = seeded(st["Cm1"], 8, n)
    vt = seeded(st["vt"], 13, n)
    d0 = zeros(NE, 1)
    d0[EVEN.index(0), 0] = acb(1)
    C = Cm1 + AD(d0)
    CC = opmat(C, EVEN, ODD, ODD)
    I4 = Mo.I4
    E0 = conv(P, ODD, P, ODD, EVEN) / 2
    CE0 = conv(C, EVEN, E0, EVEN, EVEN)
    B0 = opmat(CE0, EVEN, ODD, ODD)
    C0p = CE0 / 2
    Q0 = inv(CC) @ (Phi + AD(Mo.D) * P)
    T2 = (CC @ ((B0 @ P) - AD(Mo.D2) * Q0)) / 2
    T3 = conv(C0p, EVEN, Q0, ODD, ODD) * z
    T4 = -(AD(Mo.D) * Phi) / 2
    # T1 = Ctop (Cop + I) Phi / 2 with Ctop = (Cop - I)/z: the Phi/z of the C tangents is the stored Phit
    Ctop_v = opmat(AD(st["Ct"]), EVEN, ODD, ODD).v
    W = (CC.v + I4.v).dot(Phi.v)
    T1v = Ctop_v.dot(W) * acb("0.5")
    T1d = []
    for i in range(n):
        t = zeros(NO, 1)
        if 4 <= i < 8:
            k = i - 4
            e = zeros(NO, 1)
            e[k, 0] = acb(1)
            t = Ctop_v.dot((CC.v + I4.v).dot(e)) * acb("0.5")
        elif 8 <= i < 13:
            k = i - 8
            U = unit_op(k)
            t = U.dot((CC.v + I4.v).dot(st["Phit"])) * acb("0.5") + Ctop_v.dot(U.dot(Phi.v)) * acb("0.5")
        T1d.append(t)
    T1 = AD(T1v, T1d)
    zG0 = T1 + T2 + T3 + T4
    Crow = conv(C, EVEN, E0 + vt, EVEN, EVEN) / 2

    def blk(ad, off, ncol, nrow):
        return np.array([[ub(ad.d[off + j][i, 0]) for j in range(ncol)] for i in range(nrow)])
    g = dict(FP=blk(zG0, 0, NO, NO), FF=blk(zG0, 4, NO, NO), FC=blk(zG0, 8, NE, NO),
             CP=blk(Crow, 0, NO, NE), CC=blk(Crow, 8, NE, NE), Cv=blk(Crow, 13, NE, NE))
    g["_val"] = (zG0, Crow)
    return g


def forcing(Mo, st, tau0):
    """R_Phi (4), R_C (5), T_F (5): upper bounds over the ball st with |eps / z| <= tau0 (the tau of B5_inner 4).
    R_Phi = |d f_Phi / d tau| at tau in the disc (mean value: f(tau) - f(0) = tau f'(tau*)), tau = eps / z, z r_Phi / eps =
    (f(tau) - f(0)) / tau, with S0/(2 z^2) taken as the series' Q0p (the solution's own rate) and no division by z."""
    z = st["zb"]
    one = AD(zeros(1, 1) + acb(1))
    tau = AD(zeros(1, 1) + disc(tau0), [zeros(1, 1) + acb(1)])
    eps = tau * z
    I4, Dd, D2d = Mo.I4, AD(Mo.Dd), AD(Mo.D2d)
    P, Phit, Cc = AD(st["P"]), AD(st["Phit"]), AD(st["Cc"])
    Phi = AD(st["Phi"])
    CC = opmat(Cc, EVEN, ODD, ODD)
    E0 = conv(P, ODD, P, ODD, EVEN) / 2
    CE0 = conv(Cc, EVEN, E0, EVEN, EVEN)
    B = opmat(CE0, EVEN, ODD, ODD)
    C0p = CE0 / 2
    CC0p = opmat(C0p, EVEN, ODD, ODD)
    CC2 = CC @ CC
    e1 = eps * (one - eps)
    Mm = I4 - CC2 * tau
    Eop = CC @ (I4 - Dd * eps) + B * (e1 * z)
    BP = B @ P
    rhs = Mm @ Phi + AD(Mo.D) * P - (CC @ BP) * e1
    Q = inv(Eop) @ rhs
    # q1 = dQ/dtau / z, explicitly (no division): Eop^-1 { -Cop^2 Phit - (1 - 2 eps) Cop B P + (Cop D - z (1 - 2 eps) B) Q }
    two = AD(zeros(1, 1) + acb(2))
    omt = one - two * eps
    q1 = inv(Eop).v.dot(-(CC2 @ Phit).v - ((CC @ BP) * omt).v + ((CC @ Dd - B * (omt * z)) @ Q).v)
    Sd = -(AD(Mo.D2) * AD(q1) + BP) / 2                         # d Sdiv / d tau
    Sdiv = AD(st["Q0p"] + Sd.v * tau.v[0, 0], [Sd.v])           # Sdiv = Q0p + tau Sd(tau*): mean value over the tau-disc
    Cz = (one - eps) * C0p
    CCz = opmat(Cz, EVEN, ODD, ODD)
    QQ = conv(Q, ODD, Q, ODD, EVEN)
    H = -E0 + QQ * (z / 2) + conv(E0, EVEN, E0, EVEN, EVEN) * (eps * z) + conv(E0, EVEN, QQ, EVEN, EVEN) * (eps * z * z / 2)
    epsBz = opmat(conv(C0p, EVEN, E0, EVEN, EVEN) * e1 + conv(Cc, EVEN, H, EVEN, EVEN) * (tau / 2), EVEN, ODD, ODD)
    MzPhi = (CC2 @ Phit) * tau - ((CCz @ CC + CC @ CCz) @ Phit) * (tau * z)
    Ez = CCz @ (I4 - Dd * eps) + B * e1 + epsBz * ((one - eps) * z)
    K = Eop @ Sdiv - MzPhi + Ez @ Q - ((Dd - (CC @ B) * e1) @ Phit) / 2 + (CCz @ BP) * e1 + (CC @ (epsBz @ P)) * (one - eps)
    f = inv(Mm) @ K
    RPhi = np.array([ub(f.d[0][i, 0]) for i in range(NO)])
    # R_C = |[C E0]| / 2; T_F = |z Xi| with Theta = E0 (vt = 0)
    RC = np.array([ub(C0p.v[i, 0]) for i in range(NE)])
    TT = conv(E0, EVEN, E0, EVEN, EVEN)
    TQQ = conv(E0, EVEN, QQ, EVEN, EVEN)
    PPphit = conv(P, ODD, Phit, ODD, EVEN)
    zXi = (-E0 + QQ * (z / 2) - PPphit * z) / 2 + (TT + TQQ * (z / 2)) * (eps * z / 2)
    TF = np.array([ub(zXi.v[i, 0]) for i in range(NE)])
    return dict(RPhi=RPhi, RC=RC, TF=TF, f=f, zXi=zXi, Q=Q)
