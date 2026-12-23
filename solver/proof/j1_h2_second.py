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

M = int(next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--M=")), "3"))
ODD = [mu for mu in range(-M, M + 1) if mu % 2]
EVEN = [nu for nu in range(-(M + 1), M + 2) if nu % 2 == 0]
NO, NE = len(ODD), len(EVEN)
RPS = {1: "0.141", 3: "0.110"}[M]          # lemma S's r_p (B_chain 17.1 at M = 1, J1_lemma cap at M = 3)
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
    o = LS.lemma_S_M(M, RPS, 12, box="0", verbose=False)
    return o


TUBEFAC = 5781            # proof/J1_tube_box.md 2: rho_box(1e-9) = 1.96013e6 = 5780.17 x the centre's 339.1123


def build_series(box="1e-9", prec=PREC, centre=None):
    """the formal series at the parameter box x +- box, N terms (the centre run's), with the tube data"""
    import lemma6_sector_M as LS
    import fixed_point_M as FPM
    ctx.prec = prec
    c0 = centre if centre is not None else centre_run()
    xs = LS.xs_of(M, box)
    sa, N, P, Q, C, R = FPM.setup_M(xs, M, RPS, prec, c0["N"], None)
    ctx.prec = prec
    if float(box) > 0 and M != 3:
        raise ValueError("a tube over a parameter box is proved at M = 3 only (J1_tube_box.md)")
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
    maxPhi = max(abs(Phi[mu]).upper() for mu in ODD) + max(ephi.values())
    eS = 2 * (maxC * max(ephi.values()) + maxPhi * max(ec.values()) + rz * 7 * max(eq.values())
              + rz * 40 * ((maxC * maxP * maxP + 1) * max(ep.values()) + maxP ** 3 * max(ec.values())))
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
    n = 2 * NO + 2 * NE
    oP, oF, oC, oV = 0, NO, 2 * NO, 2 * NO + NE
    P = seeded(st["P"], oP, n)
    Phi = seeded(st["Phi"], oF, n)
    Cm1 = seeded(st["Cm1"], oC, n)
    vt = seeded(st["vt"], oV, n)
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
        if oF <= i < oF + NO:
            k = i - oF
            e = zeros(NO, 1)
            e[k, 0] = acb(1)
            t = Ctop_v.dot((CC.v + I4.v).dot(e)) * acb("0.5")
        elif oC <= i < oC + NE:
            k = i - oC
            U = unit_op(k)
            t = U.dot((CC.v + I4.v).dot(st["Phit"])) * acb("0.5") + Ctop_v.dot(U.dot(Phi.v)) * acb("0.5")
        T1d.append(t)
    T1 = AD(T1v, T1d)
    zG0 = T1 + T2 + T3 + T4
    Crow = conv(C, EVEN, E0 + vt, EVEN, EVEN) / 2

    def blk(ad, off, ncol, nrow):
        return np.array([[ub(ad.d[off + j][i, 0]) for j in range(ncol)] for i in range(nrow)])
    g = dict(FP=blk(zG0, oP, NO, NO), FF=blk(zG0, oF, NO, NO), FC=blk(zG0, oC, NE, NO),
             CP=blk(Crow, oP, NO, NE), CC=blk(Crow, oC, NE, NE), Cv=blk(Crow, oV, NE, NE))
    g["_val"] = (zG0, Crow)

    def bb(ad, off, ncol, nrow):
        return np.array([[ad.d[off + j][i, 0] for j in range(ncol)] for i in range(nrow)], dtype=object)
    g["_ball"] = dict(FP=bb(zG0, oP, NO, NO), FF=bb(zG0, oF, NO, NO), FC=bb(zG0, oC, NE, NO), CP=bb(Crow, oP, NO, NE),
                      CC=bb(Crow, oC, NE, NE))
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


def g_exact(Mo, st, tau):
    """g = z Phi' of the exact field (eps = tau z) and zXi at a state ball st with vt = st['vt'] (a polydisc, not the inner
    solution): returns (g (4), zXi (5)), without division by z. Equal to field_exact's z Phi' (check)."""
    z = st["zb"]
    one = AD(zeros(1, 1) + acb(1))
    tau = AD(zeros(1, 1) + tau)
    eps = tau * z
    e1 = eps * (one - eps)
    I4, Dd = Mo.I4, AD(Mo.Dd)
    P, Phit, Cc, vt = AD(st["P"]), AD(st["Phit"]), AD(st["Cc"]), AD(st["vt"])
    Phi = Phit * z
    CC = opmat(Cc, EVEN, ODD, ODD)
    E0 = conv(P, ODD, P, ODD, EVEN) / 2
    Th = vt + E0
    CTh = conv(Cc, EVEN, Th, EVEN, EVEN)
    B = opmat(CTh, EVEN, ODD, ODD)
    CC2 = CC @ CC
    Mm = I4 - CC2 * tau
    Eop = CC @ (I4 - Dd * eps) + B * (e1 * z)
    BP = B @ P
    Q = inv(Eop) @ (Mm @ Phi + AD(Mo.D) * P - (CC @ BP) * e1)
    QQ = conv(Q, ODD, Q, ODD, EVEN)
    Eeps = E0 + QQ * (eps * z / 2)
    Ahat = -(AD(Mo.D2) * Q) + BP * (one - eps)
    Sdz = (CC @ Phit + Ahat) / 2
    TE = conv(Th, EVEN, Eeps, EVEN, EVEN)
    TT = conv(Th, EVEN, Th, EVEN, EVEN)
    h = Eeps - Th * (one + eps) + (TE - TT * (one - eps)) * (eps * z)
    Cz = CTh * ((one - eps) / 2)
    CCz = opmat(Cz, EVEN, ODD, ODD)
    zEB = opmat(conv(Cz, EVEN, Th, EVEN, EVEN) * (eps * z) + conv(Cc, EVEN, h / 2, EVEN, EVEN), EVEN, ODD, ODD)
    zMzPhi = (CC2 @ Phi) * tau - ((CCz @ CC + CC @ CCz) @ Phi) * eps
    zEz = (CCz @ (I4 - Dd * eps)) * z + B * (e1 * z) + zEB * ((one - eps) * z)
    zK = Eop @ Sdz - zMzPhi + zEz @ Q - ((Dd - (CC @ B) * e1) @ Phi) / 2 + (CCz @ BP) * (e1 * z) + (CC @ (zEB @ P)) * (one - eps)
    g = inv(Mm) @ zK
    PPphit = conv(P, ODD, Phit, ODD, EVEN)
    Evt = conv(E0, EVEN, vt, EVEN, EVEN)
    vv = conv(vt, EVEN, vt, EVEN, EVEN)
    TQQ = conv(Th, EVEN, QQ, EVEN, EVEN)
    zXi = (-E0 + QQ * (z / 2) - PPphit * z) / 2 - (Evt + vv) * (z / 2) + (TT + TQQ * (z / 2)) * (eps * z / 2)
    return g, zXi


# ----------------------------------------------------------------------------------------------------------------------
# geometry: lemma S's domain, the path gamma', the sector
RP = arb(RPS)
U0 = arb(2).sqrt() / (RP * RP)


def in_domain(ra, rb, ta, tb):
    """the polar cell r in [ra, rb], theta in [ta, tb] lies in D: 0 <= theta <= pi and U0 r <= cos + sin at both ends of
    the theta interval (the right side is concave on [-pi/4, 3pi/4]); returns the arb ratio U0 rb / min(cos + sin)"""
    if not (ta >= 0 and tb <= 3.0):
        return False, None
    cs = lambda t: arb(t).cos() + arb(t).sin()
    m = min(float((cs(ta)).lower()), float((cs(tb)).lower()))
    ratio = U0 * arb(rb) / arb(m)
    return bool(ratio < 1), float(ratio.upper())


def polar_box(ra, rb, ta, tb):
    r = arb(0.5 * (ra + rb), 0.5 * (rb - ra) * (1 + 1e-12) + 1e-300)
    th = arb(0.5 * (ta + tb), 0.5 * (tb - ta) * (1 + 1e-12) + 1e-300)
    return acb(r * th.cos(), r * th.sin())


class Cfg:
    lnn = 82.0
    rw = 1e-20
    tau1 = 0.01
    rho = 0.01
    delta = dict(P=1.0, F=200.0, C=10.0, v=20.0)
    kappa = 0.3
    z0 = 0.002


def eps0():
    return float(math.exp(-Cfg.lnn))


def tau0():
    return float(math.exp(-0.6 * Cfg.lnn))


G_IN = 100.0          # the Schwarz and Cauchy constants G, G_Xi of the eps-parts are assumed <= G_IN and checked on every cell


def g_check(Mo, S, DP, zb, nang=8):
    """G = sup |z Phi'| and GX = sup |z Xi| over the polydisc of radius rho and the circle |tau| = tau1 (arcs covered by discs) on the
    cell zb: raises if either exceeds G_IN"""
    st = state_at(S, DP, zb, Cfg.rho)
    r = Cfg.tau1
    d = r * math.pi / nang * 1.01
    G = GX = 0.0
    for a in range(nang):
        c = acb(r * math.cos(2 * math.pi * (a + 0.5) / nang), r * math.sin(2 * math.pi * (a + 0.5) / nang)) + disc(d)
        g, zx = g_exact(Mo, st, c)
        G = max(G, max(ub(g.v[i, 0]) for i in range(NO)))
        GX = max(GX, max(ub(zx.v[i, 0]) for i in range(NE)))
    if G > G_IN or GX > G_IN:
        raise ValueError(f"G = {G}, G_Xi = {GX} exceed G_IN = {G_IN} on a cell")
    return G, GX


def cell_consts(Mo, S, DP, zb, rw=None, ell=None):
    rw = Cfg.rw if rw is None else rw
    g_check(Mo, S, DP, zb)
    st = state_at(S, DP, zb, rw)
    g = jac_blocks(Mo, st)
    f = forcing(Mo, st, tau0())
    out = {k: g[k] for k in ("FP", "FF", "FC", "CP", "CC", "Cv")}
    out.update(RPhi=f["RPhi"], RC=f["RC"], TF=f["TF"])
    return out


def ell_const(Mo, S, DP, zbs, nang=8):
    """G = sup |z Phi'| over the polydisc (radius rho) and |tau| = tau1, GX = sup |z Xi|: the Schwarz and Cauchy constants of
    B5_inner 4: l = 4 G tau0 / (rho tau1), Lambda = 2 GX / rho"""
    G = 0.0
    GX = 0.0
    r = Cfg.tau1
    d = r * math.pi / nang * 1.01
    for zb in zbs:
        st = state_at(S, DP, zb, Cfg.rho)
        for a in range(nang):
            c = acb(r * math.cos(2 * math.pi * (a + 0.5) / nang), r * math.sin(2 * math.pi * (a + 0.5) / nang)) + disc(d)
            g, zx = g_exact(Mo, st, c)
            G = max(G, max(ub(g.v[i, 0]) for i in range(NO)))
            GX = max(GX, max(ub(zx.v[i, 0]) for i in range(NE)))
    return G, GX


def merge(a, b):
    return {k: np.maximum(a[k], b[k]) for k in a}


def sector_sups(Mo, S, DP, Z, kappa, nr=34, nth=18, r0=2e-5, grow=1.25, verbose=False):
    """sup of every constant over the sector {|z| <= Z, 0 <= arg z <= alpha} on polar cells; checks every cell in D"""
    al = math.pi / 2 + kappa
    edges = [0.0, r0]
    while edges[-1] < Z:
        edges.append(min(edges[-1] * grow, Z))
    th = np.linspace(0, al, nth + 1)
    tot = None
    worst = 0.0
    zbs = []
    for i in range(len(edges) - 1):
        for j in range(nth):
            ok, ratio = in_domain(edges[i], edges[i + 1], th[j], th[j + 1])
            worst = max(worst, ratio)
            if not ok:
                raise ValueError(f"sector cell leaves D: r [{edges[i]}, {edges[i+1]}], theta [{th[j]}, {th[j+1]}]")
            zb = polar_box(edges[i], edges[i + 1], th[j], th[j + 1])
            c = cell_consts(Mo, S, DP, zb)
            tot = c if tot is None else merge(tot, c)
            if (i + j) % 5 == 0:
                zbs.append(zb)
    tot["ratio_D"] = worst
    tot["_zbs"] = zbs
    return tot


# ----------------------------------------------------------------------------------------------------------------------
# B5(1)'s super-solution at the working radius Z on the sector (B5_inner 4), from this code's sups
def b5_start(Z, kappa, sec, ell, Lam, delta=None):
    """x with b + L x < x (every component) for the matrix L of B5_inner 4 built from the sector sups sec; returns x (P 4,
    Phi 4, C 5, vt 5), the Perron root, and the check of the strict inequality in arb (None if rho(L) >= 1)"""
    delta = Cfg.delta if delta is None else delta
    sk = math.sin(kappa)
    a = sk / 2
    f1, f2 = 1 / (a - sk * Z), 1 / (a - 2 * sk * Z)
    G, GX = ell
    lj = 4 * G * tau0() / (Cfg.rho * Cfg.tau1)
    Lam_ = 2 * GX / Cfg.rho
    n = NO + NO + NE + NE
    iP, iF, iC, iV = 0, NO, 2 * NO, 2 * NO + NE
    L = np.zeros((n, n))
    for m in range(NO):
        L[iP + m, iF + m] = Z / 2
    L[iF:iF + NO, iP:iP + NO] = sec["FP"] * f1 + lj * f1
    L[iF:iF + NO, iC:iC + NE] = sec["FC"] * f1 + lj * f1
    L[iF:iF + NO, iF:iF + NO] = sec["FF"] * Z * f2 + lj * f1
    L[iF:iF + NO, iV:iV + NE] = lj * f1
    L[iC:iC + NE, iP:iP + NO] = sec["CP"] * Z
    L[iC:iC + NE, iC:iC + NE] = sec["CC"] * Z
    L[iC:iC + NE, iV:iV + NE] = sec["Cv"] * Z
    L[iV:iV + NE, :] = 2 * eps0() * Lam_
    b = np.zeros(n)
    b[iP:iP + NO] = delta["P"]
    b[iF:iF + NO] = sec["RPhi"] * f1 + delta["F"]
    b[iC:iC + NE] = sec["RC"] * Z + delta["C"]
    b[iV:iV + NE] = 2 * sec["TF"] + delta["v"]
    rho = float(max(abs(np.linalg.eigvals(L))))
    if rho >= 1:
        return None, rho, None
    x = np.linalg.solve(np.eye(n) - L, b) * (1 + 1e-7)
    # strict inequality b + L x < x in arb with the upper bounds above (rounded up by 1e-12 relative)
    lhs = [arb(b[i]) + sum(arb(L[i, j]) * arb(x[i * 0 + j]) for j in range(n)) for i in range(n)]
    ok = all(bool(lhs[i] * (1 + arb("1e-12")) < arb(x[i])) for i in range(n))
    return x, rho, ok


# ----------------------------------------------------------------------------------------------------------------------
# the path gamma' and its majorant (a linear Metzler system in the arclength s)
def path_cells(t, c, kappa=None, z0=None, wray=0.004, dth=0.004):
    """cells of gamma': the ray arg z = pi/2 + kappa from |z| = z0 to r1 = t exp(-c alpha), then the spiral rho = t exp(-c theta),
    theta from alpha to 0. Each cell: box, rmin, rmax (floats, rmin rounded down), length (arb), dmin (the lower bound of
    Re(1/z)'/2 along s), sin(phi), in-D ratio"""
    kappa = Cfg.kappa if kappa is None else kappa
    z0 = Cfg.z0 if z0 is None else z0
    al = math.pi / 2 + kappa
    r1 = t * math.exp(-c * al)
    cells = []
    redges = [z0 * math.exp(wray * i) for i in range(int(math.log(r1 / z0) / wray) + 1)]
    redges = [e for e in redges if e < r1 * (1 - 1e-9)] + [r1]
    nr = len(redges) - 1
    sk = arb(kappa).sin()
    for i in range(nr):
        ra, rb = float(redges[i]), float(redges[i + 1])
        ok, ratio = in_domain(ra, rb, al, al)
        zb = polar_box(ra, rb, al, al)
        dmin = (sk / (2 * arb(rb) ** 2)).lower()
        cells.append(dict(kind="ray", zb=zb, rmin=ra * (1 - 1e-14), rmax=rb * (1 + 1e-14), len=arb(rb) - arb(ra), dmin=(-1 if MUT == "sign" else 1) * float(dmin) * (1 - 1e-12),
                          sinphi=1.0, ok=ok, ratio=ratio))
    nt = max(1, int(math.ceil(al / dth)))
    tedges = np.linspace(al, 0.0, nt + 1)
    cc = arb(c)
    sq = (1 + cc * cc).sqrt()
    tt = arb(t)
    for i in range(nt):
        ta, tb = float(tedges[i]), float(tedges[i + 1])           # theta decreases from ta to tb
        ra, rb = t * math.exp(-c * ta), t * math.exp(-c * tb)
        ok, ratio = in_domain(ra, rb, tb, ta)
        zb = polar_box(ra, rb, tb, ta)
        th = arb(0.5 * (ta + tb), 0.5 * (ta - tb) * (1 + 1e-12))
        rr = arb(0.5 * (ra + rb), 0.5 * (rb - ra) * (1 + 1e-12))
        num = th.sin() - cc * th.cos()
        d = num / (rr * rr * sq) / 2
        length = tt * sq / cc * ((-cc * arb(tb)).exp() - (-cc * arb(ta)).exp()) if c > 0 else tt * arb(ta - tb)
        cells.append(dict(kind="spiral", zb=zb, rmin=ra * (1 - 1e-14), rmax=rb * (1 + 1e-14), len=length, dmin=(-1 if MUT == "sign" else 1) * (float(d.lower()) * (1 - 1e-12) if d.lower() > 0 else float(d.lower()) * (1 + 1e-12)),
                          sinphi=float((cc / sq).lower()) * (1 - 1e-14), ok=ok, ratio=ratio))
    return cells


def cell_matrix(cc, geo, xv, forcing=True):
    """the 14 x 14 majorant matrix of one cell (x_P 0..3, y = x_Phi |z| 4..7, x_C 8..12, forcing 13), as arb entries; xv: the
    vt bound per even harmonic (a numpy array)"""
    rmin = geo["rmin"]
    ir = arb(1) / arb(rmin)
    n = 2 * NO + NE + 1
    A = [[arb(0)] * n for _ in range(n)]
    lj, Lam = cc.get("_lj", 0.0), 0.0
    xvm = float(np.max(xv))
    for m in range(NO):
        A[m][NO + m] = ir / 2
        for k in range(NO):
            A[NO + m][NO + k] = (arb(cc["FF"][m, k]) + arb(lj) * ir) * ir
            A[NO + m][k] = (arb(0 if MUT == "dropP" else cc["FP"][m, k]) + arb(lj)) * ir
        for k in range(NE):
            A[NO + m][2 * NO + k] = (arb(cc["FC"][m, k]) + arb(lj)) * ir
        A[NO + m][NO + m] = A[NO + m][NO + m] - arb(geo["dmin"])
        A[NO + m][n - 1] = ((arb(cc["RPhi"][m]) if forcing else arb(0)) + arb(lj) * arb(xvm)) * ir
    for nu in range(NE):
        for k in range(NO):
            A[2 * NO + nu][k] = arb(cc["CP"][nu, k])
        for k in range(NE):
            A[2 * NO + nu][2 * NO + k] = arb(cc["CC"][nu, k])
        f = sum(arb(cc["Cv"][nu, k]) * arb(float(xv[k])) for k in range(NE))
        A[2 * NO + nu][n - 1] = (arb(cc["RC"][nu]) if forcing else arb(0)) + f
    return A


def march(cells, consts, x0, Lj, forcing=True, hom=False):
    """x0: dict P (4), F (4), C (5), v (5) at the first cell's start. Returns the x at every cell end (list) and the final."""
    z0 = cells[0]["rmin"] / (1 - 1e-14)
    y = [arb(float(v)) for v in x0["P"]] + [arb(float(v)) * arb(z0) for v in x0["F"]] + [arb(float(v)) for v in x0["C"]]
    xv0 = np.array(x0["v"])
    out = []
    n = len(y) + 1
    for geo, cc in zip(cells, consts):
        cc = dict(cc)
        cc["_lj"] = Lj
        if hom:
            xv = np.ones(NE)
        else:
            xv = xv0 + 2 * cc["TF"] / geo["sinphi"]
        A = cell_matrix(cc, geo, xv, forcing)
        M = acb_mat_arb(A, geo["len"])
        E = M.exp()
        yn = []
        for i in range(n - 1):
            v = sum((E[i, j] * y[j] for j in range(n - 1)), arb(0)) + E[i, n - 1]
            yn.append(arb(v.upper()) if v.upper() > 0 else arb(0))
        y = yn
        out.append(y)
    return out


def acb_mat_arb(A, ln):
    from flint import arb_mat
    n = len(A)
    return arb_mat([[A[i][j] * ln for j in range(n)] for i in range(n)])


# ----------------------------------------------------------------------------------------------------------------------
# the real axis in the label frame (J1_lemma 3(b) at M = 3): V, Lambda of the transport generator G = J_F(0)
def label_setup(Mo, S, DP):
    zb = acb(arb(0, 1e-30), arb(0, 1e-30))
    st = state_at(S, DP, zb, 0.0)
    g = jac_blocks(Mo, st)
    FF = g["_ball"]["FF"]
    G = acb_mat([[FF[i, j] for j in range(NO)] for i in range(NO)])
    ev, V = G.eig(right=True)
    # unit 2-norm columns
    cols = []
    for j in range(NO):
        nrm = sum((abs(V[i, j]) ** 2 for i in range(NO)), arb(0)).sqrt()
        cols.append(nrm)
    V = acb_mat([[V[i, j] / cols[j] for j in range(NO)] for i in range(NO)])
    Vi = V.inv()
    mu = [e.real for e in ev]
    delta = max((mu[i] - mu[j]).upper() for i in range(NO) for j in range(NO))
    return dict(G=G, ev=ev, V=V, Vi=Vi, mu=mu, delta=arb(delta), FF0=FF)


def absmat(Mx):
    return np.array([[ub(Mx[i, j]) for j in range(Mx.ncols())] for i in range(Mx.nrows())])


BRIDGE_SUP = {}


def bridge_reach(Mo, S, DP, LS, anchor, t_i, u, pad, lj, Ljx, wcell=0.002, cache=None, stop_on_fail=True, forced=True):
    """propagate the label-frame majorant from the real anchor t_i (physical bounds per unit eps: anchor dict P, F, C, v) to u,
    checking 2 eps x' <= pad at every cell; returns (reach, list of (z, max x' eps), the x' at the reach)"""
    eps = eps0()
    V, Vi, mu = LS["V"], LS["Vi"], LS["mu"]
    delta = LS["delta"]
    Va, Via = absmat(V), absmat(Vi)
    npts = int(math.ceil(math.log(u / t_i) / wcell)) + 1
    zs = np.geomspace(t_i, u, npts)
    t_ = arb(t_i)
    eh = (arb(1) / (2 * t_)).exp()
    n = 2 * NO + NE + 1
    a = [sum((arb(Via[i, j]) * arb(float(anchor["F"][j])) * t_ for j in range(NO)), arb(0)) * (t_ ** (-mu[i])) * eh for i in range(NO)]
    uP = [eh * arb(float(anchor["P"][m])) for m in range(NO)]
    uC = [eh * arb(float(anchor["C"][k])) for k in range(NE)]
    w = a + uP + uC
    xv = np.array(anchor["v"], dtype=float)
    worst = []
    trace = []
    reach = t_i
    ok_all = True
    for ci in range(len(zs) - 1):
        if MUT == "cells" and ci % 2 == 1:                       # MUTATION: every second tile of the real axis dropped
            continue
        za, zb_ = float(zs[ci]), float(zs[ci + 1])
        zbox = polar_box(za, zb_, 0.0, 0.0)
        key = (round(za, 12), round(zb_, 12))
        if cache is not None and key in cache:
            cc, bl = cache[key]
        else:
            g_check(Mo, S, DP, zbox)
            st = state_at(S, DP, zbox, pad)
            g = jac_blocks(Mo, st)
            f = forcing(Mo, st, tau0())
            cc = dict(g=dict((k, g[k]) for k in ("FP", "FF", "FC", "CP", "CC", "Cv")), RPhi=f["RPhi"], RC=f["RC"], TF=f["TF"])
            bl = g["_ball"]
            zinv = arb(1) / zbox
            M1 = acb_mat([[bl["FF"][i, j] - (LS["G"][i, j]) for j in range(NO)] for i in range(NO)])
            M1 = Vi * M1 * V
            Aff = absmat(acb_mat([[M1[i, j] * (acb(1) / zbox) for j in range(NO)] for i in range(NO)]))
            Pm = absmat(acb_mat([[sum((Vi[i, k] * bl["FP"][k, j] for k in range(NO)), acb(0)) / zbox for j in range(NO)] for i in range(NO)]))
            Cm = absmat(acb_mat([[sum((Vi[i, k] * bl["FC"][k, j] for k in range(NO)), acb(0)) / zbox for j in range(NE)] for i in range(NO)]))
            bl = dict(Aff=Aff, Pm=Pm, Cm=Cm)
            if cache is not None:
                cache[key] = (cc, bl)
        for k_ in ("FP", "FF", "FC", "CP", "CC", "Cv"):
            BRIDGE_SUP[k_] = max(BRIDGE_SUP.get(k_, 0.0), float(np.max(cc["g"][k_])))
        for k_ in ("RPhi", "RC", "TF"):
            BRIDGE_SUP[k_] = max(BRIDGE_SUP.get(k_, 0.0), float(np.max(cc[k_])))
        for k_ in ("Aff", "Pm", "Cm"):
            BRIDGE_SUP["label_" + k_] = max(BRIDGE_SUP.get("label_" + k_, 0.0), float(np.max(bl[k_])))
        za_a, zb_a = arb(za), arb(zb_)
        ln = zb_a - za_a
        ehb = (arb(1) / (2 * za_a)).exp()
        Xv = xv + (2 * cc["TF"] if forced else 0.0)
        xvm = float(np.max(Xv))
        if not forced:
            cc = dict(cc, RPhi=cc["RPhi"] * 0, RC=cc["RC"] * 0)
        A = [[arb(0)] * n for _ in range(n)]
        pw = [za_a ** (-mu[i]) for i in range(NO)]
        dz = za_a ** (-LS["delta"])
        VV = Via.dot(Va)
        for i in range(NO):
            for k in range(NO):
                A[i][k] = arb(bl["Aff"][i, k]) * dz + arb(lj) * arb(float(VV[i, k])) / (za_a * za_a) * dz
                A[i][NO + k] = pw[i] * (arb(0 if MUT == "dropP" else bl["Pm"][i, k]) + arb(lj) * arb(float(Via[i].sum())) / za_a)
            for k in range(NE):
                A[i][2 * NO + k] = pw[i] * (arb(bl["Cm"][i, k]) + arb(lj) * arb(float(Via[i].sum())) / za_a)
            A[i][n - 1] = ehb * pw[i] * sum((arb(float(Via[i, k])) * (arb(cc["RPhi"][k]) + arb(lj) * arb(xvm)) for k in range(NO)), arb(0)) / za_a
        damp = arb(1) / (2 * zb_a * zb_a) * (-1 if MUT == "sign" else 1)
        for m in range(NO):
            for k in range(NO):
                A[NO + m][k] = arb(float(Va[m, k])) * (zb_a ** mu[k]) / (2 * za_a)
            A[NO + m][NO + m] = -damp
        for nu in range(NE):
            for k in range(NO):
                A[2 * NO + nu][NO + k] = arb(cc["g"]["CP"][nu, k])
            for k in range(NE):
                A[2 * NO + nu][2 * NO + k] = arb(cc["g"]["CC"][nu, k])
            A[2 * NO + nu][2 * NO + nu] = A[2 * NO + nu][2 * NO + nu] - damp
            A[2 * NO + nu][n - 1] = ehb * (arb(cc["RC"][nu]) + sum((arb(cc["g"]["Cv"][nu, k]) * arb(float(Xv[k])) for k in range(NE)), arb(0)))
        # nonnegative companion (no damping) bounds every point of the cell
        Ap = [[A[i][j] if (i != j or A[i][j] > 0) else arb(0) for j in range(n)] for i in range(n)]
        wv = w + [arb(1)]
        E = acb_mat_arb(A, ln).exp()
        Ep = acb_mat_arb(Ap, ln).exp()
        wn = [arb(sum((E[i, j] * wv[j] for j in range(n)), arb(0)).upper()) for i in range(n - 1)]
        wp = [arb(sum((Ep[i, j] * wv[j] for j in range(n)), arb(0)).upper()) for i in range(n - 1)]
        eb = (-(arb(1) / (2 * zb_a))).exp()
        xPp = [eb * wp[NO + m] for m in range(NO)]
        xCp = [eb * wp[2 * NO + k] for k in range(NE)]
        xFp = [eb * sum((arb(float(Va[m, k])) * (zb_a ** mu[k]) * wp[k] for k in range(NO)), arb(0)) / za_a for m in range(NO)]
        big = max(max(float(v.upper()) for v in xPp), max(float(v.upper()) for v in xCp), max(float(v.upper()) for v in xFp), float(np.max(Xv)))
        worst.append((zb_, big * eps))
        trace.append(dict(z=zb_, xP=[float(v.upper()) for v in xPp], xF=[float(v.upper()) for v in xFp], xC=[float(v.upper()) for v in xCp]))
        if not (2 * big * eps <= pad):
            ok_all = False
            if stop_on_fail:
                break
        w = wn
        reach = zb_
    return reach, ok_all, worst, trace


# ----------------------------------------------------------------------------------------------------------------------
def pick_c(t, kappa=None, z0=None, grid=None):
    """the smallest c on the grid for which every cell of gamma' lies in D (rigorous test); a gentler spiral costs less fast-mode
    growth near the real end"""
    for c in (grid if grid is not None else np.geomspace(0.005, 1.0, 120)):
        cells = path_cells(t, float(c), kappa, z0, wray=0.05, dth=0.02)
        if all(cl["ok"] for cl in cells):
            return float(c)
    return None


def run_target(Mo, S, DP, t, x0, lj, c=None, cache=None, hom=True, kappa=None, z0=None, mutate=None):
    c = pick_c(t, kappa, z0) if c is None else c
    cells = path_cells(t, c, kappa, z0)
    if MUT == "cells":                                  # MUTATION: every second tile of the path dropped
        cells = cells[::2]
    consts = []
    for cl in cells:
        key = (cl["kind"], round(cl["rmin"], 14), round(cl["rmax"], 14), t if cl["kind"] == "spiral" else 0)
        if cache is not None and key in cache:
            consts.append(cache[key])
        else:
            cc = cell_consts(Mo, S, DP, cl["zb"])
            consts.append(cc)
            if cache is not None:
                cache[key] = cc
    out = march(cells, consts, x0, lj)
    y = out[-1]
    rend = t
    res = dict(t=t, c=c, ncell=len(cells), ratio_D=max(cl["ratio"] for cl in cells), in_D=all(cl["ok"] for cl in cells),
               xP=[float(v.upper()) for v in y[:NO]], xF=[float(y[NO + m].upper()) / rend for m in range(NO)],
               xC=[float(v.upper()) for v in y[2 * NO:2 * NO + NE]],
               xv=[float(x0["v"][k] + 2 * consts[-1]["TF"][k] / cells[-1]["sinphi"]) for k in range(NE)],
               env=max(max(float(v.upper()) for v in yy[:NO] + yy[2 * NO:]) for yy in out),
               envF=max(max(float(yy[NO + m].upper()) / cl["rmin"] for m in range(NO)) for yy, cl in zip(out, cells)))
    res["sumF"] = sum(res["xF"])
    res["_cells"], res["_consts"] = cells, consts
    res["sup"] = {k: float(max(np.max(c_[k]) for c_ in consts)) for k in ("FP", "FF", "FC", "CP", "CC", "Cv", "RPhi", "RC", "TF")}
    res["lenS"] = float(sum(cl["len"] for cl in cells).mid())
    if hom:
        one = dict(P=np.ones(NO), F=np.ones(NO), C=np.ones(NE), v=np.ones(NE))
        oh = march(cells, consts, one, lj, forcing=False, hom=True)
        yh = oh[-1]
        xs = [float(v.upper()) for v in yh[:NO]] + [float(yh[NO + m].upper()) / rend for m in range(NO)] + [float(v.upper()) for v in yh[2 * NO:2 * NO + NE]]
        res["E_vol"] = math.log(max(xs))
    return res


def volterra_reference(cells, consts, x0, lj, t, c, per=6):
    """the path-ordered Volterra system of B5_inner 3 / J1_M3 1 in floating point on a fine grid along gamma', with the cells' gains
    but the exact geometry (|z|, Re 1/z, arclength) and the trapezoid rule: a second way to the numbers of `march`, sharing none
    of its algebra (no matrix exponential, no damping bound)"""
    al = math.pi / 2 + Cfg.kappa
    pts = []
    s0 = 0.0
    for ci, cl in enumerate(cells):
        ln = float(cl["len"].mid())
        for k in range(per):
            f = (k + 0.5) / per
            if cl["kind"] == "ray":
                r = cl["rmin"] + f * (cl["rmax"] - cl["rmin"])
                z = r * complex(math.cos(al), math.sin(al))
            else:
                ra, rb = cl["rmin"], cl["rmax"]
                r = ra + f * (rb - ra)
                th = -math.log(r / t) / c
                z = r * complex(math.cos(th), math.sin(th))
            pts.append((s0 + f * ln, z, ci, ln / per))
        s0 += ln
    N = len(pts)
    s = np.array([p[0] for p in pts])
    zz = np.array([p[1] for p in pts])
    ab = np.abs(zz)
    h = (1 / zz).real
    w = np.array([p[3] for p in pts])
    ci = [p[2] for p in pts]
    xP0, y0 = np.array(x0["P"], float), np.array(x0["F"], float) * cells[0]["rmin"]
    xC0, xv0 = np.array(x0["C"], float), np.array(x0["v"], float)
    xP = np.zeros((N, NO)); y = np.zeros((N, NO)); xC = np.zeros((N, NE))
    GFF = np.array([consts[c_]["FF"] + lj / cells[c_]["rmin"] for c_ in ci])
    GFP = np.array([consts[c_]["FP"] + lj for c_ in ci])
    GFC = np.array([consts[c_]["FC"] + lj for c_ in ci])
    RPh = np.array([consts[c_]["RPhi"] for c_ in ci])
    XV = np.array([xv0 + 2 * consts[c_]["TF"] / cells[c_]["sinphi"] for c_ in ci])
    CPm = np.array([consts[c_]["CP"] for c_ in ci])
    CCm = np.array([consts[c_]["CC"] for c_ in ci])
    Cvm = np.array([consts[c_]["Cv"] for c_ in ci])
    RCv = np.array([consts[c_]["RC"] for c_ in ci])
    for i in range(N):
        K = np.exp((h[: i + 1] - h[i]) / 2)
        Kz = np.exp((h[0] - h[i]) / 2)
        wt = w[: i + 1].copy()
        wt[-1] *= 0.5
        for it in range(3):
            xPi, yi, xCi = xP[: i + 1].copy(), y[: i + 1].copy(), xC[: i + 1].copy()
            if it == 0 and i > 0:
                xPi[i], yi[i], xCi[i] = xP[i - 1], y[i - 1], xC[i - 1]
            elif it > 0:
                xPi[i], yi[i], xCi[i] = xP[i], y[i], xC[i]
            integ = (np.einsum("jmk,jk->jm", GFF[: i + 1], yi) + np.einsum("jmk,jk->jm", GFP[: i + 1], xPi)
                     + np.einsum("jmk,jk->jm", GFC[: i + 1], xCi) + RPh[: i + 1] + lj * XV[: i + 1].max(axis=1)[:, None]) / ab[: i + 1, None]
            y[i] = y0 * Kz + (wt * K).dot(integ)
            xP[i] = xP0 + 0.5 * (wt[:, None] * (yi / ab[: i + 1, None])).sum(axis=0)
            xC[i] = xC0 + (wt[:, None] * (np.einsum("jnk,jk->jn", CPm[: i + 1], xPi) + np.einsum("jnk,jk->jn", CCm[: i + 1], xCi)
                                          + np.einsum("jnk,jk->jn", Cvm[: i + 1], XV[: i + 1]) + RCv[: i + 1])).sum(axis=0)
    return dict(xP=xP[-1], xF=y[-1] / ab[-1], xC=xC[-1])


# ----------------------------------------------------------------------------------------------------------------------
def prepare(box="1e-9"):
    S = build_series(box)
    DP = derived_polys(S)
    Mo = Model(S["w"])
    LS = label_setup(Mo, S, DP)
    return S, DP, Mo, LS


def b5_at(Mo, S, DP, Z, kappa=None):
    kappa = Cfg.kappa if kappa is None else kappa
    sec = sector_sups(Mo, S, DP, Z, kappa)
    ell = (G_IN, G_IN)
    lj = 4 * ell[0] * tau0() / (Cfg.rho * Cfg.tau1)
    x, rho, ok = b5_start(Z, kappa, sec, ell, 2 * ell[1] / Cfg.rho)
    return dict(Z=Z, sec=sec, ell=ell, lj=lj, x=x, rho=rho, ok=ok)


def anchor_of(x):
    return dict(P=x[:NO], F=x[NO:2 * NO], C=x[2 * NO:2 * NO + NE], v=x[2 * NO + NE:])


def cmd_chain():
    Cfg.lnn = float(OPTS.get("lnn", "82"))
    pad = float(OPTS.get("pad", "1e-12"))
    u = float(OPTS.get("u", "0.00855"))
    cands = [float(v) for v in OPTS.get("targets", "0.0030,0.0033,0.0036,0.0040,0.0045,0.0050,0.0055,0.0060,0.0066,0.0072,0.0078,0.0081,0.00855").split(",")]
    Zbs = [float(v) for v in OPTS.get("Zb5", "0.0021,0.0024,0.0026,0.0027").split(",")]
    S, DP, Mo, LS = prepare(OPTS.get("box", "1e-9"))
    kappa = Cfg.kappa
    b0 = b5_at(Mo, S, DP, Cfg.z0 / math.cos(kappa) * (1 + 1e-6), kappa)
    print(f"B5 start at Z = {b0['Z']:.7f}: Perron {b0['rho']:.4f}, strict inequality {b0['ok']}; x_Phi {np.round(b0['x'][NO:2*NO], 1)}", flush=True)
    x0, lj = anchor_of(b0["x"]), b0["lj"]
    cache = {}
    paths = {}
    for t in cands:
        r = run_target(Mo, S, DP, t, x0, lj, cache=cache)
        paths[t] = {k: v for k, v in r.items() if not k.startswith("_")}
        print(f"path t = {t:.5f}: c {r['c']:.4f} D-ratio {r['ratio_D']:.4f}, E_vol {r['E_vol']:.2f}, sum x_Phi {r['sumF']:.4g}, xP {max(r['xP']):.3g}, xC {max(r['xC']):.3g}", flush=True)
    anchors = {}
    for Zb in Zbs:
        b = b5_at(Mo, S, DP, Zb, kappa)
        print(f"B5 anchor Z = {Zb}: Perron {b['rho']:.4f}, ok {b['ok']}", flush=True)
        if b["ok"]:
            anchors[("B5", Zb)] = (Zb * math.cos(kappa), anchor_of(b["x"]), b["lj"])
    for t, r in paths.items():
        anchors[("path", t)] = (t, dict(P=np.array(r["xP"]), F=np.array(r["xF"]), C=np.array(r["xC"]), v=np.array(r["xv"])), lj)
    reach = {}
    for key, (ti, anc, ljv) in anchors.items():
        BRIDGE_SUP.clear()
        rc, ok, worst, _tr = bridge_reach(Mo, S, DP, LS, anc, ti, u, pad, ljv, 0)
        reach[key] = dict(t=ti, reach=rc, ok_to_u=bool(ok and rc >= u * (1 - 1e-12)), sup=dict(BRIDGE_SUP),
                          x_at_reach=dict(P=max(_tr[-1]["xP"]), F=max(_tr[-1]["xF"]), C=max(_tr[-1]["xC"])) if _tr else None)
        print(f"bridge from {key} at {ti:.5f}: reach {rc:.6f}{'  (reaches u*)' if reach[key]['ok_to_u'] else ''}", flush=True)
    # greedy chain from the best B5 anchor
    best = None
    for key in [k for k in anchors if k[0] == "B5"]:
        cur, chain, n = key, [key], 0
        pos = reach[cur]["reach"]
        while not reach[cur]["ok_to_u"]:
            opts = [k for k in anchors if k[0] == "path" and anchors[k][0] <= pos * (1 - 1e-12) and reach[k]["reach"] > pos * (1 + 1e-12)]
            if not opts:
                chain = None
                break
            cur = max(opts, key=lambda k: reach[k]["reach"])
            chain.append(cur)
            pos = reach[cur]["reach"]
            n += 1
            if n > 12:
                chain = None
                break
        if chain is not None and (best is None or n < best[1]):
            best = (chain, n)
    okr, ratior = in_domain(u, u, 0.0, 0.0)
    print(f"the real segment (0, {u}] lies in D (r_p = {RPS}): {okr}, U0 u* = {ratior:.5f}")
    if not okr:
        return 1
    secsum = {k: float(np.max(b0["sec"][k])) for k in ("FP", "FF", "FC", "CP", "CC", "Cv", "RPhi", "RC", "TF")}
    out = dict(lnn=Cfg.lnn, pad=pad, u=u, ratio_real=ratior, sector_Z0=secsum, b5_start=dict(Z=b0["Z"], rho=b0["rho"], x=list(b0["x"])),
               mu=[m.str(10) for m in LS["mu"]], delta=LS["delta"].str(8), paths=paths, reach={f"{k[0]}:{k[1]}": v for k, v in reach.items()},
               chain=None if best is None else [f"{k[0]}:{k[1]}" for k in best[0]], ntargets=None if best is None else best[1])
    print(f"ln n = {Cfg.lnn}, pad {pad:g}: " + ("does not close" if best is None else f"closes with {best[1]} targets: " + ", ".join(f"{k[0]} {anchors[k][0]:.5f}" for k in best[0])))
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1, default=float)
    return 0 if best is not None and best[1] <= 6 else 1




# ----------------------------------------------------------------------------------------------------------------------
def _mp_state(st, idx_names):
    import mpmath as mp
    def conv_(a, idx):
        return {k: mp.mpc(a[i, 0].real.str(55, radius=False), a[i, 0].imag.str(55, radius=False)) for i, k in enumerate(idx)}
    return conv_


def cmd_check():
    """exit 0 when every check passes: the field and the gains and the forcing against b5_system (an oracle sharing no code), the
    series against the field, the geometry against finite differences, the path in D, the bound against n0_inner's actual Z1"""
    import mpmath as mp
    import random
    import b5_system as BS
    bad = []
    BS.set_M(M)
    mp.mp.dps = 90
    ctx.prec = PREC
    S = build_series("0")
    DP = derived_polys(S)
    Mo = Model(S["w"])
    conv_ = _mp_state(None, None)
    # 1. the exact field against the oracle, vt != 0
    rnd = random.Random(5)
    def rc(sc):
        return acb(rnd.uniform(-sc, sc), rnd.uniform(-sc, sc))
    z = acb("0.004", "0.003")
    P = zeros(NO, 1); Phi = zeros(NO, 1); Cc = zeros(NE, 1); vt = zeros(NE, 1)
    for i in range(NO):
        P[i, 0] = rc(.3); Phi[i, 0] = rc(.02)
    for i in range(NE):
        Cc[i, 0] = rc(.01) + (1 if EVEN[i] == 0 else 0); vt[i, 0] = rc(.1)
    eps = mp.mpf("1e-3")
    mod = BS.Model(mp.mpf(S["w"].real.str(55, radius=False)), eps)
    dP, dPhi, dC, dvt = mod.f_eps(mp.mpc(z.real.str(40, radius=False), z.imag.str(40, radius=False)), conv_(P, ODD), conv_(Phi, ODD), conv_(Cc, EVEN), conv_(vt, EVEN))
    Pz, Phiz, Cz, Xi, Q = field_exact(Mo, z, AD(zeros(1, 1) + acb("0.001")), AD(P), AD(Phi), AD(Cc), AD(vt))
    d1 = 0.0
    for i, k in enumerate(ODD):
        d1 = max(d1, float(abs(mp.mpc(Phiz.v[i, 0].real.str(55, radius=False), Phiz.v[i, 0].imag.str(55, radius=False)) - dPhi[k]) / abs(dPhi[k])))
    for i, k in enumerate(EVEN):
        tot = mp.mpc(Xi.v[i, 0].real.str(55, radius=False), Xi.v[i, 0].imag.str(55, radius=False)) - mp.mpc(vt[i, 0].real.str(55, radius=False), vt[i, 0].imag.str(55, radius=False)) * (1 + eps) / (2 * eps * mp.mpc(z.real.str(40, radius=False), z.imag.str(40, radius=False)))
        d1 = max(d1, float(abs(tot - dvt[k]) / abs(dvt[k])))
    print(f"1. field_exact against b5_system.Model.f_eps (Phi', vt', eps = 1e-3, vt != 0): max rel diff {d1:.2e}")
    if not d1 < 1e-30:
        bad.append("field")
    # 2 to 4 on the inner solution at z = 0.003 e^{i alpha}
    al = math.pi / 2 + Cfg.kappa
    zc = 0.003 * complex(math.cos(al), math.sin(al))
    zb = acb(repr(zc.real), repr(zc.imag))
    st = state_at(S, DP, zb, 0.0)
    g = jac_blocks(Mo, st)
    zz = mp.mpc(repr(zc.real), repr(zc.imag))
    Pm, Phim, Cm = conv_(st["P"], ODD), conv_(st["Phi"], ODD), conv_(st["Cc"], EVEN)
    vt0 = {k: mp.mpc(0) for k in EVEN}
    w = mp.mpf(S["w"].real.str(55, radius=False))
    mod0 = BS.Model(w, mp.mpf(0))
    h = mp.mpf("1e-30")
    def G0z(P_, Ph_, C_):
        dP_, dPh_, dC_, G0_ = mod0.f_0(zz, P_, Ph_, C_, vt0)
        return [zz * G0_[k] for k in ODD]
    worst_low, worst_hi = 0.0, 0.0
    for blk, (nm, idx) in {"FP": ("P", ODD), "FF": ("Phi", ODD), "FC": ("C", EVEN)}.items():
        for j, kj in enumerate(idx):
            A1, A2 = [dict(Pm), dict(Phim), dict(Cm)], [dict(Pm), dict(Phim), dict(Cm)]
            ix = {"P": 0, "Phi": 1, "C": 2}[nm]
            A1[ix][kj] += h
            A2[ix][kj] -= h
            a, b = G0z(*A1), G0z(*A2)
            for i in range(NO):
                dd = float(abs((a[i] - b[i]) / (2 * h)))
                if g[blk][i, j] > 1e-6:
                    worst_low = max(worst_low, dd / g[blk][i, j] - 1)
                    worst_hi = max(worst_hi, 1 - dd / g[blk][i, j]) if dd > 1e-3 * g[blk][i, j] else worst_hi
    print(f"2. Jacobian blocks of z G0 against central differences of b5_system.f_0: largest excess of the difference over the bound {worst_low:.1e} (must be <= 1e-9), largest slack {worst_hi:.1e}")
    if not (worst_low <= 1e-9 and worst_hi < 1e-6):
        bad.append("jacobian")
    f = forcing(Mo, st, 1e-40 / 0.003)
    mode = BS.Model(w, mp.mpf("1e-40"))
    dP_, dPhi_, dC_, dvt_ = mode.f_eps(zz, Pm, Phim, Cm, vt0)
    dP0_, dPhi0_, dC0_, G0_ = mod0.f_0(zz, Pm, Phim, Cm, vt0)
    e3 = 0.0
    for i, k in enumerate(ODD):
        e3 = max(e3, float(abs(abs((dPhi_[k] - dPhi0_[k]) * zz / mp.mpf("1e-40")) - f["RPhi"][i]) / f["RPhi"][i]))
    for i, k in enumerate(EVEN):
        e3 = max(e3, float(abs(abs(dvt_[k] * zz) - f["TF"][i]) / f["TF"][i]), float(abs(abs(dC0_[k]) - f["RC"][i]) / f["RC"][i]))
    print(f"3. R_Phi, R_C, T_F against b5_system at eps = 1e-40 on the series: max rel diff {e3:.1e} (bar 1e-5)")
    if not e3 < 1e-5:
        bad.append("forcing")
    # 4. the series solves the field: Phi' of the polynomial against Phi/(2z^2) + G0, and S0/(2z^2) against Q'
    zG0, Crow = g["_val"]
    e4 = 0.0
    for i, mu in enumerate(ODD):
        dphi = DP["Phi"][mu].derivative()(zb)
        lhs = dphi - DP["Phi"][mu](zb) / (2 * zb * zb)
        rhs = zG0.v[i, 0] / zb
        e4 = max(e4, float(abs(lhs - rhs) / abs(lhs)))
        dq = S["Q"][mu].derivative()(zb)
        e4 = max(e4, float(abs(dq - DP["Q0p"][mu](zb)) / abs(dq)))
    print(f"4. the series' Phi', Q' against this code's field at |z| = 0.003: max rel diff {e4:.1e} (bar 1e-8)")
    if not e4 < 1e-8:
        bad.append("series")
    # 5. geometry: dmin against finite differences of Re(1/z) along gamma'
    t_, c_ = 0.0081, 0.2013
    cells = path_cells(t_, c_)
    e5 = 0.0
    sp = [cl for cl in cells if cl["kind"] == "spiral"]
    for cl in (cells[5], cells[len(cells) // 4], sp[len(sp) // 3], sp[-3], sp[-1]):
        if cl["kind"] == "ray":
            r = 0.5 * (cl["rmin"] + cl["rmax"])
            h_ = lambda r_: (1 / (r_ * complex(math.cos(al), math.sin(al)))).real
            fd = (h_(r * (1 + 1e-6)) - h_(r * (1 - 1e-6))) / (2e-6 * r)
        else:
            th = lambda tt: (t_ * math.exp(-c_ * tt) * complex(math.cos(tt), math.sin(tt)))
            r = 0.5 * (cl["rmin"] + cl["rmax"])
            tc = -math.log(r / t_) / c_
            s_ = lambda tt: abs(th(tt))
            dd = 1e-7
            ds = abs(th(tc - dd) - th(tc + dd)) / 2
            fd = (((1 / th(tc - dd)).real - (1 / th(tc + dd)).real) / 2) / ds
        e5 = max(e5, abs(cl["dmin"] - fd / 2) / (abs(fd / 2) + 1e-300) if abs(fd / 2) > 1e3 else abs(cl["dmin"] - fd / 2) / 1e3)
    print(f"5. the code's fast-rate lower bound dmin against h'(s)/2 by finite differences at 5 cells: max rel gap {e5:.1e} (bar 0.05)")
    if not e5 < 0.05:
        bad.append("fast rate")
    # 6. the path of the target is in D
    tt = float(OPTS.get("target", "0.00855" if M == 3 else "0.0092"))
    cc_ = float(OPTS["c"]) if "c" in OPTS else (0.03 if (M == 1 or MUT == "c003") else None)
    if MUT == "c003":
        cc_ = 0.03
    if cc_ is None:
        cc_ = pick_c(tt)
    cl_ = path_cells(tt, cc_, wray=0.05, dth=0.02)
    inD = all(cl["ok"] for cl in cl_)
    print(f"6. gamma' to {tt} with c = {cc_:.4f} lies in D (r_p = {RPS}): {inD}, largest U0 rho/(cos + sin) {max(cl['ratio'] for cl in cl_ if cl['ratio']):.4f}")
    if not inD:
        bad.append("path leaves D")
    # 7. against the actual Z1 of n0_inner.py
    if "actual" in OPTS:
        d = json.load(open(OPTS["actual"]))
        b0 = b5_at(Mo, S, DP, Cfg.z0 / math.cos(Cfg.kappa) * (1 + 1e-6))
        if not b0["ok"]:
            bad.append("B5 start")
        cache = {}
        for row in d["rows"]:
            u = row["ustar"]
            if "targets" in OPTS and str(u) not in OPTS["targets"].split(","):
                continue
            c = cc_ if (M == 1 or MUT == "c003") else None
            r = run_target(Mo, S, DP, u, anchor_of(b0["x"]), b0["lj"], c=c, cache=cache, hom=False)
            Z = [complex(*v) for v in row["Z1"]]
            aP, aF, aC = [abs(v) for v in Z[:NO]], [abs(v) / u for v in Z[NO:2 * NO]], [abs(v) for v in Z[2 * NO:2 * NO + NE]]
            lo = min(min(r["xP"][i] / aP[i] for i in range(NO)), min(r["xF"][i] / aF[i] for i in range(NO)), min(r["xC"][i] / aC[i] for i in range(NE)))
            hi = max(max(r["xP"][i] / aP[i] for i in range(NO)), max(r["xF"][i] / aF[i] for i in range(NO)), max(r["xC"][i] / aC[i] for i in range(NE)))
            print(f"7. u* = {u}: bound / actual |Z1| per component between {lo:.3g} and {hi:.3g} (must be >= 1 and <= 1e10); in D {r['in_D']}")
            if not (lo >= 1 and hi <= 1e10 and r["in_D"]):
                bad.append(f"actual at {u}")
    # 8. the ODE majorant against the Volterra system on the exact geometry (a second route to the same numbers)
    if "volterra" in OPTS or "actual" in OPTS:
        b1 = b5_at(Mo, S, DP, Cfg.z0 / math.cos(Cfg.kappa) * (1 + 1e-6))
        tv = float(OPTS.get("vt", "0.0045" if M == 3 else "0.0092"))
        cv = 0.03 if M == 1 else float(OPTS.get("vc", "0.005"))
        r = run_target(Mo, S, DP, tv, anchor_of(b1["x"]), b1["lj"], c=cv, hom=False)
        full = path_cells(tv, cv)
        MU_, globals()["MUT"] = MUT, None
        cons_full = [cell_consts(Mo, S, DP, cl["zb"]) for cl in full]
        globals()["MUT"] = MU_
        ref = volterra_reference(full, cons_full, anchor_of(b1["x"]), b1["lj"], tv, cv)
        rat = [r["xF"][i] / ref["xF"][i] for i in range(NO)] + [r["xP"][i] / ref["xP"][i] for i in range(NO)] + [r["xC"][i] / ref["xC"][i] for i in range(NE)]
        print(f"8. t = {tv}, c = {cv}: ODE majorant / Volterra trapezoid on the exact geometry per component between {min(rat):.4f} and {max(rat):.4f} (bar 0.97 to 1.15)")
        if not (0.97 <= min(rat) and max(rat) <= 1.15):
            bad.append("ODE against Volterra")
        # 9. a posteriori: the ball, the b-mode Lipschitz term, B5's strict inequality
        env = max(r["env"], r["envF"], max(r["xv"]))
        ell = (G_IN, G_IN)
        lip = 2 * eps0() * (2 * ell[1] / Cfg.rho) * 2 * env * (NO + NO + NE) / min(cl["sinphi"] for cl in full)
        print(f"9. 2 eps max x = {2 * eps0() * env:.2e} <= r_w = {Cfg.rw:g}; b-mode Lipschitz term {lip:.1e} against x_vt(0) >= {min(b1['x'][-NE:]):.1f}; B5 strict inequality {b1['ok']}, Perron {b1['rho']:.4f}")
        if not (2 * eps0() * env <= Cfg.rw and lip <= 1e-6 * min(b1["x"][-NE:]) and b1["ok"]):
            bad.append("a posteriori")
    if "bridge" in OPTS:
        from scipy.integrate import solve_ivp
        LS = label_setup(Mo, S, DP)
        b1 = b5_at(Mo, S, DP, Cfg.z0 / math.cos(Cfg.kappa) * (1 + 1e-6))
        ti = float(OPTS.get("bt", "0.0045" if M == 3 else "0.0085"))
        ze = float(OPTS.get("bz", "0.0050" if M == 3 else "0.0090"))
        anc = dict(P=np.ones(NO) * 3.0, F=np.ones(NO) * 50.0, C=np.ones(NE) * 2.0, v=np.zeros(NE))
        reach_, okb, worst_, tr = bridge_reach(Mo, S, DP, LS, anc, ti, ze, 1e-3, b1["lj"], 0, wcell=0.004, stop_on_fail=False, forced=False)
        # the linearized system along the real axis, complex Jacobians of the code at points
        zg = np.geomspace(ti, ze, 60)
        tab = []
        for zv in zg:
            zbp = acb(arb(zv, 0), arb(0, 0))
            stp = state_at(S, DP, zbp, 0.0)
            gp = jac_blocks(Mo, stp)
            bl = gp["_ball"]
            cv_ = lambda a: np.array([[complex(x.real.mid(), x.imag.mid()) for x in row] for row in a])
            tab.append((cv_(bl["FP"]), cv_(bl["FF"]), cv_(bl["FC"]), cv_(bl["CP"]), cv_(bl["CC"])))
        def A_at(zv):
            i = min(max(int(np.searchsorted(zg, zv)), 1), len(zg) - 1)
            f = (zv - zg[i - 1]) / (zg[i] - zg[i - 1])
            return [(1 - f) * a + f * b for a, b in zip(tab[i - 1], tab[i])]
        def rhs(zv, W):
            FP, FF, FC, CP, CC_ = A_at(zv)
            Pv, Fv, Cv_ = W[:NO], W[NO:2 * NO], W[2 * NO:]
            return np.concatenate([Fv / (2 * zv), Fv / (2 * zv * zv) + (FP.dot(Pv) + FF.dot(Fv) + FC.dot(Cv_)) / zv, CP.dot(Pv) + CC_.dot(Cv_)])
        rg = np.random.default_rng(3)
        worst_ratio, best_ratio = 0.0, 1e300
        for trial in range(8):
            ph = np.exp(2j * math.pi * rg.random(NO + NO + NE))
            W0 = np.concatenate([anc["P"], anc["F"] * ti, anc["C"]]) * ph
            sol = solve_ivp(rhs, (ti, ze), W0, method="DOP853", rtol=1e-11, atol=1e-30)
            We = sol.y[:, -1]
            sim = np.concatenate([np.abs(We[:NO]), np.abs(We[NO:2 * NO]) / ze, np.abs(We[2 * NO:])])
            bnd = np.array(tr[-1]["xP"] + tr[-1]["xF"] + tr[-1]["xC"])
            best_ratio = min(best_ratio, float((bnd / sim).min()))
            worst_ratio = max(worst_ratio, float((bnd / sim).max()))
        print(f"10. the label-frame bridge from {ti} to {ze} (no forcing) against a double-precision integration of the linearized system, 8 random phases: bound / simulated between {best_ratio:.3g} and {worst_ratio:.3g} (must be >= 1 and <= 1e4)")
        if not (best_ratio >= 1 and worst_ratio <= 1e4):
            bad.append("bridge")
        if M == 1:
            rec = json.load(open(os.path.join(HERE, "j1_h2_M1.json")))
            Cfg.lnn = rec["lnn"]
            a1 = rec["x_b5"]
            anc1 = dict(P=np.ones(NO) * a1["P"], F=np.ones(NO) * a1["F"], C=np.ones(NE) * a1["C"], v=np.ones(NE) * a1["v"])
            u1 = 0.00919681
            r1_, ok1, w1, tr1 = bridge_reach(Mo, S, DP, LS, anc1, rec["s0"], u1, rec["pad"], b1["lj"], 0, wcell=0.004, stop_on_fail=False)
            xn = rec["x_new"]
            mine = dict(P=max(tr1[-1]["xP"]), F=max(tr1[-1]["xF"]), C=max(tr1[-1]["xC"]))
            rr = {k: mine[k] / xn[k] for k in mine}
            print(f"11. M = 1 bridge from j1_h2_M1.json's B5 anchor to u* = {u1}: mine / record x_new = {', '.join(f'{k} {v:.3f}' for k, v in rr.items())} (bar 0.1 to 1.05); pad met: {ok1}")
            if not (all(0.1 <= v <= 1.05 for v in rr.values()) and ok1):
                bad.append("M = 1 record")
    print("=> " + ("all checks pass" if not bad else "FAILED: " + ", ".join(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit({"chain": cmd_chain, "check": cmd_check}.get(CMD, lambda: 2)())
