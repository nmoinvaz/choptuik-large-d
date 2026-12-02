"""Track B2 (#1148): shared pieces in arb/acb (python-flint) at a fixed precision.

Form S (hp/src/form_s.rs; solver/factored_s/derive_s.py), n = D - 2, omega = 2 pi / Delta, theta = omega tau:

  E1 = x c_x - G,                                   G = (n-1) c (1/B - 1)
  E3 = x (x - c) p_x + omega x p_th - G p + c p - (n/2) c (p + m)
  E4 = x (x + c) m_x + omega x m_th + G m - c m + (n/2) c (p + m)
  E5 = omega B_th - [(n-1) + q] B + (n-1),          q = ((x - c) p^2 + (x + c) m^2) / x

on M points theta_i = i pi / M; p, m odd under theta -> theta + pi (dmat_odd), c, B even (dmat_even), as hp.
Lane vectors and series are numpy object arrays of arb or acb.
"""
import json

import numpy as np
from flint import acb, arb, arb_mat, ctx


def set_prec(bits):
    ctx.prec = int(bits)


def A(v):
    """object array of arb from floats/arbs"""
    return np.array([arb(x) if not isinstance(x, (arb, acb)) else x for x in np.ravel(v)], dtype=object).reshape(
        np.shape(v))


def zeros(shape, cplx=False):
    z = acb(0) if cplx else arb(0)
    out = np.empty(shape, dtype=object)
    out.fill(z)
    return out


def dmat_odd(M):
    """d/dtheta on M points of [0, pi) for f(theta + pi) = -f(theta)"""
    N = 2 * M
    pi = arb.pi()
    D = zeros((M, M))
    for i in range(M):
        for j in range(M):
            v = arb(0)
            for jj, sgn in ((j, 1), (j + M, -1)):
                if jj != i:
                    d = i - jj
                    t = d * pi / N
                    v += sgn * arb(0.5) * (-1) ** (d % 2) * t.cos() / t.sin()
            D[i, j] = v
    return D


def dmat_even(M):
    """d/dtheta on M points of [0, pi) for f(theta + pi) = f(theta)"""
    pi = arb.pi()
    D = zeros((M, M))
    for i in range(M):
        for j in range(M):
            if i != j:
                d = i - j
                t = d * pi / M
                D[i, j] = arb((-1) ** (d % 2)) * t.cos() / t.sin()
    return D


def mat_inv(Mo):
    """inverse of a real object matrix through arb_mat"""
    m = arb_mat([[Mo[i, j] for j in range(Mo.shape[1])] for i in range(Mo.shape[0])])
    mi = m.inv()
    return np.array([[mi[i, j] for j in range(Mo.shape[1])] for i in range(Mo.shape[0])], dtype=object)


def load_state(path):
    """hp state: (meta, z) with z the exact sum of the stored float64 parts, as arb"""
    d = np.load(path, allow_pickle=True)
    mt = json.loads(str(d["meta"]))
    parts = [d[k].astype(float) for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in d.files]
    z = np.empty(parts[0].shape, dtype=object)
    for i in range(parts[0].size):
        s = arb(0)
        for p in parts:
            s += arb(float(p[i]))
        z[i] = s
    return mt, z


def centre_series(p1, c0, om, n, M, K, Do=None, De=None, dth=None, free=False, src=None):
    """form S's regular centre series to order K (form_s.rs centre_series_s; interior_s.py centre0), in powers of x.

    p1, c0: object arrays (M,) of arb or acb; om, n: arb. Returns dict of (K+1, M) object arrays p, m, c, B.
    dth: v -> omega d/dtheta v on lane vectors (default om Do v). free: c = c0, B = 1 (no gravity; T1).
    src: sources {"R1", "R3", "R4", "R5"}, (K+1, M) arrays of their Taylor coefficients at x = 0, so that
    E1 = R1, E3 = R3, E4 = R4 and E5 = R5 (T2). Their orders 0 (and 1 for R3, R4) must vanish, as for E(Y*)."""
    Do = dmat_odd(M) if Do is None and dth is None else Do
    dth = (lambda v: om * (Do @ v)) if dth is None else dth  # noqa: E731
    cplx = any(isinstance(v, acb) for v in list(p1) + list(c0))
    if not free:
        De = dmat_even(M) if De is None else De
        Ainv = mat_inv(om * De - (n - 1) * np.eye(M, dtype=object) * arb(1))
    Z = lambda: zeros((K + 2, M), cplx)  # noqa: E731
    pp, mm, cc, bb, ia, q, dmx = Z(), Z(), Z(), Z(), Z(), Z(), Z()
    one = acb(1) if cplx else arb(1)
    bb[0] = one
    ia[0] = one
    cc[0] = c0
    pp[1] = p1
    mm[1] = -p1
    nh = n / 2
    for k in range(2, K + 1):
        dp = dth(pp[k - 1])
        dm = dth(mm[k - 1])
        w = np.array([arb(v) for v in range(k - 1, 0, -1)], dtype=object)[:, None]
        s1p = (cc[1:k] * pp[k - 1:0:-1] * w).sum(0)
        s1m = (cc[1:k] * mm[k - 1:0:-1] * w).sum(0)
        xpx = pp[k - 1] * (k - 1) - s1p
        xmx = mm[k - 1] * (k - 1) + s1m
        jw = np.array([arb(v) for v in range(1, k + 1)], dtype=object)[:, None]
        xcxp = (cc[1:k + 1] * pp[k - 1::-1] * jw).sum(0)
        xcxm = (cc[1:k + 1] * mm[k - 1::-1] * jw).sum(0)
        cp = (cc[:k + 1] * pp[k::-1]).sum(0)
        cm = (cc[:k + 1] * mm[k::-1]).sum(0)
        cpm = cp + cm
        r3 = dp + xpx - xcxp + cp - nh * cpm
        r4 = dm + xmx + xcxm - cm + nh * cpm
        if src is not None:
            # G = x c_x - R1 when E1 carries a source; the code above wrote x c_x for G
            r3 = r3 - src["R3"][k] + (src["R1"][:k + 1] * pp[k::-1]).sum(0)
            r4 = r4 - src["R4"][k] - (src["R1"][:k + 1] * mm[k::-1]).sum(0)
        mu11, mu12, mu21, mu22 = 1 - k - nh, -nh, nh, k - 1 + nh
        det = -(k - 1) * (k - 1 + n)
        pp[k] = (mu12 * r4 - mu22 * r3) / c0 / det
        mm[k] = (mu21 * r3 - mu11 * r4) / c0 / det
        if free:
            continue
        dmx[k] = (pp[:k + 2] * pp[k + 1::-1]).sum(0) - (mm[:k + 2] * mm[k + 1::-1]).sum(0)
        q[k] = (pp[:k + 1] * pp[k::-1]).sum(0) + (mm[:k + 1] * mm[k::-1]).sum(0) - (cc[:k + 1] * dmx[k::-1]).sum(0)
        bb[k] = Ainv @ ((q[1:k + 1] * bb[k - 1::-1]).sum(0) + (src["R5"][k] if src is not None else 0))
        ia[k] = -(bb[1:k + 1] * ia[k - 1::-1]).sum(0)
        cc[k] = (n - 1) / k * (cc[:k] * ia[k:0:-1]).sum(0)
        if src is not None:
            cc[k] = cc[k] + src["R1"][k] / k
    return dict(p=pp[:K + 1], m=mm[:K + 1], c=cc[:K + 1], B=bb[:K + 1])


def horner(coef, x):
    """sum_k coef[k] x^k for a (K+1, M) object array; x arb or acb"""
    v = coef[-1].copy()
    for k in range(coef.shape[0] - 2, -1, -1):
        v = v * x + coef[k]
    return v


def mag(v):
    """float magnitude of an arb/acb (midpoint)"""
    return float(abs(acb(v)).mid()) if isinstance(v, acb) else abs(float(v.mid()))
