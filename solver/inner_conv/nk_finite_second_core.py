"""Float64 core of the finite-n inner problem: arrays, residual F, central-difference Jacobian, Newton.

Fields are complex arrays of shape (J, K), K = 2M+1, entry [j, mu + M] = coefficient of u^j exp(i mu theta).
  Y, Z   odd mu          P, E   even mu          g = c - 1   even mu, j >= 1
Unknowns (Y, Z, P, E, g, omega); equations R1..R5 and the gauge R6 (see proof/A_all_finite_second.md).
F is a polynomial of degree 2 in the unknowns, so F(X + h) - F(X - h) = 2 DF(X) h exactly.
"""
import numpy as np
from scipy.signal import fftconvolve

FIELDS = ("Y", "Z", "P", "E", "g")
ODD = {"Y": True, "Z": True, "P": False, "E": False, "g": False}


class Layout:
    def __init__(self, J, M, e, rho=1.0):
        self.J, self.M, self.K = J, M, 2 * M + 1
        self.rho = rho
        self.sc = rho ** np.arange(J)  # unknown scaling: scaled = true * rho^j
        self.e = e
        self.e1 = e / (1 - e)
        mu = np.arange(-M, M + 1)
        self.mu = mu
        self.jj = np.arange(J)
        self.par = {f: (mu % 2 != 0) if ODD[f] else (mu % 2 == 0) for f in FIELDS}
        # unknown index list: (field, j, mu index)
        self.idx = []
        for f in FIELDS:
            for j in range(J):
                if f == "g" and j == 0:
                    continue
                for k in np.nonzero(self.par[f])[0]:
                    self.idx.append((f, j, int(k)))
        self.N = len(self.idx) + 1  # + omega
        self.pos = {t: i for i, t in enumerate(self.idx)}

    def zeros(self):
        return {f: np.zeros((self.J, self.K), complex) for f in FIELDS}

    def pack(self, X, om):
        v = np.empty(self.N, complex)
        for i, (f, j, k) in enumerate(self.idx):
            v[i] = X[f][j, k] * self.sc[j]
        v[-1] = om
        return v

    def unpack(self, v):
        X = self.zeros()
        for i, (f, j, k) in enumerate(self.idx):
            X[f][j, k] = v[i] / self.sc[j]
        return X, v[-1]


def mul(a, b, J, M, Jout=None):
    """Truncated product in (j, mu): j < Jout, |mu| <= M."""
    Jout = Jout or J
    c = fftconvolve(a, b)  # shape (2J-1, 4M+1)
    c = c[:Jout, M:3 * M + 1]
    if c.shape[0] < Jout:
        c = np.vstack([c, np.zeros((Jout - c.shape[0], c.shape[1]))])
    return c


def residual(L, X, om, mulf=None):
    J, M, e, e1 = L.J, L.M, L.e, L.e1
    mulf = mulf or (lambda a, b, Jout=None: mul(a, b, J, M, Jout))
    Y, Z, P, E, g = (X[f] for f in FIELDS)
    j = L.jj[:, None]
    mu = L.mu[None, :]
    gZ = mulf(g, Z)
    gY = mulf(g, Y, J + 1)
    W = Z + gZ
    V = Y + gY[:J]
    # V_{j+1}: Y_{j+1} (zero beyond J-1) + (gY)_{j+1}
    Vn = gY[1:J + 1].copy()
    Vn[:J - 1] += Y[1:J]
    R1 = ((2 * j + 1 + 1j * mu * om) * Y - (1 + e * (2 * j + 1)) * W) * L.par["Y"]
    R2 = ((2 * j + 2 + 1j * mu * om) * Z - 2 * (j + 1) * Vn) * L.par["Z"]
    YY = mulf(Y, Y)
    ZZ = mulf(Z, Z)
    ZZs = np.zeros_like(ZZ)
    ZZs[1:] = ZZ[:-1]
    R3 = (P - 0.5 * YY - 0.5 * e * ZZs) * L.par["P"]
    q = mulf(E, P - E)
    qs = np.zeros_like(q)
    qs[1:] = q[:-1]
    R4 = ((1 + e1 * (2 * j + 2)) * E - P - e1 * qs) * L.par["E"]
    Eg = E + mulf(E, g)
    Es = np.zeros_like(Eg)
    Es[1:] = Eg[:-1]
    R5 = (2 * j * g - Es) * L.par["g"]
    R5[0] = 0
    R6 = Y[0, M + 1] + Y[0, M - 1]
    return R1, R2, R3, R4, R5, R6


def resvec(L, v, mulf=None):
    X, om = L.unpack(v)
    R = residual(L, X, om, mulf)
    out = np.empty(L.N, complex)
    # equations are indexed like unknowns: R1<->Y, R2<->Z, R3<->P, R4<->E, R5<->g; R6 <-> omega
    for i, (f, j, k) in enumerate(L.idx):
        r = {"Y": R[0], "Z": R[1], "P": R[2], "E": R[3], "g": R[4]}[f]
        out[i] = r[j, k] * L.sc[j]
    out[-1] = R[5]
    return out


def jacobian(L, v0):
    N = L.N
    Jm = np.empty((N, N), complex)
    for c in range(N):
        h = np.zeros(N, complex)
        h[c] = 1
        Jm[:, c] = (resvec(L, v0 + h) - resvec(L, v0 - h)) / 2
    return Jm


def newton(L, v, steps=12, tol=1e-13, verbose=True, damp=True):
    for it in range(steps):
        r = resvec(L, v)
        nr = np.abs(r).max()
        if verbose:
            print(f"  newton it {it}: max|F| = {nr:.3e}  omega = {v[-1]:.15f}", flush=True)
        if nr < tol:
            break
        Jm = jacobian(L, v)
        d = np.linalg.lstsq(Jm, r, rcond=1e-14)[0]
        t = 1.0
        while damp and t > 1e-4:
            if np.abs(resvec(L, v - t * d)).max() < nr * (1 - 0.1 * t):
                break
            t /= 2
        v = v - t * d
    return v


def formal_start(L, A, om):
    """Upward recursion of the formal series from Y_0 = A sin(theta): the start for Newton (diverges at late orders)."""
    J, M, e, e1 = L.J, L.M, L.e, L.e1
    X = L.zeros()
    Y, Z, P, E, g = (X[f] for f in FIELDS)
    mu = L.mu
    cm = lambda a, b: np.convolve(a, b)[M:3 * M + 1]
    Y[0, M + 1] = -0.5j * A
    Y[0, M - 1] = 0.5j * A
    for j in range(J):
        yy = sum(cm(Y[a], Y[j - a]) for a in range(j + 1))
        zz = sum(cm(Z[a], Z[j - 1 - a]) for a in range(j)) if j else 0
        P[j] = 0.5 * yy + 0.5 * e * zz
        q = sum(cm(E[a], P[j - 1 - a] - E[j - 1 - a]) for a in range(j)) if j else 0
        E[j] = (P[j] + e1 * q) / (1 + e1 * (2 * j + 2))
        gz = sum(cm(g[k], Z[j - k]) for k in range(1, j + 1))
        Z[j] = ((2 * j + 1 + 1j * mu * om) * Y[j] / (1 + e * (2 * j + 1)) - gz) * L.par["Z"]
        if j + 1 < J:
            gj = E[j] + sum(cm(E[a], g[j - a]) for a in range(0, j))
            g[j + 1] = gj / (2 * (j + 1))
            gy = sum(cm(g[k], Y[j + 1 - k]) for k in range(1, j + 2))
            Y[j + 1] = ((2 * j + 2 + 1j * mu * om) * Z[j] / (2 * (j + 1)) - gy) * L.par["Y"]
    return X
