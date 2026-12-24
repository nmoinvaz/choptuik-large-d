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


def newton(L, v, steps=12, tol=1e-13, verbose=True, damp=True, fix_om=False, frozen=()):
    for it in range(steps):
        r = resvec(L, v)
        nr = np.abs(r).max()
        if verbose:
            print(f"  newton it {it}: max|F| = {nr:.3e}  omega = {v[-1]:.15f}", flush=True)
        if nr < tol:
            break
        Jm = jacobian_analytic(L, v)
        fr = list(frozen) + ([L.N - 1] if fix_om else [])
        if fr:
            free = np.array([i for i in range(L.N) if i not in set(fr)])
            d = np.zeros(L.N, complex)
            d[free] = np.linalg.lstsq(Jm[:, free], r, rcond=1e-14)[0]
        else:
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


def convmat(a, Jout, Jin, M):
    """Matrix of f -> (a f) truncated, f of shape (Jin, K), result (Jout, K); a has shape (>=1, K), mu in [-M, M]."""
    K = 2 * M + 1
    ap = np.zeros((a.shape[0], 4 * M + 1), complex)
    ap[:, M:3 * M + 1] = a
    ii = np.arange(K)
    T_idx = (ii[:, None] - ii[None, :]) + 2 * M  # index of m - m' in the padded array
    out = np.zeros((Jout * K, Jin * K), complex)
    for d in range(min(a.shape[0], Jout)):
        T = ap[d][T_idx]
        if not T.any():
            continue
        for j in range(d, Jout):
            jp = j - d
            if jp < Jin:
                out[j * K:(j + 1) * K, jp * K:(jp + 1) * K] = T
    return out


def jacobian_analytic(L, v0):
    J, M, K, e, e1 = L.J, L.M, L.K, L.e, L.e1
    X, om = L.unpack(v0)
    Y, Z, P, E, g = (X[f] for f in FIELDS)
    JK = J * K
    I = np.eye(JK, dtype=complex)
    jj = np.repeat(np.arange(J), K)
    mu = np.tile(L.mu, J)
    S = np.zeros((JK, JK))  # (S f)_j = f_{j-1}
    for j in range(1, J):
        S[j * K:(j + 1) * K, (j - 1) * K:j * K] = np.eye(K)
    # up-shift from J+1 rows: (ST f)_j = f_{j+1}, j = 0..J-1, input rows 0..J
    ST = np.zeros((JK, (J + 1) * K))
    for j in range(J):
        ST[j * K:(j + 1) * K, (j + 1) * K:(j + 2) * K] = np.eye(K)
    cv = lambda a, Jout=J, Jin=J: convmat(a, Jout, Jin, M)
    D1 = np.diag(2 * jj + 1 + 1j * mu * om)
    D2 = np.diag(2 * jj + 2 + 1j * mu * om)
    Lam1 = np.diag(1 + e * (2 * jj + 1))
    Lam2 = np.diag(2.0 * (jj + 1))
    Lam4 = np.diag(1 + e1 * (2 * jj + 2))
    Z0 = np.zeros((JK, JK), complex)
    gJ1 = cv(g, J + 1, J)  # (J+1)K x JK
    IY = np.vstack([I, np.zeros((K, JK))])  # identity padded to J+1 rows
    blocks = {}
    blocks[("Y", "Y")] = D1
    blocks[("Y", "Z")] = -Lam1 @ (I + cv(g))
    blocks[("Y", "g")] = -Lam1 @ cv(Z)
    blocks[("Z", "Z")] = D2
    blocks[("Z", "Y")] = -Lam2 @ ST @ (IY + cv(g, J + 1, J)) if False else -Lam2 @ (ST @ (np.vstack([I, np.zeros((K, JK))]) + cv(g, J + 1, J)))
    blocks[("Z", "g")] = -Lam2 @ (ST @ cv(Y, J + 1, J))
    blocks[("P", "P")] = I
    blocks[("P", "Y")] = -cv(Y)
    blocks[("P", "Z")] = -e * (S @ cv(Z))
    blocks[("E", "E")] = Lam4 - e1 * (S @ cv(P - 2 * E))
    blocks[("E", "P")] = -I - e1 * (S @ cv(E))
    blocks[("g", "g")] = np.diag(2.0 * jj) - S @ cv(E)
    blocks[("g", "E")] = -S @ (I + cv(g))
    # selection of unknown rows/cols
    off = {f: i * JK for i, f in enumerate(FIELDS)}
    full = np.zeros((5 * JK, 5 * JK), complex)
    for (fr, fc), B in blocks.items():
        full[off[fr]:off[fr] + JK, off[fc]:off[fc] + JK] = B
    sel = np.array([off[f] + j * K + k for (f, j, k) in L.idx])
    Jm = np.zeros((L.N, L.N), complex)
    Jm[:-1, :-1] = full[np.ix_(sel, sel)]
    # omega column: i mu Y, i mu Z
    wc = np.zeros(5 * JK, complex)
    wc[off["Y"]:off["Y"] + JK] = 1j * mu * Y.reshape(-1)
    wc[off["Z"]:off["Z"] + JK] = 1j * mu * Z.reshape(-1)
    Jm[:-1, -1] = wc[sel]
    # gauge row
    Jm[-1, L.pos[("Y", 0, M + 1)]] = 1
    Jm[-1, L.pos[("Y", 0, M - 1)]] = 1
    # scaling to scaled unknowns / rows
    sc = np.array([L.sc[j] for (f, j, k) in L.idx] + [1.0])
    Jm = (sc[:, None] * Jm) / sc[None, :]
    return Jm
