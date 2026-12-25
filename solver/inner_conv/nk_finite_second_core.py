"""Float64 core of the finite-n inner problem: arrays, residual F, analytic Jacobian, Newton, formal series.

Fields are complex arrays of shape (J, K), K = 2M+1; entry [j, mu + M] is the coefficient of u^j exp(i mu theta)
times rho^j (scaled coefficients: the norm of the proof is the sum of their moduli).
  Y, Z   odd mu          P, E   even mu          g = c - 1   even mu, j >= 1
Unknowns (Y, Z, P, E, g, omega); equations R1..R5 and the gauge R6 (see proof/A_all_finite_second.md).
Row j of an equation is also multiplied by rho^j. F is a polynomial of degree 2 in the unknowns.
"""
import numpy as np
from scipy.signal import fftconvolve

MUT = set()  # control mutations: "c_exp" (wrong exponent in c), "e_E" (e replaced by 1.001 e in the E equation only)

FIELDS = ("Y", "Z", "P", "E", "g")
ODD = {"Y": True, "Z": True, "P": False, "E": False, "g": False}


class Layout:
    def __init__(self, J, M, e, rho=1.0):
        self.J, self.M, self.K = J, M, 2 * M + 1
        self.rho = rho
        self.e = e
        self.e1 = e / (1 - e)
        mu = np.arange(-M, M + 1)
        self.mu = mu
        self.jj = np.arange(J)
        self.par = {f: (mu % 2 != 0) if ODD[f] else (mu % 2 == 0) for f in FIELDS}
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
            v[i] = X[f][j, k]
        v[-1] = om
        return v

    def unpack(self, v):
        X = self.zeros()
        for i, (f, j, k) in enumerate(self.idx):
            X[f][j, k] = v[i]
        return X, v[-1]


def mul(a, b, M, Jout):
    """Truncated product in (j, mu): j < Jout, |mu| <= M."""
    c = fftconvolve(a, b)[:Jout, M:3 * M + 1]
    if c.shape[0] < Jout:
        c = np.vstack([c, np.zeros((Jout - c.shape[0], c.shape[1]))])
    return c


def shift_down(f):
    s = np.zeros_like(f)
    s[1:] = f[:-1]
    return s


def residual(L, X, om):
    """Scaled residuals R1..R5 (arrays J x K) and R6 (scalar)."""
    J, M, e, e1, rho = L.J, L.M, L.e, L.e1, L.rho
    m = lambda a, b, Jout=J: mul(a, b, M, Jout)
    Y, Z, P, E, g = (X[f] for f in FIELDS)
    j = L.jj[:, None]
    mu = L.mu[None, :]
    W = Z + m(g, Z)
    gY = m(g, Y, J + 1)
    Vn = gY[1:J + 1].copy()          # (g Y)_{j+1}
    Vn[:J - 1] += Y[1:J]             # + Y_{j+1}
    R1 = ((2 * j + 1 + 1j * mu * om) * Y - (1 + e * (2 * j + 1)) * W) * L.par["Y"]
    R2 = ((2 * j + 2 + 1j * mu * om) * Z - 2 * (j + 1) * Vn / rho) * L.par["Z"]
    R3 = (P - 0.5 * m(Y, Y) - 0.5 * e * rho * shift_down(m(Z, Z))) * L.par["P"]
    e1E = e1 * (1.001 if "e_E" in MUT else 1.0)
    R4 = ((1 + e1E * (2 * j + 2)) * E - P - e1E * rho * shift_down(m(E, P - E))) * L.par["E"]
    R5 = ((2 * j + (1 if "c_exp" in MUT else 0)) * g - rho * shift_down(E + m(E, g))) * L.par["g"]
    R5[0] = 0
    R6 = Y[0, M + 1] + Y[0, M - 1]
    return R1, R2, R3, R4, R5, R6


def resvec(L, v):
    X, om = L.unpack(v)
    R = residual(L, X, om)
    Rf = {"Y": R[0], "Z": R[1], "P": R[2], "E": R[3], "g": R[4]}
    out = np.empty(L.N, complex)
    for i, (f, j, k) in enumerate(L.idx):
        out[i] = Rf[f][j, k]
    out[-1] = R[5]
    return out


def convmat(a, Jout, Jin, M):
    """Matrix of f -> (a f) truncated, f of shape (Jin, K), result (Jout, K); a has shape (>=1, K)."""
    K = 2 * M + 1
    ap = np.zeros((a.shape[0], 4 * M + 1), complex)
    ap[:, M:3 * M + 1] = a
    ii = np.arange(K)
    T_idx = (ii[:, None] - ii[None, :]) + 2 * M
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


def jacobian_blocks(L, X, om):
    """Dict of full (J*K x J*K) blocks d R_row / d field_col (scaled), plus the omega column pieces."""
    J, M, K, e, e1, rho = L.J, L.M, L.K, L.e, L.e1, L.rho
    Y, Z, P, E, g = (X[f] for f in FIELDS)
    JK = J * K
    I = np.eye(JK, dtype=complex)
    jj = np.repeat(np.arange(J), K)
    mu = np.tile(L.mu, J)
    S = np.zeros((JK, JK))
    for j in range(1, J):
        S[j * K:(j + 1) * K, (j - 1) * K:j * K] = np.eye(K)
    ST = np.zeros((JK, (J + 1) * K))
    for j in range(J):
        ST[j * K:(j + 1) * K, (j + 1) * K:(j + 2) * K] = np.eye(K)
    cv = lambda a, Jout=J, Jin=J: convmat(a, Jout, Jin, M)
    D1 = np.diag(2 * jj + 1 + 1j * mu * om)
    D2 = np.diag(2 * jj + 2 + 1j * mu * om)
    Lam1 = np.diag(1 + e * (2 * jj + 1))
    Lam2 = np.diag(2.0 * (jj + 1)) / rho
    e1E = e1 * (1.001 if "e_E" in MUT else 1.0)
    Lam4 = np.diag(1 + e1E * (2 * jj + 2))
    IY = np.vstack([I, np.zeros((K, JK))])
    B = {}
    B[("Y", "Y")] = D1
    B[("Y", "Z")] = -Lam1 @ (I + cv(g))
    B[("Y", "g")] = -Lam1 @ cv(Z)
    B[("Z", "Z")] = D2
    B[("Z", "Y")] = -Lam2 @ (ST @ (IY + cv(g, J + 1, J)))
    B[("Z", "g")] = -Lam2 @ (ST @ cv(Y, J + 1, J))
    B[("P", "P")] = I
    B[("P", "Y")] = -cv(Y)
    B[("P", "Z")] = -e * rho * (S @ cv(Z))
    B[("E", "E")] = Lam4 - e1E * rho * (S @ cv(P - 2 * E))
    B[("E", "P")] = -I - e1E * rho * (S @ cv(E))
    B[("g", "g")] = np.diag(2.0 * jj + (1 if "c_exp" in MUT else 0)) - rho * (S @ cv(E))
    B[("g", "E")] = -rho * (S @ (I + cv(g)))
    wc = {"Y": 1j * mu * Y.reshape(-1), "Z": 1j * mu * Z.reshape(-1)}
    return B, wc


def jacobian_analytic(L, v0):
    X, om = L.unpack(v0)
    JK = L.J * L.K
    B, wc = jacobian_blocks(L, X, om)
    off = {f: i * JK for i, f in enumerate(FIELDS)}
    # unknown positions per field
    ipos = {f: [] for f in FIELDS}
    for i, (f, j, k) in enumerate(L.idx):
        ipos[f].append((i, j * L.K + k))
    sel = {f: (np.array([a for a, b in ipos[f]]), np.array([b for a, b in ipos[f]])) for f in FIELDS}
    Jm = np.zeros((L.N, L.N), complex)
    for (fr, fc), Bm in B.items():
        ri, rb = sel[fr]
        ci, cb = sel[fc]
        Jm[np.ix_(ri, ci)] = Bm[np.ix_(rb, cb)]
    for f in ("Y", "Z"):
        ri, rb = sel[f]
        Jm[ri, -1] = wc[f][rb]
    Jm[-1, L.pos[("Y", 0, L.M + 1)]] = 1
    Jm[-1, L.pos[("Y", 0, L.M - 1)]] = 1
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
        fr = set(frozen) | ({L.N - 1} if fix_om else set())
        if fr:
            free = np.array([i for i in range(L.N) if i not in fr])
            d = np.zeros(L.N, complex)
            d[free] = np.linalg.lstsq(Jm[:, free], r, rcond=1e-14)[0]
        else:
            d = np.linalg.solve(Jm, r)
        t = 1.0
        while damp and t > 1e-4:
            if np.abs(resvec(L, v - t * d)).max() < nr * (1 - 0.1 * t):
                break
            t /= 2
        v = v - t * d
    return v


def formal_gen(L, a1, om, f):
    """Formal series (scaled by rho^j) from Y_0: Y_{0,1} = -i a1, complex harmonics f[k] at mu = 3, 5, ... (conj at -mu)."""
    J, M, e, e1, rho = L.J, L.M, L.e, L.e1, L.rho
    X = L.zeros()
    Y, Z, P, E, g = (X[f_] for f_ in FIELDS)
    mu = L.mu
    cv = lambda A, B, jj: fftconvolve(A, B)[jj, M:3 * M + 1]
    Y[0, M + 1] = -1j * a1
    Y[0, M - 1] = 1j * a1
    for k, c in enumerate(f):
        Y[0, M + 3 + 2 * k] = c
        Y[0, M - 3 - 2 * k] = np.conj(c)
    for j in range(J):
        yy = cv(Y[:j + 1], Y[:j + 1], j)
        zz = cv(Z[:j], Z[:j], j - 1) if j >= 1 else 0
        P[j] = 0.5 * yy + 0.5 * e * rho * zz
        q = cv(E[:j], (P - E)[:j], j - 1) if j >= 1 else 0
        E[j] = (P[j] + e1 * rho * q) / (1 + e1 * (2 * j + 2))
        gz = cv(g[1:j + 1], Z[:j], j - 1) if j >= 1 else 0
        Z[j] = ((2 * j + 1 + 1j * mu * om) * Y[j] / (1 + e * (2 * j + 1)) - gz) * L.par["Z"]
        if j + 1 < J:
            eg = E[j] + (cv(E[:j + 1], g[:j + 1], j) if j >= 1 else 0)
            g[j + 1] = rho * eg / (2 * (j + 1))
            gy = cv(g[1:j + 2], Y[:j + 1], j)
            Y[j + 1] = ((2 * j + 2 + 1j * mu * om) * Z[j] * rho / (2 * (j + 1)) - gy) * L.par["Y"]
    return X
