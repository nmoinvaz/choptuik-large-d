"""The linearized equations of the echoing solutions at D = infinity, solved power by power (for paper_review_phys_limits.py and paper_review_phys_modes.py).

Unknowns y_j (j <= J) and z_j (j < J), harmonics -M to M, odd, with g = 1/2 int Y y du and c = exp(1/4 int Y^2 du):
  (2j + 1 + lam + i m omega) y_j = [c z + c Z g]_j + b1_j,   (2j + 2 + lam + i m omega) z_j = 2 (j + 1)/rho [c y + c Y g]_(j+1) + b2_j.
The powers are eliminated from the highest down to the lowest. Solutions that grow with the power decay in this direction, so double precision is enough."""
import numpy as np
from scipy.linalg import lu_factor, lu_solve


class Powers:
    def __init__(s, f, J, M, rho, w, lam=0, lam2=None):
        """f: the harmonics -L to L of Y, c, c Y, c Z by power; lam2 replaces lam in the second equation"""
        Y, c, W, G = f[:4]; L = Y.shape[1] // 2; s.J = J; s.odd = np.arange(-M, M + 1, 2); ev = np.arange(-M - 1, M + 2, 2); s.k, s.q = k, q = len(s.odd), len(ev); T = lambda a, o, i: np.concatenate(list(a[J::-1, (o[:, None] - i[None]) + L]), 1)
        fC, fW, fG, s.fY = T(c, s.odd, s.odd), T(W, s.odd, ev), T(G, s.odd, ev), T(Y, ev, s.odd); s.rho = rho; s.d = 2 * np.arange(J + 1)[:, None] + 1 + lam + 1j * s.odd * w; d2 = s.d - lam + (lam if lam2 is None else lam2) - 1
        s.up, s.lo = [None] * (J + 1), [None] * (J + 1); row = s.row; zy = zz = ze = 0
        for j in range(J, -1, -1):
            # y_j = Ay y_(<=j) + Az z_(<j) + Ae g_(<=j); z_j is gone, by the second equation (z_J = 0)
            Az = row(fC, j, k)[:, : j * k] + zz; Ae = row(fG, j, q) + ze; Ay = np.zeros((k, (j + 1) * k), complex) + zy
            if j: Ay[:, : j * k] += Ae[:, j * q:] @ s.g(j)
            if j == 0: s.small = np.diag(s.d[0]) - Ay; return
            lu = lu_factor(np.diag(s.d[j]) - Ay[:, j * k:]); Xy, Xz, Xe = lu_solve(lu, Ay[:, : j * k]), lu_solve(lu, Az), lu_solve(lu, Ae[:, : j * q]); s.up[j] = lu, Xy, Xz, Xe
            b = 2 * j / rho; We = row(fW, j, q); By = row(fC, j, k)[:, : j * k] + Xy + We[:, j * q:] @ s.g(j); lu = lu_factor(np.diag(d2[j]) - b * Xz[:, (j - 1) * k:])
            zy, zz, ze = lu_solve(lu, b * By), lu_solve(lu, b * Xz[:, : (j - 1) * k]), lu_solve(lu, b * (We[:, : j * q] + Xe)); s.lo[j - 1] = lu, zy, zz, ze

    def row(s, f, n, k): return f[:, (s.J - n) * k:]

    def g(s, j): return s.row(s.fY, j - 1, s.k) * (s.rho / 2 / j)

    def down(s, b1, b2):
        et, ze = [0] * (s.J + 1), [0] * (s.J + 1)
        for j in range(s.J, 0, -1): et[j] = lu_solve(s.up[j][0], b1[j] + ze[j]); ze[j - 1] = lu_solve(s.lo[j - 1][0], 2 * j / s.rho * et[j] + b2[j - 1])
        return b1[0] + ze[0], et, ze

    def rise(s, y0, et, ze):
        J, k, q = s.J, s.k, s.q; y, z, g = np.zeros((J + 1) * k, complex), np.zeros((J + 1) * k, complex), np.zeros((J + 1) * q, complex); y[:k] = y0
        for j in range(J + 1):
            if j: _, Xy, Xz, Xe = s.up[j]; g[j * q: (j + 1) * q] = s.g(j) @ y[: j * k]; y[j * k: (j + 1) * k] = Xy @ y[: j * k] + Xz @ z[: j * k] + Xe @ g[: j * q] + et[j]
            if j < J: _, a, b, c = s.lo[j]; z[j * k: (j + 1) * k] = a @ y[: (j + 1) * k] + b @ z[: j * k] + c @ g[: (j + 1) * q] + ze[j]
        return y.reshape(J + 1, k), z.reshape(J + 1, k)

    def solve(s, b1, b2): b, et, ze = s.down(b1, b2); return s.rise(np.linalg.solve(s.small, b), et, ze)

    def newton(s, r, Y, Z):
        """the step (x, d omega) for the defect r of Y = A(c Z) at lam = 0, with Y_(0,1) + Y_(0,-1) = 0 kept"""
        mu = 1j * s.odd; k = s.k; b, et, ze = s.down(np.stack([s.d * r, -mu * Y], 2), np.stack([0 * Z, -mu * Z], 2)); P = np.zeros((k + 1, k + 1), complex); P[:k, :k] = s.small; P[:k, k] = -b[:, 1]; P[k, :k][abs(s.odd) == 1] = 1
        v = np.linalg.solve(P, np.append(b[:, 0], 0)); t = np.array([1, v[k].real]); return s.rise(v[:k], [e @ t if j else 0 for j, e in enumerate(et)], [e @ t if j < s.J else 0 for j, e in enumerate(ze)])[0], v[k].real
