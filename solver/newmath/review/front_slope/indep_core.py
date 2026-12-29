"""indep_core.py: an independent time-domain discretization of the echoing-solution residual of solver/inner_conv/conv_v.py's docstring (#1326 review).

It shares with solver/newmath/front_slope.py only the stored states.  The unknowns are the coefficients of Y and Z in v^j and in the odd harmonics
e^(i mu theta) (the file format of the stored states); the products are formed on a grid of NP points over a half period of theta and cut back to |mu| <= L = M + 1
after every binary product (the truncation of the stored solves).  The Jacobian is exact, from the complex step, with a batch of columns per call.

    R_Y = (1 + 2 delta + w d_theta) Y - c W,  R_Z = (2 + 2 delta + w d_theta) Z - c B     (E, c from the constraints, c(0) = 1)
    delta F_k = k F_k - (k - 1) F_(k-1),  (u F)_k = a sum_(l < k) F_l,  W = Z + e [(1 + 2 delta) Z + u E Z],  B = 2 (1 - v)^2 Y_v / a + E Y
    E + 2 e1 (1 + delta) E = Q/2 + e1 u E (Q/2 - E),  Q = Y^2 + e u Z^2,  2 (1 - v)^2 c_v = a c E,  e1 = e/(1 - e)
A perturbation e^(lam tau) has lam x = -A x, A = dR/d(Y, Z) at fixed w.
"""
import numpy as np
import scipy.linalg as sl


def read_state(path):
    t = open(path, "rb").read().split()
    M, J, a, w = int(t[0]), int(t[1]), float(t[2]), float(t[3]); K = (M + 1) // 2
    return M, J, a, w, np.array(t[4:], float).reshape(J + 1, 2, K, 2)


class Prob:
    def __init__(s, M, J, a, NP=80, mutate=None):
        s.M, s.J, s.a, s.L, s.K, s.NP, s.mutate = M, J, a, M + 1, (M + 1) // 2, NP, mutate
        th = np.pi * np.arange(NP) / NP; mo = 2 * np.arange(s.K) + 1; s.mo = mo
        s.Gre = 2 * np.cos(np.outer(th, mo)); s.Gim = -2 * np.sin(np.outer(th, mo))
        s.Pre = np.cos(np.outer(mo, th)) / NP; s.Pim = -np.sin(np.outer(mo, th)) / NP
        d = th[:, None] - th[None, :]
        mod = np.arange(1, s.L + 1, 2); mev = np.arange(2, s.L + 1, 2)
        s.Fo = sum(np.cos(m * d) for m in mod) * 2 / NP                                   # odd harmonics |mu| <= L
        s.Fe = (1 + 2 * sum(np.cos(m * d) for m in mev)) / NP                             # even harmonics |mu| <= L
        s.D = sum(-m * np.sin(m * d) for m in mo) * 2 / NP                                # d/dtheta on odd harmonics |mu| <= M
        s.n = 2 * (J + 1) * s.K * 2

    def fields(s, X):
        """X: (B, 2, J+1, K, 2) -> Y, Z on the grid, (B, J+2, NP)"""
        out = []
        for p in range(2):
            F = np.einsum("mi,bji->bjm", s.Gre, X[:, p, :, :, 0]) + np.einsum("mi,bji->bjm", s.Gim, X[:, p, :, :, 1])
            out.append(np.concatenate([F, np.zeros_like(F[:, :1])], 1))
        return out

    def resid(s, X, w, e, bg=False):
        """X (B, 2, J+1, K, 2) (real or complex) -> R of the same shape; bg: the fields too"""
        J, a, L = s.J, s.a, s.L; B = X.shape[0]; e1 = e / (1 - e) if e != 0 else 0.0
        Y, Z = s.fields(X); NP = s.NP; z = lambda: np.zeros((B, J + 1, NP), X.dtype)
        cv = lambda F, G, k: np.einsum("bin,bin->bn", F[:, :k + 1], G[:, k::-1])
        fe = lambda F: F @ s.Fe.T; fo = lambda F: F @ s.Fo.T
        YY = z(); ZZ = z()
        for k in range(J + 1):
            YY[:, k] = fe(cv(Y, Y, k))
            if e != 0: ZZ[:, k] = fe(cv(Z, Z, k))
        uZZ = np.zeros_like(ZZ); uZZ[:, 1:] = a * np.cumsum(ZZ, 1)[:, :-1]
        q = (YY + e * uZZ) / 2
        E, X_, uE, c = z(), z(), z(), np.zeros((B, J + 2, NP), X.dtype); c[:, 0] = 1; cum = np.zeros((B, NP), X.dtype)
        for k in range(J + 1):
            uE[:, k] = a * cum; h = q[:, k].copy()
            if e != 0 and k:
                h = h + e1 * fe(np.einsum("bin,bin->bn", uE[:, 1:k + 1], X_[:, k - 1::-1])) + 2 * e1 * (k - 1) * E[:, k - 1]
            E[:, k] = h / (1 + 2 * e1 * (1 + k)); X_[:, k] = q[:, k] - E[:, k]; cum = cum + E[:, k]
            if k < J:
                g = a / 2 * fe(cv(c, E, k)) + 2 * k * c[:, k]
                if k > 1: g = g - (k - 1) * c[:, k - 1]
                c[:, k + 1] = g / (k + 1)
        W = z(); Bv = z()
        for k in range(J + 1):
            wk = Z[:, k] * (1 + e * (1 + 2 * k))
            if e != 0 and k:
                wk = wk + e * (fo(np.einsum("bin,bin->bn", uE[:, 1:k + 1], Z[:, k - 1::-1])) - 2 * (k - 1) * Z[:, k - 1])
            W[:, k] = wk
            b = fo(cv(E, Y, k)) - 4 * k / a * Y[:, k] + 2 * (k + 1) / a * Y[:, k + 1]
            if k > 1: b = b + 2 * (k - 1) / a * Y[:, k - 1]
            Bv[:, k] = b
        if s.mutate == "dropW": W = Z[:, :J + 1].copy()
        kk = np.arange(J + 1)[None, :, None]
        out = []
        for part, (F, G, c0) in enumerate(((Y, W, 1), (Z, Bv, 2))):
            Fk = F[:, :J + 1]; Fm = np.zeros_like(Fk); Fm[:, 1:] = Fk[:, :-1]
            r = (c0 + 2 * kk) * Fk - 2 * (kk - 1) * Fm + w * (Fk @ s.D.T)
            cG = np.stack([fo(cv(c, G, k)) for k in range(J + 1)], 1)
            r = r - cG; out.append(r)
        Rg = np.stack(out, 1)                                                         # (B, 2, J+1, NP)
        R = np.stack([np.einsum("im,bpjm->bpji", s.Pre, Rg), np.einsum("im,bpjm->bpji", s.Pim, Rg)], -1)
        return (R, dict(Y=Y, Z=Z, E=E, c=c, W=W, B=Bv, uE=uE)) if bg else R

    def dw(s, X):
        """dR/dw as dof: i mu (Y, Z)"""
        re, im = X[..., 0], X[..., 1]; mu = s.mo[None, None, None, :]
        return np.stack([-mu * im, mu * re], -1)

    def jac(s, x, w, e, B=48, h=1e-30):
        """dR/dX (n, n), complex step, columns in batches of B"""
        n = s.n; J = np.empty((n, n)); x = x.reshape(-1)
        for i0 in range(0, n, B):
            idx = np.arange(i0, min(n, i0 + B)); Xb = np.tile(x, (len(idx), 1)).astype(complex); Xb[np.arange(len(idx)), idx] += 1j * h
            R = s.resid(Xb.reshape((len(idx), 2, s.J + 1, s.K, 2)), w, e)
            J[:, idx] = (R.imag / h).reshape(len(idx), -1).T
        return J

    def newton(s, x, w, e, it=8, tol=1e-13, Jm=None, verbose=True):
        """echoing solution at e from x, w; the phase is Im Y_0^(mu=1) = 0"""
        n = s.n
        for k in range(it):
            R = s.resid(x[None].astype(complex), w, e)[0].real.ravel(); f = np.concatenate([R, [x[0, 0, 0, 1]]]); nr = np.abs(f).max()
            if verbose: print(f"    newton e={e:.3e} it {k}: |R| {nr:.2e}", flush=True)
            if nr < tol or (k and nr > 0.99 * last and nr < 1e-10): break
            last = nr
            if Jm is None or k == 0 or True:
                Jx = Jm if Jm is not None else s.jac(x, w, e)
            Aug = np.zeros((n + 1, n + 1)); Aug[:n, :n] = Jx; Aug[:n, n] = s.dw(x[None])[0].ravel(); Aug[n, 1] = 1
            d = np.linalg.solve(Aug, -f); x = x + d[:n].reshape(x.shape); w = w + d[n]
        return x, w, nr
