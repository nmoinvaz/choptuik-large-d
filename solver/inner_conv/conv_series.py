"""The D = infinity inner problem solved as a CONVERGENT power series in u = xi^2: no Stokes multiplier, no matching.

y = sum D_j xi^(2j+1), sigma = sum S_j xi^(2j+2), c = sum G_j xi^(2j), each coefficient a trigonometric polynomial in theta:
    sum_i G_i S_(j-i)                                  = (2j+1 + i mu w) D_j
    sum_i 2(j+1-i) G_i D_(j+1-i) + sum_m CE_m D_(j+1-m) = (2j+2 + i mu w) S_j
Unknowns: every D_(j,mu), j <= J, mu odd <= M, and w; D_(J+1) = 0 closes the system from above; the phase is fixed by Re F_1 = 0."""
import sys
import numpy as np
W0 = 2 * np.pi / 1.64389375


class Sys:
    def __init__(s, M, J, rho):
        s.M, s.J, s.rho, s.L = M, J, rho, M + 1
        s.mu = np.arange(-s.L, s.L + 1); s.odd = (s.mu % 2 == 1); s.even = ~s.odd; s.pos = np.where(s.odd & (s.mu > 0))[0]
        s.n = 2 * len(s.pos) * (J + 1)
        L = s.L                                    # product index: a_p b_q -> p + q, kept for |p + q| <= L
        idx = np.arange(2 * L + 1)[None, :] - np.arange(2 * L + 1)[:, None] + L
        s.ok = (idx >= 0) & (idx <= 2 * L); s.idx = np.where(s.ok, idx, 0)

    grow = 3.0

    def toep(s, a):                                # matrix of multiplication by the harmonic vector(s) a
        return np.where(s.ok, a[..., s.idx], 0)

    def unpack(s, x):
        z = x[:s.n].reshape(s.J + 1, len(s.pos), 2); D = np.zeros((s.J + 2, 2 * s.L + 1), complex)
        D[:-1, s.pos] = z[..., 0] + 1j * z[..., 1]; D[:-1, 2 * s.L - s.pos] = np.conj(D[:-1, s.pos])
        return D, x[s.n]

    def res(s, x):                                 # coefficients scaled by rho^j
        D, w = s.unpack(x); J, r = s.J, s.rho; N = 2 * s.L + 1; imw = 1j * s.mu * w
        TD = s.toep(D); E = np.zeros((J + 2, N), complex); G = np.zeros((J + 2, N), complex); C = np.zeros((J + 2, N), complex); G[0, s.L] = 1
        TE = np.zeros((J + 2, N, N), complex)
        for m in range(1, J + 2):
            E[m] = r / 2 * np.einsum("ij,ijk->k", D[:m], TD[m - 1::-1] if m - 1 < J + 2 else TD) * s.even
            TE[m] = s.toep(E[m]); C[m] = np.einsum("ij,ijk->k", G[:m], TE[m:0:-1]) * s.even; G[m] = C[m] / (2 * m)
        TG, TC = s.toep(G), s.toep(C); S = np.zeros((J + 1, N), complex); R = np.zeros((J + 1, N), complex)
        for j in range(J + 1):
            t = (2 * j + 1 + imw) * D[j]
            if j: t = t - np.einsum("ij,ijk->k", S[j - 1::-1], TG[1:j + 1])
            S[j] = t * s.odd
            k = 2.0 * np.arange(j + 1, 0, -1)
            q = np.einsum("i,ij,ijk->k", k, D[j + 1:0:-1], TG[:j + 1]) + np.einsum("ij,ijk->k", D[j::-1], TC[1:j + 2])
            R[j] = ((2 * j + 2 + imw) * S[j] - q / r) * s.odd / ((2 * j + 1 + imw) * (2 * j + 2 + imw))
        z = R[:, s.pos]; f = np.empty(s.n + 1); f[:s.n:2] = z.real.ravel(); f[1:s.n:2] = z.imag.ravel(); f[s.n] = D[0, s.L + 1].real
        return f

    def forward(s, A, w, extra=None):              # start: the formal series up to its smallest term
        D = np.zeros((s.J + 1, len(s.pos)), complex); D[0, 0] = 2 * A / 2j
        for i, v in enumerate(extra or []):
            if i + 1 < len(s.pos): D[0, i + 1] = 2 * v
        x = np.zeros(s.n + 1); x[s.n] = w
        for j in range(s.J):
            y = np.zeros_like(D); y[:] = D; x[:s.n:2] = y.real.ravel(); x[1:s.n:2] = y.imag.ravel()
            f = s.res(x); z = (f[:s.n:2] + 1j * f[1:s.n:2]).reshape(s.J + 1, -1)[j]; m = s.mu[s.pos]
            new = z * (2 * j + 1 + 1j * m * w) * (2 * j + 2 + 1j * m * w) * s.rho / (2 * (j + 1))
            if j > 1 and np.abs(new).max() > s.grow * np.abs(D[0]).max(): break
            D[j + 1] = new
        x[:s.n:2] = D.real.ravel(); x[1:s.n:2] = D.imag.ravel(); return x


def jac(s, x, f):
    Jm = np.empty((s.n + 1, s.n + 1)); h = 1e-7
    for i in range(s.n + 1):
        y = x.copy(); y[i] += h; Jm[:, i] = (s.res(y) - f) / h
    return Jm


def newton(s, x, it=30, show=True):
    f = s.res(x); n0 = np.linalg.norm(f)
    for k in range(it):
        d = np.linalg.solve(jac(s, x, f), -f); lam = 1.0
        while True:
            y = x + lam * d; g = s.res(y); ng = np.linalg.norm(g)
            if ng < (1 - 0.1 * lam) * n0 or lam < 1e-4: break
            lam /= 2
        x, f, n0 = y, g, ng
        if show: print(f"  it {k}: |R| {n0:.2e} step {np.abs(lam*d).max():.1e} lam {lam:.3g}  A {report(s,x)[0]:.8f} w/w0 {x[s.n]/W0:.8f}", flush=True)
        if np.abs(lam * d).max() < 1e-11 or lam < 1e-4: break
    return x, n0


def report(s, x):
    D, w = s.unpack(x); A = abs(D[0, s.L + 1]); j = np.arange(s.J + 1); m = np.abs(D[:-1]).max(1) / s.rho ** j
    k = s.J // 2; return A, w, (m[k] / m[k + 6]) ** (1 / 6)


if __name__ == "__main__":
    M, J, rho, A, w = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]) * W0
    s = Sys(M, J, rho); x = s.forward(A, w); print("start |R| %.2e" % np.linalg.norm(s.res(x))); x, r = newton(s, x); A, w, R = report(s, x)
    D, _ = s.unpack(x); print(f"M {M} J {J} rho {rho}: |R| {r:.1e}  A {A:.10f}  w/w0 {w/W0:.10f}  Delta {2*np.pi/w:.10f}  radius in u about {R:.4f}  F3/F1 {abs(D[0,min(s.L+3,2*s.L)])/abs(D[0,s.L+1]):.5f}")
    np.save(f"x_{M}_{J}.npy", x)
