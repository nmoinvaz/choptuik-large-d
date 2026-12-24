"""finite.py: the exact equations at D = n + 2 in xi = x/sqrt(n), as a power series at the centre, gauge c(centre) = 1 (Delta does not depend on it).
    L y = c sigma + (c/n)(xi sigma_xi + (eta - 1) sigma),  L sigma = c xi y_xi + c (eta - 1) y,  xi c_xi = c eta,
    eta (1 + 2m/(n-1)) = [(y^2 + sigma^2/n)/2 + eta ((y^2 + sigma^2/n)/2 - eta)/(n-1)]  at order xi^(2m);   1/n = 0 gives conv_series.py"""
import sys, time
import numpy as np
from conv_series import Sys, newton, report, W0


class Fin(Sys):
    def __init__(s, M, J, rho, e): super().__init__(M, J, rho); s.e = e

    def res(s, x):
        D, w = s.unpack(x); J, r, e = s.J, s.rho, s.e; N = 2 * s.L + 1; imw = 1j * s.mu * w; e1 = e / (1 - e)
        Z = lambda k: np.zeros((k, N), complex)
        TD, G, TG, H, TH, C, TC, P, S, TS = s.toep(D), Z(J + 2), np.zeros((J + 2, N, N), complex), Z(J + 2), np.zeros((J + 2, N, N), complex), Z(J + 2), np.zeros((J + 2, N, N), complex), Z(J + 2), Z(J + 1), np.zeros((J + 1, N, N), complex)
        G[0, s.L] = 1; TG[0] = s.toep(G[0]); ein = lambda a, b: np.einsum("ij,ijk->k", a, b); R = Z(J + 1)
        def order(m):                              # eta, c eta and c at xi^(2m)
            p = r / 2 * ein(D[:m], TD[m - 1::-1])
            if m > 1 and e: p = p + e * r * r / 2 * ein(S[:m - 1], TS[m - 2::-1])
            P[m] = p * s.even; h = P[m]
            if m > 1 and e: h = h + e1 * ein(H[1:m], s.toep(P[m - 1:0:-1] - H[m - 1:0:-1]))
            H[m] = h * s.even / (1 + 2 * m * e1); TH[m] = s.toep(H[m]); C[m] = ein(G[:m], TH[m:0:-1]) * s.even; TC[m] = s.toep(C[m]); G[m] = C[m] / (2 * m); TG[m] = s.toep(G[m])
        for j in range(J + 1):
            if j: order(j)
            t = (2 * j + 1 + imw) * D[j]
            if j:
                k = 1 + e * (2.0 * np.arange(j - 1, -1, -1) + 1); t = t - np.einsum("i,ij,ijk->k", k, S[j - 1::-1], TG[1:j + 1])
                if e: t = t - e * ein(S[j - 1::-1], TC[1:j + 1])
            S[j] = t * s.odd / (1 + e * (2 * j + 1)); TS[j] = s.toep(S[j])
        order(J + 1)
        for j in range(J + 1):
            k = 2.0 * np.arange(j + 1, 0, -1); q = np.einsum("i,ij,ijk->k", k, D[j + 1:0:-1], TG[:j + 1]) + ein(D[j::-1], TC[1:j + 2])
            R[j] = ((2 * j + 2 + imw) * S[j] - q / r) * s.odd / ((2 * j + 1 + imw) * (2 * j + 2 + imw))
        z = R[:, s.pos]; f = np.empty(s.n + 1); f[:s.n:2] = z.real.ravel(); f[1:s.n:2] = z.imag.ravel(); f[s.n] = D[0, s.L + 1].real
        return f


def lift(s, x, t):
    D, w = s.unpack(x); P = np.zeros((t.J + 1, len(t.pos)), complex); a, b = min(t.J, s.J) + 1, min(len(s.pos), len(t.pos))
    P[:a, :b] = D[:a][:, s.pos[:b]] * ((t.rho / s.rho) ** np.arange(a))[:, None]; y = np.zeros(t.n + 1); y[:t.n:2] = P.real.ravel(); y[1:t.n:2] = P.imag.ravel(); y[t.n] = w
    return y


if __name__ == "__main__":                         # finite.py START:M:J:RHO  M J RHO  D1,D2,... TAG
    f, M0, J0, r0 = sys.argv[1].split(":"); s = Sys(int(M0), int(J0), float(r0)); x = np.load(f); M, J, rho = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); hist = []
    for d in sys.argv[5].split(","):
        e = 0.0 if d == "inf" else 1 / (float(d) - 2); t = Fin(M, J, rho, e); y = lift(s, x, t)
        if len(hist) > 1:                          # linear in 1/n
            (e0, x0), (e1, x1) = hist[-2:]; y = x1 + (x1 - x0) * (e - e1) / (e1 - e0)
        t0 = time.time(); x, r = newton(t, y, it=10, show=False); s = t; hist.append((e, x)); A, w, R = report(t, x); m = np.abs(t.unpack(x)[0]).max(1)
        print(f"D {d}: M {M} J {J} rho {rho} |R| {r:.0e}  Delta {2*np.pi/w:.12f}  A {A:.8f}  radius in u {R:.3f}, light cone at u {e:.4f}  tail {m[-2]/m[0]:.0e}  {time.time()-t0:.0f} s", flush=True)
        np.save(f"fin_{sys.argv[6]}_{d}.npy", x)
        if r > 1e-8: break
