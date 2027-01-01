"""Data (q, W) on outgoing light rays of a stored solution in Reiterer and Trubowitz's form (rt_shoot.py's .rts file), as
start of cone_orbit.py's shooting for any solution: u = u^+, V = u^-, sigma = mu t - ln(1 + xi), s = 2 xi / (1 + xi), and
    Psi = d_s phi = omega_4^+ (1 + xi) / (2 mu) sqrt((D - 2) / 2),    W = d_s ln Omega^2 = -omega_3^+ (1 + xi) / mu,
q = s Psi' + 2 Psi (cone_guess.py has the derivation). For xi < 0, omega^+(t, xi) = -omega^-(t, -xi). Between the state's
nodes its equations are integrated in xi (rt_shoot_check.py's, DOP853); at both ends its series are used, past the light
cone (xi up to 1.11) too.

    python3 cone_rts.py STATE.rts OUT.npz [--n 80] [--G 35] [--sa -0.25] [--sb 1.05] [--h 0.006] [--newton 3] [--mutate=NAME]

Writes the orbit that Newton's method finds from it (cone_orbit.py's format) and exits 1 when the start misses the flow's
equation by more than 1e-6, when the residual of the last step exceeds 1e-9, or when T differs from the state's 2 pi mu by
more than 1e-7. Mutations: sign (omega_3 with the other sign), parity (the fields at xi < 0 without the minus sign).
"""
import argparse
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_core import Cone
from cone_orbit import newton
from rt_shoot import read
from rt_shoot_check import Eqs, unpack_z


class Start:
    def __init__(self, path, mutate=None):
        h, z = read(path)
        self.D, self.M, self.mutate = h["D"], h["M"], mutate
        self.cen, st, cone, self.mu = unpack_z(h, z)
        self.T = 2 * np.pi * self.mu
        self.Delta = 4 * np.pi * self.mu + 2 * (2 * np.pi / self.M) * (self.cen[1] / 2).sum()
        self.nodes = h["nodes"]
        self.q = q = Eqs(self.D, self.mu, self.M)
        self.fc = q.centre(self.cen, self.nodes[0])[1]
        self.fh = q.cone(cone, self.nodes[-1])[1]
        self.sol = [solve_ivp(q.rhs, (a, b), y.ravel(), method="DOP853", rtol=1e-13, atol=1e-13, dense_output=True).sol
                    for a, b, y in zip(self.nodes, self.nodes[1:], st)]
        k = np.fft.fftfreq(self.M, 1.0 / self.M)
        self.k, self.ph = k, np.exp(-0.5j * 2 * np.pi * np.arange(self.M) / self.M)

    def y(self, x):
        """The seven fields at xi = x >= 0 on the grid in t."""
        if x < self.nodes[0]:
            return np.array([np.polynomial.polynomial.polyval(x, self.fc[i, :, 0]) for i in range(7)])
        if x >= self.nodes[-1]:
            return np.array([np.polynomial.polynomial.polyval(1 - x, self.fh[i, :-1, 0]) for i in range(7)])
        return self.sol[np.searchsorted(self.nodes, x, side="right") - 1](x).reshape(7, self.M)

    def at(self, f, t, anti):
        if anti:
            g = np.fft.fft(f * self.ph) / self.M
            return (np.exp(1j * np.outer(t, self.k + 0.5)) @ g).real
        g = np.fft.fft(f) / self.M
        return (np.exp(1j * np.outer(t, self.k)) @ g).real

    def fields(self, sigmas, s):
        """Psi, W, rows: the times sigma, columns: the points s."""
        xi = s / (2.0 - s)
        Psi, W = np.zeros((len(sigmas), len(s))), np.zeros((len(sigmas), len(s)))
        for j, x in enumerate(xi):
            y = self.y(abs(x))
            t = (sigmas + np.log1p(x)) / self.mu
            sg = 1.0 if x >= 0 or self.mutate == "parity" else -1.0
            o3, o4 = (y[3], y[5]) if x >= 0 else (sg * y[4], sg * y[6])
            if self.mutate == "sign":
                o3 = -o3
            Psi[:, j] = self.at(o4, t, True) * (1 + x) / (2 * self.mu) * np.sqrt((self.D - 2) / 2)
            W[:, j] = -self.at(o3, t, False) * (1 + x) / self.mu
        return Psi, W

    def x(self, C, sigmas):
        """Nodal values (q, W) at the points of C, rows: times."""
        Psi, W = self.fields(np.atleast_1d(sigmas), C.s)
        return np.hstack([C.s * (Psi @ C.Dm.T) + 2 * Psi, W])


def check(st, C, sigmas, d=1e-4):
    """Largest |x_sigma - rhs(x)| against the largest |x_sigma|."""
    xp, xm, x0 = st.x(C, sigmas + d), st.x(C, sigmas - d), st.x(C, sigmas)
    dx = (xp - xm) / (2 * d)
    r = np.array([C.rhs(x) for x in x0])
    return np.abs(dx - r).max(), np.abs(dx).max()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--G", type=int, default=35)
    ap.add_argument("--sa", type=float, default=-0.25)
    ap.add_argument("--sb", type=float, default=1.05)
    ap.add_argument("--h", type=float, default=0.006)
    ap.add_argument("--newton", type=int, default=3)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    st = Start(a.state, a.mutate)
    print(f"D {st.D}  mu {st.mu:.15f}  T = 2 pi mu {st.T:.15f}  Delta {st.Delta:.13f}", flush=True)
    bad = []
    Cc = Cone(st.D, min(a.n, 60), a.sa, a.sb)
    r, m = check(st, Cc, np.linspace(0.05, st.T - 0.05, 6))
    print(f"the start against the flow's equation: {r:.2e} of {m:.2e}")
    if r > 1e-6 * m:
        bad.append("the start does not satisfy the flow's equation")
    C = Cone(st.D, a.n, a.sa, a.sb)
    X, T, res = st.x(C, np.arange(a.G) * st.T / a.G), st.T, np.nan
    if a.newton and not bad:
        psi = C.rhs(X[0])
        X, T, res = newton(C, X, T, a.G, a.h, psi / np.linalg.norm(psi), X[0].copy(), it_max=a.newton)
        print(f"T {T:.15f}  T - 2 pi mu {T - st.T:+.2e}")
        if not res < 1e-9:
            bad.append(f"max|R| {res:.1e} above 1e-9")
        if abs(T - st.T) > 1e-7:
            bad.append("T differs from the state's")
    if bad:
        print("FAIL:", "; ".join(bad))
        sys.exit(1)
    np.savez(a.out, D=st.D, n=C.n, sa=C.sa, sb=C.sb, X=X, T=T, res=res)
    print("PASS")


if __name__ == "__main__":
    main()
