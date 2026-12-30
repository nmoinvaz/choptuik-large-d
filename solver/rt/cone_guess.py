"""Cone data (q, W) of a stored hp solution, through the Reiterer-Trubowitz gauge (gg_to_rt.py): u = u^+, V = u^-,
sigma = -ln(-u) = mu t - ln(1 + xi), s = 1 - V/u = 2 xi / (1 + xi). With D^+ = 2 mu e^{-mu t} d_V:
    Psi = d_s phi = omega_4^+ (1 + xi) / (2 mu) * sqrt(n / 2),    W = d_s ln Omega^2 = -omega_3^+ (1 + xi) / mu,
q = s Psi' + 2 Psi (EEG's phi has Ric = n dphi dphi, the cone equations Ric = 2 dphi dphi). For xi < 0 the symmetry
omega^+(t, xi) = -omega^-(t, -xi) of the odd fields is used. The check is  x_sigma = Lx + N(x)  on the result.

    python3 cone_guess.py PROFILE.npz [n] [sb]      (profile from gg_to_rt.py profile)
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_core import Cone
from gg_to_rt import GGMap


class Guess:
    def __init__(self, prof, verbose=False):
        self.m = GGMap(prof, verbose=verbose)
        self.mu, self.D, self.Delta = self.m.mu, self.m.D, self.m.Delta
        self.T = 2 * np.pi * self.mu

    def fields(self, sigma, s, fac=1.0):
        """Psi and W at the points s of the cone sigma."""
        xi = s / (2.0 - s)
        ax = np.abs(xi)
        t = (sigma + np.log1p(xi)) / self.mu
        tau, x, err = self.m.invert(t, ax)
        o1, o2p, o2m, o3p, o3m, o4p, o4m = self.m.omegas_at(tau, x, np.maximum(ax, 1e-300))
        neg = xi < 0
        o3 = np.where(neg, -o3m, o3p)
        o4 = np.where(neg, -o4m, o4p)
        n = self.D - 2.0
        Psi = o4 * (1 + xi) / (2 * self.mu) * np.sqrt(n / 2.0) * fac
        W = -o3 * (1 + xi) / self.mu
        return Psi, W, err

    def x_at(self, C, sigma, fac=1.0):
        Psi, W, err = self.fields(sigma, C.s, fac)
        q = C.s * (C.Dm @ Psi) + 2 * Psi
        return np.r_[q, W], err


def residual_check(g, C, sigmas, fac=1.0, d=1e-4):
    out = []
    for sg in sigmas:
        xp, _ = g.x_at(C, sg + d, fac)
        xm, _ = g.x_at(C, sg - d, fac)
        x0, err = g.x_at(C, sg, fac)
        dx = (xp - xm) / (2 * d)
        r = C.rhs(x0)
        out.append((sg, np.abs(dx - r).max(), np.abs(dx).max(), err))
    return out


if __name__ == "__main__":
    prof = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    sb = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    g = Guess(prof, verbose=True)
    C = Cone(g.D, n, -0.25, sb)
    print(f"D {g.D} mu {g.mu:.12f} T {g.T:.12f} Delta {g.Delta:.12f}")
    for fac in (1.0, np.sqrt(2.0), 1 / np.sqrt(2.0)):
        print("fac", fac)
        for r in residual_check(g, C, np.linspace(0.05, g.T - 0.05, 5), fac):
            print("  sigma %.3f  |x_sigma - rhs| %.3e  |x_sigma| %.3e  invert err %.1e" % r)
