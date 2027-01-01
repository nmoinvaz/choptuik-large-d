"""Independent review of K2, the bound on the second derivative of the shooting map in the closing test of the second existence proof
(notes/SECOND_EXISTENCE_K2_review.md). Float64 unless a command says otherwise.

    python3 k2_review.py toy [--mutate=NAME]

toy: a five-mode quadratic flow, three groups and an unknown final time. Every term of D^2 of F = (Phi_i(x_i) - x_(i+1), J Phi_tau(x_(G-1)) -
x_0, psi(x_0) - psi(xbar_0)) is assembled from the first and second variational flows and from f, and compared with central differences of
the first derivative DF computed along the map. The hand formula for row 0 is
    J [ D2Phi(h, h') + Df(Phi) DPhi h th' + Df(Phi) DPhi h' th + Df(Phi) f(Phi) th th' ].
Mutations (each must exit 1): dropc (one mixed term), dropd (the T-T term), signc (a mixed term with the wrong sign), dropb (D2Phi of the
last group), noj (no J on the T terms).
"""
import argparse
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = None
bad = []


def check(name, ok, msg=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + msg if msg else ""))
    if not ok:
        bad.append(name)


class Toy:
    def __init__(self, d=5, G=3, seed=3):
        rg = np.random.default_rng(seed)
        self.d, self.G = d, G
        self.A = -np.eye(d) + 0.4 * rg.standard_normal((d, d))
        self.B = 0.5 * rg.standard_normal((d, d, d))
        self.Bs = self.B + self.B.transpose(0, 2, 1)
        self.J = np.diag([-1.0, 1.0, -1.0, 1.0, -1.0][:d])
        self.psi = rg.standard_normal(d)
        self.tg = 0.3

    def f(self, y):
        return self.A @ y + np.einsum("kij,i,j->k", self.B, y, y)

    def Df(self, y):
        return self.A + np.einsum("kij,j->ki", self.Bs, y)

    def flow(self, x, tau, order=2):
        d = self.d

        def rhs(_, u):
            y, P, Q = u[:d], u[d:d + d * d].reshape(d, d), u[d + d * d:].reshape(d, d, d)
            Df = self.Df(y)
            dP = Df @ P
            dQ = np.einsum("kl,lab->kab", Df, Q) + np.einsum("kij,ia,jb->kab", self.Bs, P, P)
            return np.r_[self.f(y), dP.ravel(), dQ.ravel()]
        u0 = np.r_[x, np.eye(d).ravel(), np.zeros(d ** 3)]
        s = solve_ivp(rhs, [0, tau], u0, method="DOP853", rtol=1e-13, atol=1e-15)
        u = s.y[:, -1]
        return u[:d], u[d:d + d * d].reshape(d, d), u[d + d * d:].reshape(d, d, d)

    def F(self, z, xbar):
        d, G = self.d, self.G
        xs, T = z[:G * d].reshape(G, d), z[-1]
        out = [self.flow(xs[i], self.tg)[0] - xs[i + 1] for i in range(G - 1)]
        out.append(self.J @ self.flow(xs[-1], self.tg + T - self.G * self.tg)[0] - xs[0])
        out.append(np.array([self.psi @ (xs[0] - xbar[0])]))
        return np.concatenate(out)

    def DF(self, z):
        d, G = self.d, self.G
        xs, T = z[:G * d].reshape(G, d), z[-1]
        M = np.zeros((G * d + 1, G * d + 1))
        for i in range(G - 1):
            M[(i + 1) * d:(i + 2) * d, i * d:(i + 1) * d] = self.flow(xs[i], self.tg)[1]
            M[(i + 1) * d:(i + 2) * d, (i + 1) * d:(i + 2) * d] -= np.eye(d)
        tau = self.tg + T - G * self.tg
        y, P, _ = self.flow(xs[-1], tau)
        M[:d, (G - 1) * d:G * d] = self.J @ P
        M[:d, :d] -= np.eye(d)
        M[:d, -1] = self.J @ self.f(y)
        M[G * d, :d] = self.psi
        return M

    def fd(self, z, h, k, e):
        c = lambda e: ((self.DF(z + e * k) - self.DF(z - e * k)) @ h) / (2 * e)
        return (4 * c(e / 2) - c(e)) / 3

    def D2F_formula(self, z, h, k):
        """Rows of D^2 F [(h, th), (k, th')] from the pieces, G groups, the last one with the unknown time."""
        d, G = self.d, self.G
        xs, T = z[:G * d].reshape(G, d), z[-1]
        hx, th = h[:-1].reshape(G, d), h[-1]
        kx, tk = k[:-1].reshape(G, d), k[-1]
        out = np.zeros(G * d + 1)
        for i in range(G - 1):
            _, _, Q = self.flow(xs[i], self.tg)
            out[(i + 1) * d:(i + 2) * d] = np.einsum("kab,a,b->k", Q, hx[i], kx[i])
        tau = self.tg + T - G * self.tg
        y, P, Q = self.flow(xs[-1], tau)
        Df = self.Df(y)
        ci = 1.0 if MUT != "signc" else -1.0
        r = np.einsum("kab,a,b->k", Q, hx[-1], kx[-1])
        if MUT == "dropb":
            r = 0 * r
        r = r + Df @ P @ hx[-1] * tk
        if MUT != "dropc":
            r = r + ci * Df @ P @ kx[-1] * th
        if MUT != "dropd":
            r = r + Df @ self.f(y) * th * tk
        out[:d] = (r if MUT == "noj" else self.J @ r)
        return out


def cmd_toy(a):
    t = Toy()
    rg = np.random.default_rng(11)
    d, G = t.d, t.G
    xbar = [0.3 * rg.standard_normal(d) for _ in range(G)]
    z = np.r_[np.concatenate(xbar), t.G * t.tg] + 0.01 * rg.standard_normal(G * d + 1)
    worst = 0.0
    eps = 2e-3
    for tr in range(4):
        h, k = rg.standard_normal(G * d + 1), rg.standard_normal(G * d + 1)
        fd = t.fd(z, h, k, eps)
        fm = t.D2F_formula(z, h, k)
        rel = np.abs(fd - fm).max() / np.abs(fd).max()
        worst = max(worst, rel)
        print(f"trial {tr}: |fd| {np.abs(fd).max():.3e}, |fd - formula| / |fd| {rel:.2e}")
    check("D2F formula against central differences of DF", worst < 1e-8, f"worst {worst:.2e}")
    h, k = rg.standard_normal(G * d + 1), rg.standard_normal(G * d + 1)
    h[:-1], k[:-1] = 0, 0
    h[-1], k[-1] = 1.0, 1.0
    fd = t.fd(z, h, k, eps)
    y, P, Q = t.flow(z[(G - 1) * d:G * d], t.tg + z[-1] - G * t.tg)
    dd = t.J @ (t.Df(y) @ t.f(y))
    check("T-T term is J Df(Phi) f(Phi), the second derivative of J Phi_tau in tau", np.abs(fd[:d] - dd).max() < 1e-7 * np.abs(dd).max())
    if MUT is not None:
        return
    return


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["toy"])
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    {"toy": cmd_toy}[a.cmd](a)
    print("FAIL: " + ", ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
