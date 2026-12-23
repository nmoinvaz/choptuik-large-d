"""The weak block of the projected two-series join against Theorem A(M)'s zero (#1128).

exponents   the fast mode's exponent matrix G = [F^2 .] - 3/2 - w d/dtheta of the inner system at z -> 0
            (z = x^2/n, F = half of y/xi at z = 0), its eigenvalues at Theorem A(M)'s zeros for M = 1, 3, 5,
            and each eigenvalue measured on a numerically integrated fast mode of the linearized inner system,
            whose background is inner_np's formal series. --mutate=coupling flips the sign of c - 1 in the
            linearized system and must fail.

    python3 join2_weak.py exponents
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_stokes"))
from inner_np import Inner  # noqa: E402

W_INF = 2 * np.pi / 1.64389375
BOXES = {3: "A_M_box_M3_1e-10.json", 5: "A_M_box_M5_1e-13.json"}
ZERO_M1 = [2.54214804761, 0.77699401361]  # proof/A_certify.md 11.7
B_CHAIN_M1 = 1.7313 + 2.4918j  # proof/B_chain.md 2.1


def zero(M):
    """p = (A, wf, B3, C3, ...) of Theorem A(M)'s zero"""
    if M == 1:
        return ZERO_M1
    with open(os.path.join(ROOT, "solver", "proof", "data", BOXES[M])) as fh:
        return [float(x) for x in json.load(fh)["p"]]


def harmonics(p, M):
    """F = A sin t + sum B_nu sin nu t + C_nu cos nu t as coefficients of e^(i mu t)"""
    F = {1: p[0] / 2j, -1: -p[0] / 2j}
    for i, nu in enumerate(range(3, M + 1, 2)):
        B, C = p[2 + 2 * i], p[3 + 2 * i]
        F[nu], F[-nu] = (C - 1j * B) / 2, (C + 1j * B) / 2
    return F


def inner_of(p, M):
    return Inner(M, p[1] * W_INF, harmonics(p, M))


def generator(p, M):
    F, w = harmonics(p, M), p[1] * W_INF
    F2 = {}
    for a in F:
        for b in F:
            if abs(a + b) <= M + 1:
                F2[a + b] = F2.get(a + b, 0) + F[a] * F[b]
    odd = list(range(-M, M + 1, 2))
    return np.array([[F2.get(m - k, 0) - (1.5 + 1j * m * w) * (m == k) for k in odd] for m in odd]), odd


class Linear:
    """the inner system linearized in (P, Q, C), y = xi P, sigma = z Q, about inner_np's series"""

    def __init__(self, inner, J=12, mutate=None):
        self.x, self.mut, self.J, self.seen, self.mats = inner, mutate, J, {}, {}
        self.no, self.ne = int(inner.odd.sum()), int(inner.even.sum())
        self.io, self.ie = np.flatnonzero(inner.odd), np.flatnonzero(inner.even)
        self.s = 1j * inner.k * inner.w

    def background(self, z):
        if z not in self.seen:
            xi = np.sqrt(z)
            P, Q, C = self.x.unpack(self.x.series_at(xi + 0j, self.J)[0])
            if self.mut == "coupling":
                C = 2 * (self.x.k == 0) - C
            self.seen[z] = P / xi, Q / z, C
        return self.seen[z]

    def full(self, u):
        L, no, ne = len(self.x.k), self.no, self.ne
        dP, dQ, dC = np.zeros(L, complex), np.zeros(L, complex), np.zeros(L, complex)
        dP[self.io], dQ[self.io], dC[self.ie] = u[:no], u[no:2 * no], u[2 * no:]
        return dP, dQ, dC

    def phi(self, z, u):
        x, o, s = self.x, self.x.odd, self.s
        P, Q, C = self.background(z)
        dP, dQ, dC = self.full(u)
        return (x.mul(dC, Q, o) + x.mul(C, dQ, o) - (1 + s) * dP)[self.io]

    def apply(self, z, u):
        x, o, e, s, m = self.x, self.x.odd, self.x.even, self.s, self.x.mul
        P, Q, C = self.background(z)
        dP, dQ, dC = self.full(u)
        Phi = m(C, Q, o) - (1 + s) * P * o
        dCQ = m(dC, Q, o) + m(C, dQ, o)
        dPhi = dCQ - (1 + s) * dP
        E0, dE0 = m(P, P, e) / 2, m(P, dP, e)
        CE, dCE = m(C, E0, e), m(dC, E0, e) + m(C, dE0, e)
        a = dPhi / (2 * z)
        b = (m(dC, Phi, o) + m(C, dPhi, o) + z * (m(dCE, P, o) + m(CE, dP, o) - (2 + s) * dQ)) / (2 * z * z)
        c = dCE / 2
        return np.concatenate([a[self.io], b[self.io], c[self.ie]])

    def matrix(self, z):
        """d/dz of e^(1/(2z)) (dP, dQ, dC)"""
        if z not in self.mats:
            n = 2 * self.no + self.ne
            A = np.array([self.apply(z, col) for col in np.eye(n, dtype=complex)]).T
            self.mats[z] = A - np.eye(n) / (2 * z * z)
        return self.mats[z]


def measured(lin, lam, v, w, z, ratio=1.12):
    """ln(w.Phi(ratio z) / w.Phi(z)) / ln ratio along the fast mode started at z/2 on the eigenvector v"""
    y0 = np.concatenate([z / 2 * v, v, np.zeros(lin.ne)])
    n = len(y0)

    def real_matrix(t, y=None):  # Radau takes real systems only
        A = lin.matrix(t)
        return np.block([[A.real, -A.imag], [A.imag, A.real]])

    sol = solve_ivp(lambda t, y: real_matrix(t) @ y, (z / 2, ratio * z), np.concatenate([y0.real, y0.imag]),
                    method="Radau", jac=real_matrix, t_eval=[z, ratio * z], rtol=1e-11, atol=1e-30)
    if not sol.success:
        raise RuntimeError(sol.message)
    a, b = (w @ lin.phi(t, sol.y[:n, i] + 1j * sol.y[n:, i]) for i, t in enumerate(sol.t))
    return np.log(b / a) / np.log(ratio)


def cmd_exponents(o):
    ok, out = True, []
    for M in (1, 3, 5):
        p = zero(M)
        G, odd = generator(p, M)
        ev, vr = np.linalg.eig(G)
        vl = np.linalg.inv(vr)
        lin = Linear(inner_of(p, M), mutate=o.mutate)
        for i in sorted(range(len(ev)), key=lambda i: (ev[i].imag, ev[i].real)):
            if ev[i].imag < 0:
                continue
            zs = [0.002, 0.001, 0.0005]
            vals = [measured(lin, ev[i], vr[:, i], vl[i], z) for z in zs]
            lim = np.polyfit(zs, vals, 2)[-1]  # extrapolation in z, not a quoted fit of data
            err = abs(lim - ev[i])
            good = err < 1e-3
            ok &= bool(good)
            print(f"M = {M}: lambda = {ev[i].real:.6f} +- {ev[i].imag:.6f} i; integrated fast mode "
                  f"{lim.real:.6f} {lim.imag:+.6f} i, off by {err:.1e} ({'ok' if good else 'MISS'})")
            out.append(dict(M=M, re=ev[i].real, im=ev[i].imag, ode_re=lim.real, ode_im=lim.imag, err=err))
            if o.mutate and not good:
                print("EXPONENTS FAILED")
                return 1
        if M == 1:
            d = min(abs(e - B_CHAIN_M1) for e in ev)
            print(f"M = 1: distance to B_chain's 1.7313 + 2.4918 i: {d:.1e}")
            ok &= bool(d < 1e-4)
    print("EXPONENTS OK" if ok else "EXPONENTS FAILED")
    if o.json:
        with open(o.json, "w") as fh:
            json.dump(out, fh, indent=1)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["exponents"])
    ap.add_argument("--mutate", choices=["coupling"])
    ap.add_argument("--json")
    o = ap.parse_args()
    return dict(exponents=cmd_exponents)[o.cmd](o)


if __name__ == "__main__":
    sys.exit(main())
