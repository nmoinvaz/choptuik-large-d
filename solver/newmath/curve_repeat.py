#!/usr/bin/env python3
"""curve_repeat.py CENTER.json [--dw=1e-6]: does the curve of an echoing solution at D = infinity repeat itself? (#1326)

1  the curve at the time s0 over two echoes, t from -1 to -e^(-2 Delta), by adding up its line element: dX = c cosh phi dt, dT = c sinh phi dt
2  each point moved to s1 = e^(-2 Delta) s0 with the speed kappa along the normal, nothing else
3  the second echo of the moved curve against the first echo of the unmoved one, shrunk by e^(-Delta), after one translation
prints the largest distance, and the size of the motion itself as the scale.  phi comes from its own differential equation in t, not from the center
file's scaling.  Exit 1 above --tol (1e-9).   --dw changes omega by that part and must fail."""
import sys

import numpy as np

from center import Center

kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--")); C = Center(sys.argv[1], dw=float(kw.get("dw", 0))); tol = float(kw.get("tol", 1e-9))
D = 2 * np.pi / C.w; lam = np.exp(-D); u0 = 0.35 * C.rho * lam**4; s0 = u0 / 2                      # u = 2 s/t^2 is at most 0.35 rho
xg, wg = np.polynomial.legendre.leggauss(16); n = 120; tau = np.linspace(0, 2 * D, 2 * n + 1); h = tau[1] - tau[0]
tq = (tau[:-1, None] + h * (xg + 1) / 2); ue = lambda ta, sg: 2 * sg * np.exp(2 * ta); th = lambda ta: C.w * ta
F = C.at(C.phi, th(tq), ue(tq, s0)); c = C.at(C.c, th(tq), ue(tq, s0)); dt = np.exp(-tq) * h / 2 * wg             # dt = e^-tau d tau
X = np.concatenate([[0], np.cumsum((c * np.cosh(F) * dt).sum(1))]); T = np.concatenate([[0], np.cumsum((c * np.sinh(F) * dt).sum(1))])
s1 = s0 * lam**2; X1, T1 = X.copy(), T.copy(); m = 24; ls = np.linspace(np.log(s1), np.log(s0), m + 1); hs = ls[1] - ls[0]
for i in range(m):                                                                                 # the motion, backward from s0 to s1
    for x, w in zip(xg, wg):
        sg = np.exp(ls[i] + hs * (x + 1) / 2); f = C.at(C.phi, th(tau), ue(tau, sg)); k = C.at(C.Y, th(tau), ue(tau, sg)) / np.sqrt(2) * np.exp(tau)
        X1 -= k * np.sinh(f) * sg * hs / 2 * w; T1 -= k * np.cosh(f) * sg * hs / 2 * w
a, b = slice(0, n + 1), slice(n, 2 * n + 1); eX, eT = X1[b] - lam * X[a], T1[b] - lam * T[a]
miss = max(np.ptp(eX), np.ptp(eT)) / lam; move = max(np.ptp(X1 - X), np.ptp(T1 - T)) / lam; ok = miss < tol
print(f"{sys.argv[1].split('/')[-1]}: Delta {D:.12f}  largest rapidity {np.abs(C.phi[0]).max():.6f}  mismatch {miss:.2e} of a curve of length {X[n]:.3f}, motion {move:.2e}  {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
