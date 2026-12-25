#!/usr/bin/env python3
"""Referee's numbers for the two forms in paper/physics: the least q of B_tau = (n-1+q) B - (n-1), q = (1 - c/x) p^2 + (1 + c/x) m^2, on the
critical solution inside the light cone, from the referee's own solver (paper_review_math_num.py). Double precision, no bounds.

  python3 paper_review_phys_q.py CENTER.json [--Ds=200,150,120,100,90,82,74] [--mutate=time]
That solver has the proper time at the center, this paper the time with c = 1 at the light cone r = x_l(theta) |t|, omega x_l' = x_l - c. In its variables
  p^2 + m^2 = u P,  p^2 - m^2 = u x Y Z / n,  c/x -> (c/x) (x_l/c_l),  so  q = u (P - (x_l/c_l) c Y Z / n),  u = x_l^2 s^2 / n, 0 < s <= 1.
Checks: the period against the stored one; q from 1/b by the equation itself (derivative of B along s = constant) against this formula.
Control: time (x_l/c_l left out), exit 1 by the second check."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "paper_review_math_num.py")).read(); env = {"__name__": "part"}
keep = sys.argv; sys.argv = ["x"]; exec(src[: src.index("\nrho = 41 / 1024")], env); sys.argv = keep
opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", "")
known = {200: 1.695088752462, 100: 1.745026484433, 74: 1.779441}; bad = 0
S = env["Sys"](44, 19, 40, 41 / 1024, 0.0); Y, w = env["load"](keep[1], S); F, d = S.newton(Y, w); T = S; N = 256; th = 2 * np.pi * np.arange(N) / N
X = np.exp(1j * th[:, None] * S.mu); pw = lambda u: u[:, None] ** np.arange(S.J + 1)[None]
at = lambda A, u: np.einsum("kj,jm,km->k", pw(u / S.rho), A * S.rho ** 0, X).real                    # coefficients are scaled by rho^j
diff = lambda f: np.fft.ifft(1j * np.fft.fftfreq(N, 1 / N) * np.fft.fft(f)).real
for D in [1000, 400] + [int(v) for v in opt.get("Ds", "200,150,120,100,90,82,74").split(",")]:
    F, T, d = env["movesto"](F, T, 1 / (D - 2)); w = F["w"]; n = D - 2; Del = 2 * np.pi / w; xl = np.ones(N)
    for _ in range(400):                                                                             # the periodic ray: relax omega x' = x - c backward
        cl = at(F["c"], xl ** 2 / n); fr = 1j * w * np.fft.fftfreq(N, 1 / N); new = np.fft.ifft(np.fft.fft(-cl) / (fr - 1)).real; step = abs(new - xl).max(); xl = new
        if step < 1e-14: break
    cl = at(F["c"], xl ** 2 / n); k = np.ones(N) if mut == "time" else xl / cl; lo, hi, miss = 9e9, -9e9, 0
    for s in np.linspace(0.02, 1, 50):
        u = (s * xl) ** 2 / n; P, c, y, z, E = (at(F[v], u) for v in ("P", "c", "Y", "Z", "E")); q = u * (P - k * c * y * z / n); B = 1 / (1 + u * E / (n - 1))
        # tau of this paper: d tau / d tau_center = c_l/x_l; theta = omega tau_center
        q2 = (w * diff(B) * xl / cl + n - 1) / B - (n - 1); miss = max(miss, abs(q - q2).max()); lo, hi = min(lo, q.min()), max(hi, q.max())
    ok = miss < 1e-6 * hi * n and (D not in known or abs(Del - known[D]) < 1e-6); bad += not ok
    print(("ok    " if ok else "FAIL  ") + f"D {D}: Delta {Del:.9f} (step {d:.0e}), x_l {xl.min():.4f} to {xl.max():.4f}, min q {lo:.3e}, max q {hi:.4f}, two ways differ by {miss:.1e}; n - 1 + min q = {n - 1 + lo:.6f}", flush=True)
A = lambda n: np.linalg.eigvals(np.array([[1 - n / 2, -n / 2], [-n / 2, 1 - n / 2]])); print("exponents of (p, m) at the center, a = c = 1: " + ", ".join(f"n {n}: {np.sort(A(n).real)}" for n in (2, 72, 98)))
print(f"{bad} failures"); sys.exit(1 if bad else 0)
