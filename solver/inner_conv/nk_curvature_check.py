#!/usr/bin/env python3
"""nk_curvature_check.py: the second-derivative bound of nk_point.py (`Point.curvature`, proof/A_all.md) against the map itself.

    nk_curvature_check.py STATE.npz [--rho=41/1024] [--seed=1] [--mutate=slope|C_low]
STATE: a conv.py state at a finite D (u_13_90_200.npz of raw folder I89-low-dh370, states/). K = A(cZ) is formed by
low_symbol.py's fields, which share no code with nk_point.py, in float64. Checks, exit 1 when one fails:
  1. S(t) = k(t) G(t) of `grow` has the slope that `slope` gives at t = 0, to 1e-4;
  2. C is at least S''(0), extrapolated from differences of S, and at most 1.2 times it;
  3. C is at least |D^2 K(h, k)| by differences of K, for unit coefficients, omega and random h, k;
  4. C is at most half of Cauchy's 4 S(t)/t^2.
--mutate=slope doubles `slope`, --mutate=C_low divides C by 100: each must exit 1."""
import sys
from fractions import Fraction
from types import SimpleNamespace

import numpy as np

opt = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); state = [v for v in sys.argv[1:] if not v.startswith("--")][0]
import nk_point as nk
from low_symbol import Basis, load_u, phi

r = float(Fraction(opt.get("rho", "41/1024"))); Y, _, w, e, s = load_u(state, r); norm = lambda F: float(np.abs(F).sum())
base = lambda dw=0.0: Basis(e, w + dw, Y.shape[0], s.L, r=r)
b = base(); K0, (E, c, Z, P) = phi(b, Y); G = b.mul(c, Z); n = dict(Y=norm(Y), c=norm(c), Z=norm(Z), G=norm(G), E=norm(E), P=norm(P), W=norm(b.mul(c, Y)), Y1=0.0, Z1=0.0, R1=0.0)
S = lambda t: nk.grow(n, r, e, y1=t, k=1 / (1 - t / w))["G"] / (1 - t / w); C, at = nk.Point.curvature(SimpleNamespace(rf=r), 0.0, 1.0, n, w, e); ok = True


def say(good, text):
    global ok
    ok &= bool(good); print("ok  " if good else "FAIL", text)


t = 1e-3; s1 = nk.slope(n, r, e, w) * (2 if nk.mutate == "slope" else 1); d1 = (4 * (S(t) - S(0.0)) - (S(2 * t) - S(0.0))) / (2 * t); say(abs(d1 / s1 - 1) < 1e-4, f"slope of the majorant {s1:.6e}, by differences {d1:.6e}")
D2 = lambda t: (S(2 * t) - 2 * S(t) + S(0.0)) / t ** 2; d2 = 2 * D2(0.005) - D2(0.01); say(d2 <= C <= 1.2 * d2, f"C {C:.4e} (t {at:.3f}) against S''(0) {d2:.4e}, {C / d2:.4f} times")
rng = np.random.default_rng(int(opt.get("seed", 1))); L = s.L


def unit(q, nu): h = b.z(); h[q, L + nu] = 1; return h, 0.0


def rand():
    h = np.zeros_like(Y); q = int(rng.integers(0, 12)); m = 2 * rng.integers(-6, 6, 4) + 1; h[q, L + m] = rng.normal(size=4) + 1j * rng.normal(size=4); a = float(rng.uniform(0, 1)); return h * a / norm(h), 1 - a


def second(h, k, ep=1e-3):
    F = lambda i, j: phi(base(ep * (i * h[1] + j * k[1])), Y + ep * (i * h[0] + j * k[0]))[0]
    return norm(F(1, 1) - F(1, -1) - F(-1, 1) + F(-1, -1)) / (4 * ep * ep)


om = (b.z(), 1.0); pairs = [(unit(0, 1), unit(0, 1)), (unit(0, 1), unit(0, -1)), (unit(0, 1), om), (om, om), (unit(1, 1), unit(0, 3)), (unit(0, 3), unit(0, 3))] + [(rand(), rand()) for _ in range(6)]
got = [second(*p) for p in pairs]; say(max(got) <= C, f"largest |D^2 K(h, k)| of {len(got)} pairs {max(got):.4e}, C is {C / max(got):.1f} times it")
old = min(4 * S(x) / x ** 2 for x in np.geomspace(0.02, 2.5, 50) if nk.grow(n, r, e, y1=x, k=1 / (1 - x / w))); say(C <= old / 2, f"Cauchy's estimate {old:.4e}, {old / C:.1f} times C")
print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
