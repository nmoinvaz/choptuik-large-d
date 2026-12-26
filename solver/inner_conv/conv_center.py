#!/usr/bin/env python3
"""conv_center.py: a state of conv_v.py at D = infinity (series in v = u/(u + a)) as a starting center of nk_point.py (series in u, scaled by rho^j) (#361).

    conv_center.py STATE.npz OUT.json --rho=1/45 [--J=130] [--mutate=sign]
    conv_center.py check [--mutate=sign]

u = a v/(1 - v), so the coefficient of u^j in v^k is C(j-1, k-1) (-1)^(j-k) a^-j; the sums are exact (mpmath, 60 digits), the state is float64.
nk_point.py then solves the system in u (--centre=1), so this is only its start. check: a random series in v and its image in u must have the same value
at a point inside both radii; --mutate=sign drops the alternating sign, and the check must fail (exit 1). Uses numpy and mpmath."""
import json
import sys
from fractions import Fraction
from math import comb

import mpmath as mp
import numpy as np

kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))


def to_u(f, a, rho, J):
    """f[k] the coefficients in v^k of one harmonic; the coefficients in u^j times rho^j, j <= J"""
    out = [mp.mpc(f[0])]; x = mp.mpf(rho) / mp.mpf(a); sg = 1 if kw.get("mutate") == "sign" else -1
    for j in range(1, J + 1):
        out.append(x ** j * mp.fsum(mp.mpc(f[k]) * (comb(j - 1, k - 1) * sg ** (j - k)) for k in range(1, min(j, len(f) - 1) + 1)))
    return out


def check():
    rng = np.random.default_rng(1); f = [complex(a, b) for a, b in rng.normal(size=(12, 2))]; a, rho = 0.05, mp.mpf(1) / 45
    g = to_u(f, a, rho, 200); u = mp.mpf("0.004"); v = u / (u + a)
    want = mp.fsum(mp.mpc(c) * v ** k for k, c in enumerate(f)); got = mp.fsum(c * (u / rho) ** j for j, c in enumerate(g))
    d = float(abs(got - want) / abs(want)); ok = d < 1e-30
    print("ok  " if ok else "FAIL", f"series in u against series in v at u = 0.004: relative difference {d:.1e} (limit 1e-30)"); return 0 if ok else 1


def main():
    mp.mp.dps = 60
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "check": return check()
    z = np.load(a[0]); M, J0, A, e, x = int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"]), z["x"]
    if e != 0: sys.exit("the state must be at D = infinity")
    K = (M + 1) // 2; n = 4 * K * (J0 + 1); assert len(x) == n + 1                    # the layout of conv_v.ConvV.pack
    half = x[:n].reshape(2, J0 + 1, K, 2); Y = half[0, ..., 0] + 1j * half[0, ..., 1]; w = float(x[n])
    rho = Fraction(kw.get("rho", "1/45")); r = mp.mpf(rho.numerator) / rho.denominator; J = int(kw.get("J", 130)); rows = []
    cols = [to_u(list(Y[:, i]), A, r, J) for i in range(K)]
    for j in range(J + 1):
        for i in range(-K, K):
            c = cols[i][j] if i >= 0 else mp.conj(cols[-i - 1][j]); re, im = float(c.real), float(c.imag)
            if abs(complex(re, im)) > 1e-40: rows.append([j, 2 * i + 1, re, im, float(c.real - re), float(c.imag - im)])
    json.dump(dict(rho=str(rho), D="inf", omega=repr(w), Eh=[], Y=rows), open(a[1], "w"))
    big = [max(abs(c[j]) for c in cols) for j in range(J + 1)]
    print(f"Delta {2 * np.pi / w:.15f}  |Y_(0,1)| {float(abs(cols[0][0])):.12f}  rho {rho}  largest |Y_j| rho^j: " + " ".join(f"{j}:{float(big[j]):.1e}" for j in range(0, J + 1, 10)))
    return 0


if __name__ == "__main__": sys.exit(main())
