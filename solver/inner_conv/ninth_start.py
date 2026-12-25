#!/usr/bin/env python3
"""ninth_start.py OUT.npz N STATE... [--law=1/(n+1)] [--W=10:4,0.1:4,...] [--start=STATE.npz] [--free=60] [--it3=5]: a start for solution N from others and its solve (#1326).

STATE: K=FILE, the states of the solutions K at one D, map parameter a and size. Their blend in the law, or --start, is taken by Levenberg-Marquardt with the blend's
first four center harmonics and omega held, with falling weight (as scripts/lmrow.py of the raw folder I1326-series-win2, by the normal equations), then free, then by
weak2.py's reduction on k directions, all with conv_fast.py's Jacobian. Each stage writes OUT. Exit 0 when the last |R| is below 1e-12."""
import sys
import time

import numpy as np
import scipy.linalg as sl

import weak2
from conv_fast import ConvF

LAWS = {"n": lambda k: k, "1/(n+1)": lambda k: 1 / (k + 1), "1/(n+2)": lambda k: 1 / (k + 2), "sqrt": lambda k: k ** 0.5}
T0 = time.time()


def line(s, tag, x, near):
    h = s.report(x); Y = s.unpack(x)[0][0, s.o[s.p]]
    print(f"   {tag}: |R| {np.linalg.norm(s.res(x)):.1e}  Delta {h['Delta']:.8f}  A {abs(Y[0]):.5f}  h3/A {abs(Y[1] / Y[0]):.4f}  tails {h['tail_j']:.0e} {h['tail_mu']:.0e}  "
          f"nearest given in center {near(x):.1e}  {time.time() - T0:.0f} s", flush=True)


def lm(s, z, B, d, W, its, keep, tag, near):
    """Levenberg-Marquardt, column scaled, on the equations and W (B z - d); ends below |R| 1e-13 or after two steps that cut the miss by less than 1%"""
    miss = lambda y, r: np.concatenate([r, W * (B @ y - d)]); R, Jm = s.res(z, True); F = np.linalg.norm(miss(z, R)); mu = 1e-3; slow = 0
    for it in range(its):
        H = np.concatenate([Jm, W * B]) if len(B) else Jm; D = np.linalg.norm(H, axis=0); D = np.maximum(D, 1e-8 * D.max()); H = H / D; G0 = H.T @ H; b = H.T @ miss(z, R)
        while True:
            M = G0.copy(); M[np.diag_indices_from(M)] += mu * mu; dz = -sl.cho_solve(sl.cho_factor(M, overwrite_a=True), b) / D; G = np.linalg.norm(miss(z + dz, s.res(z + dz)))
            if G < F or mu > 1e3: break
            mu *= 8
        if not G < F: break
        slow = slow + 1 if G > 0.99 * F else 0; z = z + dz; F = G; mu = max(mu / 4, 1e-7); keep(z); R, Jm = s.res(z, True); line(s, f"{tag} W {W:g} it {it}", z, near)
        if np.linalg.norm(R) < 1e-13 or slow >= 2: break
    return z


def main():
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); a = [v for v in sys.argv[1:] if not v.startswith("--")]
    out, n = a[0], int(a[1]); states = {}
    for spec in a[2:]:
        k, p = spec.split("=", 1); f = np.load(p); s = ConvF(int(f["M"]), int(f["J"]), float(f["a"]), float(f["e"])); states[int(k)] = f["x"]
    var = LAWS[kw.get("law", "1/(n+1)")]; ks = sorted(states)
    z = sum(np.prod([(var(n) - var(i)) / (var(k) - var(i)) for i in ks if i != k]) * states[k] for k in ks)
    center = lambda x: s.unpack(x)[0][0, s.o[s.p]]; near = lambda x: min(np.linalg.norm(center(x) - center(t)) for t in states.values())
    keep = lambda x: np.savez(out, M=s.M, J=s.J, a=s.a, e=s.e, x=x)
    idx = list(range(8)) + [len(z) - 1]; B = np.zeros((len(idx), len(z)))
    for i, j in enumerate(idx): B[i, j] = 100.0 if j == len(z) - 1 else 1.0
    d = B @ z; line(s, "blend", z, near)
    if "start" in kw: z = np.load(kw["start"])["x"]; line(s, "start", z, near)
    for W, its in ((float(p), int(k)) for p, k in (c.split(":") for c in kw.get("W", "10:4,0.1:4,0.01:6,0.001:6").split(",") if c)):
        z = lm(s, z, B, d, W, its, keep, "held", near)
    z = lm(s, z, np.zeros((0, len(z))), d[:0], 0.0, int(kw.get("free", 60)), keep, "free", near)
    say = lambda t, x=None: (print("   ", t, flush=True), x is None or line(s, "weak", x, near))
    if int(kw.get("it3", 5)): z = weak2.solve(s, z, k=3, it=int(kw.get("it3", 5)), say=say, keep=keep)[0]      # to the plane of the two weakest first: the third is in the way of a blend
    x, g = weak2.solve(s, z, say=say, keep=keep); keep(x); line(s, "end", x, near)
    return 0 if np.linalg.norm(s.res(x)) < 1e-12 else 1


if __name__ == "__main__":
    weak2.ConvV = ConvF
    sys.exit(main())
