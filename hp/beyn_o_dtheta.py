#!/usr/bin/env python3
"""#1157: is d/dtheta z a null vector of the octo-double mode matrix M(0) of the D 55 state? The 0 control's Beyn
residue x (beyn_o_zero_x.npz) is a null vector at lam* = -5e-9 but nearly orthogonal to d/dtheta z.

    python3 hp/beyn_o_dtheta.py STATE HP_DIR INST542_DIR XNPZ

Logged, Ruiz-scaled as in #542 (y = Dc^-1 v, S = Dr A Dc, the scalings of |A(1.7)|):
  sigma(v) = |S(0) y| / |y| for v = d/dtheta z and x, the product at 600 bits from the octo-double entries and the f64
      vector (so at most about 1e-16 is resolved)
  where S(0) d/dtheta z sits: its share of |S(0) y|^2 by block of rows and, in block 0 (p1), by harmonic
  1 - |cos(x, d/dtheta z)| with p1's harmonics 14..kf, and then 14..M, removed from both, in y and in the plain unknowns
"""
import os
import sys
import time

import numpy as np

state, hp, inst, xnpz = sys.argv[1:5]
os.environ["HP_DIR"] = hp
sys.path.insert(0, hp)
sys.path.insert(0, inst)
import inst542 as I  # noqa: E402
import mpmath as mp  # noqa: E402
from hpkernel.driver import load  # noqa: E402
from mode_scale import ruiz  # noqa: E402
from modecount_common import build_solver, resid  # noqa: E402

mp.mp.prec = 600
KF = 23


def log(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), *a, flush=True)


zh, zl, meta = load(state)
M = meta["M"]
s = build_solver(meta, zh, zl, M, KF, 15)
n = len(zh) - 1
log(f"state {os.path.basename(state)}: D {meta['D']}, M {M}, kf {KF}, |F| {resid(s, zh, zl):.2e}")
h, l = s.mode_matrix(zh, zl, 1.7, 0.0)
r, c = ruiz(np.asarray(h) + np.asarray(l))
Dr, Dc = np.exp2(r), np.exp2(c)
X = np.load(xnpz)
x = X["x_hi"]
d = I.dtheta(np.asarray(zh[:n]) + np.asarray(zl[:n]), M)
d0 = d[:M]
rt = np.abs(I.synth(I.harm(d0, I.PAR[0]), M) - d0).max() / np.abs(d0).max()
log(f"harm/synth round trip on p1 of d/dtheta z: {rt:.1e}")
z8 = [np.ascontiguousarray(zh), np.ascontiguousarray(zl)] + [np.zeros(len(zh))] * 6
t = time.time()
re, im = s.mode_matrix_o(z8, (0.0, 0.0), (0.0, 0.0), 0)
re = [np.asarray(q) for q in re]
log(f"S(0) in octo-double: {time.time() - t:.1f} s, max |Im| {max(np.abs(np.asarray(q)).max() for q in im):.1e}")


def prod(v):
    """A(0) v at 600 bits, rounded to f64"""
    out = np.empty(n)
    for i in range(n):
        js = np.flatnonzero(re[0][i])
        out[i] = float(mp.fsum(mp.fsum(mp.mpf(float(q[i, j])) for q in re) * mp.mpf(float(v[j])) for j in js))
    return out


Av = {}
for name, v in (("d/dtheta z", d), ("x", x)):
    Av[name] = prod(v)
    sig = np.linalg.norm(Dr * Av[name]) / np.linalg.norm(v / Dc)
    ms = I.measures((v / Dc).astype(complex), M, KF)
    log(f"{name}: sigma at lam 0, Ruiz-scaled, {sig:.3e}; m1 {ms['m1']:.3e}, m2 {ms['m2']:.3e}, k* {ms['kstar']}")

R = (Dr * Av["d/dtheta z"]) ** 2
tot = R.sum()
share = [R[b * M:(b + 1) * M].sum() / tot for b in range(I.NB)]
top = sorted(range(I.NB), key=lambda b: -share[b])[:5]
log("S(0) d/dtheta z by block of rows: " + ", ".join(f"block {b} {share[b]:.3e}" for b in top))
cr = I.harm((Dr * Av["d/dtheta z"])[:M], I.PAR[0])
E = I.wts(M) * np.abs(cr) ** 2
E /= E.sum()
log("  in block 0 by harmonic: " + ", ".join(f"k {k} {E[k]:.3e}" for k in np.argsort(-E)[:8]))


def strip(v, k0, k1):
    w = v.copy()
    cc = I.harm(w[:M], I.PAR[0])
    cc[k0:k1 + 1] = 0
    w[:M] = I.synth(cc, M)
    return w


def cosdev(a, b):
    return 1 - abs(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b))


for k0, k1 in ((14, KF), (14, M)):
    for coords, f in (("Ruiz-scaled", lambda v: v / Dc), ("plain", lambda v: v)):
        xs, ds = strip(f(x), k0, k1), strip(f(d), k0, k1)
        log(f"p1 harmonics {k0}..{k1} removed, {coords}: 1 - |cos(x, d/dtheta z)| {cosdev(xs, ds):.3e}, the share of "
            f"|x|^2 removed {1 - (xs @ xs) / (f(x) @ f(x)):.3e}")
log(f"no harmonics removed: Ruiz-scaled {cosdev(x / Dc, d / Dc):.3e}, plain {cosdev(x, d):.3e}")
