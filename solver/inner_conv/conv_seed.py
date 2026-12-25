#!/usr/bin/env python3
"""conv_seed.py: solve conv_v.py's system from the center row of a full-solver state (#361, #1326).

conv_start.py gives the first powers of the v series from Y(0, theta) and omega; the recursion's error grows like a factorial, so only the powers up to
--L are data. A Gauss-Newton solve weighs the equations against those powers (and omega), the data weight falling along --W, and the last solves use the
equations alone. The unknowns above power L are fixed by the equations only. |R| is printed before Newton and after it.

    conv_seed.py ROWS.json KEY M:J[,M:J...] [--a=0.07] [--L=3] [--prec=600] [--W=...] [--show=1] [--out=FILE.npz] [--from=STATE.npz] [--go=1]
        --from=STATE.npz: continue a state of this program (the rows file only gives D), without the seed
        --go=1: go on up the ladder from a state that did not converge (the exit is 0)
Uses python-flint; no 80-bit longdouble."""
import json
import sys
import time

import numpy as np

import conv_start as cs
from conv_v import ConvV, newton


def data(rows, key, M, J, a, L, prec):
    Du, Su, Yv, Zv, w = cs.run_state(rows, key, M, L, a, prec); return cs.float_rows(Yv), cs.float_rows(Zv), float(w.mid())


def seed(q, Y, Z, w, L, W, show=False):
    """Gauss-Newton on q's residual and on the powers up to L of the data (Y, Z in the first K columns), along the weights W"""
    K = q.K; P = np.zeros((q.J + 1, K), complex); T = [P.copy(), P.copy()]
    for t, F in zip(T, (Y, Z)): t[:L + 1, :min(K, F.shape[1])] = F[:L + 1, :K]
    one = np.zeros((q.J + 1, K), complex); one[:L + 1] = 1 + 1j; z = q.pack(*T, w); use = np.nonzero(q.pack(one, one, 0.0))[0]; use = np.append(use, q.n)
    wt = np.ones(len(use)); k = np.nonzero(q.pack(*(np.arange(q.J + 1)[:, None] * np.ones((1, K)),) * 2, 0.0))[0]
    pw = np.rint(q.pack(*(np.arange(q.J + 1)[:, None] * np.ones((1, K), complex),) * 2, 0.0)[use[:-1]]).astype(int)
    for p in range(L + 1):
        sel = np.nonzero(pw == p)[0]; wt[sel] = 1 / max(np.abs(z[use[sel]]).max(), 1e-300)
    wt[-1] = 1 / abs(w); d = z[use].copy(); x = z.copy(); x[:] = 0; x[use] = d
    for Wk in W:
        R, Jm = q.res(x, True); B = np.zeros((len(use), len(x))); B[np.arange(len(use)), use] = Wk * wt
        r = np.concatenate([R, Wk * wt * (x[use] - d)]); H = np.concatenate([Jm, B]); Qh, Rh = np.linalg.qr(H); dx = np.linalg.solve(Rh, -(Qh.T @ r)); lam = 1.0; F0 = np.linalg.norm(r)
        while lam > 1e-3 and np.linalg.norm(np.concatenate([q.res(x + lam * dx), Wk * wt * (x[use] + lam * dx[use] - d)])) > F0: lam /= 2
        x = x + lam * dx
        if show: print(f"   weight {Wk:g}: |R| {np.linalg.norm(q.res(x)):.1e}, data missed by {np.abs(wt * (x[use] - d)).max():.1e} (relative), damping {lam:.2g}, Delta {2 * np.pi / x[-1]:.8f}", flush=True)
    return x


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    rows = json.load(open(a[0])); key = a[1]; A, L, prec = float(kw.get("a", 0.07)), int(kw.get("L", 3)), int(kw.get("prec", 600)); show = "show" in kw
    W = [float(v) for v in kw.get("W", "1000,1000,100,100,10,10,1,1,0.1").split(",")]; D = float(rows[key]["D"]); x = None; t = None
    if "from" in kw: z = np.load(kw["from"]); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); x = z["x"]
    for M, J in ((int(p), int(r)) for p, r in (v.split(":") for v in a[2].split(","))):
        t0 = time.time(); q = ConvV(M, J, A, 1 / (D - 2))
        if x is None:
            Y, Z, w = data(rows, key, M, J, A, L, prec); x = seed(q, Y, Z, w, L, W, show)
        else: x = q.lift(t, x)
        r0 = np.linalg.norm(q.res(x)); x, r, st = newton(q, x, it=25, show=show); r = np.linalg.norm(q.res(x)); t = q; h = q.report(x)
        print(f"{key} M {M} J {J} a {A:.4f} L {L}: |R| {r0:.1e} -> {r:.1e}, step {st:.0e}, Delta {h['Delta']:.10f}  A {h['A']:.7f}  w/w_inf {h['w']:.6f}  "
              f"radius {h['radius']:.3f} tails {h['tail_j']:.0e} {h['tail_mu']:.0e}  {time.time() - t0:.0f} s", flush=True)
        if "out" in kw: np.savez(kw["out"], M=M, J=J, a=A, e=q.e, x=x, D=D)
        if r > 1e-7 and "go" not in kw: sys.exit(1)


if __name__ == "__main__": main()
