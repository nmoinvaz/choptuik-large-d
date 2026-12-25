#!/usr/bin/env python3
"""ninth_lift.py STATE.npz M:J OUT.npz [--it=6]: a state lifted to more harmonics, the new harmonics solved first with the old ones held (#1326).

Padded with zeros the new harmonics leave |R| of order 10 for solutions 8 and 9, and the reduction of weak2.py wanders from there. Newton on the new harmonics' rows
and unknowns alone is well conditioned and does not move the weak directions. The full solve follows with conv_fast.py weak2 solve."""
import sys

import numpy as np
import scipy.linalg as sl

from conv_fast import ConvF


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
    z = np.load(a[0]); t = ConvF(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); M, J = (int(v) for v in a[1].split(":")); s = ConvF(M, J, t.a, t.e); x = s.lift(t, z["x"])
    k, j, part, i = np.meshgrid(np.arange(t.K, s.K), np.arange(J + 1), np.arange(2), np.arange(2), indexing="ij"); idx = np.sort((2 * ((part * (J + 1) + j) * s.K + k) + i).ravel())
    R, Jm = s.res(x, True); lu = sl.lu_factor(Jm[np.ix_(idx, idx)]); n = np.linalg.norm(R[idx]); print(f"padded: |R| {np.linalg.norm(R):.2e}, in the new rows {n:.2e}", flush=True)
    for it in range(int(kw.get("it", 6))):
        y = x.copy(); y[idx] -= sl.lu_solve(lu, R[idx]); Ry = s.res(y); m = np.linalg.norm(Ry[idx])
        print(f"  it {it}: |R| {np.linalg.norm(Ry):.2e}, in the new rows {m:.2e}, Delta {2 * np.pi / y[s.n]:.8f}", flush=True)
        if not m < n: break
        x, R, n = y, Ry, m
    np.savez(a[2], M=M, J=J, a=s.a, e=s.e, x=x); return 0


if __name__ == "__main__": sys.exit(main())
