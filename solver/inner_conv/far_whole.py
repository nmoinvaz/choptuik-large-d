#!/usr/bin/env python3
"""far_whole.py: nk_forecast.py's bounds with the far matrices saved, and the float64 defect of the box with the far parametrix of far_inverse.py (#89).
*numerical evidence*, nothing here is a bound; the rigorous machinery of nk_point.py is untouched.

    far_whole.py save STATE D J M --vout=FILE.npz [nk_forecast.py's options]    runs nk_forecast.py and saves V, X and the row and column labels
    far_whole.py table --csv=FILE.csv LABEL=LOG ...                              one row per nk_forecast.py log: its result line, and the wide(M2) lines
    far_whole.py sv FILE.npz [--mutate=pin]                                       the largest singular values of X' of a saved run and the true float64 residual of X' V
"""
import sys
import numpy as np

import nk_forecast
import nk_point as K


def save_run():
    out = K.kw["vout"]; orig = K.Point.bounds

    def bounds(s, *a, **k):
        o = orig(s, *a, **k); mt = s.mt; jj, mc = mt.cols
        np.savez(out, V=mt.V, X=s.X, inside=s.inside, jr=mt.jr, mr=mt.mr, jj=jj, mc=mc, z=o["z"], zw=o["zw"], high=o["high"], wide=o["wide"], err=o["err"], XA=o["XA"],
                 J=s.J, M=s.M, M2=s.M2, N1=s.N1, Lm=s.Lm, rho=s.rf, e=mt.e0, w=mt.w0, n=s.n)
        return o
    K.Point.bounds = bounds; return nk_forecast.main()


def table(csv_out, items):
    import re
    with open(csv_out, "w") as h:
        h.write("label,rho,J,M,M2,Xn,XA,Op,R,err,block,next,high,wide_M2,wide_91,wide_121,wide_141,time_s\n")
        for it in items:
            lab, log = it.split("=", 1); s = open(log).read()
            m = re.search(r"\[\s*(\d+) s\] J (\d+) M (\d+) M2 (\d+) rho ([\d.]+): \|X'\| (\S+) \|X'A\| (\S+) Op (\S+); R (\S+); err (\S+); block (\S+); next (\S+) \(cuts \S+\); high (\S+); wide\(M2 \d+\) (\S+);", s)
            w = {k: re.search(r"M2 %d: wide = (\S+)" % k, s).group(1) for k in (91, 121, 141)}
            h.write(",".join([lab, m.group(5), m.group(2), m.group(3), m.group(4)] + [m.group(i) for i in (6, 7, 8, 9, 10, 11, 12, 13, 14)] + [w[91], w[121], w[141], m.group(1)]) + "\n")


def sv(f, mut=None):
    z = np.load(f); X = z["X"]; V = z["V"]; inside, jr, mr, jj, mc = z["inside"], z["jr"], z["mr"], z["jj"], z["mc"]; J, M, n = int(z["J"]), int(z["M"]), int(z["n"])
    s = np.linalg.svd(X, compute_uv=False); inb = (jr <= J) & (abs(mr) <= M); mo = np.arange(-M, M + 1)[::2] if M % 2 else np.arange(-M + 1, M, 2); nm = len(mo)
    half = {(j, m): j * nm + i for j in range(J + 1) for i, m in enumerate(mo)}
    Vin = -V[inb]; idx = np.array([half[(int(a), int(b))] for a, b in zip(jj[inside], mc[inside])]); ci = np.nonzero(inside)[0]; Vin[idx, ci] += 1
    H = X[:, :n] @ Vin; H[idx, ci] -= 1; om = np.nonzero((jj == 0) & (mc == 1))[0]
    if mut != "pin": H[:, om] += X[:, n:n + 1]
    cs = np.abs(H).sum(0)[:-1][inside]
    print(f"{f}: largest singular values of X' {s[0]:.3e} {s[1]:.3e} {s[2]:.3e}; residual |X'V - 1| of the inside columns: max {cs.max():.3e}, median {np.median(cs):.3e}")
    return cs.max()


if __name__ == "__main__":
    a0 = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a0 and a0[0] == "table":
        table(next(v[6:] for v in sys.argv if v.startswith("--csv=")), a0[1:]); sys.exit(0)
    if a0 and a0[0] == "sv":
        mut = next((v[9:] for v in sys.argv if v.startswith("--mutate=")), None); sys.exit(0 if sv(a0[1], mut) < 1e-3 else 1)
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a and a[0] == "save":
        sys.argv = [sys.argv[0]] + sys.argv[2:]; sys.exit(save_run())
    print(__doc__); sys.exit(2)
