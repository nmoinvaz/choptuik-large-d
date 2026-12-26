#!/usr/bin/env python3
"""det_noise.py CENTER.json J M --z=a+bj,... --tj=t,...|balance [--balance=1] [--schur=1]: the rounding in log det(z - L) on the float64 block of
mode_second.py (--direct), which decides where a winding count can be made (#361).  The radial scaling is a similarity, so the exact determinant does not
depend on it; each value is compared with the same scaling times 1.002, and the printed number is the difference of the two logarithms.  --schur=1 eliminates k
first; --balance=1 with --tj=balance uses Osborne's diagonal similarity in place of the radial one.  A measurement: no verdict."""
import json
import sys
import time

import numpy as np
import scipy.linalg as sl

import mode_dd as D
import mode_hlu as H
import mode_second as S

args = [a for a in sys.argv[1:] if not a.startswith("--")]
kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
J, M = int(args[1]), int(args[2])
C = D.Center(args[0], "")
om = float(C.om)
Y = np.zeros((S.JF + 1, 2 * S.MF + 1), complex)
for r in json.load(open(args[0]))["Y"]:
    if r[0] <= S.JF and abs(r[1]) <= S.MF:
        Y[r[0], S.MF + r[1]] = complex(r[2], r[3])
S.kw["direct"] = "1"
t = time.time()
F = S.fields(float(C.rho), om, Y)
L, jr, mu = S.hill(S.lam_nu(F, J, 2 * M + 4), om, J, M)
N, n = len(jr), M + 1
d2 = -np.diag(L[N:, N:]).copy()
A, C_, Q = L[:N, :N].copy(), L[:N, N:].copy(), L[N:, :N].copy()
del L
print(f"block ({J}, {M}) in {time.time() - t:.0f} s: N = {N}", flush=True)


def logdet(tj, z):
    r = tj ** jr.astype(float)
    f = r[None, :] / r[:, None]
    return H.Structured((A * f, C_ * f, Q * f, d2, d2), n).lu(z).logdet()


zs = [complex(v) for v in kw["z"].split(",")]
def balance(sweeps=12):
    """Osborne's diagonal similarity of the whole block [[A, C], [Q, -d2]]: every row and column of the off-diagonal part to equal norms"""
    a, c, q = np.abs(A) ** 2, np.abs(C_) ** 2, np.abs(Q) ** 2
    np.fill_diagonal(a, 0)
    dh, dk = np.ones(N), np.ones(N)
    for _ in range(sweeps):
        row = dh ** 2 * (a @ dh ** -2 + c @ dk ** -2); col = dh ** -2 * (dh ** 2 @ a + dk ** 2 @ q)
        dh *= (col / row) ** 0.25
        row = dk ** 2 * (q @ dh ** -2); col = dk ** -2 * (dh ** 2 @ c)
        dk *= np.where(row > 0, (col / np.where(row > 0, row, 1)) ** 0.25, 1)
    return dh, dk


bal = balance() if "balance" in kw else None


def values(tj):
    if tj == "balance":
        dh, dk = bal
        dh, dk = dh * pert, dk * pert
        a, c, q = A * (dh[:, None] / dh[None, :]), C_ * (dh[:, None] / dk[None, :]), Q * (dk[:, None] / dh[None, :])
    else:
        r = tj ** jr.astype(float)
        f = r[None, :] / r[:, None]
        a, c, q = A * f, C_ * f, Q * f
    if "schur" in kw:                                              # eliminate k first: det(z - A - C (z + d2)^-1 Q) on h alone
        out = []
        for z in zs:
            m = -a - (c * (1 / (d2 + z))[None, :]) @ q
            m[np.diag_indices_from(m)] += z
            lu, piv = sl.lu_factor(m, overwrite_a=True, check_finite=False)
            out.append(np.sum(np.log(np.diag(lu))) + 1j * np.pi * int(np.sum(piv != np.arange(len(piv)))) + np.sum(np.log(z + d2)))
        return out
    st = H.Structured((a, c, q, d2, d2), n)
    del a, c, q
    return [st.lu(z).logdet() for z in zs]


for name in kw["tj"].split(","):
    out = []
    pert = 1.0
    first = values(name if name == "balance" else float(name))
    pert = 1.002 ** jr.astype(float)
    second = values(name if name == "balance" else float(name) * 1.002)
    for z, a, b in zip(zs, first, second):
        d = a - b
        out.append(f"{z.real:+.2f}{z.imag:+.2f}i: {abs(d.real) + abs(float(np.angle(np.exp(1j * d.imag)))):.1e}")
    print(f"tj {name}: " + "  ".join(out), flush=True)
