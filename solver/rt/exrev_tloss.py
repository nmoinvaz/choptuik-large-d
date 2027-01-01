"""Size of the derivative that a change of T costs in the shooting map: the norm of f -> d/ds ((1 - s) f) from the weight eta to a weight
eta' < eta, where a function has the norm sum |c_n| cosh(n eta) of its Chebyshev coefficients in (s - 2/5) / (13/20).

    python3 exrev_tloss.py [--n 700] [--mutate=NAME]      NAME: sign (the matrix of d/ds ((1 + s) f)); exits 1 when the check fails

The norm is the largest column sum of the matrix of the operator on the T_m, weighted by cosh(m eta') / cosh(n eta). The check takes the
worst column n*, forms the same operator on T_n* by a complex step (Im f(s + i 1e-30) / 1e-30, independent of the matrix), interpolates
it on Chebyshev points and compares its weighted coefficient sum with the matrix's. Float64, an estimate and not a bound.
"""
import argparse
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

SC, H = 0.4, 0.65


def op_matrix(N, sign):
    M = np.zeros((N, N))
    for n in range(N):
        e = np.zeros(n + 1)
        e[n] = 1.0
        f = C.chebmul([1 - SC, -H] if sign > 0 else [1 + SC, H], e)
        d = C.chebder(f, scl=1 / H)
        M[: len(d), n] = d[:N]
    return M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=700)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    N = a.n
    M = op_matrix(N, -1 if a.mutate == "sign" else 1)
    m = np.arange(N)
    bad = False
    print("eta    eta'   worst n   norm of d/ds((1-s) .)   norm * (eta - eta')")
    for eta, etap in ((0.22, 0.215), (0.22, 0.21), (0.22, 0.20), (0.22, 0.18)):
        w_out, w_in = np.cosh(etap * m), np.cosh(eta * m)
        col = (np.abs(M) * w_out[:, None]).sum(axis=0) / w_in
        ns = int(col[: N - 2].argmax())
        print(f"{eta:.3f}  {etap:.3f}  {ns:5d}  {col[ns]:14.1f}  {col[ns] * (eta - etap):12.3f}")
        K = 2 * ns + 40
        x = np.cos(np.pi * (np.arange(K) + 0.5) / K)
        s = SC + H * x
        f = C.chebval(x + 1j * 1e-30 / H, np.eye(ns + 1)[ns])
        g = ((1 - (s + 1j * 1e-30)) * C.chebval((s + 1j * 1e-30 - SC) / H, np.eye(ns + 1)[ns])).imag / 1e-30
        cg = C.chebfit(x, g, ns + 1)
        ref = np.abs(cg * np.cosh(etap * np.arange(len(cg)))).sum() / np.cosh(eta * ns)
        if abs(ref - col[ns]) > 1e-6 * col[ns]:
            print(f"   complex-step route gives {ref:.3f}, matrix {col[ns]:.3f}")
            bad = True
    print(f"mutate={a.mutate}  {'FAIL' if bad else 'PASS'}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
