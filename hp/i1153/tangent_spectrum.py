"""Where a start's error lies in centre f0's harmonics: a start written by tangent_start.py (z0 + h dz/dD, or a copy),
the state z0 it was made from and a converged state at the start's D, all at the same M. Prints, per band of k/M, the
largest |c_k| of z0, of the start's change (start - z0), of the true change (truth - z0) and of the start's error
(truth - start), and the error over the true change. A band whose error exceeds its true change is one the start makes
worse than the copy. Reads npz files only; no hpkernel.

    python3 hp/i1153/tangent_spectrum.py STATE.npz START.npz TRUTH.npz [--mutate=copy]

It exits 1 unless the start's error is below the true change in the lowest band (k/M <= 0.1), that is, unless the start
beats the copy there. --mutate=copy measures the copy itself (start = state), whose error equals the true change in
every band, so the check must fail.
"""
import argparse
import json
import sys

import numpy as np

BANDS = ((0, .1), (.1, .3), (.3, .5), (.5, .7), (.7, .8), (.8, .9), (.9, 1.0))


def load(p):
    z = np.load(p, allow_pickle=True)
    return z["zh"] + z["zl"], json.loads(str(z["meta"]))


def spectrum(f):
    """(k, c_k) of an antiperiodic field on the half grid: its odd harmonics"""
    M = len(f)
    c = np.fft.rfft(np.r_[f, -f]) / M
    k = np.arange(len(c))
    return k[k % 2 == 1], c[k % 2 == 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("state")
    ap.add_argument("start")
    ap.add_argument("truth")
    ap.add_argument("--mutate", choices=("copy",), default=None)
    a = ap.parse_args()
    z0, m0 = load(a.state)
    zs, ms = load(a.start)
    zt, mt = load(a.truth)
    M = int(m0["M"])
    if not (int(ms["M"]) == int(mt["M"]) == M) or float(ms["D"]) != float(mt["D"]):
        raise SystemExit(f"M {m0['M']}, {ms['M']}, {mt['M']} and the start's D {ms['D']} against the truth's {mt['D']}")
    if a.mutate == "copy":
        zs = z0
    k, Z = spectrum(z0[:M])
    _, T = spectrum(zs[:M] - z0[:M])
    _, C = spectrum(zt[:M] - z0[:M])
    E = C - T
    print(f"state D {m0['D']}, start and truth D {mt['D']}, M {M}; centre f0: max|z0| {np.abs(z0[:M]).max():.4g}, "
          f"max|start - z0| {np.abs(zs[:M] - z0[:M]).max():.4g}, max|truth - z0| {np.abs(zt[:M] - z0[:M]).max():.4g}, "
          f"max|truth - start| {np.abs(zt[:M] - zs[:M]).max():.4g}")
    print("k/M band   |z0_k|     |start_k|  |true_k|   |err_k|    err/true")
    ratios = []
    for lo, hi in BANDS:
        b = (k / M > lo) & (k / M <= hi) if lo else (k / M <= hi)
        r = np.abs(E[b]).max() / np.abs(C[b]).max()
        ratios.append(r)
        print(f"{lo:.1f}-{hi:.1f}    {np.abs(Z[b]).max():.3e}  {np.abs(T[b]).max():.3e}  {np.abs(C[b]).max():.3e}  "
              f"{np.abs(E[b]).max():.3e}  {r:8.2f}")
    print(f"Delta: start - z0 {zs[-1] - z0[-1]:+.6e}, truth - z0 {zt[-1] - z0[-1]:+.6e}, "
          f"truth - start {zt[-1] - zs[-1]:+.3e}")
    ok = ratios[0] < 1
    print("check: the lowest band's error is below its true change" if ok else "check FAILED: the lowest band's error "
          "is not below its true change")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
