"""The profile of W = eps w over the states of a walk in W and eps: largest |W| over t at each node, the range of W at the light
cone from its quadratic W^2 + 2 eps h W + c = 0, and c's range there.

    python3 solver/rt/rt_d3_profile.py OUT.csv STATE_W.rts [STATE_W.rts ...]

Columns: eps, M, Delta, mu, then wmax_<x> for each node x, W1_min, W1_max (W at xi = 1), c_min, c_max (c = 4 (mu m - p_t) +
(1 + eps^2) (p - m)^2 - (p + m)^2 with p = omega_2^+ and m = omega_2^- at xi = 1; p_t by the Fourier series), source.
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_shoot as rs


def row(path):
    h, z = rs.read(path, W=True)
    z = z.sum(axis=0)
    M, K, eps = h["M"], len(h["nodes"]), h["eps"]
    mu = z[-1]
    delta = 4 * np.pi * mu + 2 * np.pi * z[M:2 * M].mean()
    wmax = [np.abs(z[3 * M + 7 * M * k:3 * M + 7 * M * k + M]).max() for k in range(K)]
    o = 3 * M + 7 * M * K
    p, m = z[o:o + M], z[o + M:o + 2 * M]
    k = np.fft.fftfreq(M, 1.0 / M)
    pt = np.fft.ifft(1j * k * np.fft.fft(p)).real
    s, d, hh = p + m, p - m, 2 * mu - (p + m)
    c = 4 * (mu * m - pt) + (1 + eps**2) * d * d - s * s
    w1 = -eps * hh + np.sqrt(np.maximum(eps**2 * hh**2 - c, 0))
    return [repr(float(eps)), M, repr(float(delta)), repr(float(mu))] + [f"{v:.6g}" for v in wmax] + [f"{w1.min():.6g}", f"{w1.max():.6g}", f"{c.min():.6g}", f"{c.max():.6g}", os.path.basename(path)], h["nodes"]


def main():
    rows, nodes = [], None
    for f in sys.argv[2:]:
        r, nodes = row(f)
        rows.append(r)
    rows.sort(key=lambda r: -float(r[0]))
    with open(sys.argv[1], "w", newline="") as o:
        wr = csv.writer(o)
        wr.writerow(["eps", "M", "Delta", "mu"] + [f"wmax_{x}" for x in nodes] + ["W1_min", "W1_max", "c_min", "c_max", "source"])
        wr.writerows(rows)
    print(f"{len(rows)} rows to {sys.argv[1]}")


if __name__ == "__main__":
    main()
