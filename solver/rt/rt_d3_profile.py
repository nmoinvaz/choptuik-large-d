"""The profile of W = eps w over the states of a walk in W and eps (issue #1195, #1328): the largest |W| over t at the nodes, the
range of W at the light cone from its quadratic W^2 + 2 eps h W + c = 0, c's range there, and the physical B.

    python3 solver/rt/rt_d3_profile.py solver/rt/data/rt_d3_profile.csv STATE_W.rts [STATE_W.rts ...]

The table solver/rt/data/rt_d3_profile.csv is made from every 3rd state of the three walks of rt_d3.csv at M 96 and 128 (the M 192 states have other nodes) (the files DIR/eps<eps>.rts
that rtshoot walk writes). Columns: eps, M, Delta, mu, node1 (the first node), d3max and d4max (largest |d_3|, |d_4| at xi = 0
over t), wmax_node1 and wmax_0.2 ... wmax_0.9 (largest |W| over t at the nodes), W1_min and W1_max (W at xi = 1), c_min and c_max
(c = 4 (mu m - p_t) + (1 + eps^2) (p - m)^2 - (p + m)^2 with p = omega_2^+ and m = omega_2^- at xi = 1; p_t by the Fourier
series), Bh_mean (B = |grad R|^2 at xi = 1, mean over t) and its ratio to D - 3 = eps^2, Bmin (smallest B at the nodes) and its
ratio to eps^2, source.
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_shoot as rs


COMMON = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.9]


def row(path):
    h, z = rs.read(path, W=True)
    z = z.sum(axis=0)
    M, K, eps = h["M"], len(h["nodes"]), h["eps"]
    mu = z[-1]
    delta = 4 * np.pi * mu + 2 * np.pi * z[M:2 * M].mean()
    wk = [np.abs(z[3 * M + 7 * M * k:3 * M + 7 * M * k + M]).max() for k in range(K)]
    # the largest |W| at the first node and at the nodes 0.2 ... 0.9 every state has
    wmax = [wk[0]] + [wk[h["nodes"].index(x)] for x in COMMON]
    d3max, d4max = np.abs(z[M:2 * M]).max(), np.abs(z[2 * M:3 * M]).max()
    o = 3 * M + 7 * M * K
    p, m = z[o:o + M], z[o + M:o + 2 * M]
    k = np.fft.fftfreq(M, 1.0 / M)
    pt = np.fft.ifft(1j * k * np.fft.fft(p)).real
    s, d, hh = p + m, p - m, 2 * mu - (p + m)
    c = 4 * (mu * m - pt) + (1 + eps**2) * d * d - s * s
    w1 = -eps * hh + np.sqrt(np.maximum(eps**2 * hh**2 - c, 0))
    # B = |grad R|^2 = (mu - xi w2+)(mu - xi w2-) / (mu + xi (w - s2) / 2)^2 at the nodes, and at xi = 1 with w = W / eps
    Bn = []
    for k, x in enumerate(h["nodes"]):
        Wn, s2, d2 = (z[3 * M + 7 * M * k + i * M:3 * M + 7 * M * k + (i + 1) * M] for i in (0, 1, 2))
        Bn.append((mu - x * (s2 + d2) / 2) * (mu - x * (s2 - d2) / 2) / (mu + x * (Wn / eps - s2) / 2) ** 2)
    Bh = (mu - p) * (mu - m) / (mu + (w1 / eps - (p + m)) / 2) ** 2
    return [repr(float(eps)), M, repr(float(delta)), repr(float(mu)), h["nodes"][0], f"{d3max:.6g}", f"{d4max:.6g}"] + [f"{v:.6g}" for v in wmax] + [f"{w1.min():.6g}", f"{w1.max():.6g}", f"{c.min():.6g}", f"{c.max():.6g}", f"{Bh.mean():.6g}", f"{Bh.mean() / eps**2:.6g}", f"{np.min(Bn):.6g}", f"{np.min(Bn) / eps**2:.6g}", os.path.basename(path)], h["nodes"]


def main():
    rows, nodes = [], None
    for f in sys.argv[2:]:
        r, nodes = row(f)
        rows.append(r)
    rows.sort(key=lambda r: -float(r[0]))
    with open(sys.argv[1], "w", newline="") as o:
        wr = csv.writer(o)
        wr.writerow(["eps", "M", "Delta", "mu", "node1", "d3max", "d4max", "wmax_node1"] + [f"wmax_{x}" for x in COMMON] + ["W1_min", "W1_max", "c_min", "c_max", "Bh_mean", "Bh_over_n3", "Bmin", "Bmin_over_n3", "source"])
        wr.writerows(rows)
    print(f"{len(rows)} rows to {sys.argv[1]}")


if __name__ == "__main__":
    main()
