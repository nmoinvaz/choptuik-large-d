#!/usr/bin/env python3
"""How many radial points the fields of each solution need, read from the starting fields.

    resolution.py --flow DIR [--out polar_resolution.csv]

DIR holds the flow_period solution files sN_4_G*.txt. The fields U and v are taken on Chebyshev-Lobatto points in q,
y = B q/(1 + B - q), at several B and several slices. The number written is the first Chebyshev degree from which every
coefficient stays below 1e-3 or 1e-5 of the field's largest value, the larger of the two fields, largest over the
slices. "best" takes the best B at each slice. 1024 means not reached by degree 1024.
"""
import argparse
import csv
import os

import numpy as np
from scipy.integrate import solve_ivp

from start import polar_slices

# solution, file, slices in the half period, every how many slices are read
CASES = [(1, "s1_4_G3.txt", 32, 2), (2, "s2_4_G3.txt", 32, 2), (3, "s3_4_G3.txt", 48, 2),
         (4, "s4_4_G2.txt", 64, 3), (5, "s5_4_G3.txt", 96, 4)]
MAPS = [0.03, 0.01, 0.003, 0.001]
TAILS = [1e-3, 1e-5]
N = 1024


def needs(at_s, slope, h, S, every):
    """[slice, map, tail]: the degrees needed"""
    q = (1 - np.cos(np.pi * np.arange(N + 1) / N)) / 2
    out = []
    for k in range(0, S, every):
        s0 = k * h / S
        sol = solve_ivp(slope, (1.0, 1e-9), [0.0], args=(s0,), rtol=1e-11, atol=1e-13, dense_output=True)
        s_center = sol.sol(1e-9)[0]
        zfit = np.linspace(1e-4, 8e-4, 25) * np.exp(-s_center)

        def fields(zz):
            sg = sol.sol(np.maximum(zz, 1e-9))[0]
            f = np.empty((len(zz), 2))
            for j, z in enumerate(zz):
                _, pu, pr = at_s(s0 + sg[j], z * np.exp(sg[j]))
                scale = np.sqrt(2.0) * np.exp(sg[j])
                f[j] = scale * pu, scale * pr / z if z > 0 else 0.0
            return f, zz * np.exp(sg) < 1e-4

        center = np.polyfit((zfit / zfit[-1])**2, fields(zfit)[0][:, 1], 3)
        row = []
        for B in MAPS:
            y = B * q / (1 + B - q)
            y[-1] = 1
            f, near = fields(np.sqrt(y))
            f[near, 1] = np.polyval(center, y[near] / zfit[-1]**2)
            res = []
            for c in (0, 1):
                even = np.concatenate([f[:, c], f[-2:0:-1, c]])
                co = np.abs(np.fft.rfft(even).real / N) / np.abs(f[:, c]).max()
                tail = np.maximum.accumulate(co[::-1])[::-1]
                res.append([int(np.argmax(tail < t)) if (tail < t).any() else N for t in TAILS])
            row.append(np.max(res, axis=0))
        out.append(row)
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flow", required=True)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "polar_resolution.csv"))
    a = ap.parse_args()
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "map", "points_1e-3", "points_1e-5"])
        for number, name, S, every in CASES:
            h, at_s, slope = polar_slices(os.path.join(a.flow, name), 32)
            n = needs(at_s, slope, h, S, every)
            for i, B in enumerate(MAPS):
                w.writerow([number, "%g" % B] + [int(v) for v in n[:, i].max(axis=0)])
            w.writerow([number, "best"] + [int(v) for v in n.min(axis=1).max(axis=0)])
            f.flush()
            print("solution %d: best map per slice %s" % (number, n.min(axis=1).max(axis=0)), flush=True)


if __name__ == "__main__":
    main()
