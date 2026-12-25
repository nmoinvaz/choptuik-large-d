#!/usr/bin/env python3
"""The residual of stored states on a grid of M_eval points, by harmonic (#1326), before any Newton step.

    python3 ladder_8up_resid.py STATES/resid.csv data/ladder_8up_resid.csv STATES

LIST.csv has the columns solution,state,M_eval, the state a path under STATES, the folder I1326-win2-ladder of the raw-data
repository. A state on another grid is resampled, with hmob 0, and its tail tied by its own ratios up to harmonic 23. A row
gives the largest |F|, the largest harmonic of the matching residuals up to 15, up to 31 (M = 32's last) and above it, and
where the middle one is: block 0 is the center's, the last the horizon's, rows p, m and a. Run it on a state solved at M_eval
to see the floor.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C, resample_s  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from octo_corrector import load_o  # noqa: E402

mp.mp.dps = 60


def split(path, M_eval):
    z8, meta = load_o(path)
    was = int(meta["M"])
    if M_eval != was:
        z8, meta = resample_s(z8, was, M_eval, len(meta["nodes"])), dict(meta, M=M_eval, hmob=0.0)
    M, K = M_eval, len(meta["nodes"])
    z, q = own_tail([C(np.array(p)) for p in z8[:4]], M, 5, 23)
    c = setup(meta, meta["D_str"], 5, 500, 1, z[0])
    c.tie_tail({n: v for n, v in q.items() if n > 5})
    f = np.asarray(c.F(z)[0])
    theta = np.pi * np.arange(M) / M
    low, high, smooth = (0.0, ""), 0.0, 0.0
    for b in range(K + 1):
        for e, row in enumerate("pma"):
            ns = np.arange(0 if row == "a" else 1, M, 2)                     # a's harmonics are even
            v = f[M * (3 * b + e):M * (3 * b + e + 1)]
            size = np.abs(2.0 / M * (v @ np.cos(np.outer(theta, ns)) + 1j * (v @ np.sin(np.outer(theta, ns)))))
            top = float(size[ns <= 31].max())
            smooth = max(smooth, float(size[ns <= 15].max()))
            low = max(low, (top, f"block {b} {row}, n = {int(ns[ns <= 31][size[ns <= 31].argmax()])}"))
            high = max(high, float(size[ns > 31].max(initial=0.0)))
    return was, meta["D_str"], float(np.abs(f).max()), smooth, low, high


def main(argv):
    with open(argv[1], "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["solution", "D", "M_state", "M_eval", "max_F", "harmonics_to_15", "harmonics_to_31", "where", "harmonics_32_up", "state"])
        for r in csv.DictReader(open(argv[0])):
            was, D, top, smooth, low, high = split(os.path.join(argv[2], r["state"]), int(r["M_eval"]))
            row = [r["solution"], f"{float(D):g}", was, int(r["M_eval"]), f"{top:.2e}", f"{smooth:.2e}", f"{low[0]:.2e}", low[1], f"{high:.2e}", r["state"]]
            w.writerow(row)
            print(*row, sep=" | ", flush=True)
    print(f"{argv[1]}: written")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
