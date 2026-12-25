#!/usr/bin/env python3
"""The weakest singular value of Gundlach's form S (hp/form_s.py) against the number of p1's harmonics solved for, to set
beside rtshoot's (notes/RT_LARGE_D.md). Needs hpkernel and multidouble's package (requirements-dd.txt).

    python3 solver/rt/gundlach_sigma.py STATE.npz [...] [--k=3,5,7,9,11,13] [--out=solver/rt/data/gundlach_sigma.csv] [--threads=1] [--mutate=dd]

--out keeps the rows the file has for other states and k. One row per state and k: p1's harmonics above k are held, the
Jacobian is formed and factored in quad-double, and the inverse's largest singular value gives sigma_min. The unknowns
are scaled as form_s.scale_s does, the rows are not. The harmonic is the largest one in p1's part of the weak
direction, delta_gain is sum |dDelta/dF|, and check is
max |J J^-1 - 1|, which must stay below 1e-8. --mutate=dd drops the last two parts of the Jacobian from the check's
product only, so a sigma_min that needs quad-double fails it (exit 1)."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "hp")))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import form_s  # noqa: E402
from multidouble import QDLu  # noqa: E402
from octo_corrector import load_o  # noqa: E402
from pinning import band_coeffs  # noqa: E402

COLUMNS = ["D", "M", "harmonics_solved", "sigma_min", "harmonic", "p1_share", "delta_gain", "check"]


def scales(D, M, K):
    """dz/dy of form_s.unscale_s"""
    zero, one = np.zeros(2 * M + 3 * M * K + M + 1), np.ones(2 * M + 3 * M * K + M + 1)
    return form_s.unscale_s(one, D, M, K) - form_s.unscale_s(zero, D, M, K)


def row(path, k, threads, mutate):
    z8, m = load_o(path)
    M, nodes, K = int(m["M"]), list(m["nodes"]), len(m["nodes"])
    with mp.workdps(60):
        D = mp.mpf(m["D_str"])
    s = form_s.make_solver_s(D, M, nodes, kt=m["kt"], kc=m["kc"], ks=m["ks"], threads=threads, kfreeze=k, segs=m["segs"],
                             mob=m["hmob"])
    J = [np.asarray(q) for q in s.jacobian_s([np.ascontiguousarray(q) for q in z8[:4]], 0)]
    L = len(z8[0])
    lu = QDLu(*[np.ascontiguousarray(q) for q in J])
    X = np.empty((4, L, L))
    for j in range(L):
        e = np.zeros(L)
        e[j] = 1.0
        X[:, :, j] = lu.solve(e, np.zeros(L), np.zeros(L), np.zeros(L))
    # the residual of the weakest column, in 80 digits
    j = int(np.argmax(np.abs(X[0]).max(axis=0)))
    parts = 2 if mutate == "dd" else 4
    with mp.workdps(90):
        x = [mp.fsum(mp.mpf(float(X[q, i, j])) for q in range(4)) for i in range(L)]
        rows = range(0, L, 7)
        bad = max(abs(mp.fsum(mp.fsum(mp.mpf(float(J[q][i, l])) for q in range(parts)) * x[l] for l in range(L)) - (i == j))
                  for i in rows)
    y = X[0] / scales(float(D), M, K)[:, None]
    U, S, _ = np.linalg.svd(y)
    u = U[:M, 0]
    co = band_coeffs(u, np.zeros(M), M, list(range(1, M, 2)))
    return [m["D_str"], M, k, f"{1 / S[0]:.2e}", 2 * int(np.argmax([abs(a) + abs(b) for a, b in co])) + 1, f"{np.linalg.norm(u):.2e}",
            f"{np.abs(X[0][-1]).sum():.2e}", f"{float(bad):.1e}"]


def main(argv):
    o = dict(k="3,5,7,9,11,13", out="", threads="1", mutate="")
    paths = []
    for a in argv:
        if a.startswith("--"):
            key, _, v = a[2:].partition("=")
            if key not in o:
                raise SystemExit(f"unknown option {a}")
            o[key] = v
        else:
            paths.append(a)
    if not paths:
        raise SystemExit(__doc__)
    rows = []
    print(" ".join(COLUMNS), flush=True)
    for p in paths:
        for k in o["k"].split(","):
            rows.append(row(p, int(k), int(o["threads"]), o["mutate"]))
            print(*rows[-1], flush=True)
    if o["out"]:
        kept = {}
        if os.path.exists(o["out"]):
            with open(o["out"]) as f:
                kept = {tuple(r[:3]): r for r in list(csv.reader(f))[1:]}
        kept.update({tuple(map(str, r[:3])): r for r in rows})
        with open(o["out"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([COLUMNS] + [kept[k] for k in sorted(kept, key=lambda k: [float(v) for v in k])])
    return int(any(float(r[-1]) > 1e-8 for r in rows))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
