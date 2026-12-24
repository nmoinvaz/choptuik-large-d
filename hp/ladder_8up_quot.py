#!/usr/bin/env python3
"""The quotients of p1's neighboring ratios as a law in 1/(n + c), from solved states, and a --quot table from it (#1326).

    python3 ladder_8up_quot.py --states=3:S3.npz,4:S4.npz,... [--c=1:12] [--leave=6] [--n=8 --base=R.json --out=R8.json] [--mutate=order]

r_j is harmonic j of p1 over harmonic j - 2, and the quotient r_j / r_(j-2), j = 7 and 9, is what ladder_reduce.py's --quot
takes to set a tail. A state enters the fit of quotient j only if it was solved with harmonic j free (its kfreeze >= j):
above that its quotient is the tail it was given. log of the quotient is fitted in x = 1/(n + c) by a polynomial of degree 2
at most, in double-double least squares (solver/proof/la.py). --leave names the solution left out and predicted: c is the
one with the smallest miss. --n writes --out as --base's table with quotients 7 and 9 replaced by the law's at n.
--mutate=order gives each state the next one's number: the miss must grow many times over, and the exit code is 1.
Exit 1 when the chosen c misses the left-out quotient 7 or 9 by more than 1e-3.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "solver", "proof")]
import numpy as np  # noqa: E402

import la  # noqa: E402
from octo_corrector import load_o  # noqa: E402

M, JS = 32, (7, 9)


def quotients(path):
    z, m = load_o(path)
    th = np.pi * np.arange(M) / M
    p = sum(np.asarray(q) for q in z[::-1])[:M]
    c = {n: complex(p @ np.cos(n * th), p @ np.sin(n * th)) for n in range(1, 10, 2)}
    r = {n: c[n] / c[n - 2] for n in range(3, 10, 2)}
    return {j: r[j] / r[j - 2] for j in JS if j <= int(m["kfreeze"])}


def fit(data, j, n, c):
    use = sorted(k for k in data if j in data[k])
    x = np.array([1.0 / (k + c) for k in use])
    deg = min(3, len(use))
    y = np.array([np.log(data[k][j]) for k in use])
    X, X1 = np.vander(x, deg), np.vander([1.0 / (n + c)], deg)
    return complex(np.exp((X1 @ la.lstsq(X, y.real)[0])[0] + 1j * (X1 @ la.lstsq(X, y.imag)[0])[0])), use


def main(argv):
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    states = {int(k): p for k, p in (s.split(":", 1) for s in opt["states"].split(","))}
    data = {k: quotients(p) for k, p in states.items()}
    if opt.get("mutate") == "order":
        ks = sorted(data)
        data = dict(zip(ks, [data[k] for k in ks[1:] + ks[:1]]))
    for k in sorted(data):
        print(f"solution {k}: solved quotients " + " ".join(f"{j}: {v.real:.4f}{v.imag:+.4f}i" for j, v in data[k].items()))
    lo, hi = (int(v) for v in opt.get("c", "1:12").split(":"))
    leave = int(opt["leave"])
    rest = {k: v for k, v in data.items() if k != leave}
    miss = {}
    for c in range(lo, hi + 1):
        got = {j: fit(rest, j, leave, c) for j in data[leave]}
        miss[c] = max(abs(got[j][0] - data[leave][j]) for j in got)
        print(f"c {c:2d}: {leave} left out, " + "; ".join(f"q{j} from {use}: {v.real:.4f}{v.imag:+.4f}i, off {abs(v - data[leave][j]):.1e}"
                                                          for j, (v, use) in got.items()))
    best = min(miss, key=miss.get)
    print(f"c {best}: largest miss {miss[best]:.1e}: {'ok' if miss[best] <= 1e-3 else 'FAIL'} (bar 1e-3)")
    if "n" in opt:
        table = json.load(open(opt["base"]))
        for j in JS:
            v, use = fit(data, j, int(opt["n"]), best)
            old = complex(*table["quotients"][str(j)])
            table["quotients"][str(j)] = [v.real, v.imag]
            print(f"solution {opt['n']}: q{j} {v.real:.4f}{v.imag:+.4f}i from {use} (the base table's {old.real:.4f}{old.imag:+.4f}i)")
        json.dump(table, open(opt["out"], "w"))
    return 0 if miss[best] <= 1e-3 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
