#!/usr/bin/env python3
"""#1131 check X1: b_0(a) by the transform of the a = 1 series against the order-N coefficient of a series computed
directly at that a (#1129's ampl.py), y_N^(a)/(1+a)^N. The two share the series code but not the transform.

    python3 b0_direct_cmp.py A1.npz DIRECT.npz [DIRECT2.npz ...] [--mutate=order]

Pass: per field, max_theta |direct - transform| / max_theta |direct| <= 1e-10 for every DIRECT file. Exit 1 on a fail.
Control --mutate=order uses the direct series' order N-1 in place of N, and must fail.
"""
import argparse
import sys

import mpmath as mp
import numpy as np

from b0_real import FIELDS, b0_field, load
from gauss_b0 import lg


def main():
    p = argparse.ArgumentParser()
    p.add_argument("a1")
    p.add_argument("direct", nargs="+")
    p.add_argument("--mutate", choices=["order"])
    o = p.parse_args()
    mp.mp.dps = 200
    z = np.load(o.a1)
    N = int(round(float(z["D"]) / 2)) - 1
    Y1, _ = load(o.a1, N)
    ok = True
    for path in o.direct:
        d = np.load(path)
        a = float(d["a"])
        assert float(d["D"]) == float(z["D"]) and int(d["K"]) >= N, (path, float(d["D"]), int(d["K"]))
        assert str(d["Delta"]) == str(z["Delta"]), (path, str(d["Delta"]), str(z["Delta"]))
        k = N - 1 if o.mutate == "order" else N
        scale = (1 + mp.mpf(a)) ** N
        row = []
        for f in FIELDS:
            dir_ = [mp.mpf(s) / scale for s in d[f][k]]
            tr = b0_field(Y1[f], N, [a])[a][0]
            rel = max(abs(x - y) for x, y in zip(dir_, tr)) / max(abs(x) for x in dir_)
            row.append((f, lg(rel), lg(max(abs(x) for x in dir_))))
            ok &= lg(rel) <= -10
        print(f"{path.split('/')[-1]}: a {a:g} N {N} prec {d['prec'].item()} "
              + " ".join(f"{f} rel {r:.2f} (b0 {b:.2f})" for f, r, b in row))
    print("X1", "PASS" if ok else "FAIL", f"(mutate {o.mutate})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
