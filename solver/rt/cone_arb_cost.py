"""Time of the arb (python-flint) linear algebra a rigorous certificate of the cone route would run, at the size of the
cone data: dense 2 (n + 1) square matrices (n = 80: 162) at 256 bits, and the block-bidiagonal solve of the multiple-shooting
matrix of G windows costed as G inversions of one block.

    python3 cone_arb_cost.py [--n 80] [--G 35] [--prec 256]

Prints the seconds of one product, one inverse and G inverses on this machine (one thread). A measured cost of these two
operations only: the interval flow of the windows, its variational equation and the second derivative are not timed here.
It checks nothing and always exits 0; its numbers are timings of one machine and vary by tens of percent between runs.
"""
import argparse
import random
import time

import flint
from flint import arb, arb_mat, ctx


def timed(m, prec):
    ctx.prec = prec
    A = arb_mat(m, m, [arb(random.random() - 0.5) + (1 if i % (m + 1) == 0 else 0) for i in range(m * m)])
    t = time.time()
    A * A
    tm = time.time() - t
    t = time.time()
    A.inv()
    return tm, time.time() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--G", type=int, default=35)
    ap.add_argument("--prec", type=int, default=256)
    a = ap.parse_args()
    m = 2 * (a.n + 1)
    random.seed(1)
    tm, ti = timed(m, a.prec)
    print(f"python-flint {flint.__version__}  n {a.n}  matrix {m}x{m}  {a.prec} bits: product {tm:.3f}s  inverse {ti:.3f}s  "
          f"{a.G} inverses {a.G * ti:.1f}s")


if __name__ == "__main__":
    main()
