#!/usr/bin/env python3
"""plain_pulse.py [--out=FILE] [--r0=.2] [--sigma=.07] [--R1=.44340991128588614]: a base file for one_strength.py whose
family knows nothing of any echoing solution (#1331; notes/WHICH_SOLUTION.md).

The rows are `r phi S h` as in the solutions' files, with phi = 0 and the strength direction a Gaussian shell in phi,
phi(r) = exp(-((r - r0)/sigma)^2) - exp(-(r0/sigma)^2), so that phi(0) = 0 and p is the pulse's amplitude.  R1 is the
edge's first radius.  Run it as `one_strength.py ray plain_pulse.txt LO HI --in=DIR --out=DIR --floor=1`."""
import sys

import numpy as np


def rows(r0, sigma, rmax=.65, n=4001):
    r = np.linspace(0.0, rmax, n)
    return r, np.zeros(n), np.exp(-((r - r0) / sigma) ** 2) - np.exp(-(r0 / sigma) ** 2)


def main(argv):
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    r0, sigma = float(kw.get("r0", .2)), float(kw.get("sigma", .07))
    R1 = float(kw.get("R1", .44340991128588614))
    r, f, h = rows(r0, sigma)
    out = kw.get("out", "plain_pulse.txt")
    with open(out, "w") as fh:
        fh.write(f"# R1 {R1!r}\n")
        for row in zip(r, f, h):
            fh.write(" ".join(f"{v:.17e}" for v in row) + "\n")
    print(f"{out}: {len(r)} rows, shell at r0 {r0}, width {sigma}, R1 {R1}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
