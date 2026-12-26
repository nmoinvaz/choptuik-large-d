"""omega_3^+ of a mapped state against the value the constraint gives it, at every node.

    python3 solver/rt/rt_map_constraint.py STATE.rts [...] [--bar=1e-4] [--mutate=o1]

Exit 1 when a node exceeds the bar.

The constraint (Omega_1^+ - Omega_1^- over 2 xi, by rt_shoot_check.py's equations) is linear in omega_3^+ with the
factor (1 - xi)(omega_1 + d_2)/2, so constraint / factor is the error of omega_3^+ when the other unknowns are right.
rt_shoot_map.py does not use it. A state whose lines were sampled on the grid's own points of t shows bumps of 1e-4 to
1e-3 here. --mutate=o1 changes a coefficient of the equations by 0.1% and must fail.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot_check import Eqs, unpack  # noqa: E402


def main(argv):
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    paths = [a for a in argv if not a.startswith("--")]
    if not paths or set(kw) - {"bar", "mutate"} or kw.get("mutate") not in (None, "o1"):
        sys.exit(__doc__)
    bar, worst = float(kw.get("bar", 1e-4)), 0.0
    for path in paths:
        D, mu, M, nodes, _, st, _ = unpack(path)
        q = Eqs(D, mu, M, kw.get("mutate"))
        print(f"{path}: D {D} M {M}\n  xi     smallest |factor|   largest error of omega_3^+   at t/2pi")
        for x, y in zip(nodes, st):
            a, b, *_ = q.rest(x, y)
            d = q.rhs(x, y.ravel()).reshape(7, M)
            fac = (1 - x) * (y[0] + y[1] - y[2]) / 2
            e = np.abs((q.dt(y[0]) + mu * x * d[0] + mu * y[0] + (a - b) / (2 * x)) / fac)
            worst = max(worst, e.max())
            gap = " " * 22
            print(f"  {x:<6} {np.abs(fac).min():.2e}            {e.max():.1e}{gap}{e.argmax() / M:.2f}")
    print(f"largest {worst:.1e}, bar {bar:.0e}: {'ok' if worst < bar else 'FAIL'}")
    return 0 if worst < bar else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
