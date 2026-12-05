"""
solver/dss.py's DSSMulti with the RK step counts fixed by a reference Delta. dss.py takes them from the largest omega of the
batch, so they jump (ceil) as Delta moves along a continuation or a Newton iteration, and the residual then jumps by the
difference of the discretisation errors (1e-8 here), which stalls Newton at that level. dss.py itself is unchanged.
With Delta_ref equal to the Delta of a solve, the counts are dss.py's own.
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from dss import DSSMulti  # noqa: E402


class DSSMultiFrozen(DSSMulti):
    def __init__(self, nodes, Delta_ref, **kw):
        super().__init__(nodes, **kw)
        self.om_ref = 2 * np.pi / float(Delta_ref)

    def nseg(self, xa, xb, omega=None):
        h = min(self.seg_h, 0.15 / (0.5 * self.N * self.om_ref))
        return max(4, int(np.ceil(abs(xb - xa) / h)))

    def integrate_u(self, s, xa, xb, omega):
        ya, yb = np.log(1 - xa), np.log(1 - xb)
        hy = min(0.01, 0.45 / (0.5 * self.N * self.om_ref))
        steps = max(4, int(np.ceil(abs(yb - ya) / hy)))
        h = (yb - ya) / steps
        y = ya
        f = lambda y, s: -np.exp(y) * self.rhs(1 - np.exp(y), s, omega)
        for _ in range(steps):
            k1 = f(y, s); k2 = f(y + h / 2, s + h / 2 * k1); k3 = f(y + h / 2, s + h / 2 * k2); k4 = f(y + h, s + h * k3)
            s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); y += h
        return s
