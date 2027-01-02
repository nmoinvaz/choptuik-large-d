#!/usr/bin/env python3
"""march_start.py: a start file for solver/newmath/flow_period from paper/family/anc/solution_harmonics.csv alone
(notes/ANC_README.md, #1326).

    march_start.py K OUT [--bin=PROGRAM] [--pieces=20] [--points=M]   needs numpy, scipy and the built flow_period
    then: flow_period solve OUT SOL.txt dh=...             dh moves the start's half period, so a solve cannot keep it

flow_period's unknown is H = d(r phi)/dr on outgoing rays as a function of X = r/R, R the radius of the past light
cone, at equal steps of -ln R over half a period. H comes from march_from_center.py's march of the center values up to
l = 0.99, and on the cone (X = 1) from the radius and the field there, by the equations along the cone. Closer to the
cone the march's dh/dr divides its error by 1 - l and no Newton step is accepted.
Solution 4 needs more than the default 10 Newton steps: solve again from its output. 5 and 6 are not solved."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import flow_period as fp
import march_from_center as m

POINTS = {4: 256, 5: 384, 6: 384}           # with 192 the solver cannot evolve these starts


def at_angle(th, rows, odd, t):
    """each row of values on the grid th as a Fourier series, at the angle t"""
    M = len(th); n = 2 * np.fft.fftfreq(M, 1 / M) + odd
    return ((np.fft.fft(rows * np.exp(-1j * odd * th), axis=-1) / M) @ np.exp(1j * n * t)).real


class Data:
    """what flow_period.start asks of a stored solution: D, the half period h, the pieces S, and H(X) at a time -ln R"""

    def __init__(s, k):
        P, F = m.read(k); M = int(m.KW.get("points", POINTS.get(k, 192))); s.om, s.radius = 2 * np.pi / P, F["radius"]
        s.D, s.h, s.S = 4.0, P / 2, int(m.KW.get("pieces", 20))
        s.th, steps, _ = m.march(P, F, M, marks=(0.99,), keep=True)
        X, H, Hx = (np.array([step[i] for step in steps]) for i in (1, 3, 4))
        h, hx = m.cone_derivative(P, F, s.th, slope=True)
        s.X, s.H, s.Hx = np.vstack([X, m.value(F["radius"], s.th)]), np.vstack([H, h]), np.vstack([Hx, hx])

    def __call__(s, clock):
        from scipy.interpolate import CubicHermiteSpline
        lo, hi = clock - 20.0, clock + 20.0
        for _ in range(60):                                  # -ln R = t - ln(R/T) grows with t = -ln T
            t = (lo + hi) / 2
            lo, hi = (t, hi) if t - math.log(m.value(s.radius, [s.om * t])[0]) < clock else (lo, t)
        x, y, dy = at_angle(s.th, s.X, 0, s.om * t), at_angle(s.th, s.H, 1, s.om * t), at_angle(s.th, s.Hx, 1, s.om * t)
        spline = CubicHermiteSpline(x, y, dy)
        return lambda u: spline(np.minimum(np.atleast_1d(u), 1.0) * x[-1])


if __name__ == "__main__":
    if len(m.ARGS) != 2: sys.exit(__doc__)
    data = Data(int(m.ARGS[0]))
    fp.Saved = lambda path: data                             # flow_period.start writes the file; it takes a path that does not end in .rts
    fp.start("march", m.ARGS[1])
