#!/usr/bin/env python3
"""ladder_reduce.py with a solved state's own tail kept as it is (#1326). Same arguments, with --tail equal to --kf.

    python3 ladder_8up_same.py SOLVED.npz OUT.npz --D=74 --kf=11 --tail=11 --M=48 --approach=held ...

ladder_reduce.py builds the tail anew at each stage start, from the ratios of the harmonics below it. From a solved state
that is another tail than the one it was solved with. Here p1 stays as it is and each harmonic above --tail keeps the
state's own ratio to the one below, so the same equations can be solved on another grid or with another series.
A stage's point gets 80 Newton iterations in place of 25: at M 48 from a resampled state the highest harmonics converge
linearly, |F| by 4 per step. ladder_reduce.py is not edited.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

import ladder_reduce  # noqa: E402


def own_tail(z, M, k, top, ratios=None, quot=None):
    """z unchanged, and the ratios of its harmonics k + 2 to top, from all of z's parts: a float64 sum leaves 1e-10 in the highest"""
    with mp.workdps(80):
        p = [mp.fsum(mp.mpf(float(q[i])) for q in z) for i in range(M)]
        c = {n: mp.fsum(v * mp.expjpi(mp.mpf(n * i) / M) for i, v in enumerate(p)) for n in range(k, top + 1, 2)}
        return z, {n: c[n] / c[n - 2] for n in range(k + 2, top + 1, 2)}


_at = ladder_reduce.Reduced.at


def at(self, z, s, t, tol, it_max=80, show=False):
    return _at(self, z, s, t, tol, it_max, show)


if __name__ == "__main__":
    ladder_reduce.Reduced.at = at
    ladder_reduce.with_tail = own_tail
    sys.exit(ladder_reduce.main(sys.argv[1:]))
