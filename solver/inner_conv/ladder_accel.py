#!/usr/bin/env python3
"""ladder_accel.py: the limit in M of Delta at one D by Wynn's epsilon algorithm (Shanks) (#1326).

    ladder_accel.py LOG... [--skip=LAST]   read "..._M<M>_J<J>.npz  Delta X" lines; use M = 17, 21, ... in steps of 4 up to the last present
Prints the raw values, then the transform of the last five terms (order 4) and of the last three (order 2); the spread is their difference.
--upto=M leaves out larger M, to predict a value before it is read."""
import re
import sys

import mpmath as mp


def epsilon(S, k):
    """the order-2k transform of the last 2k + 1 terms"""
    old, new = [mp.mpf(0)] * (len(S) + 1), list(S)
    for _ in range(2 * k):
        old, new = new, [old[i + 1] + 1 / (new[i + 1] - new[i]) for i in range(len(new) - 1)]
    return new[-1]


if __name__ == "__main__":
    mp.mp.dps = 40; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); V = {}
    for p in (v for v in sys.argv[1:] if not v.startswith("--")):
        for M, D in re.findall(r"_M(\d+)_J\d+\.npz\s+(?:D [\d.]+ M \d+ J \d+\s+)?Delta ([\d.]+)", open(p).read()): V[int(M)] = mp.mpf(D)
    Ms = [M for M in range(17, int(kw.get("upto", 999)) + 1, 4) if M in V]
    assert Ms == list(range(Ms[0], Ms[-1] + 1, 4)), f"a gap in M: {Ms}"
    S = [V[M] for M in Ms]; print("M", Ms, " Delta", [mp.nstr(x, 13) for x in S])
    if len(S) >= 5: a, b = epsilon(S, 2), epsilon(S, 1); print(f"limit (order 4) {mp.nstr(a, 13)}   order 2 {mp.nstr(b, 13)}   spread {mp.nstr(abs(a - b), 2)}")
    elif len(S) >= 3: print(f"limit (order 2) {mp.nstr(epsilon(S, 1), 13)}")
    for M in sorted(V):
        if M not in Ms: print(f"not used: M {M} Delta {mp.nstr(V[M], 13)}")
