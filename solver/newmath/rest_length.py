#!/usr/bin/env python3
"""What sets the length of a rest: three candidates against the solved solutions (notes/REST_LENGTH.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, h half the period, d = n h/2, m^2 = 2 - n/4. The core is at the distance b from the boost's fixed point at its
reversal (reversal_chain.py), and f = 2 dA/dh is the rate that one further solution adds at the center, A the largest |sqrt2 phi| there.

Run from the repository's root as `python3 solver/newmath/rest_length.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  index [--mutate=index]   turns added by one solution, with the real index n h/(2 w0) and with the index of a wave that changes sign at each reversal
  power [--mutate=boost]   G as a power of the core's size: from the two slopes of the states, and from the geometry of the chain
  pair                     the tails of the later reversals against the core's wave

--held reads also what was kept unused until the end. Float64, mpmath for the Hankel functions."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
HELD = {4.5, 5.6, 6.5, 7.5}
SHOWN = (3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.3, 4.8, 5.0, 5.4, 6.0, 7.0)

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import period_closure as pc  # noqa: E402
import reversal_chain as chain  # noqa: E402
sys.argv = argv


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def solved():
    """(D, solution): half period and size at the center, without the states kept back"""
    S = {}
    for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv"))):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7 and float(r["off"] or 0) < 1e-6:
            S[float(r["D"]), int(r["solution"])] = float(r["h"]), float(r["A"])
    for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))):
        S.setdefault((float(r["D"]), int(r["solution"])), (float(r["half_period"]), float(r["half_period"]) * float(r["mean_rate"]) / 2))
    if "held" not in KW:
        S = {k: v for k, v in S.items() if k[0] not in HELD and k[1] < 7}
    return S


def complex_turns(D, h, A):
    """turns from the light cone to the core for a wave with the index mu + i nu, nu = pi/w0: half the phase of T_0 of REST_RETURN.md, unwrapped from the real index"""
    import mpmath as mp
    mp.mp.dps = 40
    n, s, w0, m2 = pc.patch(D)
    mu, z, nu = n * h / 2 / w0, mp.mpf(math.sqrt(m2) * chain.distance(A, 2 * h, D)), math.pi / w0 * (1.1 if MUT == "index" else 1)
    a = pc.argument(mu, float(z))
    up = dn = a
    for t in np.linspace(0, nu, 25)[1:]:
        for sign in (1, -1):
            v = float(mp.arg(mp.hankel1(mp.mpc(mu, sign * t), z)))
            old = up if sign == 1 else dn
            v += 2 * math.pi * round((old - v) / 2 / math.pi)
            if sign == 1:
                up = v
            else:
                dn = v
    return ((up + dn) / 2 + math.pi * mu) / 2 / math.pi


def index():
    S, ok, worst = solved(), True, {}
    print("   D  pair  real index  complex index")
    for D in sorted({d for d, _ in S}):
        ks = sorted(k for d, k in S if d == D)
        if D not in SHOWN and "held" not in KW:
            continue
        for k in ks:
            if k >= 2 and k + 1 in ks:
                a = pc.turns(D, *S[D, k + 1]) - pc.turns(D, *S[D, k])
                c = complex_turns(D, *S[D, k + 1]) - complex_turns(D, *S[D, k])
                worst[D, k] = c - 1
                print(f"{D:6g}  {k}-{k + 1}   {a:.4f}      {c:.4f}")
    at4 = [abs(v) for (D, k), v in worst.items() if D == 4 and k >= 4]
    ok &= verdict(at4 and max(at4) < 0.005, f"D 4, solutions 4 to 6: one turn within {max(at4):.4f} with the complex index (bar 0.005)")
    rest = [abs(v) for (D, k), v in worst.items() if 4.5 <= D <= 7 and k >= 4]
    ok &= verdict(max(rest) < 0.01, f"D 4.5 to 7, solutions 4 and up: within {max(rest):.4f} (bar 0.01)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit({"index": index}[sys.argv[1]]())
